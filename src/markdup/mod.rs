use std::collections::HashMap;
use std::collections::hash_map::Entry;

use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::data::field::Tag;
use rustc_hash::FxHasher;

use crate::cli::MarkdupArgs;
use crate::io::{BamReader, BamWriter, PgInfo, append_pg};
use crate::types::OutputFormat;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_UNMAP: u16 = 0x4;
const FLAG_MUNMAP: u16 = 0x8;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_MATE_REVERSE: u16 = 0x20;
const FLAG_READ1: u16 = 0x40;
const FLAG_READ2: u16 = 0x80;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_QCFAIL: u16 = 0x200;
const FLAG_DUP: u16 = 0x400;
const FLAG_SUPPLEMENTARY: u16 = 0x800;
const EXCLUDE_ALWAYS: u16 = FLAG_SECONDARY | FLAG_SUPPLEMENTARY | FLAG_UNMAP;

/// One end of a duplicate key. The barcode is hashed rather than stored: it only
/// takes part in equality, and the winner map holds one entry per distinct key.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct ReadKey {
    tid: i32,
    pos5: i64,
    strand: u8,
    barcode: u64,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct PairKey {
    a: ReadKey,
    b: ReadKey,
}

impl PairKey {
    fn new(a: ReadKey, b: ReadKey) -> Self {
        if (a.tid, a.pos5, a.strand, a.barcode) <= (b.tid, b.pos5, b.strand, b.barcode) {
            PairKey { a, b }
        } else {
            PairKey { a: b, b: a }
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum DupKey {
    Single(ReadKey),
    Pair(PairKey),
}

#[derive(Default, Debug)]
pub struct DupStats {
    pub examined: u64,
    pub paired_examined: u64,
    pub single_examined: u64,
    pub duplicate_pair: u64,
    pub duplicate_single: u64,
    pub optical_duplicates: u64,
}

impl DupStats {
    pub fn total_dups(&self) -> u64 {
        self.duplicate_pair + self.duplicate_single
    }
}

/// The best template seen so far for a given [`DupKey`]. We track templates (by
/// qname), not individual reads: both mates of a pair hash to the same key, so a
/// per-read "winner" would mark one mate of the kept pair as a duplicate. The
/// winner's qname lets pass 2 mark *all* reads of every losing template while
/// keeping *both* reads of the winner.
#[derive(Clone, Debug)]
struct TemplateWinner {
    rank: (bool, u64),
    qname: InlineName,
}

/// A read name stored without a heap allocation when it fits — one per distinct
/// duplicate key. Kept verbatim rather than hashed because the score tie-break
/// compares names lexicographically.
#[derive(Clone, Debug)]
enum InlineName {
    Inline { len: u8, buf: [u8; 47] },
    Heap(Box<[u8]>),
}

impl InlineName {
    fn new(name: &[u8]) -> Self {
        if name.len() <= 47 {
            let mut buf = [0u8; 47];
            buf[..name.len()].copy_from_slice(name);
            Self::Inline {
                len: name.len() as u8,
                buf,
            }
        } else {
            Self::Heap(name.into())
        }
    }

    fn as_bytes(&self) -> &[u8] {
        match self {
            Self::Inline { len, buf } => &buf[..*len as usize],
            Self::Heap(b) => b,
        }
    }
}

/// Per-record dedup facts extracted once and reused in both passes.
struct Examined<'a> {
    key: DupKey,
    is_pair: bool,
    qname: &'a [u8],
    score: u64,
    qc_fail: bool,
}

/// Controls which records participate and how paired templates are compared.
#[derive(Clone, Copy, Debug, Default)]
pub struct MarkdupPolicy {
    /// Group paired reads by clipped coordinates and choose by name, without MC/ms.
    pub allow_approximate: bool,
    /// Include QC-failed reads. QC status takes precedence over score for pairs.
    pub include_fails: bool,
}

impl MarkdupPolicy {
    fn excludes(self, flags: u16) -> bool {
        flags & EXCLUDE_ALWAYS != 0 || (!self.include_fails && flags & FLAG_QCFAIL != 0)
    }
}

/// How many distinct duplicate keys to size the winner map for.
///
/// Each doubling of the map has both tables live at once, and that transient sets
/// peak memory. Both mates normally share one duplicate key.
/// Extrapolated from a sample at the head of the file rather than counted by a
/// full pass.
///
/// The exact count cost a complete extra decompression of the input purely to
/// size a hash map. A sample plus the compressed file size lands within a
/// factor of two on real data, which is all presizing needs: it exists to avoid
/// repeated doubling from empty, not to be exact. The estimate is clamped so a
/// pathological sample cannot ask for an absurd allocation.
fn estimate_key_count(args: &MarkdupArgs, policy: MarkdupPolicy) -> Result<usize> {
    const SAMPLE: usize = 1000;
    const MIN_CAPACITY: usize = 1 << 12;
    const MAX_CAPACITY: usize = 1 << 28;
    const FALLBACK_CAPACITY: usize = 1 << 20;

    let file_size = std::fs::metadata(&args.input).map(|m| m.len()).unwrap_or(0);
    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input (probe)")?;
    let header_end = reader.compressed_position();

    let mut rec = RecordBuf::default();
    let mut seen: u64 = 0;
    let mut examinable: u64 = 0;
    let mut paired: u64 = 0;

    while seen < SAMPLE as u64 {
        if !reader.read_record_buf(&mut rec)? {
            return Ok(examinable as usize);
        }
        seen += 1;
        let flags = u16::from(rec.flags());
        if policy.excludes(flags) {
            continue;
        }
        examinable += 1;
        if has_mapped_mate(flags) {
            paired += 1;
        }
    }

    // Scale the sample up by how much of the compressed file it covered.
    let sampled_bytes = match (header_end, reader.compressed_position()) {
        (Some(start), Some(end)) => end.saturating_sub(start),
        // SAM and CRAM have no compressed offset to measure against.
        _ => 0,
    };
    let total_records = if sampled_bytes > 0 && file_size > 0 {
        let body = file_size.saturating_sub(header_end.unwrap_or(0));
        seen.saturating_mul(body) / sampled_bytes
    } else {
        return Ok(FALLBACK_CAPACITY);
    };

    let examinable_total = total_records.saturating_mul(examinable) / seen;
    let keys = examinable_total - total_records.saturating_mul(paired) / seen / 2;
    Ok((keys as usize).clamp(MIN_CAPACITY, MAX_CAPACITY))
}

pub fn run(args: MarkdupArgs) -> Result<()> {
    run_with_policy(args, MarkdupPolicy::default())
}

/// Mark duplicates in a file using the specified input and filtering policy.
pub fn run_with_policy(args: MarkdupArgs, policy: MarkdupPolicy) -> Result<()> {
    anyhow::ensure!(
        args.input != std::path::Path::new("-"),
        "markdup requires a file it can read more than once"
    );
    let optical_distance = args.optical_distance;

    // Pass 1: scan, build dedup decisions without holding records in RAM.
    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input (pass 1)")?;
    let mut header = reader.header().clone();
    append_pg(&mut header, &PgInfo::new("markdup", !args.no_pg))?;

    let examiner = Examiner {
        barcode_tag: parse_barcode_tag(args.barcode_tag.as_deref())?,
        ancient: args.mode_ancient,
        policy,
    };
    let mut winners: WinnerMap =
        HashMap::with_capacity_and_hasher(estimate_key_count(&args, policy)?, Default::default());
    // Optical-duplicate accounting is opt-in (`-d > 0`): only then do we retain
    // per-group flow-cell coordinates, so the default path stays lean on memory.
    let mut optical: Option<
        HashMap<DupKey, OpticalGroup, std::hash::BuildHasherDefault<FxHasher>>,
    > = (optical_distance > 0).then(HashMap::default);
    let mut stats = DupStats::default();

    let mut rec = RecordBuf::default();
    while reader.read_record_buf(&mut rec)? {
        if let Some(ex) = examiner.examine(&rec, None)? {
            count_examined(&mut stats, &ex);
            if let Some(groups) = optical.as_mut()
                && let Some(loc) = parse_optical_loc(rec.name().map(AsRef::as_ref).unwrap_or(&[]))
            {
                optical_collect(groups, &ex, loc);
            }
            update_winner(&mut winners, ex);
        }
    }

    // Tally optical duplicates: the subset of PCR duplicates explained by
    // flow-cell proximity (Picard-style — per group, size minus #clusters).
    if let Some(groups) = &optical {
        stats.optical_duplicates = groups
            .values()
            .map(|g| count_optical(&g.locs, optical_distance) * if g.is_pair { 2 } else { 1 })
            .sum();
    }

    // Supplementary and secondary records can precede their primary, so with -S
    // the losing names must all be known before anything is written.
    let dup_names: Option<DupNames> = if args.supplementary {
        let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
            .context("open input (duplicate-name scan)")?;
        let mut names = DupNames::default();
        let mut rec = RecordBuf::default();
        while reader.read_record_buf(&mut rec)? {
            if let Some(ex) = examiner.examine(&rec, None)?
                && template_lost(&winners, &ex)
            {
                names.insert(ex.qname.to_vec());
            }
        }
        Some(names)
    } else {
        None
    };

    // Pass 2: stream, mark every read of a losing template, write.
    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input (pass 2)")?;
    let fmt = if args
        .output
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("cram"))
        .unwrap_or(false)
    {
        OutputFormat::Cram
    } else if args.uncompressed {
        OutputFormat::UncompressedBam
    } else {
        OutputFormat::Bam
    };
    let mut writer = BamWriter::create_with_reference(
        Some(&args.output),
        header,
        fmt,
        args.reference.as_deref(),
    )?;
    writer.write_header()?;

    let mut rec = RecordBuf::default();
    let mut read_total: u64 = 0;
    let mut emitted: u64 = 0;
    while reader.read_record_buf(&mut rec)? {
        read_total += 1;
        let dup = match examiner.examine(&rec, None)? {
            Some(ex) => is_template_dup(&winners, &ex, &mut stats),
            None => match &dup_names {
                Some(names) if is_supplementary_or_secondary(&rec) => {
                    names.contains(record_name(&rec))
                }
                _ => false,
            },
        };
        if dup {
            let flags = u16::from(rec.flags()) | FLAG_DUP;
            *rec.flags_mut() = noodles_sam::alignment::record::Flags::from(flags);
        }
        if !(args.remove && dup) {
            writer.write_record_buf(&rec)?;
            emitted += 1;
        }
    }
    writer.finish()?;

    if let Some(stats_path) = args.stats {
        write_stats(
            &stats_path,
            &stats,
            read_total,
            emitted,
            optical_distance > 0,
        )
        .context("write stats")?;
    }
    Ok(())
}

/// Options for the in-memory markdup pass (`mark_duplicates_in_memory`).
#[derive(Clone, Debug, Default)]
pub struct MarkdupOptions {
    /// SAM tag (2 chars) holding the cell barcode for single-cell dedup;
    /// `None` means barcode-less standard dedup.
    pub barcode_tag: Option<String>,
    /// "Ancient DNA" mode: ignore strand in the dup key (matches samtools
    /// `--mode s`). Off by default; on, more aggressive dedup.
    pub ancient: bool,
    /// Also flag the supplementary and secondary alignments of a losing template
    /// (`markdup -S`). Costs one read name per duplicate template.
    pub supplementary: bool,
}

/// Mark PCR/library duplicates in a coordinate-sorted record slice.
///
/// When MC/ms are missing or invalid, reconstruct paired keys and combined
/// quality scores from the available primary mates. A mapped mate outside the
/// slice still requires valid MC/ms and mate coordinates. Optical detection is
/// available through the file API only.
pub fn mark_duplicates_in_memory(
    records: &mut [RecordBuf],
    options: &MarkdupOptions,
) -> Result<DupStats> {
    mark_duplicates_in_memory_with_policy(records, options, MarkdupPolicy::default())
}

/// Mark duplicates in a coordinate-sorted slice with a custom filtering policy.
pub fn mark_duplicates_in_memory_with_policy(
    records: &mut [RecordBuf],
    options: &MarkdupOptions,
    policy: MarkdupPolicy,
) -> Result<DupStats> {
    mark_memory(records, options, policy, !policy.allow_approximate)
}

/// Mark duplicates in a coordinate-sorted slice using the file API's input
/// contract. Mapped pairs must have valid MC/ms and mate coordinates.
pub fn mark_duplicates_in_memory_strict(
    records: &mut [RecordBuf],
    options: &MarkdupOptions,
) -> Result<DupStats> {
    mark_memory(records, options, MarkdupPolicy::default(), false)
}

fn mark_memory(
    records: &mut [RecordBuf],
    options: &MarkdupOptions,
    policy: MarkdupPolicy,
    reconstruct: bool,
) -> Result<DupStats> {
    let examiner = Examiner {
        barcode_tag: parse_barcode_tag(options.barcode_tag.as_deref())?,
        ancient: options.ancient,
        policy,
    };
    let mates = if reconstruct {
        collect_mates_to_reconstruct(records, policy)
    } else {
        MateMap::default()
    };
    let mut winners = WinnerMap::default();
    let mut stats = DupStats::default();
    for rec in records.iter() {
        if let Some(ex) = examiner.examine_with_mates(rec, &mates)? {
            count_examined(&mut stats, &ex);
            update_winner(&mut winners, ex);
        }
    }

    // Keep decisions separate from mutation so either end can still read its
    // mate while sharing one key and score.
    let mut flags = Vec::with_capacity(records.len());
    let mut dup_names: Option<DupNames> = options.supplementary.then(DupNames::default);
    for rec in records.iter() {
        let dup = if let Some(ex) = examiner.examine_with_mates(rec, &mates)? {
            let dup = is_template_dup(&winners, &ex, &mut stats);
            if dup && let Some(names) = dup_names.as_mut() {
                names.insert(ex.qname.to_vec());
            }
            dup
        } else {
            false
        };
        flags.push(dup);
    }
    for (rec, dup) in records.iter_mut().zip(flags) {
        if dup
            || dup_names.as_ref().is_some_and(|names| {
                is_supplementary_or_secondary(rec) && names.contains(record_name(rec))
            })
        {
            let flags = u16::from(rec.flags()) | FLAG_DUP;
            *rec.flags_mut() = flags.into();
        }
    }
    Ok(stats)
}

#[derive(Default)]
struct PrimaryPair<'a> {
    ends: [Option<&'a RecordBuf>; 2],
    ambiguous: bool,
}

impl<'a> PrimaryPair<'a> {
    fn insert(&mut self, rec: &'a RecordBuf) {
        if let Some(end) = segment_index(u16::from(rec.flags())) {
            self.ambiguous |= self.ends[end].replace(rec).is_some();
        } else {
            self.ambiguous = true;
        }
    }

    fn mate(&self, flags: u16) -> Option<&'a RecordBuf> {
        let end = segment_index(flags)?;
        if self.ambiguous {
            return None;
        }
        self.ends[1 - end]
    }
}

fn segment_index(flags: u16) -> Option<usize> {
    match flags & (FLAG_READ1 | FLAG_READ2) {
        FLAG_READ1 => Some(0),
        FLAG_READ2 => Some(1),
        _ => None,
    }
}

type MateMap<'a> = HashMap<&'a [u8], PrimaryPair<'a>, std::hash::BuildHasherDefault<FxHasher>>;

fn collect_mates_to_reconstruct(records: &[RecordBuf], policy: MarkdupPolicy) -> MateMap<'_> {
    // Prepared paired reads take the shared MC/ms path. If either end needs
    // reconstruction, use the actual alignments on both ends of that template.
    let mut pairs = MateMap::default();
    for rec in records {
        let flags = u16::from(rec.flags());
        if !policy.excludes(flags)
            && has_mapped_mate(flags)
            && !record_name(rec).is_empty()
            && (rec.mate_reference_sequence_id().is_none()
                || rec.mate_alignment_start().is_none()
                || mate_score(rec).is_none()
                || mate_cigar_bytes(rec)
                    .and_then(parse_mate_cigar_clips)
                    .is_none())
        {
            pairs.entry(record_name(rec)).or_default();
        }
    }
    if !pairs.is_empty() {
        for rec in records {
            let flags = u16::from(rec.flags());
            if flags & EXCLUDE_ALWAYS == 0
                && has_mapped_mate(flags)
                && let Some(pair) = pairs.get_mut(record_name(rec))
            {
                pair.insert(rec);
            }
        }
    }
    pairs
}

fn has_mapped_mate(flags: u16) -> bool {
    flags & (FLAG_PAIRED | FLAG_MUNMAP) == FLAG_PAIRED
}

struct Examiner {
    barcode_tag: Option<Tag>,
    ancient: bool,
    policy: MarkdupPolicy,
}

impl Examiner {
    fn examine_with_mates<'a>(
        &self,
        rec: &'a RecordBuf,
        mates: &MateMap<'_>,
    ) -> Result<Option<Examined<'a>>> {
        let mate = mates
            .get(record_name(rec))
            .and_then(|pair| pair.mate(u16::from(rec.flags())));
        self.examine(rec, mate)
    }

    fn examine<'a>(
        &self,
        rec: &'a RecordBuf,
        mate: Option<&RecordBuf>,
    ) -> Result<Option<Examined<'a>>> {
        let flags = u16::from(rec.flags());
        if self.policy.excludes(flags) {
            return Ok(None);
        }
        let qname = record_name(rec);
        let approximate_pair = self.policy.allow_approximate && has_mapped_mate(flags);
        let own =
            read_key(rec, self.barcode_tag, self.ancient, approximate_pair).with_context(|| {
                format!(
                    "markdup: mapped read {} lacks coordinates",
                    String::from_utf8_lossy(qname)
                )
            })?;
        let mut score = if approximate_pair {
            0
        } else {
            u64::from(base_quality_sum(rec))
        };
        let key = if has_mapped_mate(flags) {
            anyhow::ensure!(
                !qname.is_empty(),
                "markdup: a mapped pair requires a read name"
            );
            let other = if let Some(mate) = mate {
                score += u64::from(base_quality_sum(mate));
                read_key(mate, self.barcode_tag, self.ancient, false).with_context(|| {
                    format!(
                        "markdup: mate of {} lacks coordinates",
                        String::from_utf8_lossy(qname)
                    )
                })?
            } else {
                let (other, ms) = self.mate_from_record(rec, own.barcode)?;
                score += u64::from(ms);
                other
            };
            DupKey::Pair(PairKey::new(own, other))
        } else {
            DupKey::Single(own)
        };
        Ok(Some(Examined {
            key,
            is_pair: has_mapped_mate(flags),
            qname,
            score,
            qc_fail: flags & FLAG_QCFAIL != 0,
        }))
    }

    fn mate_from_record(&self, rec: &RecordBuf, barcode: u64) -> Result<(ReadKey, u32)> {
        let name = || String::from_utf8_lossy(record_name(rec));
        let tid = rec.mate_reference_sequence_id().with_context(|| {
            format!(
                "markdup: read {} lacks mate reference; run fixmate -m first",
                name()
            )
        })? as i32;
        let pnext = rec
            .mate_alignment_start()
            .with_context(|| {
                format!(
                    "markdup: read {} lacks mate position; run fixmate -m first",
                    name()
                )
            })?
            .get() as i64;
        let mate_reverse = u16::from(rec.flags()) & FLAG_MATE_REVERSE != 0;
        let strand = u8::from(mate_reverse && !self.ancient);
        let (pos5, ms) = if self.policy.allow_approximate {
            // Use clipped coordinates for BOTH ends. A score from only one
            // end could otherwise give the two mates different winners.
            (pnext, 0)
        } else {
            let (left_clip, right_clip, span) = mate_cigar_bytes(rec)
                .and_then(parse_mate_cigar_clips)
                .with_context(|| {
                    format!(
                        "markdup: read {} requires a valid MC tag; run fixmate -m first",
                        name()
                    )
                })?;
            let ms = mate_score(rec).with_context(|| {
                format!(
                    "markdup: read {} requires a nonnegative integer ms tag; run fixmate -m first",
                    name()
                )
            })?;
            let pos5 = if mate_reverse {
                pnext + span - 1 + right_clip
            } else {
                pnext - left_clip
            };
            (pos5, ms)
        };
        Ok((
            ReadKey {
                tid,
                pos5,
                strand,
                barcode,
            },
            ms,
        ))
    }
}

fn count_examined(stats: &mut DupStats, ex: &Examined<'_>) {
    stats.examined += 1;
    if ex.is_pair {
        stats.paired_examined += 1;
    } else {
        stats.single_examined += 1;
    }
}

/// Rank each template by its best candidate. For pairs, as in samtools,
/// passing QC takes precedence over score. Qname breaks ties deterministically.
fn update_winner(winners: &mut WinnerMap, ex: Examined<'_>) {
    let rank = (!ex.is_pair || !ex.qc_fail, ex.score);
    match winners.entry(ex.key) {
        Entry::Vacant(v) => {
            v.insert(TemplateWinner {
                rank,
                qname: InlineName::new(ex.qname),
            });
        }
        Entry::Occupied(mut o) => {
            let w = o.get_mut();
            if rank > w.rank || (rank == w.rank && ex.qname < w.qname.as_bytes()) {
                w.rank = rank;
                if ex.qname != w.qname.as_bytes() {
                    w.qname = InlineName::new(ex.qname);
                }
            }
        }
    }
}

/// Is this record's template a duplicate (i.e. not the winner for its key)?
fn template_lost(winners: &WinnerMap, ex: &Examined<'_>) -> bool {
    matches!(winners.get(&ex.key), Some(w) if w.qname.as_bytes() != ex.qname)
}

/// [`template_lost`], also updating the duplicate counters. Call once per record.
fn is_template_dup(winners: &WinnerMap, ex: &Examined<'_>, stats: &mut DupStats) -> bool {
    let dup = template_lost(winners, ex);
    if dup {
        if ex.is_pair {
            stats.duplicate_pair += 1;
        } else {
            stats.duplicate_single += 1;
        }
    }
    dup
}

type WinnerMap = HashMap<DupKey, TemplateWinner, std::hash::BuildHasherDefault<FxHasher>>;

/// Read names of the losing templates, for `-S`. Supplementary and secondary
/// records have their own position, so their `DupKey` is not their primary's and
/// the name is the only handle they share.
type DupNames = std::collections::HashSet<Vec<u8>, std::hash::BuildHasherDefault<FxHasher>>;

fn is_supplementary_or_secondary(rec: &RecordBuf) -> bool {
    u16::from(rec.flags()) & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) != 0
}

fn record_name(rec: &RecordBuf) -> &[u8] {
    rec.name().map(AsRef::as_ref).unwrap_or_default()
}

/// Mate score (`ms` tag, written by `fixmate -m`): the sum of the mate's base
/// qualities. Used so paired templates are ranked by combined quality.
fn mate_score(rec: &RecordBuf) -> Option<u32> {
    use noodles_sam::alignment::record_buf::data::field::Value;
    match rec.data().get(&Tag::new(b'm', b's')) {
        Some(Value::Int32(v)) => u32::try_from(*v).ok(),
        Some(Value::UInt32(v)) => Some(*v),
        Some(Value::Int16(v)) => u32::try_from(*v).ok(),
        Some(Value::UInt16(v)) => Some(*v as u32),
        Some(Value::Int8(v)) => u32::try_from(*v).ok(),
        Some(Value::UInt8(v)) => Some(*v as u32),
        _ => None,
    }
}

// ── Optical-duplicate detection ───────────────────────────────────────────────
//
// Two PCR duplicates are *optical* when they come from the same flow-cell tile
// and lie within `-d` pixels of each other (they're one cluster the sequencer
// read twice, not an independent library molecule). We parse the cluster
// coordinate out of the Illumina read name, then within each duplicate group
// union-find reads that are tile-local and within distance; the optical count is
// `group_size - cluster_count` (Picard semantics).

/// Cluster coordinate parsed from an Illumina read name.
#[derive(Clone, Copy, Debug)]
struct OpticalLoc {
    /// Hash of the tile identity (everything up to `x`: instrument…lane:tile).
    tile: u64,
    x: i32,
    y: i32,
}

/// Per-`DupKey` optical bookkeeping (only populated when `-d > 0`).
struct OpticalGroup {
    is_pair: bool,
    /// qname hashes already recorded, so the two mates of a template count once.
    seen: std::collections::HashSet<u64, std::hash::BuildHasherDefault<FxHasher>>,
    locs: Vec<OpticalLoc>,
}

fn fxhash_bytes(b: &[u8]) -> u64 {
    use std::hash::Hasher;
    let mut h = FxHasher::default();
    h.write(b);
    h.finish()
}

/// Parse an Illumina CASAVA-style read name `…:tile:x:y`. Takes the last two
/// colon-separated fields as `x`/`y` and hashes the prefix as the tile identity.
/// Returns `None` if the name doesn't look like a coordinate name (too few
/// fields, or non-numeric `x`/`y`) — such reads simply aren't optical-eligible.
fn parse_optical_loc(name: &[u8]) -> Option<OpticalLoc> {
    let name = match name.iter().position(|&b| b == b' ') {
        Some(i) => &name[..i],
        None => name,
    };
    let colons: Vec<usize> = name
        .iter()
        .enumerate()
        .filter(|&(_, &b)| b == b':')
        .map(|(i, _)| i)
        .collect();
    if colons.len() < 4 {
        return None; // need >= 5 fields to resemble instrument:run:fc:lane:tile:x:y
    }
    let last = colons[colons.len() - 1];
    let second_last = colons[colons.len() - 2];
    let x = parse_u32_ascii(&name[second_last + 1..last])? as i32;
    let y = parse_u32_ascii(&name[last + 1..])? as i32;
    let tile = fxhash_bytes(&name[..second_last]);
    Some(OpticalLoc { tile, x, y })
}

fn parse_u32_ascii(b: &[u8]) -> Option<u32> {
    if b.is_empty() {
        return None;
    }
    let mut v: u32 = 0;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v.checked_mul(10)?.checked_add((c - b'0') as u32)?;
    }
    Some(v)
}

/// Record one template's cluster location under its dup key (deduping the two
/// mates of a pair by qname hash).
fn optical_collect(
    groups: &mut HashMap<DupKey, OpticalGroup, std::hash::BuildHasherDefault<FxHasher>>,
    ex: &Examined<'_>,
    loc: OpticalLoc,
) {
    let h = fxhash_bytes(ex.qname);
    let g = groups.entry(ex.key).or_insert_with(|| OpticalGroup {
        is_pair: ex.is_pair,
        seen: Default::default(),
        locs: Vec::new(),
    });
    if g.seen.insert(h) {
        g.locs.push(loc);
    }
}

/// Optical duplicates in a group: `size - cluster_count`, where two members
/// cluster when they share a tile and are within `d` pixels in both axes.
///
/// Sorted by `(tile, x)` so the inner loop stops once it leaves the tile or
/// passes `x + d`; a full pairwise scan is quadratic in the group size.
fn count_optical(locs: &[OpticalLoc], d: u32) -> u64 {
    let n = locs.len();
    if n < 2 {
        return 0;
    }
    let mut idx: Vec<u32> = (0..n as u32).collect();
    idx.sort_unstable_by_key(|&i| {
        let l = &locs[i as usize];
        (l.tile, l.x)
    });

    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(parent: &mut [u32], i: u32) -> u32 {
        let mut root = i;
        while parent[root as usize] != root {
            root = parent[root as usize];
        }
        let mut cur = i;
        while parent[cur as usize] != root {
            let next = parent[cur as usize];
            parent[cur as usize] = root;
            cur = next;
        }
        root
    }

    let d = d as i64;
    for a in 0..n {
        let i = idx[a];
        let li = locs[i as usize];
        for &j in &idx[a + 1..] {
            let lj = &locs[j as usize];
            if lj.tile != li.tile || (lj.x as i64 - li.x as i64) > d {
                break;
            }
            if (lj.y as i64 - li.y as i64).abs() <= d {
                let ri = find(&mut parent, i);
                let rj = find(&mut parent, j);
                if ri != rj {
                    parent[ri as usize] = rj;
                }
            }
        }
    }
    let clusters = (0..n as u32).filter(|&i| find(&mut parent, i) == i).count();
    (n - clusters) as u64
}

fn parse_barcode_tag(s: Option<&str>) -> Result<Option<Tag>> {
    let Some(s) = s else { return Ok(None) };
    if s.len() != 2 {
        anyhow::bail!("barcode tag must be 2 ASCII characters, got {s:?}");
    }
    let bytes = s.as_bytes();
    Ok(Some(Tag::from([bytes[0], bytes[1]])))
}

/// Barcode identity as a hash; 0 means "no barcode".
fn extract_barcode(rec: &RecordBuf, tag: Option<Tag>) -> u64 {
    use noodles_sam::alignment::record_buf::data::field::Value;
    let Some(t) = tag else { return 0 };
    match rec.data().get(&t) {
        Some(Value::String(s)) => fxhash_bytes(s),
        Some(Value::Hex(s)) => fxhash_bytes(s),
        _ => 0,
    }
}

fn unclipped_5_prime(rec: &RecordBuf, pos: i64, reverse: bool) -> i64 {
    use noodles_sam::alignment::record::cigar::{Op, op::Kind};

    let ops = rec.cigar().as_ref();
    let is_clip = |op: &Op| matches!(op.kind(), Kind::SoftClip | Kind::HardClip);
    if reverse {
        let mut span = 0;
        let mut trailing_clip = 0;
        for op in ops {
            if op.kind().consumes_reference() {
                span += op.len() as i64;
            }
            if is_clip(op) {
                trailing_clip += op.len() as i64;
            } else {
                trailing_clip = 0;
            }
        }
        pos + span - 1 + trailing_clip
    } else {
        let leading_clip: i64 = ops
            .iter()
            .take_while(|op| is_clip(op))
            .map(|op| op.len() as i64)
            .sum();
        pos - leading_clip
    }
}

fn read_key(
    rec: &RecordBuf,
    barcode_tag: Option<Tag>,
    ancient: bool,
    use_clipped: bool,
) -> Option<ReadKey> {
    let reverse = u16::from(rec.flags()) & FLAG_REVERSE != 0;
    let tid = rec.reference_sequence_id()? as i32;
    let pos = rec.alignment_start()?.get() as i64;
    Some(ReadKey {
        tid,
        pos5: if use_clipped {
            pos
        } else {
            unclipped_5_prime(rec, pos, reverse)
        },
        strand: u8::from(reverse && !ancient),
        barcode: extract_barcode(rec, barcode_tag),
    })
}

fn mate_cigar_bytes(rec: &RecordBuf) -> Option<&[u8]> {
    use noodles_sam::alignment::record_buf::data::field::Value;
    match rec.data().get(&Tag::MATE_CIGAR) {
        Some(Value::String(s)) => Some(s.as_ref()),
        _ => None,
    }
}

/// Return the leading clip, trailing clip and reference span of a mapped mate.
fn parse_mate_cigar_clips(mc: &[u8]) -> Option<(i64, i64, i64)> {
    let mut len = 0i64;
    let mut leading = 0i64;
    let mut trailing = 0i64;
    let mut ref_span = 0i64;
    let mut seen_nonclip = false;
    let mut leading_soft_clip = false;
    let mut trailing_hard_clip = false;
    let mut pending_op = false;

    for &c in mc {
        if c.is_ascii_digit() {
            pending_op = true;
            len = len.checked_mul(10)?.checked_add(i64::from(c - b'0'))?;
            continue;
        }
        if !(1..=(1 << 28) - 1).contains(&len) {
            return None;
        }
        match c {
            b'S' | b'H' => {
                if !seen_nonclip {
                    if leading_soft_clip && c == b'H' {
                        return None;
                    }
                    leading_soft_clip |= c == b'S';
                    leading = leading.checked_add(len)?;
                } else {
                    if trailing_hard_clip && c == b'S' {
                        return None;
                    }
                    trailing_hard_clip |= c == b'H';
                    trailing = trailing.checked_add(len)?;
                }
            }
            b'M' | b'D' | b'N' | b'=' | b'X' | b'I' | b'P' => {
                if trailing > 0 {
                    return None;
                }
                seen_nonclip = true;
                if !matches!(c, b'I' | b'P') {
                    ref_span = ref_span.checked_add(len)?;
                }
            }
            _ => return None,
        }
        len = 0;
        pending_op = false;
    }
    (!pending_op && ref_span > 0).then_some((leading, trailing, ref_span))
}

fn base_quality_sum(rec: &RecordBuf) -> u32 {
    base_quality_sum_bytes(rec.quality_scores().as_ref())
}

/// `Σ q[i]` over bytes `q[i] >= 15`. Picarrd's quality threshold (the
/// "quality of useful bases") that samtools markdup uses to pick the
/// best read in a dup group.
///
/// On x86_64 with AVX2, this runs at ~1 byte/cycle via:
///   1. 32-byte unsigned-compare against threshold 14 → 0xFF/0x00 mask,
///   2. AND the original bytes with the mask to zero out below-threshold lanes,
///   3. `sad_epu8` against zero to fold 32 lanes into 4 × u64 partial sums,
///   4. extract & sum.
///
/// vs the scalar baseline at ~3 byte/cycle in iterator form (filter + map +
/// sum on a Vec<u8>). For 12 M records × ~150 bytes that's ~1.5 s scalar →
/// ~0.3 s vector on a 4 GHz Zen 3 — modest but free.
#[inline]
fn base_quality_sum_bytes(q: &[u8]) -> u32 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime check.
            return unsafe { base_quality_sum_avx2(q) };
        }
    }
    base_quality_sum_scalar(q)
}

#[inline]
fn base_quality_sum_scalar(q: &[u8]) -> u32 {
    let mut total: u32 = 0;
    for &x in q {
        if x >= 15 {
            total += x as u32;
        }
    }
    total
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn base_quality_sum_avx2(q: &[u8]) -> u32 {
    use std::arch::x86_64::{
        __m256i, _mm_add_epi64, _mm_cvtsi128_si64, _mm_unpackhi_epi64, _mm256_add_epi64,
        _mm256_and_si256, _mm256_cmpgt_epi8, _mm256_extracti128_si256, _mm256_loadu_si256,
        _mm256_sad_epu8, _mm256_set1_epi8, _mm256_setzero_si256, _mm256_xor_si256,
    };

    // We must match `base_quality_sum_scalar` *exactly*, including for bytes
    // >= 128. The naive `_mm256_cmpgt_epi8(v, 14)` does a SIGNED compare, so the
    // `0xFF` missing-quality sentinel (-1 as i8) is dropped, while the scalar
    // path keeps it (`0xFF >= 15`). That divergence made markdup's winner choice
    // depend on whether the host CPU has AVX2 — a reproducibility hazard. Here we
    // emulate an UNSIGNED compare `q > 14` by biasing both operands by 0x80
    // before the signed `cmpgt`, so AVX2 and scalar agree on every byte 0..=255.
    let n = q.len();
    let mut i: usize = 0;
    let bias = _mm256_set1_epi8(0x80u8 as i8);
    // (14 ^ 0x80) is the biased threshold; `(q ^ 0x80) > (14 ^ 0x80)` ⇔ unsigned q > 14.
    let threshold = _mm256_set1_epi8((14u8 ^ 0x80) as i8);
    let zero = _mm256_setzero_si256();
    let mut acc = _mm256_setzero_si256();
    while i + 32 <= n {
        // SAFETY: loop bound.
        let v = unsafe { _mm256_loadu_si256(q.as_ptr().add(i) as *const __m256i) };
        let mask = _mm256_cmpgt_epi8(_mm256_xor_si256(v, bias), threshold);
        // AND against the *original* bytes so SAD sums true values (incl. 255).
        let masked = _mm256_and_si256(v, mask);
        let sad = _mm256_sad_epu8(masked, zero); // 4 × u64 partial sums
        acc = _mm256_add_epi64(acc, sad);
        i += 32;
    }
    // Reduce the 4 × u64 lanes.
    let lo = _mm256_extracti128_si256::<0>(acc);
    let hi = _mm256_extracti128_si256::<1>(acc);
    let sum128 = _mm_add_epi64(lo, hi);
    let lo64 = _mm_cvtsi128_si64(sum128) as u64;
    let hi64 = _mm_cvtsi128_si64(_mm_unpackhi_epi64(sum128, sum128)) as u64;
    let mut total: u32 = (lo64 + hi64) as u32;
    // Tail.
    for &x in &q[i..] {
        if x >= 15 {
            total += x as u32;
        }
    }
    total
}

fn write_stats(
    path: &std::path::Path,
    stats: &DupStats,
    read_total: u64,
    written: u64,
    optical_computed: bool,
) -> Result<()> {
    use std::io::Write;
    let mut f = crate::io::BufferedOutput::create(Some(path))?;
    writeln!(f, "COMMAND: kira-bam markdup")?;
    writeln!(f, "READ {read_total}")?;
    writeln!(f, "WRITTEN {written}")?;
    writeln!(f, "EXCLUDED {}", read_total.saturating_sub(stats.examined))?;
    writeln!(f, "EXAMINED {}", stats.examined)?;
    writeln!(f, "PAIRED {}", stats.paired_examined)?;
    writeln!(f, "SINGLE {}", stats.single_examined)?;
    writeln!(f, "DUPLICATE PAIR {}", stats.duplicate_pair)?;
    writeln!(f, "DUPLICATE SINGLE {}", stats.duplicate_single)?;
    writeln!(f, "DUPLICATE TOTAL {}", stats.total_dups())?;
    // Optical duplicates are computed only when the user opts in with `-d`.
    // Without it we report NA rather than a fake `0` that downstream tooling
    // would read as "0 optical duplicates found".
    if optical_computed {
        writeln!(f, "DUPLICATE OPTICAL {}", stats.optical_duplicates)?;
    } else {
        writeln!(f, "DUPLICATE OPTICAL NA (not computed; pass -d to enable)")?;
    }
    f.finish()
}

#[cfg(test)]
mod base_quality_tests {
    use super::*;

    #[test]
    fn empty() {
        assert_eq!(base_quality_sum_bytes(&[]), 0);
    }

    #[test]
    fn below_threshold_excluded() {
        let q = vec![0, 5, 10, 14];
        assert_eq!(base_quality_sum_bytes(&q), 0);
    }

    #[test]
    fn threshold_inclusive() {
        let q = vec![15];
        assert_eq!(base_quality_sum_bytes(&q), 15);
    }

    #[test]
    fn matches_scalar_for_realistic_qualities() {
        // 150-byte read, typical Illumina quality range
        let q: Vec<u8> = (0..150u8).map(|i| (i % 41) + 20).collect();
        let scalar = base_quality_sum_scalar(&q);
        let actual = base_quality_sum_bytes(&q);
        assert_eq!(scalar, actual);
    }

    #[test]
    fn matches_scalar_for_long_random_quality_strings() {
        // Exercise tail handling. Length not a multiple of 32.
        let q: Vec<u8> = (0..255u32).map(|i| ((i * 37 + 1) % 60) as u8).collect();
        let scalar = base_quality_sum_scalar(&q);
        let actual = base_quality_sum_bytes(&q);
        assert_eq!(scalar, actual);
    }

    #[test]
    fn tail_only() {
        let q = vec![20u8; 10]; // < 32, tail-only path
        assert_eq!(base_quality_sum_bytes(&q), 200);
    }

    #[test]
    fn sentinel_0xff_matches_scalar() {
        // The 0xFF "no quality" sentinel is the historical AVX2/scalar divergence:
        // signed cmpgt dropped it, scalar kept it. Pin the behaviour explicitly.
        let q = vec![0xFFu8; 40]; // > 32 so it exercises the vector body + tail
        assert_eq!(base_quality_sum_scalar(&q), base_quality_sum_bytes(&q));
        assert_eq!(base_quality_sum_bytes(&q), 40 * 255);
    }

    proptest::proptest! {
        /// The vectorised path must equal the scalar reference for *every* byte
        /// value 0..=255 and length, so markdup's winner selection is identical
        /// regardless of whether the host CPU has AVX2.
        #[test]
        fn simd_matches_scalar_over_full_u8_domain(
            q in proptest::collection::vec(proptest::num::u8::ANY, 0..600usize)
        ) {
            proptest::prop_assert_eq!(
                base_quality_sum_scalar(&q),
                base_quality_sum_bytes(&q)
            );
        }
    }
}

#[cfg(test)]
mod optical_tests {
    use super::*;

    #[test]
    fn parses_casava_name() {
        let loc = parse_optical_loc(b"EAS139:136:FC706VJ:2:2104:15343:197393").unwrap();
        assert_eq!(loc.x, 15343);
        assert_eq!(loc.y, 197393);
    }

    #[test]
    fn rejects_non_coordinate_name() {
        assert!(parse_optical_loc(b"read1").is_none());
        assert!(parse_optical_loc(b"a:b:c").is_none()); // too few fields
        assert!(parse_optical_loc(b"i:r:fc:1:2104:xx:10").is_none()); // non-numeric x
    }

    #[test]
    fn same_tile_differs_from_other_tile() {
        let a = parse_optical_loc(b"I:1:FC:1:1101:100:100").unwrap();
        let b = parse_optical_loc(b"I:1:FC:1:1101:105:103").unwrap();
        let c = parse_optical_loc(b"I:1:FC:1:2222:100:100").unwrap(); // different tile
        assert_eq!(a.tile, b.tile);
        assert_ne!(a.tile, c.tile);
    }

    #[test]
    fn clusters_within_distance() {
        // a,b within 5px on the same tile → 1 cluster of 2 → 1 optical dup.
        // c is far away → its own cluster, 0 optical.
        let a = parse_optical_loc(b"I:1:FC:1:1101:100:100").unwrap();
        let b = parse_optical_loc(b"I:1:FC:1:1101:103:102").unwrap();
        let c = parse_optical_loc(b"I:1:FC:1:1101:9000:9000").unwrap();
        assert_eq!(count_optical(&[a, b, c], 5), 1); // 3 locs - 2 clusters
        assert_eq!(count_optical(&[a, b], 5), 1);
        assert_eq!(count_optical(&[a, c], 5), 0); // 2 locs - 2 clusters
        assert_eq!(count_optical(&[a], 5), 0);
    }

    /// Full pairwise reference for the pruned [`count_optical`].
    fn count_optical_naive(locs: &[OpticalLoc], d: u32) -> u64 {
        let n = locs.len();
        let mut parent: Vec<usize> = (0..n).collect();
        fn root(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                i = parent[i];
            }
            i
        }
        for i in 0..n {
            for j in (i + 1)..n {
                if locs[i].tile == locs[j].tile
                    && (locs[i].x - locs[j].x).unsigned_abs() <= d
                    && (locs[i].y - locs[j].y).unsigned_abs() <= d
                {
                    let (ri, rj) = (root(&mut parent, i), root(&mut parent, j));
                    if ri != rj {
                        parent[ri] = rj;
                    }
                }
            }
        }
        let clusters = (0..n).filter(|&i| root(&mut parent, i) == i).count();
        (n - clusters) as u64
    }

    #[test]
    fn pruned_clustering_matches_full_pairwise_scan() {
        let mut state = 0x5EED_1234_ABCD_0001u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for case in 0..3000 {
            let n = (next() % 40) as usize;
            // Tight ranges and few tiles, so transitive chains actually form.
            let spread = 1 + (case % 30);
            let tiles = 1 + (case % 3) as u64;
            let locs: Vec<OpticalLoc> = (0..n)
                .map(|_| OpticalLoc {
                    tile: next() % tiles,
                    x: (next() % (spread as u64 * 4)) as i32,
                    y: (next() % (spread as u64 * 4)) as i32,
                })
                .collect();
            for d in [0u32, 1, 3, spread as u32, spread as u32 * 4] {
                assert_eq!(
                    count_optical(&locs, d),
                    count_optical_naive(&locs, d),
                    "n={n} d={d} spread={spread} locs={locs:?}"
                );
            }
        }
    }

    #[test]
    fn distance_is_inclusive_and_per_axis() {
        let a = parse_optical_loc(b"I:1:FC:1:1101:100:100").unwrap();
        let on_edge = parse_optical_loc(b"I:1:FC:1:1101:105:100").unwrap(); // dx=5
        let just_over = parse_optical_loc(b"I:1:FC:1:1101:106:100").unwrap(); // dx=6
        assert_eq!(count_optical(&[a, on_edge], 5), 1);
        assert_eq!(count_optical(&[a, just_over], 5), 0);
    }
}
