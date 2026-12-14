use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record::{Flags, MappingQuality};
use noodles_sam::alignment::record_buf::data::field::Value;

use crate::cli::FixmateArgs;
use crate::io::{BamReader, BamWriter, PgInfo, RecordPolicy, RecordWriter, append_pg};
use crate::types::OutputFormat;

const MATE_SCORE: Tag = Tag::new(b'm', b's');
const TEMPLATE_CIGAR: Tag = Tag::new(b'c', b't');

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Profile {
    #[default]
    Default,
    /// Retain samtools' handling of stale pairing flags and missing QUAL.
    Samtools,
}

/// Reject input whose mates are not adjacent.
///
/// Grouping below is positional. On a coordinate-sorted file every run is one
/// record, so every read takes the singleton branch and loses its mate
/// fields.
fn check_query_grouped(header: &noodles_sam::Header, force: bool) -> Result<()> {
    use noodles_sam::header::record::value::map::header::{group_order, sort_order, tag};

    let hd = header.header();
    let field = |t| {
        hd.and_then(|h| h.other_fields().get(&t))
            .map(|v| v.to_vec())
    };
    let so = field(tag::SORT_ORDER);
    let go = field(tag::GROUP_ORDER);
    if so.as_deref() == Some(sort_order::QUERY_NAME) || go.as_deref() == Some(group_order::QUERY) {
        return Ok(());
    }
    let found = so
        .as_deref()
        .or(go.as_deref())
        .map(|v| String::from_utf8_lossy(v).into_owned())
        .unwrap_or_else(|| "unspecified".to_string());
    if force {
        eprintln!(
            "[kira-bam fixmate] warning: header says {found}, not queryname/query-grouped; \
             proceeding because --assume-query-grouped was given"
        );
        return Ok(());
    }
    anyhow::bail!(
        "fixmate needs the two mates of a template adjacent, but the header says {found}.\n\
         Run `kira-bam collate` or `kira-bam sort -n` first, or pass \
         --assume-query-grouped if the file is grouped but unlabelled."
    )
}

pub fn run(args: FixmateArgs) -> Result<()> {
    run_with_policy(args, RecordPolicy::Strict)
}

pub fn run_with_policy(args: FixmateArgs, policy: RecordPolicy) -> Result<()> {
    run_with_profile(args, policy, Profile::Default)
}

pub fn run_with_profile(args: FixmateArgs, policy: RecordPolicy, profile: Profile) -> Result<()> {
    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input")?;
    let mut header = reader.header().clone();
    check_query_grouped(&header, args.assume_query_grouped)?;
    append_pg(&mut header, &PgInfo::new("fixmate", !args.no_pg))?;

    let fmt = if args.uncompressed {
        OutputFormat::UncompressedBam
    } else {
        OutputFormat::Bam
    };
    let mut writer = BamWriter::create_threaded(Some(&args.output), header, fmt, args.threads)?;
    writer.write_header()?;

    // `Option` rather than "empty means no group": a record may legitimately
    // carry an empty name, and conflating the two made the sentinel depend on
    // the data.
    let mut current_qname: Option<Vec<u8>> = None;
    let mut group: Vec<RecordBuf> = Vec::new();
    let mut rec = RecordBuf::default();
    let mut records = RecordWriter::new(policy);

    while reader.read_record_buf(&mut rec)? {
        let q: Vec<u8> = rec.name().map(|n| n.to_vec()).unwrap_or_default();
        if current_qname.as_ref().is_some_and(|c| *c != q) {
            flush_group(&mut group, &mut writer, &args, profile, &mut records)?;
        }
        current_qname = Some(q);
        // The reader refills `rec` each round, so the group can take ownership
        // instead of cloning every record.
        group.push(std::mem::take(&mut rec));
    }
    if !group.is_empty() {
        flush_group(&mut group, &mut writer, &args, profile, &mut records)?;
    }
    writer.finish()?;
    records.report("fixmate");
    Ok(())
}

fn flush_group(
    group: &mut Vec<RecordBuf>,
    writer: &mut BamWriter,
    args: &FixmateArgs,
    profile: Profile,
    records: &mut RecordWriter,
) -> Result<()> {
    let mut primary = Vec::new();
    let mut by_segment = [None; 2];
    for (i, record) in group.iter_mut().enumerate() {
        normalize_unmapped(record);
        let flags = record.flags();
        if !flags.intersects(Flags::SECONDARY | Flags::SUPPLEMENTARY) {
            primary.push(i);
            by_segment[usize::from(flags.is_last_segment())] = Some(i);
        }
    }

    // With extra primaries samtools syncs each one against the first.
    // Only reproduce that ambiguous pairing in the compatibility profile.
    let resolve = primary.len() <= 2 || profile == Profile::Samtools;
    if resolve && let Some((&first, others)) = primary.split_first() {
        if others.is_empty() {
            clear_missing_mate(&mut group[first], profile);
        }
        for &other in others {
            let (a, b) = two_records(group, first, other);
            fix_mate_pair(a, b, args, profile)?;
        }
    }

    // Supplementary alignments point to the opposite segment's primary.
    // Preserve their own TLEN and do not generate template CIGAR or ms tags.
    if resolve {
        for i in 0..group.len() {
            let flags = group[i].flags();
            if flags.contains(Flags::SEGMENTED | Flags::SUPPLEMENTARY)
                && let Some(mate) = by_segment[usize::from(!flags.is_last_segment())]
            {
                let (record, mate) = two_records(group, i, mate);
                sync_mate(record, mate, profile);
            }
        }
    }

    for r in group.drain(..) {
        if args.remove_unpaired && r.flags().intersects(Flags::UNMAPPED | Flags::SECONDARY) {
            records.filtered();
            continue;
        }
        records.write(writer, &r)?;
    }
    Ok(())
}

fn two_records(group: &mut [RecordBuf], a: usize, b: usize) -> (&mut RecordBuf, &mut RecordBuf) {
    if a < b {
        let (left, right) = group.split_at_mut(b);
        (&mut left[a], &mut right[0])
    } else {
        let (left, right) = group.split_at_mut(a);
        (&mut right[0], &mut left[b])
    }
}

fn normalize_unmapped(record: &mut RecordBuf) {
    if !record.flags().is_unmapped() {
        return;
    }
    *record.mapping_quality_mut() = Some(MappingQuality::MIN);
    record.cigar_mut().as_mut().clear();
    if record.reference_sequence_id().is_none() {
        *record.alignment_start_mut() = None;
    }
    for tag in [
        Tag::EDIT_DISTANCE,
        Tag::MISMATCHED_POSITIONS,
        Tag::new(b'C', b'G'),
        Tag::new(b'S', b'M'),
    ] {
        record.data_mut().remove(&tag);
    }
}

fn clear_missing_mate(record: &mut RecordBuf, profile: Profile) {
    *record.mate_reference_sequence_id_mut() = None;
    *record.mate_alignment_start_mut() = None;
    *record.template_length_mut() = 0;
    let flags = record.flags_mut();
    flags.remove(Flags::MATE_REVERSE_COMPLEMENTED | Flags::PROPERLY_SEGMENTED);
    if profile == Profile::Default {
        if flags.is_segmented() {
            flags.insert(Flags::MATE_UNMAPPED);
        }
        for tag in [
            Tag::MATE_CIGAR,
            Tag::MATE_MAPPING_QUALITY,
            MATE_SCORE,
            TEMPLATE_CIGAR,
        ] {
            record.data_mut().remove(&tag);
        }
    }
}

fn sync_mate(record: &mut RecordBuf, mate: &RecordBuf, profile: Profile) {
    *record.mate_reference_sequence_id_mut() = mate.reference_sequence_id();
    *record.mate_alignment_start_mut() = mate.alignment_start();
    let mate_unmapped = mate.flags().is_unmapped();
    let flags = record.flags_mut();
    flags.set(
        Flags::MATE_REVERSE_COMPLEMENTED,
        mate.flags().is_reverse_complemented(),
    );
    if mate_unmapped || profile == Profile::Default {
        flags.set(Flags::MATE_UNMAPPED, mate_unmapped);
    }
    if !mate_unmapped {
        let mq = mate.mapping_quality().map_or(255, u8::from);
        record
            .data_mut()
            .insert(Tag::MATE_MAPPING_QUALITY, Value::UInt8(mq));
    } else if profile == Profile::Default {
        record.data_mut().remove(&Tag::MATE_MAPPING_QUALITY);
    }
    if !mate_unmapped || !record.flags().is_unmapped() {
        let cigar = format_cigar(mate);
        let cigar = if cigar.is_empty() { "*".into() } else { cigar };
        record
            .data_mut()
            .insert(Tag::MATE_CIGAR, Value::String(cigar.into()));
    } else if profile == Profile::Default {
        record.data_mut().remove(&Tag::MATE_CIGAR);
    }
}

fn fix_mate_pair(
    a: &mut RecordBuf,
    b: &mut RecordBuf,
    args: &FixmateArgs,
    profile: Profile,
) -> Result<()> {
    let a_unmap = a.flags().is_unmapped();
    let b_unmap = b.flags().is_unmapped();
    let a_reverse = a.flags().is_reverse_complemented();
    let b_reverse = b.flags().is_reverse_complemented();
    // Place an unmapped record next to its mapped mate after coordinate sort.
    if a_unmap && !b_unmap {
        *a.reference_sequence_id_mut() = b.reference_sequence_id();
        *a.alignment_start_mut() = b.alignment_start();
    } else if b_unmap && !a_unmap {
        *b.reference_sequence_id_mut() = a.reference_sequence_id();
        *b.alignment_start_mut() = a.alignment_start();
    }
    a.flags_mut().insert(Flags::SEGMENTED);
    b.flags_mut().insert(Flags::SEGMENTED);
    sync_mate(a, b, profile);
    sync_mate(b, a, profile);

    let same_ref = a.reference_sequence_id() == b.reference_sequence_id()
        && a.reference_sequence_id().is_some();
    let boundaries = if same_ref && !a_unmap && !b_unmap {
        five_prime_boundary(a, a_reverse).zip(five_prime_boundary(b, b_reverse))
    } else {
        None
    };
    let (a_len, b_len, inward) = if let Some((a5, b5)) = boundaries {
        let delta = b5 - a5;
        let a_len = i32::try_from(delta).context("template length exceeds the BAM range")?;
        let b_len = i32::try_from(-delta).context("template length exceeds the BAM range")?;
        // samtools orders the ends by their 5' boundaries and keeps input
        // order on ties. POS cannot decide orientation for overlapping reads.
        let inward = if a5 <= b5 {
            !a_reverse && b_reverse
        } else {
            !b_reverse && a_reverse
        };
        (a_len, b_len, inward)
    } else {
        (0, 0, false)
    };

    // Geometry can invalidate an aligner's proper-pair decision. It cannot
    // establish one without the aligner's library and insert size model.
    if !inward {
        a.flags_mut().remove(Flags::PROPERLY_SEGMENTED);
        b.flags_mut().remove(Flags::PROPERLY_SEGMENTED);
    }
    if args.remove_unpaired && b_unmap {
        a.flags_mut().remove(Flags::MATE_REVERSE_COMPLEMENTED);
    }
    if args.remove_unpaired && a_unmap {
        b.flags_mut().remove(Flags::MATE_REVERSE_COMPLEMENTED);
    }

    let mate_unmapped = a.flags().is_mate_unmapped() || b.flags().is_mate_unmapped();
    *a.template_length_mut() = if mate_unmapped { 0 } else { a_len };
    *b.template_length_mut() = if mate_unmapped { 0 } else { b_len };

    if args.add_mc_ms {
        let a_ms = quality_sum_filtered(a, profile);
        let b_ms = quality_sum_filtered(b, profile);
        a.data_mut().insert(MATE_SCORE, Value::UInt32(b_ms));
        b.data_mut().insert(MATE_SCORE, Value::UInt32(a_ms));
    }
    if args.recompute_cigar {
        if same_ref && !a_unmap && !b_unmap {
            write_template_cigar(a, b);
        } else if profile == Profile::Default {
            a.data_mut().remove(&TEMPLATE_CIGAR);
            b.data_mut().remove(&TEMPLATE_CIGAR);
        }
    }
    Ok(())
}

/// Left or right boundary of the zero-based half-open alignment interval.
fn five_prime_boundary(rec: &RecordBuf, reverse: bool) -> Option<i64> {
    let start = i64::try_from(usize::from(rec.alignment_start()?)).ok()? - 1;
    if reverse {
        let span = i64::try_from(rec.alignment_span().unwrap_or(1)).ok()?;
        start.checked_add(span)
    } else {
        Some(start)
    }
}

fn write_template_cigar(a: &mut RecordBuf, b: &mut RecordBuf) {
    let (left, right) = if a.alignment_start() <= b.alignment_start() {
        (a, b)
    } else {
        (b, a)
    };
    let Some((left_end, right_start)) = left.alignment_end().zip(right.alignment_start()) else {
        return;
    };
    let prefix = |rec: &RecordBuf| {
        let flags = rec.flags();
        (
            if flags.is_first_segment() { '1' } else { '2' },
            if flags.is_reverse_complemented() {
                'R'
            } else {
                'F'
            },
        )
    };
    let (ls, lstrand) = prefix(left);
    let (rs, rstrand) = prefix(right);
    let gap = right_start.get() as i64 - 1 - left_end.get() as i64;
    let ct = format!(
        "{ls}{lstrand}{}{gap}T{rs}{rstrand}{}",
        format_cigar(left),
        format_cigar(right)
    );
    left.data_mut()
        .insert(TEMPLATE_CIGAR, Value::String(ct.into()));
    right.data_mut().remove(&TEMPLATE_CIGAR);
}

fn format_cigar(rec: &RecordBuf) -> String {
    use noodles_sam::alignment::record::cigar::op::Kind;
    let mut s = String::new();
    for op in rec.cigar().as_ref().iter() {
        let c = match op.kind() {
            Kind::Match => 'M',
            Kind::Insertion => 'I',
            Kind::Deletion => 'D',
            Kind::Skip => 'N',
            Kind::SoftClip => 'S',
            Kind::HardClip => 'H',
            Kind::Pad => 'P',
            Kind::SequenceMatch => '=',
            Kind::SequenceMismatch => 'X',
        };
        use std::fmt::Write;
        let _ = write!(s, "{}{}", op.len(), c);
    }
    s
}

fn quality_sum_filtered(rec: &RecordBuf, profile: Profile) -> u32 {
    let qualities = rec.quality_scores().as_ref();
    if profile == Profile::Samtools && qualities.is_empty() {
        // BAM encodes an absent QUAL vector with one 255 sentinel per base.
        return (rec.sequence().as_ref().len() as u32).wrapping_mul(u32::from(u8::MAX));
    }
    qualities
        .iter()
        .filter(|&&q| q >= 15 && (q != u8::MAX || profile == Profile::Samtools))
        .fold(0u32, |sum, &q| sum.wrapping_add(u32::from(q)))
}
