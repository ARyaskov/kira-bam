use std::io::Write;

use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;

use crate::cli::CoverageArgs;
use crate::depth::resolve_region;
use crate::io::BufferedOutput;
use crate::io::{BamReader, RecordSource, indexed::IndexedInput};

const ALL_COLUMNS: [&str; 11] = [
    "rname",
    "startpos",
    "endpos",
    "numreads",
    "covbases",
    "coverage",
    "meandepth",
    "meanbaseq",
    "meanmapq",
    "missingbaseq",
    "missingmapq",
];

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum QualityPolicy {
    /// Use raw SAM/BAM values, including the 255 sentinel.
    #[default]
    Samtools,
    /// Exclude missing values from means and show their counts.
    Measured,
}

/// One bit per reference base, packed 64 to a word.
///
/// A byte per base cost ~3.1 GB across a human reference — and the whole
/// reference was allocated up front, `-r` or not. Bits cut that eightfold, and
/// only the contigs actually reported get allocated at all.
#[derive(Default)]
struct CoveredBits {
    words: Vec<u64>,
    /// Bases set so far, counted as they are set rather than by a final scan
    /// over every base of the contig.
    popcount: u64,
}

impl CoveredBits {
    fn with_len(len: usize) -> Self {
        Self {
            words: vec![0u64; len.div_ceil(64)],
            popcount: 0,
        }
    }

    /// Mark the 0-based position `i` covered.
    fn set(&mut self, i: usize) {
        let (word, bit) = (i / 64, i % 64);
        let mask = 1u64 << bit;
        if let Some(w) = self.words.get_mut(word)
            && *w & mask == 0
        {
            *w |= mask;
            self.popcount += 1;
        }
    }
}

#[derive(Default)]
struct RefStats {
    name: String,
    start: usize,
    end: usize,
    numreads: u64,
    covered: CoveredBits,
    sum_depth: u64,
    sum_baseq: u64,
    missing_baseq: u64,
    absent_sequence: u64,
    sum_mapq: u64,
    missing_mapq: u64,
}

pub fn run(args: CoverageArgs) -> Result<()> {
    run_with_policy(args, QualityPolicy::Samtools)
}

pub fn run_with_policy(args: CoverageArgs, policy: QualityPolicy) -> Result<()> {
    let reader = BamReader::open_threaded(&args.input, args.reference.as_deref(), args.threads)
        .context("open input")?;
    let refs: Vec<_> = reader
        .header()
        .reference_sequences()
        .iter()
        .map(|(name, sq)| (name.to_string(), usize::from(sq.length())))
        .collect();
    let mut stats: Vec<Vec<RefStats>> = (0..refs.len()).map(|_| Vec::new()).collect();

    // Pre-populate so refs with zero reads still get a row — but only the ones
    // `-r` asks for. Allocating a bitmap for every contig regardless meant a
    // single-region run still paid for the whole genome.
    let spans: Vec<_> = if args.regions.is_empty() {
        refs.iter()
            .enumerate()
            .map(|(tid, (_, len))| (tid, 1, *len))
            .collect()
    } else {
        args.regions
            .iter()
            .map(|spec| resolve_region(spec, &refs))
            .collect::<Result<_>>()?
    };
    let indexed = if args.regions.is_empty() {
        None
    } else {
        IndexedInput::open_spans(&args.input, &spans)?
    };
    let mut source: Box<dyn RecordSource> = match indexed {
        Some(source) => Box::new(source),
        None => Box::new(reader),
    };
    for (tid, start, end) in spans {
        stats[tid].push(RefStats {
            name: refs[tid].0.clone(),
            start,
            end,
            covered: CoveredBits::with_len(end - start + 1),
            ..Default::default()
        });
    }

    let region_order: Vec<Vec<_>> = stats
        .iter()
        .map(|regions| {
            let mut indices: Vec<_> = (0..regions.len()).collect();
            indices.sort_unstable_by_key(|&i| regions[i].start);
            let mut max_end = 0;
            indices
                .into_iter()
                .map(|i| {
                    max_end = max_end.max(regions[i].end);
                    (i, max_end)
                })
                .collect()
        })
        .collect();

    let mut rec = RecordBuf::default();
    while source.read_record_buf(&mut rec)? {
        let flags = u16::from(rec.flags());
        if flags & 0x704 != 0 {
            continue;
        }
        if crate::quality::mapq(&rec) < args.min_mapq {
            continue;
        }
        let tid = match rec.reference_sequence_id() {
            Some(t) => t,
            None => continue,
        };
        let start = match rec.alignment_start() {
            Some(p) => usize::from(p),
            None => continue,
        };
        // Absent when `-r` excluded this contig.
        let Some(regions) = stats.get_mut(tid) else {
            continue;
        };
        let end = rec.alignment_end().map(usize::from).unwrap_or(start);
        let order = &region_order[tid];
        let first = order.partition_point(|&(_, max_end)| max_end < start);
        for &(index, _) in &order[first..] {
            let st = &mut regions[index];
            if st.start > end {
                break;
            }
            if start <= st.end {
                accumulate(st, &rec, start, args.min_baseq);
            }
        }
    }

    write_rows(&args, stats.iter().flatten(), policy)
}

fn accumulate(st: &mut RefStats, rec: &RecordBuf, start: usize, min_baseq: u8) {
    st.numreads += 1;
    let mapq = crate::quality::mapq(rec);
    st.sum_mapq += u64::from(mapq);
    st.missing_mapq += u64::from(mapq == crate::quality::MISSING);

    // CIGAR-aware per-base accounting. Only M/=/X positions are covered, and
    // each read base's quality is matched to the reference position it
    // actually aligns to. The previous code iterated the [start,end] span and
    // pulled qualities positionally, which (a) counted deletions and N-skips
    // (introns) as covered and (b) mis-assigned base qualities across any
    // indel. -Q now excludes low-quality bases from depth too, matching
    // samtools coverage semantics.
    let quals = rec.quality_scores().as_ref();
    let mut ref_pos = start;
    let mut read_idx = 0usize;
    for op in rec.cigar().as_ref().iter() {
        let kind = op.kind();
        let len = op.len();
        let cons_ref = kind.consumes_reference();
        let cons_read = kind.consumes_read();
        if cons_ref && cons_read {
            for pos in ref_pos.max(st.start)..=(ref_pos + len - 1).min(st.end) {
                let index = read_idx + pos - ref_pos;
                if index >= rec.sequence().as_ref().len() {
                    // With SEQ=* there is no QUAL byte, even a sentinel.
                    // samtools counts the span but omits it from meanbaseq.
                    st.covered.set(pos - st.start);
                    st.sum_depth += 1;
                    st.absent_sequence += 1;
                    continue;
                }
                let q = crate::quality::base(quals, index);
                if q >= min_baseq {
                    st.covered.set(pos - st.start);
                    st.sum_depth += 1;
                    st.sum_baseq += q as u64;
                    st.missing_baseq += u64::from(q == crate::quality::MISSING);
                }
            }
        }
        if cons_ref {
            ref_pos += len;
        }
        if cons_read {
            read_idx += len;
        }
    }
}

fn write_rows<'a>(
    args: &CoverageArgs,
    rows: impl Iterator<Item = &'a RefStats>,
    policy: QualityPolicy,
) -> Result<()> {
    let columns = parse_columns(args.columns.as_deref(), policy)?;
    let mut out = BufferedOutput::create(args.output.as_deref())?;

    if !args.no_header {
        let header_line = columns
            .iter()
            .map(|c| format!("#{c}"))
            .collect::<Vec<_>>()
            .join("\t");
        writeln!(out, "{header_line}")?;
    }

    for st in rows {
        // Maintained as bases are marked, rather than an O(contig length) scan
        // per row at the end.
        let covbases: u64 = st.covered.popcount;
        let length = (st.end - st.start + 1) as f64;
        let coverage_pct = 100.0 * covbases as f64 / length;
        let meandepth = st.sum_depth as f64 / length;
        // Filtering always uses the same raw values. Reporting measured
        // means must not change the set of reads or bases being summarized.
        let mean = |sum: u64, count: u64, missing: u64| {
            let (sum, count) = if policy == QualityPolicy::Measured {
                if count == missing {
                    return "NA".to_owned();
                }
                (
                    sum - missing * u64::from(crate::quality::MISSING),
                    count - missing,
                )
            } else {
                (sum, count)
            };
            format!("{:.4}", sum as f64 / count.max(1) as f64)
        };
        let cells: Vec<String> = columns
            .iter()
            .map(|c| match *c {
                "rname" => st.name.clone(),
                "startpos" => st.start.to_string(),
                "endpos" => st.end.to_string(),
                "numreads" => st.numreads.to_string(),
                "covbases" => covbases.to_string(),
                "coverage" => format!("{coverage_pct:.4}"),
                "meandepth" => format!("{meandepth:.4}"),
                "meanbaseq" => mean(
                    st.sum_baseq,
                    st.sum_depth - st.absent_sequence,
                    st.missing_baseq,
                ),
                "meanmapq" => mean(st.sum_mapq, st.numreads, st.missing_mapq),
                "missingbaseq" => (st.missing_baseq + st.absent_sequence).to_string(),
                "missingmapq" => st.missing_mapq.to_string(),
                _ => String::new(),
            })
            .collect();
        writeln!(out, "{}", cells.join("\t"))?;
    }
    out.finish()
}

fn parse_columns(spec: Option<&str>, policy: QualityPolicy) -> Result<Vec<&'static str>> {
    match spec {
        None if policy == QualityPolicy::Samtools => Ok(ALL_COLUMNS[..9].to_vec()),
        None => Ok(ALL_COLUMNS.to_vec()),
        Some(s) => {
            let mut out: Vec<&'static str> = Vec::new();
            for c in s.split(',') {
                let c = c.trim();
                if let Some(&matched) = ALL_COLUMNS.iter().find(|x| **x == c) {
                    out.push(matched);
                } else {
                    anyhow::bail!("unknown column {c:?}; valid: {}", ALL_COLUMNS.join(","));
                }
            }
            Ok(out)
        }
    }
}
