use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};
use noodles_bam as bam;
use noodles_core::Region;
use noodles_sam::alignment::RecordBuf;

use crate::cli::ViewArgs;
use crate::io::{
    BamReader, BamWriter, BufferedOutput, PgInfo, RecordPolicy, RecordSummary, RecordWriter,
    WriteOptions, append_pg, default_index_path, ensure_distinct_output,
};
use crate::types::OutputFormat;

/// `sort`'s thread-to-worker convention for BAM output: leave one core for the
/// producing thread, clamp the BGZF deflate pool at 8. Applied to every `view`
/// BAM write site. Other streaming paths can use the pool for decompression.
fn compression_workers(threads: usize) -> usize {
    threads.saturating_sub(1).clamp(1, 8)
}

pub fn run(args: ViewArgs) -> Result<()> {
    run_with_policy(args, RecordPolicy::Strict)
}

pub fn run_with_policy(mut args: ViewArgs, policy: RecordPolicy) -> Result<()> {
    let mut records = RecordWriter::new(policy);
    let fmt = resolve_fmt(&args);
    let opts = WriteOptions {
        compression_workers: compression_workers(args.threads),
        compression_level: None,
    };

    let index = if args.customized_index {
        anyhow::ensure!(
            args.regions.len() >= 2,
            "-X requires an index path and at least one region"
        );
        Some(std::path::PathBuf::from(args.regions.remove(0)))
    } else {
        None
    };
    if let Some(output) = args.output.as_deref().filter(|p| *p != Path::new("-")) {
        if args.input != Path::new("-") {
            ensure_distinct_output(&args.input, output)?;
        }
        if let Some(reference) = &args.reference {
            ensure_distinct_output(reference, output)?;
        }
        if let Some(index) = &index {
            ensure_distinct_output(index, output)?;
        } else if !args.regions.is_empty() {
            for csi in [false, true] {
                let path = default_index_path(&args.input, csi);
                if path.try_exists()? {
                    ensure_distinct_output(&path, output)?;
                }
            }
        }
    }
    if args.regions.is_empty() {
        return run_streaming(args, fmt, opts, &mut records);
    }
    run_regions(args, fmt, opts, index.as_deref(), &mut records)
}

fn resolve_fmt(args: &ViewArgs) -> OutputFormat {
    if args.cram {
        OutputFormat::Cram
    } else if args.uncompressed {
        OutputFormat::UncompressedBam
    } else if args.bam {
        OutputFormat::Bam
    } else if args.sam {
        OutputFormat::Sam
    } else {
        match &args.output {
            Some(p) => OutputFormat::from_path_ext(p),
            None => OutputFormat::Sam,
        }
    }
}

fn run_streaming(
    args: ViewArgs,
    fmt: OutputFormat,
    opts: WriteOptions,
    records: &mut RecordWriter,
) -> Result<()> {
    let read_workers = if args.count || !matches!(fmt, OutputFormat::Bam) {
        opts.compression_workers
    } else {
        0
    };
    let mut reader = BamReader::open_threaded(&args.input, args.reference.as_deref(), read_workers)
        .context("open input")?;
    let mut header = reader.header().clone();
    let exclude = resolve_exclude_regions(&args.exclude_regions, &header)?;
    append_pg(&mut header, &PgInfo::new("view", !args.no_pg))?;

    if args.count {
        return count_only_stream(&mut reader, &args, &exclude);
    }

    let mut writer = BamWriter::create_with_options(
        args.output.as_deref(),
        header,
        fmt,
        args.reference.as_deref(),
        opts,
    )
    .context("create output")?;

    let want_header = matches!(
        fmt,
        OutputFormat::Bam | OutputFormat::UncompressedBam | OutputFormat::Cram
    ) || args.with_header
        || args.header_only;
    if want_header {
        writer.write_header()?;
    }
    if args.header_only {
        writer.finish()?;
        return Ok(());
    }

    let mut rec = crate::io::Record::default();
    while reader.read_record_buf(&mut rec)? {
        if !pass_filters(&rec, &args, &exclude) {
            records.filtered();
            continue;
        }
        if args.drop_tags {
            rec.data_mut().clear();
        }
        records.write(&mut writer, &rec)?;
    }
    writer.finish()?;
    records.report("view");
    Ok(())
}

fn run_regions(
    args: ViewArgs,
    fmt: OutputFormat,
    opts: WriteOptions,
    index: Option<&std::path::Path>,
    records: &mut RecordWriter,
) -> Result<()> {
    anyhow::ensure!(
        args.input != std::path::Path::new("-"),
        "region queries require a seekable indexed BAM"
    );
    let builder = bam::io::indexed_reader::Builder::default();
    let builder = match index {
        Some(path) => match bam::bai::fs::read(path) {
            Ok(index) => builder.set_index(index),
            Err(bai_error) => {
                builder.set_index(noodles_csi::fs::read(path).with_context(|| {
                    format!(
                        "read BAI or CSI index {} (BAI: {bai_error})",
                        path.display()
                    )
                })?)
            }
        },
        None => builder,
    };
    let mut idx_reader = builder
        .build_from_path(&args.input)
        .context("open indexed BAM (region query needs .bai or .csi)")?;
    let mut header = idx_reader.read_header().context("read indexed header")?;
    let exclude = resolve_exclude_regions(&args.exclude_regions, &header)?;
    append_pg(&mut header, &PgInfo::new("view", !args.no_pg))?;

    if args.count {
        let mut n: u64 = 0;
        for spec in &args.regions {
            n += count_region(&mut idx_reader, &header, spec, &args, &exclude)?;
        }
        return write_count(&args, n);
    }

    let mut writer = BamWriter::create_with_options(
        args.output.as_deref(),
        header.clone(),
        fmt,
        args.reference.as_deref(),
        opts,
    )
    .context("create output")?;
    let want_header = matches!(
        fmt,
        OutputFormat::Bam | OutputFormat::UncompressedBam | OutputFormat::Cram
    ) || args.with_header
        || args.header_only;
    if want_header {
        writer.write_header()?;
    }
    if args.header_only {
        writer.finish()?;
        return Ok(());
    }

    let mut emit = |buf: &mut RecordBuf| -> Result<()> {
        if !pass_filters(buf, &args, &exclude) {
            records.filtered();
            return Ok(());
        }
        if args.drop_tags {
            buf.data_mut().clear();
        }
        records.write(&mut writer, buf)
    };
    for spec in &args.regions {
        if spec == "*" {
            for rec_result in idx_reader.query_unmapped().context("query unmapped")? {
                let rec = rec_result.context("read unmapped record")?;
                let mut buf = RecordBuf::try_from_alignment_record(&header, &rec)?;
                emit(&mut buf)?;
            }
        } else {
            let region: Region = spec
                .parse()
                .map_err(|e| anyhow::anyhow!("bad region {spec:?}: {e:?}"))?;
            let query = idx_reader
                .query(&header, &region)
                .with_context(|| format!("query {spec}"))?;
            for rec_result in query.records() {
                let rec = rec_result.context("read region record")?;
                let mut buf = RecordBuf::try_from_alignment_record(&header, &rec)?;
                emit(&mut buf)?;
            }
        }
    }
    writer.finish()?;
    records.report("view");
    Ok(())
}

fn count_only_stream(
    reader: &mut BamReader,
    args: &ViewArgs,
    exclude: &[ExcludeRegion],
) -> Result<()> {
    let mut n: u64 = 0;
    if !exclude.is_empty() {
        // `-v` needs the alignment end, hence the CIGAR.
        let mut rec = crate::io::Record::default();
        while reader.read_record_buf(&mut rec)? {
            if pass_filters(&rec, args, exclude) {
                n += 1;
            }
        }
    } else {
        let mut rec = RecordSummary::default();
        while reader.read_summary(&mut rec)? {
            if summary_passes(&rec, args) {
                n += 1;
            }
        }
    }
    write_count(args, n)
}

fn write_count(args: &ViewArgs, count: u64) -> Result<()> {
    let mut output = BufferedOutput::create(args.output.as_deref())?;
    writeln!(output, "{count}")?;
    output.finish()
}

/// The flag and MAPQ half of [`pass_filters`]. Region exclusion is excluded: it
/// needs an alignment end, which the summary does not carry.
fn summary_passes(rec: &RecordSummary, args: &ViewArgs) -> bool {
    if args.require_flags != 0 && (rec.flags & args.require_flags) != args.require_flags {
        return false;
    }
    if args.filter_flags != 0 && (rec.flags & args.filter_flags) != 0 {
        return false;
    }
    match rec.mapping_quality {
        Some(mapq) if mapq < args.min_mapq => false,
        None if args.min_mapq > 0 => false,
        _ => true,
    }
}

fn count_region<R>(
    reader: &mut bam::io::IndexedReader<R>,
    header: &noodles_sam::Header,
    spec: &str,
    args: &ViewArgs,
    exclude: &[ExcludeRegion],
) -> Result<u64>
where
    R: noodles_bgzf::io::BufRead + noodles_bgzf::io::Seek,
{
    let mut n: u64 = 0;
    // Counting needs the flags, MAPQ and span only. Building a `RecordBuf` per
    // record also decoded the name, CIGAR, sequence, qualities and tags — all
    // of it thrown away a line later.
    if spec == "*" {
        for rec_result in reader.query_unmapped()? {
            let rec = rec_result?;
            if raw_passes(&rec, args, exclude)? {
                n += 1;
            }
        }
    } else {
        let region: Region = spec
            .parse()
            .map_err(|e| anyhow::anyhow!("bad region {spec:?}: {e:?}"))?;
        let query = reader.query(header, &region)?;
        for rec_result in query.records() {
            let rec = rec_result?;
            if raw_passes(&rec, args, exclude)? {
                n += 1;
            }
        }
    }
    Ok(n)
}

/// [`pass_filters`] against an undecoded BAM record.
fn raw_passes(rec: &bam::Record, args: &ViewArgs, exclude: &[ExcludeRegion]) -> Result<bool> {
    use noodles_sam::alignment::Record as _;

    let flags = u16::from(rec.flags());
    if args.require_flags != 0 && (flags & args.require_flags) != args.require_flags {
        return Ok(false);
    }
    if args.filter_flags != 0 && (flags & args.filter_flags) != 0 {
        return Ok(false);
    }
    match rec.mapping_quality() {
        Some(mapq) if u8::from(mapq) < args.min_mapq => return Ok(false),
        None if args.min_mapq > 0 => return Ok(false),
        _ => {}
    }
    if exclude.is_empty() {
        return Ok(true);
    }
    let (Some(tid), Some(start)) = (
        rec.reference_sequence_id().transpose()?,
        rec.alignment_start().transpose()?,
    ) else {
        // Unplaced records overlap no region.
        return Ok(true);
    };
    let r_start = usize::from(start) as u64;
    let r_end = rec
        .alignment_end()
        .transpose()?
        .map(|p| usize::from(p) as u64)
        .unwrap_or(r_start);
    let excluded = exclude
        .iter()
        .any(|r| r.tid == tid && r_end >= r.start && r_start <= r.end);
    Ok(!excluded)
}

/// A `-v` exclusion resolved against the header: reference id plus a 1-based
/// inclusive span.
#[derive(Clone, Copy, Debug)]
struct ExcludeRegion {
    tid: usize,
    start: u64,
    end: u64,
}

/// Parse `chr`, `chr:start` or `chr:start-end` against `header`. An unknown name
/// is an error, not a filter that silently matches nothing.
fn resolve_exclude_regions(
    specs: &[String],
    header: &noodles_sam::Header,
) -> Result<Vec<ExcludeRegion>> {
    let mut out = Vec::with_capacity(specs.len());
    for spec in specs {
        let (name, range) = match spec.rsplit_once(':') {
            Some((name, range)) => (name, Some(range)),
            None => (spec.as_str(), None),
        };
        let tid = header
            .reference_sequences()
            .get_index_of(name.as_bytes())
            .with_context(|| format!("-v {spec}: no reference sequence named {name:?}"))?;
        let (start, end) = match range {
            None => (1, u64::MAX),
            Some(range) => {
                let parse = |s: &str, what: &str| -> Result<u64> {
                    s.replace(',', "")
                        .parse::<u64>()
                        .with_context(|| format!("-v {spec}: bad {what}"))
                };
                match range.split_once('-') {
                    Some((a, b)) if !b.is_empty() => (parse(a, "start")?, parse(b, "end")?),
                    Some((a, _)) => (parse(a, "start")?, u64::MAX),
                    None => (parse(range, "start")?, u64::MAX),
                }
            }
        };
        out.push(ExcludeRegion { tid, start, end });
    }
    Ok(out)
}

fn pass_filters(rec: &crate::io::Record, args: &ViewArgs, exclude: &[ExcludeRegion]) -> bool {
    let flags = u16::from(rec.flags());
    if args.require_flags != 0 && (flags & args.require_flags) != args.require_flags {
        return false;
    }
    if args.filter_flags != 0 && (flags & args.filter_flags) != 0 {
        return false;
    }
    if let Some(mapq) = rec.mapping_quality() {
        if u8::from(mapq) < args.min_mapq {
            return false;
        }
    } else if args.min_mapq > 0 {
        return false;
    }
    exclude.is_empty() || !record_excluded(rec, exclude)
}

/// Does the record overlap any `-v` region? Unplaced records never do.
fn record_excluded(rec: &crate::io::Record, exclude: &[ExcludeRegion]) -> bool {
    let Some(tid) = rec.reference_sequence_id() else {
        return false;
    };
    let Some(start) = rec.alignment_start() else {
        return false;
    };
    let r_start = usize::from(start) as u64;
    let r_end = rec
        .alignment_end()
        .map(|p| usize::from(p) as u64)
        .unwrap_or(r_start);
    exclude
        .iter()
        .any(|r| r.tid == tid && r_end >= r.start && r_start <= r.end)
}

#[cfg(test)]
mod threads_tests {
    use super::*;
    use crate::io::BamReader;
    use noodles_core::Position;
    use noodles_sam::Header;
    use noodles_sam::alignment::record::Flags;
    use noodles_sam::alignment::record::cigar::Op;
    use noodles_sam::alignment::record::cigar::op::Kind;
    use noodles_sam::alignment::record_buf::{Cigar, QualityScores, Sequence};
    use noodles_sam::header::record::value::{Map, map::ReferenceSequence};
    use std::num::NonZeroUsize;

    /// String together with `sort`'s `threads - 1, clamp 1..=8` convention.
    #[test]
    fn threads_map_to_bgzf_workers_like_sort() {
        assert_eq!(compression_workers(0), 1);
        assert_eq!(compression_workers(1), 1);
        assert_eq!(compression_workers(4), 3);
        assert_eq!(compression_workers(100), 8);
    }

    /// The option mapping actually reaches a real BGZF writer: a multi-worker
    /// BAM round trip must lose nothing.
    #[test]
    fn threaded_bam_output_round_trips() {
        let len = NonZeroUsize::try_from(1_000).unwrap();
        let header = Header::builder()
            .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(len))
            .build();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.bam");

        let mut w = BamWriter::create_with_options(
            Some(&path),
            header.clone(),
            OutputFormat::Bam,
            None::<&std::path::Path>,
            WriteOptions {
                compression_workers: 3,
                compression_level: None,
            },
        )
        .unwrap();
        w.write_header().unwrap();
        for i in 0..64 {
            let rec = RecordBuf::builder()
                .set_name(format!("r{i}"))
                .set_flags(Flags::default())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(i + 1).unwrap())
                .set_cigar(Cigar::from(vec![Op::new(Kind::Match, 4)]))
                .set_sequence(Sequence::from(b"ACGT".to_vec()))
                .set_quality_scores(QualityScores::from(vec![30u8; 4]))
                .build();
            w.write_record_buf(&rec).unwrap();
        }
        w.finish().unwrap();

        let mut reader = BamReader::open(&path).unwrap();
        let mut rec = RecordBuf::default();
        let mut n = 0;
        while reader.read_record_buf(&mut rec).unwrap() {
            n += 1;
        }
        assert_eq!(n, 64, "records lost in the threaded round trip");
    }
}
