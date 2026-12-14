use std::collections::{BTreeMap, HashMap};
use std::io::Write;

use anyhow::{Context, Result, ensure};
use noodles_bam as bam;
use noodles_core::{Position, Region};
use noodles_sam::alignment::RecordBuf;

use crate::ampliconclip::bed::{self, Row, Strand};
use crate::cli::AmpliconstatsArgs;
use crate::io::{BamReader, BufferedOutput};

#[derive(Debug)]
struct Amplicon {
    name: String,
    chrom: String,
    start: u64,
    end: u64,
    left: Vec<u64>,
    right: Vec<u64>,
}

impl Amplicon {
    fn len(&self) -> u64 {
        self.end - self.start
    }

    fn region(&self) -> Result<Region> {
        let start = Position::try_from(usize::try_from(self.start + 1)?)?;
        let end = Position::try_from(usize::try_from(self.end)?)?;
        Ok(Region::new(self.chrom.as_bytes(), start..=end))
    }
}

#[derive(Default)]
struct Metrics {
    reads: u64,
    bases: u64,
    events: BTreeMap<u64, i64>,
}

impl Metrics {
    /// Tally only CIGAR operations aligning query bases to reference positions.
    fn add_blocks(&mut self, rec: &RecordBuf, amp: &Amplicon) -> Result<bool> {
        let Some(start) = rec.alignment_start() else {
            return Ok(false);
        };
        let mut pos = usize::from(start) as u64 - 1;
        let mut overlaps = false;
        for op in rec.cigar().as_ref() {
            let kind = op.kind();
            if !kind.consumes_reference() {
                continue;
            }
            let end = pos
                .checked_add(op.len() as u64)
                .context("CIGAR span overflow")?;
            let lo = pos.max(amp.start);
            let hi = end.min(amp.end);
            // A reference span can overlap an amplicon solely through a
            // skip or deletion. Count that read separately from its bases.
            overlaps |= lo < hi;
            if kind.consumes_read() && lo < hi {
                self.bases += hi - lo;
                *self.events.entry(lo).or_default() += 1;
                *self.events.entry(hi).or_default() -= 1;
            }
            pos = end;
        }
        Ok(overlaps)
    }

    fn breadth(&self, min_depth: u32) -> u64 {
        let mut previous = 0;
        let mut depth = 0;
        let mut covered = 0;
        for (&pos, &delta) in &self.events {
            if depth >= i64::from(min_depth) {
                covered += pos - previous;
            }
            depth += delta;
            previous = pos;
        }
        covered
    }

    fn finish(self, min_depth: u32) -> Summary {
        Summary {
            reads: self.reads,
            bases: self.bases,
            covered: self.breadth(min_depth),
        }
    }
}

struct Summary {
    reads: u64,
    bases: u64,
    covered: u64,
}

impl Summary {
    fn write(&self, out: &mut BufferedOutput, len: u64, expanded: bool) -> Result<()> {
        write!(out, "\t{}", self.reads)?;
        if expanded {
            let depth = self.bases as f64 / len as f64;
            let breadth = 100.0 * self.covered as f64 / len as f64;
            write!(out, "\t{depth:.4}\t{breadth:.4}")?;
        }
        Ok(())
    }
}

pub fn run(args: AmpliconstatsArgs) -> Result<()> {
    let rows = bed::read(&args.bed)?;
    ensure!(
        args.intervals
            || !rows.iter().any(|r| r.strand.is_some())
            || rows.iter().all(|r| r.strand.is_some()),
        "mixed stranded and unstranded BED rows, use --intervals for independent targets"
    );
    let paired = args.primers
        || (!args.intervals && !rows.is_empty() && rows.iter().all(|row| row.strand.is_some()));
    if paired {
        run_primers(&args, &pair_primers(rows)?)
    } else {
        run_intervals(&args, &target_intervals(rows)?)
    }
}

fn target_intervals(rows: Vec<Row>) -> Result<Vec<Amplicon>> {
    rows.into_iter()
        .enumerate()
        .map(|(i, row)| {
            ensure!(
                row.start < row.end,
                "BED line {}: empty target interval",
                row.line
            );
            Ok(Amplicon {
                name: row.name.unwrap_or_else(|| format!("amp{:04}", i + 1)),
                chrom: row.chrom,
                start: row.start,
                end: row.end,
                left: Vec::new(),
                right: Vec::new(),
            })
        })
        .collect()
}

fn pair_primers(rows: Vec<Row>) -> Result<Vec<Amplicon>> {
    ensure!(!rows.is_empty(), "primer BED is empty");
    let mut by_chrom = HashMap::<String, usize>::new();
    let mut groups = Vec::<Vec<Row>>::new();
    for row in rows {
        ensure!(
            row.strand.is_some() && row.start < row.end,
            "BED line {}: primer requires a nonempty interval and a + or - strand",
            row.line
        );
        let idx = *by_chrom.entry(row.chrom.clone()).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[idx].push(row);
    }

    let mut amps = Vec::new();
    for primers in groups {
        let mut current: Option<Amplicon> = None;
        for row in primers {
            if row.strand == Some(Strand::Forward) {
                if current.as_ref().is_some_and(|amp| !amp.right.is_empty()) {
                    push_pair(&mut amps, current.take().unwrap())?;
                }
                let amp = current.get_or_insert_with(|| Amplicon {
                    name: row
                        .name
                        .unwrap_or_else(|| format!("amp{:04}", amps.len() + 1)),
                    chrom: row.chrom,
                    start: 0,
                    end: u64::MAX,
                    left: Vec::new(),
                    right: Vec::new(),
                });
                amp.start = amp.start.max(row.end);
                amp.left.push(row.end);
            } else {
                let amp = current.as_mut().with_context(|| {
                    format!(
                        "BED line {}: right primer must follow a left primer",
                        row.line
                    )
                })?;
                amp.end = amp.end.min(row.start);
                amp.right.push(row.start);
            }
        }
        if let Some(amp) = current {
            push_pair(&mut amps, amp)?;
        }
    }
    Ok(amps)
}

fn push_pair(amps: &mut Vec<Amplicon>, amp: Amplicon) -> Result<()> {
    ensure!(
        !amp.right.is_empty() && amp.start < amp.end,
        "amplicon {} on {} has no nonempty span between its innermost primers",
        amp.name,
        amp.chrom
    );
    amps.push(amp);
    Ok(())
}

#[derive(Default)]
struct Anchors {
    left: Vec<(u64, usize)>,
    right: Vec<(u64, usize)>,
}

fn assign(anchors: &[(u64, usize)], pos: u64, margin: u64) -> Option<usize> {
    let first = anchors.partition_point(|&(p, _)| p < pos.saturating_sub(margin));
    let last = anchors.partition_point(|&(p, _)| p <= pos.saturating_add(margin));
    // As in samtools, later panel entries take precedence where margins overlap.
    anchors[first..last].iter().map(|&(_, amp)| amp).max()
}

fn run_primers(args: &AmpliconstatsArgs, amps: &[Amplicon]) -> Result<()> {
    let mut anchors = HashMap::<&[u8], Anchors>::new();
    for (idx, amp) in amps.iter().enumerate() {
        let at = anchors.entry(amp.chrom.as_bytes()).or_default();
        at.left.extend(amp.left.iter().map(|&p| (p, idx)));
        at.right.extend(amp.right.iter().map(|&p| (p, idx)));
    }
    for at in anchors.values_mut() {
        at.left.sort_unstable();
        at.right.sort_unstable();
    }
    ensure!(
        args.inputs.len() == 1 || args.inputs.iter().all(|p| p != std::path::Path::new("-")),
        "standard input requires a single alignment input"
    );
    let mut result_by_input = Vec::new();
    for path in &args.inputs {
        let mut reader = BamReader::open_with_reference(path, args.reference.as_deref())
            .with_context(|| format!("open alignment input {}", path.display()))?;
        let lookup: Vec<_> = reader
            .header()
            .reference_sequences()
            .keys()
            .map(|name| {
                let name: &[u8] = name.as_ref();
                anchors.get(name)
            })
            .collect();
        let mut metrics: Vec<Metrics> = (0..amps.len()).map(|_| Metrics::default()).collect();
        let mut rec = RecordBuf::default();
        while reader.read_record_buf(&mut rec)? {
            let flags = u16::from(rec.flags());
            // Unmapped, secondary, QC-failed and supplementary alignments.
            if flags & 0xb04 != 0 || crate::quality::mapq(&rec) < args.min_mapq {
                continue;
            }
            let Some(at) = rec
                .reference_sequence_id()
                .and_then(|tid| *lookup.get(tid)?)
            else {
                continue;
            };
            // samtools matches paired forward reads by left anchor, and both
            // reverse and unpaired reads by right anchor.
            let from_right = flags & 0x10 != 0 || flags & 0x1 == 0;
            let found = if from_right {
                rec.alignment_end()
                    .and_then(|end| assign(&at.right, usize::from(end) as u64, args.pos_margin))
            } else {
                rec.alignment_start().and_then(|start| {
                    assign(&at.left, usize::from(start) as u64 - 1, args.pos_margin)
                })
            };
            if let Some(idx) = found
                && metrics[idx].add_blocks(&rec, &amps[idx])?
            {
                metrics[idx].reads += 1;
            }
        }
        result_by_input.push(
            metrics
                .into_iter()
                .map(|m| m.finish(args.min_depth))
                .collect::<Vec<_>>(),
        );
    }

    let mut out = BufferedOutput::create(args.output.as_deref())?;
    write_header(&mut out, args, true)?;
    for (idx, amp) in amps.iter().enumerate() {
        write_amplicon(&mut out, amp)?;
        for metrics in &result_by_input {
            metrics[idx].write(&mut out, amp.len(), true)?;
        }
        writeln!(out)?;
    }
    out.finish()
}

fn run_intervals(args: &AmpliconstatsArgs, amps: &[Amplicon]) -> Result<()> {
    let mut sources = args
        .inputs
        .iter()
        .map(|path| {
            let mut reader = bam::io::indexed_reader::Builder::default()
                .build_from_path(path)
                .with_context(|| format!("open indexed BAM {}", path.display()))?;
            let header = reader
                .read_header()
                .with_context(|| format!("read header of {}", path.display()))?;
            Ok((reader, header))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut out = BufferedOutput::create(args.output.as_deref())?;
    write_header(&mut out, args, args.metrics)?;
    for amp in amps {
        write_amplicon(&mut out, amp)?;
        let region = amp.region()?;
        for (input, (reader, header)) in args.inputs.iter().zip(&mut sources) {
            let query = reader
                .query(header, &region)
                .with_context(|| format!("count reads in {region} in {}", input.display()))?;
            let mut metrics = Metrics::default();
            for r in query.records() {
                let r = r?;
                if crate::quality::mapping_value(r.mapping_quality()) < args.min_mapq {
                    continue;
                }
                metrics.reads += 1;
                if args.metrics && !r.flags().is_unmapped() {
                    let record = RecordBuf::try_from_alignment_record(header, &r)?;
                    metrics.add_blocks(&record, amp)?;
                }
            }
            metrics
                .finish(args.min_depth)
                .write(&mut out, amp.len(), args.metrics)?;
        }
        writeln!(out)?;
    }
    out.finish()
}

fn write_header(out: &mut BufferedOutput, args: &AmpliconstatsArgs, expanded: bool) -> Result<()> {
    write!(out, "# amplicon\tchrom\tstart\tend\tlength")?;
    if expanded {
        for (idx, _) in args.inputs.iter().enumerate() {
            let file = idx + 1;
            write!(
                out,
                "\treads[{file}]\tmean_depth[{file}]\tbreadth_pct[{file}]"
            )?;
        }
        writeln!(out)?;
    } else {
        writeln!(out, "\treads...")?;
    }
    Ok(())
}

fn write_amplicon(out: &mut BufferedOutput, amp: &Amplicon) -> Result<()> {
    write!(
        out,
        "{}\t{}\t{}\t{}\t{}",
        amp.name,
        amp.chrom,
        amp.start + 1,
        amp.end,
        amp.len()
    )?;
    Ok(())
}
