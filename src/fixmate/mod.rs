use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::Flags;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;

use crate::cli::FixmateArgs;
use crate::io::{BamReader, BamWriter, PgInfo, RecordPolicy, RecordWriter, append_pg};
use crate::types::OutputFormat;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_PROPER_PAIR: u16 = 0x2;
const FLAG_UNMAP: u16 = 0x4;
const FLAG_MUNMAP: u16 = 0x8;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_MATE_REVERSE: u16 = 0x20;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// Reject input whose mates are not adjacent.
///
/// Grouping below is positional. On a coordinate-sorted file every run is one
/// record, so every read takes the singleton branch — `MUNMAP` set,
/// `PROPER_PAIR` cleared — and the output is quietly wrecked.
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
    let mut writer = BamWriter::create(Some(&args.output), header, fmt)?;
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
            flush_group(&mut group, &mut writer, &args, &mut records)?;
        }
        current_qname = Some(q);
        // The reader refills `rec` each round, so the group can take ownership
        // instead of cloning every record.
        group.push(std::mem::take(&mut rec));
    }
    if !group.is_empty() {
        flush_group(&mut group, &mut writer, &args, &mut records)?;
    }
    writer.finish()?;
    records.report("fixmate");
    Ok(())
}

fn flush_group(
    group: &mut Vec<RecordBuf>,
    writer: &mut BamWriter,
    args: &FixmateArgs,
    records: &mut RecordWriter,
) -> Result<()> {
    let primary: Vec<usize> = (0..group.len())
        .filter(|&i| {
            let f = u16::from(group[i].flags());
            (f & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY)) == 0
        })
        .collect();

    if primary.len() == 2 {
        let (a_idx, b_idx) = (primary[0], primary[1]);
        let (left, right) = group.split_at_mut(b_idx);
        let a = &mut left[a_idx];
        let b = &mut right[0];
        fix_mate_pair(a, b, args)?;
    } else if primary.len() == 1 {
        // Singleton: mark as unpaired-mate.
        let r = &mut group[primary[0]];
        let mut f = u16::from(r.flags());
        f |= FLAG_MUNMAP;
        f &= !FLAG_PROPER_PAIR;
        *r.flags_mut() = Flags::from(f);
        *r.template_length_mut() = 0;
    }

    for r in group.drain(..) {
        let f = u16::from(r.flags());
        if args.remove_unpaired
            && ((f & FLAG_UNMAP) != 0 || ((f & FLAG_PAIRED) != 0 && (f & FLAG_MUNMAP) != 0))
        {
            records.filtered();
            continue;
        }
        records.write(writer, &r)?;
    }
    Ok(())
}

fn fix_mate_pair(a: &mut RecordBuf, b: &mut RecordBuf, args: &FixmateArgs) -> Result<()> {
    let a_flags = u16::from(a.flags());
    let b_flags = u16::from(b.flags());
    let a_unmap = (a_flags & FLAG_UNMAP) != 0;
    let b_unmap = (b_flags & FLAG_UNMAP) != 0;
    let a_reverse = (a_flags & FLAG_REVERSE) != 0;
    let b_reverse = (b_flags & FLAG_REVERSE) != 0;

    // Cross-set mate reference/position.
    *a.mate_reference_sequence_id_mut() = b.reference_sequence_id();
    *a.mate_alignment_start_mut() = b.alignment_start();
    *b.mate_reference_sequence_id_mut() = a.reference_sequence_id();
    *b.mate_alignment_start_mut() = a.alignment_start();

    // Cross-set mate strand and mate-unmap bits.
    let mut na = a_flags;
    let mut nb = b_flags;
    if b_reverse {
        na |= FLAG_MATE_REVERSE;
    } else {
        na &= !FLAG_MATE_REVERSE;
    }
    if a_reverse {
        nb |= FLAG_MATE_REVERSE;
    } else {
        nb &= !FLAG_MATE_REVERSE;
    }
    if b_unmap {
        na |= FLAG_MUNMAP;
    } else {
        na &= !FLAG_MUNMAP;
    }
    if a_unmap {
        nb |= FLAG_MUNMAP;
    } else {
        nb &= !FLAG_MUNMAP;
    }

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
        na &= !FLAG_PROPER_PAIR;
        nb &= !FLAG_PROPER_PAIR;
    }

    *a.flags_mut() = Flags::from(na);
    *b.flags_mut() = Flags::from(nb);

    *a.template_length_mut() = a_len;
    *b.template_length_mut() = b_len;

    if args.add_mc_ms {
        add_mc_ms_tags(a, b);
    }
    // MC describes the mate's alignment; an unmapped mate has none, and a
    // stale MC left behind is read as a real CIGAR by anything downstream.
    if b_unmap {
        a.data_mut().remove(&Tag::MATE_CIGAR);
    }
    if a_unmap {
        b.data_mut().remove(&Tag::MATE_CIGAR);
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

fn add_mc_ms_tags(a: &mut RecordBuf, b: &mut RecordBuf) {
    // MC = mate CIGAR string
    let a_cigar = format_cigar(a);
    let b_cigar = format_cigar(b);
    if !b_cigar.is_empty() {
        a.data_mut()
            .insert(Tag::MATE_CIGAR, Value::String(b_cigar.into()));
    }
    if !a_cigar.is_empty() {
        b.data_mut()
            .insert(Tag::MATE_CIGAR, Value::String(a_cigar.into()));
    }
    // MS = sum of mate base quality scores (capped at >=15 to match samtools convention)
    let a_ms = quality_sum_filtered(a);
    let b_ms = quality_sum_filtered(b);
    a.data_mut()
        .insert(Tag::new(b'm', b's'), Value::Int32(b_ms as i32));
    b.data_mut()
        .insert(Tag::new(b'm', b's'), Value::Int32(a_ms as i32));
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

fn quality_sum_filtered(rec: &RecordBuf) -> u32 {
    rec.quality_scores()
        .as_ref()
        .iter()
        .filter(|&&q| q >= 15)
        .map(|&q| q as u32)
        .sum()
}
