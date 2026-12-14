use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;

use crate::cli::CalmdArgs;
use crate::faidx::RefCache;
use crate::io::{BamReader, BamWriter, PgInfo, RecordPolicy, RecordWriter, append_pg};
use crate::reference::ReferenceDictionary;
use crate::types::OutputFormat;

/// Rules for comparing ambiguous bases in the query and reference.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Profile {
    #[default]
    SamTags,
    Samtools,
}

pub fn run(args: CalmdArgs) -> Result<()> {
    run_with_profile(args, RecordPolicy::Strict, Profile::SamTags)
}

pub fn run_with_profile(args: CalmdArgs, policy: RecordPolicy, profile: Profile) -> Result<()> {
    // One contig at a time via the `.fai`, not the whole genome in a map.
    let mut refs = RefCache::open(&args.reference)?;

    let mut reader = BamReader::open_threaded(
        &args.input,
        Some(&args.reference),
        if args.bam && !args.uncompressed {
            0
        } else {
            args.threads
        },
    )
    .context("open input")?;
    let mut header = reader.header().clone();
    ReferenceDictionary::from_headers([&header])?.validate_fasta(&mut refs, "calmd")?;
    append_pg(&mut header, &PgInfo::new("calmd", !args.no_pg))?;

    let fmt = if args.uncompressed {
        OutputFormat::UncompressedBam
    } else if args.bam {
        OutputFormat::Bam
    } else {
        OutputFormat::Sam
    };
    let mut writer =
        BamWriter::create_threaded(args.output.as_deref(), header.clone(), fmt, args.threads)?;
    writer.write_header()?;

    // Contig names resolved once, not rebuilt as a String per record.
    let ref_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|n| n.to_string())
        .collect();

    let mut rec = RecordBuf::default();
    let mut records = RecordWriter::new(policy);
    let mut md = String::new();
    while reader.read_record_buf(&mut rec)? {
        // Records without a sequence cannot be rescored, including secondary
        // and supplementary alignments whose bases were omitted.
        if !rec.flags().is_unmapped() && !rec.sequence().as_ref().is_empty() {
            let (tid, start) = rec
                .reference_sequence_id()
                .zip(rec.alignment_start())
                .with_context(|| format!("mapped read {:?} lacks RNAME or POS", rec.name()))?;
            let ref_name = ref_names
                .get(tid)
                .context("invalid reference sequence ID")?;
            let seq = refs
                .sequence(ref_name)?
                .with_context(|| format!("@SQ {ref_name}: missing from reference FASTA"))?;
            let nm = compute_md_nm(&mut rec, seq, usize::from(start), profile, args.extended_baq, &mut md)
                .with_context(|| format!("cannot compute MD/NM for {:?} at {ref_name}:{start}: CIGAR is inconsistent with SEQ or reference", rec.name()))?;
            // NH is independent of the edit distance and belongs to the aligner.
            rec.data_mut()
                .insert(Tag::MISMATCHED_POSITIONS, Value::String(md.clone().into()));
            rec.data_mut().insert(Tag::EDIT_DISTANCE, Value::from(nm));
        }
        records.write(&mut writer, &rec)?;
    }
    writer.finish()?;
    records.report("calmd");
    Ok(())
}

/// Build the MD string into `md` (cleared first) and return the edit distance.
/// `None` leaves `md` unspecified and means the record could not be scored.
fn compute_md_nm(
    rec: &mut RecordBuf,
    refseq: &[u8],
    ref_start_1: usize,
    profile: Profile,
    use_equals: bool,
    md: &mut String,
) -> Option<u32> {
    use std::fmt::Write;
    md.clear();
    let mut nm: u32 = 0;
    let mut read_idx: usize = 0;
    let mut ref_idx: usize = ref_start_1.saturating_sub(1);
    let mut run_match: u32 = 0;
    for i in 0..rec.cigar().as_ref().len() {
        let op = rec.cigar().as_ref()[i];
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                let seq = rec.sequence_mut().as_mut();
                for _ in 0..len {
                    if ref_idx >= refseq.len() || read_idx >= seq.len() {
                        return None;
                    }
                    let rb = refseq[ref_idx].to_ascii_uppercase();
                    let qb = seq[read_idx].to_ascii_uppercase();
                    if bases_match(rb, qb, profile) {
                        if use_equals {
                            seq[read_idx] = b'=';
                        }
                        run_match += 1;
                    } else {
                        write!(md, "{run_match}").ok()?;
                        run_match = 0;
                        md.push(rb as char);
                        nm += 1;
                    }
                    ref_idx += 1;
                    read_idx += 1;
                }
            }
            Kind::Insertion => {
                read_idx += len;
                nm += len as u32;
            }
            Kind::Deletion | Kind::Skip => {
                if op.kind() == Kind::Deletion {
                    write!(md, "{run_match}").ok()?;
                    run_match = 0;
                    md.push('^');
                    for _ in 0..len {
                        if ref_idx >= refseq.len() {
                            return None;
                        }
                        md.push(refseq[ref_idx].to_ascii_uppercase() as char);
                        ref_idx += 1;
                    }
                    nm += len as u32;
                } else {
                    ref_idx += len;
                }
            }
            Kind::SoftClip => {
                read_idx += len;
            }
            Kind::HardClip | Kind::Pad => {}
        }
    }
    if ref_idx > refseq.len()
        || (!rec.cigar().as_ref().is_empty() && read_idx != rec.sequence().as_ref().len())
    {
        return None;
    }
    write!(md, "{run_match}").ok()?;
    Some(nm)
}

fn bases_match(reference: u8, query: u8, profile: Profile) -> bool {
    if query == b'=' {
        return true;
    }
    if profile == Profile::Samtools {
        let reference = htslib_base(reference);
        return reference != b'N' && reference == htslib_base(query);
    }
    reference == query && matches!(query, b'A' | b'C' | b'G' | b'T')
}

// samtools 1.25 compares the packed BAM base codes, excluding N.
fn htslib_base(base: u8) -> u8 {
    match base {
        b'0' => b'A',
        b'1' => b'C',
        b'2' => b'G',
        b'3' | b'U' => b'T',
        b'A' | b'C' | b'M' | b'G' | b'R' | b'S' | b'V' | b'T' | b'W' | b'Y' | b'H' | b'K'
        | b'D' | b'B' => base,
        _ => b'N',
    }
}
