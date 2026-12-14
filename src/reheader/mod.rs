use std::fs::File;

use anyhow::{Context, Result};
use noodles_sam::Header;
use noodles_sam::alignment::RecordBuf;

use crate::cli::ReheaderArgs;
use crate::io::{
    BamReader, BamWriter, PgInfo, RecordPolicy, RecordWriter, append_pg, ensure_distinct_output,
};
use crate::types::OutputFormat;

pub fn run(args: ReheaderArgs) -> Result<()> {
    run_with_policy(args, RecordPolicy::Strict)
}

pub fn run_with_policy(args: ReheaderArgs, policy: RecordPolicy) -> Result<()> {
    if args.output != std::path::Path::new("-") {
        ensure_distinct_output(&args.input, &args.output)?;
        ensure_distinct_output(&args.header, &args.output)?;
    }
    let mut hdr_file = File::open(&args.header).context("open new header file")?;
    let mut sam_reader = noodles_sam::io::Reader::new(std::io::BufReader::new(&mut hdr_file));
    let mut new_header: Header = sam_reader.read_header().context("parse SAM header")?;
    append_pg(&mut new_header, &PgInfo::new("reheader", !args.no_pg))?;

    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input")?;
    let old_references = reader.header().reference_sequences();
    let new_references = new_header.reference_sequences();
    for (old_id, name) in old_references.keys().enumerate() {
        if let Some(new_id) = new_references.get_index_of(name)
            && old_id != new_id
        {
            anyhow::bail!(
                "@SQ {name} moved from index {old_id} to {new_id}; reheader requires retained references to stay in place"
            );
        }
    }
    // Positional renames retain the original sequence identity. Compare
    // lengths and digests at each shared ID under the replacement names.
    let mut aligned = Header::default();
    for ((_, old), name) in old_references.iter().zip(new_references.keys()) {
        aligned
            .reference_sequences_mut()
            .insert(name.clone(), old.clone());
    }
    let dictionary = crate::reference::ReferenceDictionary::from_headers([&aligned, &new_header])?;
    dictionary.warn_unverified("reheader");
    if old_references.len() != new_references.len() {
        eprintln!(
            "[kira-bam reheader] warning: @SQ count differs (old {}, new {}). Records still reference old IDs.",
            old_references.len(),
            new_references.len()
        );
    }

    let mut writer = BamWriter::create(Some(&args.output), new_header, OutputFormat::Bam)?;
    writer.write_header()?;
    let mut rec = RecordBuf::default();
    let mut records = RecordWriter::new(policy);
    while reader.read_record_buf(&mut rec)? {
        records.write(&mut writer, &rec)?;
    }
    writer.finish()?;
    records.report("reheader");
    Ok(())
}
