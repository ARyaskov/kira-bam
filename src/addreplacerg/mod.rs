use anyhow::{Context, Result};
use bstr::BString;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::header::record::value::{Map, map::ReadGroup, map::read_group::tag as rg_tag};

use crate::cli::AddReplaceRgArgs;
use crate::io::{BamReader, BamWriter, PgInfo, RecordPolicy, RecordWriter, append_pg};
use crate::types::OutputFormat;

pub fn run(args: AddReplaceRgArgs) -> Result<()> {
    run_with_policy(args, RecordPolicy::Strict)
}

pub fn run_with_policy(args: AddReplaceRgArgs, policy: RecordPolicy) -> Result<()> {
    let overwrite = match args.mode.as_str() {
        "overwrite_all" => true,
        "overwrite_orphans" | "orphan-only" | "lenient" => false,
        mode => anyhow::bail!("unknown read group mode: {mode}"),
    };
    let mut reader = BamReader::open_with_reference(&args.input, args.reference.as_deref())
        .context("open input")?;
    let mut header = reader.header().clone();
    let (rg_id, rg_map) = parse_rg_line(&args.rg_line)?;
    header.read_groups_mut().insert(rg_id.clone(), rg_map);
    append_pg(&mut header, &PgInfo::new("addreplacerg", !args.no_pg))?;

    let fmt = if args.uncompressed {
        OutputFormat::UncompressedBam
    } else {
        OutputFormat::Bam
    };
    let mut writer = BamWriter::create_threaded(Some(&args.output), header, fmt, args.threads)?;
    writer.write_header()?;

    let mut rec = RecordBuf::default();
    let mut records = RecordWriter::new(policy);
    while reader.read_record_buf(&mut rec)? {
        if overwrite || rec.data().get(&Tag::READ_GROUP).is_none() {
            rec.data_mut()
                .insert(Tag::READ_GROUP, Value::String(rg_id.clone()));
        }
        records.write(&mut writer, &rec)?;
    }
    writer.finish()?;
    records.report("addreplacerg");
    Ok(())
}

fn parse_rg_line(line: &str) -> Result<(BString, Map<ReadGroup>)> {
    // Accept either `@RG\tID:foo\tSM:bar` or `ID:foo\tSM:bar`.
    let expanded;
    let line = if line.contains('\t') {
        line
    } else {
        expanded = line.replace(r"\t", "\t");
        &expanded
    };
    let body = line.strip_prefix("@RG\t").unwrap_or(line);
    let mut id: Option<BString> = None;
    let mut builder = Map::<ReadGroup>::builder();
    for field in body.split('\t') {
        let (k, v) = field.split_once(':').context("malformed @RG field")?;
        match k {
            "ID" => {
                anyhow::ensure!(!v.is_empty(), "empty ID in @RG line");
                anyhow::ensure!(id.is_none(), "duplicate ID in @RG line");
                id = Some(BString::from(v.as_bytes()));
            }
            "SM" => builder = builder.insert(rg_tag::SAMPLE, v.as_bytes()),
            "LB" => builder = builder.insert(rg_tag::LIBRARY, v.as_bytes()),
            "PL" => builder = builder.insert(rg_tag::PLATFORM, v.as_bytes()),
            "PU" => builder = builder.insert(rg_tag::PLATFORM_UNIT, v.as_bytes()),
            "CN" => builder = builder.insert(rg_tag::SEQUENCING_CENTER, v.as_bytes()),
            "DT" => builder = builder.insert(rg_tag::PRODUCED_AT, v.as_bytes()),
            "PI" => builder = builder.insert(rg_tag::PREDICTED_MEDIAN_INSERT_SIZE, v.as_bytes()),
            "DS" => builder = builder.insert(rg_tag::DESCRIPTION, v.as_bytes()),
            _other => {
                // Unknown RG fields ignored; samtools tolerates but we drop for simplicity.
            }
        }
    }
    let id = id.context("missing ID in @RG line")?;
    let map = builder.build().context("build @RG")?;
    Ok((id, map))
}
