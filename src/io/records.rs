//! Strict by default. Recovery only discards records rejected in an isolated
//! encoder. An error from a real output stream always aborts the operation.
use std::fmt;
use std::io::{self, Write};

use anyhow::{Context, Result};
use noodles_bam as bam;
use noodles_sam::{
    self as sam, Header,
    alignment::{RecordBuf, io::Write as _},
};

use super::{BamWriter, WriterImpl};
use crate::types::OutputFormat;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum RecordPolicy {
    #[default]
    Strict,
    SkipInvalid,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct RecordCounts {
    pub read: u64,
    pub written: u64,
    pub rejected: u64,
    pub filtered: u64,
}

#[derive(Debug)]
pub struct RecordEncodeError {
    /// Name as stored on the rejected alignment, if available.
    pub name: Option<Vec<u8>>,
    pub source: io::Error,
}

impl RecordEncodeError {
    pub(super) fn new(record: &RecordBuf, source: io::Error) -> Self {
        Self {
            name: record.name().map(|s| s.to_vec()),
            source,
        }
    }
}

impl fmt::Display for RecordEncodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "cannot encode record {:?}: {}",
            String::from_utf8_lossy(self.name.as_deref().unwrap_or(b"*")),
            self.source
        )
    }
}

impl std::error::Error for RecordEncodeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.source)
    }
}

/// Encode one complete batch or return the first rejected record. No partial
/// buffer is returned on error, even when earlier records were valid.
pub fn try_encode_records_into(
    header: &Header,
    records: &[RecordBuf],
) -> Result<Vec<u8>, RecordEncodeError> {
    let mut writer = bam::io::Writer::from(Vec::with_capacity(records.len() * 64));
    for record in records {
        writer
            .write_alignment_record(header, record)
            .map_err(|e| RecordEncodeError::new(record, e))?;
    }
    Ok(writer.into_inner())
}

pub(super) fn encode_one(
    buf: &mut Vec<u8>,
    header: &Header,
    record: &RecordBuf,
    sam_output: bool,
) -> io::Result<()> {
    buf.clear();
    if sam_output {
        sam::io::Writer::new(buf).write_alignment_record(header, record)
    } else {
        bam::io::Writer::from(buf).write_alignment_record(header, record)
    }
}

#[derive(Default)]
pub struct RecordWriter {
    policy: RecordPolicy,
    counts: RecordCounts,
    scratch: Vec<u8>,
}

impl RecordWriter {
    pub fn new(policy: RecordPolicy) -> Self {
        Self {
            policy,
            ..Self::default()
        }
    }

    pub fn counts(&self) -> RecordCounts {
        self.counts
    }

    pub fn filtered(&mut self) {
        self.counts.read += 1;
        self.counts.filtered += 1;
    }

    fn stage(&mut self, header: &Header, record: &RecordBuf, sam_output: bool) -> Result<bool> {
        match encode_one(&mut self.scratch, header, record, sam_output) {
            Ok(()) => Ok(true),
            Err(err)
                if matches!(
                    err.kind(),
                    io::ErrorKind::InvalidData | io::ErrorKind::InvalidInput
                ) =>
            {
                self.counts.rejected += 1;
                if self.counts.rejected <= 5 {
                    eprintln!("[kira-bam] {}", RecordEncodeError::new(record, err));
                }
                Ok(false)
            }
            Err(err) => Err(err.into()),
        }
    }

    /// Sort and collate may use temporary BAMs. Validate before grouping or
    /// spilling so memory limits cannot change which records are recovered.
    pub(crate) fn accept_for_sorting(
        &mut self,
        header: &Header,
        record: &RecordBuf,
        fmt: OutputFormat,
    ) -> Result<bool> {
        self.counts.read += 1;
        if self.policy == RecordPolicy::SkipInvalid
            && !matches!(fmt, OutputFormat::Cram)
            && !self.stage(header, record, matches!(fmt, OutputFormat::Sam))?
        {
            return Ok(false);
        }
        // Only reported after the final stream has been committed successfully.
        self.counts.written += 1;
        Ok(true)
    }

    pub fn write(&mut self, writer: &mut BamWriter, record: &RecordBuf) -> Result<()> {
        self.counts.read += 1;
        if self.policy == RecordPolicy::Strict || matches!(writer.inner, WriterImpl::Cram(_)) {
            writer.write_record_buf(record)?;
        } else {
            let sam_output = matches!(writer.inner, WriterImpl::Sam(_));
            if !self.stage(writer.header(), record, sam_output)? {
                return Ok(());
            }
            match &mut writer.inner {
                WriterImpl::Sam(w) => w
                    .get_mut()
                    .write_all(&self.scratch)
                    .context("write SAM record")?,
                WriterImpl::Bam(_) | WriterImpl::BamMt(_) => {
                    writer.write_preencoded(&self.scratch)?
                }
                // CRAM is stateful. A container error cannot be recovered safely.
                WriterImpl::Cram(_) => unreachable!("CRAM always uses the strict writer"),
            }
        }
        self.counts.written += 1;
        Ok(())
    }

    pub(crate) fn report(&self, tool: &str) {
        if self.policy == RecordPolicy::SkipInvalid {
            let RecordCounts {
                read,
                written,
                rejected,
                filtered,
            } = self.counts;
            eprintln!(
                r#"{{"command":"{tool}","read":{read},"written":{written},"rejected":{rejected},"filtered":{filtered}}}"#
            );
        }
    }
}
