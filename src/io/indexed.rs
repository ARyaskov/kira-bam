//! Indexed BAM input over the BGZF chunks that may intersect requested spans.
//!
//! Chunks are sorted and merged across spans so overlapping requests never
//! decode a record twice. The caller applies its own exact interval filter.

use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result};
use noodles_bam as bam;
use noodles_bgzf::{self as bgzf, io::Seek as _};
use noodles_core::{Position, region::Interval};
use noodles_csi::{
    self as csi, BinningIndex, binning_index::index::reference_sequence::bin::Chunk,
};
use noodles_sam::Header;
use noodles_sam::alignment::RecordBuf;

use crate::io::{InputFormat, RecordSource, detect_format};

pub(crate) struct IndexedInput {
    reader: bam::io::Reader<bgzf::io::Reader<File>>,
    header: Header,
    chunks: std::vec::IntoIter<Chunk>,
    chunk_end: Option<bgzf::VirtualPosition>,
    path: std::path::PathBuf,
}

impl IndexedInput {
    /// Query the union of the requested spans. Merge chunks across all spans so
    /// a record that intersects several regions is decoded only once.
    pub(crate) fn open_spans(path: &Path, spans: &[(usize, usize, usize)]) -> Result<Option<Self>> {
        if !path.is_file() || detect_format(path)? != InputFormat::Bam {
            return Ok(None);
        }
        let Some(index) = read_associated_index(path)? else {
            return Ok(None);
        };
        let mut reader = bam::io::Reader::new(File::open(path)?);
        let header = reader.read_header().context("read BAM header")?;
        anyhow::ensure!(
            index.reference_sequences().count() == header.reference_sequences().len(),
            "index reference count does not match the BAM header"
        );
        let mut chunks = Vec::new();
        for &(tid, start, end) in spans {
            chunks.extend(index.query(tid, interval(start as u64, end as u64)?)?);
        }
        let chunks = csi::binning_index::merge_chunks(&chunks).into_iter();
        Ok(Some(Self {
            reader,
            header,
            chunks,
            chunk_end: None,
            path: path.to_owned(),
        }))
    }
}

/// `.[b|c]si` path next to a BAM, as noodles' `indexed_reader::Builder` and
/// `kira-bam index` both spell it.
fn with_ext(path: &Path, ext: &str) -> std::path::PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".");
    s.push(ext);
    std::path::PathBuf::from(s)
}

/// `.bai` first, then `.csi` — the resolution order noodles uses. `None` when
/// neither index file exists; a readable but invalid one is an error with an
/// actionable rebuild hint, never a silent fallback.
fn read_associated_index(path: &Path) -> Result<Option<Box<dyn BinningIndex>>> {
    let bai_path = with_ext(path, "bai");
    if bai_path.exists() {
        let index: bam::bai::Index = bam::bai::fs::read(&bai_path).with_context(|| {
            format!(
                "index {} is corrupt or stale — delete it and rebuild with `kira-bam index {}`",
                bai_path.display(),
                path.display()
            )
        })?;
        return Ok(Some(Box::new(index)));
    }
    let csi_path = with_ext(path, "csi");
    if csi_path.exists() {
        let index: csi::Index = csi::fs::read(&csi_path).with_context(|| {
            format!(
                "index {} is corrupt or stale — delete it and rebuild with `kira-bam index {}`",
                csi_path.display(),
                path.display()
            )
        })?;
        return Ok(Some(Box::new(index)));
    }
    Ok(None)
}

/// 1-based inclusive `[start, end]` reference span as a noodles interval.
fn interval(start: u64, end: u64) -> Result<Interval> {
    let s = Position::try_from(start as usize)
        .map_err(|e| anyhow::anyhow!("region start {start} out of range: {e}"))?;
    let e = Position::try_from(end as usize)
        .map_err(|e| anyhow::anyhow!("region end {end} out of range: {e}"))?;
    Ok((s..=e).into())
}

impl RecordSource for IndexedInput {
    fn read_record_buf(&mut self, out: &mut RecordBuf) -> Result<bool> {
        loop {
            if let Some(end) = self.chunk_end {
                if self.reader.get_ref().virtual_position() >= end {
                    self.chunk_end = None;
                    continue;
                }
                let n = self
                    .reader
                    .read_record_buf(&self.header, out)
                    .with_context(|| format!("read record from {}", self.path.display()))?;
                if n == 0 {
                    self.chunk_end = None;
                    continue;
                }
                return Ok(true);
            }
            if let Some(chunk) = self.chunks.next() {
                self.reader
                    .get_mut()
                    .seek_to_virtual_position(chunk.start())
                    .with_context(|| {
                        format!(
                            "seek {}, the index may be stale — delete it and rebuild with \
                             `kira-bam index {}`",
                            self.path.display(),
                            self.path.display()
                        )
                    })?;
                self.chunk_end = Some(chunk.end());
                continue;
            }
            return Ok(false);
        }
    }
}
