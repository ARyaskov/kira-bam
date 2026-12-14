//! SAM/BAM represents unavailable qualities as 255. Keep the sentinel
//! through numeric samtools filters, but never infer Phred confidence from it.
use noodles_sam::alignment::RecordBuf;

pub(crate) const MISSING: u8 = u8::MAX;

pub(crate) fn mapq(record: &RecordBuf) -> u8 {
    mapping_value(record.mapping_quality())
}

pub(crate) fn mapping_value(score: Option<noodles_sam::alignment::record::MappingQuality>) -> u8 {
    score.map(u8::from).unwrap_or(MISSING)
}

/// The caller has established that the query base exists.
pub(crate) fn base(scores: &[u8], index: usize) -> u8 {
    scores.get(index).copied().unwrap_or(MISSING)
}
