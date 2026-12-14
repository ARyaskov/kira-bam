use std::path::PathBuf;

use clap::Parser;

/// Comprehensive BAM statistics (mirrors `samtools stats`).
#[derive(Parser, Debug)]
pub struct StatsArgs {
    /// Input BAM/SAM file.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Output file (default: stdout).
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Optional reference FASTA (used for CRAM decode only; the GC histogram
    /// is emitted unconditionally and no error-rate sections are produced).
    #[arg(short = 'r', long = "reference")]
    pub reference: Option<PathBuf>,

    /// Restrict to regions in BED.
    #[arg(short = 't', long = "target-regions")]
    pub bed: Option<PathBuf>,

    /// Sample name annotation (samtools PR #1864).
    #[arg(long = "sample-name")]
    pub sample_name: Option<String>,

    /// Min MAPQ.
    #[arg(short = 'q', long = "min-mapq", default_value_t = 0)]
    pub min_mapq: u8,

    /// BGZF workers for sequential input files (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,
}
