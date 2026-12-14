use std::path::PathBuf;

use clap::Parser;

/// Export BAM/SAM to FASTQ.
#[derive(Parser, Debug)]
pub struct FastqArgs {
    /// Input BAM/SAM file. `-` for stdin.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Output file for read 1 (or single-end when -2 not set).
    #[arg(short = '1')]
    pub read1: Option<PathBuf>,

    /// Output file for read 2.
    #[arg(short = '2')]
    pub read2: Option<PathBuf>,

    /// Output file for singletons (mate-missing reads).
    #[arg(short = 's', long = "singletons")]
    pub singletons: Option<PathBuf>,

    /// Output file for orphan reads (reads with FLAG_PAIRED but neither READ1 nor READ2).
    #[arg(short = '0', long = "orphans")]
    pub orphans: Option<PathBuf>,

    /// Output as FASTA instead of FASTQ.
    #[arg(long = "fasta")]
    pub fasta: bool,

    /// Include CASAVA-style `/1` `/2` suffix in read names.
    #[arg(short = 'N', long = "casava")]
    pub casava: bool,

    /// BGZF workers for sequential input files (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,

    /// Collate reads by name (assume input is not name-sorted).
    #[arg(long = "collate")]
    pub collate: bool,

    /// Reference FASTA, required to decode CRAM input (`.fai` must exist alongside).
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,

    /// Directory for the temporary files `--collate` groups reads through.
    /// Long-only: `-T` already names the reference here.
    #[arg(long = "tmpdir")]
    pub tmpdir: Option<PathBuf>,

    /// Number of temporary files `--collate` hashes read names across. More
    /// files means less memory per file, at the cost of open descriptors.
    #[arg(long = "buckets", default_value_t = 64)]
    pub buckets: usize,

    /// Approximate memory budget when grouping with --collate.
    #[arg(short = 'm', long = "memory", default_value = "768M")]
    pub memory: String,
}
