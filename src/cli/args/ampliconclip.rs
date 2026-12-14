use std::path::PathBuf;

use clap::Parser;

/// Soft-clip reads at primer boundaries defined in a BED file.
#[derive(Parser, Debug)]
pub struct AmpliconclipArgs {
    /// Input BAM/SAM (any order).
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// BED file with primer intervals.
    #[arg(short = 'b', long = "bed", required = true)]
    pub bed: PathBuf,

    /// Output file.
    #[arg(short = 'o', long = "output", required = true)]
    pub output: PathBuf,

    /// Hard-clip instead of soft-clip.
    #[arg(long = "hard-clip", conflicts_with = "soft_clip")]
    pub hard_clip: bool,

    /// Soft-clip primers (the default).
    #[arg(long = "soft-clip")]
    pub soft_clip: bool,

    /// Clip at both ends. By default, only the read's 5' end is clipped.
    #[arg(long)]
    pub both_ends: bool,

    /// Match the primer in BED column six to the clipping direction.
    #[arg(long)]
    pub strand: bool,

    /// Match positions up to this many bases outside a primer boundary.
    #[arg(long, default_value_t = 5)]
    pub tolerance: u64,

    /// BGZF workers for compressed BAM output (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,

    /// Write uncompressed BAM.
    #[arg(short = 'u', long = "uncompressed")]
    pub uncompressed: bool,

    /// Don't append a @PG record.
    #[arg(long = "no-PG")]
    pub no_pg: bool,

    /// Reference FASTA, required to decode CRAM input (`.fai` must exist alongside).
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,
}
