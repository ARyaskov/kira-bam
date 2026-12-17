use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct MpileupCliArgs {
    #[command(flatten)]
    args: MpileupArgs,

    /// Disable BAQ even when a FASTA is supplied.
    #[arg(
        short = 'B',
        long = "no-BAQ",
        visible_alias = "no-baq",
        conflicts_with = "baq"
    )]
    no_baq: bool,

    /// Recalculate BAQ even when a BQ tag is present.
    #[arg(
        short = 'E',
        long = "redo-BAQ",
        visible_alias = "redo-baq",
        requires = "reference",
        conflicts_with = "no_baq"
    )]
    redo_baq: bool,

    /// Include reads flagged as paired without the proper-pair flag.
    #[arg(short = 'A', long = "count-orphans")]
    count_orphans: bool,
}

impl MpileupCliArgs {
    pub fn run(self) -> anyhow::Result<()> {
        let mut args = self.args;
        args.baq = args.reference.is_some() && !self.no_baq;
        crate::mpileup::run_with_options(args, self.count_orphans, self.redo_baq)
    }
}

#[derive(Parser, Debug)]
pub struct MpileupArgs {
    /// Input BAM(s) (sorted).
    #[arg(value_name = "IN", required = true)]
    pub inputs: Vec<PathBuf>,

    /// Output file.
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Optional reference FASTA.
    #[arg(short = 'f', long = "fasta-ref")]
    pub reference: Option<PathBuf>,

    /// Apply base alignment quality adjustment (default with -f).
    #[arg(long, requires = "reference")]
    pub baq: bool,

    /// Disable quality adjustment for overlapping mates.
    #[arg(short = 'x', long = "disable-overlap-removal")]
    pub disable_overlap_removal: bool,

    /// Region(s) to scan.
    #[arg(short = 'r', long = "region")]
    pub regions: Vec<String>,

    /// Minimum MAPQ.
    #[arg(short = 'q', long = "min-mapq", default_value_t = 0)]
    pub min_mapq: u8,

    /// Minimum base quality.
    #[arg(short = 'Q', long = "min-baseq", default_value_t = 13)]
    pub min_baseq: u8,

    /// Seed the per-input depth limit for admitting reads (0 is unlimited).
    #[arg(short = 'd', long = "max-depth", default_value_t = 8000)]
    pub max_depth: u32,

    /// Output a row for every position even if zero coverage.
    #[arg(short = 'a', long = "all-positions")]
    pub all_positions: bool,
}
