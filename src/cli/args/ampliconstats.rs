use std::path::PathBuf;

use clap::Parser;

/// Compute statistics for amplicons defined in a BED file.
#[derive(Parser, Debug)]
pub struct AmpliconstatsArgs {
    /// Stranded BED6 primers or an unstranded BED of target intervals.
    #[arg(value_name = "BED")]
    pub bed: PathBuf,

    /// Input SAM, BAM, or CRAM in primer mode, or indexed BAM in interval mode.
    #[arg(value_name = "IN", required = true, num_args = 1..)]
    pub inputs: Vec<PathBuf>,

    /// Output file.
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Min MAPQ.
    #[arg(short = 'q', long = "min-mapq", default_value_t = 0)]
    pub min_mapq: u8,

    /// Group successive left and right primers into amplicons.
    #[arg(long, conflicts_with = "intervals")]
    pub primers: bool,

    /// Treat each BED row as an independent target, even for stranded BED.
    #[arg(long)]
    pub intervals: bool,

    /// Also show mean aligned-base depth and coverage breadth in interval mode.
    #[arg(long)]
    pub metrics: bool,

    /// Maximum distance from a clipped read end to an inner primer boundary.
    #[arg(short = 'm', long = "pos-margin", default_value_t = 30)]
    pub pos_margin: u64,

    /// Minimum aligned-base depth for counting a covered position.
    #[arg(short = 'd', long = "min-depth", default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    pub min_depth: u32,

    /// Reference FASTA for reading CRAM in primer mode.
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,
}
