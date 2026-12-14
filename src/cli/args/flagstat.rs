use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct FlagstatArgs {
    /// Input BAM/SAM file.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// BGZF workers for sequential input files (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,

    /// Output format: `text` (default) or `json`.
    #[arg(short = 'O', long = "output-fmt", default_value = "text")]
    pub output_fmt: String,

    /// Reference FASTA, required to decode CRAM input (`.fai` must exist alongside).
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,
}
