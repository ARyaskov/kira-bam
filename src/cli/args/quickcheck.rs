use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct QuickcheckArgs {
    /// Input SAM, BAM, or CRAM files.
    #[arg(value_name = "IN", required = true, num_args = 1..)]
    pub inputs: Vec<PathBuf>,

    /// List failed paths.
    #[arg(short = 'v', long = "verbose")]
    pub verbose: bool,

    /// Expect unmapped input and allow a header with no reference targets.
    #[arg(short = 'u', long = "unmapped")]
    pub unrecognized_ok: bool,
}

/// CLI flags kept separate from the original library arguments.
#[derive(Parser, Debug)]
pub struct QuickcheckCliArgs {
    /// Input SAM, BAM, or CRAM files.
    #[arg(value_name = "IN", required = true, num_args = 1..)]
    pub inputs: Vec<PathBuf>,

    /// List failed paths. Repeat for additional diagnostics.
    #[arg(short = 'v', long = "verbose", action = clap::ArgAction::Count)]
    pub verbose: u8,

    /// Suppress warning messages.
    #[arg(short = 'q', long = "quiet")]
    pub quiet: bool,

    /// Expect unmapped input and allow a header with no reference targets.
    #[arg(short = 'u', long = "unmapped")]
    pub unmapped: bool,
}
