use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct IndexArgs {
    /// Input sorted BAM file.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Output index path (default: <input>.bai or <input>.csi).
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Force BAI format (default).
    #[arg(short = 'b', long = "bai", conflicts_with = "csi")]
    pub bai: bool,

    /// Force CSI format (use for references with chromosomes > 2^29 bp).
    #[arg(short = 'c', long = "csi")]
    pub csi: bool,

    /// CSI min-shift parameter.
    #[arg(long = "min-shift", default_value_t = 14)]
    pub min_shift: u8,

    /// CSI depth (0-9 or auto, sized for the longest reference).
    #[arg(long = "depth", default_value = "auto", value_parser = parse_depth)]
    pub depth: u8,

    /// BGZF workers for sequential input files (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,
}

/// Request automatic depth while retaining the public numeric field.
pub const AUTO_DEPTH: u8 = u8::MAX;

// The bundled CSI reader accepts levels 0 through 9.
pub(crate) const MAX_DEPTH: u8 = 9;

fn parse_depth(value: &str) -> Result<u8, String> {
    if value == "auto" {
        return Ok(AUTO_DEPTH);
    }
    value
        .parse::<u8>()
        .ok()
        .filter(|&n| n <= MAX_DEPTH)
        .ok_or_else(|| format!("expected auto or a CSI depth between 0 and {MAX_DEPTH}"))
}
