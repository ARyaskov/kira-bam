use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct DepthArgs {
    /// Indexed BAM file.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Output file (default: stdout).
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Output every position of every referenced contig, including
    /// zero-coverage ones (samtools `-a`). Repeat (`-aa`) to also emit contigs
    /// with no reads at all.
    #[arg(short = 'a', long = "all-positions", action = clap::ArgAction::Count)]
    pub all_positions: u8,

    /// Output absolutely all positions, including unused reference sequences
    /// (samtools `--aa`; same as `-aa`).
    #[arg(long = "aa")]
    pub aa: bool,

    /// BED file restricting positions reported.
    #[arg(short = 'b', long = "bed")]
    pub bed: Option<PathBuf>,

    /// Region spec, repeatable.
    #[arg(short = 'r', long = "region")]
    pub regions: Vec<String>,

    /// Minimum read MAPQ.
    #[arg(short = 'Q', long = "min-mapq", aliases = ["min-MQ", "min-mq"], default_value_t = 0)]
    pub min_mapq: u8,

    /// Filter out reads with any of these FLAGS (decimal or 0x-hex). The
    /// default is samtools' — UNMAP|SECONDARY|QCFAIL|DUP — without which
    /// duplicates and secondary alignments inflate every depth reported.
    #[arg(short = 'G', long = "excl-flags", default_value_t = 0, value_parser = parse_flags)]
    pub excl_flags: u16,

    /// Remove these FLAGS from the default exclusion mask.
    #[arg(short = 'g', long = "remove-excluded-flags", default_value_t = 0, value_parser = parse_flags)]
    pub remove_excl_flags: u16,

    /// Require at least one of these FLAGS to be present.
    #[arg(long = "incl-flags", default_value_t = 0, value_parser = parse_flags)]
    pub incl_flags: u16,

    /// Require all of these FLAGS to be present.
    #[arg(long = "require-flags", default_value_t = 0, value_parser = parse_flags)]
    pub require_flags: u16,

    /// Minimum base quality.
    #[arg(short = 'q', long = "min-baseq", aliases = ["min-BQ", "min-bq"], default_value_t = 0)]
    pub min_baseq: u8,

    /// BGZF workers for sequential input files (0 or 1 is synchronous, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,

    /// Reference FASTA, required to decode CRAM input (`.fai` must exist alongside).
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,
}

fn parse_flags(s: &str) -> Result<u16, String> {
    let s = s.trim();
    if let Some(hex) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        u16::from_str_radix(hex, 16).map_err(|e| e.to_string())
    } else {
        s.parse::<u16>().map_err(|e| e.to_string())
    }
}
