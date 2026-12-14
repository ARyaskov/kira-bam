use std::path::PathBuf;

use clap::Parser;

#[derive(Parser, Debug)]
pub struct FixmateCliArgs {
    #[command(flatten)]
    pub args: FixmateArgs,

    /// Match samtools' handling of stale mate flags and unavailable base qualities.
    #[arg(long)]
    pub samtools_compat: bool,
}

impl FixmateCliArgs {
    pub fn run_with_policy(self, policy: crate::io::RecordPolicy) -> anyhow::Result<()> {
        crate::fixmate::run_with_profile(
            self.args,
            policy,
            if self.samtools_compat {
                crate::fixmate::Profile::Samtools
            } else {
                crate::fixmate::Profile::Default
            },
        )
    }
}

/// Update mate coordinates, template lengths, flags and MC/MQ tags in grouped input.
#[derive(Parser, Debug)]
pub struct FixmateArgs {
    /// Name-sorted input.
    #[arg(value_name = "IN")]
    pub input: PathBuf,

    /// Output file.
    #[arg(value_name = "OUT")]
    pub output: PathBuf,

    /// Remove unmapped reads and secondary alignments. Retain mapped orphans.
    #[arg(
        short = 'r',
        long = "remove-unmapped-and-secondary",
        alias = "remove-unpaired"
    )]
    pub remove_unpaired: bool,

    /// Add the ms mate score tag used by markdup.
    #[arg(short = 'm', long = "add-mate-score", alias = "add-mc-ms")]
    pub add_mc_ms: bool,

    /// Add the ct template CIGAR tag to the leftmost mapped mate.
    #[arg(short = 'c', long = "template-cigar", alias = "recompute-cigar")]
    pub recompute_cigar: bool,

    /// BGZF output workers for BAM files (0 or 1 uses synchronous output, maximum 8).
    #[arg(short = '@', long = "threads", default_value_t = 0)]
    pub threads: usize,

    /// Write uncompressed BAM.
    #[arg(short = 'u', long = "uncompressed")]
    pub uncompressed: bool,

    /// Do not append a @PG record to the output header.
    #[arg(long = "no-PG")]
    pub no_pg: bool,

    /// Reference FASTA, required to decode CRAM input (`.fai` must exist alongside).
    #[arg(short = 'T', long = "reference")]
    pub reference: Option<PathBuf>,

    /// Proceed even though the header does not declare queryname sort / query
    /// grouping. Only correct if the mates really are adjacent — otherwise every
    /// read is treated as a singleton and the mate fields are destroyed.
    #[arg(long = "assume-query-grouped")]
    pub assume_query_grouped: bool,
}
