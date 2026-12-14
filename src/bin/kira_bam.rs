use anyhow::Result;
use clap::{Parser, Subcommand};
use std::process::ExitCode;

use kira_bam::cli::{
    AddReplaceRgArgs, AmpliconclipArgs, AmpliconstatsArgs, BedcovArgs, CalmdArgs, CatArgs,
    CollateArgs, ConsensusArgs, CoverageArgs, DepthArgs, DictArgs, FaidxArgs, FastqArgs,
    FlagstatArgs, FqidxArgs, HeadArgs, IdxstatsArgs, ImportArgs, IndexArgs, MergeArgs,
    ReheaderArgs, SamplesArgs, SortArgs, SplitArgs, StatsArgs, TviewArgs, ViewArgs,
    cmd_ampliconstats, cmd_bedcov, cmd_cat, cmd_dict, cmd_faidx, cmd_fastq, cmd_flagstat,
    cmd_fqidx, cmd_head, cmd_idxstats, cmd_import, cmd_index, cmd_merge, cmd_samples, cmd_stats,
    cmd_tview,
};

#[derive(Parser)]
#[command(name = "kira-bam")]
#[command(
    about = "High-performance BAM/SAM/CRAM toolkit (samtools-compatible)",
    version,
    author
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(clap::Args)]
struct EncodeArgs<T: clap::Args> {
    #[command(flatten)]
    args: T,
    /// Skip invalid records at encoding and print JSON counters to stderr.
    /// Input parsing and stream errors remain fatal.
    #[arg(long)]
    skip_invalid: bool,
}

impl<T: clap::Args> EncodeArgs<T> {
    fn run(self, run: impl FnOnce(T, kira_bam::io::RecordPolicy) -> Result<()>) -> Result<()> {
        use kira_bam::io::RecordPolicy;
        run(
            self.args,
            if self.skip_invalid {
                RecordPolicy::SkipInvalid
            } else {
                RecordPolicy::Strict
            },
        )
    }
}

#[derive(Subcommand)]
enum Commands {
    View(EncodeArgs<ViewArgs>),
    Flagstat(FlagstatArgs),
    Sort(EncodeArgs<SortArgs>),
    Index(IndexArgs),
    Merge(MergeArgs),
    Markdup(kira_bam::cli::args::markdup::MarkdupCliArgs),
    Fixmate(EncodeArgs<kira_bam::cli::args::fixmate::FixmateCliArgs>),
    Idxstats(IdxstatsArgs),
    Quickcheck(kira_bam::cli::args::quickcheck::QuickcheckCliArgs),
    Depth {
        #[command(flatten)]
        args: DepthArgs,
        /// Emit zero-depth rows within alignments even without -a.
        #[arg(long)]
        samtools_compat: bool,
    },
    Coverage {
        #[command(flatten)]
        args: CoverageArgs,
        /// How to report unavailable quality values after samtools filtering.
        #[arg(long, value_enum, default_value = "samtools")]
        quality_policy: kira_bam::coverage::QualityPolicy,
    },
    Stats(StatsArgs),
    Fastq(FastqArgs),
    Calmd {
        #[command(flatten)]
        encoding: EncodeArgs<CalmdArgs>,
        /// Match samtools calmd's treatment of equal non-N ambiguity codes instead of counting them as mismatches.
        #[arg(long = "samtools-compat")]
        samtools_compat: bool,
    },
    Head(HeadArgs),
    Cat(CatArgs),
    Reheader(EncodeArgs<ReheaderArgs>),
    Dict(DictArgs),
    Split(EncodeArgs<SplitArgs>),
    Addreplacerg(EncodeArgs<AddReplaceRgArgs>),
    Collate(EncodeArgs<CollateArgs>),
    Bedcov(BedcovArgs),
    Samples(SamplesArgs),
    Consensus {
        #[command(flatten)]
        args: ConsensusArgs,
        /// Calling rule for each column.
        #[arg(long, value_enum, default_value = "majority")]
        mode: kira_bam::consensus::Mode,
        /// Emit supported insertions and omit supported deleted bases.
        #[arg(long)]
        indels: bool,
    },
    Mpileup(kira_bam::cli::args::mpileup::MpileupCliArgs),
    Faidx(FaidxArgs),
    Fqidx(FqidxArgs),
    Ampliconclip(EncodeArgs<AmpliconclipArgs>),
    Ampliconstats(AmpliconstatsArgs),
    Import(ImportArgs),
    Tview(TviewArgs),
}

/// Turn a library panic into a tool error. noodles reports some malformed-input
/// cases with `expect` rather than an `io::Error` — a CRAM that cannot be
/// resolved against its reference among them.
fn install_panic_hook() {
    let default_hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let msg = info
            .payload()
            .downcast_ref::<&str>()
            .map(|s| (*s).to_string())
            .or_else(|| info.payload().downcast_ref::<String>().cloned());
        match msg {
            Some(msg) => {
                eprintln!("[kira-bam] error: {msg}");
                eprintln!(
                    "[kira-bam] this came from a library assertion, which usually means \
                     malformed input or a missing reference (`-T/--reference` for CRAM)."
                );
                if std::env::var_os("KIRA_BAM_BACKTRACE").is_some() {
                    default_hook(info);
                }
            }
            None => default_hook(info),
        }
        std::process::exit(2);
    }));
}

fn main() -> Result<ExitCode> {
    install_panic_hook();
    let cli = Cli::parse();
    let result = dispatch(cli.command);
    // A closed downstream pipe is a normal end of work.
    match result {
        Ok(()) => Ok(ExitCode::SUCCESS),
        Err(e) if kira_bam::io::is_broken_pipe(&e) => Ok(ExitCode::SUCCESS),
        Err(e) if e.is::<kira_bam::quickcheck::CheckFailures>() => {
            let failure = e.downcast::<kira_bam::quickcheck::CheckFailures>()?;
            Ok(ExitCode::from(failure.exit_code()))
        }
        Err(e) => Err(e),
    }
}

fn dispatch(command: Commands) -> Result<()> {
    match command {
        Commands::View(a) => a.run(kira_bam::view::run_with_policy),
        Commands::Flagstat(a) => cmd_flagstat(a),
        Commands::Sort(a) => a.run(kira_bam::sort::run_with_policy),
        Commands::Index(a) => cmd_index(a),
        Commands::Merge(a) => cmd_merge(a),
        Commands::Markdup(a) => a.run(),
        Commands::Fixmate(a) => {
            a.run(kira_bam::cli::args::fixmate::FixmateCliArgs::run_with_policy)
        }
        Commands::Idxstats(a) => cmd_idxstats(a),
        Commands::Quickcheck(a) => {
            kira_bam::cli::commands::quickcheck::cmd_quickcheck_with_options(a)
        }
        Commands::Depth {
            args,
            samtools_compat,
        } => kira_bam::depth::run_with_span_zeros(args, samtools_compat),
        Commands::Coverage {
            args,
            quality_policy,
        } => kira_bam::coverage::run_with_policy(args, quality_policy),
        Commands::Stats(a) => cmd_stats(a),
        Commands::Fastq(a) => cmd_fastq(a),
        Commands::Calmd {
            encoding,
            samtools_compat,
        } => encoding.run(|args, policy| {
            let profile = if samtools_compat {
                kira_bam::calmd::Profile::Samtools
            } else {
                kira_bam::calmd::Profile::SamTags
            };
            kira_bam::calmd::run_with_profile(args, policy, profile)
        }),
        Commands::Head(a) => cmd_head(a),
        Commands::Cat(a) => cmd_cat(a),
        Commands::Reheader(a) => a.run(kira_bam::reheader::run_with_policy),
        Commands::Dict(a) => cmd_dict(a),
        Commands::Split(a) => a.run(kira_bam::split::run_with_policy),
        Commands::Addreplacerg(a) => a.run(kira_bam::addreplacerg::run_with_policy),
        Commands::Collate(a) => a.run(kira_bam::collate::run_with_policy),
        Commands::Bedcov(a) => cmd_bedcov(a),
        Commands::Samples(a) => cmd_samples(a),
        Commands::Consensus { args, mode, indels } => {
            kira_bam::consensus::run_with_mode(args, mode, indels)
        }
        Commands::Mpileup(a) => a.run(),
        Commands::Faidx(a) => cmd_faidx(a),
        Commands::Fqidx(a) => cmd_fqidx(a),
        Commands::Ampliconclip(a) => a.run(kira_bam::ampliconclip::run_with_policy),
        Commands::Ampliconstats(a) => cmd_ampliconstats(a),
        Commands::Import(a) => cmd_import(a),
        Commands::Tview(a) => cmd_tview(a),
    }
}

#[cfg(test)]
mod tests {
    use clap::CommandFactory;

    #[test]
    fn cli_definition_is_valid() {
        super::Cli::command().debug_assert();
    }
}
