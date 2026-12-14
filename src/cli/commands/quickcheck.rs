use anyhow::Result;
use std::io::Write;

use crate::cli::QuickcheckArgs;
use crate::cli::args::quickcheck::QuickcheckCliArgs;
use crate::quickcheck::check;

pub fn cmd_quickcheck(args: QuickcheckArgs) -> Result<()> {
    cmd_quickcheck_with_options(QuickcheckCliArgs {
        inputs: args.inputs,
        verbose: u8::from(args.verbose),
        quiet: false,
        unmapped: args.unrecognized_ok,
    })
}

pub fn cmd_quickcheck_with_options(args: QuickcheckCliArgs) -> Result<()> {
    if let Err(failures) = check(&args.inputs, args.unmapped) {
        let mut stdout = std::io::stdout().lock();
        for (path, error) in &failures.files {
            if !args.quiet || args.verbose >= 2 {
                eprintln!("{}: {error:#}", path.display());
            }
            if args.verbose > 0 {
                writeln!(stdout, "{}", path.display())?;
            }
        }
        return Err(failures.into());
    }
    Ok(())
}
