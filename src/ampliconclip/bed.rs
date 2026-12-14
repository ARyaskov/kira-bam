use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result, ensure};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Strand {
    Forward,
    Reverse,
}

#[derive(Debug)]
pub(crate) struct Row {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub name: Option<String>,
    pub strand: Option<Strand>,
    pub line: usize,
}

pub(crate) fn read(path: &Path) -> Result<Vec<Row>> {
    let file = File::open(path).with_context(|| format!("open BED {}", path.display()))?;
    let mut rows = Vec::new();
    for (i, line) in BufReader::new(file).lines().enumerate() {
        let location = || format!("{}: line {}", path.display(), i + 1);
        let line = line.with_context(location)?;
        let line = line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        rows.push(parse(line, i + 1).with_context(location)?);
    }
    Ok(rows)
}

fn parse(line: &str, number: usize) -> Result<Row> {
    let mut fields = line.split('\t');
    let chrom = fields
        .next()
        .filter(|s| !s.is_empty())
        .context("missing chromosome")?;
    let start = fields
        .next()
        .context("missing BED start")?
        .parse()
        .context("invalid BED start")?;
    let end = fields
        .next()
        .context("missing BED end")?
        .parse()
        .context("invalid BED end")?;
    ensure!(start <= end, "BED start exceeds end");
    ensure!(
        usize::try_from(end).is_ok(),
        "BED end exceeds addressable coordinates"
    );
    let name = fields.next().filter(|s| !s.is_empty() && *s != ".");
    let strand = match fields.nth(1) {
        Some("+") => Some(Strand::Forward),
        Some("-") => Some(Strand::Reverse),
        _ => None,
    };
    Ok(Row {
        chrom: chrom.to_owned(),
        start,
        end,
        name: name.map(str::to_owned),
        strand,
        line: number,
    })
}
