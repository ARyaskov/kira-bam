use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};

use anyhow::{Context, Result, ensure};

use crate::cli::FaidxArgs;
use crate::io::{BufferedOutput, ensure_distinct_output};

#[derive(Debug, Clone)]
pub(crate) struct FaiEntry {
    name: String,
    length: u64,
    offset: u64,
    line_blen: u64,
    line_len: u64,
}

pub fn run(args: FaidxArgs) -> Result<()> {
    let index = build_fai_path(&args.fasta);
    ensure_distinct_output(&args.fasta, &index)?;
    if let Some(out) = args
        .output
        .as_deref()
        .filter(|path| *path != std::path::Path::new("-"))
    {
        ensure_distinct_output(&args.fasta, out)?;
        ensure_distinct_output(&index, out)?;
    }
    let fai = load_or_build_fai(&args.fasta, args.regions.is_empty())?;

    if args.regions.is_empty() {
        return Ok(());
    }

    let mut out = BufferedOutput::create(args.output.as_deref())?;
    let mut fasta_f = File::open(&args.fasta)?;
    let width = args.line_width.max(1);
    let mut buf: Vec<u8> = Vec::new();

    for region in &args.regions {
        let (name, start, end) = parse_region(region);
        let entry = match fai.iter().find(|e| e.name == name) {
            Some(e) => e,
            None => {
                eprintln!("[kira-bam faidx] reference {name} not found");
                continue;
            }
        };

        // Clamp to the sequence, as samtools does. Unclamped, `chr:0-100`
        // underflowed `start - 1` and a too-large end read line breaks and the
        // next record's header straight into the output.
        let start = start.unwrap_or(1).max(1);
        let end = end.unwrap_or(entry.length).min(entry.length);
        writeln!(out, ">{name}:{start}-{end}")?;
        if start > end {
            eprintln!(
                "[kira-bam faidx] {region}: empty range after clamping to {name}:1-{} \
                 (start {start} > end {end})",
                entry.length
            );
            continue;
        }

        // Wrap at `width` across the whole region rather than per file chunk:
        // the reads are bounded by the FASTA's own line length, so wrapping
        // inside the loop emitted short lines wherever those disagreed.
        let mut col = 0usize;
        let mut remaining = (end - start + 1) as usize;
        let mut pos_in_seq = start - 1;
        while remaining > 0 {
            let chunk = read_at(&mut fasta_f, entry, pos_in_seq, remaining, &mut buf)?;
            if chunk == 0 {
                break;
            }
            let mut rest: &[u8] = &buf[..chunk];
            while !rest.is_empty() {
                let take = (width - col).min(rest.len());
                out.write_all(&rest[..take])?;
                col += take;
                rest = &rest[take..];
                if col == width {
                    out.write_all(b"\n")?;
                    col = 0;
                }
            }
            pos_in_seq += chunk as u64;
            remaining -= chunk;
        }
        if col > 0 {
            out.write_all(b"\n")?;
        }
    }
    out.finish()
}

/// Read up to one FASTA line's worth of bases starting at `pos_in_seq`
/// (0-based within the sequence) into `buf`, returning how many landed there.
fn read_at(
    f: &mut File,
    entry: &FaiEntry,
    pos_in_seq: u64,
    remaining: usize,
    buf: &mut Vec<u8>,
) -> Result<usize> {
    if entry.line_blen == 0 {
        anyhow::bail!(
            "{}: .fai reports a line length of 0; the index is malformed",
            entry.name
        );
    }
    let line_idx = pos_in_seq / entry.line_blen;
    let in_line = pos_in_seq % entry.line_blen;
    let file_offset = entry.offset + line_idx * entry.line_len + in_line;
    let chunk = (entry.line_blen - in_line).min(remaining as u64) as usize;
    buf.resize(chunk, 0);
    f.seek(SeekFrom::Start(file_offset))?;
    f.read_exact(&mut buf[..chunk])
        .with_context(|| format!("read {} at offset {file_offset}", entry.name))?;
    Ok(chunk)
}

/// Load the `.fai`, building it when absent — or when it predates the FASTA.
/// A stale index still parses, so its wrong offsets would otherwise be used
/// silently and return the wrong bases.
fn load_or_build_fai(fasta: &std::path::Path, require_index: bool) -> Result<Vec<FaiEntry>> {
    let fai_path = build_fai_path(fasta);
    if fai_path.exists() {
        if !is_stale(fasta, &fai_path) {
            return read_fai(&fai_path, std::fs::metadata(fasta)?.len());
        }
        eprintln!(
            "[kira-bam faidx] {} is older than {} — rebuilding",
            fai_path.display(),
            fasta.display()
        );
    }
    let entries = build_fai(fasta).context("build .fai")?;
    if let Err(e) = write_fai(&fai_path, &entries) {
        if require_index {
            return Err(e).with_context(|| format!("write {}", fai_path.display()));
        }
        // An unwritable directory is no reason to fail the query itself.
        eprintln!(
            "[kira-bam faidx] could not write {}: {e:#}",
            fai_path.display()
        );
    }
    Ok(entries)
}

/// Was `derived` last modified before `source`? Unknown timestamps count as
/// fresh — a missing mtime is not evidence of staleness.
pub(crate) fn is_stale(source: &std::path::Path, derived: &std::path::Path) -> bool {
    let modified = |p: &std::path::Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    match (modified(source), modified(derived)) {
        (Some(src), Some(der)) => der < src,
        _ => false,
    }
}

fn build_fai_path(fasta: &std::path::Path) -> std::path::PathBuf {
    let mut s = fasta.as_os_str().to_os_string();
    s.push(".fai");
    std::path::PathBuf::from(s)
}

fn build_fai(fasta: &std::path::Path) -> Result<Vec<FaiEntry>> {
    let f = File::open(fasta).context("open FASTA")?;
    let mut reader = BufReader::new(f);

    let mut entries: Vec<FaiEntry> = Vec::new();
    let mut current: Option<FaiEntry> = None;
    let mut file_pos: u64 = 0;
    let mut buf = String::new();
    let mut previous_line = None;
    let mut line_number = 0;

    loop {
        buf.clear();
        let n = reader.read_line(&mut buf)?;
        if n == 0 {
            break;
        }
        line_number += 1;
        let trimmed_no_newline = buf.trim_end_matches('\n').trim_end_matches('\r');
        let line_bytes = n as u64;
        let line_blen = trimmed_no_newline.len() as u64;

        if buf.starts_with('>') {
            if let Some(e) = current.take() {
                entries.push(e);
            }
            let name = trimmed_no_newline[1..]
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string();
            file_pos += line_bytes;
            previous_line = None;
            current = Some(FaiEntry {
                name,
                length: 0,
                offset: file_pos,
                line_blen: 0,
                line_len: 0,
            });
        } else if let Some(c) = current.as_mut() {
            ensure!(
                line_blen > 0
                    && (c.length == 0 || line_blen <= c.line_blen)
                    && previous_line.is_none_or(|geometry| geometry == (c.line_blen, c.line_len)),
                "{}: line {line_number}: inconsistent FASTA line width for {}",
                fasta.display(),
                c.name
            );
            if c.line_blen == 0 {
                c.line_blen = line_blen;
                c.line_len = line_bytes;
            }
            c.length += line_blen;
            previous_line = Some((line_blen, line_bytes));
            file_pos += line_bytes;
        } else {
            file_pos += line_bytes;
        }
    }
    if let Some(e) = current.take() {
        entries.push(e);
    }
    Ok(entries)
}

fn write_fai(path: &std::path::Path, entries: &[FaiEntry]) -> Result<()> {
    let mut f = BufferedOutput::create(Some(path))?;
    for e in entries {
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}",
            e.name, e.length, e.offset, e.line_blen, e.line_len
        )?;
    }
    f.finish()
}

fn read_fai(path: &std::path::Path, fasta_len: u64) -> Result<Vec<FaiEntry>> {
    let f = File::open(path)?;
    let mut entries = Vec::new();
    for (index, line) in BufReader::new(f).lines().enumerate() {
        let location = || format!("{}: line {}", path.display(), index + 1);
        let line = line.with_context(location)?;
        entries.push(parse_fai_entry(&line, fasta_len).with_context(location)?);
    }
    Ok(entries)
}

fn parse_fai_entry(line: &str, fasta_len: u64) -> Result<FaiEntry> {
    let fields: Vec<_> = line.split('\t').collect();
    let [name, length, offset, line_blen, line_len] = fields.as_slice() else {
        anyhow::bail!("expected five .fai fields");
    };
    let entry = FaiEntry {
        name: (*name).to_owned(),
        length: length.parse().context("invalid sequence length")?,
        offset: offset.parse().context("invalid sequence offset")?,
        line_blen: line_blen.parse().context("invalid bases per line")?,
        line_len: line_len.parse().context("invalid bytes per line")?,
    };
    ensure!(
        !name.is_empty() && entry.offset <= fasta_len,
        "invalid reference name or offset"
    );
    if entry.length > 0 {
        ensure!(
            entry.line_blen > 0 && entry.line_len >= entry.line_blen,
            "invalid line geometry"
        );
        let last = entry.length - 1;
        let last_offset = (last / entry.line_blen)
            .checked_mul(entry.line_len)
            .and_then(|span| entry.offset.checked_add(span))
            .and_then(|offset| offset.checked_add(last % entry.line_blen));
        ensure!(
            last_offset.is_some_and(|offset| offset < fasta_len),
            ".fai range exceeds FASTA file"
        );
    }
    Ok(entry)
}

fn parse_region(s: &str) -> (String, Option<u64>, Option<u64>) {
    // Split on the *last* colon and only if the tail parses as a range: contig
    // names may contain colons themselves (HLA alleles, for one).
    let Some((name, rest)) = s.rsplit_once(':') else {
        return (s.to_string(), None, None);
    };
    let rest = rest.replace(',', "");
    let parsed = match rest.split_once('-') {
        Some((a, b)) => {
            let start = if a.is_empty() { None } else { a.parse().ok() };
            let end = if b.is_empty() { None } else { b.parse().ok() };
            let start_ok = a.is_empty() || start.is_some();
            let end_ok = b.is_empty() || end.is_some();
            if start_ok && end_ok && !(a.is_empty() && b.is_empty()) {
                Some((start, end))
            } else {
                None
            }
        }
        None => rest.parse().ok().map(|s| (Some(s), None)),
    };
    match parsed {
        Some((start, end)) => (name.to_string(), start, end),
        None => (s.to_string(), None, None),
    }
}

const WINDOW_BASES: usize = 64 * 1024;

/// Random-access FASTA backed by its `.fai`, caching one contig at a time.
///
/// Coordinate-sorted input touches references in header order, so holding only
/// the current one bounds memory by the largest contig (~250 MB for human
/// chr1) instead of the whole genome (~3.1 GB, which loading every record into
/// a map cost — twice over, since uppercasing copied it again).
pub struct RefCache {
    file: File,
    entries: Vec<FaiEntry>,
    names: std::collections::HashMap<String, usize>,
    /// Index into `entries` of the contig currently in `seq`.
    cached: Option<usize>,
    /// Zero-based coordinate of seq[0]. Only mpileup -B uses partial contigs.
    start: usize,
    windowed: bool,
    /// Preserve FASTA soft masking for mpileup's reference column.
    preserve_case: bool,
    /// Cached contig without line endings.
    seq: Vec<u8>,
}

impl RefCache {
    pub fn open(fasta: &std::path::Path) -> Result<Self> {
        ensure_distinct_output(fasta, &build_fai_path(fasta))?;
        let entries = load_or_build_fai(fasta, false)?;
        let mut names = std::collections::HashMap::with_capacity(entries.len());
        for (index, entry) in entries.iter().enumerate() {
            ensure!(
                names.insert(entry.name.clone(), index).is_none(),
                "duplicate FASTA reference {}",
                entry.name
            );
        }
        let file =
            File::open(fasta).with_context(|| format!("open reference {}", fasta.display()))?;
        Ok(Self {
            file,
            entries,
            names,
            cached: None,
            start: 0,
            windowed: false,
            preserve_case: false,
            seq: Vec::new(),
        })
    }

    pub(crate) fn open_preserving_case(fasta: &std::path::Path, windowed: bool) -> Result<Self> {
        let mut cache = Self::open(fasta)?;
        cache.preserve_case = true;
        cache.windowed = windowed;
        Ok(cache)
    }

    pub(crate) fn reference_length(&self, name: &str) -> Option<u64> {
        self.names
            .get(name)
            .map(|&index| self.entries[index].length)
    }

    /// The full sequence of `name`, loading it if another contig is cached.
    /// `None` when the FASTA has no such record.
    pub fn sequence(&mut self, name: &str) -> Result<Option<&[u8]>> {
        let Some(&idx) = self.names.get(name) else {
            return Ok(None);
        };
        let length = self.entries[idx].length;
        if self.cached != Some(idx) || self.start != 0 || self.seq.len() as u64 != length {
            self.load(idx, 0, length)?;
        }
        Ok(Some(&self.seq))
    }

    /// Nonempty suffix of the current window from zero-based `pos`, or
    /// None outside the reference. Call again to cross a window boundary.
    #[inline]
    pub(crate) fn bases_from(&mut self, name: &str, pos: usize) -> Result<Option<&[u8]>> {
        if let Some(idx) = self.cached
            && pos.wrapping_sub(self.start) < self.seq.len()
            && self.entries[idx].name == name
        {
            return Ok(Some(&self.seq[pos - self.start..]));
        }
        let Some(&idx) = self.names.get(name) else {
            return Ok(None);
        };
        let length = self.entries[idx].length;
        if pos as u64 >= length {
            return Ok(None);
        }
        let (start, count) = if self.windowed {
            let start = pos / WINDOW_BASES * WINDOW_BASES;
            (start, (length - start as u64).min(WINDOW_BASES as u64))
        } else {
            (0, length)
        };
        self.load(idx, start, count)?;
        Ok(Some(&self.seq[pos - start..]))
    }

    fn load(&mut self, idx: usize, start: usize, length: u64) -> Result<()> {
        self.cached = None;
        self.seq.clear();
        self.start = start;
        if length == 0 {
            self.cached = Some(idx);
            return Ok(());
        }
        let FaiEntry {
            name,
            offset,
            line_blen,
            line_len,
            ..
        } = &self.entries[idx];
        let (line_blen, line_len) = (*line_blen, *line_len);
        ensure!(
            line_blen > 0,
            "{name}: .fai reports a line length of 0; the index is malformed"
        );
        // Both endpoints lie inside the extent checked when reading the index.
        let byte_offset = |pos: u64| offset + pos / line_blen * line_len + pos % line_blen;
        let offset = byte_offset(start as u64);
        let last = start as u64 + (length - 1);
        let span = byte_offset(last) - offset + 1;
        self.seq.resize(usize::try_from(span)?, 0);
        self.file
            .seek(SeekFrom::Start(offset))
            .and_then(|_| self.file.read_exact(&mut self.seq))
            .with_context(|| format!("read {name} from the reference"))?;
        // Move whole FASTA lines instead of branching on every base. Check
        // separators and the compacted sequence so a bad index cannot
        // silently shift a reference coordinate.
        let first = line_blen - start as u64 % line_blen;
        if self.preserve_case && first < length && matches!(line_len - line_blen, 1 | 2) {
            let bases = usize::try_from(line_blen)?;
            let stride = usize::try_from(line_len)?;
            let mut dest = usize::try_from(first)?;
            let next_line = dest + (stride - bases);
            for src in (next_line..self.seq.len()).step_by(stride) {
                ensure!(
                    matches!(&self.seq[src - (stride - bases)..src], b"\n" | b"\r\n"),
                    "{name}: line endings differ from .fai"
                );
                let count = bases.min(self.seq.len() - src);
                self.seq.copy_within(src..src + count, dest);
                dest += count;
            }
            self.seq.truncate(dest);
            ensure!(
                !self.seq.contains(&b'\n') && !self.seq.contains(&b'\r'),
                "{name}: line width differs from .fai"
            );
        } else {
            self.seq.retain(|b| !matches!(b, b'\n' | b'\r'));
        }
        if !self.preserve_case {
            self.seq.make_ascii_uppercase();
        }
        ensure!(
            self.seq.len() as u64 == length,
            "{name}: sequence length differs from .fai"
        );
        self.cached = Some(idx);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partial_reads_stay_bounded_and_do_not_poison_a_full_lookup() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("long.fa");
        let bases = "aCgT".repeat(WINDOW_BASES);
        std::fs::write(&path, format!(">long\n{bases}\n>short\nTc\n")).unwrap();
        let mut cache = RefCache::open_preserving_case(&path, true).unwrap();
        for pos in [0, WINDOW_BASES - 1, WINDOW_BASES, bases.len() - 1, 3] {
            let chunk = cache.bases_from("long", pos).unwrap().unwrap();
            assert_eq!(chunk, &bases.as_bytes()[pos..pos + chunk.len()]);
            assert!(cache.seq.len() <= WINDOW_BASES);
        }
        assert_eq!(cache.bases_from("short", 1).unwrap().unwrap(), b"c");
        assert!(cache.bases_from("short", 2).unwrap().is_none());
        assert_eq!(
            cache.bases_from("long", WINDOW_BASES - 1).unwrap().unwrap(),
            b"T"
        );
        assert_eq!(cache.sequence("long").unwrap().unwrap(), bases.as_bytes());
    }
}
