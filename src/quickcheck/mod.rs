use std::fs::File;
use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use flate2::read::MultiGzDecoder;
use noodles_bam as bam;
use noodles_cram as cram;
use noodles_sam as sam;

use crate::cli::QuickcheckArgs;
use crate::io::{BGZF_EOF, is_bgzf_header};

mod legacy_cram;

const OPEN_FAILED: u8 = 2;
const UNKNOWN_FORMAT: u8 = 4;
const BAD_HEADER: u8 = 8;
const MISSING_EOF: u8 = 16;

// CRAM 2.1 and 3.x define different EOF container wire representations.
const CRAM_2_1_EOF: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];
const CRAM_3_EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

#[derive(Debug)]
pub struct CheckFailures {
    pub files: Vec<(PathBuf, anyhow::Error)>,
}

impl std::fmt::Display for CheckFailures {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "quickcheck failed for {} file(s)", self.files.len())
    }
}

impl std::error::Error for CheckFailures {}

impl CheckFailures {
    /// The bitwise union of the samtools quickcheck status values.
    pub fn exit_code(&self) -> u8 {
        self.files.iter().fold(0, |code, (_, error)| {
            code | error.downcast_ref::<FileError>().map_or(1, |e| e.code)
        })
    }
}

#[derive(Debug, Default)]
struct FileError {
    code: u8,
    diagnostics: Vec<anyhow::Error>,
}

impl FileError {
    fn new(code: u8, diagnostic: anyhow::Error) -> Self {
        Self {
            code,
            diagnostics: vec![diagnostic],
        }
    }

    fn add(&mut self, code: u8, diagnostic: anyhow::Error) {
        self.code |= code;
        self.diagnostics.push(diagnostic);
    }
}

impl std::fmt::Display for FileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for (i, error) in self.diagnostics.iter().enumerate() {
            if i > 0 {
                f.write_str("; ")?;
            }
            write!(f, "{error:#}")?;
        }
        Ok(())
    }
}

impl std::error::Error for FileError {}

pub fn run(args: QuickcheckArgs) -> Result<()> {
    check(&args.inputs, args.unrecognized_ok)?;
    Ok(())
}

pub fn check(inputs: &[PathBuf], unmapped: bool) -> std::result::Result<(), CheckFailures> {
    let files = inputs
        .iter()
        .filter_map(|path| {
            check_one(path, unmapped)
                .err()
                .map(|err| (path.clone(), err))
        })
        .collect::<Vec<_>>();
    if files.is_empty() {
        Ok(())
    } else {
        Err(CheckFailures { files })
    }
}

fn check_one(path: &Path, unmapped: bool) -> Result<()> {
    if path == Path::new("-") {
        let (header, _) = probe(io::stdin().lock())?;
        return check_targets(header, unmapped)
            .map_err(|error| FileError::new(BAD_HEADER, error).into());
    }

    let mut file = File::open(path).map_err(|error| {
        FileError::new(OPEN_FAILED, anyhow::Error::new(error).context("open input"))
    })?;
    let (header, marker) = probe(&mut file)?;
    let mut errors = FileError::default();
    if let Err(error) = check_targets(header, unmapped) {
        errors.add(BAD_HEADER, error);
    }
    if let Some(eof) = marker
        && file.metadata()?.is_file()
        && let Err(error) = check_eof(&mut file, eof)
    {
        errors.add(MISSING_EOF, error);
    }
    if errors.code == 0 {
        Ok(())
    } else {
        Err(errors.into())
    }
}

#[derive(Clone, Copy)]
enum Eof {
    Bgzf,
    Cram21,
    Cram3,
}

fn probe(mut input: impl Read) -> Result<(Result<sam::Header>, Option<Eof>)> {
    let mut prefix = Vec::new();
    (&mut input)
        .take(64)
        .read_to_end(&mut prefix)
        .map_err(|error| FileError::new(OPEN_FAILED, error.into()))?;
    let gzip = prefix.starts_with(&[0x1f, 0x8b]);
    let bgzf = gzip && is_bgzf_header(&prefix);
    let input = Cursor::new(prefix).chain(input);
    if gzip {
        return inspect(MultiGzDecoder::new(input), bgzf.then_some(Eof::Bgzf));
    }
    inspect(input, None)
}

fn inspect(
    mut input: impl Read,
    compressed_eof: Option<Eof>,
) -> Result<(Result<sam::Header>, Option<Eof>)> {
    let mut magic = Vec::new();
    (&mut input)
        .take(6)
        .read_to_end(&mut magic)
        .map_err(|error| FileError::new(OPEN_FAILED, error.into()))?;
    if magic.starts_with(b"BAM\x01") {
        let mut reader = bam::io::Reader::from(Cursor::new(magic).chain(input));
        return Ok((
            reader.read_header().context("invalid BAM header"),
            compressed_eof,
        ));
    }
    if magic.starts_with(b"CRAM") {
        let (major, minor) = (magic.get(4).copied(), magic.get(5).copied());
        let (header, eof) = match (major, minor) {
            (Some(3), Some(_)) => {
                let mut reader = cram::io::Reader::new(Cursor::new(magic).chain(input));
                (
                    reader.read_header().context("invalid CRAM header"),
                    Some(Eof::Cram3),
                )
            }
            (Some(2), Some(minor @ 0..=1)) => {
                let header = legacy_cram::read_header(Cursor::new(magic).chain(input), 2);
                (
                    header.context("invalid CRAM header"),
                    (minor == 1).then_some(Eof::Cram21),
                )
            }
            (Some(1), Some(0)) => {
                let header = legacy_cram::read_header(Cursor::new(magic).chain(input), 1);
                (header.context("invalid CRAM header"), None)
            }
            _ => (
                Err(anyhow::anyhow!("unsupported or truncated CRAM version")),
                None,
            ),
        };
        return Ok((header, compressed_eof.or(eof)));
    }

    // A SAM parser accepts an empty header before an arbitrary text line.
    // Identify recognized sequence content before accepting a targetless file.
    let mut prefix = magic;
    (&mut input)
        .take(1024u64.saturating_sub(prefix.len() as u64))
        .read_to_end(&mut prefix)
        .map_err(|error| FileError::new(OPEN_FAILED, error.into()))?;
    let sam_header = [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"]
        .iter()
        .any(|signature| prefix.starts_with(*signature));
    let header = if sam_header || looks_like_sam_record(&prefix) {
        let mut reader = sam::io::Reader::new(BufReader::new(Cursor::new(prefix).chain(input)));
        reader.read_header().context("invalid SAM header")
    } else if looks_like_fastx(&prefix) {
        // htslib treats FASTA/FASTQ as sequence data with an empty dictionary.
        Ok(sam::Header::default())
    } else {
        return Err(FileError::new(
            UNKNOWN_FORMAT,
            anyhow::anyhow!("unrecognized sequence format"),
        )
        .into());
    };
    Ok((header, compressed_eof))
}

fn looks_like_sam_record(prefix: &[u8]) -> bool {
    let (first, complete) = match prefix.iter().position(|&byte| byte == b'\n') {
        Some(end) => (&prefix[..end], true),
        None => (prefix, prefix.len() < 1024),
    };
    let Ok(first) = std::str::from_utf8(first) else {
        return false;
    };
    let fields = first
        .trim_end_matches('\r')
        .split('\t')
        .take(11)
        .collect::<Vec<_>>();
    if fields.len() < if complete { 11 } else { 9 } {
        return false;
    }
    !fields[0].is_empty()
        && fields[1].parse::<u16>().is_ok()
        && fields[3].parse::<u32>().is_ok()
        && fields[4].parse::<u8>().is_ok()
        && (fields[5] == "*"
            || (fields[5].bytes().any(|byte| byte.is_ascii_digit())
                && fields[5]
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || b"MIDNSHP=X".contains(&byte))))
        && fields[7].parse::<u32>().is_ok()
        && fields[8].parse::<i32>().is_ok()
}

fn looks_like_fastx(prefix: &[u8]) -> bool {
    if !matches!(prefix.first(), Some(b'@' | b'>')) {
        return false;
    }
    let mut lines = prefix.splitn(3, |&byte| byte == b'\n');
    let heading = lines.next().unwrap_or_default();
    let Some(bases) = lines.next() else {
        return false;
    };
    let bases = bases.strip_suffix(b"\r").unwrap_or(bases);
    heading.len() > 1
        && heading
            .iter()
            .all(|byte| byte.is_ascii_graphic() || byte.is_ascii_whitespace())
        && !bases.is_empty()
        && bases
            .iter()
            .all(|byte| b"ACMGRSVTWYHKDBNU0123".contains(&byte.to_ascii_uppercase()))
}

fn check_targets(header: Result<sam::Header>, unmapped: bool) -> Result<()> {
    let header = header?;
    ensure!(
        unmapped || !header.reference_sequences().is_empty(),
        "header has no reference targets; pass -u for unmapped input"
    );
    Ok(())
}

fn check_eof(file: &mut File, marker: Eof) -> Result<()> {
    let (name, expected): (_, &[u8]) = match marker {
        Eof::Bgzf => ("BGZF", &BGZF_EOF),
        Eof::Cram21 => ("CRAM", &CRAM_2_1_EOF),
        Eof::Cram3 => ("CRAM", &CRAM_3_EOF),
    };
    let mut read_tail = || -> Result<[u8; 38]> {
        let mut tail = [0; 38];
        file.seek(SeekFrom::End(-(expected.len() as i64)))?;
        file.read_exact(&mut tail[..expected.len()])?;
        Ok(tail)
    };
    let mut tail = read_tail().with_context(|| format!("could not read {name} EOF marker"))?;
    if !matches!(marker, Eof::Bgzf) {
        // Early CRAM writers differed in the unused high nibble of this ITF8 byte.
        tail[8] &= 0x0f;
    }
    ensure!(
        &tail[..expected.len()] == expected,
        "missing {name} EOF marker"
    );
    Ok(())
}
