use std::fs::File;
use std::io::{BufReader, Write};

use anyhow::{Context, Result};
use noodles_fasta as fasta;

use crate::cli::DictArgs;
use crate::io::BufferedOutput;

pub fn run(args: DictArgs) -> Result<()> {
    let f = File::open(&args.fasta).with_context(|| format!("open {}", args.fasta.display()))?;
    let mut reader = fasta::io::Reader::new(BufReader::with_capacity(1 << 20, f));

    let mut out = BufferedOutput::create(args.output.as_deref())?;

    writeln!(out, "@HD\tVN:1.6\tSO:unsorted")?;
    for result in reader.records() {
        let record = result.context("read FASTA record")?;
        let name = std::str::from_utf8(record.name()).context("non-UTF8 ref name")?;
        let seq = record.sequence().as_ref();
        let len = seq.iter().filter(|base| base.is_ascii_graphic()).count();
        let m5 = md5_of(seq);
        write!(out, "@SQ\tSN:{name}\tLN:{len}\tM5:{m5}")?;
        if let Some(a) = &args.assembly {
            write!(out, "\tAS:{a}")?;
        }
        if let Some(s) = &args.species {
            write!(out, "\tSP:{s}")?;
        }
        if let Some(u) = &args.uri {
            write!(out, "\tUR:{u}")?;
        }
        writeln!(out)?;
    }
    out.finish()
}

/// SAM M5 hashes uppercase printable ASCII, ignoring spaces and line endings.
pub(crate) fn md5_of(seq: &[u8]) -> String {
    let mut digest = ReferenceMd5::new();
    digest.update(seq);
    digest.finish()
}

fn hex_lower(bytes: &[u8]) -> String {
    let mut s = String::with_capacity(bytes.len() * 2);
    use std::fmt::Write;
    for b in bytes {
        let _ = write!(s, "{b:02x}");
    }
    s
}

// --- Tiny MD5 (RFC 1321) implementation. Vetted enough for SAM M5 tag. ---
pub(crate) struct ReferenceMd5 {
    state: [u32; 4],
    block: [u8; 64],
    length: u64,
}

impl ReferenceMd5 {
    pub(crate) fn new() -> Self {
        Self {
            state: [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476],
            block: [0; 64],
            length: 0,
        }
    }

    pub(crate) fn update(&mut self, input: &[u8]) {
        let mut used = self.length as usize % 64;
        for base in input.iter().filter(|base| base.is_ascii_graphic()) {
            self.block[used] = base.to_ascii_uppercase();
            used += 1;
            self.length += 1;
            if used == 64 {
                process_block(&mut self.state, &self.block);
                used = 0;
            }
        }
    }

    pub(crate) fn finish(mut self) -> String {
        let used = self.length as usize % 64;
        self.block[used..].fill(0);
        self.block[used] = 0x80;
        if used >= 56 {
            process_block(&mut self.state, &self.block);
            self.block.fill(0);
        }
        self.block[56..].copy_from_slice(&self.length.wrapping_mul(8).to_le_bytes());
        process_block(&mut self.state, &self.block);
        let mut out = [0u8; 16];
        for (dest, word) in out.as_chunks_mut::<4>().0.iter_mut().zip(self.state) {
            dest.copy_from_slice(&word.to_le_bytes());
        }
        hex_lower(&out)
    }
}

fn process_block(state: &mut [u32; 4], chunk: &[u8; 64]) {
    let [a0, b0, c0, d0] = *state;
    let s = [
        7u32, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9, 14, 20,
        5, 9, 14, 20, 5, 9, 14, 20, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 6,
        10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
    ];
    let k = [
        0xd76aa478u32,
        0xe8c7b756,
        0x242070db,
        0xc1bdceee,
        0xf57c0faf,
        0x4787c62a,
        0xa8304613,
        0xfd469501,
        0x698098d8,
        0x8b44f7af,
        0xffff5bb1,
        0x895cd7be,
        0x6b901122,
        0xfd987193,
        0xa679438e,
        0x49b40821,
        0xf61e2562,
        0xc040b340,
        0x265e5a51,
        0xe9b6c7aa,
        0xd62f105d,
        0x02441453,
        0xd8a1e681,
        0xe7d3fbc8,
        0x21e1cde6,
        0xc33707d6,
        0xf4d50d87,
        0x455a14ed,
        0xa9e3e905,
        0xfcefa3f8,
        0x676f02d9,
        0x8d2a4c8a,
        0xfffa3942,
        0x8771f681,
        0x6d9d6122,
        0xfde5380c,
        0xa4beea44,
        0x4bdecfa9,
        0xf6bb4b60,
        0xbebfbc70,
        0x289b7ec6,
        0xeaa127fa,
        0xd4ef3085,
        0x04881d05,
        0xd9d4d039,
        0xe6db99e5,
        0x1fa27cf8,
        0xc4ac5665,
        0xf4292244,
        0x432aff97,
        0xab9423a7,
        0xfc93a039,
        0x655b59c3,
        0x8f0ccc92,
        0xffeff47d,
        0x85845dd1,
        0x6fa87e4f,
        0xfe2ce6e0,
        0xa3014314,
        0x4e0811a1,
        0xf7537e82,
        0xbd3af235,
        0x2ad7d2bb,
        0xeb86d391,
    ];
    let mut m = [0u32; 16];
    for i in 0..16 {
        m[i] = u32::from_le_bytes([
            chunk[i * 4],
            chunk[i * 4 + 1],
            chunk[i * 4 + 2],
            chunk[i * 4 + 3],
        ]);
    }
    let mut a = a0;
    let mut b = b0;
    let mut c = c0;
    let mut d = d0;
    for i in 0..64 {
        let (f, g) = if i < 16 {
            ((b & c) | (!b & d), i)
        } else if i < 32 {
            ((d & b) | (!d & c), (5 * i + 1) % 16)
        } else if i < 48 {
            (b ^ c ^ d, (3 * i + 5) % 16)
        } else {
            (c ^ (b | !d), (7 * i) % 16)
        };
        let temp = d;
        d = c;
        c = b;
        b = b.wrapping_add(
            a.wrapping_add(f)
                .wrapping_add(k[i])
                .wrapping_add(m[g])
                .rotate_left(s[i]),
        );
        a = temp;
    }
    *state = [
        a0.wrapping_add(a),
        b0.wrapping_add(b),
        c0.wrapping_add(c),
        d0.wrapping_add(d),
    ];
}
