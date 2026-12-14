//! Header-only reader for the versions predating CRC-bearing CRAM 3 containers.

use std::io::{self, BufReader, Read};

use anyhow::{Result, ensure};
use flate2::read::GzDecoder;
use noodles_sam as sam;

pub(super) fn read_header(mut input: impl Read, major: u8) -> Result<sam::Header> {
    let mut file_definition = [0; 26];
    input.read_exact(&mut file_definition)?;
    if major == 1 {
        return read_sam_text(&mut input);
    }

    let container_len = read_text_length(&mut input)?;
    // Reference ID, start, span, record count, and record counter.
    for _ in 0..5 {
        read_itf8(&mut input)?;
    }
    // The base count is LTF8. Its leading bits encode the byte count.
    let mut first = [0];
    input.read_exact(&mut first)?;
    let mut rest = [0; 8];
    input.read_exact(&mut rest[..first[0].leading_ones() as usize])?;
    ensure!(read_itf8(&mut input)? > 0, "missing CRAM header block");
    let landmarks = usize::try_from(read_itf8(&mut input)?)?;
    for _ in 0..landmarks {
        read_itf8(&mut input)?;
    }

    let mut container = input.take(container_len);
    let mut method_and_type = [0; 2];
    container.read_exact(&mut method_and_type)?;
    ensure!(method_and_type[1] == 0, "expected a CRAM file-header block");
    read_itf8(&mut container)?; // content ID
    let compressed_len = u64::try_from(read_itf8(&mut container)?)?;
    let raw_len = u64::try_from(read_itf8(&mut container)?)?;
    ensure!(
        compressed_len <= container.limit(),
        "truncated CRAM header block"
    );
    let mut block = (&mut container).take(compressed_len);
    let header = match method_and_type[0] {
        0 => {
            ensure!(raw_len == compressed_len, "invalid CRAM header block size");
            read_sam_text(&mut block)?
        }
        1 => {
            let mut decoder = GzDecoder::new(&mut block);
            let mut raw = (&mut decoder).take(raw_len);
            let header = read_sam_text(&mut raw)?;
            io::copy(&mut raw, &mut io::sink())?;
            ensure!(
                raw.limit() == 0 && decoder.read(&mut [0])? == 0,
                "invalid CRAM header block size"
            );
            header
        }
        _ => anyhow::bail!("unsupported compression for legacy CRAM header"),
    };
    io::copy(&mut block, &mut io::sink())?;
    ensure!(block.limit() == 0, "truncated CRAM header block");
    io::copy(&mut container, &mut io::sink())?;
    ensure!(container.limit() == 0, "truncated CRAM header container");
    Ok(header)
}

fn read_sam_text(input: &mut impl Read) -> Result<sam::Header> {
    let text_len = read_text_length(input)?;
    let mut text = input.take(text_len);
    let header = sam::io::Reader::new(BufReader::new(&mut text)).read_header()?;
    io::copy(&mut text, &mut io::sink())?;
    ensure!(text.limit() == 0, "truncated CRAM SAM header");
    Ok(header)
}

fn read_text_length(input: &mut impl Read) -> Result<u64> {
    let mut len = [0; 4];
    input.read_exact(&mut len)?;
    Ok(u64::try_from(i32::from_le_bytes(len))?)
}

fn read_itf8(input: &mut impl Read) -> io::Result<i32> {
    let mut first = [0];
    input.read_exact(&mut first)?;
    let n = first[0].leading_ones().min(4) as usize;
    let mut rest = [0; 4];
    input.read_exact(&mut rest[..n])?;
    let mask = if n == 4 { 0x0f } else { 0xff >> (n + 1) };
    let mut value = u32::from(first[0] & mask);
    for (i, &byte) in rest[..n].iter().enumerate() {
        value = if i == 3 {
            (value << 4) | u32::from(byte & 0x0f)
        } else {
            (value << 8) | u32::from(byte)
        };
    }
    Ok(value as i32)
}
