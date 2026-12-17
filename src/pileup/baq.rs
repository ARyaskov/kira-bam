//! Extended base alignment quality for mpileup (Li, 2011, doi:10.1093/bioinformatics/btr076).
//! Model parameters and scoring follow HTSlib 1.25 realn.c and probaln.c.
//! See the HTSlib notices in LICENSE.

use super::{ActiveRead, RunKind};
use anyhow::{Context, Result, ensure};
use noodles_sam::alignment::{RecordBuf, record::data::field::Tag, record_buf::data::field::Value};

const BQ: Tag = Tag::new(b'B', b'Q');
const ZQ: Tag = Tag::new(b'Z', b'Q');

#[derive(Clone, Copy, Default)]
struct Cell {
    aligned: f64,
    inserted: f64,
    deleted: f64,
}

#[derive(Clone, Copy, Default)]
struct Placement {
    position: Option<usize>,
    confidence: u8,
    left_max: u8,
}

/// One scratch space shared by all samples. Only the forward pass needs
/// saved rows. Long reads use checkpoints and replay one block at a time.
#[derive(Default)]
pub(crate) struct Baq {
    forward: Vec<Cell>,
    checkpoints: Vec<Cell>,
    backward: Vec<Cell>,
    placements: Vec<Placement>,
}

impl Baq {
    pub(crate) fn apply(
        &mut self,
        rec: &RecordBuf,
        read: &mut ActiveRead,
        reference: &[u8],
        redo: bool,
    ) -> Result<()> {
        let n = read.seq.len();
        if n == 0 || read.qual[0] == crate::quality::MISSING {
            return Ok(());
        }
        let bq = rec.data().get(&BQ).filter(|_| !redo);
        if let Some(tag) = rec.data().get(&ZQ) {
            // ZQ denotes qualities already adjusted. An invalid ZQ cannot be
            // safely undone. A valid BQ takes precedence if both are present.
            if !matches!(tag, Value::String(s) if s.len() == n) || bq.is_none() {
                return Ok(());
            }
        }
        if let Some(Value::String(offsets)) = bq
            && offsets.len() == n
        {
            for (quality, &offset) in read.qual.iter_mut().zip(offsets.iter()) {
                *quality = quality.saturating_add(64).saturating_sub(offset);
            }
            return Ok(());
        }

        // Keep adjacent M, = and X operations in the same smoothing interval.
        let mut blocks = read
            .runs
            .iter()
            .filter_map(|run| match run.kind {
                RunKind::Match { base_off } => {
                    Some((base_off, read.ref_start - 1 + run.start, run.len))
                }
                _ => None,
            })
            .peekable();
        let Some(&(q0, r0, _)) = blocks.peek() else {
            return Ok(());
        };
        if read
            .runs
            .iter()
            .any(|r| matches!(r.kind, RunKind::Skip { .. }))
        {
            return Ok(());
        }
        let (q, r, len) = blocks.clone().next_back().unwrap();
        let difference = (r - r0).abs_diff(q - q0);
        let band = if difference > 7 { difference + 3 } else { 7 };
        let mut start = r0.saturating_sub(q0 + band / 2);
        let mut end = r + len + (n - q - len) + band / 2;
        // HTSlib trims the right side using the already adjusted left edge.
        start += (end - start).saturating_sub(n + band) / 2;
        end -= (end - start).saturating_sub(n + band) / 2;
        let Some(window) = reference
            .get(start..end.min(reference.len()))
            .filter(|s| !s.is_empty())
        else {
            return Ok(());
        };
        let model = Model::new(window, &read.seq, &read.qual, band);
        self.align(&model)?;

        while let Some((query, pos, mut len)) = blocks.next() {
            while let Some(&(next_q, next_r, count)) = blocks.peek() {
                if next_q != query + len || next_r != pos + len {
                    break;
                }
                len += count;
                blocks.next();
            }
            let block = &mut self.placements[query..query + len];
            // Extended BAQ fills internal dips with the lesser of the two
            // running maxima. Cap by the original QUAL only after smoothing.
            let mut left = 0;
            for (i, p) in block.iter_mut().enumerate() {
                if p.position != (pos + i).checked_sub(start) || p.position.is_none() {
                    p.confidence = 0;
                }
                left = left.max(p.confidence);
                p.left_max = left;
            }
            let mut right = 0;
            for (p, quality) in block.iter().zip(&mut read.qual[query..]).rev() {
                right = right.max(p.confidence);
                *quality = (*quality).min(right).min(p.left_max);
            }
        }
        Ok(())
    }

    fn align(&mut self, model: &Model<'_>) -> Result<()> {
        let n = model.query.len();
        let width = model.width;
        let block = if n <= 1024 { n } else { n.isqrt() };
        let count = n.div_ceil(block);
        resize(&mut self.placements, n, 1)?;
        resize(&mut self.forward, block + 1, width)?;
        resize(&mut self.checkpoints, count - 1, width)?;
        resize(&mut self.backward, 2, width)?;
        let (mut below, mut current) = self.backward.split_at_mut(width);
        below.fill(Cell::default());

        // The last block is still resident when the backward pass starts.
        for b in 0..count {
            let first = b * block;
            if b > 0 {
                let saved = &mut self.checkpoints[(b - 1) * width..b * width];
                saved.copy_from_slice(&self.forward[block * width..]);
                self.forward[..width].copy_from_slice(saved);
            }
            model.forward(first, block.min(n - first), &mut self.forward)?;
        }
        for b in (0..count).rev() {
            let first = b * block;
            let size = block.min(n - first);
            if b + 1 < count {
                if b > 0 {
                    self.forward[..width]
                        .copy_from_slice(&self.checkpoints[(b - 1) * width..b * width]);
                }
                model.forward(first, size, &mut self.forward)?;
            }
            for j in (0..size).rev() {
                let i = first + j;
                model.backward(i, below, current)?;
                let row = &self.forward[(j + 1) * width..(j + 2) * width];
                self.placements[i] = model.posterior(i, row, current)?;
                std::mem::swap(&mut below, &mut current);
            }
        }
        Ok(())
    }
}

fn resize<T: Default + Clone>(buffer: &mut Vec<T>, rows: usize, width: usize) -> Result<()> {
    let size = rows
        .checked_mul(width)
        .context("BAQ matrix size overflow")?;
    buffer
        .try_reserve(size.saturating_sub(buffer.len()))
        .context("allocate BAQ workspace")?;
    buffer.resize(size, T::default());
    Ok(())
}

struct Model<'a> {
    reference: &'a [u8],
    query: &'a [u8],
    qualities: &'a [u8],
    band: usize,
    width: usize,
    open: f64,
    stay: f64,
    close: f64,
    extend: f64,
    continue_read: f64,
}

impl<'a> Model<'a> {
    fn new(reference: &'a [u8], query: &'a [u8], qualities: &'a [u8], band: usize) -> Self {
        let n = query.len();
        let band = band.max(n.abs_diff(reference.len()));
        // Two zero cells bound each row, including where the band shifts.
        let width = reference.len().min(2 * band + 1) + 2;
        let d = if n > 1000 { 1e-7_f32 } else { 0.001_f32 };
        let e = 0.1_f32;
        let continue_read = 1.0 - 1.0 / (2.0 * n as f64 + 2.0);
        Self {
            reference,
            query,
            qualities,
            band,
            width,
            open: f64::from(d) * continue_read,
            stay: f64::from(1.0 - d - d) * continue_read,
            close: f64::from(1.0 - e),
            extend: f64::from(e),
            continue_read,
        }
    }

    fn range(&self, i: usize) -> std::ops::Range<usize> {
        i.saturating_sub(self.band)..self.reference.len().min(i + self.band + 1)
    }

    fn forward(&self, first: usize, size: usize, rows: &mut [Cell]) -> Result<()> {
        for j in 0..size {
            let i = first + j;
            let (previous, rest) = rows[j * self.width..].split_at_mut(self.width);
            let row = &mut rest[..self.width];
            row.fill(Cell::default());
            let emission = Emission::new(self.query[i], self.qualities[i]);
            let shift = usize::from(i > self.band);
            for (offset, k) in self.range(i).enumerate() {
                let p = offset + 1;
                let emit = emission.at(self.reference[k]);
                row[p] = if i == 0 {
                    // Uniform glocal start over reference positions.
                    let gap = self.open / self.continue_read;
                    Cell {
                        aligned: emit * (1.0 - gap),
                        inserted: 0.25 * gap,
                        deleted: 0.0,
                    }
                } else {
                    let diag = previous[p + shift - 1];
                    let up = previous[p + shift];
                    let left = row[p - 1];
                    Cell {
                        aligned: emit
                            * (self.stay * diag.aligned
                                + self.close * self.continue_read * diag.inserted
                                + self.close * diag.deleted),
                        inserted: 0.25
                            * (self.open * up.aligned
                                + self.extend * self.continue_read * up.inserted),
                        deleted: self.open * left.aligned + self.extend * left.deleted,
                    }
                };
            }
            normalize(row)?;
        }
        Ok(())
    }

    fn backward(&self, i: usize, below: &[Cell], row: &mut [Cell]) -> Result<()> {
        row.fill(Cell::default());
        let range = self.range(i);
        if i + 1 == self.query.len() {
            row[1..=range.len()].fill(Cell {
                aligned: 1.0,
                inserted: 1.0,
                deleted: 0.0,
            });
            return Ok(());
        }
        let emission = Emission::new(self.query[i + 1], self.qualities[i + 1]);
        let shift = usize::from(i >= self.band);
        for (offset, k) in range.enumerate().rev() {
            let p = offset + 1;
            let aligned = self.reference.get(k + 1).map_or(0.0, |&base| {
                emission.at(base) * below[p + 1 - shift].aligned
            });
            let inserted = 0.25 * below[p - shift].inserted;
            let deleted = row[p + 1].deleted;
            row[p] = Cell {
                aligned: self.stay * aligned + self.open * (inserted + deleted),
                inserted: self.continue_read * (self.close * aligned + self.extend * inserted),
                // There are no deletion states in the initial query row.
                deleted: if i == 0 {
                    0.0
                } else {
                    self.close * aligned + self.extend * deleted
                },
            };
        }
        normalize(row)
    }

    fn posterior(&self, i: usize, forward: &[Cell], backward: &[Cell]) -> Result<Placement> {
        let mut best = 0.0;
        let mut total = 0.0;
        let mut position = None;
        for (offset, k) in self.range(i).enumerate() {
            let f = forward[offset + 1];
            let b = backward[offset + 1];
            let aligned = f.aligned * b.aligned;
            let inserted = f.inserted * b.inserted;
            total += aligned + inserted;
            if aligned > best {
                best = aligned;
                position = Some(k);
            }
            if inserted > best {
                best = inserted;
                position = None;
            }
        }
        ensure!(total > 0.0, "undefined BAQ posterior at query offset {i}");
        let score = (-4.343 * (1.0 - best / total).ln() + 0.499) as u8;
        Ok(Placement {
            position,
            left_max: 0,
            confidence: if score > 100 { 99 } else { score },
        })
    }
}

// Independent rescaling of either row cancels in the posterior ratio.
fn normalize(row: &mut [Cell]) -> Result<()> {
    let sum: f64 = row.iter().map(|c| c.aligned + c.inserted + c.deleted).sum();
    ensure!(sum > 0.0 && sum.is_finite(), "invalid BAQ row probability");
    let scale = sum.recip();
    for c in row {
        c.aligned *= scale;
        c.inserted *= scale;
        c.deleted *= scale;
    }
    Ok(())
}

struct Emission {
    base: u8,
    error: f64,
}

impl Emission {
    fn new(base: u8, quality: u8) -> Self {
        static ERRORS: std::sync::LazyLock<[f64; 256]> = std::sync::LazyLock::new(|| {
            std::array::from_fn(|q| f64::from(10_f64.powf(-(q as f64) / 10.0) as f32))
        });
        Self {
            base: canonical(base),
            error: ERRORS[quality as usize],
        }
    }

    fn at(&self, reference: u8) -> f64 {
        let base = canonical(reference);
        if base == 0 || self.base == 0 {
            1.0
        } else if base == self.base {
            1.0 - self.error
        } else {
            self.error * 0.33333333333
        }
    }
}

fn canonical(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' | b'0' => b'A',
        b'C' | b'1' => b'C',
        b'G' | b'2' => b'G',
        b'T' | b'U' | b'3' => b'T',
        _ => 0,
    }
}
