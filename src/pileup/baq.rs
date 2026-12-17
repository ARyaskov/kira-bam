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
    scales: Vec<f64>,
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
        resize(&mut self.scales, n, 1)?;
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
            model.forward(
                first,
                block.min(n - first),
                &mut self.forward,
                &mut self.scales,
            )?;
        }
        for b in (0..count).rev() {
            let first = b * block;
            let size = block.min(n - first);
            if b + 1 < count {
                if b > 0 {
                    self.forward[..width]
                        .copy_from_slice(&self.checkpoints[(b - 1) * width..b * width]);
                }
                model.forward(first, size, &mut self.forward, &mut self.scales)?;
            }
            for j in (0..size).rev() {
                let i = first + j;
                model.backward(i, below, current, &self.scales);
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
    close_insert: f64,
    extend_insert: f64,
    initial_gap: f64,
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
            close_insert: f64::from(1.0 - e) * continue_read,
            extend_insert: 0.25 * f64::from(e) * continue_read,
            initial_gap: f64::from(d),
        }
    }

    fn range(&self, i: usize) -> std::ops::Range<usize> {
        i.saturating_sub(self.band)..self.reference.len().min(i + self.band + 1)
    }

    // Store the reciprocal row mass and fold it into the next row's
    // transitions. This avoids a second read/write pass over every cell.
    fn forward(
        &self,
        first: usize,
        size: usize,
        rows: &mut [Cell],
        scales: &mut [f64],
    ) -> Result<()> {
        for j in 0..size {
            let i = first + j;
            let (previous, rest) = rows[j * self.width..].split_at_mut(self.width);
            let reference = &self.reference[self.range(i)];
            let row = &mut rest[..reference.len() + 2];
            // Only the two neighbors immediately outside the band are read.
            row[0] = Cell::default();
            row[reference.len() + 1] = Cell::default();
            let cells = &mut row[1..=reference.len()];
            let emission = Emission::lookup(self.query[i], self.qualities[i]);
            let mut mass = 0.0;
            if i == 0 {
                for (cell, &base) in cells.iter_mut().zip(reference) {
                    *cell = Cell {
                        aligned: emission.at(base) * (1.0 - self.initial_gap),
                        inserted: 0.25 * self.initial_gap,
                        deleted: 0.0,
                    };
                    mass += cell.aligned + cell.inserted;
                }
            } else {
                let scale = scales[i - 1];
                let from_match = scale * self.stay;
                let from_insert = scale * self.close_insert;
                let from_delete = scale * self.close;
                let new_insert = scale * 0.25 * self.open;
                let extend_insert = scale * self.extend_insert;
                let shift = usize::from(i > self.band);
                let neighbors = previous[shift..].windows(2);
                let mut deleted = 0.0;
                for ((cell, &base), pair) in cells.iter_mut().zip(reference).zip(neighbors) {
                    let diag = pair[0];
                    let up = pair[1];
                    let aligned = emission.at(base)
                        * (from_match * diag.aligned
                            + from_insert * diag.inserted
                            + from_delete * diag.deleted);
                    let inserted = new_insert * up.aligned + extend_insert * up.inserted;
                    *cell = Cell {
                        aligned,
                        inserted,
                        deleted,
                    };
                    mass += aligned + inserted + deleted;
                    deleted = self.open * aligned + self.extend * deleted;
                }
            }
            ensure!(
                mass > 0.0 && mass.is_finite(),
                "invalid BAQ row probability"
            );
            scales[i] = mass.recip();
        }
        Ok(())
    }

    #[inline(never)]
    fn backward(&self, i: usize, below: &[Cell], row: &mut [Cell], scales: &[f64]) {
        let range = self.range(i);
        let n = range.len();
        row[0] = Cell::default();
        row[n + 1] = Cell::default();
        let cells = &mut row[1..=n];
        if i + 1 == self.query.len() {
            cells.fill(Cell {
                aligned: 1.0,
                inserted: 1.0,
                deleted: 0.0,
            });
            return;
        }
        let emission = Emission::lookup(self.query[i + 1], self.qualities[i + 1]);
        // Use the same scale as the corresponding forward transition.
        // Deletions stay in this row and are carried in a register.
        let scale = scales[i + 1];
        let shift = usize::from(i < self.band);
        let neighbors = below[shift..shift + n + 1].windows(2);
        let mut deleted = 0.0;
        let mut emit = self
            .reference
            .get(range.end)
            .map_or(0.0, |&b| emission.at(b));
        for ((cell, &base), pair) in cells
            .iter_mut()
            .zip(&self.reference[range])
            .zip(neighbors)
            .rev()
        {
            let aligned = emit * pair[1].aligned * scale;
            let inserted = pair[0].inserted * scale;
            cell.aligned = self.stay * aligned + self.open * (0.25 * inserted + deleted);
            cell.inserted = self.close_insert * aligned + self.extend_insert * inserted;
            // No deletion states are reachable on the first query row.
            deleted = if i == 0 {
                0.0
            } else {
                self.close * aligned + self.extend * deleted
            };
            emit = emission.at(base);
        }
    }

    fn posterior(&self, i: usize, forward: &[Cell], backward: &[Cell]) -> Result<Placement> {
        let mut best = 0.0;
        let mut total = 0.0;
        let mut position = None;
        let range = self.range(i);
        let cells = forward[1..].iter().zip(&backward[1..]);
        for (k, (f, b)) in range.zip(cells) {
            let aligned = f.aligned * b.aligned;
            let inserted = f.inserted * b.inserted;
            total += aligned + inserted;
            let candidate = aligned.max(inserted);
            if candidate > best {
                best = candidate;
                position = (aligned >= inserted).then_some(k);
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

// Four canonical bases, plus an ambiguous class that emits with unit
// probability. Decode both cases without branching in the band loops.
const CODES: [usize; 256] = {
    let mut codes = [4; 256];
    let mut i = 0;
    while i < codes.len() {
        codes[i] = match (i as u8).to_ascii_uppercase() {
            b'A' | b'0' => 0,
            b'C' | b'1' => 1,
            b'G' | b'2' => 2,
            b'T' | b'U' | b'3' => 3,
            _ => 4,
        };
        i += 1;
    }
    codes
};

struct Emission([f64; 5]);

impl Emission {
    // The model rounds error probabilities to f32 before using them
    // in the f64 recurrence. Build the table once for both passes.
    fn lookup(base: u8, quality: u8) -> &'static Self {
        static WEIGHTS: std::sync::LazyLock<[[Emission; 5]; 256]> =
            std::sync::LazyLock::new(|| {
                std::array::from_fn(|q| {
                    let error = f64::from(10_f64.powf(-(q as f64) / 10.0) as f32);
                    std::array::from_fn(|query| {
                        Emission(std::array::from_fn(|reference| {
                            if query == 4 || reference == 4 {
                                1.0
                            } else if query == reference {
                                1.0 - error
                            } else {
                                error * 0.33333333333
                            }
                        }))
                    })
                })
            });
        &WEIGHTS[quality as usize][CODES[base as usize]]
    }

    fn at(&self, reference: u8) -> f64 {
        self.0[CODES[reference as usize]]
    }
}
