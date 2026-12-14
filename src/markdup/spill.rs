//! Bounded two-way merges for the fixed fields used by markdup's disk path.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::marker::PhantomData;
use std::path::Path;

use tempfile::{NamedTempFile, TempPath};

pub(super) trait Row: Ord + Sized {
    fn read(input: &mut impl Read) -> io::Result<Option<Self>>;
    fn write(&self, output: &mut impl Write) -> io::Result<()>;

    // Estimate only the heap payload. The sorter accounts for the inline size.
    fn heap_bytes(&self) -> usize;
}

pub(super) fn bytes<const N: usize>(input: &mut impl Read) -> io::Result<[u8; N]> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}

pub(super) fn next_byte(input: &mut impl Read) -> io::Result<Option<u8>> {
    let mut first = [0];
    loop {
        match input.read(&mut first) {
            Ok(0) => return Ok(None),
            Ok(_) => return Ok(Some(first[0])),
            Err(err) if err.kind() == io::ErrorKind::Interrupted => continue,
            Err(err) => return Err(err),
        }
    }
}

pub(super) fn read_name(input: &mut impl Read) -> io::Result<Box<[u8]>> {
    let len = u32::from_le_bytes(bytes(input)?) as usize;
    let mut name = vec![0; len];
    input.read_exact(&mut name)?;
    Ok(name.into_boxed_slice())
}

pub(super) fn write_name(output: &mut impl Write, name: &[u8]) -> io::Result<()> {
    let len = u32::try_from(name.len())
        .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
    output.write_all(&len.to_le_bytes())?;
    output.write_all(name)
}

pub(super) struct Run<T> {
    path: TempPath,
    row: PhantomData<T>,
}

impl<T: Row> Run<T> {
    pub(super) fn reader(&self) -> io::Result<RunReader<T>> {
        Ok(RunReader {
            input: BufReader::new(File::open(&self.path)?),
            row: PhantomData,
        })
    }
}

pub(super) struct RunReader<T> {
    input: BufReader<File>,
    row: PhantomData<T>,
}

impl<T: Row> RunReader<T> {
    pub(super) fn read(&mut self) -> io::Result<Option<T>> {
        T::read(&mut self.input)
    }
}

pub(super) struct Sorter<'a, T> {
    dir: &'a Path,
    budget: usize,
    used: usize,
    rows: Vec<T>,
    // A binary carry keeps the number of paths logarithmic even when there
    // are millions of spills. Each merge opens just two input files.
    levels: Vec<Option<Run<T>>>,
}

impl<'a, T: Row> Sorter<'a, T> {
    pub(super) fn new(dir: &'a Path, budget: usize) -> Self {
        Self {
            dir,
            budget,
            used: 0,
            rows: Vec::new(),
            levels: Vec::new(),
        }
    }

    pub(super) fn push(&mut self, row: T) -> io::Result<()> {
        // Allow for geometric growth of the record vector. A single unusual
        // name can exceed the budget, in which case it forms a run of its own.
        let cost = 2 * size_of::<T>() + row.heap_bytes();
        if !self.rows.is_empty() && self.used.saturating_add(cost) > self.budget {
            self.flush()?;
        }
        self.rows.push(row);
        self.used += cost;
        Ok(())
    }

    pub(super) fn finish(mut self) -> io::Result<Run<T>> {
        self.flush()?;
        let mut combined = None;
        for run in self.levels.into_iter().flatten() {
            combined = Some(if let Some(previous) = combined {
                merge(self.dir, previous, run)?
            } else {
                run
            });
        }
        combined.map_or_else(
            || {
                Ok(Run {
                    path: NamedTempFile::new_in(self.dir)?.into_temp_path(),
                    row: PhantomData,
                })
            },
            Ok,
        )
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.rows.is_empty() {
            return Ok(());
        }
        self.rows.sort_unstable();
        let mut file = NamedTempFile::new_in(self.dir)?;
        let mut out = BufWriter::new(file.as_file_mut());
        for row in self.rows.drain(..) {
            row.write(&mut out)?;
        }
        out.flush()?;
        drop(out);
        let mut run = Run {
            path: file.into_temp_path(),
            row: PhantomData,
        };
        self.used = 0;
        for level in &mut self.levels {
            if let Some(previous) = level.take() {
                run = merge(self.dir, previous, run)?;
            } else {
                *level = Some(run);
                return Ok(());
            }
        }
        self.levels.push(Some(run));
        Ok(())
    }
}

fn merge<T: Row>(dir: &Path, left: Run<T>, right: Run<T>) -> io::Result<Run<T>> {
    let mut a = left.reader()?;
    let mut b = right.reader()?;
    let mut first = a.read()?;
    let mut second = b.read()?;
    let mut file = NamedTempFile::new_in(dir)?;
    let mut output = BufWriter::new(file.as_file_mut());
    loop {
        match (&first, &second) {
            (Some(x), Some(y)) if y < x => {
                y.write(&mut output)?;
                second = b.read()?;
            }
            (Some(x), _) => {
                x.write(&mut output)?;
                first = a.read()?;
            }
            (None, Some(y)) => {
                y.write(&mut output)?;
                second = b.read()?;
            }
            (None, None) => break,
        }
    }
    output.flush()?;
    drop(output);
    Ok(Run {
        path: file.into_temp_path(),
        row: PhantomData,
    })
}
