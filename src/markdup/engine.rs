use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

use anyhow::{Context, Result};
use noodles_sam::alignment::RecordBuf;

use super::spill::{Row, Sorter, bytes, next_byte, read_name, write_name};
use super::{
    BamReader, DupKey, DupStats, Examined, Examiner, InputSnapshot, MarkdupArgs, OpticalLoc,
    ReadKey, count_examined, count_optical, is_supplementary_or_secondary, parse_optical_loc,
    record_name,
};

type Rank = (bool, u64);

fn rank(ex: &Examined<'_>) -> Rank {
    (!ex.is_pair || !ex.qc_fail, ex.score)
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Candidate {
    key: DupKey,
    loc: Option<OpticalLoc>,
    name: Box<[u8]>,
    rank: Rank,
    ordinal: u64,
}

impl Candidate {
    fn new(ex: Examined<'_>, ordinal: u64, optical: bool) -> Self {
        Self {
            key: ex.key,
            loc: if optical {
                parse_optical_loc(ex.qname)
            } else {
                None
            },
            name: ex.qname.into(),
            rank: rank(&ex),
            ordinal,
        }
    }
}

impl Row for Candidate {
    fn read(input: &mut impl Read) -> io::Result<Option<Self>> {
        let Some(kind) = next_byte(input)? else {
            return Ok(None);
        };
        let first = read_key(input)?;
        let key = if kind == 0 {
            DupKey::Single(first)
        } else {
            DupKey::Pair(super::PairKey {
                a: first,
                b: read_key(input)?,
            })
        };
        let loc = if bytes::<1>(input)?[0] != 0 {
            Some(read_loc(input)?)
        } else {
            None
        };
        Ok(Some(Self {
            key,
            loc,
            rank: (
                bytes::<1>(input)?[0] != 0,
                u64::from_le_bytes(bytes(input)?),
            ),
            ordinal: u64::from_le_bytes(bytes(input)?),
            name: read_name(input)?,
        }))
    }

    fn write(&self, output: &mut impl Write) -> io::Result<()> {
        match self.key {
            DupKey::Single(key) => {
                output.write_all(&[0])?;
                write_key(output, key)?;
            }
            DupKey::Pair(key) => {
                output.write_all(&[1])?;
                write_key(output, key.a)?;
                write_key(output, key.b)?;
            }
        }
        output.write_all(&[u8::from(self.loc.is_some())])?;
        if let Some(loc) = self.loc {
            write_loc(output, loc)?;
        }
        output.write_all(&[u8::from(self.rank.0)])?;
        output.write_all(&self.rank.1.to_le_bytes())?;
        output.write_all(&self.ordinal.to_le_bytes())?;
        write_name(output, &self.name)
    }

    fn heap_bytes(&self) -> usize {
        self.name.len()
    }
}

fn read_key(input: &mut impl Read) -> io::Result<ReadKey> {
    Ok(ReadKey {
        tid: i32::from_le_bytes(bytes(input)?),
        pos5: i64::from_le_bytes(bytes(input)?),
        strand: bytes::<1>(input)?[0],
        barcode: u64::from_le_bytes(bytes(input)?),
    })
}

fn write_key(output: &mut impl Write, key: ReadKey) -> io::Result<()> {
    output.write_all(&key.tid.to_le_bytes())?;
    output.write_all(&key.pos5.to_le_bytes())?;
    output.write_all(&[key.strand])?;
    output.write_all(&key.barcode.to_le_bytes())
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct NameEvent {
    name: Box<[u8]>,
    // Duplicate-name markers sort ahead of secondary/supplementary records
    // with the same name.
    alignment: Option<u64>,
}

impl Row for NameEvent {
    fn read(input: &mut impl Read) -> io::Result<Option<Self>> {
        let Some(kind) = next_byte(input)? else {
            return Ok(None);
        };
        let alignment = if kind == 0 {
            None
        } else {
            Some(u64::from_le_bytes(bytes(input)?))
        };
        Ok(Some(Self {
            name: read_name(input)?,
            alignment,
        }))
    }

    fn write(&self, output: &mut impl Write) -> io::Result<()> {
        output.write_all(&[u8::from(self.alignment.is_some())])?;
        if let Some(ordinal) = self.alignment {
            output.write_all(&ordinal.to_le_bytes())?;
        }
        write_name(output, &self.name)
    }

    fn heap_bytes(&self) -> usize {
        self.name.len()
    }
}

pub(super) struct Decisions {
    pub(super) input_count: u64,
    pub(super) stats: DupStats,
    pub(super) flags: BufReader<File>,
}

struct Scan {
    input_count: u64,
    stats: DupStats,
    flags: File,
}

impl Scan {
    fn new(dir: &Path) -> io::Result<Self> {
        Ok(Self {
            input_count: 0,
            stats: DupStats::default(),
            flags: tempfile::tempfile_in(dir)?,
        })
    }

    fn mark_dup(&mut self, row: &Candidate) -> io::Result<()> {
        if matches!(row.key, DupKey::Pair(_)) {
            self.stats.duplicate_pair += 1;
        } else {
            self.stats.duplicate_single += 1;
        }
        self.mark(row.ordinal)
    }

    fn mark(&mut self, ordinal: u64) -> io::Result<()> {
        // Holes read as zero. Only duplicate records need writes, and the
        // output pass reads the flags in the input record order.
        self.flags.seek(SeekFrom::Start(ordinal))?;
        self.flags.write_all(&[1])
    }

    fn finish(mut self) -> io::Result<Decisions> {
        self.flags.set_len(self.input_count)?;
        self.flags.rewind()?;
        Ok(Decisions {
            input_count: self.input_count,
            stats: self.stats,
            flags: BufReader::new(self.flags),
        })
    }
}

pub(super) fn compute(
    args: &MarkdupArgs,
    examiner: &Examiner,
    snapshot: &InputSnapshot,
    mut input: BamReader,
    dir: &Path,
    budget: usize,
) -> Result<Decisions> {
    if !args.supplementary && args.optical_distance == 0 {
        if let Some(scan) = window(&mut input, examiner, dir, budget)? {
            return Ok(scan);
        }
        drop(input);
        input = snapshot
            .open_reader(args)
            .context("reopen markdup input for external sorting")?;
    }
    external(input, args, examiner, dir, budget)
}

#[derive(Default)]
struct Group {
    rows: Vec<Candidate>,
    bytes: usize,
    winner: usize,
}

impl Group {
    fn push(&mut self, row: Candidate, bytes: usize) {
        if self.rows.get(self.winner).is_none_or(|winner| {
            row.rank > winner.rank || (row.rank == winner.rank && row.name < winner.name)
        }) {
            self.winner = self.rows.len();
        }
        self.rows.push(row);
        self.bytes += bytes;
    }

    fn mark(&self, scan: &mut Scan) -> Result<()> {
        let winner = &self.rows[self.winner].name;
        for row in &self.rows {
            if row.name != *winner {
                scan.mark_dup(row)?;
            }
        }
        Ok(())
    }
}

fn expiry(key: DupKey, tid: i32, start: i64) -> Option<i64> {
    // Every accepted candidate with this key must have the same reference and
    // start <= expiry, so after passing it we can finalize all rows for the
    // key. If any later row violates this bound we discard the speculative
    // decisions and rebuild all groups externally.
    const BACKTRACK: i64 = 1024;
    const MAX_WINDOW: i64 = 8192;
    let end = match key {
        DupKey::Single(end) if end.tid == tid => end.pos5,
        DupKey::Pair(pair) if pair.a.tid == tid && pair.b.tid == tid => pair.b.pos5,
        _ => return None,
    };
    let deadline = end.checked_add(BACKTRACK)?;
    (start <= deadline && deadline - start <= MAX_WINDOW).then_some(deadline)
}

fn window(
    input: &mut BamReader,
    examiner: &Examiner,
    dir: &Path,
    budget: usize,
) -> Result<Option<Decisions>> {
    let mut scan = Scan::new(dir)?;
    let mut groups: BTreeMap<(i32, i64, DupKey), Group> = BTreeMap::new();
    let mut used = 0;
    let mut previous = None;
    let mut rec = RecordBuf::default();
    while input.read_record_buf(&mut rec)? {
        let ordinal = scan.input_count;
        scan.input_count += 1;
        let Some(ex) = examiner.examine(&rec, None)? else {
            continue;
        };
        // Examiner has already checked the input coordinates for this record.
        let tid = rec.reference_sequence_id().unwrap() as i32;
        let start = rec.alignment_start().unwrap().get() as i64;
        if previous.is_some_and(|last| (tid, start) < last) {
            return Ok(None);
        }
        previous = Some((tid, start));
        let Some(deadline) = expiry(ex.key, tid, start) else {
            return Ok(None);
        };
        while groups
            .first_key_value()
            .is_some_and(|(&(t, p, _), _)| (t, p) < (tid, start))
        {
            let (_, group) = groups.pop_first().unwrap();
            used -= group.bytes;
            group.mark(&mut scan)?;
        }
        let group = groups.entry((tid, deadline, ex.key)).or_default();
        // Account for the worst geometric allocation of each per-key vector
        // and include a generous charge for the tree's partially filled nodes.
        let bytes = 2 * size_of::<Candidate>()
            + ex.qname.len()
            + if group.rows.is_empty() {
                3 * size_of::<((i32, i64, DupKey), Group)>()
            } else {
                0
            };
        if used + bytes > budget {
            return Ok(None);
        }
        used += bytes;
        count_examined(&mut scan.stats, &ex);
        group.push(Candidate::new(ex, ordinal, false), bytes);
    }
    for (_, group) in groups {
        group.mark(&mut scan)?;
    }
    scan.finish()
        .map(Some)
        .context("finish markdup window decisions")
}

fn external(
    mut input: BamReader,
    args: &MarkdupArgs,
    examiner: &Examiner,
    dir: &Path,
    budget: usize,
) -> Result<Decisions> {
    let mut scan = Scan::new(dir)?;
    let mut candidates = Sorter::new(dir, budget / 2);
    let mut names = args.supplementary.then(|| Sorter::new(dir, budget / 2));
    let mut rec = RecordBuf::default();
    while input.read_record_buf(&mut rec)? {
        let ordinal = scan.input_count;
        scan.input_count += 1;
        if let Some(ex) = examiner.examine(&rec, None)? {
            count_examined(&mut scan.stats, &ex);
            candidates.push(Candidate::new(ex, ordinal, args.optical_distance != 0))?;
        } else if let Some(names) = &mut names
            && is_supplementary_or_secondary(&rec)
        {
            names.push(NameEvent {
                name: record_name(&rec).into(),
                alignment: Some(ordinal),
            })?;
        }
    }
    drop(input);

    let run = candidates.finish()?;
    let mut grouped = run.reader()?;
    let mut replay = run.reader()?;
    let mut next = grouped.read()?;
    while let Some(first) = next.take() {
        let key = first.key;
        let mut winner = first;
        let mut group_count = 1;
        let mut optical = OpticalGroup::new(dir, budget / 2);
        let mut last = (None, Box::<[u8]>::default());
        optical.add(&winner, &mut last)?;
        loop {
            next = grouped.read()?;
            let Some(row) = next.take_if(|row| row.key == key) else {
                break;
            };
            group_count += 1;
            optical.add(&row, &mut last)?;
            if row.rank > winner.rank || (row.rank == winner.rank && row.name < winner.name) {
                winner = row;
            }
        }
        if args.optical_distance > 0 {
            let count = optical.count(args.optical_distance)?;
            scan.stats.optical_duplicates +=
                count * if matches!(key, DupKey::Pair(_)) { 2 } else { 1 };
        }
        for _ in 0..group_count {
            let row = replay.read()?.context("incomplete markdup scratch group")?;
            if row.name != winner.name {
                scan.mark_dup(&row)?;
                if let Some(names) = &mut names {
                    names.push(NameEvent {
                        name: row.name,
                        alignment: None,
                    })?;
                }
            }
        }
    }
    if let Some(names) = names {
        let run = names.finish()?;
        let mut reader = run.reader()?;
        let mut duplicate = None;
        while let Some(event) = reader.read()? {
            if let Some(ordinal) = event.alignment {
                if duplicate.as_deref() == Some(event.name.as_ref()) {
                    scan.mark(ordinal)?;
                }
            } else {
                duplicate = Some(event.name);
            }
        }
    }
    scan.finish().context("finish external markdup decisions")
}

fn read_loc(input: &mut impl Read) -> io::Result<OpticalLoc> {
    Ok(OpticalLoc {
        tile: u64::from_le_bytes(bytes(input)?),
        x: i32::from_le_bytes(bytes(input)?),
        y: i32::from_le_bytes(bytes(input)?),
    })
}

fn write_loc(output: &mut impl Write, loc: OpticalLoc) -> io::Result<()> {
    output.write_all(&loc.tile.to_le_bytes())?;
    output.write_all(&loc.x.to_le_bytes())?;
    output.write_all(&loc.y.to_le_bytes())
}

enum PointStore {
    Memory(Vec<OpticalLoc>),
    Disk(BufWriter<File>, u64),
}

struct OpticalGroup<'a> {
    dir: &'a Path,
    max_points: usize,
    points: PointStore,
}

impl<'a> OpticalGroup<'a> {
    fn new(dir: &'a Path, budget: usize) -> Self {
        Self {
            dir,
            max_points: budget / (2 * size_of::<OpticalLoc>() + 2 * size_of::<u32>()),
            points: PointStore::Memory(Vec::new()),
        }
    }

    fn add(
        &mut self,
        row: &Candidate,
        last: &mut (Option<OpticalLoc>, Box<[u8]>),
    ) -> io::Result<()> {
        let Some(loc) = row.loc else { return Ok(()) };
        if last.0 == Some(loc) && row.name == last.1 {
            return Ok(());
        }
        *last = (Some(loc), row.name.clone());
        if let PointStore::Memory(points) = &mut self.points {
            if points.len() < self.max_points {
                points.push(loc);
                return Ok(());
            }
            let mut file = BufWriter::new(tempfile::tempfile_in(self.dir)?);
            for &point in points.iter() {
                write_loc(&mut file, point)?;
            }
            self.points = PointStore::Disk(file, points.len() as u64);
        }
        if let PointStore::Disk(file, count) = &mut self.points {
            write_loc(file, loc)?;
            *count += 1;
        }
        Ok(())
    }

    fn count(self, distance: u32) -> io::Result<u64> {
        match self.points {
            PointStore::Memory(points) => Ok(count_optical(&points, distance)),
            PointStore::Disk(file, count) => {
                count_disk_optical(self.dir, file.into_inner()?, count, distance)
            }
        }
    }
}

fn count_disk_optical(dir: &Path, points: File, count: u64, distance: u32) -> io::Result<u64> {
    // Exact connected components for dense optical groups. Candidate records
    // already give (tile, x, y) order, so the inner scan stops beyond the
    // x-window. Store the union-find parents on disk to bound memory.
    let mut parents = tempfile::tempfile_in(dir)?;
    {
        let mut out = BufWriter::new(&mut parents);
        for i in 0..count {
            out.write_all(&i.to_le_bytes())?;
        }
        out.flush()?;
    }
    let mut points = BufReader::new(points);
    let mut duplicates = 0;
    let distance = i64::from(distance);
    for i in 0..count.saturating_sub(1) {
        points.seek(SeekFrom::Start(i * 16))?;
        let left = read_loc(&mut points)?;
        let mut left_root = disk_root(&mut parents, i)?;
        for j in i + 1..count {
            let right = read_loc(&mut points)?;
            if left.tile != right.tile || i64::from(right.x) - i64::from(left.x) > distance {
                break;
            }
            if (i64::from(right.y) - i64::from(left.y)).abs() <= distance {
                let right_root = disk_root(&mut parents, j)?;
                if left_root != right_root {
                    let low = left_root.min(right_root);
                    let high = left_root.max(right_root);
                    parents.seek(SeekFrom::Start(high * 8))?;
                    parents.write_all(&low.to_le_bytes())?;
                    left_root = low;
                    duplicates += 1;
                }
            }
        }
    }
    Ok(duplicates)
}

fn disk_root(parents: &mut File, mut i: u64) -> io::Result<u64> {
    loop {
        parents.seek(SeekFrom::Start(i * 8))?;
        let parent = u64::from_le_bytes(bytes(parents)?);
        if parent == i {
            return Ok(i);
        }
        parents.seek(SeekFrom::Start(parent * 8))?;
        let grandparent = bytes(parents)?;
        parents.seek(SeekFrom::Start(i * 8))?;
        parents.write_all(&grandparent)?;
        i = u64::from_le_bytes(grandparent);
    }
}
