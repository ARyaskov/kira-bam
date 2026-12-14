use std::collections::{BTreeMap, BTreeSet};
use std::ffi::{OsStr, OsString};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use kira_bam::io::{BamReader, BamWriter};
use kira_bam::sort::sort_and_markdup_in_memory;
use kira_bam::types::OutputFormat;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::header::record::value::map::header::tag::SORT_ORDER;

fn kira() -> &'static OsStr {
    OsStr::new(env!("CARGO_BIN_EXE_kira-bam"))
}

fn oracle() -> Option<OsString> {
    let binary = std::env::var_os("KIRA_BAM_SAMTOOLS");
    if binary.is_none() {
        eprintln!("samtools comparison skipped because KIRA_BAM_SAMTOOLS is unset");
    }
    binary
}

fn checked(command: &mut Command) -> Output {
    let output = command.output().unwrap();
    assert!(
        output.status.success(),
        "{command:?} failed with {}: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn stdout(command: &mut Command) -> String {
    String::from_utf8(checked(command).stdout).unwrap()
}

fn write_sam(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct ReadEnd(String, u16);

#[derive(Debug, Eq, PartialEq)]
struct Alignment {
    fixed: Vec<String>,
    tags: Vec<String>,
}

type Alignments = BTreeMap<ReadEnd, Alignment>;

fn decode(program: &OsStr, path: &Path) -> String {
    stdout(Command::new(program).args(["view", "-h"]).arg(path))
}

// Canonicalizes optional-field ordering and read-group ID renaming. All eleven
// alignment fields and every tag value remain part of the comparison.
fn semantic_alignments(sam: &str, resolve_read_groups: bool) -> (Vec<ReadEnd>, Alignments) {
    let mut groups = BTreeMap::new();
    let mut order = Vec::new();
    let mut records = BTreeMap::new();
    for row in sam.lines() {
        let fields: Vec<_> = row.split('\t').collect();
        if fields[0] == "@RG" && resolve_read_groups {
            let field = |prefix| {
                fields
                    .iter()
                    .find_map(|value| value.strip_prefix(prefix))
                    .unwrap()
            };
            let id = field("ID:");
            assert!(
                groups.insert(id, (field("SM:"), field("LB:"))).is_none(),
                "duplicate RG ID {id}"
            );
        } else if !row.starts_with('@') {
            let flag = fields[1].parse::<u16>().unwrap();
            let key = ReadEnd(fields[0].to_owned(), flag & 0xc0);
            let mut fixed: Vec<_> = fields[..11].iter().map(|field| field.to_string()).collect();
            if fixed[6] == "=" {
                fixed[6] = fixed[2].clone();
            }
            let mut tags: Vec<_> = fields[11..]
                .iter()
                .map(|field| {
                    if resolve_read_groups && let Some(id) = field.strip_prefix("RG:Z:") {
                        let (sample, library) = groups.get(id).expect("dangling record RG tag");
                        return format!("RG:Z:{sample}/{library}");
                    }
                    field.to_string()
                })
                .collect();
            tags.sort_unstable();
            order.push(key.clone());
            assert!(
                records
                    .insert(key.clone(), Alignment { fixed, tags })
                    .is_none(),
                "duplicate fixture key {key:?}"
            );
        }
    }
    (order, records)
}

fn assert_fields(actual: &Alignments, expected: &Alignments) {
    assert_eq!(actual.len(), expected.len(), "record count");
    for (key, fields) in expected {
        assert_eq!(actual.get(key), Some(fields), "fields for {key:?}");
    }
}

const PAIR_HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrA\tLN:100000\n@SQ\tSN:chrB\tLN:120000\n@RG\tID:pair-rg\tSM:sample\tLB:library\n";

fn prepared_pairs() -> String {
    let mut sam = PAIR_HEADER.to_owned();
    // The tag payload alone exceeds 1 MiB, exercising external sorting
    // independently of changes to the per-record memory estimate.
    let padding = "test-payload".repeat(150);
    for i in (0..160).rev() {
        let chrom = if i % 2 == 0 { "chrA" } else { "chrB" };
        // Nearby duplicate groups overlap in markdup's decision window, so
        // 4 KiB forces a spill even though every fragment is short and local.
        let left = 33 + i * 20;
        let right = left + 170;
        for (label, first_quals, second_quals, first_score, second_score) in [
            ("loser", "++++++++", "55555555", 0, 160),
            ("winner", "IIIIIIII", "++++++++", 320, 0),
        ] {
            let name = format!("{label}-{i}");
            writeln!(
                sam,
                "{name}\t147\t{chrom}\t{right}\t37\t6M2S\t=\t{left}\t-176\tGTACGTAA\t{second_quals}\tMC:Z:2S6M\tMQ:i:49\tms:i:{first_score}\tRG:Z:pair-rg\tMD:Z:6\tNM:i:0\tZZ:Z:{name}:2:{padding}"
            ).unwrap();
            writeln!(
                sam,
                "{name}\t99\t{chrom}\t{left}\t49\t2S6M\t=\t{right}\t176\tTTACGTAC\t{first_quals}\tMC:Z:6M2S\tMQ:i:37\tms:i:{second_score}\tRG:Z:pair-rg\tMD:Z:6\tNM:i:0\tZZ:Z:{name}:1:{padding}"
            ).unwrap();
        }
    }
    sam
}

fn library_sort_and_markdup(input: &Path, output: &Path) {
    let mut reader = BamReader::open(input).unwrap();
    let mut header = reader.header().clone();
    header
        .header_mut()
        .as_mut()
        .unwrap()
        .other_fields_mut()
        .insert(SORT_ORDER, b"coordinate".as_slice().into());
    let mut records = Vec::new();
    let mut record = RecordBuf::default();
    while reader.read_record_buf(&mut record).unwrap() {
        records.push(std::mem::take(&mut record));
    }
    let sorted = sort_and_markdup_in_memory(records, true).unwrap();
    let mut writer = BamWriter::create(Some(output), header, OutputFormat::Bam).unwrap();
    writer.write_header().unwrap();
    for record in &sorted {
        writer.write_record_buf(record).unwrap();
    }
    writer.finish().unwrap();
}

#[test]
fn library_and_cli_preserve_each_alignment_across_threads_and_spills() {
    let dir = tempfile::tempdir().unwrap();
    let input_text = prepared_pairs();
    let input = write_sam(dir.path(), "prepared.sam", &input_text);
    let scratch = dir.path().join("scratch");
    std::fs::create_dir(&scratch).unwrap();
    let samtools = oracle();
    // Use samtools to decode all BAM outputs when it is available, including
    // the file produced through the embedded Rust API.
    let decoder = samtools.as_deref().unwrap_or(kira());
    let (_, mut expected) = semantic_alignments(&input_text, false);
    assert_eq!(expected.len(), 640);
    for (key, fields) in &mut expected {
        if key.0.starts_with("loser-") {
            fields.fixed[1] = (fields.fixed[1].parse::<u16>().unwrap() | 0x400).to_string();
        }
    }

    let library = dir.path().join("library.bam");
    library_sort_and_markdup(&input, &library);
    let (library_order, actual) = semantic_alignments(&decode(decoder, &library), false);
    assert_fields(&actual, &expected);

    for threads in ["1", "4"] {
        for (sort_memory, markdup_memory) in [("64M", "64M"), ("1M", "4K")] {
            let sorted = dir
                .path()
                .join(format!("sorted-{threads}-{sort_memory}.bam"));
            let marked = dir
                .path()
                .join(format!("marked-{threads}-{sort_memory}.bam"));
            checked(
                Command::new(kira())
                    .args(["sort", "-@", threads, "-m", sort_memory, "--tmpdir"])
                    .arg(&scratch)
                    .arg("-o")
                    .arg(&sorted)
                    .arg(&input),
            );
            checked(
                Command::new(kira())
                    .args([
                        "markdup",
                        "-@",
                        threads,
                        "--memory",
                        markdup_memory,
                        "--tmpdir",
                    ])
                    .arg(&scratch)
                    .arg(&sorted)
                    .arg(&marked),
            );
            let (order, records) = semantic_alignments(&decode(decoder, &marked), false);
            assert_eq!(
                order, library_order,
                "CLI order at {threads} threads, sort budget {sort_memory}"
            );
            assert_fields(&records, &expected);
        }
    }

    let fused = dir.path().join("fused.bam");
    checked(
        Command::new(kira())
            .args(["sort", "--markdup", "-@", "4", "-m", "64M", "--tmpdir"])
            .arg(&scratch)
            .arg("-o")
            .arg(&fused)
            .arg(&input),
    );
    let (order, records) = semantic_alignments(&decode(decoder, &fused), false);
    assert_eq!(order, library_order);
    assert_fields(&records, &expected);

    // A paired control proves the 1 MiB matrix arm actually reached the
    // sort's spill branch. Fused markdup requires an in-memory chunk.
    let rejected = dir.path().join("fused-spill.bam");
    let result = Command::new(kira())
        .args(["sort", "--markdup", "-m", "1M", "--tmpdir"])
        .arg(&scratch)
        .arg("-o")
        .arg(&rejected)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("in-memory chunk"),
        "{result:?}"
    );
    assert!(!rejected.exists());
    assert!(std::fs::read_dir(&scratch).unwrap().next().is_none());

    if let Some(binary) = samtools {
        let sorted = dir.path().join("samtools-sorted.bam");
        let marked = dir.path().join("samtools-marked.bam");
        checked(
            Command::new(&binary)
                .args(["sort", "-o"])
                .arg(&sorted)
                .arg(&input),
        );
        checked(
            Command::new(&binary)
                .arg("markdup")
                .arg(&sorted)
                .arg(&marked),
        );
        let (order, records) = semantic_alignments(&decode(&binary, &marked), false);
        assert_eq!(order, library_order);
        assert_fields(&records, &expected);
    }
}

const MERGE_A: &str = "\
@HD\tVN:1.6\tSO:queryname\tSS:queryname:natural\n\
@SQ\tSN:chrA\tLN:500\n\
@SQ\tSN:chrB\tLN:700\n\
@RG\tID:shared\tSM:alpha\tLB:first-lib\n\
first-cross\t97\tchrA\t15\t30\t4M\tchrB\t45\t0\tACGT\tIIII\tRG:Z:shared\n\
first-cross\t145\tchrB\t45\t60\t4M\tchrA\t15\t0\tTGCA\tIIII\tRG:Z:shared\n\
first-single\t0\tchrB\t60\t50\t4M\t*\t0\t0\tGATC\tIIII\tRG:Z:shared\n";
const MERGE_B: &str = "\
@HD\tVN:1.6\tSO:queryname\tSS:queryname:natural\n\
@SQ\tSN:chrC\tLN:900\n\
@SQ\tSN:chrA\tLN:500\n\
@RG\tID:shared\tSM:beta\tLB:second-lib\n\
second-cross\t97\tchrC\t23\t36\t4M\tchrA\t17\t0\tAAAA\tIIII\tRG:Z:shared\n\
second-cross\t145\tchrA\t17\t52\t4M\tchrC\t23\t0\tCCCC\tIIII\tRG:Z:shared\n\
second-single\t0\tchrA\t70\t44\t4M\t*\t0\t0\tAGCT\tIIII\tRG:Z:shared\n";

#[test]
fn name_merge_preserves_reference_and_group_ownership_for_permuted_sparse_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let first = write_sam(dir.path(), "first.sam", MERGE_A);
    let second = write_sam(dir.path(), "second.sam", MERGE_B);
    let (_, mut expected) = semantic_alignments(MERGE_A, true);
    expected.extend(semantic_alignments(MERGE_B, true).1);
    assert_eq!(expected.len(), 6);
    let samtools = oracle();
    let decoder = samtools.as_deref().unwrap_or(kira());
    for threads in ["1", "4"] {
        let output = dir.path().join(format!("kira-merged-{threads}.bam"));
        checked(
            Command::new(kira())
                .args(["merge", "-n", "-@", threads, "-o"])
                .arg(&output)
                .arg(&first)
                .arg(&second),
        );
        let sam = decode(decoder, &output);
        let dictionary: Vec<_> = sam
            .lines()
            .filter(|line| line.starts_with("@SQ\t"))
            .map(|line| {
                line.split('\t')
                    .find_map(|field| field.strip_prefix("SN:"))
                    .unwrap()
            })
            .collect();
        assert_eq!(dictionary, ["chrA", "chrB", "chrC"]);
        assert_fields(&semantic_alignments(&sam, true).1, &expected);
    }
    if let Some(binary) = samtools {
        let output = dir.path().join("samtools-merged.bam");
        checked(
            Command::new(&binary)
                .args(["merge", "-n", "-o"])
                .arg(&output)
                .arg(&first)
                .arg(&second),
        );
        assert_fields(
            &semantic_alignments(&decode(&binary, &output), true).1,
            &expected,
        );
    }
}

const COORDINATE: &str = "\
@HD\tVN:1.6\tSO:coordinate\n\
@SQ\tSN:chrA\tLN:50000\n\
@SQ\tSN:chrB\tLN:40000\n\
@SQ\tSN:empty\tLN:100\n\
a-before\t0\tchrA\t16380\t40\t3M\t*\t0\t0\tACT\tIII\tNM:i:0\n\
a-deletion\t0\tchrA\t16382\t40\t2M3D2M\t*\t0\t0\tACGT\tIIII\tNM:i:3\n\
a-start\t0\tchrA\t16384\t40\t1S1M2I1M\t*\t0\t0\tACGTA\tIIIII\tNM:i:2\n\
a-skip\t0\tchrA\t16385\t40\t2M5N2M\t*\t0\t0\tAGCT\tIIII\tNM:i:0\n\
a-after\t0\tchrA\t16390\t40\t2M\t*\t0\t0\tAC\tII\tNM:i:0\n\
b-start\t0\tchrB\t16384\t37\t2M\t*\t0\t0\tTC\tII\tNM:i:0\n";

fn sequential_overlap(sam: &str, chrom: &str, lo: usize, hi: usize) -> String {
    let mut selected = String::new();
    for line in sam.lines().filter(|line| !line.starts_with('@')) {
        let fields: Vec<_> = line.split('\t').collect();
        if fields[2] != chrom {
            continue;
        }
        let start = fields[3].parse::<usize>().unwrap();
        let mut span = 0;
        let mut length = 0;
        for c in fields[5].bytes() {
            if c.is_ascii_digit() {
                length = 10 * length + usize::from(c - b'0');
            } else {
                if matches!(c, b'M' | b'D' | b'N' | b'=' | b'X') {
                    span += length;
                }
                length = 0;
            }
        }
        assert!(span > 0 && length == 0);
        if start <= hi && start + span > lo {
            writeln!(selected, "{line}").unwrap();
        }
    }
    selected
}

#[test]
fn bai_and_csi_queries_match_sequential_alignment_overlap_across_boundaries() {
    let dir = tempfile::tempdir().unwrap();
    // Each record is over 16 KiB uncompressed. The file spans more than one
    // BGZF block even though the records themselves are short alignments.
    let tag = "block-boundary".repeat(1200);
    let mut text = String::new();
    for row in COORDINATE.lines() {
        if row.starts_with('@') {
            writeln!(text, "{row}").unwrap();
        } else {
            writeln!(text, "{row}\tZZ:Z:{tag}").unwrap();
        }
    }
    let input = write_sam(dir.path(), "ordered.sam", &text);
    let bam = dir.path().join("ordered.bam");
    checked(
        Command::new(kira())
            .args(["view", "-b", "-o"])
            .arg(&bam)
            .arg(&input),
    );
    let mut reader = BamReader::open(&bam).unwrap();
    let mut record = RecordBuf::default();
    let mut blocks = BTreeSet::new();
    while reader.read_record_buf(&mut record).unwrap() {
        blocks.insert(reader.compressed_position().unwrap());
    }
    assert!(
        blocks.len() > 1,
        "index fixture must span multiple BGZF blocks"
    );
    drop(reader);
    let samtools = oracle();
    let decoder = samtools.as_deref().unwrap_or(kira());
    let sequential = decode(decoder, &bam);
    assert_fields(
        &semantic_alignments(&sequential, false).1,
        &semantic_alignments(&text, false).1,
    );
    for (option, extension, threads) in [("-b", "bai", "3"), ("-c", "csi", "1")] {
        let index = dir.path().join(format!("kira.{extension}"));
        checked(
            Command::new(kira())
                .args(["index", option, "-@", threads, "-o"])
                .arg(&index)
                .arg(&bam),
        );
        let oracle_index = dir.path().join(format!("samtools.{extension}"));
        if let Some(binary) = &samtools {
            checked(
                Command::new(binary)
                    .args(["index", option, "-o"])
                    .arg(&oracle_index)
                    .arg(&bam),
            );
        }
        for (chrom, lo, hi, names) in [
            ("chrA", 16383, 16384, &["a-deletion", "a-start"][..]),
            ("chrA", 16384, 16384, &["a-deletion", "a-start"][..]),
            (
                "chrA",
                16385,
                16387,
                &["a-deletion", "a-skip", "a-start"][..],
            ),
            ("chrA", 16388, 16389, &["a-deletion", "a-skip"][..]),
            ("chrA", 16389, 16389, &["a-skip"][..]),
            ("chrA", 16390, 16390, &["a-after", "a-skip"][..]),
            ("chrB", 16384, 16384, &["b-start"][..]),
            ("empty", 1, 2, &[][..]),
        ] {
            let region = format!("{chrom}:{lo}-{hi}");
            let (_, expected) =
                semantic_alignments(&sequential_overlap(&sequential, chrom, lo, hi), false);
            let members: BTreeSet<_> = expected.keys().map(|key| key.0.as_str()).collect();
            assert_eq!(
                members,
                names.iter().copied().collect(),
                "fixture for {region}"
            );
            let verify = |bin, idx| {
                let sam = stdout(
                    Command::new(bin)
                        .args(["view", "-X"])
                        .arg(&bam)
                        .arg(idx)
                        .arg(&region),
                );
                assert_fields(&semantic_alignments(&sam, false).1, &expected);
            };
            verify(kira(), &index);
            if let Some(binary) = &samtools {
                verify(binary.as_os_str(), &index);
                verify(kira(), &oracle_index);
            }
        }
    }
}
