use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use kira_bam::io::BamReader;
use kira_bam::markdup::{MarkdupOptions, MarkdupPolicy, mark_duplicates_in_memory_with_policy};
use kira_bam::sort::sort_and_markdup_in_memory;
use noodles_sam::alignment::RecordBuf;
use tempfile::TempDir;

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
const QC_READS: &str = "failed\t512\tchr1\t80\t60\t4M\t*\t0\t0\tACGT\tIIII\npassing\t0\tchr1\t80\t60\t4M\t*\t0\t0\tACGT\t5555\n";
const QC_PAIRS: &str = "\
pair-failed\t611\tchr1\t400\t60\t4M\t=\t500\t104\tACGT\tIIII\tMC:Z:4M\tms:i:160\n\
pair-passing\t99\tchr1\t400\t60\t4M\t=\t500\t104\tACGT\t5555\tMC:Z:4M\tms:i:80\n\
pair-failed\t659\tchr1\t500\t60\t4M\t=\t400\t-104\tACGT\tIIII\tMC:Z:4M\tms:i:160\n\
pair-passing\t147\tchr1\t500\t60\t4M\t=\t400\t-104\tACGT\t5555\tMC:Z:4M\tms:i:80\n";

fn paired_reads(tags: [&str; 4]) -> String {
    let [high_r1, low_r1, high_r2, low_r2] = tags;
    format!(
        "z-higher\t99\tchr1\t100\t60\t2S4M\t=\t200\t104\tACGTAC\tIIIIII{high_r1}\na-lower\t99\tchr1\t100\t60\t2S4M\t=\t200\t104\tACGTAC\t++++++{low_r1}\nz-higher\t147\tchr1\t200\t60\t4M2S\t=\t100\t-104\tACGTAC\t++++++{high_r2}\na-lower\t147\tchr1\t200\t60\t4M2S\t=\t100\t-104\tACGTAC\t??????{low_r2}\n"
    )
}

const VALID_TAGS: [&str; 4] = [
    "\tMC:Z:4M2S\tms:i:0",
    "\tMC:Z:4M2S\tms:i:180",
    "\tMC:Z:2S4M\tms:i:240",
    "\tMC:Z:2S4M\tms:i:0",
];

fn sam(dir: &TempDir, body: &str) -> PathBuf {
    let path = dir.path().join("input.sam");
    std::fs::write(&path, format!("{HEADER}{body}")).unwrap();
    path
}

fn checked(command: &mut Command) -> Output {
    let output = command.output().unwrap();
    assert!(output.status.success(), "{command:?}: {output:?}");
    output
}

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

fn records(path: &Path) -> Vec<RecordBuf> {
    let mut reader = BamReader::open(path).unwrap();
    let mut records = Vec::new();
    let mut record = RecordBuf::default();
    while reader.read_record_buf(&mut record).unwrap() {
        records.push(std::mem::take(&mut record));
    }
    records
}

fn duplicate_names(records: &[RecordBuf]) -> BTreeSet<(String, u16)> {
    records
        .iter()
        .filter_map(|rec| {
            let flags = u16::from(rec.flags());
            (flags & 0x400 != 0).then(|| (rec.name().unwrap().to_string(), flags & 0xc0))
        })
        .collect()
}

fn both_mates(name: &str) -> BTreeSet<(String, u16)> {
    BTreeSet::from([(name.to_owned(), 0x40), (name.to_owned(), 0x80)])
}

#[test]
fn standalone_rejects_missing_or_invalid_pair_metadata_before_output() {
    let dir = tempfile::tempdir().unwrap();
    for (tags, expected_error) in [
        ("", "MC"),
        ("\tMC:Z:4M2S", "ms"),
        ("\tMC:Z:4M2S0\tms:i:0", "MC"),
        ("\tMC:Z:4Z\tms:i:0", "MC"),
        ("\tMC:Z:1M1S1M\tms:i:0", "MC"),
        ("\tMC:Z:1S1H4M\tms:i:0", "MC"),
        ("\tMC:Z:4M1H1S\tms:i:0", "MC"),
        ("\tMC:Z:4M2S\tms:i:-1", "ms"),
    ] {
        let mut pair_tags = VALID_TAGS;
        pair_tags[0] = tags;
        let input = sam(&dir, &paired_reads(pair_tags));
        let output = dir.path().join("marked.bam");
        let result = cli()
            .args(["markdup", "-r"])
            .arg(&input)
            .arg(&output)
            .output()
            .unwrap();
        assert!(!result.status.success());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            stderr.contains(expected_error) && stderr.contains("z-higher"),
            "{stderr}"
        );
        assert!(!output.exists());
    }

    let input = sam(&dir, &paired_reads([""; 4]));
    let output = dir.path().join("sorted.bam");
    let result = cli()
        .args(["sort", "--markdup", "-o"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!output.exists());
}

#[test]
fn approximate_mode_removes_both_ends_using_a_shared_pair_key() {
    let dir = tempfile::tempdir().unwrap();
    let input = sam(&dir, &paired_reads([""; 4]));
    let output = dir.path().join("marked.bam");
    checked(
        cli()
            .args(["markdup", "-r", "--allow-approximate"])
            .arg(&input)
            .arg(&output),
    );
    let retained: BTreeSet<_> = records(&output)
        .iter()
        .map(|rec| {
            (
                rec.name().unwrap().to_string(),
                u16::from(rec.flags()) & 0xc0,
            )
        })
        .collect();
    assert_eq!(retained, both_mates("a-lower"));
}

#[test]
fn library_reconstructs_complete_templates_when_any_end_lacks_tags() {
    let dir = tempfile::tempdir().unwrap();
    let mut partial = VALID_TAGS;
    partial[1] = "\tMC:Z:4M2S";
    for tags in [[""; 4], partial, VALID_TAGS] {
        let input = sam(&dir, &paired_reads(tags));
        let marked = sort_and_markdup_in_memory(records(&input), true).unwrap();
        assert_eq!(duplicate_names(&marked), both_mates("a-lower"));
    }
}

#[test]
fn library_pairs_using_unclipped_ends_even_when_clipped_starts_differ() {
    let dir = tempfile::tempdir().unwrap();
    let input = sam(
        &dir,
        "\
a-lower\t99\tchr1\t99\t60\t1S5M\t=\t200\t106\tACGTAC\t++++++\n\
z-higher\t99\tchr1\t100\t60\t2S4M\t=\t200\t104\tACGTAC\tIIIIII\n\
z-higher\t147\tchr1\t200\t60\t4M2S\t=\t100\t-104\tACGTAC\t++++++\n\
a-lower\t147\tchr1\t200\t60\t5M1S\t=\t99\t-106\tACGTAC\t??????\n",
    );
    let marked = sort_and_markdup_in_memory(records(&input), true).unwrap();
    assert_eq!(duplicate_names(&marked), both_mates("a-lower"));
}

#[test]
fn library_rejects_an_unresolved_mapped_mate() {
    let dir = tempfile::tempdir().unwrap();
    let input = sam(&dir, &paired_reads([""; 4]));
    let mut slice = records(&input);
    slice.pop();
    assert!(sort_and_markdup_in_memory(slice, true).is_err());
}

#[test]
fn qcfail_is_opt_in_and_pair_ranking_prefers_passing_reads() {
    let dir = tempfile::tempdir().unwrap();
    let input = sam(&dir, &format!("{QC_READS}{QC_PAIRS}"));
    for include_fails in [false, true] {
        let expected = if include_fails {
            let mut expected = both_mates("pair-failed");
            expected.insert(("passing".into(), 0));
            expected
        } else {
            BTreeSet::new()
        };
        let output = dir.path().join(format!("include-{include_fails}.bam"));
        let mut command = cli();
        command.arg("markdup");
        if include_fails {
            command.arg("--include-fails");
        }
        checked(command.arg(&input).arg(&output));
        assert_eq!(duplicate_names(&records(&output)), expected);

        let mut reads = records(&input);
        let stats = mark_duplicates_in_memory_with_policy(
            &mut reads,
            &MarkdupOptions::default(),
            MarkdupPolicy {
                include_fails,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(stats.examined, if include_fails { 6 } else { 3 });
        assert_eq!(duplicate_names(&reads), expected);
    }
}

#[test]
fn prepared_pairs_and_qcfail_policy_match_samtools() {
    let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") else {
        eprintln!("skip: set KIRA_BAM_SAMTOOLS to compare markdup with samtools");
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let input = sam(
        &dir,
        &format!("{QC_READS}{}{QC_PAIRS}", paired_reads(VALID_TAGS)),
    );
    let bam = dir.path().join("input.bam");
    checked(
        Command::new(&samtools)
            .args(["view", "-b", "-o"])
            .arg(&bam)
            .arg(&input),
    );
    for include_fails in [false, true] {
        let oracle = dir.path().join(format!("samtools-{include_fails}.bam"));
        let actual = dir.path().join(format!("kira-{include_fails}.bam"));
        let mut oracle_command = Command::new(&samtools);
        let mut actual_command = cli();
        oracle_command.arg("markdup");
        actual_command.arg("markdup");
        if include_fails {
            oracle_command.arg("--include-fails");
            actual_command.arg("--include-fails");
        }
        checked(oracle_command.arg(&bam).arg(&oracle));
        checked(actual_command.arg(&bam).arg(&actual));
        let mut expected = both_mates("a-lower");
        if include_fails {
            expected.insert(("passing".into(), 0));
            expected.extend(both_mates("pair-failed"));
        }
        assert_eq!(duplicate_names(&records(&oracle)), expected);
        assert_eq!(duplicate_names(&records(&actual)), expected);
    }
}
