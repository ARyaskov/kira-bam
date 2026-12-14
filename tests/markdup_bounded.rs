use std::collections::BTreeSet;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use kira_bam::io::BamReader;
use noodles_sam::alignment::RecordBuf;

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n";
type Duplicates = BTreeSet<(String, u16)>;

fn run(command: &mut Command) -> Output {
    let out = command.output().unwrap();
    assert!(out.status.success(), "{command:?}: {out:?}");
    out
}

fn fixture(dir: &Path, body: &str) -> PathBuf {
    let sam = dir.join("input.sam");
    std::fs::write(&sam, format!("{HEADER}{body}")).unwrap();
    sam
}

fn duplicate_flags(path: &Path) -> Duplicates {
    let mut input = BamReader::open(path).unwrap();
    let mut record = RecordBuf::default();
    let mut duplicates = BTreeSet::new();
    while input.read_record_buf(&mut record).unwrap() {
        let flags = u16::from(record.flags());
        if flags & 0x400 != 0 {
            duplicates.insert((record.name().unwrap().to_string(), flags & !0x400));
        }
    }
    duplicates
}

fn mark(dir: &Path, input: &Path, name: &str, extra: &[&str]) -> PathBuf {
    let out = dir.join(name);
    run(Command::new(env!("CARGO_BIN_EXE_kira-bam"))
        .arg("markdup")
        .args(extra)
        .arg("--tmpdir")
        .arg(dir)
        .arg(input)
        .arg(&out));
    assert!(
        std::fs::read_dir(dir).unwrap().all(|entry| !entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with("kira-bam-markdup-")),
        "markdup must clean its scratch on success"
    );
    out
}

fn compare_samtools(dir: &Path, input: &Path, extra: &[&str], expected: &Duplicates) {
    let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") else {
        eprintln!("skip: set KIRA_BAM_SAMTOOLS to run the markdup oracle");
        return;
    };
    let bam = dir.join("samtools-input.bam");
    let out = dir.join("samtools-output.bam");
    run(Command::new(&samtools)
        .args(["view", "-b", "-o"])
        .arg(&bam)
        .arg(input));
    run(Command::new(&samtools)
        .arg("markdup")
        .args(extra)
        .arg(&bam)
        .arg(&out));
    assert_eq!(&duplicate_flags(&out), expected);
}

#[test]
fn bounded_window_and_forced_external_runs_match_by_alignment() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("input.sam");
    let mut file = std::io::BufWriter::new(std::fs::File::create(&sam).unwrap());
    file.write_all(HEADER.as_bytes()).unwrap();
    let mut expected = BTreeSet::new();
    for i in 0..1200 {
        let pos = 5 + 4 * i;
        for (label, quality) in [("low", "5555"), ("high", "IIII")] {
            writeln!(
                file,
                "{label}-{i}\t0\tchr1\t{pos}\t60\t4M\t*\t0\t0\tACGT\t{quality}"
            )
            .unwrap();
        }
        expected.insert((format!("low-{i}"), 0));
    }
    file.flush().unwrap();
    let window = mark(dir.path(), &sam, "window.bam", &["--memory", "64M"]);
    let spilled = mark(dir.path(), &sam, "spilled.bam", &["--memory", "4K"]);
    assert_eq!(duplicate_flags(&window), expected);
    assert_eq!(duplicate_flags(&spilled), expected);
    compare_samtools(dir.path(), &sam, &[], &expected);
}

#[test]
fn distant_clipped_pairs_and_supplementary_alignments_survive_spills() {
    let dir = tempfile::tempdir().unwrap();
    let input = fixture(
        dir.path(),
        "\
loser\t2113\tchr1\t1\t60\t6M\t=\t30100\t0\tACGTAC\t555555\tSA:Z:chr1,100,+,2S4M,60,0;\n\
winner\t99\tchr1\t100\t60\t2S4M\t=\t30100\t30004\tACGTAC\tIIIIII\tMC:Z:4M2S\tms:i:240\n\
loser\t99\tchr1\t100\t60\t2S4M\t=\t30100\t30004\tACGTAC\t555555\tMC:Z:4M2S\tms:i:120\tSA:Z:chr1,1,+,6M,60,0;\n\
winner\t147\tchr1\t30100\t60\t4M2S\t=\t100\t-30004\tACGTAC\tIIIIII\tMC:Z:2S4M\tms:i:240\n\
loser\t147\tchr1\t30100\t60\t4M2S\t=\t100\t-30004\tACGTAC\t555555\tMC:Z:2S4M\tms:i:120\n\
loser\t401\tchr1\t45000\t60\t6M\t=\t100\t0\tACGTAC\t555555\n",
    );
    let mut expected = BTreeSet::from([("loser".into(), 99), ("loser".into(), 147)]);
    let plain = mark(dir.path(), &input, "plain.bam", &["--memory", "4K"]);
    assert_eq!(duplicate_flags(&plain), expected);
    let propagated = mark(
        dir.path(),
        &input,
        "supplementary.bam",
        &["-S", "--memory", "4K"],
    );
    expected.extend([("loser".into(), 2113), ("loser".into(), 401)]);
    assert_eq!(duplicate_flags(&propagated), expected);
    compare_samtools(dir.path(), &input, &["-S"], &expected);

    let removed = mark(
        dir.path(),
        &input,
        "removed.bam",
        &["-S", "-r", "--memory", "4K"],
    );
    let mut reader = BamReader::open(removed).unwrap();
    let mut record = RecordBuf::default();
    let mut count = 0;
    while reader.read_record_buf(&mut record).unwrap() {
        assert_eq!(record.name().unwrap(), "winner");
        count += 1;
    }
    assert_eq!(count, 2);
}

#[test]
fn long_leading_clip_can_reopen_a_group_evicted_by_the_window() {
    let dir = tempfile::tempdir().unwrap();
    let seq = "A".repeat(4904);
    let quals = "I".repeat(seq.len());
    let input = fixture(
        dir.path(),
        &format!(
            "early\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\t5555\n\
bridge\t0\tchr1\t2000\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
late\t0\tchr1\t5000\t60\t4900S4M\t*\t0\t0\t{seq}\t{quals}\n"
        ),
    );
    let out = mark(dir.path(), &input, "backtracked.bam", &["--memory", "64M"]);
    let expected = BTreeSet::from([("early".into(), 0)]);
    assert_eq!(duplicate_flags(&out), expected);
    compare_samtools(dir.path(), &input, &["-l", "5000"], &expected);
}

#[test]
fn dense_optical_group_keeps_exact_connectivity_across_spills() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("input.sam");
    let mut file = std::io::BufWriter::new(std::fs::File::create(&sam).unwrap());
    file.write_all(HEADER.as_bytes()).unwrap();
    for tile in ["1101", "1102"] {
        for i in 0..70 {
            let x = 100 + 3 * i;
            writeln!(
                file,
                "M:1:FC:1:{tile}:{x}:100\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII",
            )
            .unwrap();
        }
    }
    file.flush().unwrap();
    let high = dir.path().join("high.txt");
    let low = dir.path().join("low.txt");
    let in_memory = mark(
        dir.path(),
        &sam,
        "large-budget.bam",
        &["-d", "3", "-s", high.to_str().unwrap()],
    );
    let on_disk = mark(
        dir.path(),
        &sam,
        "small-budget.bam",
        &["--memory", "4K", "-d", "3", "-s", low.to_str().unwrap()],
    );
    assert_eq!(duplicate_flags(&in_memory), duplicate_flags(&on_disk));
    let stats = std::fs::read_to_string(low).unwrap();
    assert_eq!(stats, std::fs::read_to_string(high).unwrap());
    assert!(
        stats.lines().any(|line| line == "DUPLICATE OPTICAL 138"),
        "{stats}"
    );
}
