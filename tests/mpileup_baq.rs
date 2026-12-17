//! Fixed samtools 1.25 outputs must also pass without an installed oracle.
use std::path::Path;
use std::process::{Command, Stdio};

const REFERENCE: &str = "ACGTACGTACGTACGT";
const READ: &str = "r\t0\tchr1\t2\t60\t2M1I3M\t*\t0\t0\tCGATAA\tIIIIII\n";

fn fixture(dir: &Path, sequence: &str, reads: &str) {
    std::fs::write(dir.join("ref.fa"), format!(">chr1\n{sequence}\n")).unwrap();
    std::fs::write(
        dir.join("reads.sam"),
        format!("@SQ\tSN:chr1\tLN:{}\n{reads}", sequence.len()),
    )
    .unwrap();
}

fn native(dir: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bam"));
    command
        .current_dir(dir)
        .env("PATH", "")
        .env("KIRA_BAM_SAMTOOLS", dir.join("missing-samtools"))
        .args(["mpileup", "-f", "ref.fa"]);
    command
}

fn run(dir: &Path, args: &[&str]) -> String {
    let actual = native(dir).args(args).arg("reads.sam").output().unwrap();
    assert!(actual.status.success(), "{actual:?}");
    if let Some(oracle) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let expected = Command::new(oracle)
            .current_dir(dir)
            .args(["mpileup", "-f", "ref.fa"])
            .args(args)
            .arg("reads.sam")
            .output()
            .unwrap();
        assert!(expected.status.success(), "{expected:?}");
        assert_eq!(actual.stdout, expected.stdout, "options {args:?}");
    }
    String::from_utf8(actual.stdout).unwrap()
}

fn qualities(output: &str) -> Vec<&str> {
    output
        .lines()
        .map(|row| row.rsplit_once('\t').unwrap().1)
        .collect()
}

#[test]
fn default_baq_works_without_a_subprocess_and_filters_after_adjustment() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(path, REFERENCE, READ);
    let adjusted = run(path, &["-Q0"]);
    assert_eq!(qualities(&adjusted), ["$", "$", "$", "\"", "!"]);
    assert_eq!(qualities(&run(path, &["-B"])), ["I"; 5]);
    assert_eq!(qualities(&run(path, &[])), ["*"; 5]);
    let stream = native(path)
        .args(["--baq", "-Q0", "-"])
        .stdin(Stdio::from(
            std::fs::File::open(path.join("reads.sam")).unwrap(),
        ))
        .output()
        .unwrap();
    assert!(stream.status.success(), "{stream:?}");
    assert_eq!(stream.stdout, adjusted.as_bytes());
    let gap = native(path)
        .args(["-a", "-r", "chr1:12-14", "reads.sam"])
        .output()
        .unwrap();
    assert!(gap.status.success(), "{gap:?}");
    assert_eq!(
        gap.stdout,
        b"chr1\t12\tT\t0\t*\t*\nchr1\t13\tA\t0\t*\t*\nchr1\t14\tC\t0\t*\t*\n"
    );

    for source in ["ref.fa", "reads.sam"] {
        let before = std::fs::read(path.join(source)).unwrap();
        assert!(
            !native(path)
                .args(["-o", source, "reads.sam"])
                .output()
                .unwrap()
                .status
                .success()
        );
        assert_eq!(std::fs::read(path.join(source)).unwrap(), before);
    }
}

#[test]
fn bq_is_reused_or_recomputed_and_zq_is_never_applied_twice() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(
        path,
        REFERENCE,
        concat!(
            "existing\t0\tchr1\t2\t60\t2M1I3M\t*\t0\t0\tCGATAA\tIIIIII\tBQ:Z:@ABCD~\n",
            "applied\t0\tchr1\t2\t60\t2M1I3M\t*\t0\t0\tCGATAA\tIIIIII\tZQ:Z:ABCDEF\n",
            "broken\t0\tchr1\t2\t60\t2M1I3M\t*\t0\t0\tCGATAA\tIIIIII\tBQ:Z:bad\n",
        ),
    );
    assert_eq!(
        qualities(&run(path, &["-Q0"])),
        ["II$", "HI$", "FI$", "EI\"", "!I!"]
    );
    assert_eq!(
        qualities(&run(path, &["-Q0", "-E"])),
        ["$I$", "$I$", "$I$", "\"I\"", "!I!"]
    );
    assert_eq!(qualities(&run(path, &["-B"])), ["III"; 5]);
    assert!(
        !native(path)
            .args(["-B", "-E", "reads.sam"])
            .output()
            .unwrap()
            .status
            .success()
    );
}

#[test]
fn baq_precedes_mate_overlap_adjustment() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(
        path,
        REFERENCE,
        concat!(
            "pair\t99\tchr1\t2\t60\t5M\t=\t4\t7\tCGTAC\tIIIII\tBQ:Z:@@@@@\n",
            "pair\t147\tchr1\t4\t60\t5M\t=\t2\t-7\tTACGT\tIIIII\tBQ:Z:JJJJJ\n",
        ),
    );
    assert_eq!(
        qualities(&run(path, &["-Q0"])),
        ["I", "I", "g!", "g!", "g!", "?", "?"]
    );
    assert_eq!(
        qualities(&run(path, &["-Q0", "-E"])),
        ["B", "E", "f!", "i!", "f!", "E", "B"]
    );
    assert_eq!(
        qualities(&run(path, &["-Q0", "-x"])),
        ["I", "I", "I?", "I?", "I?", "?", "?"]
    );
}

#[test]
fn contig_edges_clips_deletions_skips_and_missing_qualities() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(
        path,
        REFERENCE,
        concat!(
            "left\t0\tchr1\t1\t60\t2=1X1M2D3M\t*\t0\t0\tACTTGTA\tIIIIIII\n",
            "skip\t0\tchr1\t3\t60\t2M3N2M\t*\t0\t0\tGTTA\tIIII\n",
            "right\t16\tchr1\t12\t60\t1S5M2S\t*\t0\t0\tNTACGTGG\tIIIIIIII\n",
            "missing\t0\tchr1\t14\t60\t3M\t*\t0\t0\tCGT\t*\n",
        ),
    );
    assert_eq!(
        qualities(&run(path, &["-Q0"])),
        [
            "$", "$", "!I", "!I", "$I", "$I", "$I", "$I", "$I", "B", "E", "E~", "1~", ".~"
        ]
    );
}

#[test]
fn no_initial_deletion_and_adjacent_match_runs_share_the_same_envelope() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let reference = "GGAATAGGTACCAAACTCGATAGTTTCGCTCCTATCGACGTGG";
    let read = "r\t0\tchr1\t4\t60\t13M16M8M\t*\t0\t0\tATAGGTACCAAACNCGNTAGTTTCGCTCCTATCGACG\tF.1?&.I*DQ::9:G*:LD75L;R=G-6B\"GD:*H)S\n";
    fixture(path, reference, read);
    let split = run(path, &["-Q0"]);
    assert_eq!(qualities(&split)[0], "E");
    fixture(path, reference, &read.replace("13M16M8M", "37M"));
    assert_eq!(run(path, &["-Q0"]), split);
}

#[test]
fn long_read_replays_checkpoints_across_a_wide_deletion() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let sequence = "ACATGCGTACGTTCGTGG".repeat(75);
    let query = format!("{}{}", &sequence[..617], &sequence[640..]);
    let read = format!(
        "long\t0\tchr1\t1\t60\t617M23D710M\t*\t0\t0\t{query}\t{}\n",
        "I".repeat(query.len())
    );
    fixture(path, &sequence, &read);
    let output = run(path, &["-Q0"]);
    assert_eq!(output.lines().count(), sequence.len());
    assert_ne!(output, run(path, &["-Q0", "-B"]));
}

#[test]
fn reused_rows_keep_band_boundaries_clear_after_a_wide_deletion() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(
        path,
        "acgtTCGAACGATCGACGTNCGTATGCTACGATCAGTACGTACGT",
        concat!(
            "wide\t0\tchr1\t1\t60\t8M12D10M\t*\t0\t0\tACGTTCGACGTATGCTAC\tIIIIIIIIIIIIIIIIII\n",
            "middle\t0\tchr1\t16\t60\t16M\t*\t0\t0\tACGTNCGTATGCTACG\tIIIIIIIIIIIIIIII\n",
            "end\t0\tchr1\t35\t60\t11M\t*\t0\t0\tAGTACGTACGT\tIIIIIIIIIII\n",
        ),
    );
    let output = run(path, &["-Q0"]);
    let q = qualities(&output);
    assert_eq!(&q[15..23], ["$E", "$I", "$I", "$I", "$I", "$I", "'I", "HI"]);
    assert_eq!(
        &q[31..],
        ["E", "I", "I", "I", "I", "I", "I", "I", "I", "I", "E"]
    );
}
