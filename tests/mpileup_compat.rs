use std::path::Path;
use std::process::{Command, Output};

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n";

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

fn checked(command: &mut Command) -> Output {
    let output = command.output().unwrap();
    assert!(
        output.status.success(),
        "{command:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn pileup(path: &Path, args: &[&str]) -> Vec<u8> {
    let actual = checked(cli().arg("mpileup").args(args).arg(path)).stdout;
    if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = checked(Command::new(samtools).arg("mpileup").args(args).arg(path)).stdout;
        assert_eq!(actual, oracle, "samtools differed for {args:?}");
    }
    actual
}

#[test]
fn native_depth_admission_precedes_quality_and_can_exceed_the_limit_at_later_starts() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("depth.sam");
    std::fs::write(
        &sam,
        format!(
            "{HEADER}{}",
            concat!(
                "a\t0\tchr1\t2\t60\t3M\t*\t0\t0\tAAA\t!!!\n",
                "b\t0\tchr1\t2\t60\t2M\t*\t0\t0\tGG\tII\n",
                "c\t0\tchr1\t3\t60\t4M\t*\t0\t0\tCCCC\tIIII\n",
                "d\t0\tchr1\t3\t60\t4M\t*\t0\t0\tTTTT\tIIII\n",
                "e\t0\tchr1\t5\t60\t2M\t*\t0\t0\tCC\tII\n",
            )
        ),
    )
    .unwrap();
    assert_eq!(
        pileup(&sam, &["-B", "-d", "1"]),
        concat!(
            "chr1\t2\tN\t0\t*\t*\n",
            "chr1\t3\tN\t1\t^]C\tI\n",
            "chr1\t4\tN\t1\tC\tI\n",
            "chr1\t5\tN\t2\tC^]C\tII\n",
            "chr1\t6\tN\t2\tC$C$\tII\n",
        )
        .as_bytes()
    );
    let uncapped = pileup(&sam, &["-B", "-d", "0"]);
    assert!(uncapped.starts_with(b"chr1\t2\tN\t1\t^]G\tI\n"));
}

#[test]
fn orphan_filter_is_enabled_by_default_and_can_be_disabled() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("orphan.sam");
    std::fs::write(
        &sam,
        format!(
            "{HEADER}normal\t0\tchr1\t2\t60\t1M\t*\t0\t0\tA\tI\norphan\t73\tchr1\t3\t60\t1M\t*\t0\t0\tC\tI\n"
        ),
    )
    .unwrap();
    assert_eq!(pileup(&sam, &[]), b"chr1\t2\tN\t1\t^]A$\tI\n");
    assert_eq!(
        pileup(&sam, &["-A"]),
        b"chr1\t2\tN\t1\t^]A$\tI\nchr1\t3\tN\t1\t^]C$\tI\n"
    );
}

#[test]
fn a_regional_query_uses_spanning_reads_and_zero_fills_only_participating_references() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("span.sam");
    let bam = dir.path().join("span.bam");
    std::fs::write(
        &sam,
        format!("{HEADER}span\t0\tchr1\t2\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n"),
    )
    .unwrap();
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    checked(cli().arg("index").arg(&bam));
    let options = ["-B", "-a", "-r", "chr1:5-8"];
    let indexed = pileup(&bam, &options);
    let streamed = checked(cli().arg("mpileup").args(options).arg(&sam)).stdout;
    assert_eq!(streamed, indexed);
    assert_eq!(
        indexed,
        b"chr1\t5\tN\t1\tT\tI\nchr1\t6\tN\t1\tA$\tI\nchr1\t7\tN\t0\t*\t*\nchr1\t8\tN\t0\t*\t*\n"
    );
    assert!(pileup(&bam, &["-B", "-a", "-r", "chr1:11-15"]).is_empty());
}

#[test]
fn overlapping_deletions_penalize_mate_bases_and_resynchronize() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("deletions.sam");
    std::fs::write(
        &sam,
        format!(
            "{HEADER}{}",
            concat!(
                "pair\t99\tchr1\t1\t60\t8M\t=\t2\t9\tAAAAAAAA\tIIIIIIII\n",
                "pair\t147\tchr1\t2\t60\t2M2D4M\t=\t1\t-9\tAAAAAA\tIIIIII\n",
                "other\t99\tchr1\t11\t60\t4M1D3M\t=\t12\t9\tAAAAAAA\tIIIIIII\n",
                "other\t147\tchr1\t12\t60\t2M1D5M\t=\t11\t-9\tAAAAAAA\tIIIIIII\n",
            )
        ),
    )
    .unwrap();
    let adjusted = String::from_utf8(pileup(&sam, &["-Q0"])).unwrap();
    assert!(adjusted.contains("4\tN\t2\tA*\tA!\nchr1\t5\tN\t2\tA*\tA!\n"));
    assert!(
        adjusted.contains("14\tN\t2\tA-1N*\t!q\nchr1\t15\tN\t2\t*a\t!q\nchr1\t16\tN\t2\tAa\t!I\n")
    );
    let unadjusted = String::from_utf8(pileup(&sam, &["-Q0", "-x"])).unwrap();
    assert!(unadjusted.contains("4\tN\t2\tA*\tII\n"));
}

#[test]
fn buffered_output_keeps_depth_boundaries_and_partial_fasta_lines() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("depth.sam");
    let fasta = dir.path().join("wrapped.fa");
    std::fs::write(&fasta, ">chr1\nACGTACG\ntacgtac\nGTACGT").unwrap();
    let read = "r\t0\tchr1\t9\t60\t12M\t*\t0\t0\tACGTACGTACGT\tIIIIIIIIIIII\n";
    std::fs::write(
        &sam,
        format!(
            "{HEADER}{}late\t0\tchr1\t10\t60\t1M\t*\t0\t0\tC\tI\n",
            read.repeat(99)
        ),
    )
    .unwrap();
    let rows = String::from_utf8(pileup(&sam, &["-B", "-f", fasta.to_str().unwrap()])).unwrap();
    let columns: Vec<_> = rows
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(columns.len(), 12);
    assert_eq!(&columns[0][1..4], ["9", "a", "99"]);
    assert_eq!(&columns[1][1..4], ["10", "c", "100"]);
    assert_eq!(&columns[2][1..4], ["11", "g", "99"]);
    assert_eq!(&columns[11][1..4], ["20", "T", "99"]);
    assert_eq!(columns[11][4], ".$".repeat(99));
}

#[test]
fn a_mate_read_ahead_changes_the_quality_of_preceding_deletions() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("ahead.sam");
    let first = "pair\t99\tchr1\t1\t60\t2M3D3M\t=\t6\t8\tAAAAA\tIIIII\n";
    let mate = "pair\t147\tchr1\t6\t60\t3M\t=\t1\t-8\tAAA\tIII\n";
    std::fs::write(&sam, format!("{HEADER}{first}{mate}")).unwrap();
    let rows = String::from_utf8(pileup(&sam, &["-B", "-Q0"])).unwrap();
    assert!(rows.contains("3\tN\t1\t*\tq\nchr1\t4\tN\t1\t*\tq\nchr1\t5\tN\t1\t*\tq\n"));
    assert!(rows.contains("6\tN\t2\tA^]a\tq!\n"));

    // A different record can delay the lookahead until partway through the deletion.
    let middle = "other\t0\tchr1\t4\t60\t1M\t*\t0\t0\tT\tI\n";
    std::fs::write(&sam, format!("{HEADER}{first}{middle}{mate}")).unwrap();
    let rows = String::from_utf8(pileup(&sam, &["-B", "-Q0"])).unwrap();
    assert!(rows.contains("3\tN\t1\t*\tI\nchr1\t4\tN\t2\t*^]T$\tqI\n"));
}

#[test]
fn missing_sequence_in_an_overlap_keeps_the_other_mate_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("missing.sam");
    for (first, second, qualities) in [("*\t*", "AAA\tIII", "!I"), ("AAAAA\tIIIII", "*\t*", "I!")] {
        std::fs::write(
            &sam,
            format!(
                "{HEADER}pair\t99\tchr1\t1\t60\t2M3D3M\t=\t6\t8\t{first}\npair\t147\tchr1\t6\t60\t3M\t=\t1\t-8\t{second}\n"
            ),
        )
        .unwrap();
        // Preserve the native SEQ=* fallback even when the oracle rejects this input.
        let run = |flags: &[&str]| {
            checked(cli().args(["mpileup", "-B", "-Q0"]).args(flags).arg(&sam)).stdout
        };
        let rows = run(&[]);
        assert_eq!(rows, run(&["-x"]));
        assert_eq!(
            std::str::from_utf8(&rows)
                .unwrap()
                .lines()
                .last()
                .unwrap()
                .split('\t')
                .next_back(),
            Some(qualities)
        );
    }
}
