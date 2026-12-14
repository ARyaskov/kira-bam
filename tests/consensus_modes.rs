use std::path::Path;
use std::process::Command;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

fn checked(command: &mut Command) -> String {
    let out = command.output().unwrap();
    assert!(out.status.success(), "{command:?} {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn input(dir: &Path, len: usize, reads: &[(&str, &str, &str)]) -> std::path::PathBuf {
    let sam = dir.join("input.sam");
    let mut rows = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:{len}\n");
    for (i, (cigar, seq, qual)) in reads.iter().enumerate() {
        rows.push_str(&format!(
            "r{i}\t0\tr\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n"
        ));
    }
    std::fs::write(&sam, rows).unwrap();
    sam
}

fn call(path: &Path, args: &[&str]) -> String {
    checked(cli().arg("consensus").args(args).arg(path))
}

fn simple(path: &Path, args: &[&str], expected: &str) {
    if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = checked(
            Command::new(st)
                .args(["consensus", "-a", "-m", "simple"])
                .args(args)
                .arg(path),
        );
        assert_eq!(oracle, expected);
    }
}

#[test]
fn ties_are_order_independent_and_weighting_uses_phred_confidence() {
    let dir = tempfile::tempdir().unwrap();
    let mut reads = [("5M", "AAAAA", "IIIII"), ("5M", "CGATA", "55555")];
    for _ in 0..2 {
        let sam = input(dir.path(), 5, &reads);
        assert_eq!(call(&sam, &[]), ">r\nNNANA\n");
        let mixed = call(&sam, &["--mode", "iupac"]);
        assert_eq!(mixed, ">r\nMRAWA\n");
        simple(&sam, &["-A"], &mixed);
        assert_eq!(call(&sam, &["--mode", "quality-weighted"]), ">r\nAAAAA\n");
        // 0.9999 / (0.9999 + 0.99) is below 0.55, unlike weighting by raw Q.
        assert_eq!(
            call(
                &sam,
                &["--mode", "quality-weighted", "--call-fraction", "0.55"]
            ),
            ">r\nNNANA\n"
        );
        reads.reverse();
    }
    let sam = input(dir.path(), 1, &[("1M", "T", "*"), ("1M", "C", "I")]);
    assert_eq!(call(&sam, &["--mode", "quality-weighted"]), ">r\nC\n");
    assert_eq!(
        call(&sam, &["--mode", "quality-weighted", "-d", "2"]),
        ">r\nN\n"
    );
}

#[test]
fn indels_are_explicit_and_projection_preserves_reference_coordinates() {
    let dir = tempfile::tempdir().unwrap();
    let sam = input(dir.path(), 5, &[("2M1I1M1D1M", "ACTGA", "IIIII"); 2]);
    let projected = call(&sam, &["--mode", "reference-projected"]);
    assert_eq!(projected, ">r\nACGNA\n");
    let emitted = call(&sam, &["--indels"]);
    assert_eq!(emitted, ">r\nACTGA\n");
    simple(&sam, &[], &emitted);
    assert_eq!(
        call(&sam, &["--indels", "--line-width", "3"]),
        ">r\nACT\nGA\n"
    );
    for args in [
        &["--mode", "reference-projected", "--indels"][..],
        &["--call-fraction", "NaN"],
        &["--call-fraction", "0.49"],
    ] {
        let out = cli()
            .arg("consensus")
            .args(args)
            .arg(&sam)
            .output()
            .unwrap();
        assert!(!out.status.success() && out.stdout.is_empty());
    }
    let sam = input(
        dir.path(),
        3,
        &[("1M1D1M", "AT", "II"); 2]
            .into_iter()
            .chain([("3M", "ACT", "III")])
            .collect::<Vec<_>>(),
    );
    assert_eq!(call(&sam, &[]), ">r\nACT\n");
    assert_eq!(call(&sam, &["--mode", "reference-projected"]), ">r\nANT\n");
    assert_eq!(call(&sam, &["--indels"]), ">r\nAT\n");
}

#[test]
fn insertions_require_a_unique_supported_allele_and_usable_qualities() {
    let dir = tempfile::tempdir().unwrap();
    for (reads, expected) in [
        (vec![("1I2M1I", "GACT", "IIII")], "GACT"),
        (vec![("1M1I1M", "AGC", "III"), ("2M", "AC", "II")], "AC"),
        (
            vec![("1M1I1M", "AGC", "III"), ("1M1I1M", "ATC", "III")],
            "AC",
        ),
        (vec![("1M2I1M", "AGTC", "II!I")], "AC"),
        (vec![("1M2I1M", "AGTC", "IIII"); 2], "AGTC"),
    ] {
        let sam = input(dir.path(), 2, &reads);
        assert_eq!(call(&sam, &["--indels"]), format!(">r\n{expected}\n"));
    }
}

#[test]
fn explicit_reference_bases_require_a_matching_fasta() {
    let dir = tempfile::tempdir().unwrap();
    let sam = input(dir.path(), 4, &[("4M", "=T==", "IIII")]);
    let fasta = dir.path().join("r.fa");
    std::fs::write(&fasta, ">r\nacgt\n").unwrap();
    assert_eq!(
        checked(cli().args(["consensus", "-T"]).arg(&fasta).arg(&sam)),
        ">r\nATGT\n"
    );
    let missing = cli().arg("consensus").arg(&sam).output().unwrap();
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("--reference"));
    let wrong = dir.path().join("wrong.fa");
    std::fs::write(&wrong, ">r\nacg\n").unwrap();
    assert!(
        !cli()
            .args(["consensus", "-T"])
            .arg(&wrong)
            .arg(&sam)
            .output()
            .unwrap()
            .status
            .success()
    );
}

#[test]
fn adjacent_anchors_vote_once_for_the_same_insertion() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("anchors.sam");
    std::fs::write(
        &path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:2\n",
            "through\t0\tr\t1\t60\t1M1I1M\t*\t0\t0\tAGC\tIII\n",
            "start1\t0\tr\t2\t60\t1I1M\t*\t0\t0\tGC\tII\n",
            "start2\t0\tr\t2\t60\t1I1M\t*\t0\t0\tGC\tII\n",
        ),
    )
    .unwrap();
    assert_eq!(call(&path, &["--indels"]), ">r\nAGC\n");
    assert_eq!(call(&path, &["--indels", "-d", "3"]), ">r\nNGC\n");
}
