use kira_bam::cli::QuickcheckArgs;
use kira_bam::quickcheck::{CheckFailures, run};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

const MAPPED: &str = concat!(
    "@HD\tVN:1.6\tSO:coordinate\n",
    "@SQ\tSN:chr1\tLN:8\n",
    "read\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
);
const UNMAPPED: &str = "read\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";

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

fn assert_status(options: &[&str], files: &[&Path], expected: i32) -> Output {
    let actual = cli()
        .arg("quickcheck")
        .args(options)
        .args(files)
        .output()
        .unwrap();
    assert_eq!(
        actual.status.code(),
        Some(expected),
        "{files:?}: {actual:?}"
    );
    if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = Command::new(samtools)
            .arg("quickcheck")
            .args(options)
            .args(files)
            .output()
            .unwrap();
        assert_eq!(
            actual.status.code(),
            oracle.status.code(),
            "{files:?}: {oracle:?}"
        );
        assert_eq!(actual.stdout, oracle.stdout, "{files:?}");
    }
    actual
}

#[test]
fn quickcheck_returns_file_errors_to_library_callers() {
    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("missing.bam");
    let err = run(QuickcheckArgs {
        inputs: vec![missing.clone()],
        verbose: false,
        unrecognized_ok: false,
    })
    .unwrap_err();
    let failures = err.downcast_ref::<CheckFailures>().unwrap();
    assert_eq!(failures.files[0].0, missing);
    assert_eq!(failures.exit_code(), 2);

    let output = Command::new(env!("CARGO_BIN_EXE_kira-bam"))
        .args(["quickcheck", "-v"])
        .arg(&missing)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing.bam"));
}

#[test]
fn quickcheck_validates_header_and_expected_formats_without_scanning_records() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("reads.sam");
    let bad_header = dir.path().join("bad-header.sam");
    let gzip = dir.path().join("reads.sam.gz");
    let bgzf = dir.path().join("reads.sam.bgz");
    let header_only = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:8\n";
    std::fs::write(&sam, format!("{header_only}invalid interior record\n")).unwrap();
    std::fs::write(&bad_header, "@SQ\tSN:chr1\tLN:invalid\n").unwrap();
    let mut writer = flate2::write::GzEncoder::new(
        std::fs::File::create(&gzip).unwrap(),
        flate2::Compression::fast(),
    );
    writer.write_all(MAPPED.as_bytes()).unwrap();
    writer.finish().unwrap();
    let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&bgzf).unwrap());
    writer.write_all(MAPPED.as_bytes()).unwrap();
    writer.finish().unwrap();
    assert_status(&[], &[&sam], 0);
    assert_status(&[], &[&gzip], 0);
    assert_status(&[], &[&bgzf], 0);
    assert_status(&["-u"], &[&bad_header], 8);
}

#[test]
fn quickcheck_unmapped_accepts_targetless_reads_and_rejects_unknown_formats() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("unmapped.sam");
    let bam = dir.path().join("unmapped.bam");
    let invalid = dir.path().join("invalid");
    let empty = dir.path().join("empty");
    let fastq = dir.path().join("reads.fq");
    let fasta = dir.path().join("reads.fa");
    std::fs::write(&sam, UNMAPPED).unwrap();
    std::fs::write(&invalid, "ordinary text without an alignment header\n").unwrap();
    std::fs::write(&empty, "").unwrap();
    std::fs::write(&fastq, "@read\nACGT\n+\nIIII\n").unwrap();
    std::fs::write(&fasta, ">read\nACGT\n").unwrap();
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    for targetless in [&sam, &bam, &fastq, &fasta] {
        assert_status(&[], &[targetless], 8);
        assert_status(&["-u"], &[targetless], 0);
    }
    let mut bytes = std::fs::read(&bam).unwrap();
    bytes.pop();
    std::fs::write(&bam, bytes).unwrap();
    assert_status(&[], &[&bam], 8 | 16);
    assert_status(&["-u"], &[&bam], 16);
    assert_status(&["-u"], &[&invalid, &empty], 4);
}

#[test]
fn quickcheck_detects_missing_binary_eof_and_combines_status_bits() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("reads.sam");
    let bam = dir.path().join("reads.bam");
    let cram = dir.path().join("reads.cram");
    let fasta = dir.path().join("reference.fa");
    let missing = dir.path().join("missing.bam");
    let unknown = dir.path().join("not-sequence");
    std::fs::write(&sam, MAPPED).unwrap();
    std::fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
    std::fs::write(&unknown, "this input has no alignment data").unwrap();
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    checked(cli().arg("faidx").arg(&fasta));
    checked(
        cli()
            .args(["view", "-C", "-T"])
            .arg(&fasta)
            .arg("-o")
            .arg(&cram)
            .arg(&sam),
    );
    assert_status(&[], &[&bam, &cram], 0);

    for path in [&bam, &cram] {
        let mut bytes = std::fs::read(path).unwrap();
        bytes.pop();
        std::fs::write(path, &bytes).unwrap();
    }
    assert_status(&["-u"], &[&bam, &cram], 16);
    let failure = assert_status(&["-qv"], &[&missing, &unknown, &bam, &cram], 2 | 4 | 16);
    assert!(failure.stderr.is_empty());
    assert_eq!(String::from_utf8_lossy(&failure.stdout).lines().count(), 4);
}

#[test]
fn quickcheck_checks_cram_21_eof_and_allows_cram_20_without_it() {
    let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") else {
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("reads.sam");
    let fasta = dir.path().join("reference.fa");
    std::fs::write(&sam, MAPPED).unwrap();
    std::fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
    checked(Command::new(&samtools).arg("faidx").arg(&fasta));
    for version in ["2.0", "2.1"] {
        let cram = dir.path().join(format!("legacy-{version}.cram"));
        checked(
            Command::new(&samtools)
                .args(["view", "-C", "-T"])
                .arg(&fasta)
                .arg("--output-fmt-option")
                .arg(format!("version={version}"))
                .arg("-o")
                .arg(&cram)
                .arg(&sam),
        );
        assert_status(&[], &[&cram], 0);
        if version == "2.1" {
            let mut bytes = std::fs::read(&cram).unwrap();
            bytes.truncate(bytes.len() - 30);
            std::fs::write(&cram, bytes).unwrap();
            assert_status(&[], &[&cram], 16);
        }
    }
}
