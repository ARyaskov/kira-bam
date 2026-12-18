use std::ffi::OsStr;
use std::path::Path;
use std::process::{Command, Output};

const SAM: &str = concat!(
    "@HD\tVN:1.6\tSO:coordinate\n",
    "@SQ\tSN:chr1\tLN:32\n",
    "@SQ\tSN:chr2\tLN:24\n",
    "@RG\tID:rg\tSM:sample\tLB:library\n",
    "pair\t99\tchr1\t2\t60\t4M\t=\t12\t14\tCGTA\tABCD\tRG:Z:rg\tMD:Z:4\tNM:i:0\tMC:Z:4M\tMQ:i:50\tRX:Z:ATGC\tXJ:B:i,1,-2,300\n",
    "cross\t97\tchr1\t7\t45\t4M\tchr2\t5\t0\tGTAA\tIIII\tRG:Z:rg\tMD:Z:3C0\tNM:i:1\tMC:Z:4M\tNH:i:2\tXX:A:X\n",
    "missingq\t0\tchr1\t8\t40\t1M\t*\t0\t0\tT\t*\tRG:Z:rg\tMD:Z:1\tNM:i:0\n",
    "pair\t147\tchr1\t12\t50\t4M\t=\t2\t-14\tTACG\tEFGH\tRG:Z:rg\tMD:Z:4\tNM:i:0\tMC:Z:4M\tMQ:i:60\tRX:Z:ATGC\n",
    "cross\t145\tchr2\t5\t55\t4M\tchr1\t7\t0\tTGCA\tJJJJ\tRG:Z:rg\tMD:Z:4\tNM:i:0\tMC:Z:4M\tXF:f:1.5\n",
    "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tGCAT\t*\tRG:Z:rg\tRX:Z:ACGT\n",
);

fn kira() -> &'static OsStr {
    OsStr::new(env!("CARGO_BIN_EXE_kira-bam"))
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

fn encode(program: &OsStr, fasta: &Path, input: &Path, output: &Path, extra: &[&str]) {
    checked(
        Command::new(program)
            .args(["view", "-C", "-T"])
            .arg(fasta)
            .args(extra)
            .arg("-o")
            .arg(output)
            .arg(input),
    );
}

fn decode(program: &OsStr, fasta: &Path, input: &Path) -> Vec<Vec<String>> {
    alignments(&decode_text(program, fasta, input, &[]))
}

fn decode_text(program: &OsStr, fasta: &Path, input: &Path, extra: &[&str]) -> String {
    let output = checked(
        Command::new(program)
            .arg("view")
            .args(extra)
            .arg("-T")
            .arg(fasta)
            .arg(input),
    );
    String::from_utf8(output.stdout).unwrap()
}

fn unmapped_mapq(sam: &str) -> &str {
    sam.lines()
        .find(|line| line.starts_with("unmapped\t"))
        .and_then(|line| line.split('\t').nth(4))
        .expect("expected the unmapped read")
}

fn alignments(sam: &str) -> Vec<Vec<String>> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let mut fields: Vec<_> = line.split('\t').map(str::to_owned).collect();
            assert!(fields.len() >= 11, "{line}");
            let mut tags = fields.split_off(11);
            tags.sort_unstable();
            fields.extend(tags);
            fields
        })
        .collect()
}

#[test]
fn cram_roundtrip_preserves_pairs_flags_auxiliary_types_and_sequences() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let input = dir.path().join("reads.sam");
    let kira_cram = dir.path().join("kira.cram");
    std::fs::write(
        &fasta,
        format!(">chr1\n{}\n>chr2\n{}\n", "ACGT".repeat(8), "TGCA".repeat(6)),
    )
    .unwrap();
    std::fs::write(&input, SAM).unwrap();
    checked(Command::new(kira()).arg("faidx").arg(&fasta));
    let expected = alignments(SAM);
    encode(kira(), &fasta, &input, &kira_cram, &[]);
    assert_eq!(
        decode(kira(), &fasta, &kira_cram),
        expected,
        "kira writer to kira reader"
    );

    if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let samtools_cram = dir.path().join("samtools.cram");
        // samtools normally strips derivable MD/NM when encoding. Store the
        // original tags explicitly to check that both readers preserve them.
        encode(
            &samtools,
            &fasta,
            &input,
            &samtools_cram,
            &[
                "--output-fmt-option",
                "store_md=1",
                "--output-fmt-option",
                "store_nm=1",
            ],
        );
        assert_eq!(
            decode(&samtools, &fasta, &kira_cram),
            expected,
            "kira writer to samtools reader"
        );
        assert_eq!(
            decode(kira(), &fasta, &samtools_cram),
            expected,
            "samtools writer to kira reader"
        );
        assert_eq!(
            decode(&samtools, &fasta, &samtools_cram),
            expected,
            "samtools writer to samtools reader"
        );

        // Compare what is physically stored even when MD/NM were elided and
        // samtools would normally reconstruct the tags during decoding.
        let default_cram = dir.path().join("samtools-default.cram");
        encode(&samtools, &fasta, &input, &default_cram, &[]);
        let native = decode_text(kira(), &fasta, &default_cram, &[]);
        let oracle = decode_text(
            &samtools,
            &fasta,
            &default_cram,
            &["--input-fmt-option", "decode_md=0"],
        );
        assert_eq!(unmapped_mapq(&native), "0");
        assert_eq!(unmapped_mapq(&oracle), "0");
        assert!(
            !oracle.contains("MD:Z:") && !oracle.contains("NM:i:"),
            "{oracle}"
        );
        assert_eq!(alignments(&native), alignments(&oracle));
    }
}

#[test]
fn missing_sequence_in_interval_bam_is_a_record_error_for_cram() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let input = dir.path().join("interval.sam");
    let bam = dir.path().join("interval.bam");
    let cram = dir.path().join("interval.cram");
    std::fs::write(&fasta, ">chr1\nACGTACGT\n").unwrap();
    std::fs::write(
        &input,
        "@SQ\tSN:chr1\tLN:8\nlocus\t0\tchr1\t1\t42\t5M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    checked(Command::new(kira()).arg("faidx").arg(&fasta));
    checked(
        Command::new(kira())
            .args(["view", "-b", "-o"])
            .arg(&bam)
            .arg(&input),
    );
    let result = Command::new(kira())
        .args(["view", "-C", "-T"])
        .arg(&fasta)
        .arg("-o")
        .arg(cram)
        .arg(bam)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success());
    assert!(stderr.contains("CRAM output requires SEQ"), "{stderr}");
    assert!(!stderr.contains("library assertion"), "{stderr}");
}
