use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const ACGT: &str = "f1f8f4bf413b16ad135722aa4591043e";
const TGCA: &str = "5c15f97a88433c48f8bf76745d9da437";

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

fn rejected(command: &mut Command, message: &str) {
    let output = command.output().unwrap();
    assert!(!output.status.success(), "{command:?} succeeded");
    assert!(output.stdout.is_empty(), "{command:?} wrote partial stdout");
    let diagnostics = String::from_utf8_lossy(&output.stderr);
    assert!(diagnostics.contains(message), "{command:?}: {diagnostics}");
}

fn build_bam(dir: &Path, name: &str, checksum: Option<&str>) -> PathBuf {
    let sam = dir.join(format!("{name}.sam"));
    let bam = dir.join(format!("{name}.bam"));
    let m5 = checksum.map_or_else(String::new, |checksum| format!("\tM5:{checksum}"));
    std::fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4{m5}\n{name}\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        ),
    )
    .unwrap();
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    bam
}

#[test]
fn combined_inputs_reject_conflicting_claims_even_if_the_first_has_no_m5() {
    let dir = tempfile::tempdir().unwrap();
    let unknown = build_bam(dir.path(), "unknown", None);
    let first = build_bam(dir.path(), "known", Some(ACGT));
    let different = build_bam(dir.path(), "different", Some(TGCA));
    let fasta = dir.path().join("reference.fa");
    std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();

    for subcommand in ["merge", "cat", "mpileup"] {
        let output = dir.path().join("combined");
        rejected(
            cli()
                .args([subcommand, "-o"])
                .arg(&output)
                .args([&unknown, &first, &different]),
            "conflicting M5 checksums",
        );
        assert!(!output.exists(), "{subcommand} published an output file");
    }
    rejected(
        cli()
            .args(["mpileup", "--baq", "-f"])
            .arg(&fasta)
            .args([&unknown, &first, &different]),
        "conflicting M5 checksums",
    );
}

#[test]
fn combined_inputs_accept_case_insensitive_m5_and_warn_when_it_is_missing() {
    let dir = tempfile::tempdir().unwrap();
    let first = build_bam(dir.path(), "known", Some(ACGT));
    let same = build_bam(dir.path(), "same", Some(&ACGT.to_ascii_uppercase()));
    let unknown = build_bam(dir.path(), "unknown", None);
    let fasta = dir.path().join("reference.fa");
    std::fs::write(&fasta, ">chr1 description\nac\ngt\n").unwrap();

    for subcommand in ["merge", "cat"] {
        let output = dir.path().join(format!("{subcommand}-verified.bam"));
        let combined = checked(
            cli()
                .args([subcommand, "-T"])
                .arg(&fasta)
                .arg("-o")
                .arg(&output)
                .args([&first, &same]),
        );
        assert!(!String::from_utf8_lossy(&combined.stderr).contains("unverified"));
        let view = checked(cli().args(["view", "-h"]).arg(&output));
        let decoded = String::from_utf8(view.stdout).unwrap();
        assert!(decoded.contains(ACGT), "{decoded}");
        assert_eq!(
            decoded
                .lines()
                .filter(|line| !line.starts_with('@'))
                .count(),
            2
        );

        let output = dir.path().join(format!("{subcommand}-unverified.bam"));
        let combined = checked(
            cli()
                .args([subcommand, "-o"])
                .arg(&output)
                .args([&first, &unknown]),
        );
        assert!(String::from_utf8_lossy(&combined.stderr).contains("sequence identity unverified"));
        let view = checked(cli().args(["view", "-H"]).arg(&output));
        assert!(!String::from_utf8_lossy(&view.stdout).contains("M5:"));
    }
    let pileup = checked(
        cli()
            .args(["mpileup", "-B", "-f"])
            .arg(&fasta)
            .args([&first, &same]),
    );
    let pileup = String::from_utf8(pileup.stdout).unwrap();
    assert_eq!(pileup.lines().count(), 4);
    let first_row: Vec<_> = pileup.lines().next().unwrap().split('\t').collect();
    assert_eq!(
        (&first_row[..3], first_row[3], first_row[6]),
        (&["chr1", "1", "a"][..], "1", "1")
    );
}

#[test]
fn reference_consumers_reject_missing_sequences_wrong_lengths_and_wrong_bases() {
    let dir = tempfile::tempdir().unwrap();
    let input = build_bam(dir.path(), "known", Some(ACGT));
    for (name, sequence, error) in [
        ("missing", ">chrX\nACGT\n", "missing from reference FASTA"),
        ("length", ">chr1\nACG\n", "differs from FASTA length"),
        ("checksum", ">chr1\nTGCA\n", "differs from FASTA checksum"),
    ] {
        let fasta = dir.path().join(format!("{name}.fa"));
        std::fs::write(&fasta, sequence).unwrap();
        rejected(cli().arg("calmd").args([&input, &fasta]), error);
        rejected(
            cli().args(["mpileup", "-B", "-f"]).args([&fasta, &input]),
            error,
        );
        rejected(
            cli()
                .args(["mpileup", "--baq", "-f"])
                .args([&fasta, &input]),
            error,
        );
        for subcommand in ["merge", "cat"] {
            let output = dir.path().join(format!("{name}-{subcommand}.bam"));
            rejected(
                cli()
                    .args([subcommand, "-T"])
                    .arg(&fasta)
                    .arg("-o")
                    .arg(&output)
                    .arg(&input),
                error,
            );
            assert!(!output.exists());
        }
    }
}

fn calmd_tags(output: Output) -> BTreeMap<String, Vec<String>> {
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().unwrap().to_owned();
            let mut tags: Vec<_> = fields
                .skip(10)
                .filter(|field| {
                    field.starts_with("MD:") || field.starts_with("NM:") || field.starts_with("NH:")
                })
                .map(str::to_owned)
                .collect();
            tags.sort();
            (name, tags)
        })
        .collect()
}

#[test]
fn calmd_counts_ambiguity_and_explicit_matches_with_a_samtools_profile() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let sam = dir.path().join("reads.sam");
    std::fs::write(&fasta, ">chr1\nAnRNRGCT\n").unwrap();
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:8\tM5:85f237c9fe5ee6d36092e8a2c8737796\n",
            "ambiguous\t0\tchr1\t1\t60\t8M\t*\t0\t0\tANR=AGCT\t*\tNH:i:2\n",
            "indels\t0\tchr1\t1\t60\t2M1I1M1D1N2M\t*\t0\t0\t=NT=GC\tIIIIII\n",
        ),
    )
    .unwrap();

    let strict = calmd_tags(checked(cli().arg("calmd").args([&sam, &fasta])));
    assert_eq!(strict["ambiguous"], ["MD:Z:1N0R1R3", "NH:i:2", "NM:i:3"]);
    assert_eq!(strict["indels"], ["MD:Z:1N1^N2", "NM:i:3"]);

    let compat = calmd_tags(checked(
        cli()
            .args(["calmd", "--samtools-compat"])
            .args([&sam, &fasta]),
    ));
    assert_eq!(compat["ambiguous"], ["MD:Z:1N2R3", "NH:i:2", "NM:i:2"]);
    assert_eq!(compat["indels"], strict["indels"]);
    if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = calmd_tags(checked(
            Command::new(samtools).arg("calmd").args([&sam, &fasta]),
        ));
        assert_eq!(compat, oracle);
        assert_eq!(strict["indels"], oracle["indels"]);
    }
}

#[test]
fn dict_uses_the_sam_m5_normalization_and_pads_long_digests() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let long = "acgt".repeat(20);
    std::fs::write(
        &fasta,
        format!(">short\nACGT ACGT ACGT\nacgt acgt acgt\n... 12345 !!!\n>long\n{long}\n"),
    )
    .unwrap();
    let output = checked(cli().args([OsStr::new("dict"), fasta.as_os_str()]));
    let actual = String::from_utf8(output.stdout).unwrap();
    assert!(
        actual.contains("SN:short\tLN:35\tM5:dfabdbb36e239a6da88957841f32b8e4"),
        "{actual}"
    );
    assert!(
        actual.contains("SN:long\tLN:80\tM5:ad01ff07883bde3965f91f71e009c5b0"),
        "{actual}"
    );
}

#[test]
fn validation_covers_cram_both_ways_and_indexed_viewer() {
    let dir = tempfile::tempdir().unwrap();
    let input = build_bam(dir.path(), "input", Some(ACGT));
    let good = dir.path().join("good.fa");
    let wrong = dir.path().join("wrong.fa");
    let cram = dir.path().join("output.cram");
    std::fs::write(&good, ">chr1\nACGT\n").unwrap();
    std::fs::write(&wrong, ">chr1\nTGCA\n").unwrap();
    let mismatch = "differs from FASTA checksum";
    rejected(
        cli()
            .args(["view", "-C", "-T"])
            .arg(&wrong)
            .arg("-o")
            .arg(&cram)
            .arg(&input),
        mismatch,
    );
    assert!(!cram.exists());
    checked(
        cli()
            .args(["view", "-C", "-T"])
            .arg(&good)
            .arg("-o")
            .arg(&cram)
            .arg(&input),
    );
    rejected(cli().args(["view", "-T"]).arg(&wrong).arg(&cram), mismatch);
    let decoded = checked(cli().args(["view", "-T"]).arg(&good).arg(&cram));
    assert!(String::from_utf8_lossy(&decoded.stdout).contains("ACGT"));
    checked(cli().arg("index").arg(&input));
    rejected(
        cli().args(["tview", "-p", "chr1:1"]).args([&input, &wrong]),
        mismatch,
    );
    let viewer = checked(
        cli()
            .args(["tview", "--no-color", "-p", "chr1:1"])
            .args([&input, &good]),
    );
    assert!(String::from_utf8_lossy(&viewer.stdout).contains("ACGT"));
    if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = checked(
            Command::new(samtools)
                .args(["view", "-T"])
                .arg(&good)
                .arg(&cram),
        );
        assert_eq!(
            oracle.stdout.split(|b| *b == b'\t').nth(9),
            Some(b"ACGT".as_slice())
        );
    }
}

#[test]
fn reheader_rejects_reference_changes_even_on_positional_rename() {
    let dir = tempfile::tempdir().unwrap();
    let input = build_bam(dir.path(), "input", Some(ACGT));
    let header = dir.path().join("replace.sam");
    let output = dir.path().join("output.bam");
    for (length, checksum, diagnostic) in [
        (4, TGCA, "conflicting M5"),
        (5, ACGT, "conflicting lengths"),
    ] {
        std::fs::write(
            &header,
            format!("@SQ\tSN:renamed\tLN:{length}\tM5:{checksum}\n"),
        )
        .unwrap();
        rejected(
            cli()
                .args(["reheader", "-o"])
                .args([&output, &header, &input]),
            diagnostic,
        );
        assert!(!output.exists());
    }
}

#[test]
fn calmd_checks_the_full_bam_alphabet_against_every_reference_code() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("codes.fa");
    let sam = dir.path().join("codes.sam");
    let bases = "ACMGRSVTWYHKDBN";
    std::fs::write(&fasta, format!(">codes\n{bases}\n")).unwrap();
    let mut source = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:codes\tLN:{}\n",
        bases.len()
    );
    let mut expected = BTreeMap::new();
    for (index, reference) in bases.chars().enumerate() {
        for query in "=ACMGRSVTWYHKDBN".chars() {
            let name = format!("r{reference}_q{query}");
            source.push_str(&format!(
                "{name}\t0\tcodes\t{}\t60\t1M\t*\t0\t0\t{query}\tI\n",
                index + 1
            ));
            let tags = if query == '=' || (reference == query && "ACGT".contains(query)) {
                vec!["MD:Z:1".to_owned(), "NM:i:0".to_owned()]
            } else {
                vec![format!("MD:Z:0{reference}0"), "NM:i:1".to_owned()]
            };
            expected.insert(name, tags);
        }
    }
    std::fs::write(&sam, source).unwrap();
    let bam = dir.path().join("codes.bam");
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    for input in [&sam, &bam] {
        assert_eq!(
            calmd_tags(checked(cli().arg("calmd").args([input, &fasta]))),
            expected
        );
    }
    if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = calmd_tags(checked(Command::new(st).arg("calmd").args([&bam, &fasta])));
        assert_eq!(oracle.len(), 240);
        let actual = calmd_tags(checked(
            cli()
                .args(["calmd", "--samtools-compat"])
                .args([&bam, &fasta]),
        ));
        assert_eq!(actual, oracle);
    }
}

#[test]
fn calmd_equals_changes_only_aligned_matches_in_sam_and_bam() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let sam = dir.path().join("input.sam");
    let bam = dir.path().join("input.bam");
    let encoded = dir.path().join("equals.bam");
    std::fs::write(&fasta, ">r\nACGTNRYACGT\n").unwrap();
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:11\n",
            "a\t0\tr\t1\t60\t1S2M1I1M1D3M1N1M1S\t*\t0\t0\tGACAGNRCCC\tIIIIIIIIII\n",
            "b\t16\tr\t1\t30\t1=1X1M\t*\t0\t0\tATG\t!5I\n",
            "c\t0\tr\t5\t30\t2M\t*\t0\t0\t=R\t*\n",
            "d\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tHI\n"
        ),
    )
    .unwrap();
    checked(cli().arg("faidx").arg(&fasta));
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    let records = |out: Output| {
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| {
                let mut fields: Vec<_> = line.split('\t').collect();
                fields[11..].sort_unstable();
                fields.join("\t")
            })
            .collect::<Vec<_>>()
    };
    let strict = records(checked(cli().args(["calmd", "-e"]).args([&bam, &fasta])));
    assert_eq!(strict.len(), 4);
    assert!(strict[0].ends_with("\tG==A=NRC=C\tIIIIIIIIII\tMD:Z:3^T0N0R0Y1\tNM:i:5"));
    assert!(strict[2].ends_with("\t=R\t*\tMD:Z:1R0\tNM:i:1"));
    for input in [&sam, &bam] {
        let actual = records(checked(
            cli()
                .args(["calmd", "--samtools-compat", "-e", "-@", "3"])
                .args([input, &fasta]),
        ));
        assert_eq!(actual.len(), 4);
        assert!(actual[0].ends_with("\tG==A=N=C=C\tIIIIIIIIII\tMD:Z:3^T0N1Y1\tNM:i:4"));
        assert!(actual[1].ends_with("\t=T=\t!5I\tMD:Z:1C1\tNM:i:1"));
        assert!(actual[2].ends_with("\t==\t*\tMD:Z:2\tNM:i:0"));
        assert!(actual[3].ends_with("\tAC\tHI"));
        checked(
            cli()
                .args([
                    "calmd",
                    "--samtools-compat",
                    "--use-equals",
                    "-b",
                    "-@",
                    "3",
                    "-o",
                ])
                .args([&encoded, input, &fasta]),
        );
        assert_eq!(records(checked(cli().arg("view").arg(&encoded))), actual);
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            let oracle = records(checked(
                Command::new(&st)
                    .args(["calmd", "-e"])
                    .args([input, &fasta]),
            ));
            assert_eq!(actual, oracle);
            assert_eq!(
                records(checked(Command::new(&st).arg("view").arg(&encoded))),
                oracle
            );
        }
    }
    rejected(
        cli().args(["calmd", "--extended-baq"]).args([&sam, &fasta]),
        "--extended-baq",
    );
}

#[test]
fn mpileup_preserves_masking_in_ref_but_uses_strand_case_for_deletions() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("mask.sam");
    let fasta = dir.path().join("mask.fa");
    std::fs::write(&fasta, ">chr1\r\nac\r\ngT\r\n").unwrap();
    std::fs::write(
        &sam,
        format!("@SQ\tSN:chr1\tLN:4\tM5:{ACGT}\nr\t0\tchr1\t2\t60\t1M1D1M\t*\t0\t0\tCT\tII\n"),
    )
    .unwrap();
    for flags in [&["-B"][..], &["-Q0"][..]] {
        let args = |cmd: &mut Command| {
            checked(
                cmd.arg("mpileup")
                    .args(flags)
                    .args(["-a", "-f"])
                    .args([&fasta, &sam]),
            )
        };
        let actual = args(&mut cli());
        let text = std::str::from_utf8(&actual.stdout).unwrap();
        assert!(
            text.starts_with("chr1\t1\ta\t0\t*\t*\nchr1\t2\tc\t1\t^].-1G\t"),
            "{text}"
        );
        assert!(text.contains("chr1\t3\tg\t1\t*\t"), "{text}");
        assert!(text.contains("chr1\t4\tT\t1\t.$\t"), "{text}");
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            assert_eq!(actual.stdout, args(&mut Command::new(st)).stdout);
        }
    }
}

#[cfg(feature = "kref")]
#[test]
fn cram_uses_kref_as_direct_reference_for_encoding_and_decoding() {
    use kira_reference::{BuildOptions, ReferenceBuilder};

    let dir = tempfile::tempdir().unwrap();
    let input = build_bam(dir.path(), "input", Some(ACGT));
    let good = dir.path().join("good.kref");
    let wrong = dir.path().join("wrong.kref");
    let fasta = dir.path().join("good.fa");
    let cram = dir.path().join("output.cram");
    for (path, data) in [
        (&good, &b">chr1\nACGT\n"[..]),
        (&wrong, &b">chr1\nTGCA\n"[..]),
    ] {
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder.add_fasta(data).unwrap();
        builder.finish(path).unwrap();
    }
    std::fs::write(&fasta, b">chr1\nACGT\n").unwrap();
    rejected(
        cli()
            .args(["view", "-C", "-T"])
            .arg(&wrong)
            .arg("-o")
            .arg(&cram)
            .arg(&input),
        "differs from FASTA checksum",
    );
    checked(
        cli()
            .args(["view", "-C", "-T"])
            .arg(&good)
            .arg("-o")
            .arg(&cram)
            .arg(&input),
    );
    let kref_output = checked(cli().args(["view", "-T"]).arg(&good).arg(&cram));
    let fasta_output = checked(cli().args(["view", "-T"]).arg(&fasta).arg(&cram));
    assert_eq!(kref_output.stdout, fasta_output.stdout);
    assert!(
        String::from_utf8(kref_output.stdout)
            .unwrap()
            .contains("ACGT")
    );
    rejected(
        cli().args(["view", "-T"]).arg(&wrong).arg(&cram),
        "differs from FASTA checksum",
    );
}
