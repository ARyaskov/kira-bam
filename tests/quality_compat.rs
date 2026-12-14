use std::{path::Path, process::Command};

fn output(tool: &Path, args: &[&str], input: &Path) -> String {
    let result = Command::new(tool).args(args).arg(input).output().unwrap();
    assert!(result.status.success(), "{args:?} {result:?}");
    String::from_utf8(result.stdout).unwrap()
}

fn cli() -> &'static Path {
    Path::new(env!("CARGO_BIN_EXE_kira-bam"))
}

#[test]
fn reverse_flag_controls_sequence_and_qualities_even_when_unmapped() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("orientation.sam");
    let bam = dir.path().join("orientation.bam");
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:r\tLN:8\n",
            "a\t4\t*\t0\t0\t*\t*\t0\t0\tAGGA\t!*4J\n",
            "b\t20\t*\t0\t0\t*\t*\t0\t0\tAGGA\t!*4J\n",
            "c\t16\tr\t1\t20\t4M\t*\t0\t0\tAGGA\t!*4J\n",
            "d\t20\t*\t0\t0\t*\t*\t0\t0\tGAT\t*\n"
        ),
    )
    .unwrap();
    output(cli(), &["view", "-b", "-o", bam.to_str().unwrap()], &sam);
    for input in [&sam, &bam] {
        let fastq = output(cli(), &["fastq"], input);
        assert_eq!(
            fastq,
            "@a\nAGGA\n+\n!*4J\n@b\nTCCT\n+\nJ4*!\n@c\nTCCT\n+\nJ4*!\n@d\nATC\n+\nBBB\n"
        );
        let fasta = output(cli(), &["fastq", "--fasta"], input);
        assert_eq!(fasta, ">a\nAGGA\n>b\nTCCT\n>c\nTCCT\n>d\nATC\n");
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            assert_eq!(fastq, output(Path::new(&st), &["fastq"], input));
            assert_eq!(fasta, output(Path::new(&st), &["fasta"], input));
        }
    }
}

#[test]
fn unknown_quality_is_distinct_from_measured_zero() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("scores.sam");
    let bam = dir.path().join("scores.bam");
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:10\n",
            "missing\t0\tr\t1\t255\t2M\t*\t0\t0\tAC\t*\n",
            "zero\t0\tr\t2\t0\t1M\t*\t0\t0\tG\t!\n",
        ),
    )
    .unwrap();
    output(cli(), &["view", "-b", "-o", bam.to_str().unwrap()], &sam);
    for input in [&sam, &bam] {
        let select = ["coverage", "-H", "-q", "1", "-Q", "1"];
        let row = output(cli(), &select, input);
        assert_eq!(row, "r\t1\t10\t1\t2\t20.0000\t0.2000\t255.0000\t255.0000\n");
        let measured = [
            "coverage",
            "-H",
            "--quality-policy",
            "measured",
            "--columns",
            "meanmapq,meanbaseq,missingmapq,missingbaseq,numreads",
        ];
        assert_eq!(output(cli(), &measured, input), "0.0000\t0.0000\t1\t2\t2\n");
        assert_eq!(
            output(cli(), &[&measured[..], &["-q", "1"]].concat(), input),
            "NA\tNA\t1\t2\t1\n"
        );
        let depth = ["depth", "-q", "1", "-Q", "1"];
        let pile = ["mpileup", "-B", "-q", "1", "-Q", "1"];
        let d = output(cli(), &depth, input);
        let p = output(cli(), &pile, input);
        assert_eq!(d, "r\t1\t1\nr\t2\t1\n");
        assert_eq!(p, "r\t1\tN\t1\t^~A\t~\nr\t2\tN\t1\tC$\t~\n");
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            let st = Path::new(&st);
            let numbers = |line: &str| {
                line.trim()
                    .split('\t')
                    .skip(1)
                    .map(|f| f.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            };
            assert_eq!(numbers(&row), numbers(&output(st, &select, input)));
            assert_eq!(d, output(st, &depth, input));
            assert_eq!(p, output(st, &pile, input));
        }
    }
}

#[test]
fn missing_sequence_is_not_a_present_base_with_a_sentinel_quality() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("no-sequence.sam");
    std::fs::write(
        &input,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:10\n",
            "none\t0\tr\t1\t60\t2M\t*\t0\t0\t*\t*\n",
            "read\t0\tr\t3\t10\t2M\t*\t0\t0\tAC\tII\n",
        ),
    )
    .unwrap();
    assert_eq!(
        output(
            cli(),
            &[
                "coverage",
                "-Q",
                "13",
                "-H",
                "--columns",
                "covbases,meanbaseq,missingbaseq"
            ],
            &input
        ),
        "4\t40.0000\t2\n"
    );
    let depth = output(cli(), &["depth", "-q", "13", "--samtools-compat"], &input);
    assert_eq!(depth, "r\t1\t0\nr\t2\t0\nr\t3\t1\nr\t4\t1\n");
    let pile = output(cli(), &["mpileup", "-Q", "0"], &input);
    assert!(pile.starts_with("r\t1\tN\t1\t^]N\t!\nr\t2\tN\t1\tN$\t!\n"));
    if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let st = Path::new(&st);
        assert_eq!(depth, output(st, &["depth", "-q", "13"], &input));
        assert_eq!(pile, output(st, &["mpileup", "-Q", "0"], &input));
        let row = output(st, &["coverage", "-Q", "13", "-H"], &input);
        assert_eq!(row.trim_end().split('\t').nth(7), Some("40"));
    }
}
