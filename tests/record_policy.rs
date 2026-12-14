use std::process::Command;

use kira_bam::io::{
    BamReader, BamWriter, RecordEncodeError, RecordPolicy, RecordWriter, try_encode_records_into,
};
use kira_bam::types::OutputFormat;
use noodles_sam::{Header, alignment::RecordBuf};

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

#[test]
fn strict_batch_returns_an_identifiable_error_instead_of_partial_bytes() {
    let header = Header::default();
    let good = RecordBuf::builder().set_name("control").build();
    let bad = RecordBuf::builder().set_name("x".repeat(255)).build();
    let err = try_encode_records_into(&header, &[good.clone(), bad.clone()]).unwrap_err();
    assert_eq!(err.name.unwrap(), vec![b'x'; 255]);
    assert!(
        !try_encode_records_into(&header, &[good])
            .unwrap()
            .is_empty()
    );
    let mut writer =
        BamWriter::from_writer(Box::new(Vec::new()), header, OutputFormat::Bam).unwrap();
    let err = writer.write_record_buf(&bad).unwrap_err();
    assert!(err.is::<RecordEncodeError>());
}

#[test]
fn recovery_never_suppresses_output_stream_errors() {
    struct FailedOutput;
    impl std::io::Write for FailedOutput {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "stream rejected data",
            ))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut writer =
        BamWriter::from_writer(Box::new(FailedOutput), Header::default(), OutputFormat::Sam)
            .unwrap();
    let mut records = RecordWriter::new(RecordPolicy::SkipInvalid);
    let record = RecordBuf::builder().set_name("control").build();
    records.write(&mut writer, &record).unwrap();
    assert_eq!(records.counts().rejected, 0);
    assert!(format!("{:#}", writer.finish().unwrap_err()).contains("stream rejected data"));
}

#[test]
fn cli_rejects_bad_names_by_default_and_accounts_for_each_record_in_recovery() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.sam");
    let output = dir.path().join("out.bam");
    let valid = |name: &str| format!("{name}\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n");
    let mut sam = String::from("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:40\n");
    sam.push_str(&valid("a"));
    // The SAM reader accepts a long name. BAM stores the length, including NUL, in a byte.
    sam.push_str(&valid(&"b".repeat(255)));
    sam.push_str(&valid("c"));
    std::fs::write(&input, &sam).unwrap();

    for (tool, flags, positional) in [
        ("view", &["-b"][..], false),
        ("sort", &["-@", "2"][..], false),
        ("fixmate", &[][..], true),
        ("collate", &[][..], true),
        ("addreplacerg", &["-r", "ID:one"][..], false),
    ] {
        let run = |skip: bool| {
            let mut cmd = cli();
            cmd.arg(tool).args(flags);
            if skip {
                cmd.arg("--skip-invalid");
            }
            if positional {
                cmd.arg(&input).arg(&output);
            } else {
                cmd.arg("-o").arg(&output).arg(&input);
            }
            cmd.output().unwrap()
        };
        std::fs::write(&output, b"original").unwrap();
        let failed = run(false);
        assert!(!failed.status.success(), "{tool}: {failed:?}");
        assert!(
            String::from_utf8_lossy(&failed.stderr).contains("cannot encode record"),
            "{tool}: {failed:?}"
        );
        assert_eq!(std::fs::read(&output).unwrap(), b"original");
        let result = run(true);
        assert!(result.status.success(), "{tool}: {result:?}");
        let stats =
            format!(r#"{{"command":"{tool}","read":3,"written":2,"rejected":1,"filtered":0}}"#);
        assert!(
            String::from_utf8_lossy(&result.stderr)
                .lines()
                .any(|s| s == stats),
            "{tool}: {result:?}"
        );
        let mut reader = BamReader::open(&output).unwrap();
        let mut names = Vec::new();
        let mut r = RecordBuf::default();
        while reader.read_record_buf(&mut r).unwrap() {
            names.push(r.name().unwrap().to_string());
        }
        names.sort();
        assert_eq!(names, ["a", "c"]);
        if let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            let decoded = Command::new(samtools)
                .arg("view")
                .arg(&output)
                .output()
                .unwrap();
            assert!(decoded.status.success(), "{decoded:?}");
            let text = String::from_utf8(decoded.stdout).unwrap();
            let mut names: Vec<_> = text
                .lines()
                .map(|line| line.split_once('\t').unwrap().0)
                .collect();
            names.sort();
            assert_eq!(names, ["a", "c"]);
        }
    }
}

#[test]
fn recovery_is_consistent_across_sort_spills_and_filters() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("mixed.sam");
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20000\n");
    for i in 1..=8000 {
        let name = if i == 6000 {
            "b".repeat(255)
        } else {
            format!("r{i}")
        };
        sam.push_str(&format!("{name}\t0\tchr1\t{i}\t60\t1M\t*\t0\t0\tA\tI\n"));
    }
    sam.push_str("filtered\t4\t*\t0\t0\t*\t*\t0\t0\tT\tI\n");
    std::fs::write(&input, sam).unwrap();
    let output = dir.path().join("sorted.bam");
    let failed = cli()
        .args(["sort", "-m", "1M", "-o"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!failed.status.success());
    assert!(!output.exists());
    for budget in ["1M", "64M"] {
        let result = cli()
            .args(["sort", "--skip-invalid", "-F", "4", "-m", budget, "-o"])
            .arg(&output)
            .arg(&input)
            .output()
            .unwrap();
        assert!(result.status.success(), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr)
                .contains(r#""read":8001,"written":7999,"rejected":1,"filtered":1"#)
        );
        let mut reader = BamReader::open(&output).unwrap();
        let mut r = RecordBuf::default();
        for i in (1..=8000).filter(|&i| i != 6000) {
            assert!(reader.read_record_buf(&mut r).unwrap());
            assert_eq!(r.name().unwrap().to_string(), format!("r{i}"));
        }
        assert!(!reader.read_record_buf(&mut r).unwrap());
    }
}

#[test]
fn strict_stream_error_is_not_a_record_rejection() {
    struct InvalidSink;
    impl std::io::Write for InvalidSink {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "sink failed",
            ))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let record = RecordBuf::builder()
        .set_name("large")
        .set_sequence(noodles_sam::alignment::record_buf::Sequence::from(
            vec![b'A'; (1 << 20) + 32],
        ))
        .build();
    let mut writer =
        BamWriter::from_writer(Box::new(InvalidSink), Header::default(), OutputFormat::Sam)
            .unwrap();
    let err = writer.write_record_buf(&record).unwrap_err();
    assert!(format!("{err:#}").contains("sink failed"));
    assert!(!kira_bam::io::is_record_level_error(&err));
    assert!(!err.is::<RecordEncodeError>());
}

#[test]
fn sam_recovery_preserves_records_outside_bam_encoding_limits() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("long.sam");
    let output = dir.path().join("out.sam");
    std::fs::write(
        &input,
        "@SQ\tSN:ref\tLN:500000000\nlong\t0\tref\t1\t60\t1M268435456N1M\t*\t0\t0\tAA\tII\n",
    )
    .unwrap();
    let result = cli()
        .args(["sort", "--skip-invalid", "-o"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    assert!(
        std::fs::read_to_string(output)
            .unwrap()
            .contains("1M268435456N1M")
    );
    assert!(String::from_utf8_lossy(&result.stderr).contains(r#""written":1,"rejected":0"#));
}
