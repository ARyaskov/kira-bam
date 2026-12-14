use std::{ffi::OsStr, fmt::Write as _, path::Path, process::Command};

fn checked(command: &mut Command) -> Vec<u8> {
    let out = command.output().unwrap();
    assert!(
        out.status.success(),
        "{command:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

#[test]
fn multiblock_input_preserves_counts_order_and_qualities() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("reads.sam");
    let bam = dir.path().join("reads.bam");
    let mut source = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:3000\n");
    for i in 1..=2000 {
        let flag = if i % 2 == 0 { 16 } else { 0 };
        writeln!(
            source,
            "read{i:04}\t{flag}\tr\t{i}\t40\t8M\t*\t0\t0\tAACCTGGA\t!5IHGFED"
        )
        .unwrap();
    }
    std::fs::write(&sam, source).unwrap();
    checked(
        cli()
            .args(["view", "-b", "-@", "4", "-o"])
            .args([&bam, &sam]),
    );
    let st = std::env::var_os("KIRA_BAM_SAMTOOLS");
    for args in [
        &["view", "-c"][..],
        &["view"],
        &["fastq"],
        &["depth", "-aa", "-q", "12"],
        &["flagstat"],
        &["stats"],
        &["coverage"],
    ] {
        let run = |threads| checked(cli().args(args).args(["-@", threads]).arg(&bam));
        let serial = run("0");
        assert!(!serial.is_empty(), "{args:?}");
        assert_eq!(run("4"), serial, "{args:?}");
        if let Some(st) = &st
            && matches!(args[0], "view" | "fastq" | "depth" | "flagstat")
        {
            assert_eq!(
                checked(Command::new(st).args(args).arg(&bam)),
                serial,
                "{args:?}"
            );
        }
    }
    let split = dir.path().join("part-%!.bam");
    checked(cli().args(["split", "-@", "3", "-f"]).args([&split, &bam]));
    let split = dir.path().join("part-unknown.bam");
    let decode = |path: &Path| {
        checked(
            Command::new(
                st.as_deref()
                    .unwrap_or(OsStr::new(env!("CARGO_BIN_EXE_kira-bam"))),
            )
            .arg("view")
            .arg(path),
        )
    };
    assert_eq!(decode(&split), decode(&sam));
}

#[test]
fn depth_and_raw_pileup_agree_at_indels_and_skips_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("indels.sam");
    let bam = dir.path().join("indels.bam");
    let reference = dir.path().join("ref.fa");
    std::fs::write(&reference, ">r\nACGTNRYACGT\n").unwrap();
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:11\n",
            "a\t0\tr\t1\t60\t1S2M1I1M1D3M1N1M1S\t*\t0\t0\tGACAGNRCCC\tIIIIIIIIII\n",
            "b\t16\tr\t1\t30\t1=1X1M\t*\t0\t0\tATG\t!5I\n"
        ),
    )
    .unwrap();
    checked(cli().arg("faidx").arg(&reference));
    checked(cli().args(["view", "-b", "-o"]).args([&bam, &sam]));
    for quality in ["0", "13", "30"] {
        let args = ["depth", "-aa", "-q", quality];
        let depth = checked(
            cli()
                .args(args)
                .args(["--samtools-compat", "-@", "3"])
                .arg(&bam),
        );
        assert_eq!(depth.iter().filter(|&&b| b == b'\n').count(), 11);
        let pile = |cmd: &mut Command| {
            checked(
                cmd.args(["mpileup", "-B", "-Q", quality, "-f"])
                    .args([&reference, &bam]),
            )
        };
        let pileup = pile(&mut cli());
        let rows = std::str::from_utf8(&pileup).unwrap();
        assert!(
            rows.contains("+1A") && rows.contains("-1T") && rows.contains('>'),
            "{rows}"
        );
        if quality == "0" {
            assert!(
                rows.contains("^].^?,\tI!\n") && rows.contains(".+1At\tI5\n"),
                "{rows}"
            );
        }
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            assert_eq!(depth, checked(Command::new(&st).args(args).arg(&bam)));
            assert_eq!(pileup, pile(&mut Command::new(st)));
        }
    }
}
