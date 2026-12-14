use noodles_csi::BinningIndex;
use std::{path::Path, process::Command};

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bam"))
}

fn checked(cmd: &mut Command) -> String {
    let out = cmd.output().unwrap();
    assert!(out.status.success(), "{cmd:?}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn make_bam(dir: &Path, len: usize) -> std::path::PathBuf {
    let sam = dir.join("data.sam");
    let bam = dir.join("data.bam");
    std::fs::write(&sam,format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:short\tLN:5\n@SQ\tSN:long\tLN:{len}\nr\t0\tlong\t{len}\t60\t1M\t*\t0\t0\tC\tI\n")).unwrap();
    checked(cli().args(["view", "-b", "-o"]).arg(&bam).arg(&sam));
    bam
}

#[test]
fn csi_covers_the_last_base_and_respects_explicit_parameters() {
    for (len, shift, depth) in [
        (8, 14, 0),
        (1 << 29, 14, 5),
        ((1 << 29) + 1, 14, 6),
        (600_000_000, 12, 6),
        (600_000_000, 15, 5),
    ] {
        let tmp = tempfile::tempdir().unwrap();
        let bam = make_bam(tmp.path(), len);
        let csi = tmp.path().join("data.bam.csi");
        let region = format!("long:{len}-{len}");
        let mut cmd = cli();
        cmd.args(["index", "-c"]);
        if shift != 14 {
            cmd.arg("--min-shift").arg(shift.to_string());
        }
        checked(cmd.arg(&bam));
        let index = noodles_csi::fs::read(&csi).unwrap();
        assert_eq!((index.min_shift(), index.depth()), (shift, depth));
        assert_eq!(
            checked(cli().args(["view", "-c"]).arg(&bam).arg(&region)).trim(),
            "1"
        );
        if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
            assert_eq!(
                checked(Command::new(st).args(["view", "-c"]).arg(&bam).arg(&region)).trim(),
                "1"
            );
        }
        if depth == 6 {
            let before = std::fs::read(&csi).unwrap();
            let result = cli()
                .args(["index", "-c", "--depth", "5"])
                .arg(&bam)
                .output()
                .unwrap();
            assert!(!result.status.success());
            assert!(String::from_utf8_lossy(&result.stderr).contains("too small"));
            assert_eq!(std::fs::read(&csi).unwrap(), before);
        }
        checked(cli().args(["index", "-c", "--depth", "7"]).arg(&bam));
        assert_eq!(noodles_csi::fs::read(csi).unwrap().depth(), 7);
    }
}

#[test]
fn sparse_depth_jumps_between_events_and_preserves_bed_zero_fill() {
    let tmp = tempfile::tempdir().unwrap();
    let sam = tmp.path().join("reads.sam");
    let bed = tmp.path().join("target.bed");
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:r\tLN:100000004\n",
            "a\t0\tr\t1\t60\t1M99999999N2M\t*\t0\t0\tAGT\tIII\n",
            "b\t0\tr\t100000002\t60\t1M\t*\t0\t0\tA\tI\n",
            "c\t0\tr\t100000004\t60\t1M\t*\t0\t0\tC\tI\n"
        ),
    )
    .unwrap();
    std::fs::write(&bed, "r\t0\t2\nr\t100000001\t100000004\n").unwrap();
    let d = checked(cli().arg("depth").arg(&sam));
    assert_eq!(
        d,
        "r\t1\t1\nr\t100000001\t1\nr\t100000002\t2\nr\t100000004\t1\n"
    );
    let selected = checked(
        cli()
            .args(["depth", "-a", "-b"])
            .arg(&bed)
            .args(["-r", "r:2-100000003"])
            .arg(&sam),
    );
    assert_eq!(selected, "r\t2\t0\nr\t100000002\t2\nr\t100000003\t0\n");
    // Avoid the oracle allocating a ring buffer spanning a 100 Mb intron.
    if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let small = tmp.path().join("small.sam");
        std::fs::write(
            &small,
            std::fs::read_to_string(&sam)
                .unwrap()
                .replace("99999999N", "99N")
                .replace("1000000", "1"),
        )
        .unwrap();
        for all in [false, true] {
            let run = |mut cmd: Command| {
                if all {
                    cmd.args(["-a"]);
                }
                checked(cmd.arg(&small))
            };
            let mut kira = cli();
            kira.args(["depth", "--samtools-compat"]);
            let mut oracle = Command::new(&st);
            oracle.arg("depth");
            assert_eq!(run(kira), run(oracle));
        }
    }
}
