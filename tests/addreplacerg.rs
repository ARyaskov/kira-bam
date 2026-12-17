use std::process::Command;

#[test]
fn read_group_separators_and_mode_are_checked_before_publication() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(
        dir.path().join("in.sam"),
        "@SQ\tSN:chr1\tLN:100\n@RG\tID:A\nr1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tRG:Z:A\n",
    )
    .unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-bam"))
            .current_dir(dir.path())
            .args(args)
            .output()
            .unwrap()
    };
    let update = |line: &str, mode: &str| {
        run(&[
            "addreplacerg",
            "-r",
            line,
            "-m",
            mode,
            "-o",
            "out.bam",
            "in.sam",
        ])
    };
    for line in [
        r"ID:Z\tSM:Demo",
        r"@RG\tID:Z\tSM:Demo",
        "@RG\tID:Z\tSM:Demo",
    ] {
        let result = update(line, "overwrite_all");
        assert!(result.status.success(), "{result:?}");
        let result = run(&["view", "-h", "out.bam"]);
        assert!(result.status.success(), "{result:?}");
        let sam = String::from_utf8(result.stdout).unwrap();
        assert!(
            sam.lines().any(|line| line == "@RG\tID:Z\tSM:Demo"),
            "{sam}"
        );
        assert!(sam.lines().last().unwrap().ends_with("\tRG:Z:Z"), "{sam}");
    }
    let out = dir.path().join("out.bam");
    let original = std::fs::read(&out).unwrap();
    for (line, mode) in [
        ("ID:Z", "typo"),
        ("ID:", "overwrite_all"),
        (r"ID:A\tID:Z", "overwrite_all"),
    ] {
        let result = update(line, mode);
        assert!(!result.status.success(), "{result:?}");
        assert_eq!(std::fs::read(&out).unwrap(), original);
    }
}
