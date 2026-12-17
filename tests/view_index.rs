use std::process::Command;

#[test]
fn view_uses_an_explicit_index_and_keeps_auxiliary_tags() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("input.sam");
    let bam = dir.path().join("input.bam");
    let index = dir.path().join("custom.index");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\nr1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\n",
    ).unwrap();
    let cli = || Command::new(env!("CARGO_BIN_EXE_kira-bam"));
    let output = cli()
        .args(["view", "-u", "-o"])
        .arg(&bam)
        .arg(&sam)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    for format in ["-b", "-c"] {
        let output = cli()
            .args(["index", format, "-o"])
            .arg(&index)
            .arg(&bam)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        let output = cli()
            .args(["view", "-X"])
            .arg(&bam)
            .arg(&index)
            .arg("chr1:1-1")
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        assert!(String::from_utf8_lossy(&output.stdout).contains("\tNM:i:0"));
    }
    let output = cli()
        .args(["view", "--drop-tags"])
        .arg(&bam)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert!(!String::from_utf8_lossy(&output.stdout).contains("\tNM:"));
}

#[test]
fn count_respects_output_and_preserves_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-bam"))
            .current_dir(dir.path())
            .args(args)
            .output()
            .unwrap()
    };
    let read = |name: &str| std::fs::read(dir.path().join(name)).unwrap();
    std::fs::write(
        dir.path().join("in.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\nr1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\n",
    )
    .unwrap();
    assert!(
        run(&["view", "-b", "-o", "in.bam", "in.sam"])
            .status
            .success()
    );
    assert!(run(&["index", "in.bam"]).status.success());
    for args in [
        &["view", "-c", "in.bam"][..],
        &["view", "-c", "-o", "-", "in.bam", "chr1:1-1"],
    ] {
        let result = run(args);
        assert!(result.status.success(), "{result:?}");
        assert_eq!(result.stdout, b"1\n");
    }
    for (args, expected) in [
        (&["view", "--count", "-o", "count.txt", "in.bam"][..], "1\n"),
        (
            &["view", "-c", "-o", "count.txt", "in.bam", "chr1:2-5"],
            "0\n",
        ),
    ] {
        let result = run(args);
        assert!(result.status.success(), "{result:?}");
        assert!(result.stdout.is_empty(), "{result:?}");
        assert_eq!(read("count.txt"), expected.as_bytes());
    }
    let original = read("in.bam");
    let alias = dir.path().join("alias.bam");
    std::fs::hard_link(dir.path().join("in.bam"), &alias).unwrap();
    let result = run(&["view", "-b", "-o", "alias.bam", "in.bam"]);
    assert!(!result.status.success(), "{result:?}");
    assert_eq!(read("alias.bam"), original);
    for name in ["in.bam", "in.bam.bai"] {
        let original = read(name);
        let result = run(&["view", "-c", "-o", name, "in.bam", "chr1:1-1"]);
        assert!(!result.status.success(), "{result:?}");
        assert_eq!(read(name), original);
    }
    assert!(
        !run(&["view", "-c", "-o", "missing/count", "in.bam"])
            .status
            .success()
    );
}
