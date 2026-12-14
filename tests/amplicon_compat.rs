use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

fn run(binary: &Path, args: &[&str], paths: &[&Path]) -> String {
    let output = Command::new(binary)
        .args(args)
        .args(paths)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{binary:?} {args:?} {paths:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn kira() -> &'static Path {
    Path::new(env!("CARGO_BIN_EXE_kira-bam"))
}

type AlignmentFields<'a> = (&'a str, &'a str, &'a str, &'a str);

fn alignments(sam: &str) -> BTreeMap<&str, AlignmentFields<'_>> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let f: Vec<_> = line.split('\t').collect();
            (f[0], (f[3], f[5], f[9], f[10]))
        })
        .collect()
}

#[test]
fn clip_follows_read_direction_tolerance_and_hard_clip_tag_rules() {
    let dir = tempfile::tempdir().unwrap();
    let bed = dir.path().join("primers.bed");
    let sam = dir.path().join("reads.sam");
    let out = dir.path().join("clipped.bam");
    let oracle_bam = dir.path().join("oracle.bam");
    std::fs::write(
        &bed,
        concat!(
            "chr1\t20\t23\tright\t0\t-\n",
            "chr1\t45\t48\topposite\t0\t-\n",
            "chr1\t5\t8\tleft\t0\t+\n",
        ),
    )
    .unwrap();
    let seq = "ACGTACGTACGTACGTACGTAC";
    let qual = "I".repeat(seq.len());
    // Alignment order and BED order are deliberately unrelated.
    std::fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100\n\
             opposite\t0\tchr1\t46\t60\t22M\t*\t0\t0\t{seq}\t{qual}\n\
             reverse\t16\tchr1\t4\t60\t22M\t*\t0\t0\t{seq}\t{qual}\n\
             forward\t0\tchr1\t4\t60\t22M\t*\t0\t0\t{seq}\t{qual}\tMM:Z:C+m,0;\tML:B:C,200\tMN:i:22\n"
        ),
    )
    .unwrap();
    let samtools = std::env::var_os("KIRA_BAM_SAMTOOLS");
    for extra in [
        &[][..],
        &["--strand"][..],
        &["--both-ends", "--tolerance", "2"][..],
        &["--both-ends", "--strand"][..],
        &["--hard-clip", "--strand", "--tolerance", "2"][..],
        &["--tolerance", "1"][..],
    ] {
        let args = [&["ampliconclip"][..], extra, &["-b"][..]].concat();
        let clip = |binary: &Path, destination: &Path| {
            let output = Command::new(binary)
                .args(&args)
                .arg(&bed)
                .arg("-o")
                .arg(destination)
                .arg(&sam)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{binary:?} {args:?}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
        };
        clip(kira(), &out);
        let got = run(kira(), &["view"], &[&out]);
        let records = alignments(&got);
        let too_far = extra.contains(&"1");
        let both = extra.contains(&"--both-ends");
        let hard = extra.contains(&"--hard-clip");
        let strand = extra.contains(&"--strand");
        let expected = if too_far {
            ("4", "22M", "4", "22M")
        } else if both {
            ("9", "5S12M5S", "9", "5S12M5S")
        } else if hard {
            ("9", "5H17M", "4", "17M5H")
        } else {
            ("9", "5S17M", "4", "17M5S")
        };
        assert_eq!(
            (records["forward"].0, records["forward"].1),
            (expected.0, expected.1)
        );
        assert_eq!(
            (records["reverse"].0, records["reverse"].1),
            (expected.2, expected.3)
        );
        assert_eq!(records["opposite"].1, if strand { "22M" } else { "3S19M" });
        if hard {
            assert_eq!(records["forward"].2, &seq[5..]);
            assert_eq!(records["reverse"].2, &seq[..17]);
            assert!(!got.contains("\tMM:") && !got.contains("\tML:") && !got.contains("\tMN:"));
        } else {
            assert!(got.contains("\tMM:Z:C+m,0;"));
        }
        if let Some(samtools) = &samtools {
            let samtools = Path::new(samtools);
            clip(samtools, &oracle_bam);
            let oracle = run(samtools, &["view"], &[&oracle_bam]);
            assert_eq!(records, alignments(&oracle), "options {extra:?}");
        }
    }
    if samtools.is_none() {
        eprintln!("SKIPPED samtools ampliconclip comparison because KIRA_BAM_SAMTOOLS is not set");
    }
}

fn row<'a>(text: &'a str, key: &str) -> Vec<&'a str> {
    text.lines()
        .find_map(|line| {
            let (found, values) = line.split_once('\t')?;
            (found == key).then(|| values.split('\t').collect())
        })
        .unwrap_or_else(|| panic!("missing {key} row"))
}

#[test]
fn paired_primers_use_innermost_boundaries_and_assign_reads_once() {
    let dir = tempfile::tempdir().unwrap();
    let bed = dir.path().join("panel.bed");
    let sam = dir.path().join("reads.sam");
    std::fs::write(
        &bed,
        concat!(
            "chr1\t0\t4\tfirst_left\t0\t+\n",
            "chr1\t1\t5\tfirst_left_alt\t0\t+\n",
            "chr1\t17\t20\tfirst_right\t0\t-\n",
            "chr1\t16\t20\tfirst_right_alt\t0\t-\n",
            "chr1\t9\t11\tsecond_left\t0\t+\n",
            "chr1\t23\t26\tsecond_right\t0\t-\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n",
            "full\t0\tchr1\t6\t60\t11M\t*\t0\t0\tACGTACGTACG\tIIIIIIIIIII\n",
            "left\t73\tchr1\t6\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
            "unassigned\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
            "right\t16\tchr1\t17\t60\t7M\t*\t0\t0\tACGTACG\tIIIIIII\n",
        ),
    )
    .unwrap();
    let got = run(kira(), &["ampliconstats", "-m", "0"], &[&bed, &sam]);
    let first = row(&got, "first_left");
    let second = row(&got, "second_left");
    assert_eq!(first, ["chr1", "6", "16", "11", "2", "1.3636", "100.0000"]);
    assert_eq!(second, ["chr1", "12", "23", "12", "1", "0.5833", "58.3333"]);

    let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") else {
        eprintln!("SKIPPED samtools ampliconstats comparison because KIRA_BAM_SAMTOOLS is not set");
        return;
    };
    let oracle = run(
        Path::new(&samtools),
        &["ampliconstats", "-m", "1"],
        &[&bed, &sam],
    );
    let reads = row(&oracle, "FREADS");
    let depth = row(&oracle, "FDEPTH");
    let breadth = row(&oracle, "FPCOV-1");
    assert_eq!([first[4], second[4]], reads[1..]);
    assert!((second[5].parse::<f64>().unwrap() - depth[2].parse::<f64>().unwrap()).abs() <= 0.05);
    assert!((first[6].parse::<f64>().unwrap() - breadth[1].parse::<f64>().unwrap()).abs() <= 0.005);

    let version = run(Path::new(&samtools), &["--version"], &[]);
    if version.lines().next() == Some("samtools 1.25") {
        // Version 1.25 mixes coordinate systems at the left primer and omits
        // the final interior position from the breadth accumulator.
        let exact = run(
            Path::new(&samtools),
            &["ampliconstats", "-m", "0"],
            &[&bed, &sam],
        );
        assert_eq!(row(&exact, "FREADS")[1..], ["1", "1"]);
        assert_eq!(depth[1], "1.3");
        assert_eq!(breadth[2], "54.55");
    }
}

#[test]
fn deletions_and_reference_skips_do_not_contribute_aligned_base_coverage() {
    let dir = tempfile::tempdir().unwrap();
    let bed = dir.path().join("panel.bed");
    let sam = dir.path().join("reads.sam");
    std::fs::write(&bed, "chr1\t0\t5\tleft\t0\t+\nchr1\t16\t20\tright\t0\t-\n").unwrap();
    std::fs::write(
        &sam,
        concat!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n",
            "gap\t0\tchr1\t6\t60\t2M2D4N3M\t*\t0\t0\tACGTA\tIIIII\n",
            "overlap\t0\tchr1\t14\t60\t3M\t*\t0\t0\tACG\tIII\n",
        ),
    )
    .unwrap();
    let got = run(
        kira(),
        &["ampliconstats", "-m", "0", "-d", "2"],
        &[&bed, &sam],
    );
    assert_eq!(
        row(&got, "left"),
        ["chr1", "6", "16", "11", "2", "0.7273", "27.2727"]
    );
}

#[test]
fn spanning_reads_and_aligned_bases_have_separate_counts() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("span.sam");
    let bed = dir.path().join("span.bed");
    std::fs::write(&bed, "r\t0\t5\tleft\t0\t+\nr\t16\t20\tright\t0\t-\n").unwrap();
    std::fs::write(
        &sam,
        "@SQ\tSN:r\tLN:20\nskip\t0\tr\t1\t60\t5M11N\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let got = run(kira(), &["ampliconstats", "-m", "0"], &[&bed, &sam]);
    assert_eq!(
        row(&got, "left"),
        ["r", "6", "16", "11", "1", "0.0000", "0.0000"]
    );
    if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
        let oracle = run(Path::new(&st), &["ampliconstats", "-m", "1"], &[&bed, &sam]);
        assert_eq!(row(&oracle, "FREADS")[1], "1");
    }
}

#[test]
fn complete_clips_reset_mapq_and_hard_clips_remove_the_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("short.sam");
    let bed = dir.path().join("primer.bed");
    std::fs::write(&bed, "r\t10\t15\tL\t0\t+\nr\t27\t32\tR\t0\t-\n").unwrap();
    let mut reads = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r\tLN:100\n");
    for strand in [0, 16] {
        for start in 1..=40 {
            for len in [3, 10, 22] {
                reads.push_str(&format!(
                    "r{start}-{len}-{strand}\t{strand}\tr\t{start}\t60\t{len}M\t*\t0\t0\t{}\t{}\n",
                    "A".repeat(len),
                    "I".repeat(len)
                ));
            }
        }
    }
    std::fs::write(&sam, reads).unwrap();
    for hard in [false, true] {
        for both in [false, true] {
            let clip = |tool: &Path| {
                let path = dir.path().join("result.bam");
                let mut cmd = Command::new(tool);
                cmd.arg("ampliconclip").arg("-b").arg(&bed);
                if both {
                    cmd.arg("--both-ends");
                }
                if hard {
                    cmd.arg("--hard-clip");
                }
                let out = cmd.arg("-o").arg(&path).arg(&sam).output().unwrap();
                assert!(out.status.success(), "{out:?}");
                run(kira(), &["view"], &[&path])
            };
            let actual = clip(kira());
            let anchor = actual.lines().find(|l| l.starts_with("r6-3-0\t")).unwrap();
            assert_eq!(
                anchor,
                if hard {
                    "r6-3-0\t4\tr\t6\t0\t*\t*\t0\t0\t*\t*"
                } else {
                    "r6-3-0\t4\tr\t9\t0\t*\t*\t0\t0\tAAA\tIII"
                }
            );
            if let Some(st) = std::env::var_os("KIRA_BAM_SAMTOOLS") {
                let oracle = clip(Path::new(&st));
                assert_eq!(actual.lines().count(), oracle.lines().count());
                for (got, expected) in actual.lines().zip(oracle.lines()) {
                    assert_eq!(got, expected, "hard={hard}, both={both}");
                }
            }
        }
    }
}
