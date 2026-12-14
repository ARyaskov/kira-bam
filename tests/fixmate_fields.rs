use std::path::Path;
use std::process::Command;

const SAM: &str = concat!(
    "@HD\tVN:1.6\tSO:queryname\n",
    "@SQ\tSN:chr1\tLN:100\n",
    "@SQ\tSN:chr2\tLN:100\n",
    "a_fr\t99\tchr1\t1\t60\t4M\t=\t12\t0\tACGT\tIIII\n",
    "a_fr\t147\tchr1\t12\t60\t4M\t=\t1\t0\tACGT\tIIII\n",
    "b_discordant\t97\tchr1\t1\t60\t4M\t=\t12\t0\tACGT\tIIII\n",
    "b_discordant\t145\tchr1\t12\t60\t4M\t=\t1\t0\tACGT\tIIII\n",
    "c_mixed\t97\tchr1\t1\t60\t4M\t=\t12\t0\tACGT\tIIII\n",
    "c_mixed\t147\tchr1\t12\t60\t4M\t=\t1\t0\tACGT\tIIII\n",
    "d_overlap\t83\tchr1\t9\t60\t1S2M1D2M1S\t=\t12\t0\tACGTAC\tIIIIII\n",
    "d_overlap\t163\tchr1\t12\t60\t4M\t=\t9\t0\tACGT\tIIII\n",
    "e_tie_forward_first\t99\tchr1\t15\t60\t4M\t=\t11\t0\tACGT\tIIII\n",
    "e_tie_forward_first\t147\tchr1\t11\t60\t4M\t=\t15\t0\tACGT\tIIII\n",
    "f_tie_reverse_first\t83\tchr1\t11\t60\t4M\t=\t15\t0\tACGT\tIIII\n",
    "f_tie_reverse_first\t163\tchr1\t15\t60\t4M\t=\t11\t0\tACGT\tIIII\n",
    "g_rf\t83\tchr1\t5\t60\t4M\t=\t15\t0\tACGT\tIIII\n",
    "g_rf\t163\tchr1\t15\t60\t4M\t=\t5\t0\tACGT\tIIII\n",
    "h_other_ref\t99\tchr1\t1\t60\t4M\tchr2\t12\t15\tACGT\tIIII\n",
    "h_other_ref\t147\tchr2\t12\t60\t4M\tchr1\t1\t-15\tACGT\tIIII\n",
    "i_unmapped\t75\tchr1\t1\t60\t4M\t=\t1\t10\tACGT\tIIII\n",
    "i_unmapped\t135\tchr1\t1\t0\t*\t=\t1\t-10\tACGT\tIIII\n",
    "j_single\t99\tchr1\t1\t60\t4M\t=\t12\t15\tACGT\tIIII\n",
);

fn checked(command: &mut Command) -> String {
    let output = command.output().unwrap();
    assert!(
        output.status.success(),
        "{command:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn fields(sam: &str) -> Vec<(&str, u16, bool, i32)> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let columns: Vec<_> = line.split('\t').collect();
            let flag = columns[1].parse::<u16>().unwrap();
            let segment = (flag >> 6) & 3;
            let proper = flag & 0x2 != 0;
            (columns[0], segment, proper, columns[8].parse().unwrap())
        })
        .collect()
}

fn fixmate(binary: &Path, input: &Path, output: &Path) {
    checked(
        Command::new(binary)
            .args(["fixmate", "-m"])
            .arg(input)
            .arg(output),
    );
}

#[test]
fn fixmate_updates_tlen_and_only_clears_impossible_proper_pairs() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("templates.sam");
    std::fs::write(&sam, SAM).unwrap();
    let bam = dir.path().join("fixed.bam");
    let kira = Path::new(env!("CARGO_BIN_EXE_kira-bam"));
    fixmate(kira, &sam, &bam);

    let decoded = checked(Command::new(kira).arg("view").arg(&bam));
    assert_eq!(
        fields(&decoded),
        [
            ("a_fr", 1, true, 15),
            ("a_fr", 2, true, -15),
            ("b_discordant", 1, false, 15),
            ("b_discordant", 2, false, -15),
            ("c_mixed", 1, false, 15),
            ("c_mixed", 2, true, -15),
            ("d_overlap", 1, true, -2),
            ("d_overlap", 2, true, 2),
            ("e_tie_forward_first", 1, true, 0),
            ("e_tie_forward_first", 2, true, 0),
            ("f_tie_reverse_first", 1, false, 0),
            ("f_tie_reverse_first", 2, false, 0),
            ("g_rf", 1, false, 6),
            ("g_rf", 2, false, -6),
            ("h_other_ref", 1, false, 0),
            ("h_other_ref", 2, false, 0),
            ("i_unmapped", 1, false, 0),
            ("i_unmapped", 2, false, 0),
            ("j_single", 1, false, 0),
        ],
    );

    let Some(samtools) = std::env::var_os("KIRA_BAM_SAMTOOLS") else {
        eprintln!("SKIPPED fixmate comparison with samtools because KIRA_BAM_SAMTOOLS is not set");
        return;
    };
    let samtools = Path::new(&samtools);
    let oracle_bam = dir.path().join("samtools.bam");
    fixmate(samtools, &sam, &oracle_bam);
    let expected = checked(Command::new(samtools).arg("view").arg(&oracle_bam));
    let actual = checked(Command::new(samtools).arg("view").arg(&bam));
    assert_eq!(fields(&actual), fields(&expected));
}
