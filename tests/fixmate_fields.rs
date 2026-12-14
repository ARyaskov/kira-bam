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

fn fixmate(binary: &Path, options: &[&str], input: &Path, output: &Path) {
    checked(
        Command::new(binary)
            .arg("fixmate")
            .args(options)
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
    fixmate(kira, &["-m"], &sam, &bam);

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
    fixmate(samtools, &["-m"], &sam, &oracle_bam);
    let expected = checked(Command::new(samtools).arg("view").arg(&oracle_bam));
    let actual = checked(Command::new(samtools).arg("view").arg(&bam));
    assert_eq!(fields(&actual), fields(&expected));
}

const MATE_FIELDS_SAM: &str = concat!(
    "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\n",
    "a_pair\t99\tchr1\t5\t32\t4M\t=\t22\t0\tACGT\t!5II\tMC:Z:1M\tMQ:i:0\tct:Z:old-left\n",
    "a_pair\t147\tchr1\t22\t51\t8M\t=\t5\t0\tACGTACGT\t55555555\tct:Z:old-right\n",
    "b_alignments\t2113\tchr2\t45\t20\t4M\t=\t1\t17\tACGT\tIIII\tMC:Z:1M\tMQ:i:2\n",
    "b_alignments\t321\tchr1\t31\t19\t4M\t=\t1\t17\tACGT\tIIII\tMQ:i:3\n",
    "b_alignments\t99\tchr1\t11\t42\t4M\t=\t1\t0\tACGT\tIIII\n",
    "b_alignments\t147\tchr1\t23\t61\t4M\t=\t1\t0\tACGT\t5555\n",
    "b_alignments\t2193\tchr2\t51\t26\t4M\t=\t1\t-17\tACGT\t5555\n",
    "c_mixed\t99\tchr1\t15\t45\t4M\t*\t0\t5\tACGT\tIIII\tMQ:i:7\n",
    "c_mixed\t149\t*\t0\t0\t*\tchr1\t15\t-5\tACGT\t5555\n",
    "d_single\t99\tchr1\t50\t55\t4M\t=\t70\t25\tACGT\tIIII\tMQ:i:31\tMC:Z:4M\tms:i:80\n",
    "e_stale\t107\tchr1\t6\t59\t4M\t=\t17\t0\tACGT\tIIII\n",
    "e_stale\t147\tchr1\t17\t255\t4M\t=\t6\t0\tACGT\t*\n",
    "f_same_pos\t147\tchr1\t30\t48\t4M\t=\t30\t0\tACGT\t5555\n",
    "f_same_pos\t99\tchr1\t30\t56\t4M\t=\t30\t0\tACGT\tIIII\n",
);

#[derive(Debug, PartialEq, Eq)]
struct MateFields<'a> {
    name: &'a str,
    flags: u16,
    reference: &'a str,
    start: &'a str,
    mate_reference: &'a str,
    mate_start: &'a str,
    template_length: &'a str,
    mc: Option<&'a str>,
    mq: Option<&'a str>,
    ms: Option<&'a str>,
    ct: Option<&'a str>,
}

fn mate_fields(sam: &str) -> Vec<MateFields<'_>> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let c: Vec<_> = line.split('\t').collect();
            let tag = |prefix| c[11..].iter().find_map(|value| value.strip_prefix(prefix));
            MateFields {
                name: c[0],
                flags: c[1].parse().unwrap(),
                reference: c[2],
                start: c[3],
                mate_reference: c[6],
                mate_start: c[7],
                template_length: c[8],
                mc: tag("MC:Z:"),
                mq: tag("MQ:i:"),
                ms: tag("ms:i:"),
                ct: tag("ct:Z:"),
            }
        })
        .collect()
}

#[test]
fn fixmate_reports_mate_fields_and_removes_only_unmapped_and_secondary() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.sam");
    let output = dir.path().join("output.bam");
    let oracle = dir.path().join("oracle.bam");
    std::fs::write(&input, MATE_FIELDS_SAM).unwrap();
    let kira = Path::new(env!("CARGO_BIN_EXE_kira-bam"));
    let samtools = std::env::var_os("KIRA_BAM_SAMTOOLS");

    // MC and MQ are updated even without -m. No new ct is emitted without -c.
    fixmate(kira, &[], &input, &output);
    let decoded = checked(Command::new(kira).arg("view").arg(&output));
    let fields = mate_fields(&decoded);
    assert_eq!(fields[0].mc, Some("8M"));
    assert_eq!(fields[0].mq, Some("51"));
    assert_eq!(fields[0].ms, None);
    assert_eq!(fields[0].ct, Some("old-left"));
    assert_eq!(fields[2].mc, Some("4M"));
    assert_eq!(fields[2].mq, Some("61"));
    assert_eq!(fields[2].mate_reference, "chr1");
    assert_eq!(fields[2].mate_start, "23");
    assert_eq!(fields[2].flags, 2145);

    // Normal mode repairs a stale mate-unmapped bit, preserves an absent
    // QUAL vector's meaning in ms, and keeps the orphan marked as paired.
    fixmate(kira, &["-m", "-c", "-r", "-@", "2"], &input, &output);
    let decoded = checked(Command::new(kira).arg("view").arg(&output));
    let fields = mate_fields(&decoded);
    assert_eq!(fields.len(), 12);
    assert_eq!(fields[0].ms, Some("160"));
    assert_eq!(fields[1].ms, Some("100"));
    assert_eq!(fields[0].ct, Some("1F4M13T2R8M"));
    assert_eq!(fields[1].ct, None);
    assert_eq!(fields[2].name, "b_alignments");
    assert_eq!(fields[2].flags & 0x800, 0x800);
    assert_eq!(fields[2].ms, None);
    assert!(fields.iter().all(|field| field.flags & 0x104 == 0));

    let mixed: Vec<_> = fields.iter().filter(|f| f.name == "c_mixed").collect();
    assert_eq!(mixed.len(), 1);
    assert_eq!(mixed[0].flags, 73);
    assert_eq!(mixed[0].mate_reference, "=");
    assert_eq!(mixed[0].mate_start, "15");
    assert_eq!(mixed[0].mc, Some("*"));
    assert_eq!(mixed[0].mq, None);

    let single = fields.iter().find(|f| f.name == "d_single").unwrap();
    assert_eq!(single.flags, 73);
    assert_eq!(single.mate_reference, "*");
    assert_eq!(single.mate_start, "0");
    assert_eq!(single.mc, None);

    let stale = fields.iter().find(|f| f.name == "e_stale").unwrap();
    assert_eq!(stale.flags, 99);
    assert_eq!(stale.template_length, "15");
    assert_eq!(stale.mq, Some("255"));
    assert_eq!(stale.ms, Some("0"));
    let same_pos = fields.iter().find(|f| f.name == "f_same_pos").unwrap();
    assert_eq!(same_pos.ct, Some("2R4M-4T1F4M"));

    let Some(samtools) = samtools else {
        eprintln!("SKIPPED full fixmate comparison because KIRA_BAM_SAMTOOLS is not set");
        return;
    };
    let samtools = Path::new(&samtools);
    let extra_primary = concat!(
        "g_multiple\t99\tchr1\t10\t60\t4M\t=\t20\t0\tACGT\tIIII\n",
        "g_multiple\t147\tchr1\t20\t40\t4M\t=\t10\t0\tACGT\t5555\n",
        "g_multiple\t147\tchr1\t40\t20\t4M\t=\t10\t0\tACGT\tIIII\n",
    );
    std::fs::write(&input, format!("{MATE_FIELDS_SAM}{extra_primary}")).unwrap();
    for options in [&[][..], &["-m", "-c"][..], &["-m", "-c", "-r"][..]] {
        let kira_options = [&["--samtools-compat"][..], options].concat();
        fixmate(kira, &kira_options, &input, &output);
        fixmate(samtools, options, &input, &oracle);
        let actual = checked(Command::new(samtools).arg("view").arg(&output));
        let expected = checked(Command::new(samtools).arg("view").arg(&oracle));
        assert_eq!(
            mate_fields(&actual),
            mate_fields(&expected),
            "options {options:?}"
        );
    }
}
