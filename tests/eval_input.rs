#[test]
fn eval_reports_malformed_fields_and_excludes_unknown_mapq_from_thresholds() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("input.sam");
    let run = || {
        std::process::Command::new(env!("CARGO_BIN_EXE_kira_ls_aligner"))
            .args(["eval", "--mapq-thresholds", "0,60"])
            .arg(&sam)
            .output()
            .unwrap()
    };

    std::fs::write(
        &sam,
        "@HD\tVN:1.6\nr:chr1:100-120\t0\tchr1\t101\tbad\t20M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let bad = run();
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("SAM line 2: invalid or missing MAPQ"));

    std::fs::write(
        &sam,
        concat!(
            "r:chr1:100-120\t0\tchr1\t101\t255\t20M\t*\t0\t0\t*\t*\n",
            "s:chr1:100-120\t0\tchr1\t101\t60\t20M\t*\t0\t0\t*\t*\n",
        ),
    )
    .unwrap();
    let ok = run();
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let counts = String::from_utf8(ok.stdout).unwrap();
    assert!(counts.contains("mapped=2 correct=2"));
    assert!(counts.contains("unknown_mapq=1"));
    assert!(counts.contains("mapq>=0: correct=1 wrong=0"));
    assert!(counts.contains("mapq>=60: correct=1 wrong=0"));
}

#[test]
fn eval_independent_truth_distinguishes_missed_indels_wrong_strand_missing_reads_and_pairs() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("input.sam");
    let truth = dir.path().join("truth.tsv");
    let calibration = dir.path().join("calibration.tsv");
    std::fs::write(
        &truth,
        concat!(
            "qname\tsegment\tcontig\tstart\tstrand\tcigar\ttlen\tstratum\n",
            "bad_pair\t1\tchr1\t100\t+\t5M1I4M\t49\trepeat\n",
            "bad_pair\t2\tchr1\t140\t-\t9M\t-49\trepeat\n",
            "good_pair\t1\tchr1\t200\t+\t5M1I4M|4M1I5M\t49\tunique\n",
            "good_pair\t2\tchr1\t240\t-\t9M\t-49\tunique\n",
            "missing\t0\tchr1\t500\t+\t4M1D5M\t0\t.\n",
            "spurious\t0\tchr1\t600\t+\t9M\t0\t.\n",
        ),
    )
    .unwrap();
    let records = concat!(
        "good_pair\t147\tchr1\t241\t20\t9M\t=\t201\t-49\t*\t*\n",
        "bad_pair\t99\tchr1\t101\t20\t9M\t=\t141\t49\t*\t*\n",
        "good_pair\t99\tchr1\t201\t20\t4=1I5X\t=\t241\t49\t*\t*\n",
        "spurious\t0\tchr1\t601\t255\t4M1I4M\t*\t0\t0\t*\t*\n",
        "bad_pair\t129\tchr1\t141\t20\t9M\t=\t101\t-49\t*\t*\n",
    );
    std::fs::write(&sam, records).unwrap();
    let run = || {
        std::process::Command::new(env!("CARGO_BIN_EXE_kira_ls_aligner"))
            .args(["eval", "--mapq-reliability", "--truth-tsv"])
            .arg(&truth)
            .arg("--write-mapq-calibration")
            .arg(&calibration)
            .arg(&sam)
            .output()
            .unwrap()
    };

    let output = run();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr),
    );
    let report = String::from_utf8(output.stdout).unwrap();
    assert!(report.contains("mapped=5 correct=4"));
    assert!(report.contains("expected=6 missing=1 wrong_strand=1 cigar_correct=2"));
    assert!(report.contains("indel_expected=3 indel_correct=1 unexpected_indel=1"));
    assert!(report.contains("pairs_expected=2 pairs_placed=1 pairs_consistent=1"));
    assert!(report.contains("stratum=repeat\n[MAPQ] mapq=20 n=2 wrong=1"));
    assert!(report.contains("mapq=20 n=4 wrong=1"));
    assert!(
        std::fs::read_to_string(&calibration)
            .unwrap()
            .lines()
            .any(|row| row == "20\t5")
    );

    std::fs::write(
        &sam,
        format!("{records}{}", records.lines().next().unwrap()),
    )
    .unwrap();
    let output = run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("duplicate primary record"));
}
