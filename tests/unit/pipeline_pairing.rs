use super::*;

fn dummy_aln(ref_id: u32, ref_start: u32, ref_end: u32, is_rev: bool) -> Alignment {
    Alignment {
        kind: crate::types::AlignmentKind::AcceptedUngapped,
        ref_id,
        ref_start,
        ref_end,
        read_start: 0,
        read_end: ref_end - ref_start,
        cigar: vec![crate::types::CigarOp {
            len: ref_end - ref_start,
            op: crate::types::CigarKind::Match,
        }],
        score: 100,
        mapq: 60,
        is_rev,
        is_secondary: false,
        is_supplementary: false,
        nm: 0,
        md: format!("{}", ref_end - ref_start),
        as_score: 100,
        xs_score: None,
        xs_strand: None,
        mate: MateInfo::default(),
    }
}

fn dummy_read(id: &str, role: PairRole) -> ReadRecord {
    ReadRecord {
        id: id.to_string(),
        seq: vec![b'A'; 150],
        qual: None,
        pair_role: role,
        original_seq: None,
        repeat_min_occ: 1,
        comment: None,
    }
}

#[test]
fn insert_spec_parses_2_and_4_field_forms() {
    let mut cfg = PairedConfig::default();
    cfg.apply_insert_spec("50,500").unwrap();
    assert_eq!((cfg.insert_min, cfg.insert_max), (50, 500));

    cfg.apply_insert_spec("0,1500,300,40").unwrap();
    assert_eq!(
        (
            cfg.insert_min,
            cfg.insert_max,
            cfg.insert_mean,
            cfg.insert_sd
        ),
        (0, 1500, 300, 40)
    );

    assert!(cfg.apply_insert_spec("100").is_err());
    assert!(cfg.apply_insert_spec("500,100").is_err()); // min > max
}

/// With only `MIN,MAX` the mean/sd used by the MAPQ discordance test and
/// the rescue centre must follow the window, not the 200/50 defaults.
#[test]
fn two_field_insert_window_derives_mean_and_sd() {
    let mut cfg = PairedConfig::default();
    cfg.apply_insert_spec("300,700").unwrap();
    assert_eq!((cfg.insert_mean, cfg.insert_sd), (500, 50));
    assert!(!cfg.estimator_locked);
}

/// bwa-mem `-I FLOAT[,FLOAT[,INT[,INT]]]` is mean, sd, max, min — in that
/// order — with bwa's derivations for the missing fields.
#[test]
fn bwa_insert_spec_field_order_and_defaults() {
    let mut cfg = PairedConfig::default();
    cfg.apply_bwa_insert_spec("350").unwrap();
    assert_eq!(cfg.insert_mean, 350);
    assert_eq!(cfg.insert_sd, 35);
    assert_eq!(cfg.insert_max, 490);
    assert_eq!(cfg.insert_min, 210);
    assert!(cfg.estimator_locked, "-I fixes the prior");

    cfg.apply_bwa_insert_spec("350,50").unwrap();
    assert_eq!(
        (
            cfg.insert_mean,
            cfg.insert_sd,
            cfg.insert_max,
            cfg.insert_min
        ),
        (350, 50, 550, 150)
    );

    cfg.apply_bwa_insert_spec("350,50,600,100").unwrap();
    assert_eq!(
        (
            cfg.insert_mean,
            cfg.insert_sd,
            cfg.insert_max,
            cfg.insert_min
        ),
        (350, 50, 600, 100)
    );

    // sd larger than mean/4 floors min at 0 instead of failing.
    cfg.apply_bwa_insert_spec("100,50").unwrap();
    assert_eq!(cfg.insert_min, 0);

    assert!(cfg.apply_bwa_insert_spec("").is_err());
    assert!(cfg.apply_bwa_insert_spec("1,2,3,4,5").is_err());
    assert!(cfg.apply_bwa_insert_spec("350,50,100,600").is_err()); // max < min
    assert!(cfg.apply_bwa_insert_spec("abc").is_err());
}

#[test]
fn proper_pair_fr_orientation_in_window() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    // R1 forward at 100, R2 reverse at 350 → fragment 250..500, len 400
    let reads = vec![
        dummy_read("frag1", PairRole::R1),
        dummy_read("frag1", PairRole::R2),
    ];
    let mut alns = vec![
        vec![dummy_aln(0, 100, 250, false)],
        vec![dummy_aln(0, 350, 500, true)],
    ];
    let mut umi = vec![None; reads.len()];
    apply_pairing(&reads, &mut alns, &mut umi, &cfg);
    // R1 leftmost → tlen +400
    assert!(alns[0][0].mate.is_paired);
    assert!(alns[0][0].mate.is_proper_pair);
    assert_eq!(alns[0][0].mate.tlen, 400);
    assert!(alns[0][0].mate.is_first_in_pair);
    // R2 rightmost → tlen -400
    assert_eq!(alns[1][0].mate.tlen, -400);
    assert!(alns[1][0].mate.is_second_in_pair);
    assert!(alns[1][0].mate.is_proper_pair);
}

#[test]
fn not_proper_when_different_refs() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    let reads = vec![dummy_read("x", PairRole::R1), dummy_read("x", PairRole::R2)];
    let mut alns = vec![
        vec![dummy_aln(0, 100, 250, false)],
        vec![dummy_aln(1, 100, 250, true)],
    ];
    let mut umi = vec![None; reads.len()];
    apply_pairing(&reads, &mut alns, &mut umi, &cfg);
    assert!(alns[0][0].mate.is_paired);
    assert!(!alns[0][0].mate.is_proper_pair);
    assert_eq!(alns[0][0].mate.tlen, 0);
}

#[test]
fn mate_unmapped_marks_correct_bit() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    let reads = vec![dummy_read("x", PairRole::R1), dummy_read("x", PairRole::R2)];
    let mut alns = vec![vec![dummy_aln(0, 100, 250, false)], vec![]];
    let mut umi = vec![None; reads.len()];
    apply_pairing(&reads, &mut alns, &mut umi, &cfg);
    // R1's mate is unmapped → 0x8 should be set on R1
    assert!(alns[0][0].mate.is_paired);
    assert!(alns[0][0].mate.mate_is_unmapped);
    assert!(!alns[0][0].mate.is_proper_pair);
    assert_eq!(alns[0][0].mate.mate_ref_id, None);
}

#[test]
fn unpaired_mode_is_noop() {
    let cfg = PairedConfig::default(); // mode = Unpaired
    let reads = vec![dummy_read("r1", PairRole::Unpaired)];
    let mut alns = vec![vec![dummy_aln(0, 0, 100, false)]];
    let mut umi = vec![None; reads.len()];
    apply_pairing(&reads, &mut alns, &mut umi, &cfg);
    assert!(!alns[0][0].mate.is_paired);
}

fn dummy_aln_score(
    ref_id: u32,
    ref_start: u32,
    ref_end: u32,
    is_rev: bool,
    score: i32,
) -> Alignment {
    let mut a = dummy_aln(ref_id, ref_start, ref_end, is_rev);
    a.score = score;
    a.as_score = score;
    a
}

#[test]
fn rerank_keeps_concordant_pair_at_slot_0() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    cfg.insert_mean = 400;
    cfg.insert_sd = 100;
    let reads = vec![dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let mut alns = vec![
        vec![
            dummy_aln_score(0, 100, 250, false, 150),
            dummy_aln_score(1, 1000, 1150, false, 100),
        ],
        vec![dummy_aln_score(0, 350, 500, true, 145)],
    ];
    pair_rerank(&reads, &mut alns, &cfg, 5);
    assert_eq!(alns[0][0].ref_id, 0);
    assert_eq!(alns[0][0].score, 150);
    assert_eq!(alns[1][0].score, 145);
}

#[test]
fn rerank_promotes_pair_consistent_alternative() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    cfg.insert_mean = 400;
    cfg.insert_sd = 100;
    let reads = vec![dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let mut alns = vec![
        vec![
            dummy_aln_score(1, 50_000, 50_150, false, 200),
            dummy_aln_score(0, 100, 250, false, 180),
        ],
        vec![dummy_aln_score(0, 350, 500, true, 140)],
    ];
    pair_rerank(&reads, &mut alns, &cfg, 5);
    assert_eq!(alns[0][0].ref_id, 0);
    assert_eq!(alns[0][0].score, 180);
    assert_eq!(alns[0][0].as_score, 180);
    assert_eq!(alns[0][1].score, 200);
    assert_eq!(alns[1][0].score, 140);
}

#[test]
fn equal_joint_scores_at_different_loci_cap_both_ends() {
    let cfg = PairedConfig {
        mode: IngestMode::TwoFile,
        ..PairedConfig::default()
    };
    let reads = [dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let mut alns = [
        vec![
            dummy_aln_score(0, 100, 250, false, 150),
            dummy_aln_score(1, 100, 250, false, 145),
        ],
        vec![
            dummy_aln_score(1, 350, 500, true, 150),
            dummy_aln_score(0, 350, 500, true, 145),
        ],
    ];
    let mut ties = Vec::new();
    rerank_with_ties(&reads, &mut alns, &cfg, 5, |tie| ties.push(tie));
    assert_eq!(alns[0][0].ref_id, 0);
    assert_eq!(alns[1][0].ref_id, 0);
    assert_eq!(ties.len(), 1);

    // A downstream change to either primary invalidates this evidence.
    alns[1].swap(0, 1);
    ties[0].cap_mapq(&mut alns);
    assert_eq!(alns[0][0].mapq, 60);
    assert_eq!(alns[1][0].mapq, 60);
    alns[1].swap(0, 1);

    ties[0].cap_mapq(&mut alns);
    assert_eq!(alns[0][0].mapq, 0);
    assert_eq!(alns[1][0].mapq, 0);
}

#[test]
fn joint_score_tie_caps_only_the_end_with_an_alternative_location() {
    let cfg = PairedConfig {
        mode: IngestMode::TwoFile,
        ..PairedConfig::default()
    };
    let reads = [dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let mut alns = [
        vec![dummy_aln_score(0, 100, 250, false, 150)],
        vec![
            dummy_aln_score(0, 350, 500, true, 150),
            dummy_aln_score(0, 375, 525, true, 150),
        ],
    ];
    rerank_with_ties(&reads, &mut alns.clone(), &cfg, 5, |tie| {
        tie.cap_mapq(&mut alns);
    });
    assert_eq!(alns[0][0].mapq, 60);
    assert_eq!(alns[1][0].mapq, 0);
}

#[test]
fn rerank_no_bonus_when_all_combos_discordant() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    cfg.insert_mean = 400;
    cfg.insert_sd = 100;
    let reads = vec![dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let r1_orig = 150;
    let r2_orig = 140;
    let mut alns = vec![
        vec![dummy_aln_score(0, 100, 250, false, r1_orig)],
        vec![dummy_aln_score(0, 100_000, 100_150, true, r2_orig)],
    ];
    pair_rerank(&reads, &mut alns, &cfg, 5);
    assert_eq!(alns[0][0].score, r1_orig);
    assert_eq!(alns[1][0].score, r2_orig);
}

#[test]
fn batch_rerank_matches_serial_choices_and_tie_caps() {
    let cfg = PairedConfig {
        mode: IngestMode::TwoFile,
        ..PairedConfig::default()
    };
    for mixed_roles in [false, true] {
        let mut reads = Vec::new();
        let mut alignments = Vec::new();
        if mixed_roles {
            reads.push(dummy_read("u", PairRole::Unpaired));
            alignments.push(vec![dummy_aln_score(0, 1, 151, false, 150)]);
        }
        for i in 0..260 {
            reads.extend([dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)]);
            let mut left = vec![dummy_aln_score(0, 100, 250, false, 150)];
            let mut right = vec![dummy_aln_score(0, 350, 500, true, 145)];
            if i % 3 != 0 {
                left.push(dummy_aln_score(1, 100, 250, false, 145));
                right.insert(0, dummy_aln_score(1, 350, 500, true, 150));
            }
            if i % 3 == 2 {
                right[0].score += 1;
            }
            alignments.extend([left, right]);
        }
        let mut serial = alignments.clone();
        let mut ties = Vec::new();
        rerank_with_ties(&reads, &mut serial, &cfg, 5, |tie| ties.push(tie));
        for tie in ties {
            tie.cap_mapq(&mut serial);
        }
        for tie in rerank_batch(&reads, &mut alignments, &cfg, 5) {
            tie.cap_mapq(&mut alignments);
        }

        let placement_and_scores = |alignments: &[Vec<Alignment>]| {
            alignments
                .iter()
                .map(|alns| {
                    alns.iter()
                        .map(|a| (a.ref_id, a.ref_start, a.score, a.mapq))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(
            placement_and_scores(&alignments),
            placement_and_scores(&serial)
        );
    }
}

#[test]
fn pair_is_concordant_respects_3sigma() {
    let mut cfg = PairedConfig::default();
    cfg.insert_mean = 500;
    cfg.insert_sd = 100;
    cfg.estimator_locked = true;
    // In-window: TLEN 600
    let a = MatePrimaryScored {
        ref_id: 0,
        ref_start: 0,
        ref_end: 150,
        is_rev: false,
        score: 100,
    };
    let b = MatePrimaryScored {
        ref_id: 0,
        ref_start: 450,
        ref_end: 600,
        is_rev: true,
        score: 100,
    };
    assert!(pair_is_concordant(&a, &b, &cfg));
    // Out of window: TLEN 1000 (5σ)
    let b_far = MatePrimaryScored {
        ref_start: 850,
        ref_end: 1000,
        ..b
    };
    assert!(!pair_is_concordant(&a, &b_far, &cfg));
    // Cross-chr
    let b_chr = MatePrimaryScored { ref_id: 1, ..b };
    assert!(!pair_is_concordant(&a, &b_chr, &cfg));
    // Wrong orientation (RR)
    let b_rr = MatePrimaryScored { is_rev: false, ..b };
    assert!(!pair_is_concordant(&a, &b_rr, &cfg));
}

#[test]
fn concordance_window_falls_back_to_min_max_during_bootstrap() {
    let mut cfg = PairedConfig::default();
    cfg.insert_min = 0;
    cfg.insert_max = 1000;
    cfg.insert_mean = 200;
    cfg.insert_sd = 50;
    cfg.estimator_locked = false;
    let (lo, hi) = concordance_window(&cfg);
    assert_eq!((lo, hi), (0, 1000));

    cfg.insert_mean = 570;
    cfg.insert_sd = 155;
    cfg.estimator_locked = true;
    let (lo, hi) = concordance_window(&cfg);
    assert_eq!((lo, hi), (570 - 3 * 155, 570 + 3 * 155));
}

#[test]
fn proper_pair_window_uses_5sigma_after_lock() {
    let mut cfg = PairedConfig::default();
    cfg.insert_mean = 570;
    cfg.insert_sd = 155;
    cfg.estimator_locked = true;
    let (lo, hi) = proper_pair_window(&cfg);
    assert_eq!((lo, hi), (0, 570 + 5 * 155));
    // Bootstrap fallback is still [insert_min, insert_max].
    cfg.estimator_locked = false;
    cfg.insert_min = 0;
    cfg.insert_max = 1000;
    assert_eq!(proper_pair_window(&cfg), (0, 1000));
}

#[test]
fn classify_pair_marks_out_of_5sigma_pair_improper_after_lock() {
    let mut cfg = PairedConfig::default();
    cfg.mode = IngestMode::TwoFile;
    cfg.insert_mean = 500;
    cfg.insert_sd = 100;
    cfg.insert_min = 0;
    cfg.insert_max = 5_000; // legacy field set wide on purpose
    cfg.estimator_locked = true;

    // TLEN 1100 = 6 σ from mean = 500
    let p1 = MatePrimary {
        ref_id: 0,
        ref_start: 0,
        ref_end: 150,
        is_rev: false,
    };
    let p2 = MatePrimary {
        ref_id: 0,
        ref_start: 950,
        ref_end: 1100,
        is_rev: true,
    };
    let (proper, _, _) = classify_pair(&p1, &p2, &cfg);
    assert!(
        !proper,
        "TLEN 1100 = 6 σ from mean 500 must be classified discordant post-lock"
    );

    // TLEN 900 = 4 σ → inside 5 σ → proper.
    let p2_in = MatePrimary {
        ref_id: 0,
        ref_start: 750,
        ref_end: 900,
        is_rev: true,
    };
    let (proper_in, _, _) = classify_pair(&p1, &p2_in, &cfg);
    assert!(proper_in, "TLEN 900 = 4 σ from mean must stay proper");
}

#[test]
fn discordant_first_candidate_does_not_hide_equal_joint_score() {
    let cfg = PairedConfig {
        mode: IngestMode::TwoFile,
        ..Default::default()
    };
    let reads = [dummy_read("r", PairRole::R1), dummy_read("r", PairRole::R2)];
    let mut alns = [
        vec![
            dummy_aln_score(1, 100, 250, false, 150),
            dummy_aln_score(0, 100, 250, false, 120),
        ],
        vec![dummy_aln_score(0, 350, 500, true, 150)],
    ];
    for tie in rerank_batch(&reads, &mut alns, &cfg, 2) {
        tie.cap_mapq(&mut alns);
    }
    assert_eq!(alns[0][0].ref_id, 1);
    assert_eq!(alns[0][0].mapq, 0);
    assert_eq!(alns[1][0].mapq, 60);
}
