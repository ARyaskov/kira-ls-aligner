use super::{Oracle, json};
use kira_ls_aligner::alignment::{
    AlignmentConfig, AnchorSpan, align_in_window, banded_sw_public, ungapped_beaten_by_gap, wfa,
};
use kira_ls_aligner::types::{CigarKind, CigarOp, Strand};

fn config(match_score: i32, mismatch: i32, gap_open: i32, gap_extend: i32) -> AlignmentConfig {
    AlignmentConfig {
        match_score,
        mismatch,
        gap_open,
        gap_extend,
        bandwidth: 64,
        xdrop: 0,
        clip_penalty: 0,
    }
}

fn words(max_len: usize) -> Vec<String> {
    let mut result = vec![String::new()];
    for len in 1..=max_len {
        for word in 0..(1usize << len) {
            result.push(
                (0..len)
                    .map(|bit| if word & (1 << bit) == 0 { 'A' } else { 'C' })
                    .collect(),
            );
        }
    }
    result
}

fn model_cigar(cigar: &str) -> Vec<CigarOp> {
    cigar
        .split_inclusive(|c: char| !c.is_ascii_digit())
        .map(|run| {
            let (len, kind) = run.split_at(run.len() - 1);
            let op = match kind {
                "M" => CigarKind::Match,
                "I" => CigarKind::Ins,
                "D" => CigarKind::Del,
                _ => panic!("unexpected oracle CIGAR operation {kind}"),
            };
            CigarOp {
                len: len.parse().expect("oracle CIGAR run length"),
                op,
            }
        })
        .collect()
}

fn replay(
    query: &[u8],
    reference: &[u8],
    mut q: usize,
    mut r: usize,
    cigar: &[CigarOp],
    cfg: AlignmentConfig,
) -> (usize, usize, i32) {
    let mut score = 0;
    for op in cigar {
        let len = op.len as usize;
        assert!(len > 0);
        match op.op {
            CigarKind::Match => {
                score += query[q..q + len]
                    .iter()
                    .zip(&reference[r..r + len])
                    .map(|(qb, rb)| {
                        if qb == rb {
                            cfg.match_score
                        } else {
                            -cfg.mismatch
                        }
                    })
                    .sum::<i32>();
                q += len;
                r += len;
            }
            CigarKind::Ins => {
                q += len;
                score -= cfg.gap_open + cfg.gap_extend * op.len as i32;
            }
            CigarKind::Del => {
                r += len;
                score -= cfg.gap_open + cfg.gap_extend * op.len as i32;
            }
            _ => panic!("unexpected alignment operation {:?}", op.op),
        }
    }
    assert!(q <= query.len() && r <= reference.len());
    (q, r, score)
}

fn check_band_policies(oracle: &mut Oracle) {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/formal/adaptive-band-loss.json")).unwrap();
    let recenter = std::env::var("KIRA_ADAPTIVE_BAND")
        .ok()
        .and_then(|value| value.parse::<u32>().ok())
        .is_none_or(|value| value != 0);
    let drift = std::env::var("KIRA_ADAPTIVE_MAX_DRIFT")
        .ok()
        .and_then(|value| value.parse::<i32>().ok())
        .filter(|value| *value >= 0)
        .unwrap_or(16);
    let xdrop_override = std::env::var("KIRA_DP_XDROP")
        .ok()
        .and_then(|value| value.parse::<i32>().ok())
        .filter(|value| *value >= 0);
    for case in fixture["cases"].as_array().unwrap() {
        let request = &case["request"];
        let restricted = oracle.call(request.clone());
        assert_eq!(restricted["alignment"]["score"], case["restricted_score"]);
        assert_eq!(restricted["early_abort"], case["early_abort"]);
        let last = restricted["rows"].as_array().unwrap().last().unwrap();
        assert_eq!(last["query_end"], case["last_row"]);
        assert_eq!(last["bounds"], case["last_bounds"]);

        let mut comparison = request.clone();
        comparison
            .as_object_mut()
            .unwrap()
            .extend(case["comparison"].as_object().unwrap().clone());
        let wider = oracle.call(comparison);
        assert_eq!(wider["alignment"]["score"], case["comparison_score"]);
        if let Some(cigar) = case.get("comparison_cigar") {
            assert_eq!(&wider["alignment"]["cigar"], cigar);
        }

        let mut cfg = config(2, 3, 2, 1);
        cfg.bandwidth = request["width"].as_i64().unwrap() as i32;
        cfg.xdrop = request["xdrop"].as_i64().unwrap_or(0) as i32;
        let q = request["query"].as_str().unwrap().as_bytes();
        let r = request["reference"].as_str().unwrap().as_bytes();
        let rust = banded_sw_public(q, r, 0, cfg, i32::MIN);
        let mut public_policy = request.clone();
        public_policy["adaptive"] = json!(recenter);
        public_policy["max_drift"] = json!(drift);
        public_policy["xdrop"] = json!(xdrop_override.unwrap_or(cfg.xdrop));
        let reference = oracle.call(public_policy);
        assert_eq!(reference["alignment"]["score"], rust.score, "{request}");
        assert_eq!(reference["early_abort"], rust.early_abort, "{request}");
        assert_eq!(
            replay(
                q,
                r,
                rust.read_start as usize,
                rust.ref_start as usize,
                &rust.cigar,
                cfg
            ),
            (rust.read_end as usize, rust.ref_end as usize, rust.score),
            "{request}"
        );
    }
}

pub(super) fn check(oracle: &mut Oracle) {
    let maximum_length = std::env::var("KIRA_FORMAL_MAX_LENGTH")
        .ok()
        .map(|length| {
            length
                .parse::<usize>()
                .expect("integer KIRA_FORMAL_MAX_LENGTH")
        })
        .unwrap_or(3);
    assert!(maximum_length <= 5, "exhaustive alphabet limit is 5");
    let cases = words(maximum_length);
    let configs = [config(1, 4, 6, 1), config(2, 3, 2, 1), config(3, 2, 0, 2)];
    let mut wfa_cases = 0;
    let mut wfa_budget_cases = 0;
    let mut sw_cases = 0;
    for query in &cases {
        for reference in &cases {
            for cfg in configs {
                let mut request = json!({
                    "query": query, "reference": reference, "match": cfg.match_score,
                    "mismatch": cfg.mismatch, "open": cfg.gap_open, "extend": cfg.gap_extend,
                });
                for lead in [0, 2] {
                    request["op"] = json!("affine_align");
                    request["max_leading"] = json!(lead);
                    let expected = oracle.call(request.clone())["score"].as_i64().unwrap() as i32;
                    let options = wfa::WfaOptions {
                        max_score: 64,
                        adaptive_drop: None,
                        text_begin_free: lead,
                    };
                    let q = query.as_bytes();
                    let r = reference.as_bytes();
                    let actual = wfa::wfa_align_scored(q, r, cfg, options).expect("ample budget");
                    assert_eq!(
                        replay(q, r, 0, actual.text_start, &actual.cigar, cfg),
                        (q.len(), actual.text_end, expected),
                        "{request}"
                    );
                    assert_eq!(actual.score, cfg.match_score * q.len() as i32 - expected);
                    assert_eq!(
                        wfa::wfa_score_only_scored(q, r, cfg, options),
                        Some(expected)
                    );
                    request["op"] = json!("wfa_score");
                    request["budget"] = json!(actual.score);
                    oracle.check(request.clone(), json!(expected));
                    request["op"] = json!("wfa_compressed");
                    let compressed = oracle.call(request.clone());
                    assert_eq!(compressed["loss"], actual.score, "{request}");
                    assert_eq!(compressed["score"], expected, "{request}");
                    let start = compressed["ref_start"].as_u64().unwrap() as usize;
                    let end = compressed["ref_end"].as_u64().unwrap() as usize;
                    let cigar = model_cigar(compressed["cigar"].as_str().unwrap());
                    assert_eq!(
                        replay(q, r, 0, start, &cigar, cfg),
                        (q.len(), end, expected)
                    );
                    wfa_cases += 1;
                    if actual.score > 0 {
                        let bounded = wfa::WfaOptions {
                            max_score: actual.score - 1,
                            ..options
                        };
                        assert!(wfa::wfa_align_scored(q, r, cfg, bounded).is_none());
                        assert!(wfa::wfa_score_only_scored(q, r, cfg, bounded).is_none());
                        request["budget"] = json!(bounded.max_score);
                        oracle.check(request.clone(), json!(null));
                        request["op"] = json!("wfa_score");
                        oracle.check(request.clone(), json!(null));
                        wfa_budget_cases += 1;
                    }
                }
                let q = query.as_bytes();
                let r = reference.as_bytes();
                let sw = banded_sw_public(q, r, 0, cfg, i32::MIN);
                request["op"] = json!("smith_waterman");
                let expected = oracle.call(request.clone())["score"].as_i64().unwrap();
                assert_eq!(i64::from(sw.score), expected, "{request}");
                assert!(!sw.early_abort);
                assert_eq!(
                    replay(
                        q,
                        r,
                        sw.read_start as usize,
                        sw.ref_start as usize,
                        &sw.cigar,
                        cfg
                    ),
                    (sw.read_end as usize, sw.ref_end as usize, sw.score),
                    "{request}"
                );
                request["op"] = json!("banded_align");
                request["width"] = json!(64);
                assert_eq!(oracle.call(request)["score"].as_i64(), Some(expected));
                sw_cases += 1;
            }
        }
    }
    eprintln!(
        "alignment cases: {wfa_cases} exhaustive WFA, {wfa_budget_cases} below-budget WFA, {sw_cases} exhaustive wide-band SW"
    );

    for (query, reference) in [
        ("", "AAA"),
        ("AAA", ""),
        ("AC", "A"),
        ("A", "AC"),
        ("AAACCC", "AAAGGGCCC"),
    ] {
        let mut request = json!({
            "op": "affine_align", "query": query, "reference": reference, "mode": "global"
        });
        let exact = oracle.call(request.clone());
        request["op"] = json!("wfa_compressed");
        let compressed = oracle.call(request);
        assert_eq!(compressed["score"], exact["score"]);
        assert_eq!(compressed["ref_start"], 0);
        assert_eq!(compressed["ref_end"], reference.len());
        request = json!({
            "op": "wfa_compressed_score", "query": query, "reference": reference, "mode": "global"
        });
        oracle.check(request, exact["score"].clone());
    }
    check_band_policies(oracle);

    oracle.check(
        json!({"op": "affine_score", "matches": 3, "mismatches": 1,
            "inserted": 2, "deleted": 3, "gap_runs": 2}),
        json!({"score": -18, "loss": 24}),
    );
    let cfg = configs[0];
    oracle.check(
        json!({"op": "prefilter_certificate", "mismatches": 1}),
        json!(true),
    );
    let chain = AnchorSpan {
        ref_id: 0,
        read_start: 0,
        read_end: 2,
        ref_start: 0,
        ref_end: 2,
        strand: Strand::Forward,
    };
    assert!(!ungapped_beaten_by_gap(b"AC", b"TC", &chain, 1, cfg));

    let spectral: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/formal/spectral-gap-better.json")).unwrap();
    let request = &spectral["request"];
    let query = request["query"].as_str().unwrap().as_bytes();
    let reference = request["reference"].as_str().unwrap().as_bytes();
    let spectral_config = config(2, 10, 0, 1);
    let placement = align_in_window(query, reference, 0, 0, false, spectral_config, 0).unwrap();
    assert_eq!(
        i64::from(placement.score),
        spectral["spectral_score"].as_i64().unwrap()
    );
    assert_eq!(
        placement.cigar.as_slice(),
        [CigarOp {
            op: CigarKind::Match,
            len: 17
        }]
    );
    assert_eq!(
        oracle.call(request.clone())["score"],
        spectral["optimal_score"]
    );
    let mut certificate = request.clone();
    certificate["op"] = json!("prefilter_certificate");
    certificate["mismatches"] = json!(1);
    oracle.check(certificate, json!(false));

    let band: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/formal/fixed-band-limit.json")).unwrap();
    let narrow = oracle.call(band["restricted_request"].clone());
    assert_eq!(narrow["score"], band["restricted_score"]);
    let full = oracle.call(band["unrestricted_request"].clone());
    assert_eq!(full["score"], band["unrestricted_score"]);

    let pruning: serde_json::Value =
        serde_json::from_str(include_str!("../fixtures/formal/wfa-adaptive-drop.json")).unwrap();
    let mut request = pruning["unpruned_request"].clone();
    let unpruned = oracle.call(request.clone());
    assert_eq!(unpruned["loss"], pruning["unpruned_loss"]);
    let query = request["query"].as_str().unwrap().as_bytes();
    let reference = request["reference"].as_str().unwrap().as_bytes();
    let mut options = wfa::WfaOptions {
        max_score: request["budget"].as_i64().unwrap() as i32,
        adaptive_drop: None,
        text_begin_free: request["max_leading"].as_i64().unwrap() as i32,
    };
    assert_eq!(
        wfa::wfa_align_scored(query, reference, cfg, options)
            .unwrap()
            .score as i64,
        pruning["unpruned_loss"].as_i64().unwrap(),
    );
    options.adaptive_drop = Some(pruning["adaptive_drop"].as_i64().unwrap() as i32);
    assert!(wfa::wfa_align_scored(query, reference, cfg, options).is_none());
    request["adaptive_drop"] = pruning["adaptive_drop"].clone();
    oracle.check(request, pruning["adaptive_result"].clone());
}
