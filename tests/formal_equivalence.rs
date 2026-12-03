use kira_ls_aligner::alignment::{AlignmentConfig, wfa::WfaAlignment, wfa_result_to_alignment};
use kira_ls_aligner::types::{CigarKind, CigarOp};
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

#[path = "formal_equivalence/alignment.rs"]
mod alignment;
#[path = "formal_equivalence/foundations.rs"]
mod foundations;
#[path = "formal_equivalence/optimizations.rs"]
mod optimizations;

struct Oracle {
    child: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
    cases: usize,
}

impl Oracle {
    fn start() -> Self {
        let exe = std::env::var_os("KIRA_FORMAL_ORACLE")
            .expect("set KIRA_FORMAL_ORACLE to the Lake-built executable");
        let mut child = Command::new(exe)
            .args(["--max-length", "1024"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .expect("start Lean oracle");
        let input = child.stdin.take().unwrap();
        let output = BufReader::new(child.stdout.take().unwrap());
        Self {
            child,
            input,
            output,
            cases: 0,
        }
    }

    fn request(&mut self, request: &Value) -> Value {
        writeln!(self.input, "{request}").unwrap();
        self.input.flush().unwrap();
        let mut line = String::new();
        assert!(
            self.output.read_line(&mut line).unwrap() > 0,
            "oracle stopped on {request}"
        );
        self.cases += 1;
        serde_json::from_str(&line).expect("JSON response")
    }

    fn call(&mut self, request: Value) -> Value {
        self.request(&request)
            .get("ok")
            .unwrap_or_else(|| panic!("oracle rejected {request}"))
            .clone()
    }

    fn check(&mut self, request: Value, expected: Value) {
        assert_eq!(self.request(&request), json!({"ok":expected}), "{request}");
    }
}

impl Drop for Oracle {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

#[test]
#[ignore = "requires the compiled Lean oracle; required by formal CI"]
fn differential() {
    let mut oracle = Oracle::start();
    let expensive_gap: Value =
        serde_json::from_str(include_str!("fixtures/formal/unaffordable-gap.json")).unwrap();
    let trace = oracle.call(expensive_gap);
    assert_eq!(
        (trace["score"].as_i64(), trace["loss"].as_i64()),
        (Some(-1), Some(2))
    );
    foundations::check(&mut oracle);
    alignment::check(&mut oracle);
    optimizations::check(&mut oracle);
    for request in [
        json!({"op":"undefined"}),
        json!({"op":"md_nm","query":"A","reference":"A","cigar":"9M"}),
    ] {
        assert!(oracle.request(&request)["error"].is_string());
    }
    println!("completed {} Lean oracle requests", oracle.cases);
}

#[test]
fn wfa_conversion_checks_half_open_endpoints() {
    let cfg = AlignmentConfig {
        match_score: 1,
        mismatch: 4,
        gap_open: 6,
        gap_extend: 1,
        bandwidth: 16,
        xdrop: 0,
        clip_penalty: 5,
    };
    let convert = |q: &[u8], end, global, kind, len, cfg| {
        wfa_result_to_alignment(
            q,
            &[b'A'; 16],
            global,
            0,
            WfaAlignment {
                score: 0,
                cigar: vec![CigarOp { op: kind, len }],
                text_start: 10,
                text_end: end,
            },
            cfg,
            false,
        )
    };
    let split = WfaAlignment {
        score: 0,
        text_start: 0,
        text_end: 0,
        cigar: vec![
            CigarOp {
                op: CigarKind::Ins,
                len: 1
            };
            2
        ],
    };
    assert!(wfa_result_to_alignment(b"AA", b"", 0, 0, split, cfg, false).is_none());
    let m = CigarKind::Match;
    assert!(convert(b"AAAA", 15, 0, m, 4, cfg).is_none());
    let valid = convert(b"AAAA", 14, 3, m, 4, cfg).unwrap();
    assert_eq!(
        (valid.ref_start, valid.ref_end, valid.as_score),
        (13, 17, 4)
    );
    assert!(convert(b"AAAA", 14, usize::MAX, m, 4, cfg).is_none());
    assert!(convert(b"AAAA", 14, u32::MAX as usize, m, 4, cfg).is_none());
    assert!(convert(b"AAAA", 10, 0, CigarKind::SoftClip, 4, cfg).is_none());
    assert!(convert(b"", 14, 0, CigarKind::Skipped, 4, cfg).is_none());
    assert!(convert(b"", 10, 0, m, 0, cfg).is_none());
    assert!(
        convert(
            b"AA",
            12,
            0,
            m,
            2,
            AlignmentConfig {
                match_score: i32::MAX,
                ..cfg
            }
        )
        .is_none()
    );
}

#[test]
fn unaffordable_gap_open_keeps_representable_substitution() {
    use kira_ls_aligner::alignment::wfa::{WfaOptions, wfa_align_scored, wfa_score_only_scored};
    let cfg = AlignmentConfig {
        match_score: 1,
        mismatch: 1,
        gap_open: i32::MAX,
        gap_extend: 3,
        bandwidth: 16,
        xdrop: 0,
        clip_penalty: 5,
    };
    let opts = WfaOptions::exact(2);
    assert_eq!(wfa_align_scored(b"A", b"C", cfg, opts).unwrap().score, 2);
    assert_eq!(wfa_score_only_scored(b"A", b"C", cfg, opts), Some(-1));
    assert!(wfa_align_scored(b"A", b"A", cfg, WfaOptions::exact(-1)).is_none());
}
