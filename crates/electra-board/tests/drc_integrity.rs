//! Corrupt or ambiguous KiCad output cannot establish a clean board.
use electra_board::fabrication::kicad_cli::parse_drc_json;

fn reject(text: &str) {
    let report = parse_drc_json(text);
    assert!(!report.passes(), "{text:?}");
    assert_eq!(report.raw_json, text);
    assert_eq!(report.defect_counts[0].kind, "drc_json_parse_error");
}

#[test]
fn conflicts_in_counts_or_decoded_object_keys_fail_closed() {
    for text in [
        r#"{"violations":[],"violation_count":1}"#,
        r#"{"unconnected":1,"unconnected_items":[]}"#,
        r#"{"violations":[],"violations":[{"severity":"error"}]}"#,
        r#"{"violations":[{"severity":"warning","sever\u0069ty":"error"}]}"#,
        r#"{"violations":0,"message":"\u+041"}"#,
        "{\"violations\":[],\"comment\":\"line\nbreak\"}",
    ] {
        reject(text);
    }
    let report =
        parse_drc_json(r#"{"violation_count":0,"unconnected":0,"warnings":2,"pos":-1.2e-6}"#);
    assert!(report.passes());
    assert_eq!(report.warnings, 2);
}

#[test]
fn counts_are_exact_integers_under_json_number_syntax() {
    for token in [
        "00",
        "-00",
        "0.",
        "0.e2",
        "1e-400",
        "-1e-400",
        "0.0000000000000000000000001",
        "1.00000000000000001",
        "9007199254740993",
    ] {
        reject(&format!("{{\"violations\":{token}}}"));
    }
    for (token, expected) in [("-0", 0), ("0e999", 0), ("1.20e+2", 120), ("30e-1", 3)] {
        let r = parse_drc_json(&format!("{{\"violations\":{token}}}"));
        assert_eq!(r.violations, expected, "{token}");
        assert!(r.defect_counts.is_empty());
    }
}

#[test]
fn failed_drc_preserves_the_board_and_prior_report() {
    use electra_board::fabrication::kicad_cli::{DrcOptions, KiCadCli};
    use std::fs;
    let dir = std::env::temp_dir().join(format!("electra-drc-preserve-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let pcb = dir.join("input.kicad_pcb");
    let out = dir.join("report.json");
    let board = "(kicad_pcb (version 20240108) (generator pcbnew))";
    let before = r#"{"violations":[{"severity":"error","type":"clearance"}]}"#;
    fs::write(&pcb, board).unwrap();
    fs::write(&out, before).unwrap();
    let unavailable = KiCadCli::with_path(dir.join("absent-kicad-cli"));
    let invalid = DrcOptions {
        refill_zones: false,
        save_board: true,
    };
    let rejected = unavailable.drc_to_with_options(&pcb, &out, invalid);
    let prior = fs::read_to_string(&out);
    let failed = unavailable.drc_to(&pcb, &out);
    let after = fs::read_to_string(&out);
    let alias = unavailable.drc_to(&pcb, &pcb);
    let input = fs::read_to_string(&pcb);
    let files = fs::read_dir(&dir).unwrap().count();
    fs::remove_dir_all(&dir).unwrap();
    assert!(rejected.is_err() && failed.is_err() && alias.is_err());
    assert_eq!(prior.unwrap(), before);
    assert_eq!(after.unwrap(), before);
    assert_eq!(input.unwrap(), board);
    assert_eq!(files, 2);
}
