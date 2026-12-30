//! Round-12 bug hunt regression tests for `electra-board` (`R12-12`, `R12-13`, `R12-14`, `R12-24`, `R12-25`).

use electra_board::board::LayerId;
use electra_board::fabrication::kicad_cli::cli::locate_on_path;
use electra_board::fabrication::kicad_cli::drc::parse_drc_json;
use electra_board::fabrication::{DrcDefectCount, fabrication_readiness, is_exact_footprint};
use electra_board::geom::{Nm, Point};
use electra_board::place::{Component, FootprintDef, PadDef, Role};
use std::time::Instant;

/// R12-12: `parse_drc_json` must scale linearly O(N) on large JSON strings rather than O(N^2).
#[test]
fn r12_12_parse_drc_json_scales_linearly_on_large_payload() {
    let big_desc = "x".repeat(200_000);
    let json = format!(
        r#"{{"violations":[{{"severity":"error","type":"clearance","description":"{big_desc}"}}],"unconnected_items":[]}}"#
    );
    let start = Instant::now();
    let report = parse_drc_json(&json);
    let elapsed = start.elapsed();
    assert_eq!(report.violations, 1);
    assert_eq!(report.unconnected_items, 0);
    assert!(!report.passes());
    assert!(
        elapsed.as_millis() < 200,
        "200 KB DRC JSON should parse in O(N) time (<200 ms even in debug), took {elapsed:?}"
    );

    // Multi-byte UTF-8, escape sequences, and UTF-16 surrogate pairs inside strings.
    let utf8_json = r#"{"violations":[{"severity":"error","type":"caf\u00e9_\uD83D\uDE00_Ω_check","description":"a\"b\\c\nΩ→✓"}],"unconnected_items":[]}"#;
    let r2 = parse_drc_json(utf8_json);
    assert_eq!(r2.violations, 1);
    assert_eq!(
        r2.defect_counts,
        vec![DrcDefectCount {
            kind: "café_😀_Ω_check".into(),
            count: 1,
        }]
    );

    // Lone / unpaired UTF-16 surrogates must fail closed as malformed JSON.
    for bad_surrogate in [
        r#"{"violations":[{"severity":"error","type":"\uD800"}],"unconnected_items":[]}"#,
        r#"{"violations":[{"severity":"error","type":"\uDC00"}],"unconnected_items":[]}"#,
        r#"{"violations":[{"severity":"error","type":"\uD83D\u0041"}],"unconnected_items":[]}"#,
    ] {
        let r_bad = parse_drc_json(bad_surrogate);
        assert!(
            !r_bad.passes(),
            "lone surrogate {bad_surrogate} must fail closed"
        );
        assert_eq!(r_bad.defect_counts[0].kind, "drc_json_parse_error");
    }
}

/// R12-13: `unconnected_items[]` honors `"severity": "exclusion" | "ignore" | "warning"`.
#[test]
fn r12_13_drc_unconnected_items_respects_exclusion_ignore_and_warning() {
    let json = r#"{
        "violations": [],
        "unconnected_items": [
            {"severity": "exclusion", "type": "unconnected_items"},
            {"severity": "ignore", "type": "unconnected_items"},
            {"severity": "warning", "type": "unconnected_warn"}
        ]
    }"#;
    let r = parse_drc_json(json);
    assert_eq!(r.violations, 0);
    assert_eq!(r.unconnected_items, 0);
    assert_eq!(r.warnings, 1);
    assert!(r.passes());
    assert_eq!(
        r.defect_counts,
        vec![DrcDefectCount {
            kind: "unconnected_warn".into(),
            count: 1,
        }]
    );

    // A real error (or omitted severity) still fails closed.
    let json_err = r#"{
        "violations": [],
        "unconnected_items": [
            {"severity": "exclusion", "type": "unconnected_items"},
            {"severity": "error", "type": "unconnected_items"}
        ]
    }"#;
    let r_err = parse_drc_json(json_err);
    assert_eq!(r_err.unconnected_items, 1);
    assert!(!r_err.passes());
}

/// R12-24: `parse_drc_json` accounts for KiCad 8/9/10 `schematic_parity[]` hard errors.
#[test]
fn r12_24_drc_schematic_parity_fails_passes_and_respects_exclusions() {
    let json_fail = r#"{
        "violations": [],
        "unconnected_items": [],
        "schematic_parity": [
            {"severity": "error", "type": "missing_footprint"}
        ]
    }"#;
    let r_fail = parse_drc_json(json_fail);
    assert_eq!(r_fail.violations, 0);
    assert_eq!(r_fail.unconnected_items, 0);
    assert_eq!(r_fail.schematic_parity, 1);
    assert!(
        !r_fail.passes(),
        "schematic_parity error must make passes() == false"
    );

    let json_excl = r#"{
        "violations": [],
        "unconnected_items": [],
        "schematic_parity": [
            {"severity": "exclusion", "type": "extra_footprint"},
            {"severity": "ignore", "type": "extra_footprint"},
            {"severity": "warning", "type": "value_mismatch"}
        ]
    }"#;
    let r_excl = parse_drc_json(json_excl);
    assert_eq!(r_excl.schematic_parity, 0);
    assert_eq!(r_excl.warnings, 1);
    assert!(r_excl.passes());

    // Malformed schematic_parity and out-of-range float counts (e.g. 1e300) must fail closed
    // without integer-overflow panics.
    for malformed in [
        r#"{"violations":[],"schematic_parity":"oops"}"#,
        r#"{"violations":[],"schematic_parity":-1}"#,
        r#"{"violations":[],"schematic_parity":1.5}"#,
        r#"{"violations":[],"schematic_parity":1e300}"#,
        r#"{"violations":[{"severity":"warning","type":"w"}],"warnings":1e300}"#,
    ] {
        let r_bad = parse_drc_json(malformed);
        assert!(
            !r_bad.passes(),
            "malformed payload {malformed} must fail closed"
        );
        assert_eq!(r_bad.defect_counts[0].kind, "drc_json_parse_error");
    }
}

/// R12-14: `fabrication_readiness` does not panic on out-of-bounds `c.fp`, and
/// `is_exact_footprint` checks `pad_names.len() == pads.len()`.
#[test]
fn r12_14_fabrication_readiness_bounds_and_pad_name_length() {
    let pad = PadDef {
        offset: Point::default(),
        size: (Nm(500_000), Nm(500_000)),
        layers: vec![LayerId(0)],
        power_pin: false,
    };
    let partial_fp = FootprintDef::new(
        "PARTIAL",
        (Nm(2_000_000), Nm(2_000_000)),
        Role::Passive,
        vec![pad.clone(), pad.clone()],
    )
    .with_pad_names(vec!["1".into()]);
    assert!(
        !is_exact_footprint(&partial_fp),
        "mismatched pad_names.len() != pads.len() must not be considered exact"
    );

    let exact_fp = FootprintDef::new(
        "EXACT",
        (Nm(2_000_000), Nm(2_000_000)),
        Role::Passive,
        vec![pad.clone(), pad],
    )
    .with_pad_names(vec!["1".into(), "2".into()]);
    assert!(is_exact_footprint(&exact_fp));

    let lib = vec![exact_fp, partial_fp];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![None, None],
            refdes: "R1".into(),
            ..Default::default()
        },
        Component {
            fp: 1,
            nets: vec![None, None],
            refdes: "R_PARTIAL".into(),
            ..Default::default()
        },
        Component {
            fp: 99,
            nets: vec![None, None],
            refdes: "R_OOB".into(),
            ..Default::default()
        },
    ];
    let readiness = fabrication_readiness(&comps, &lib);
    assert_eq!(readiness.exact, 1);
    assert_eq!(readiness.abstraction, 2);
    assert!(!readiness.ready);
    assert_eq!(readiness.abstraction_footprints.len(), 2);
}

/// R12-25: `locate_on_path` rejects empty names, missing binaries, and directories on PATH.
#[test]
fn r12_25_locate_on_path_ignores_directories_and_non_executables() {
    assert!(locate_on_path("").is_none());
    assert!(locate_on_path("electra_definitely_missing_binary_r12_25").is_none());
    #[cfg(unix)]
    {
        if let Some(found) = locate_on_path("sh") {
            assert!(found.is_file(), "located binary must be a regular file");
        }
        // Verify directory entry inside current PATH cannot match `locate_on_path`.
        if let Some(path_os) = std::env::var_os("PATH") {
            for entry in std::env::split_paths(&path_os) {
                if let Ok(rd) = std::fs::read_dir(&entry)
                    && let Some(sub) = rd
                        .flatten()
                        .find(|e| e.file_type().is_ok_and(|t| t.is_dir()))
                    && let Some(name) = sub.file_name().to_str()
                {
                    if let Some(hit) = locate_on_path(name) {
                        assert!(
                            hit.is_file(),
                            "locate_on_path({name:?}) must never return a directory: {hit:?}"
                        );
                    }
                    break;
                }
            }
        }
    }
}
