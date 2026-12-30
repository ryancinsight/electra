//! Round-7 bug hunt regression tests for `electra-board` (`R7-4`, `R7-5`, `R7-11`).

use electra_board::board::{Board, LayerId, NetClassKind, Pad, Track, Via, ViaKind};
use electra_board::dfm::{PadObstacle, resolve_diagonal_via_clearance_with_obstacles};
use electra_board::fabrication::kicad_cli::{DrcDefectCount, parse_drc_json};
use electra_board::geom::{GridSpec, Nm, Point};

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

/// R7-4 (#367): `parse_drc_json` must fail closed on empty/error/wrong-typed schemas and exclude
/// `exclusion`/`ignore` entries from `defect_counts`.
#[test]
fn r7_4_drc_json_fail_closed_and_exclusion_filtering() {
    for bad in [
        "{}",
        r#"{"error":"kicad-cli failed"}"#,
        r#"{"violations":"none","unconnected_items":[]}"#,
        r#"{"violations":{},"unconnected_items":[]}"#,
        r#"{"violations":-1,"unconnected_items":[]}"#,
        r#"{"violations":null,"unconnected_items":[]}"#,
        r#"{"violations":[],"unconnected_items":"bad"}"#,
        r#"{"violations":[],"unconnected_items":[],"warnings":"oops"}"#,
    ] {
        let rep = parse_drc_json(bad);
        assert!(
            !rep.passes(),
            "invalid/unrecognized DRC JSON {bad:?} must fail closed, not pass"
        );
        assert_eq!(rep.violations, 1, "bad={bad:?}");
        assert_eq!(
            rep.defect_counts,
            vec![DrcDefectCount {
                kind: "drc_json_parse_error".into(),
                count: 1,
            }],
            "bad={bad:?}"
        );
    }

    // Exclusions and ignores must NOT pollute `defect_counts` or count as violations/warnings.
    let waived = r#"{
        "violations": [
            {"severity": "exclusion", "type": "clearance"},
            {"severity": "ignore", "type": "silk_overlap"}
        ],
        "unconnected_items": [],
        "warnings": []
    }"#;
    let rep = parse_drc_json(waived);
    assert!(rep.passes());
    assert_eq!(rep.violations, 0);
    assert_eq!(rep.warnings, 0);
    assert!(
        rep.defect_counts.is_empty(),
        "excluded/ignored items must not appear in defect_counts: {:?}",
        rep.defect_counts
    );
}

/// R7-5 (#367): `resolve_diagonal_via_clearance_with_obstacles` must enforce pad copper radius
/// (`PadObstacle.radius`), rejecting candidate L-bends that pass within `half + radius + mc`.
#[test]
fn r7_5_diagonal_via_clearance_respects_pad_copper_radius() {
    let mut b = Board::new(());
    let n0 = b.add_net("A", NetClassKind::Signal);
    let n1 = b.add_net("B", NetClassKind::Signal);

    // Diagonal track on Net A from (0, 0) to (2, 2), width 0.2 mm (half = 0.1 mm).
    b.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(2.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n0,
    });
    // Foreign via at (1, 1) triggers L-bend candidates c1 = (2, 0) and c2 = (0, 2).
    b.vias.push(Via {
        pos: pt(1.0, 1.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.45),
        net: n1,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    // Large foreign pads centered 0.5 mm away from c1 and c2, with radius 0.6 mm:
    // centre clearance (0.5 - 0.1 = 0.4 mm >= 0.2 mm) looks safe if radius is ignored,
    // but actual copper-edge gap is 0.5 - 0.1 - 0.6 = -0.2 mm (DIRECT SHORT!).
    let p1 = pt(2.5, 0.0);
    let p2 = pt(0.0, 2.5);
    for p in [p1, p2] {
        b.add_pad(Pad {
            pos: p,
            layers: vec![LayerId(0)],
            net: Some(n1),
        });
    }
    let obstacles = vec![
        PadObstacle {
            pos: p1,
            radius: Nm::from_mm(0.6),
            net: Some(n1),
        },
        PadObstacle {
            pos: p2,
            radius: Nm::from_mm(0.6),
            net: Some(n1),
        },
    ];

    let replaced =
        resolve_diagonal_via_clearance_with_obstacles(&mut b, &obstacles, Nm::from_mm(0.2));
    assert_eq!(
        replaced, 0,
        "must reject L-bend candidates that short into foreign pad copper radius"
    );
}

/// R7-11 (#368): `GridSpec::cell_of` must not panic on empty grids (`nx == 0` / `ny == 0`) or
/// zero pitch.
#[test]
fn r7_11_grid_cell_of_empty_and_zero_pitch_safe() {
    let empty_x = GridSpec {
        nx: 0,
        ny: 4,
        nlayers: 2,
        pitch: Nm::from_mm(0.5),
        origin: Point::default(),
    };
    assert_eq!(empty_x.cell_of(pt(1.0, 1.0)), (0, 0));

    let empty_y = GridSpec {
        nx: 4,
        ny: 0,
        nlayers: 2,
        pitch: Nm::from_mm(0.5),
        origin: Point::default(),
    };
    assert_eq!(empty_y.cell_of(pt(1.0, 1.0)), (0, 0));

    let zero_pitch = GridSpec {
        nx: 4,
        ny: 4,
        nlayers: 2,
        pitch: Nm(0),
        origin: Point::default(),
    };
    assert_eq!(zero_pitch.cell_of(pt(1.0, 1.0)), (0, 0));
}
