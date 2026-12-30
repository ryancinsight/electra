use super::*;
use crate::fabrication::{CopperFeature, Hole, Pad};

#[test]
fn layer_map_requires_one_distinct_gerber_per_row() {
    let map = vec![
        (1, "F.Cu".to_owned(), "front.gbr".to_owned()),
        (2, "B.Cu".to_owned(), "front.gbr".to_owned()),
    ];
    let files = vec![(1, "front.gbr")];
    assert!(!layer_bindings_match(&map, &files));
}

#[test]
fn one_output_record_cannot_satisfy_duplicate_source_records() {
    let point = Point::new(2_000_000, 3_000_000);
    let pad = Pad {
        layer: "F.Cu".into(),
        reference: "J1".into(),
        number: "1".into(),
        net: "N1".into(),
        position: point,
    };
    let hole = Hole {
        plating: Plating::Plated,
        position: point,
        diameter_nm: 400_000,
    };
    let expected = BoardSnapshot {
        grid_nm: 1,
        layers: vec!["F.Cu".to_owned()],
        components: Vec::new(),
        pads: vec![pad.clone(), pad],
        holes: vec![hole.clone(), hole],
        features: Vec::new(),
        edges: Vec::new(),
    };
    let package = Package {
        summary: PackageSummary {
            copper_layers: vec!["F.Cu".to_owned()],
            pad_count: 1,
            plated_hole_count: 1,
            non_plated_hole_count: 0,
            bom_designator_count: 0,
            placement_count: 0,
            grid_nm: Nm(EXCELLON_TICK_NM),
        },
        pads: vec![(
            "F.Cu".into(),
            gerber::GerberPad {
                reference: "J1".into(),
                number: "1".into(),
                net: "N1".into(),
                position: board_point(point),
            },
        )],
        features: Vec::new(),
        holes: vec![excellon::DrillHit {
            plating: Plating::Plated,
            position: board_point(point),
            diameter_nm: 400_000,
        }],
        outline: Vec::new(),
        placements: Vec::new(),
        bom: Vec::new(),
    };
    let mut differences = Vec::new();
    compare_pads(&package, &expected, &mut differences);
    compare_holes(&package, &expected, &mut differences);
    assert_eq!(differences.len(), 4);
}

#[test]
fn unmatched_output_feature_is_rejected() {
    let point = Point::new(2_000_000, 3_000_000);
    let expected = BoardSnapshot {
        grid_nm: 1,
        layers: vec!["F.Cu".to_owned()],
        components: Vec::new(),
        pads: Vec::new(),
        holes: Vec::new(),
        features: vec![CopperFeature {
            layer: "F.Cu".into(),
            net: "N1".into(),
            position: point,
        }],
        edges: Vec::new(),
    };
    let mut package = Package {
        summary: PackageSummary {
            copper_layers: vec!["F.Cu".to_owned()],
            pad_count: 0,
            plated_hole_count: 0,
            non_plated_hole_count: 0,
            bom_designator_count: 0,
            placement_count: 0,
            grid_nm: Nm(EXCELLON_TICK_NM),
        },
        pads: Vec::new(),
        features: vec![("F.Cu".into(), "N1".into(), board_point(point))],
        holes: Vec::new(),
        outline: Vec::new(),
        placements: Vec::new(),
        bom: Vec::new(),
    };
    package.features.push((
        "F.Cu".into(),
        "N2".into(),
        Point::new(point.x_nm + 1_000, -point.y_nm),
    ));
    let mut differences = Vec::new();
    compare_features(&package, &expected, &mut differences);
    assert_eq!(differences, ["routed feature count 2 != 1"]);
}

#[test]
fn rejects_unrepresentable_board_coordinate() {
    let mut snapshot = BoardSnapshot {
        grid_nm: 1,
        layers: vec!["F.Cu".to_owned()],
        components: Vec::new(),
        pads: Vec::new(),
        holes: Vec::new(),
        features: Vec::new(),
        edges: Vec::new(),
    };
    snapshot.features.push(CopperFeature {
        layer: "F.Cu".into(),
        net: "N1".into(),
        position: Point::new(0, i64::MIN),
    });
    assert!(matches!(
        validate_board_coordinates(&snapshot),
        Err(FabricationError::Invalid { .. })
    ));
}

/// A board can store −90° where the placement file says 270°.
#[test]
fn rotations_compare_as_directions() {
    let turn = 3_600_000;
    for (actual, expected) in [
        (2_700_000, -900_000),
        (0, turn),
        (turn - 1, 0),
        (-1, 0),
        (1_800_000, -1_800_000),
        (1, 0),
    ] {
        assert!(same_rotation(actual, expected), "{actual} {expected}");
        assert!(same_rotation(expected, actual), "{actual} {expected}");
    }
    for (actual, expected) in [(2, 0), (900_000, -900_000), (turn - 2, 0)] {
        assert!(!same_rotation(actual, expected), "{actual} {expected}");
    }
    assert!(!same_rotation(i64::MIN, i64::MAX));
}

#[test]
fn r6_5_bipartite_matching_handles_features_within_two_ticks() {
    // Expected holes at x=1500, x=0 (in adversarial order); actual hits at x=800, x=2200.
    // Tick = 1000 nm: 1500 is within 1000 of BOTH 800 and 2200; 0 is only within 1000 of 800.
    // Greedy matching steals 800 for 1500 and fails on 0; bipartite matching finds the perfect match.
    let expected = BoardSnapshot {
        grid_nm: 1,
        layers: vec!["F.Cu".to_owned()],
        components: Vec::new(),
        pads: vec![
            Pad {
                layer: "F.Cu".into(),
                reference: "J1".into(),
                number: "1".into(),
                net: "N1".into(),
                position: Point::new(2, 0),
            },
            Pad {
                layer: "F.Cu".into(),
                reference: "J1".into(),
                number: "1".into(),
                net: "N1".into(),
                position: Point::new(0, 0),
            },
        ],
        holes: vec![
            Hole {
                plating: Plating::Plated,
                position: Point::new(1_500, 0),
                diameter_nm: 400_000,
            },
            Hole {
                plating: Plating::Plated,
                position: Point::new(0, 0),
                diameter_nm: 400_000,
            },
        ],
        features: vec![
            CopperFeature {
                layer: "F.Cu".into(),
                net: "N1".into(),
                position: Point::new(2, 0),
            },
            CopperFeature {
                layer: "F.Cu".into(),
                net: "N1".into(),
                position: Point::new(0, 0),
            },
        ],
        edges: vec![
            Segment::new(Point::new(2, 0), Point::new(2, 10)),
            Segment::new(Point::new(0, 0), Point::new(0, 10)),
        ],
    };
    let package = Package {
        summary: PackageSummary {
            copper_layers: vec!["F.Cu".to_owned()],
            pad_count: 2,
            plated_hole_count: 2,
            non_plated_hole_count: 0,
            bom_designator_count: 0,
            placement_count: 0,
            grid_nm: Nm(EXCELLON_TICK_NM),
        },
        pads: vec![
            (
                "F.Cu".into(),
                gerber::GerberPad {
                    reference: "J1".into(),
                    number: "1".into(),
                    net: "N1".into(),
                    position: board_point(Point::new(1, 0)),
                },
            ),
            (
                "F.Cu".into(),
                gerber::GerberPad {
                    reference: "J1".into(),
                    number: "1".into(),
                    net: "N1".into(),
                    position: board_point(Point::new(3, 0)),
                },
            ),
        ],
        features: vec![
            ("F.Cu".into(), "N1".into(), board_point(Point::new(1, 0))),
            ("F.Cu".into(), "N1".into(), board_point(Point::new(3, 0))),
        ],
        holes: vec![
            excellon::DrillHit {
                plating: Plating::Plated,
                position: board_point(Point::new(800, 0)),
                diameter_nm: 400_000,
            },
            excellon::DrillHit {
                plating: Plating::Plated,
                position: board_point(Point::new(2_200, 0)),
                diameter_nm: 400_000,
            },
        ],
        outline: vec![
            Segment::new(
                board_point(Point::new(1, 0)),
                board_point(Point::new(1, 10)),
            ),
            Segment::new(
                board_point(Point::new(3, 0)),
                board_point(Point::new(3, 10)),
            ),
        ],
        placements: Vec::new(),
        bom: Vec::new(),
    };
    let mut differences = Vec::new();
    compare_pads(&package, &expected, &mut differences);
    compare_holes(&package, &expected, &mut differences);
    compare_outline(&package, &expected, &mut differences);
    compare_features(&package, &expected, &mut differences);
    assert!(
        differences.is_empty(),
        "expected perfect bipartite matches, got {differences:?}"
    );
}

#[test]
fn r6_5_read_layer_map_rejects_empty_header_only_and_duplicate_layers() {
    let dir = std::env::temp_dir().join(format!("electra_r6_5_lmap_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    for bad in [
        "Index,Layer,File\n",
        "Index,Layer,File\n1,,front.gbr\n",
        "Index,Layer,File\n1,F.Cu,\n",
        "Index,Layer,File\n1,F.Cu,front.gbr\n2,F.Cu,back.gbr\n",
    ] {
        std::fs::write(dir.join("layer-map.csv"), bad).unwrap();
        assert!(
            matches!(read_layer_map(&dir), Err(FabricationError::Invalid { .. })),
            "expected error for layer-map.csv:\n{bad}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
