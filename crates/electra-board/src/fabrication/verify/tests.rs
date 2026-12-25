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
            grid_nm: EXCELLON_TICK_NM,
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
            grid_nm: EXCELLON_TICK_NM,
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
