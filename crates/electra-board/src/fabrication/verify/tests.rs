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
        layer: "F.Cu".to_owned(),
        reference: "J1".to_owned(),
        number: "1".to_owned(),
        net: "N1".to_owned(),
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
            "F.Cu".to_owned(),
            gerber::GerberPad {
                reference: "J1".to_owned(),
                number: "1".to_owned(),
                net: "N1".to_owned(),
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
            layer: "F.Cu".to_owned(),
            net: "N1".to_owned(),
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
        features: vec![("F.Cu".to_owned(), "N1".to_owned(), board_point(point))],
        holes: Vec::new(),
        outline: Vec::new(),
        placements: Vec::new(),
        bom: Vec::new(),
    };
    package.features.push((
        "F.Cu".to_owned(),
        "N2".to_owned(),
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
        layer: "F.Cu".to_owned(),
        net: "N1".to_owned(),
        position: Point::new(0, i64::MIN),
    });
    assert!(matches!(
        validate_board_coordinates(&snapshot),
        Err(FabricationError::Invalid { .. })
    ));
}
