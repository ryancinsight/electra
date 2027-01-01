//! Regression tests for Round 18 `electra-board` fixes (R17-1..R17-9, R17-14, R17-16, R17-18).

use electra_board::audit::{
    AuditPolicy, audit_with_policy, rasterize_hotspots, rasterize_hotspots_radius,
};
use electra_board::board::{
    Board, LayerId, Net, NetClassKind, NetId, Pad, Track, Via, ViaKind, Zone, ZoneFill,
};
use electra_board::cost::{PhysicsCost, RoutingCost};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::kicad::{write_kicad_pcb, write_kicad_sch};
use electra_board::pipeline::{
    apply_emi_pair_repulsion, block_component_bodies, place_to_board, seed_symmetric_groups,
};
use electra_board::place::{Component, FootprintDef, PadDef, PlaceConfig, Placement, Role, Rot};
use electra_board::render::render_board_svg;
use electra_board::route::Grid;
use electra_board::rules::{CreepageRule, DesignRules};

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

fn rect_poly(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    vec![pt(x0, y0), pt(x1, y0), pt(x1, y1), pt(x0, y1)]
}

fn simple_fp(name: &str, role: Role) -> FootprintDef {
    FootprintDef::new(
        name,
        (Nm::from_mm(2.0), Nm::from_mm(2.0)),
        role,
        vec![PadDef {
            offset: Point::default(),
            size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    )
}

#[test]
fn r17_1_export_and_svg_guard_oob_footprints_and_sparse_or_missing_nets() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 2).unwrap();
    let mut board = Board::new(spec);
    let sparse_id = NetId(10);
    let missing_id = NetId(99);
    board.nets.push(Net {
        id: sparse_id,
        name: "SPARSE_NET".into(),
        class: NetClassKind::Signal,
    });
    board.zones.push(Zone {
        net: sparse_id,
        layer: LayerId(0),
        polygon: rect_poly(1.0, 1.0, 5.0, 5.0),
        fill: ZoneFill::Solid,
    });
    board.zones.push(Zone {
        net: missing_id,
        layer: LayerId(1),
        polygon: rect_poly(1.0, 1.0, 5.0, 5.0),
        fill: ZoneFill::ThermalRelief,
    });

    let lib = vec![simple_fp("R_0603", Role::Passive)];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(sparse_id)],
            refdes: "R1".into(),
            placement: Placement {
                pos: pt(3.0, 3.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 0,
            nets: vec![Some(missing_id)],
            refdes: "R2".into(),
            placement: Placement {
                pos: pt(5.0, 3.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 99, // out of bounds
            nets: vec![Some(sparse_id)],
            refdes: "R_OOB".into(),
            placement: Placement {
                pos: pt(7.0, 3.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
    ];

    let rules = DesignRules::default();
    let pcb = write_kicad_pcb(&board, &comps, &lib, &rules);
    assert!(pcb.contains("\"SPARSE_NET\""));
    assert!(pcb.contains("\"R1\""));
    assert!(!pcb.contains("\"R_OOB\""));

    let sch = write_kicad_sch(&board, &comps, &lib);
    assert!(sch.contains("\"SPARSE_NET\""));
    assert!(sch.contains("\"R1\""));
    assert!(!sch.contains("\"R_OOB\""));

    let svg = render_board_svg(&board, &comps, &lib);
    assert!(svg.contains("<svg"));
    assert!(svg.contains("R1"));
    assert!(!svg.contains("R_OOB"));
}

#[test]
fn r17_2_audit_handles_sparse_and_missing_net_ids_without_panicking() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let analog = NetId(10);
    let dgnd = NetId(20);
    let p_net = NetId(30);
    let n_net = NetId(31);
    let missing = NetId(999);

    board.nets.push(Net {
        id: analog,
        name: "ANALOG_IN".into(),
        class: NetClassKind::Signal,
    });
    board.nets.push(Net {
        id: dgnd,
        name: "DGND".into(),
        class: NetClassKind::Ground,
    });
    board.nets.push(Net {
        id: p_net,
        name: "PCIE_TX0_P".into(),
        class: NetClassKind::Signal,
    });
    board.nets.push(Net {
        id: n_net,
        name: "PCIE_TX0_N".into(),
        class: NetClassKind::Signal,
    });

    board.zones.push(Zone {
        net: dgnd,
        layer: LayerId(1),
        polygon: rect_poly(0.0, 0.0, 20.0, 20.0),
        fill: ZoneFill::Solid,
    });
    board.zones.push(Zone {
        net: missing,
        layer: LayerId(1),
        polygon: rect_poly(0.0, 0.0, 20.0, 20.0),
        fill: ZoneFill::Solid,
    });
    board.add_pad(Pad {
        pos: pt(2.0, 10.0),
        layers: vec![LayerId(0)],
        net: Some(analog),
    });
    board.add_pad(Pad {
        pos: pt(18.0, 10.0),
        layers: vec![LayerId(0)],
        net: Some(missing),
    });
    board.tracks.push(Track {
        start: pt(2.0, 10.0),
        end: pt(8.0, 10.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: analog,
    });
    board.tracks.push(Track {
        start: pt(4.0, 4.0),
        end: pt(10.0, 4.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p_net,
    });
    board.tracks.push(Track {
        start: pt(4.0, 4.4),
        end: pt(10.0, 4.4),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n_net,
    });
    board.tracks.push(Track {
        start: pt(4.0, 4.7),
        end: pt(10.0, 4.7),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: missing,
    });

    let report = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert!(report.split_domain_reference_violations >= 1);
    assert!(report.diff_pair_keepout_violations >= 1);
}

#[test]
fn r17_3_guards_empty_grids_bad_pitch_negative_radius_oob_layers_and_movable_indices() {
    let empty_nx = GridSpec {
        nx: 0,
        ny: 5,
        nlayers: 2,
        pitch: Nm::from_mm(1.0),
        origin: Point::default(),
    };
    let zero_pitch = GridSpec {
        nx: 5,
        ny: 5,
        nlayers: 2,
        pitch: Nm(0),
        origin: Point::default(),
    };
    let zero_layers = GridSpec {
        nx: 5,
        ny: 5,
        nlayers: 0,
        pitch: Nm::from_mm(1.0),
        origin: Point::default(),
    };
    let valid = GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(1.0), 2).unwrap();

    // Congestion rasterizers
    assert!(
        rasterize_hotspots(&[pt(1.0, 1.0)], empty_nx, 1.0)
            .per_column
            .is_empty()
    );
    assert!(
        rasterize_hotspots(&[pt(1.0, 1.0)], zero_pitch, 1.0)
            .per_column
            .iter()
            .all(|&v| v == 0.0)
    );
    assert!(
        rasterize_hotspots_radius(&[pt(1.0, 1.0)], empty_nx, Nm::from_mm(1.0), 1.0)
            .per_column
            .is_empty()
    );
    assert!(
        rasterize_hotspots_radius(&[pt(1.0, 1.0)], zero_pitch, Nm::from_mm(1.0), 1.0)
            .per_column
            .iter()
            .all(|&v| v == 0.0)
    );
    assert!(
        rasterize_hotspots_radius(&[pt(1.0, 1.0)], valid, Nm::from_mm(-1.0), 1.0)
            .per_column
            .iter()
            .all(|&v| v == 0.0)
    );

    // PhysicsCost::node_base
    let rules = DesignRules::default();
    let b_empty = Board::new(empty_nx);
    let cost_empty = PhysicsCost::new(
        empty_nx,
        &b_empty,
        &rules,
        CreepageRule::default(),
        1.0,
        1.0,
    );
    assert_eq!(
        cost_empty.node_base(pt(1.0, 1.0), LayerId(0), NetClassKind::Signal),
        f64::INFINITY
    );

    let b_zero_l = Board::new(zero_layers);
    let cost_zero_l = PhysicsCost::new(
        zero_layers,
        &b_zero_l,
        &rules,
        CreepageRule::default(),
        1.0,
        1.0,
    );
    assert_eq!(
        cost_zero_l.node_base(pt(1.0, 1.0), LayerId(0), NetClassKind::Signal),
        f64::INFINITY
    );

    let b_valid = Board::new(valid);
    let cost_valid = PhysicsCost::new(valid, &b_valid, &rules, CreepageRule::default(), 1.0, 1.0);
    assert_eq!(
        cost_valid.node_base(pt(1.0, 1.0), LayerId(5), NetClassKind::Signal),
        f64::INFINITY
    );

    // Placement & place_to_board guards
    let lib = vec![simple_fp("IC", Role::ActiveIc)];
    let mut comps = vec![Component {
        fp: 0,
        nets: vec![Some(NetId(0))],
        refdes: "U1".into(),
        placement: Placement {
            pos: pt(2.0, 2.0),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    let cfg = PlaceConfig::default();
    seed_symmetric_groups(&mut comps, &lib, &[0, 99], &cfg);
    apply_emi_pair_repulsion(&b_valid, &mut comps, &lib, &[0, 99], &cfg, Nm::from_mm(5.0));

    let mut grid_zero_l = Grid::new(zero_layers);
    block_component_bodies(&mut grid_zero_l, &comps, &lib, zero_layers, &rules);
    let mut b_place_zero_l = Board::new(zero_layers);
    b_place_zero_l.add_net("SIG", NetClassKind::Signal);
    let inputs = place_to_board(&mut b_place_zero_l, &comps, &lib, &rules);
    assert!(inputs.terminals.is_empty());
}

#[test]
fn r17_4_four_layer_adjacent_reference_planes_and_min_margin() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let rules = DesignRules::default();
    let policy = AuditPolicy {
        high_speed_prefixes: &["CLK_"],
        ..Default::default()
    };

    // 1. Reference plane margin: LayerId(0) track over TWO LayerId(1) planes.
    // First zone is wide (5 mm margin, passes), second zone is narrow (0.1 mm margin, fails < 3*0.2=0.6mm).
    let mut b_margin = Board::new(spec);
    let gnd = b_margin.add_net("GND", NetClassKind::Ground);
    let clk = b_margin.add_net("CLK_HS", NetClassKind::Signal);
    b_margin.zones.push(Zone {
        net: gnd,
        layer: LayerId(1),
        polygon: rect_poly(0.0, 0.0, 20.0, 20.0),
        fill: ZoneFill::Solid,
    });
    b_margin.zones.push(Zone {
        net: gnd,
        layer: LayerId(1),
        polygon: rect_poly(4.0, 9.9, 16.0, 12.0),
        fill: ZoneFill::Solid,
    });
    b_margin.tracks.push(Track {
        start: pt(6.0, 10.0),
        end: pt(14.0, 10.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: clk,
    });
    let r_margin = audit_with_policy(&b_margin, &[], &[], &rules, &policy);
    assert_eq!(r_margin.reference_plane_margin_violations, 1);

    // 2. Split domain reference: ANALOG_SIG on LayerId(0) over DGND on LayerId(1)
    let mut b_domain = Board::new(spec);
    let dgnd = b_domain.add_net("DGND", NetClassKind::Ground);
    let analog = b_domain.add_net("ANALOG_OUT", NetClassKind::Signal);
    b_domain.zones.push(Zone {
        net: dgnd,
        layer: LayerId(1),
        polygon: rect_poly(0.0, 0.0, 20.0, 20.0),
        fill: ZoneFill::Solid,
    });
    b_domain.tracks.push(Track {
        start: pt(4.0, 10.0),
        end: pt(14.0, 10.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: analog,
    });
    let r_domain = audit_with_policy(&b_domain, &[], &[], &rules, &policy);
    assert_eq!(r_domain.split_domain_reference_violations, 1);

    // 3. Split plane crossing: CLK on LayerId(0) crossing GND boundary on LayerId(1)
    let mut b_cross = Board::new(spec);
    let gnd_c = b_cross.add_net("GND", NetClassKind::Ground);
    let clk_c = b_cross.add_net("CLK_MAIN", NetClassKind::Signal);
    b_cross.zones.push(Zone {
        net: gnd_c,
        layer: LayerId(1),
        polygon: rect_poly(0.0, 0.0, 10.0, 20.0),
        fill: ZoneFill::Solid,
    });
    b_cross.tracks.push(Track {
        start: pt(8.0, 10.0),
        end: pt(12.0, 10.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: clk_c,
    });
    let r_cross = audit_with_policy(&b_cross, &[], &[], &rules, &policy);
    assert_eq!(r_cross.split_plane_crossings, 1);
}

#[test]
fn r17_5_serpentine_keys_by_net_layer_ignores_zero_len_no_premature_break_and_symmetric_width() {
    let spec = GridSpec::cover(Nm::from_mm(30.0), Nm::from_mm(30.0), Nm::from_mm(0.5), 4).unwrap();
    let rules = DesignRules::default();
    let policy = AuditPolicy {
        high_speed_prefixes: &["CLK_"],
        ..Default::default()
    };

    // Cross-layer/cross-net endpoints + zero-length track should NOT trigger length violations.
    let mut b_clean = Board::new(spec);
    let n1 = b_clean.add_net("S1", NetClassKind::Signal);
    let n2 = b_clean.add_net("S2", NetClassKind::Signal);
    // Short stub on L0 for n1; different-layer/different-net tracks touch its endpoints.
    b_clean.tracks.push(Track {
        start: pt(5.0, 5.0),
        end: pt(5.1, 5.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    b_clean.tracks.push(Track {
        start: pt(5.0, 5.0),
        end: pt(5.0, 10.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(1),
        net: n1,
    });
    b_clean.tracks.push(Track {
        start: pt(5.1, 5.0),
        end: pt(5.1, 10.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n2,
    });
    // Zero-length track
    b_clean.tracks.push(Track {
        start: pt(15.0, 15.0),
        end: pt(15.0, 15.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    let r_clean = audit_with_policy(&b_clean, &[], &[], &rules, &policy);
    assert_eq!(r_clean.serpentine_length_violations, 0);

    // Non-overlapping middle track must NOT prematurely break before a wider overlapping track.
    // ti: y=0, x=[0..10], w=0.15
    // t_mid: y=0.9, x=[20..25], w=0.15 -> edge_gap = 0.75 >= 4*0.15 = 0.60, non-overlapping!
    // tj: y=1.1, x=[0..10], w=0.50 -> required = 4*0.50 = 2.0, edge_gap = 1.1 - 0.325 = 0.775 < 2.0,
    // overlap = 10mm >= 10*0.50 = 5mm -> MUST fire!
    let mut b_break = Board::new(spec);
    let n_serp = b_break.add_net("SERP", NetClassKind::Signal);
    b_break.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(10.0, 0.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n_serp,
    });
    b_break.tracks.push(Track {
        start: pt(20.0, 0.9),
        end: pt(25.0, 0.9),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n_serp,
    });
    b_break.tracks.push(Track {
        start: pt(0.0, 1.1),
        end: pt(10.0, 1.1),
        width: Nm::from_mm(0.50),
        layer: LayerId(0),
        net: n_serp,
    });
    let r_break = audit_with_policy(&b_break, &[], &[], &rules, &policy);
    assert_eq!(r_break.serpentine_spacing_violations, 1);

    // Symmetry check: overlap=2.0mm, widths (0.15, 0.30) -> 10 * max = 3.0mm -> should NOT fire
    // in either order!
    let check_order = |w_a: f64, w_b: f64| {
        let mut b = Board::new(spec);
        let net = b.add_net("SYM", NetClassKind::Signal);
        b.tracks.push(Track {
            start: pt(5.0, 5.0),
            end: pt(7.0, 5.0),
            width: Nm::from_mm(w_a),
            layer: LayerId(0),
            net,
        });
        b.tracks.push(Track {
            start: pt(5.0, 5.5),
            end: pt(7.0, 5.5),
            width: Nm::from_mm(w_b),
            layer: LayerId(0),
            net,
        });
        audit_with_policy(&b, &[], &[], &rules, &policy).serpentine_spacing_violations
    };
    assert_eq!(check_order(0.15, 0.30), 0);
    assert_eq!(check_order(0.30, 0.15), 0);
}

#[test]
fn r17_6_svg_origin_offset_and_zero_dim_extents() {
    let mut spec =
        GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(8.0), Nm::from_mm(1.0), 2).unwrap();
    spec.origin = pt(10.0, 20.0);
    let board = Board::new(spec);
    let svg = render_board_svg(&board, &[], &[]);
    assert!(svg.contains("viewBox=\"4.000 14.000 22.000 20.000\""));
    assert!(svg.contains("<rect x=\"4.000\" y=\"14.000\" width=\"22.000\" height=\"20.000\""));
    assert!(svg.contains("<rect x=\"10.000\" y=\"20.000\" width=\"10.000\" height=\"8.000\""));
    assert!(svg.contains("x=\"21.5\" y=\"21.4\""));
    assert!(svg.contains("<text x=\"10.0\" y=\"30.0\""));

    // Degenerate nx=0, ny=0 must not produce negative widths/extents
    let deg = GridSpec {
        nx: 0,
        ny: 0,
        nlayers: 2,
        pitch: Nm::from_mm(1.0),
        origin: pt(5.0, 5.0),
    };
    let b_deg = Board::new(deg);
    let svg_deg = render_board_svg(&b_deg, &[], &[]);
    assert!(svg_deg.contains("width=\"0.000\" height=\"0.000\""));
    let pcb_deg = write_kicad_pcb(&b_deg, &[], &[], &DesignRules::default());
    assert!(pcb_deg.contains("(start 5.0000 5.0000) (end 5.0000 5.0000)"));
    let _ = audit_with_policy(
        &b_deg,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
}

#[test]
fn r17_7_microvia_aspect_evaluates_each_via_drill() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let n = board.add_net("SIG", NetClassKind::Signal);
    // Default build_up_thickness = 0.1 mm, max_microvia_ar = 1.0, rules.microvia_drill = 0.1 mm.
    // 1) Compliant microvia: drill = 0.10 mm -> AR = 1.0 <= 1.0 (ok)
    board.vias.push(Via {
        pos: pt(2.0, 2.0),
        drill: Nm::from_mm(0.10),
        diameter: Nm::from_mm(0.25),
        net: n,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Micro,
        filled: true,
    });
    // 2) Violating microvia: drill = 0.05 mm -> AR = 2.0 > 1.0 (violation)
    board.vias.push(Via {
        pos: pt(4.0, 2.0),
        drill: Nm::from_mm(0.05),
        diameter: Nm::from_mm(0.20),
        net: n,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Micro,
        filled: true,
    });
    // 3) Non-positive drill microvia: drill = 0 -> violation
    board.vias.push(Via {
        pos: pt(6.0, 2.0),
        drill: Nm(0),
        diameter: Nm::from_mm(0.20),
        net: n,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Micro,
        filled: true,
    });
    let report = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(report.microvia_aspect_violations, 2);
}

#[test]
fn r17_8_dangling_ends_checks_net_layer_span_and_zero_length_tracks() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("A", NetClassKind::Signal);
    let b = board.add_net("B", NetClassKind::Signal);

    // Track on A, L0 from (2,2) to (6,2):
    // - (2,2) has a pad on A, L1 (wrong layer) and a via on A spanning L2..L3 (wrong span) -> dangling!
    // - (6,2) has a pad on B, L0 (wrong net) and a zero-length track on A, L0 -> STILL dangling!
    board.tracks.push(Track {
        start: pt(2.0, 2.0),
        end: pt(6.0, 2.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: a,
    });
    board.tracks.push(Track {
        start: pt(6.0, 2.0),
        end: pt(6.0, 2.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: a,
    });
    board.add_pad(Pad {
        pos: pt(2.0, 2.0),
        layers: vec![LayerId(1)],
        net: Some(a),
    });
    board.vias.push(Via {
        pos: pt(2.0, 2.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.4),
        net: a,
        from: LayerId(2),
        to: LayerId(3),
        kind: ViaKind::Blind,
        filled: true,
    });
    board.add_pad(Pad {
        pos: pt(6.0, 2.0),
        layers: vec![LayerId(0)],
        net: Some(b),
    });

    let r1 = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r1.dangling, 2);

    // Now properly anchor both ends on net A, L0:
    board.add_pad(Pad {
        pos: pt(2.0, 2.0),
        layers: vec![LayerId(0)],
        net: Some(a),
    });
    board.vias.push(Via {
        pos: pt(6.0, 2.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.4),
        net: a,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: true,
    });
    let r2 = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r2.dangling, 0);
}

#[test]
fn r17_9_diff_pair_corridor_intrusion_respects_pad_and_via_layers() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let p = board.add_net("USB_P", NetClassKind::Signal);
    let n = board.add_net("USB_N", NetClassKind::Signal);
    let other = board.add_net("OTHER", NetClassKind::Signal);

    board.tracks.push(Track {
        start: pt(2.0, 10.0),
        end: pt(8.0, 10.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: p,
    });
    board.tracks.push(Track {
        start: pt(2.0, 11.0),
        end: pt(8.0, 11.0),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n,
    });
    // Foreign SMD pad on LayerId(3) and buried via on LayerId(2..=3): should NOT intrude on L0.
    board.add_pad(Pad {
        pos: pt(4.0, 10.5),
        layers: vec![LayerId(3)],
        net: Some(other),
    });
    board.vias.push(Via {
        pos: pt(6.0, 10.5),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: other,
        from: LayerId(2),
        to: LayerId(3),
        kind: ViaKind::Buried,
        filled: true,
    });

    let r_clean = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r_clean.diff_pair_violations, 0);

    // Adding a foreign L0 pad and a via spanning L0..=1 SHOULD trigger 2 corridor intrusions.
    board.add_pad(Pad {
        pos: pt(5.0, 10.5),
        layers: vec![LayerId(0)],
        net: Some(other),
    });
    board.vias.push(Via {
        pos: pt(7.0, 10.5),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: other,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: true,
    });
    let r_hit = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r_hit.diff_pair_violations, 2);
}

#[test]
fn r17_16_unfilled_via_in_pad_and_via_spacing_respect_layer_spans() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("SIG_A", NetClassKind::Signal);
    let b = board.add_net("SIG_B", NetClassKind::Signal);

    // SMD pad on L0; unfilled blind via on L2..L3 at same (x, y) -> NOT via-in-pad.
    board.add_pad(Pad {
        pos: pt(5.0, 5.0),
        layers: vec![LayerId(0)],
        net: Some(a),
    });
    board.vias.push(Via {
        pos: pt(5.0, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: a,
        from: LayerId(2),
        to: LayerId(3),
        kind: ViaKind::Blind,
        filled: false,
    });
    // Close different-net and same-net vias with disjoint layer spans (L0..L1 vs L2..L3):
    board.vias.push(Via {
        pos: pt(5.1, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: b,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: true,
    });
    board.vias.push(Via {
        pos: pt(5.2, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: a,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: true,
    });

    let r_disjoint = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r_disjoint.unfilled_via_in_pad_violations, 0);
    assert_eq!(r_disjoint.via_spacing_violations, 1); // (5.1, b, L0..L1) vs (5.2, a, L0..L1) share L0..L1
    assert_eq!(r_disjoint.plane_hotspot_via_spacing_violations, 0); // (5.0, a, L2..L3) vs (5.2, a, L0..L1) disjoint!

    // Now add an unfilled via spanning L0..L1 directly in the L0 SMD pad, and a same-net overlapping via:
    board.vias.push(Via {
        pos: pt(5.0, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.35),
        net: a,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: false,
    });
    let r_overlap = audit_with_policy(
        &board,
        &[],
        &[],
        &DesignRules::default(),
        &AuditPolicy::default(),
    );
    assert_eq!(r_overlap.unfilled_via_in_pad_violations, 1);
    assert!(r_overlap.plane_hotspot_via_spacing_violations >= 1);
}

#[test]
fn r17_14_high_speed_proximity_includes_candidate_track_half_width() {
    // Pitch 0.05 mm on a 10x10 mm board (well away from board edges) so we can sample right
    // between old preferred_centerline (0.825 mm) and fixed preferred_centerline (0.900 mm)
    // for signal_track = 0.15 mm, 5W spacing.
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(0.05), 4).unwrap();
    let mut board = Board::new(spec);
    let sig = board.add_net("HS_SIG", NetClassKind::Signal);
    let rules = DesignRules::default();
    board.tracks.push(Track {
        start: pt(2.0, 5.0),
        end: pt(8.0, 5.0),
        width: rules.signal_track, // 0.15 mm
        layer: LayerId(0),
        net: sig,
    });
    let cost = PhysicsCost::new(spec, &board, &rules, CreepageRule::default(), 0.0, 0.0);

    // Distance = 0.85 mm: edge-to-edge gap = 0.85 - 0.15 = 0.70 mm < 5 * 0.15 = 0.75 mm.
    // Old code had preferred_centerline = 0.825 mm and produced 0 penalty at 0.85 mm!
    let at_085_same = cost.node_base(pt(5.0, 5.85), LayerId(0), NetClassKind::Signal);
    let at_150_same = cost.node_base(pt(5.0, 6.50), LayerId(0), NetClassKind::Signal);
    assert!(
        at_085_same > at_150_same,
        "same-layer spacing penalty must include candidate half-width ({at_085_same} vs {at_150_same})"
    );

    let at_085_adj = cost.node_base(pt(5.0, 5.85), LayerId(1), NetClassKind::Signal);
    let at_150_adj = cost.node_base(pt(5.0, 6.50), LayerId(1), NetClassKind::Signal);
    assert!(
        at_085_adj > at_150_adj,
        "adjacent-layer spacing penalty must include candidate half-width ({at_085_adj} vs {at_150_adj})"
    );
}

#[test]
fn r17_18_near_shorts_zero_margin_does_not_produce_nan() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("A", NetClassKind::Signal);
    let b = board.add_net("B", NetClassKind::Hv);
    // Overlapping copper on different nets (negative gap < 0).
    board.tracks.push(Track {
        start: pt(2.0, 5.0),
        end: pt(8.0, 5.0),
        width: Nm::from_mm(0.4),
        layer: LayerId(0),
        net: a,
    });
    board.tracks.push(Track {
        start: pt(2.0, 5.1),
        end: pt(8.0, 5.1),
        width: Nm::from_mm(0.4),
        layer: LayerId(0),
        net: b,
    });
    let rules = DesignRules {
        min_clearance: Nm(0),
        ..Default::default()
    };

    let report = audit_with_policy(&board, &[], &[], &rules, &AuditPolicy::default());
    assert!(report.near_shorts >= 1);
    assert!(
        report.risk_score.is_finite(),
        "risk_score must not be NaN: {}",
        report.risk_score
    );
}
