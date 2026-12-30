//! Regression tests for Bug Hunt Round 5 findings in `electra-board` (#338–#342).

use electra_board::board::{
    Board, LayerId, NetClassKind, NetId, Pad, Track, Via, ViaKind, Zone, ZoneFill,
};
use electra_board::cost::RoutingCost;
use electra_board::dfm::diagonal::resolve_diagonal_via_clearance;
use electra_board::dfm::tracks::remove_orphan_copper;
use electra_board::dfm::{ResolvedVia, miter_right_angle_corners, plane_distribute_net};
use electra_board::fabrication::kicad_cli::drc::parse_drc_json;
use electra_board::fabrication::kicad_cli::{DrcDefectCount, KiCadCli};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::kicad::{
    KicadConnection, KicadPcb, parse_kicad_mod, write_kicad_pcb, write_kicad_sch,
};
use electra_board::place::{
    Component, FootprintDef, IsolationDomain, PadDef, Placement, Role, Rot,
};
use electra_board::route::{Grid, NetTerminals, NodeId, Router};
use electra_board::rules::DesignRules;
use electra_board::verify::{
    AcCouplingPolicy, parasitic_ac_coupling_check_with, schematic_isolation_bfs,
};

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

struct FlatCost;
impl RoutingCost for FlatCost {
    fn node_base(&self, _p: Point, _layer: LayerId, _class: NetClassKind) -> f64 {
        1.0
    }
    fn via_cost(&self, _class: NetClassKind) -> f64 {
        1.0
    }
}

/// R5-11 (#338): PathFinder must retry disconnected nets whose `nodes` already contain
/// `terminal_groups[0]` once blocking nets negotiate out of the way.
#[test]
fn r5_11_pathfinder_retries_disconnected_net_after_blocker_moves() {
    // 5x5x2 grid:
    // - Net 0: (0,2,L0) -> (4,2,L1). Direct path on y=2 uses (1,2,L0) and places a via at (2,2)
    //   (because (0,2,L1), (1,2,L1), (3,2,L0), (4,2,L0) are blocked). A longer detour via y=4
    //   avoids both (1,2,L0) and via (2,2).
    // - Net 1: (2,1,L1) -> (2,3,L1), walled so its ONLY path passes through (2,2,L1). On iter 0,
    //   Net 0's via at (2,2) hard-blocks Net 1, leaving routes[1].connected = false with non-empty
    //   routes[1].nodes = [(2,1,L1)].
    // - Net 2: (1,1,L0) -> (1,3,L0), walled so it MUST pass through (1,2,L0), creating overuse
    //   with Net 0 on iter 0 and pushing Net 0 onto the y=4 detour on a later iteration.
    // Once Net 0 moves its via off (2,2), PathFinder must retry disconnected Net 1 and succeed.
    let spec = GridSpec {
        nx: 5,
        ny: 5,
        nlayers: 2,
        pitch: Nm::from_mm(1.0),
        origin: Point::default(),
    };
    let mut grid = Grid::new(spec);
    // Force Net 0's y=2 via to be at column (2,2).
    grid.block(NodeId(spec.node_index(0, 2, 1)));
    grid.block(NodeId(spec.node_index(1, 2, 1)));
    grid.block(NodeId(spec.node_index(3, 2, 0)));
    grid.block(NodeId(spec.node_index(4, 2, 0)));
    // Wall Net 1 on L1 and L0 around (2,1) so it MUST go through (2,2,L1).
    for &(x, y, l) in &[
        (2, 0, 1),
        (1, 1, 1),
        (3, 1, 1),
        (2, 1, 0),
        (1, 3, 1),
        (3, 3, 1),
        (2, 3, 0),
    ] {
        grid.block(NodeId(spec.node_index(x, y, l)));
    }
    // Wall Net 2 around (1,1,L0) so it MUST go through (1,2,L0), while leaving (0,3,L0) open
    // so Net 0 can detour (0,2,L0) -> (0,3,L0) -> (0,4,L0) -> ... -> (4,4,L0) -> via (4,4,L1).
    for &(x, y, l) in &[(0, 1, 0), (1, 0, 0)] {
        grid.block(NodeId(spec.node_index(x, y, l)));
    }
    // Block y=0 on L0/L1 so Net 0's only detour is y=4 (clear of Net 1's (2,1)-(2,3) corridor).
    for x in 0..5 {
        grid.block(NodeId(spec.node_index(x, 0, 0)));
        grid.block(NodeId(spec.node_index(x, 0, 1)));
    }
    // Block (2,4,L1) so Net 1 cannot wrap around via y=4, leaving ONLY (2,2,L1), while Net 0
    // can cross y=4 on L0 to (4,4,L0) -> via (4,4,L1) -> (4,3,L1) -> (4,2,L1)!
    grid.block(NodeId(spec.node_index(2, 4, 1)));

    let nets = vec![
        NetTerminals {
            net: NetId(0),
            class: NetClassKind::Signal,
            terminal_groups: vec![
                vec![NodeId(spec.node_index(0, 2, 0))],
                vec![NodeId(spec.node_index(4, 2, 1))],
            ],
        },
        NetTerminals {
            net: NetId(1),
            class: NetClassKind::Signal,
            terminal_groups: vec![
                vec![NodeId(spec.node_index(2, 1, 1))],
                vec![NodeId(spec.node_index(2, 3, 1))],
            ],
        },
        NetTerminals {
            net: NetId(2),
            class: NetClassKind::Signal,
            terminal_groups: vec![
                vec![NodeId(spec.node_index(1, 1, 0))],
                vec![NodeId(spec.node_index(1, 3, 0))],
            ],
        },
    ];
    let mut router = Router::new(grid, FlatCost);
    let outcome = router.route(&nets);
    assert!(
        outcome.complete,
        "all nets must connect after reroute retries"
    );
    assert!(outcome.legal, "negotiation must converge legally");
    assert!(
        outcome.iterations >= 2,
        "must negotiate across multiple iterations"
    );
}

/// R5-2 (#340): `parasitic_ac_coupling_check_with` must be track-order invariant, flag
/// touching/overlapping copper (`spacing <= 0`), and detect parallel 45° tracks.
#[test]
fn r5_2_ac_coupling_order_invariant_overlap_and_45deg() {
    let spec = GridSpec::cover(Nm::from_mm(50.0), Nm::from_mm(50.0), Nm::from_mm(0.5), 2).unwrap();
    let policy = AcCouplingPolicy {
        switching_prefixes: &["SW"],
        ..AcCouplingPolicy::default()
    };

    // 1. Track-order invariance when ground track is much wider than switching track.
    let run_pair = |sw_first: bool| {
        let mut b = Board::new(spec);
        let sw = b.add_net("SW_0", NetClassKind::Signal);
        let gnd = b.add_net("GND", NetClassKind::Ground);
        let t_sw = Track {
            start: pt(1.0, 10.0),
            end: pt(40.0, 10.0),
            width: Nm::from_mm(0.15),
            layer: LayerId(0),
            net: sw,
        };
        let t_gnd = Track {
            start: pt(1.0, 11.5),
            end: pt(40.0, 11.5),
            width: Nm::from_mm(2.0),
            layer: LayerId(0),
            net: gnd,
        };
        if sw_first {
            b.tracks.push(t_sw);
            b.tracks.push(t_gnd);
        } else {
            b.tracks.push(t_gnd);
            b.tracks.push(t_sw);
        }
        let mut p = policy;
        p.min_impedance = aequitas::systems::si::quantities::ElectricalImpedance::from_unit::<
            aequitas::systems::si::units::Ohm,
        >(1.0e9);
        parasitic_ac_coupling_check_with(&b, &p)
    };
    let r1 = run_pair(true);
    let r2 = run_pair(false);
    assert_eq!(r1.violations.len(), 1);
    assert_eq!(r2.violations.len(), 1);
    let c1 = r1.violations[0].capacitance.into_base();
    let c2 = r2.violations[0].capacitance.into_base();
    assert!(
        (c1 - c2).abs() <= 1e-18,
        "capacitance must be track-order invariant: {c1} vs {c2}"
    );

    // 2. Overlapping/touching copper (`spacing <= 0`) must NOT silently pass!
    let mut b_overlap = Board::new(spec);
    let sw = b_overlap.add_net("SW_1", NetClassKind::Hv);
    let gnd = b_overlap.add_net("GND", NetClassKind::Ground);
    b_overlap.tracks.push(Track {
        start: pt(0.0, 10.0),
        end: pt(300.0, 10.0),
        width: Nm::from_mm(0.5),
        layer: LayerId(0),
        net: sw,
    });
    b_overlap.tracks.push(Track {
        start: pt(0.0, 10.2),
        end: pt(300.0, 10.2),
        width: Nm::from_mm(0.5),
        layer: LayerId(0),
        net: gnd,
    });
    let rep_ov = parasitic_ac_coupling_check_with(&b_overlap, &AcCouplingPolicy::default());
    assert!(
        !rep_ov.pass,
        "overlapping HV/GND tracks must fail AC coupling"
    );
    assert_eq!(rep_ov.violations.len(), 1);

    // 3. Parallel 45° tracks must be detected.
    let mut b_diag = Board::new(spec);
    let sw_d = b_diag.add_net("SW_45", NetClassKind::Hv);
    let gnd_d = b_diag.add_net("GND", NetClassKind::Ground);
    b_diag.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(2000.0, 2000.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: sw_d,
    });
    b_diag.tracks.push(Track {
        start: pt(0.0, 0.5),
        end: pt(2000.0, 2000.5),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: gnd_d,
    });
    let rep_d = parasitic_ac_coupling_check_with(&b_diag, &AcCouplingPolicy::default());
    assert!(
        !rep_d.pass,
        "parallel 45° HV/GND tracks must trigger AC coupling"
    );
    assert_eq!(rep_d.violations.len(), 1);
}

/// R5-3 & R5-12 (#339): `miter_right_angle_corners` must not cut off same-net pads/vias at
/// corners and must not chamfer across foreign tracks or foreign vias.
#[test]
fn r5_3_and_r5_12_miter_protects_same_net_anchors_and_foreign_copper() {
    // 1. Same-net pad at 90° apex must prevent mitering.
    {
        let mut b = Board::new(());
        let n0 = b.add_net("A", NetClassKind::Signal);
        b.add_pad(Pad {
            pos: pt(0.0, 0.0),
            layers: vec![LayerId(0)],
            net: Some(n0),
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(5.0, 0.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(0.0, 5.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        assert_eq!(
            miter_right_angle_corners(&mut b, Nm::from_mm(1.0), &[], Nm::from_mm(0.2)),
            0,
            "must not miter a 90° apex occupied by a same-net pad"
        );
    }

    // 2. Same-net via at 90° apex must prevent mitering.
    {
        let mut b = Board::new(());
        let n0 = b.add_net("A", NetClassKind::Signal);
        b.vias.push(Via {
            pos: pt(0.0, 0.0),
            drill: Nm::from_mm(0.2),
            diameter: Nm::from_mm(0.45),
            net: n0,
            from: LayerId(0),
            to: LayerId(1),
            kind: ViaKind::Through,
            filled: false,
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(5.0, 0.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(0.0, 5.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        assert_eq!(
            miter_right_angle_corners(&mut b, Nm::from_mm(1.0), &[], Nm::from_mm(0.2)),
            0,
            "must not miter a 90° apex occupied by a same-net via"
        );
    }

    // 3. Foreign track cutting through chamfer triangle must block mitering.
    {
        let mut b = Board::new(());
        let n0 = b.add_net("A", NetClassKind::Signal);
        let n1 = b.add_net("B", NetClassKind::Signal);
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(5.0, 0.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(0.0, 5.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        // Foreign track passes right through (0.5, 0.5) inside the 1 mm chamfer diagonal!
        b.tracks.push(Track {
            start: pt(0.5, 0.5),
            end: pt(3.0, 3.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n1,
        });
        assert_eq!(
            miter_right_angle_corners(&mut b, Nm::from_mm(1.0), &[], Nm::from_mm(0.2)),
            0,
            "must not miter through a foreign track"
        );
    }

    // 4. Foreign via inside chamfer triangle must block mitering.
    {
        let mut b = Board::new(());
        let n0 = b.add_net("A", NetClassKind::Signal);
        let n1 = b.add_net("B", NetClassKind::Signal);
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(5.0, 0.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        b.tracks.push(Track {
            start: pt(0.0, 0.0),
            end: pt(0.0, 5.0),
            width: Nm::from_mm(0.2),
            layer: LayerId(0),
            net: n0,
        });
        b.vias.push(Via {
            pos: pt(0.5, 0.5),
            drill: Nm::from_mm(0.2),
            diameter: Nm::from_mm(0.45),
            net: n1,
            from: LayerId(0),
            to: LayerId(1),
            kind: ViaKind::Through,
            filled: false,
        });
        assert_eq!(
            miter_right_angle_corners(&mut b, Nm::from_mm(1.0), &[], Nm::from_mm(0.2)),
            0,
            "must not miter through a foreign via"
        );
    }
}

/// R5-4 (#339): `remove_orphan_copper` must be net-aware and must not bridge layers across
/// no-net mechanical pads.
#[test]
fn r5_4_remove_orphan_copper_is_net_aware_and_ignores_nonet_pads() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 2).unwrap();
    let mut b = Board::new(spec);
    let n0 = b.add_net("A", NetClassKind::Signal);
    let n1 = b.add_net("B", NetClassKind::Signal);

    // Net A has a real pad on L0 at (1, 1) and a connected track to (3, 1) on L0.
    b.add_pad(Pad {
        pos: pt(1.0, 1.0),
        layers: vec![LayerId(0)],
        net: Some(n0),
    });
    b.tracks.push(Track {
        start: pt(1.0, 1.0),
        end: pt(3.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n0,
    });
    // No-net mechanical through-hole pad at (3, 1) spanning L0 & L1.
    b.add_pad(Pad {
        pos: pt(3.0, 1.0),
        layers: vec![LayerId(0), LayerId(1)],
        net: None,
    });
    // Orphan track of Net A on L1 touching the mechanical pad at (3, 1) — NOT connected to Net A's L0 pad!
    b.tracks.push(Track {
        start: pt(3.0, 1.0),
        end: pt(5.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(1),
        net: n0,
    });
    // Orphan track of Net B (which has NO pads at all) passing through cell (2, 1, L0) occupied by Net A!
    b.tracks.push(Track {
        start: pt(2.0, 1.0),
        end: pt(2.0, 4.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });

    let removed = remove_orphan_copper(&mut b);
    assert_eq!(
        removed, 2,
        "both the mechanical-pad-bridged L1 orphan and Net B's orphan must be removed"
    );
    assert_eq!(b.tracks.len(), 1);
    assert_eq!(b.tracks[0].net, n0);
    assert_eq!(b.tracks[0].layer, LayerId(0));
}

/// R5-5 (#339): `plane_distribute_net` must not delete tracks/vias when `plane_layers` is empty.
#[test]
fn r5_5_plane_distribute_net_preserves_net_on_empty_plane_layers() {
    let mut b = Board::new(());
    let gnd = b.add_net("GND", NetClassKind::Ground);
    b.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(5.0, 0.0),
        width: Nm::from_mm(0.3),
        layer: LayerId(0),
        net: gnd,
    });
    b.vias.push(Via {
        pos: pt(5.0, 0.0),
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.45),
        net: gnd,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });

    let (removed, added) = plane_distribute_net(&mut b, gnd, &[], |from, to| ResolvedVia {
        from,
        to,
        drill: Nm::from_mm(0.2),
        diameter: Nm::from_mm(0.45),
        kind: ViaKind::Through,
    });
    assert_eq!((removed, added), (0, 0));
    assert_eq!(
        b.tracks.len(),
        1,
        "tracks must remain intact when no plane layers are provided"
    );
    assert_eq!(
        b.vias.len(),
        1,
        "vias must remain intact when no plane layers are provided"
    );
}

/// R5-13 (#339): `resolve_diagonal_via_clearance` must check candidate L-bend corners against
/// foreign tracks and foreign pads, not only foreign vias.
#[test]
fn r5_13_resolve_diagonal_via_clearance_avoids_foreign_tracks_and_pads() {
    let mut b = Board::new(());
    let n0 = b.add_net("A", NetClassKind::Signal);
    let n1 = b.add_net("B", NetClassKind::Signal);

    // Diagonal track on Net A from (0, 0) to (2, 2).
    b.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(2.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n0,
    });
    // Foreign via at (1.0, 1.0) violates diagonal clearance -> triggers L-bend resolution.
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
    // Candidate corner c1 = (2, 0) is blocked by a foreign track on Net B!
    b.tracks.push(Track {
        start: pt(2.0, -1.0),
        end: pt(2.0, 0.5),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    // Candidate corner c2 = (0, 2) is blocked by a foreign pad on Net B!
    b.add_pad(Pad {
        pos: pt(0.0, 2.0),
        layers: vec![LayerId(0)],
        net: Some(n1),
    });

    let replaced = resolve_diagonal_via_clearance(&mut b, Nm::from_mm(0.2));
    assert_eq!(
        replaced, 0,
        "must not replace diagonal with an L-bend that shorts into a foreign track or pad"
    );
}

/// R5-6 (#341): `parse_kicad_mod` handles `fp_poly` courtyards, rejects 0-height courtyards,
/// and assigns `B.Cu` SMD pads to `LayerId(1)`.
#[test]
fn r5_6_footprint_import_poly_courtyard_zero_height_and_back_smd() {
    let mod_poly = r#"(footprint "POLY_BACK"
      (fp_poly
        (pts (xy -2.0 -1.5) (xy 2.0 -1.5) (xy 2.0 1.5) (xy -2.0 1.5))
        (layer "F.CrtYd"))
      (pad "1" smd rect (at -1 0) (size 0.6 0.8) (layers "B.Cu" "B.Mask"))
      (pad "2" smd rect (at 1 0) (size 0.6 0.8) (layers "F.Cu" "F.Mask"))
    )"#;
    let fp = parse_kicad_mod(mod_poly, Role::Passive, &[]).unwrap();
    assert_eq!(fp.courtyard, (Nm::from_mm(4.0), Nm::from_mm(3.0)));
    assert_eq!(
        fp.pads[0].layers,
        vec![LayerId(1)],
        "B.Cu SMD pad must map to LayerId(1)"
    );
    assert_eq!(
        fp.pads[1].layers,
        vec![LayerId(0)],
        "F.Cu SMD pad must map to LayerId(0)"
    );

    // Horizontal-only courtyard line (height == 0) must fall back to pad bbox + 0.5 mm ring.
    let mod_flat = r#"(footprint "FLAT_CRTYD"
      (fp_line (start -5.0 0.0) (end 5.0 0.0) (layer "F.CrtYd"))
      (pad "1" smd rect (at 0 0) (size 1.0 2.0) (layers "F.Cu"))
    )"#;
    let fp_flat = parse_kicad_mod(mod_flat, Role::Passive, &[]).unwrap();
    assert!(
        fp_flat.courtyard.1.0 > 0,
        "0-height courtyard line must fall back to non-zero pad-based courtyard"
    );
    assert_eq!(fp_flat.courtyard, (Nm::from_mm(1.5), Nm::from_mm(2.5)));
}

/// R5-7 & R5-15 (#341): PCB export ThermalRelief vs Solid, rotated pad angles, non-zero
/// `board.spec.origin`; schematic export custom `pad_names` and dynamic row heights for >25 pins.
#[test]
fn r5_7_and_r5_15_kicad_pcb_and_sch_export() {
    let spec = GridSpec {
        nx: 21,
        ny: 21,
        nlayers: 2,
        pitch: Nm::from_mm(1.0),
        origin: Point::new(Nm::from_mm(100.0), Nm::from_mm(50.0)),
    };
    let mut b = Board::new(spec);
    let n_sig = b.add_net("SIG", NetClassKind::Signal);
    let n_gnd = b.add_net("GND", NetClassKind::Ground);

    // 30-pin footprint with named pads ("A1".."A30") to test both R5-7 pad rotation and R5-15 sch export.
    let mut pads = Vec::new();
    let mut pad_names = Vec::new();
    for k in 0..30 {
        pads.push(PadDef {
            offset: Point::new(Nm::from_mm(0.0), Nm::from_mm(k as f64 * 0.5)),
            size: (Nm::from_mm(1.2), Nm::from_mm(0.4)),
            layers: vec![LayerId(0)],
            power_pin: false,
        });
        pad_names.push(format!("A{}", k + 1));
    }
    let fp = FootprintDef::new(
        "BIG30",
        (Nm::from_mm(4.0), Nm::from_mm(16.0)),
        Role::ActiveIc,
        pads,
    )
    .with_pad_names(pad_names);
    let lib = vec![fp];

    // Place 7 components (row 0 has 6, row 1 has 1 directly under comp 0) to verify non-overlapping sch rows.
    let mut comps = Vec::new();
    for i in 0..7 {
        let mut nets = vec![None; 30];
        nets[0] = Some(if i == 0 { n_sig } else { n_gnd });
        nets[29] = Some(if i == 0 { n_gnd } else { n_sig });
        comps.push(Component {
            fp: 0,
            nets,
            refdes: format!("U{}", i + 1),
            placement: Placement {
                pos: Point::new(Nm::from_mm(110.0), Nm::from_mm(60.0)),
                rot: if i == 0 { Rot::R90 } else { Rot::R0 },
            },
            ..Default::default()
        });
    }
    b.zones.push(Zone {
        net: n_gnd,
        layer: LayerId(1),
        polygon: vec![
            pt(101.0, 51.0),
            pt(119.0, 51.0),
            pt(119.0, 69.0),
            pt(101.0, 69.0),
        ],
        fill: ZoneFill::ThermalRelief,
    });
    b.zones.push(Zone {
        net: n_sig,
        layer: LayerId(0),
        polygon: vec![
            pt(102.0, 52.0),
            pt(108.0, 52.0),
            pt(108.0, 58.0),
            pt(102.0, 58.0),
        ],
        fill: ZoneFill::Solid,
    });

    let pcb_text = write_kicad_pcb(&b, &comps[..1], &lib, &DesignRules::default());
    // 1. Edge.Cuts and mechanical features must honor board.spec.origin = (100, 50).
    assert!(
        pcb_text.contains("(gr_line (start 100.0000 50.0000) (end 120.0000 50.0000)"),
        "Edge.Cuts must be offset by board.spec.origin"
    );
    let parsed = KicadPcb::parse(&pcb_text).unwrap();
    for (p1, p2) in &parsed.outline {
        assert!(p1.x >= Nm::from_mm(100.0) && p1.y >= Nm::from_mm(50.0));
        assert!(p2.x >= Nm::from_mm(100.0) && p2.y >= Nm::from_mm(50.0));
    }
    // Mechanical features (fiducials/mounting holes) must also lie inside [100..120] x [50..70].
    for fp_parsed in &parsed.footprints {
        assert!(
            fp_parsed.pos.x >= Nm::from_mm(100.0) && fp_parsed.pos.y >= Nm::from_mm(50.0),
            "footprint/mechanical feature {} at {:?} must be offset by origin",
            fp_parsed.lib_id,
            fp_parsed.pos
        );
    }
    // 2. Rotated footprint U1 (Rot::R90 -> KiCad angle 270°) must export pads with rotation 270°.
    let u1 = parsed
        .footprints
        .iter()
        .find(|f| f.reference.as_deref() == Some("U1"))
        .unwrap();
    assert_eq!(u1.pads[0].rotation, u1.rotation);
    // 3. ThermalRelief vs Solid zone connections round-trip distinctly.
    assert_eq!(parsed.zones.len(), 2);
    assert_eq!(parsed.zones[0].connection, KicadConnection::Thermal);
    assert_eq!(parsed.zones[1].connection, KicadConnection::Solid);

    // 4. Schematic export: uses pad_names ("A1", "A30") instead of hardcoded 1..30, and
    //    row 1's U7 does NOT overlap row 0's U1 pins/labels.
    let sch_text = write_kicad_sch(&b, &comps, &lib);
    assert!(sch_text.contains("(number \"A1\""));
    assert!(sch_text.contains("(number \"A30\""));
    assert!(sch_text.contains("(pin \"A1\""));
    assert!(sch_text.contains("(pin \"A30\""));
    // Extract all global_label (x, y) coordinates and ensure no two labels collide!
    let mut label_coords: Vec<(String, String)> = Vec::new();
    for line in sch_text.lines() {
        if let Some(idx) = line.find("(global_label ") {
            let at_idx = line[idx..].find("(at ").unwrap() + idx + 4;
            let rest = &line[at_idx..];
            let mut toks = rest.split_whitespace();
            let lx = toks.next().unwrap().to_owned();
            let ly = toks.next().unwrap().to_owned();
            assert!(
                !label_coords.iter().any(|(x, y)| x == &lx && y == &ly),
                "global_label collision at ({lx}, {ly}) across schematic rows"
            );
            label_coords.push((lx, ly));
        }
    }
}

/// R5-14 (#342): `parse_drc_json` handles valid JSON whitespace and scopes `defect_counts`
/// strictly to `violations[]` and `unconnected_items[]`; `KiCadCli::drc` uses unique temp files.
#[test]
fn r5_14_drc_json_whitespace_scope_and_parallel_temp_paths() {
    let json = r#"{
        "type": "drc_report_meta",
        "source": { "type": "kicad_pcb" },
        "schematic_parity": [ { "type": "extra_parity_noise" } ],
        "violations" : [
            { "severity" : "error" , "type" : "clearance" , "items": [ { "type": "nested_item" } ] },
            { "severity" : "warning" , "type" : "silk_overlap" }
        ],
        "unconnected_items" : [
            { "type" : "unconnected_items" }
        ],
        "warnings" : []
    }"#;
    let r = parse_drc_json(json);
    assert_eq!(
        r.violations, 1,
        "spaced severity:error must be detected as hard violation"
    );
    assert_eq!(r.unconnected_items, 1);
    assert_eq!(r.warnings, 1);
    assert!(!r.passes());
    assert_eq!(
        r.defect_counts,
        vec![
            DrcDefectCount {
                kind: "clearance".into(),
                count: 1,
            },
            DrcDefectCount {
                kind: "silk_overlap".into(),
                count: 1,
            },
            DrcDefectCount {
                kind: "unconnected_items".into(),
                count: 1,
            },
        ],
        "defect_counts must only reflect top-level objects in violations[] and unconnected_items[]"
    );

    // Malformed, empty, truncated, or trailing-garbage DRC JSON must fail closed (never false-pass).
    for bad in [
        "",
        "not json",
        "[]",
        r#"{"violations":[{"severity":"error""#,
        r#"{"violations":[]} trailing"#,
    ] {
        let rep = parse_drc_json(bad);
        assert!(
            !rep.passes(),
            "malformed DRC JSON {bad:?} must fail closed, not pass"
        );
        assert_eq!(rep.violations, 1);
        assert_eq!(
            rep.defect_counts,
            vec![DrcDefectCount {
                kind: "drc_json_parse_error".into(),
                count: 1,
            }]
        );
    }

    // Parallel KiCadCli::drc calls with a mock script that echoes its `--output` path into the
    // report JSON to prove each concurrent call receives a distinct temp path and cleans it up.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let dir = std::env::temp_dir().join(format!("electra_r5_14_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mock = dir.join("mock-kicad-cli.sh");
        let script = r#"#!/bin/sh
out=""
prev=""
for arg in "$@"; do
  if [ "$prev" = "--output" ]; then
    out="$arg"
  fi
  prev="$arg"
done
printf '{"source":"%s","violations":[],"unconnected_items":[],"warnings":[]}\n' "$out" > "$out"
"#;
        std::fs::write(&mock, script).unwrap();
        let mut perms = std::fs::metadata(&mock).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&mock, perms).unwrap();

        let dummy_pcb = dir.join("dummy.kicad_pcb");
        std::fs::write(&dummy_pcb, "(kicad_pcb)").unwrap();

        let handles: Vec<_> = (0..4)
            .map(|_| {
                let cli = KiCadCli::with_path(&mock);
                let pcb = dummy_pcb.clone();
                std::thread::spawn(move || cli.drc(&pcb).unwrap())
            })
            .collect();
        let mut outputs = std::collections::HashSet::new();
        for h in handles {
            let rep = h.join().unwrap();
            assert!(rep.passes());
            outputs.insert(rep.raw_json);
        }
        assert_eq!(
            outputs.len(),
            4,
            "each concurrent KiCadCli::drc call must use a distinct temp path"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// R5-19 (#340): `schematic_isolation_bfs` must traverse `Power` rails so LV-to-HV leaks
/// through a power rail are detected, while consistently excluding `Ground`.
#[test]
fn r5_19_isolation_bfs_traverses_power_rails_and_excludes_ground() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(1.0), 2).unwrap();
    let mut b = Board::new(spec);
    let sclk = b.add_net("BUS_SCLK", NetClassKind::Signal);
    let v3v3 = b.add_net("V3V3", NetClassKind::Power);
    let gnd = b.add_net("GND", NetClassKind::Ground);
    let hv = b.add_net("VPP", NetClassKind::Hv);

    let lib = vec![
        FootprintDef::new(
            "CONN",
            (Nm::from_mm(2.0), Nm::from_mm(2.0)),
            Role::Connector,
            vec![],
        ),
        FootprintDef::new(
            "R_0603",
            (Nm::from_mm(1.6), Nm::from_mm(0.8)),
            Role::Passive,
            vec![],
        ),
        FootprintDef::new(
            "HV_DRV",
            (Nm::from_mm(4.0), Nm::from_mm(4.0)),
            Role::ActiveIc,
            vec![],
        ),
    ];
    let comp = |fp, refdes: &str, nets| Component {
        fp,
        nets,
        refdes: refdes.into(),
        placement: Placement {
            pos: pt(5.0, 5.0),
            rot: Rot::R0,
        },
        ..Default::default()
    };

    // Common GND with pull-down and bleed resistor does NOT cause a false positive.
    let clean_comps = vec![
        comp(0, "J1", vec![Some(sclk), Some(v3v3), Some(gnd)]),
        comp(1, "R_PD", vec![Some(sclk), Some(gnd)]),
        comp(1, "R_BLEED", vec![Some(hv), Some(gnd)]),
        comp(2, "U_HV", vec![Some(hv), Some(gnd)]).with_isolation_domain(IsolationDomain::Hv),
    ];
    assert!(schematic_isolation_bfs(&b, &clean_comps, &lib).pass);

    // Leaking V3V3 (Power rail) to VPP (Hv) via R_LEAK MUST be caught!
    let mut leaking_comps = clean_comps;
    leaking_comps.push(comp(1, "R_LEAK", vec![Some(v3v3), Some(hv)]));
    let report = schematic_isolation_bfs(&b, &leaking_comps, &lib);
    assert!(
        !report.pass,
        "galvanic leak from LV Power rail to HV net must fail isolation BFS"
    );
    assert!(
        report
            .violations
            .iter()
            .any(|v| v.control_net == "V3V3" && v.hv_net == "VPP")
    );
}
