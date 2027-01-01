//! Round-15 live-verified `electra-board` regression tests (`R15-1`, `R15-3`, `R15-5`, `R15-6`,
//! `R15-9`, `R15-11`, `R15-16`, `R15-18`).

use std::collections::HashMap;

use aequitas::systems::si::quantities::Length;
use electra_board::{
    board::{Board, LayerId, NetClassKind, NetId, Pad, Track},
    geom::{GridError, GridSpec, MechKind, Nm, Point, mechanical_features},
    place::{
        AnnealParams, Component, FootprintDef, PadDef, PlaceConfig, Placement, Role, Rot, anneal,
        component_clearance_violations, energy,
    },
    verify::{
        ac_coupling::parasitic_ac_coupling_check,
        assembly::{assembly, model_dims_mm},
        decoupling_proximity, erc,
        isolation::schematic_isolation_bfs,
        lvs,
    },
};

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

fn pad(x_mm: f64, y_mm: f64, layers: Vec<LayerId>, power_pin: bool) -> PadDef {
    PadDef {
        offset: pt(x_mm, y_mm),
        size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
        layers,
        power_pin,
    }
}

#[test]
fn r15_1_diagonal_and_collinear_channel_and_airflow_blockage() {
    let lib = vec![
        FootprintDef::new(
            "IC",
            (Nm::from_mm(2.0), Nm::from_mm(2.0)),
            Role::ActiveIc,
            vec![pad(0.0, 0.0, vec![LayerId(0)], false)],
        ),
        FootprintDef::new(
            "BLK",
            (Nm::from_mm(2.0), Nm::from_mm(2.0)),
            Role::Connector,
            vec![pad(0.0, 0.0, vec![LayerId(0)], false)],
        ),
    ];
    let cfg = PlaceConfig::default();

    // Corner-to-corner diagonal flight line from (10, 10) to (30, 30) bisecting blocker [19,21]x[19,21].
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(NetId(0))],
            refdes: "U1".into(),
            placement: Placement {
                pos: pt(10.0, 10.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 0,
            nets: vec![Some(NetId(0))],
            refdes: "U2".into(),
            placement: Placement {
                pos: pt(30.0, 30.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 1,
            nets: vec![None],
            refdes: "J1".into(),
            placement: Placement {
                pos: pt(20.0, 20.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
    ];
    let e = energy(&comps, &lib, &cfg, None);
    assert!(
        e.channel_blockage >= 1.0,
        "diagonal bisection must count as channel_blockage: {}",
        e.channel_blockage
    );

    // Edge-collinear airflow from left edge (0, 10) to U1 (10, 10) along top edge of J2 [4,6]x[8,10].
    let airflow_comps = vec![
        Component {
            fp: 0,
            nets: vec![None],
            refdes: "U1".into(),
            placement: Placement {
                pos: pt(10.0, 10.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 1,
            nets: vec![None],
            refdes: "J2".into(),
            placement: Placement {
                pos: pt(5.0, 9.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
    ];
    let ea = energy(&airflow_comps, &lib, &cfg, None);
    assert!(
        ea.airflow_blockage >= 1.0,
        "edge-collinear blocker must count as airflow_blockage: {}",
        ea.airflow_blockage
    );
}

#[test]
fn r15_3_assembly_mixed_smd_th_and_model_dims_parsing() {
    // Mixed footprint: bottom-side SMD pad + through-hole shield pad + NPTH (empty layers).
    let mixed_fp = FootprintDef::new(
        "USB_MIXED",
        (Nm::from_mm(8.0), Nm::from_mm(6.0)),
        Role::Connector,
        vec![
            pad(-1.0, 0.0, vec![LayerId(1)], false),
            pad(1.0, 0.0, vec![LayerId(0), LayerId(1)], false),
            pad(0.0, 1.0, vec![], false),
        ],
    );
    let comp = Component {
        fp: 0,
        nets: vec![None, None, None],
        refdes: "J1".into(),
        placement: Placement {
            pos: pt(10.0, 10.0),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let report = assembly(&[comp], &[mixed_fp], Nm(0));
    assert!(!report.pass);
    assert_eq!(report.side_violations.len(), 1);
    assert!(report.side_violations[0].reason.contains("SMD"));

    // model_dims_mm: uppercase extensions, 3-axis AxBxCmm, and rejection of NaN/inf/non-positive.
    assert_eq!(model_dims_mm("Part_14x14mm.STEP"), Some((14.0, 14.0)));
    assert_eq!(model_dims_mm("Part_5.0x3.2MM.STP"), Some((5.0, 3.2)));
    assert_eq!(model_dims_mm("Inductor_10x8x4mm.WRL"), Some((10.0, 8.0)));
    assert_eq!(model_dims_mm("Cap_2.0X1.25X0.8MM.step"), Some((2.0, 1.25)));
    assert_eq!(model_dims_mm("Bad_NaNx5mm.step"), None);
    assert_eq!(model_dims_mm("Bad_infx5mm.step"), None);
    assert_eq!(model_dims_mm("Bad_1e400x5mm.step"), None);
    assert_eq!(model_dims_mm("Bad_0x5mm.step"), None);
    assert_eq!(model_dims_mm("Bad_5x0mm.step"), None);
    assert_eq!(model_dims_mm("Bad_5x5x0mm.step"), None);
    assert_eq!(model_dims_mm("Bad_5x5xNaNmm.step"), None);
    assert_eq!(model_dims_mm("Bad_1x2x3x4mm.step"), None);
    // Leading/unary negative signs after delimiters must be rejected, while scientific exponents
    // and hyphen-separated package names still parse accurately.
    assert_eq!(model_dims_mm("Bad_-2x5mm.step"), None);
    assert_eq!(model_dims_mm("-2x5mm.step"), None);
    assert_eq!(model_dims_mm("Bad--2x5mm.step"), None);
    assert_eq!(model_dims_mm("Bad_2x-5mm.step"), None);
    assert_eq!(model_dims_mm("Part_1.5e-2x3.0mm.step"), Some((0.015, 3.0)));
    assert_eq!(
        model_dims_mm("Package_Case-10x10mm.step"),
        Some((10.0, 10.0))
    );
}

#[test]
fn r15_5_and_r15_6_oob_indices_do_not_panic_and_anneal_respects_locked() {
    let spec = GridSpec::cover(Nm::from_mm(40.0), Nm::from_mm(40.0), Nm::from_mm(1.0), 2).unwrap();
    let mut board = Board::new(spec);
    let sig = board.add_net("SIG", NetClassKind::Signal);

    let lib = vec![
        FootprintDef::new(
            "IC",
            (Nm::from_mm(4.0), Nm::from_mm(4.0)),
            Role::ActiveIc,
            vec![pad(0.0, 0.0, vec![LayerId(0)], true)],
        ),
        FootprintDef::new(
            "CAP",
            (Nm::from_mm(1.0), Nm::from_mm(1.0)),
            Role::Decoupling,
            vec![pad(0.0, 0.0, vec![LayerId(0)], false)],
        ),
    ];

    // ERC, isolation BFS, AC coupling, and LVS with out-of-bounds NetId must not panic.
    let oob_net_comp = Component {
        fp: 0,
        nets: vec![Some(NetId(99))],
        refdes: "U_OOB".into(),
        placement: Placement {
            pos: pt(10.0, 10.0),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let erc_rep = erc(
        &board,
        std::slice::from_ref(&oob_net_comp),
        &lib,
        &HashMap::new(),
    );
    assert!(erc_rep.pass);
    let iso_rep = schematic_isolation_bfs(&board, std::slice::from_ref(&oob_net_comp), &lib);
    assert!(iso_rep.pass);

    let mut oob_board = Board::new(spec);
    oob_board.tracks.push(Track {
        net: NetId(99),
        layer: LayerId(0),
        start: pt(0.0, 0.0),
        end: pt(10.0, 0.0),
        width: Nm::from_mm(0.2),
    });
    oob_board.add_pad(Pad {
        pos: pt(2.0, 2.0),
        layers: vec![LayerId(0)],
        net: Some(NetId(99)),
    });
    oob_board.add_pad(Pad {
        pos: pt(8.0, 8.0),
        layers: vec![LayerId(0)],
        net: Some(NetId(99)),
    });
    let ac_rep = parasitic_ac_coupling_check(&oob_board);
    assert!(ac_rep.pass);
    let lvs_rep = lvs(&oob_board);
    assert!(!lvs_rep.pass);
    assert_eq!(lvs_rep.opens.len(), 1);

    // Invalid fp and assoc_ic must not panic in assembly, clearance, Component helpers, energy, anneal.
    let bad_fp = Component {
        fp: 99,
        nets: vec![Some(sig)],
        refdes: "BAD_FP".into(),
        placement: Placement {
            pos: pt(15.0, 15.0),
            rot: Rot::R0,
        },
        assoc_ic: Some(42),
        ..Default::default()
    };
    assert_eq!(bad_fp.pad_pos(&lib, 0), pt(15.0, 15.0));
    assert_eq!(bad_fp.placed_pads(&lib).count(), 0);
    let cr = bad_fp.courtyard(&lib);
    assert_eq!(cr.min, cr.max);
    assert!(
        component_clearance_violations(std::slice::from_ref(&bad_fp), &lib, Nm::from_mm(1.0))
            .is_empty()
    );
    let _ = assembly(std::slice::from_ref(&bad_fp), &lib, Nm::from_mm(1.0));

    let bad_assoc_cap = Component {
        fp: 1,
        nets: vec![Some(sig)],
        refdes: "C_BAD".into(),
        placement: Placement {
            pos: pt(20.0, 20.0),
            rot: Rot::R0,
        },
        assoc_ic: Some(99),
        ..Default::default()
    };
    let locked_placement = Placement {
        pos: pt(12.0, 12.0),
        rot: Rot::R90,
    };
    let locked_ic = Component {
        fp: 0,
        nets: vec![Some(sig)],
        refdes: "U_LOCKED".into(),
        placement: locked_placement,
        locked: true,
        ..Default::default()
    };

    let cfg = PlaceConfig::default();
    let mut comps = vec![locked_ic, bad_assoc_cap, bad_fp];
    let _ = energy(&comps, &lib, &cfg, None);

    let params = AnnealParams {
        steps: 500,
        ..AnnealParams::default()
    };
    // Pass locked index (0), valid unlocked with bad assoc_ic (1), invalid fp (2), and OOB index (99).
    let _ = anneal(&mut comps, &lib, &cfg, &[0, 1, 2, 99], &params, None);
    assert_eq!(
        comps[0].placement, locked_placement,
        "anneal must never move or rotate a locked component"
    );
}

#[test]
fn r15_9_gridspec_cover_extents_ceiling_and_empty_cells_in_rect() {
    // Reject negative extents; zero extent yields a 1-cell closed interval [0, 0].
    for (w, h) in [
        (Nm::from_mm(-5.0), Nm::from_mm(10.0)),
        (Nm::from_mm(10.0), Nm::from_mm(-5.0)),
        (Nm(-1), Nm(0)),
    ] {
        assert_eq!(
            GridSpec::cover(w, h, Nm::from_mm(0.5), 2),
            Err(GridError::EmptyGrid)
        );
    }
    let single = GridSpec::cover(Nm(0), Nm(0), Nm::from_mm(0.5), 1).unwrap();
    assert_eq!((single.nx, single.ny), (1, 1));
    // Total node count / i64 axis overflow must be rejected instead of panicking in len()/cell_of().
    assert_eq!(
        GridSpec::cover(Nm(i64::MAX), Nm(1), Nm(1), 1),
        Err(GridError::EmptyGrid)
    );
    assert_eq!(
        GridSpec::cover(Nm(1_000_000_000_000), Nm(1_000_000_000_000), Nm(1), 1),
        Err(GridError::EmptyGrid)
    );

    // Non-divisible size must round up so the grid covers [0, width] x [0, height].
    let w = Nm::from_mm(10.4);
    let h = Nm::from_mm(5.1);
    let pitch = Nm::from_mm(0.5);
    let g = GridSpec::cover(w, h, pitch, 2).unwrap();
    assert_eq!(g.nx, 22);
    assert_eq!(g.ny, 12);
    assert!(g.point_of(g.nx - 1, 0).x >= w);
    assert!(g.point_of(0, g.ny - 1).y >= h);

    // Empty/degenerate grids must emit no cells from cells_in_rect.
    let empty = GridSpec {
        nx: 0,
        ny: 0,
        nlayers: 0,
        pitch: Nm::from_mm(0.5),
        origin: Point::default(),
    };
    assert!(
        empty
            .cells_in_rect(Point::default(), Nm::from_mm(2.0), Nm::from_mm(2.0))
            .is_empty()
    );
}

#[test]
fn r15_11_mechanical_features_stay_inside_compact_boards() {
    for (w_mm, h_mm) in [(5.0, 5.0), (10.0, 10.0), (4.0, 20.0)] {
        let w = Nm::from_mm(w_mm);
        let h = Nm::from_mm(h_mm);
        let feats = mechanical_features(w, h);
        // A 3.2 mm drill at 20% inset breaks through the 4 and 5 mm
        // outlines. Reject the template as a unit, preserving the 10 mm case.
        if w_mm < 10. {
            assert!(feats.is_empty());
            continue;
        }
        assert_eq!(feats.len(), 7);
        for f in &feats {
            assert!(
                f.pos.x.0 > 0 && f.pos.x < w && f.pos.y.0 > 0 && f.pos.y < h,
                "feature {:?} outside {}x{} mm board",
                f,
                w_mm,
                h_mm
            );
        }
        // Fiducials must not invert across the board centre.
        let fids: Vec<_> = feats
            .iter()
            .filter(|f| f.kind == MechKind::Fiducial)
            .collect();
        assert!(fids[0].pos.x < fids[1].pos.x);
        assert!(fids[0].pos.y < fids[2].pos.y);
    }
    assert!(mechanical_features(Nm(0), Nm::from_mm(10.0)).is_empty());
    assert!(mechanical_features(Nm::from_mm(-5.0), Nm::from_mm(10.0)).is_empty());
}

#[test]
fn r15_16_decoupling_proximity_fails_closed_on_nan_max_dist() {
    let lib = vec![
        FootprintDef::new(
            "IC",
            (Nm::from_mm(4.0), Nm::from_mm(4.0)),
            Role::ActiveIc,
            vec![pad(0.0, 0.0, vec![LayerId(0)], true)],
        ),
        FootprintDef::new(
            "CAP",
            (Nm::from_mm(1.0), Nm::from_mm(1.0)),
            Role::Decoupling,
            vec![pad(0.0, 0.0, vec![LayerId(0)], false)],
        ),
    ];
    let comps = vec![
        Component {
            fp: 0,
            refdes: "U1".into(),
            placement: Placement {
                pos: pt(10.0, 10.0),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 1,
            refdes: "C1".into(),
            placement: Placement {
                pos: pt(10.5, 10.0),
                rot: Rot::R0,
            },
            assoc_ic: Some(0),
            ..Default::default()
        },
    ];
    let rep = decoupling_proximity(&comps, &lib, Length::from_base(f64::NAN));
    assert!(!rep.pass);
    assert_eq!(rep.far_caps.len(), 1);

    // Even with zero decoupling caps, NaN budget must fail closed.
    let empty_rep = decoupling_proximity(&[], &lib, Length::from_base(f64::NAN));
    assert!(!empty_rep.pass);
}

#[test]
fn r15_18_two_row_header_zero_pins_non_negative_courtyard() {
    let fp = FootprintDef::two_row_header("J0", 0, Nm::from_mm(2.54), &[]);
    assert!(fp.pads.is_empty());
    assert!(fp.pad_names.is_empty());
    assert!(fp.courtyard.0.0 >= 0 && fp.courtyard.1.0 >= 0);
}
