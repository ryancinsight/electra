//! Round-8 bug hunt regression tests for `electra-board-field` (`R8-9`, `R8-10`, `R8-13`, `R8-14`).

use aequitas::systems::si::quantities::{
    Dimensionless, Inductance, Length, Power, ThermalConductivity, ThermodynamicTemperature,
};
use electra_board::audit::AuditPolicy;
use electra_board::board::{Board, LayerId, NetClassKind, Track, Via, ViaKind, Zone, ZoneFill};
use electra_board::geom::{GridSpec, Nm, Point};
use electra_board::place::{Component, FootprintDef, PadDef, Placement, Role, Rot};
use electra_board::rules::DesignRules;
use electra_board_field::pipeline::{
    CoOpt, NoDomainAudit, cooptimize_min_area_with_audit, cooptimize_min_layers_with_audit,
    cooptimize_pareto_with_audit, grid_occupancy_shorts,
};
use electra_board_field::superconducting::{CpwError, CpwGeometry, CpwKind, CpwSection};
use electra_board_field::thermal::multilayer::{
    MultilayerThermalSpec, ThermalLayer, ThermalViaColumn, solve_multilayer_3d,
    solve_multilayer_3d_cg,
};
use electra_board_field::thermal::{HeatTransferCoefficient, ThermalConductance};
use electra_network::SolveOptions;

fn pt(x_mm: f64, y_mm: f64) -> Point {
    Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm))
}

fn minimal_two_comp_fixture() -> (
    Board<GridSpec>,
    Vec<Component>,
    Vec<FootprintDef>,
    DesignRules,
) {
    let spec = GridSpec::cover(Nm::from_mm(12.0), Nm::from_mm(12.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let net_a = board.add_net("SIG", NetClassKind::Signal);
    let gnd = board.add_net("GND", NetClassKind::Ground);
    board.zones.push(Zone {
        net: gnd,
        layer: LayerId(1),
        polygon: vec![pt(1.0, 1.0), pt(11.0, 1.0), pt(11.0, 11.0), pt(1.0, 11.0)],
        fill: ZoneFill::Solid,
    });

    let fp = FootprintDef::new(
        "R0603",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Passive,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-0.5), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(0.5), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let comps = vec![
        Component {
            refdes: "R1".into(),
            fp: 0,
            placement: Placement {
                pos: pt(3.0, 6.0),
                rot: Rot::R0,
            },
            nets: vec![Some(net_a), Some(gnd)],
            locked: true,
            ..Default::default()
        },
        Component {
            refdes: "R2".into(),
            fp: 0,
            placement: Placement {
                pos: pt(9.0, 6.0),
                rot: Rot::R0,
            },
            nets: vec![Some(net_a), Some(gnd)],
            locked: true,
            ..Default::default()
        },
    ];
    (board, comps, vec![fp], DesignRules::default())
}

/// R8-9 (#380): `cooptimize_min_layers_with_audit` must skip `0` in `layer_options` without
/// panicking, and `cooptimize_min_area_with_audit` / `cooptimize_pareto_with_audit` must preserve
/// template `zones` (and other pre-populated board features).
#[test]
fn r8_9_search_skips_zero_layers_and_preserves_template_zones() {
    let (tmpl, comps, lib, rules) = minimal_two_comp_fixture();
    let cfg = CoOpt {
        rounds: 0,
        ..Default::default()
    };

    let r_layers = cooptimize_min_layers_with_audit(
        &tmpl,
        &comps,
        &lib,
        &rules,
        &cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        &[0, 2],
    )
    .expect("layer_options=[0, 2] must skip 0 and succeed on 2 layers");
    assert_eq!(r_layers.layer_count, 2);
    assert_eq!(r_layers.board.zones.len(), 1);

    let r_area = cooptimize_min_area_with_audit(
        &tmpl,
        &comps,
        &lib,
        &rules,
        &cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        &[(Nm::from_mm(12.0), Nm::from_mm(12.0))],
    )
    .expect("min_area must return a candidate");
    assert_eq!(
        r_area.board.zones.len(),
        1,
        "cooptimize_min_area_with_audit must preserve template zones"
    );

    let pareto = cooptimize_pareto_with_audit(
        &tmpl,
        &comps,
        &lib,
        &rules,
        &cfg,
        &AuditPolicy::default(),
        &NoDomainAudit,
        &[(Nm::from_mm(12.0), Nm::from_mm(12.0))],
        &[0, 2],
        &[0.0],
    );
    assert_eq!(pareto.len(), 1);
    assert_eq!(
        pareto[0].result.board.zones.len(),
        1,
        "cooptimize_pareto_with_audit must preserve template zones"
    );
}

/// R8-10 (#380): `grid_occupancy_shorts` must detect mid-track crossings and must NOT false-positive
/// on stacked non-overlapping blind/buried vias at the same `(x, y)` column.
#[test]
fn r8_10_grid_occupancy_shorts_mid_track_crossing_and_stacked_blind_vias() {
    let spec = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(1.0), 4).unwrap();

    // (a) Mid-track crossing on layer 0 (no shared endpoints!).
    let mut cross = Board::new(spec);
    let a = cross.add_net("A", NetClassKind::Signal);
    let b = cross.add_net("B", NetClassKind::Signal);
    cross.tracks.push(Track {
        start: pt(1.0, 5.0),
        end: pt(9.0, 5.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: a,
    });
    cross.tracks.push(Track {
        start: pt(5.0, 1.0),
        end: pt(5.0, 9.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: b,
    });
    assert!(
        grid_occupancy_shorts(&cross) >= 1,
        "mid-track crossing at (5, 5) must be detected as a short"
    );

    // (b) Stacked non-overlapping blind vias (L0..L1 and L2..L3) at the same (x, y): NO short!
    let mut stacked = Board::new(spec);
    let a = stacked.add_net("A", NetClassKind::Signal);
    let b = stacked.add_net("B", NetClassKind::Signal);
    stacked.vias.push(Via {
        pos: pt(5.0, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.3),
        net: a,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Blind,
        filled: false,
    });
    stacked.vias.push(Via {
        pos: pt(5.0, 5.0),
        drill: Nm::from_mm(0.15),
        diameter: Nm::from_mm(0.3),
        net: b,
        from: LayerId(2),
        to: LayerId(3),
        kind: ViaKind::Blind,
        filled: false,
    });
    assert_eq!(
        grid_occupancy_shorts(&stacked),
        0,
        "non-overlapping stacked blind vias (0..=1 vs 2..=3) must NOT be flagged as a short"
    );

    // (c) Overlapping blind/buried vias (L0..L2 and L1..L3) at the same (x, y): SHORT!
    stacked.vias[0].to = LayerId(2);
    stacked.vias[1].from = LayerId(1);
    assert!(
        grid_occupancy_shorts(&stacked) >= 1,
        "overlapping vias on shared layers (1, 2) must be detected as a short"
    );
}

/// R8-13 (#380): `CpwSection::solve` must return `Err(CpwError::InvalidGeometry)` instead of `Ok`
/// with `NaN`/`inf` fields when `s / w < 1e-15` rounds `k0` to `1.0`.
#[test]
fn r8_13_cpw_rejects_degenerate_k0_rounding_to_one() {
    for kind in [CpwKind::Unbacked, CpwKind::ConductorBacked] {
        let geom = CpwGeometry {
            center_width: Length::from_base(1.0),
            slot_gap: Length::from_base(1e-16),
            substrate_thickness: Length::from_base(500e-6),
            film_thickness: Length::from_base(100e-9),
            relative_permittivity: Dimensionless::from_base(11.45),
            kind,
        };
        let err = CpwSection::solve(geom, Inductance::from_base(1e-12)).unwrap_err();
        assert_eq!(err, CpwError::InvalidGeometry);
    }
}

/// R8-14 (#380): `solve_multilayer_3d` and `solve_multilayer_3d_cg` must not overflow on
/// `via.lower_layer == usize::MAX`.
#[test]
fn r8_14_multilayer_thermal_via_usize_max_does_not_overflow() {
    let grid = GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(2.0), 2).unwrap();
    let layer = ThermalLayer {
        thickness: Length::from_base(0.8e-3),
        k_in_plane: ThermalConductivity::from_base(20.0),
        k_through_plane: ThermalConductivity::from_base(1.0),
    };
    let spec = MultilayerThermalSpec {
        grid,
        layers: vec![layer, layer],
        ambient: ThermodynamicTemperature::from_base(298.15),
        h_top: HeatTransferCoefficient::from_base(10.0),
        h_bottom: HeatTransferCoefficient::from_base(10.0),
        edge_dirichlet: false,
        edge_convection: None,
    };
    let n_total = grid.nx * grid.ny * 2;
    let mut sources = vec![Power::default(); n_total];
    sources[0] = Power::from_base(1.0);
    let bad_vias = vec![ThermalViaColumn {
        ix: 0,
        iy: 0,
        lower_layer: usize::MAX,
        conductance: ThermalConductance::from_base(0.5),
    }];

    let f_sor = solve_multilayer_3d(&spec, &sources, &bad_vias, &[], 50);
    assert!(f_sor.peak().into_base().is_finite());

    let f_cg =
        solve_multilayer_3d_cg(&spec, &sources, &bad_vias, &[], SolveOptions::default()).unwrap();
    assert!(f_cg.peak().into_base().is_finite());
}

/// R8-10 hardening: `grid_occupancy_shorts` must detect 45-degree diagonal X-crossings on the
/// same copper layer while allowing parallel diagonal tracks on adjacent squares.
#[test]
fn r8_10_grid_occupancy_shorts_detects_diagonal_x_crossing() {
    let spec = GridSpec::cover(Nm::from_mm(4.0), Nm::from_mm(4.0), Nm::from_mm(1.0), 2).unwrap();
    let mut x_cross = Board::new(spec);
    let n0 = x_cross.add_net("N0", NetClassKind::Signal);
    let n1 = x_cross.add_net("N1", NetClassKind::Signal);
    // Track 0: (1, 1) -> (2, 2); Track 1: (1, 2) -> (2, 1) — X-crossing at (1.5, 1.5)!
    x_cross.tracks.push(Track {
        start: pt(1.0, 1.0),
        end: pt(2.0, 2.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n0,
    });
    x_cross.tracks.push(Track {
        start: pt(1.0, 2.0),
        end: pt(2.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: n1,
    });
    assert!(
        grid_occupancy_shorts(&x_cross) >= 1,
        "45-degree X-crossing on the same layer must be detected as a short"
    );

    // Parallel diagonal tracks on adjacent unit squares must NOT false-positive.
    let mut parallel = Board::new(spec);
    let p0 = parallel.add_net("P0", NetClassKind::Signal);
    let p1 = parallel.add_net("P1", NetClassKind::Signal);
    parallel.tracks.push(Track {
        start: pt(0.0, 0.0),
        end: pt(1.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: p0,
    });
    parallel.tracks.push(Track {
        start: pt(1.0, 0.0),
        end: pt(2.0, 1.0),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: p1,
    });
    assert_eq!(
        grid_occupancy_shorts(&parallel),
        0,
        "parallel diagonal tracks on adjacent unit squares must NOT be flagged as shorts"
    );
}

/// R8-13 hardening: `CpwSection::solve` must not overflow `sqrt(L_tot / C_g)` on large finite
/// kinetic inductance where `L_tot` and `C_g` are both finite, and must still reject overflowed
/// geometries.
#[test]
fn r8_13_cpw_handles_large_finite_kinetic_inductance_without_z0_overflow() {
    let geom = CpwGeometry {
        center_width: Length::from_base(10e-6),
        slot_gap: Length::from_base(6e-6),
        substrate_thickness: Length::from_base(500e-6),
        film_thickness: Length::from_base(100e-9),
        relative_permittivity: Dimensionless::from_base(11.45),
        kind: CpwKind::Unbacked,
    };
    let sec = CpwSection::solve(geom, Inductance::from_base(1e293))
        .expect("finite L_tot ~ 1e299 H/m and C_g ~ 1.6e-10 F/m have finite Z0 ~ 1e154 Ohm");
    assert!(sec.characteristic_impedance.into_base().is_finite());
    assert!(sec.phase_velocity.into_base().is_finite());
    assert!(sec.phase_velocity.into_base() > 0.0);
}
