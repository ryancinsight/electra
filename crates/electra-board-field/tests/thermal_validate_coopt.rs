//! Integration and parity tests for Phase 2A parity fills, `thermal`, `audit`, `verify`,
//! `validate`, `electra_board::pipeline::place_board`, and `electra_board_field::pipeline`.

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

use aequitas::systems::si::{
    quantities::{
        Area, Capacitance, Dimensionless, ElectricCurrent, ElectricalImpedance, Frequency,
        HeatCapacity, Inductance, Length, Power, ReciprocalTemperature, TemperatureDifference,
        ThermalConductivity, ThermodynamicTemperature, VolumetricPowerDensity,
    },
    units::{Millimeter, Ohm},
};
use electra_ac::conductor::ANNEALED_COPPER_RESISTIVITY;
use electra_board::{
    audit::{AuditPolicy, FaultReport},
    board::{Board, LayerId, NetClassKind, NetId, Track, Via, ViaKind},
    cost::PhysicsCost,
    geom::{GridSpec, Nm, Point},
    pipeline::{pad_entry_stubs_for_components, place_to_board},
    place::{
        AnnealParams, Axis, Component, FootprintDef, PadDef, PlaceConfig, PlaceWeights, Placement,
        Role, Rot, component_clearance_violations,
    },
    route::{Grid, NodeId, Router},
    rules::{CreepageRule, DesignRules, ViaPolicy},
};
use electra_board_field::{
    ampacity,
    audit::{
        ElectraFieldAudit, audit, detect_antenna_impedance_mismatch,
        detect_charge_reservoir_violations, detect_decoupling_loop_area_violations,
    },
    pdn_budget,
    pipeline::{
        CoOpt, CoOptHooks, CoOptResult, apply_density_equalization, cooptimize,
        cooptimize_min_area, cooptimize_min_area_with, cooptimize_min_layers,
        cooptimize_min_layers_with, cooptimize_with, cooptimize_with_audit, grid_occupancy_shorts,
        layers_used, role_footprint_dissipation,
    },
    rail::ThermalResistance,
    si_emi,
    thermal::{
        HeatTransferCoefficient, board_thermal_diffusivity, ir_drop, junction_temperature,
        solve_board, solve_board_with_material, solve_electrothermal, solve_poisson,
        solve_poisson_with_material, temperature_derated_resistance, thermal_time_constant,
        thermal_via_conductance, thermal_via_conductance_with_material, transient_rise,
    },
    validate::{
        Bound, Check, PhysicsReport, check_transmission_line_lengths, core_checks, group_skew,
        microvia_aspect_check, min_hv_spacing, net_length, transmission_line_threshold, via_census,
        worst_ampacity_margin,
    },
    verify::verify_all,
};

// ── Phase 2A Parity Fills ────────────────────────────────────────────────────────────────────────

#[test]
fn parity_fills_track_resistance_pdn_impedance_and_si_emi() {
    // track_resistance: 50 mm of 0.25 mm 1 oz copper
    let r = ampacity::track_resistance(
        Length::from_unit::<Millimeter>(50.0),
        Length::from_unit::<Millimeter>(0.25),
        ampacity::CopperWeight::from_oz_per_ft2(1.0),
        ANNEALED_COPPER_RESISTIVITY,
    );
    let expected_r = ANNEALED_COPPER_RESISTIVITY.into_base() * 0.05
        / (0.25e-3
            * ampacity::copper_thickness(ampacity::CopperWeight::from_oz_per_ft2(1.0)).into_base());
    assert!((r.into_base() - expected_r).abs() < 1e-12);
    assert_eq!(
        ampacity::track_resistance(
            Length::from_base(0.05),
            Length::from_base(0.0),
            ampacity::CopperWeight::from_oz_per_ft2(1.0),
            ANNEALED_COPPER_RESISTIVITY,
        )
        .into_base(),
        0.0
    );

    // pdn_impedance_at_freq: at SRF of 100 nF + 0.5 nH + 50 mOhm, |Z| == ESR = 0.05 Ohm
    let c = Capacitance::from_base(100e-9);
    let esr = ElectricalImpedance::from_unit::<Ohm>(0.05);
    let esl = Inductance::from_base(0.5e-9);
    let srf = pdn_budget::self_resonant_frequency(esl, c);
    let z_srf = pdn_budget::pdn_impedance_at_freq(&[(c, esr, esl)], srf);
    assert!((z_srf.into_base() - 0.05).abs() < 1e-9);
    assert!(
        pdn_budget::pdn_impedance_at_freq(&[], Frequency::from_base(1e6))
            .into_base()
            .is_infinite()
    );

    let loss_db = |a, b| {
        si_emi::return_loss(a, b)
            .square_law_power()
            .in_unit::<aequitas::systems::si::levels::Decibel>()
    };
    let z50 = ElectricalImpedance::from_unit::<Ohm>(50.0);
    let z75 = ElectricalImpedance::from_unit::<Ohm>(75.0);
    assert!(loss_db(z50, z50).is_infinite());
    assert_eq!(
        loss_db(z50, ElectricalImpedance::from_unit::<Ohm>(0.0)),
        0.0
    );
    assert!(
        loss_db(ElectricalImpedance::from_unit::<Ohm>(-1.0), z50).is_infinite()
            && loss_db(ElectricalImpedance::from_unit::<Ohm>(-1.0), z50) < 0.0
    );
    let rl = loss_db(z50, z75);
    assert!((rl - 13.9794).abs() < 1e-3, "rl={rl}");

    // trace_partial_inductance (~6-10 nH/cm for typical PCB trace)
    let l_trace = si_emi::trace_partial_inductance(
        Length::from_unit::<Millimeter>(10.0),
        Length::from_unit::<Millimeter>(0.25),
        Length::from_base(35e-6),
    );
    let l_nh = l_trace.into_base() * 1e9;
    assert!(l_nh > 6.0 && l_nh < 11.0, "l_nh={l_nh}");

    // loop_inductance: 1 mm^2 -> ~1.257 nH
    let l_loop = si_emi::loop_inductance(Area::from_base(1.0e-6));
    assert!((l_loop.into_base() * 1e9 - 1.256_637).abs() < 1e-3);

    // commutation_loops
    let ic_fp = FootprintDef::new(
        "IC",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: true,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: true,
            },
        ],
    );
    let cap_fp = FootprintDef::new(
        "C",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Decoupling,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let lib = vec![ic_fp, cap_fp];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(NetId(0)), Some(NetId(1))],
            refdes: "U1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 1,
            nets: vec![Some(NetId(0)), Some(NetId(1))],
            refdes: "C1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(13.0)),
                rot: Rot::R0,
            },
            assoc_ic: Some(0),
            ..Default::default()
        },
    ];
    let loops = si_emi::commutation_loops(&comps, &lib);
    assert_eq!(loops.len(), 1);
    // 2 mm wide x 3 mm tall rectangle = 6 mm^2 = 6e-6 m^2
    assert!((loops[0].area.into_base() - 6.0e-6).abs() < 1e-12);
    assert!(loops[0].inductance.into_base() > 0.0);
}

// ── Thermal ──────────────────────────────────────────────────────────────────────────────────────

#[test]
fn thermal_transient_vias_poisson_electrothermal_and_ir_drop() {
    let tau = thermal_time_constant(
        ThermalResistance::from_base(20.0),
        HeatCapacity::from_base(0.5),
    );
    assert!((tau.into_base() - 10.0).abs() < 1e-9);
    let tr = transient_rise(TemperatureDifference::from_base(22.0), tau, tau);
    assert!((tr.into_base() - 22.0 * (1.0 - (-1.0_f64).exp())).abs() < 1e-9);

    let tj = junction_temperature(
        ThermodynamicTemperature::from_base(298.0),
        TemperatureDifference::from_base(22.0),
        ThermalResistance::from_base(40.0),
        Power::from_base(2.0),
    );
    assert!((tj.into_base() - 400.0).abs() < 1e-9);

    let r_hot = temperature_derated_resistance(
        ElectricalImpedance::from_unit::<Ohm>(1.0),
        ThermodynamicTemperature::from_base(293.0),
        ThermodynamicTemperature::from_base(393.0),
        ReciprocalTemperature::from_base(3.93e-3),
    );
    assert!((r_hot.into_base() - 1.393).abs() < 1e-6);

    let g1 = thermal_via_conductance(
        1,
        Length::from_base(0.3e-3),
        Length::from_base(25e-6),
        Length::from_base(1.6e-3),
        ThermalConductivity::from_base(400.0),
    );
    assert!((g1.into_base() - 5.89e-3).abs() < 1e-4);
    assert_eq!(
        thermal_via_conductance(
            0,
            Length::from_base(0.3e-3),
            Length::from_base(25e-6),
            Length::from_base(1.6e-3),
            ThermalConductivity::from_base(400.0),
        )
        .into_base(),
        0.0
    );

    // MMS Poisson test: T*(x,y) = sin(pi x / L) sin(pi y / W)
    let spec = GridSpec::cover(Nm::from_mm(40.0), Nm::from_mm(30.0), Nm::from_mm(1.0), 1).unwrap();
    let (nx, ny) = (spec.nx, spec.ny);
    let h = spec.pitch.length().into_base();
    let l = (nx as f64 - 1.0) * h;
    let w = (ny as f64 - 1.0) * h;
    let kk = PI * PI * (1.0 / (l * l) + 1.0 / (w * w));
    let k_eff = ThermalConductivity::from_base(20.0);
    let exact =
        |ix: usize, iy: usize| (PI * ix as f64 * h / l).sin() * (PI * iy as f64 * h / w).sin();
    let mut q_src = vec![VolumetricPowerDensity::default(); nx * ny];
    for iy in 0..ny {
        for ix in 0..nx {
            q_src[iy * nx + ix] =
                VolumetricPowerDensity::from_base(k_eff.into_base() * kk * exact(ix, iy));
        }
    }
    let field = solve_poisson(
        spec,
        &q_src,
        k_eff,
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(0.0),
        6000,
    );
    let mut max_err = 0.0_f64;
    for iy in 1..(ny - 1) {
        for ix in 1..(nx - 1) {
            let e = (field.temp_rise[iy * nx + ix].into_base() - exact(ix, iy)).abs();
            max_err = max_err.max(e);
        }
    }
    assert!(max_err < 0.01, "MMS error={max_err}");

    // Electrothermal includes Joule heating above component-only solve
    let mut board = Board::new(spec);
    let pwr = board.add_net("PWR", NetClassKind::Power);
    board.tracks.push(Track {
        start: Point::new(Nm::from_mm(5.0), Nm::from_mm(15.0)),
        end: Point::new(Nm::from_mm(35.0), Nm::from_mm(15.0)),
        width: Nm::from_mm(0.25),
        layer: LayerId(0),
        net: pwr,
    });
    let lib = vec![FootprintDef::new(
        "U",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![],
    )];
    let comps = vec![Component {
        fp: 0,
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(20.0), Nm::from_mm(15.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    let t_comp = solve_board(
        spec,
        &comps,
        &lib,
        |_| Power::from_base(1.0),
        k_eff,
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        1000,
    );
    let t_et = solve_electrothermal(
        spec,
        &comps,
        &lib,
        &board,
        |_| Power::from_base(1.0),
        |n| {
            if n == pwr {
                ElectricCurrent::from_base(3.0)
            } else {
                ElectricCurrent::default()
            }
        },
        ampacity::CopperWeight::from_oz_per_ft2(1.0),
        ANNEALED_COPPER_RESISTIVITY,
        k_eff,
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        1000,
    );
    assert!(t_et.peak().into_base() > t_comp.peak().into_base());
    assert!(!t_et.hotspots(0.9).is_empty());

    // IR drop
    let ir_spec =
        GridSpec::cover(Nm::from_mm(60.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 2).unwrap();
    let mut ir_b = Board::new(ir_spec);
    let vpp = ir_b.add_net("VPP", NetClassKind::Hv);
    for step in 0..100 {
        let x0 = step as f64 * 0.5;
        ir_b.tracks.push(Track {
            start: Point::new(Nm::from_mm(x0), Nm::from_mm(5.0)),
            end: Point::new(Nm::from_mm(x0 + 0.5), Nm::from_mm(5.0)),
            width: Nm::from_mm(0.25),
            layer: LayerId(0),
            net: vpp,
        });
    }
    let supply = Point::new(Nm::from_mm(0.0), Nm::from_mm(5.0));
    let drop_1oz = ir_drop(
        &ir_b,
        vpp,
        supply,
        ElectricCurrent::from_base(1.0),
        ampacity::CopperWeight::from_oz_per_ft2(1.0),
        ANNEALED_COPPER_RESISTIVITY,
        40_000,
    )
    .unwrap();
    let expected_drop = ANNEALED_COPPER_RESISTIVITY.into_base() * 0.05
        / (0.25e-3
            * ampacity::copper_thickness(ampacity::CopperWeight::from_oz_per_ft2(1.0)).into_base());
    assert!(
        (drop_1oz.max_drop.into_base() - expected_drop).abs() < 0.01,
        "drop={} expected={expected_drop}",
        drop_1oz.max_drop.into_base()
    );
    let drop_2oz = ir_drop(
        &ir_b,
        vpp,
        supply,
        ElectricCurrent::from_base(1.0),
        ampacity::CopperWeight::from_oz_per_ft2(2.0),
        ANNEALED_COPPER_RESISTIVITY,
        40_000,
    )
    .unwrap();
    assert!(drop_2oz.max_drop.into_base() < drop_1oz.max_drop.into_base());
    assert_eq!(
        ir_drop(
            &ir_b,
            vpp,
            supply,
            ElectricCurrent::default(),
            ampacity::CopperWeight::from_oz_per_ft2(1.0),
            ANNEALED_COPPER_RESISTIVITY,
            100,
        )
        .unwrap()
        .max_drop
        .into_base(),
        0.0
    );
    let empty_b = Board::new(ir_spec);
    assert!(
        ir_drop(
            &empty_b,
            vpp,
            supply,
            ElectricCurrent::from_base(1.0),
            ampacity::CopperWeight::from_oz_per_ft2(1.0),
            ANNEALED_COPPER_RESISTIVITY,
            100,
        )
        .is_none()
    );
}

// ── Audit & Verify ───────────────────────────────────────────────────────────────────────────────

#[test]
fn field_audit_and_verify_all_detect_field_coupled_violations() {
    let spec = GridSpec::cover(Nm::from_mm(40.0), Nm::from_mm(40.0), Nm::from_mm(0.5), 2).unwrap();
    let mut b = Board::new(spec);
    let ant = b.add_net("ANT_TX", NetClassKind::Signal);
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(5.0), Nm::from_mm(5.0)),
        end: Point::new(Nm::from_mm(15.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(2.0), // far from 50 Ohm
        layer: LayerId(0),
        net: ant,
    });
    let rules = DesignRules::holohv();
    let (n_ant, _) = detect_antenna_impedance_mismatch(&b, &rules);
    assert_eq!(n_ant, 1);

    // Matched 0.374 mm width passes 50 Ohm +/- 10 Ohm
    b.tracks[0].width = Nm::from_mm(0.374);
    assert_eq!(detect_antenna_impedance_mismatch(&b, &rules).0, 0);

    // Charge reservoir + decoupling loop area
    let vpp = b.add_net("VPP", NetClassKind::Hv);
    let gnd = b.add_net("GND", NetClassKind::Ground);
    let ic_fp = FootprintDef::new(
        "U",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: true,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.5), Nm::from_mm(0.5)),
                layers: vec![LayerId(0)],
                power_pin: true,
            },
        ],
    )
    .with_i_dd(ElectricCurrent::from_base(1.0));
    let cap_fp = FootprintDef::new(
        "C",
        (Nm::from_mm(2.0), Nm::from_mm(1.0)),
        Role::Decoupling,
        vec![
            PadDef {
                offset: Point::new(Nm::from_mm(-1.0), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.4), Nm::from_mm(0.4)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    )
    .with_capacitance(Capacitance::from_base(100e-12)); // 100 pF * 3.3 V / 5 ns = 0.066 A < 1.0 A
    let lib = vec![ic_fp, cap_fp];
    let comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(vpp), Some(gnd)],
            refdes: "U1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(20.0), Nm::from_mm(20.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 1,
            nets: vec![Some(vpp), Some(gnd)],
            refdes: "C1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(20.0), Nm::from_mm(30.0)), // 20 mm^2 loop > 10 mm^2
                rot: Rot::R0,
            },
            assoc_ic: Some(0),
            ..Default::default()
        },
    ];
    assert_eq!(
        detect_decoupling_loop_area_violations(&comps, &lib, &rules).0,
        1
    );
    assert_eq!(
        detect_charge_reservoir_violations(&comps, &lib, &rules).0,
        1
    );

    b.tracks[0].width = Nm::from_mm(2.0);
    let rep = audit(&b, &comps, &lib, &rules);
    assert_eq!(rep.antenna_impedance_violations, 1);
    assert_eq!(rep.decoupling_loop_area_violations, 1);
    assert_eq!(rep.charge_reservoir_violations, 1);
    assert!(!rep.hard_drc_clean());

    let ver = verify_all(
        &b,
        &comps,
        &lib,
        &rules,
        PhysicsReport::new(vec![Check::Rise(Bound::upper(
            "thermal rise",
            TemperatureDifference::from_base(10.0),
            TemperatureDifference::from_base(30.0),
        ))]),
        &HashMap::new(),
        &AuditPolicy::default(),
    );
    assert!(!ver.drc_clean());
    assert!(!ver.all_pass);
    let _ = ElectraFieldAudit;
}

// ── Validate ─────────────────────────────────────────────────────────────────────────────────────

#[test]
fn validate_checks_census_skew_and_transmission_line() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 2).unwrap();
    let mut b = Board::new(spec);
    let hv = b.add_net("VPP", NetClassKind::Hv);
    let gnd = b.add_net("GND", NetClassKind::Ground);
    let clk = b.add_net("CLK", NetClassKind::Signal);
    let d1 = b.add_net("D1", NetClassKind::Signal);

    b.vias.push(Via {
        pos: Point::new(Nm::from_mm(2.0), Nm::from_mm(2.0)),
        drill: Nm::from_mm(0.3),
        diameter: Nm::from_mm(0.6),
        net: hv,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Through,
        filled: false,
    });
    b.vias.push(Via {
        pos: Point::new(Nm::from_mm(5.0), Nm::from_mm(2.0)),
        drill: Nm::from_mm(0.1),
        diameter: Nm::from_mm(0.25),
        net: gnd,
        from: LayerId(0),
        to: LayerId(1),
        kind: ViaKind::Micro,
        filled: true,
    });
    // Center pitch 3.0 mm minus via radii (0.3 mm + 0.125 mm) = 2.575 mm edge-to-edge.
    assert!((min_hv_spacing(&b).in_unit::<Millimeter>() - 2.575).abs() < 1e-6);

    let census = via_census(&b);
    assert_eq!((census.through, census.micro, census.vippo), (1, 1, 1));

    let rules = DesignRules::holohv();
    assert!(microvia_aspect_check(&b, &rules, Length::from_unit::<Millimeter>(0.09)).passes());
    assert!(!microvia_aspect_check(&b, &rules, Length::from_unit::<Millimeter>(0.2)).passes());

    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(5.0)),
        end: Point::new(Nm::from_mm(6.0), Nm::from_mm(5.0)),
        width: Nm::from_mm(0.1),
        layer: LayerId(0),
        net: clk,
    });
    b.tracks.push(Track {
        start: Point::new(Nm::from_mm(1.0), Nm::from_mm(8.0)),
        end: Point::new(Nm::from_mm(25.0), Nm::from_mm(8.0)),
        width: Nm::from_mm(0.2),
        layer: LayerId(0),
        net: d1,
    });
    assert!((net_length(&b, clk).in_unit::<Millimeter>() - 5.0).abs() < 1e-6);
    assert!((group_skew(&b, &[clk, d1]).in_unit::<Millimeter>() - 19.0).abs() < 1e-6);

    let margin = worst_ampacity_margin(
        &b,
        |n| {
            if n == clk {
                ElectricCurrent::from_base(2.0)
            } else {
                ElectricCurrent::default()
            }
        },
        TemperatureDifference::from_base(10.0),
        ampacity::CopperWeight::from_oz_per_ft2(1.0),
    );
    assert!(margin.into_base() < 0.0);

    let thresh = transmission_line_threshold(Frequency::from_base(1.0e9), None);
    assert!((thresh.in_unit::<Millimeter>() - 14.13).abs() < 0.2);
    let violations = check_transmission_line_lengths(&b, Frequency::from_base(1.0e9), &[], None);
    assert_eq!(violations.len(), 1);
    assert_eq!(violations[0].net, d1);
    assert!(violations[0].is_violation());
    assert!(violations[0].excess().into_base() > 0.0);

    let core = core_checks(
        TemperatureDifference::from_base(20.0),
        TemperatureDifference::from_base(30.0),
        Length::from_unit::<Millimeter>(0.2),
        Dimensionless::from_base(0.1),
        Dimensionless::from_base(0.3),
        0,
        0,
    );
    assert_eq!(core.len(), 5);
    assert!(PhysicsReport::new(core).all_pass);
}

// ── Pipeline (`place_board` + `cooptimize`) ──────────────────────────────────────────────────────

#[test]
fn place_board_bga_fanout_halos_and_pad_entry_stubs() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("A", NetClassKind::Signal);
    let b = board.add_net("B", NetClassKind::Signal);
    let lib = vec![FootprintDef::bga("U", 3, 3, Nm::from_mm(1.0), &[])];
    let mut nets = vec![None; 9];
    nets[4] = Some(a);
    nets[0] = Some(b);
    let comps = vec![Component {
        fp: 0,
        nets,
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    let inputs = place_to_board(&mut board, &comps, &lib, &DesignRules::holohv());
    assert_eq!(board.vias.len(), 2);
    assert!(board.vias.iter().all(|v| v.from == LayerId(0)
        && v.to == LayerId(3)
        && v.kind == ViaKind::Through
        && v.filled));
    let mut esc_layers: Vec<usize> = inputs
        .terminals
        .iter()
        .flat_map(|t| t.terminal_groups.iter())
        .map(|g| spec.node_coords(g[0].0).2)
        .collect();
    esc_layers.sort_unstable();
    assert_eq!(esc_layers, vec![1, 2]);

    let hdi = DesignRules {
        via_policy: ViaPolicy::Hdi,
        ..DesignRules::holohv()
    };
    let mut board_hdi = Board::new(spec);
    let a_hdi = board_hdi.add_net("A", NetClassKind::Signal);
    let mut nets_hdi = vec![None; 9];
    nets_hdi[4] = Some(a_hdi);
    let comps_hdi = vec![Component {
        fp: 0,
        nets: nets_hdi,
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    place_to_board(&mut board_hdi, &comps_hdi, &lib, &hdi);
    assert_eq!(board_hdi.vias[0].kind, ViaKind::Micro);

    // Off-grid pad produces an entry stub via pad_entry_stubs_for_components
    let mut stub_board = Board::new(spec);
    let s = stub_board.add_net("S", NetClassKind::Signal);
    let smd_lib = vec![FootprintDef::new(
        "P",
        (Nm::from_mm(1.0), Nm::from_mm(1.0)),
        Role::Passive,
        vec![PadDef {
            offset: Point::new(Nm(0), Nm(0)),
            size: (Nm::from_mm(0.3), Nm::from_mm(0.3)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    )];
    let smd_comps = vec![Component {
        fp: 0,
        nets: vec![Some(s)],
        refdes: "R1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(5.15), Nm::from_mm(5.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    assert_eq!(
        pad_entry_stubs_for_components(
            &mut stub_board,
            &smd_comps,
            &smd_lib,
            &DesignRules::holohv()
        ),
        1
    );
}

#[test]
fn routes_respect_foreign_pad_halos_and_unconnected_copper() {
    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(8.0), Nm::from_mm(0.5), 2).unwrap();
    let mut board = Board::new(spec);
    let a = board.add_net("A", NetClassKind::Hv);
    let fp = FootprintDef::new(
        "P",
        (Nm::from_mm(2.0), Nm::from_mm(2.0)),
        Role::ActiveIc,
        vec![PadDef {
            offset: Point::new(Nm(0), Nm(0)),
            size: (Nm::from_mm(1.0), Nm::from_mm(1.0)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    );
    let lib = vec![fp];
    let comp = |refdes: &str, net, x| Component {
        fp: 0,
        nets: vec![net],
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(4.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let comps = vec![
        comp("A1", Some(a), 2.0),
        comp("NC", None, 10.0),
        comp("A2", Some(a), 18.0),
    ];
    let inputs = place_to_board(&mut board, &comps, &lib, &DesignRules::holohv());
    let nc_halo: HashSet<NodeId> = inputs
        .obstacles
        .iter()
        .filter(|o| o.net.is_none())
        .flat_map(|o| o.nodes_hv.iter().copied())
        .collect();
    assert!(!nc_halo.is_empty());

    let cost = PhysicsCost::new(
        spec,
        &board,
        &DesignRules::holohv(),
        CreepageRule::holohv(),
        1.0,
        1.0,
    );
    let mut router = Router::new(Grid::new(spec), cost);
    let outcome = router.route_with_obstacles(&inputs.terminals, &inputs.obstacles);
    assert!(outcome.complete);
    let a_nodes: HashSet<NodeId> = outcome.routes[0].nodes.iter().copied().collect();
    assert!(a_nodes.is_disjoint(&nc_halo));
}

#[test]
fn cooptimize_produces_short_free_board_and_min_layers_min_area() {
    let spec = GridSpec::cover(Nm::from_mm(40.0), Nm::from_mm(28.0), Nm::from_mm(0.5), 4).unwrap();
    let mut tmpl = Board::new(spec);
    let nets: Vec<NetId> = (0..4)
        .map(|i| {
            let class = if i == 0 {
                NetClassKind::Hv
            } else {
                NetClassKind::Signal
            };
            tmpl.add_net(format!("N{i}"), class)
        })
        .collect();

    let fp = FootprintDef::new(
        "Q",
        (Nm::from_mm(3.0), Nm::from_mm(3.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(-Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let lib = vec![fp];
    let mk = |a: NetId, b: NetId, x, y, refdes: &str| Component {
        fp: 0,
        nets: vec![Some(a), Some(b)],
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let comps = vec![
        mk(nets[0], nets[1], 7.0, 7.0, "U1"),
        mk(nets[1], nets[2], 33.0, 7.0, "U2"),
        mk(nets[2], nets[3], 7.0, 21.0, "U3"),
        mk(nets[3], nets[0], 33.0, 21.0, "U4"),
        mk(nets[0], nets[2], 20.0, 7.0, "U5"),
        mk(nets[1], nets[3], 20.0, 21.0, "U6"),
    ];

    let cfg = CoOpt {
        rounds: 3,
        patience: 2,
        place: PlaceConfig {
            board: (Nm::from_mm(40.0), Nm::from_mm(28.0)),
            margin: Nm::from_mm(1.0),
            thermal_spacing: Nm::from_mm(6.0),
            courtyard_clearance: Nm::from_mm(0.5),
            weights: PlaceWeights::default(),
            isolation_axis: Axis::X,
        },
        anneal: AnnealParams {
            steps: 3_000,
            ..Default::default()
        },
        emi_weight: 0.0,
        ..Default::default()
    };
    let r = cooptimize(&tmpl, comps.clone(), &lib, &DesignRules::holohv(), &cfg);
    assert!(r.complete);
    assert!(r.legal);
    assert_eq!(r.report.via_adjacency, 0);
    assert_eq!(r.report.dangling, 0);
    assert_eq!(grid_occupancy_shorts(&r.board), 0);

    // min_layers / min_area on trivial 2-part template
    let mut simple_tmpl = Board::new(spec);
    let sa = simple_tmpl.add_net("A", NetClassKind::Signal);
    let sb = simple_tmpl.add_net("B", NetClassKind::Signal);
    let simple_comps = vec![mk(sa, sa, 10.0, 10.0, "U1"), mk(sb, sb, 30.0, 20.0, "U2")];
    let simple_cfg = CoOpt {
        rounds: 2,
        patience: 2,
        place: PlaceConfig {
            board: (Nm::from_mm(40.0), Nm::from_mm(28.0)),
            margin: Nm::from_mm(1.0),
            courtyard_clearance: Nm::from_mm(0.5),
            ..Default::default()
        },
        anneal: AnnealParams {
            steps: 2_000,
            ..Default::default()
        },
        ..Default::default()
    };
    let min_l = cooptimize_min_layers(
        &simple_tmpl,
        &simple_comps,
        &lib,
        &DesignRules::holohv(),
        &simple_cfg,
        &[2, 4],
    )
    .expect("non-empty layer options");
    assert!(min_l.manufacturing_clean(&lib, &simple_cfg));
    assert!(min_l.manufacturing_blockers(&lib, &simple_cfg).is_empty());

    let min_a = cooptimize_min_area(
        &simple_tmpl,
        &simple_comps,
        &lib,
        &DesignRules::holohv(),
        &simple_cfg,
        &[
            (Nm::from_mm(16.0), Nm::from_mm(16.0)),
            (Nm::from_mm(24.0), Nm::from_mm(24.0)),
            (Nm::from_mm(48.0), Nm::from_mm(48.0)),
        ],
    )
    .expect("non-empty size options");
    assert!(min_a.complete && min_a.legal);
    let w_nm = (min_a.board.spec.nx as i64 - 1) * min_a.board.spec.pitch.0;
    assert!(w_nm < Nm::from_mm(48.0).0);
}

#[test]
fn thermal_density_emi_and_symmetric_seeding_guidance() {
    let spec = GridSpec::cover(Nm::from_mm(60.0), Nm::from_mm(40.0), Nm::from_mm(0.5), 4).unwrap();
    let mut tmpl = Board::new(spec);
    let nets: Vec<NetId> = (0..4)
        .map(|i| tmpl.add_net(format!("P{i}"), NetClassKind::Signal))
        .collect();

    let ic = FootprintDef::new(
        "HOT",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::ActiveIc,
        vec![
            PadDef {
                offset: Point::new(-Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let lib = vec![ic];
    let mk = |net: NetId, x, y, refdes: &str| Component {
        fp: 0,
        nets: vec![Some(net), Some(net)],
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            rot: Rot::R0,
        },
        ..Default::default()
    };

    // Thermal guidance lowers peak vs thermal-blind
    let clustered = vec![
        mk(nets[0], 28.0, 20.0, "U1"),
        mk(nets[1], 31.0, 20.0, "U2"),
        mk(nets[2], 34.0, 20.0, "U3"),
    ];
    let base = PlaceConfig {
        board: (Nm::from_mm(60.0), Nm::from_mm(40.0)),
        margin: Nm::from_mm(2.0),
        thermal_spacing: Nm::from_mm(1.0),
        courtyard_clearance: Nm::from_mm(1.0),
        weights: PlaceWeights::default(),
        isolation_axis: Axis::X,
    };
    let run_thermal = |tw: f64| -> CoOptResult {
        let cfg = CoOpt {
            rounds: 5,
            patience: 5,
            place: base,
            anneal: AnnealParams {
                steps: 4_000,
                ..Default::default()
            },
            thermal_weight: tw,
            seed_groups: false,
            ..Default::default()
        };
        cooptimize(&tmpl, clustered.clone(), &lib, &DesignRules::holohv(), &cfg)
    };
    let peak = |r: &CoOptResult| -> f64 {
        solve_board(
            spec,
            &r.comps,
            &lib,
            role_footprint_dissipation,
            ThermalConductivity::from_base(20.0),
            Length::from_base(1.6e-3),
            HeatTransferCoefficient::from_base(10.0),
            150,
        )
        .peak()
        .into_base()
    };
    let off = run_thermal(0.0);
    let on = run_thermal(8.0);
    assert!(off.complete && on.complete);
    assert!(peak(&on) < peak(&off));

    // Symmetric seeding distributes 4 identical co-located ICs without overlap
    let colocated = vec![
        mk(nets[0], 30.0, 20.0, "U1"),
        mk(nets[1], 30.0, 20.0, "U2"),
        mk(nets[2], 30.0, 20.0, "U3"),
        mk(nets[3], 30.0, 20.0, "U4"),
    ];
    let sym_cfg = CoOpt {
        rounds: 4,
        patience: 2,
        place: PlaceConfig {
            board: (Nm::from_mm(60.0), Nm::from_mm(40.0)),
            margin: Nm::from_mm(2.0),
            thermal_spacing: Nm::from_mm(8.0),
            courtyard_clearance: Nm::from_mm(0.5),
            weights: PlaceWeights::default(),
            isolation_axis: Axis::X,
        },
        anneal: AnnealParams {
            steps: 4_000,
            ..Default::default()
        },
        emi_weight: 0.0,
        ..Default::default()
    };
    let sym_res = cooptimize(&tmpl, colocated, &lib, &DesignRules::holohv(), &sym_cfg);
    assert!(component_clearance_violations(&sym_res.comps, &lib, Nm::from_mm(0.5)).is_empty());
}

#[test]
fn density_equalization_and_cooptimize_with_hooks() {
    // 1. Direct verification of `apply_density_equalization`: five clustered passive parts
    //    must spread outward to lower the area-density Poisson peak without violating clearance.
    let spec = GridSpec::cover(Nm::from_mm(60.0), Nm::from_mm(40.0), Nm::from_mm(0.5), 4).unwrap();
    let mut tmpl = Board::new(spec);
    let nets: Vec<NetId> = (0..5)
        .map(|i| tmpl.add_net(format!("TX_{i}"), NetClassKind::Signal))
        .collect();
    let passive = FootprintDef::new(
        "PASV",
        (Nm::from_mm(4.0), Nm::from_mm(4.0)),
        Role::Passive,
        vec![
            PadDef {
                offset: Point::new(-Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
            PadDef {
                offset: Point::new(Nm::from_mm(1.0), Nm(0)),
                size: (Nm::from_mm(0.8), Nm::from_mm(0.8)),
                layers: vec![LayerId(0)],
                power_pin: false,
            },
        ],
    );
    let lib = vec![passive];
    let mk = |net: NetId, x, y, refdes: &str| Component {
        fp: 0,
        nets: vec![Some(net), Some(net)],
        refdes: refdes.into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(x), Nm::from_mm(y)),
            rot: Rot::R0,
        },
        ..Default::default()
    };
    let mut clustered = vec![
        mk(nets[0], 25.0, 20.0, "R1"),
        mk(nets[1], 30.0, 20.0, "R2"),
        mk(nets[2], 35.0, 20.0, "R3"),
        mk(nets[3], 30.0, 15.0, "R4"),
        mk(nets[4], 30.0, 25.0, "R5"),
    ];
    let cfg = CoOpt {
        rounds: 2,
        patience: 2,
        place: PlaceConfig {
            board: (Nm::from_mm(60.0), Nm::from_mm(40.0)),
            margin: Nm::from_mm(2.0),
            thermal_spacing: Nm::from_mm(0.0),
            courtyard_clearance: Nm::from_mm(0.5),
            weights: PlaceWeights::default(),
            isolation_axis: Axis::X,
        },
        anneal: AnnealParams {
            steps: 1_500,
            ..Default::default()
        },
        density_weight: 10.0,
        seed_groups: false,
        ..Default::default()
    };
    let area_peak = |cs: &[Component]| -> f64 {
        electra_board_field::pipeline::density_potential(spec, cs, &lib)
            .iter()
            .map(|d| d.into_base())
            .fold(0.0, f64::max)
    };
    // A rotated odd-nanometre courtyard hits a half-nm upper bound.
    // Freeze the integer result of the pre-migration board projection.
    let mut odd = clustered.clone();
    let mut odd_lib = lib.clone();
    odd_lib[0].courtyard = (Nm(3_166_673), Nm(2_500_081));
    odd[1].placement.rot = Rot::R90;
    odd[4].placement.pos.x = Nm(29_046_246);
    let odd_spec = GridSpec::cover(Nm(60_000_000), Nm(40_000_000), Nm(815_433), 4).unwrap();
    apply_density_equalization(odd_spec, &mut odd, &odd_lib, &[0, 1, 2, 3, 4, 99], &cfg);
    assert_eq!(odd[4].placement.pos.y, Nm(36_749_960));
    let peak_before = area_peak(&clustered);
    // Include an out-of-bounds movable index to verify bounds-safe handling.
    let movable = vec![0, 1, 2, 3, 4, 99];
    apply_density_equalization(spec, &mut clustered, &lib, &movable, &cfg);
    let peak_after = area_peak(&clustered);
    let coords: Vec<_> = clustered
        .iter()
        .map(|part| (part.placement.pos.x.0, part.placement.pos.y.0))
        .collect();
    assert_eq!(
        coords,
        [
            (18_194_987, 18_577_481),
            (27_999_215, 19_062_234),
            (40_128_968, 16_100_434),
            (33_275_453, 4_000_000),
            (38_016_344, 27_645_015)
        ]
    );
    assert!(
        peak_after < peak_before,
        "density equalization must strictly lower density peak: before={peak_before} after={peak_after}"
    );
    assert!(component_clearance_violations(&clustered, &lib, Nm::from_mm(0.5)).is_empty());

    // 2. Verify `cooptimize_with`, `cooptimize_min_layers_with`, and `cooptimize_min_area_with`
    //    apply custom `AuditPolicy` (discriminating against `AuditPolicy::default()`),
    //    `domain_audit` overlay, and propagate results cleanly.
    fn overlay_domain_fault(
        _board: &Board<GridSpec>,
        comps: &[Component],
        _lib: &[FootprintDef],
        _rules: &DesignRules,
        report: &mut FaultReport,
    ) {
        report.risk_score += 42.5;
        if let Some(first) = comps.first() {
            report.hotspots.push(first.placement.pos);
        }
    }

    let hooks = CoOptHooks {
        audit_policy: AuditPolicy {
            high_speed_prefixes: &["TX_"],
            ..AuditPolicy::default()
        },
        domain_audit: Some(overlay_domain_fault),
    };
    let mut tx_tmpl = Board::new(spec);
    let tx0 = tx_tmpl.add_net("TX_0", NetClassKind::Signal);
    let sig1 = tx_tmpl.add_net("SIG_1", NetClassKind::Signal);
    let two_comps = vec![
        Component {
            fp: 0,
            nets: vec![Some(tx0), Some(sig1)],
            refdes: "R1".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(15.0), Nm::from_mm(20.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
        Component {
            fp: 0,
            nets: vec![Some(tx0), Some(sig1)],
            refdes: "R2".into(),
            placement: Placement {
                pos: Point::new(Nm::from_mm(45.0), Nm::from_mm(20.0)),
                rot: Rot::R0,
            },
            ..Default::default()
        },
    ];
    let baseline = cooptimize(
        &tx_tmpl,
        two_comps.clone(),
        &lib,
        &DesignRules::holohv(),
        &cfg,
    );
    assert_eq!(
        baseline.report.reference_plane_absence_violations, 0,
        "default AuditPolicy must not classify Signal net TX_0 as high-speed"
    );
    let hooked = cooptimize_with(
        &tx_tmpl,
        two_comps.clone(),
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &hooks,
    );
    assert!(
        hooked.report.reference_plane_absence_violations > 0,
        "custom AuditPolicy with high_speed_prefixes=[\"TX_\"] must flag TX_0 missing reference plane"
    );
    assert!(
        hooked.report.risk_score >= baseline.report.risk_score + 42.5 - 1e-6,
        "domain_audit risk overlay must appear in CoOptResult.report: hooked={} baseline={}",
        hooked.report.risk_score,
        baseline.report.risk_score
    );
    assert_eq!(layers_used(&hooked.board), hooked.layers_used);

    let min_l = cooptimize_min_layers_with(
        &tx_tmpl,
        &two_comps,
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &hooks,
        &[2, 4],
    )
    .expect("layer options non-empty");
    assert!(min_l.report.reference_plane_absence_violations > 0);
    assert!(min_l.report.risk_score >= 42.5);

    let min_a = cooptimize_min_area_with(
        &tx_tmpl,
        &two_comps,
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &hooks,
        &[(Nm::from_mm(40.0), Nm::from_mm(25.0))],
    )
    .expect("size options non-empty");
    assert!(min_a.report.reference_plane_absence_violations > 0);
    assert!(min_a.report.risk_score >= 42.5);
}

#[test]
fn proteus_material_thermal_wrappers_and_stateful_domain_audit() {
    use std::cell::Cell;

    let spec = GridSpec::cover(Nm::from_mm(20.0), Nm::from_mm(20.0), Nm::from_mm(1.0), 2).unwrap();
    let k_cu_mat =
        proteus::ThermalConductivity::new(ThermalConductivity::from_base(400.0)).unwrap();
    let k_eff_mat =
        proteus::ThermalConductivity::new(ThermalConductivity::from_base(20.0)).unwrap();

    // 1. thermal_via_conductance_with_material matches raw ThermalConductivity
    let g_raw = thermal_via_conductance(
        4,
        Length::from_base(0.3e-3),
        Length::from_base(25e-6),
        Length::from_base(1.6e-3),
        ThermalConductivity::from_base(400.0),
    );
    let g_mat = thermal_via_conductance_with_material(
        4,
        Length::from_base(0.3e-3),
        Length::from_base(25e-6),
        Length::from_base(1.6e-3),
        k_cu_mat,
    );
    assert_eq!(g_raw, g_mat);

    // 2. board_thermal_diffusivity delegates to proteus ThermophysicalProperties
    let props = proteus::ThermophysicalProperties::try_from_quantities(
        aequitas::systems::si::quantities::MassDensity::from_base(8960.0),
        aequitas::systems::si::quantities::SpecificHeatCapacity::from_base(385.0),
        ThermalConductivity::from_base(400.0),
    )
    .unwrap();
    let alpha = board_thermal_diffusivity(&props);
    assert!((alpha.into_base() - 400.0 / (8960.0 * 385.0)).abs() < 1e-12);

    // 3. solve_poisson_with_material and solve_board_with_material match raw solvers
    let mut q_src = vec![VolumetricPowerDensity::default(); spec.nx * spec.ny];
    q_src[(spec.ny / 2) * spec.nx + (spec.nx / 2)] = VolumetricPowerDensity::from_base(1.0e6);
    let p_raw = solve_poisson(
        spec,
        &q_src,
        ThermalConductivity::from_base(20.0),
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        200,
    );
    let p_mat = solve_poisson_with_material(
        spec,
        &q_src,
        k_eff_mat,
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        200,
    );
    assert_eq!(p_raw, p_mat);

    let lib = vec![FootprintDef::new(
        "U",
        (Nm::from_mm(2.0), Nm::from_mm(2.0)),
        Role::ActiveIc,
        vec![PadDef {
            offset: Point::new(Nm(0), Nm(0)),
            size: (Nm::from_mm(0.6), Nm::from_mm(0.6)),
            layers: vec![LayerId(0)],
            power_pin: false,
        }],
    )];
    let mut tmpl = Board::new(spec);
    let n0 = tmpl.add_net("SIG", NetClassKind::Signal);
    let comps = vec![Component {
        fp: 0,
        nets: vec![Some(n0)],
        refdes: "U1".into(),
        placement: Placement {
            pos: Point::new(Nm::from_mm(10.0), Nm::from_mm(10.0)),
            rot: Rot::R0,
        },
        ..Default::default()
    }];
    let b_raw = solve_board(
        spec,
        &comps,
        &lib,
        role_footprint_dissipation,
        ThermalConductivity::from_base(20.0),
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        100,
    );
    let b_mat = solve_board_with_material(
        spec,
        &comps,
        &lib,
        role_footprint_dissipation,
        k_eff_mat,
        Length::from_base(1.6e-3),
        HeatTransferCoefficient::from_base(10.0),
        100,
    );
    assert_eq!(b_raw, b_mat);

    // 4. Stateful closure DomainAudit via cooptimize_with_audit
    let calls = Cell::new(0usize);
    let bonus = 17.25_f64;
    let cfg = CoOpt {
        rounds: 1,
        patience: 1,
        place: PlaceConfig {
            board: (Nm::from_mm(20.0), Nm::from_mm(20.0)),
            margin: Nm::from_mm(1.0),
            courtyard_clearance: Nm::from_mm(0.5),
            ..Default::default()
        },
        anneal: AnnealParams {
            steps: 100,
            ..Default::default()
        },
        ..Default::default()
    };
    let audit = |_board: &Board<GridSpec>,
                 _comps: &[Component],
                 _lib: &[FootprintDef],
                 _rules: &DesignRules,
                 report: &mut FaultReport| {
        calls.set(calls.get() + 1);
        report.risk_score += bonus;
    };
    let result = cooptimize_with_audit(
        &tmpl,
        comps,
        &lib,
        &DesignRules::holohv(),
        &cfg,
        &AuditPolicy::default(),
        &audit,
    );
    assert!(calls.get() >= 1);
    assert!(result.report.risk_score >= bonus - 1e-6);
}
