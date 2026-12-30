//! Integration tests for single-component sizing/selection, IEC 60063 E-series snapping,
//! constrained mixed-variable NSGA-II component-group optimization, and all 4 canonical
//! group optimizers (power stage, AFE, RF matching stage, mixed-technology PDN capacitor bank).
use aequitas::systems::si::quantities::{
    Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency, Inductance,
    Mass, Power, ThermodynamicTemperature,
};
use electra_ac::components::{
    CapacitorSpec, CapacitorTechnology, Supercapacitor, SupercapacitorKind, SupercapacitorSpec,
};
use electra_circuit::components::OpAmpMacro;
use electra_circuit::optimize::{
    AfeSpec, CapBankEntry, CapBankSpec, CatalogCandidate, GroupEvaluation, GroupParetoOptions,
    GroupVariable, PowerStageSpec, PowerSwitchTech, PreferredSeries, RatingLimits, RfStageDevice,
    RfStageSpec, SingleComponentSpec, optimize_afe_group, optimize_capacitor_bank_group,
    optimize_power_stage_group, optimize_rf_stage_group, optimize_single_component,
    pareto_optimize_component_group, rank_component_catalog,
};

#[test]
fn preferred_series_snapping_and_derating() {
    for series in [
        PreferredSeries::E6,
        PreferredSeries::E12,
        PreferredSeries::E24,
        PreferredSeries::E96,
        PreferredSeries::E192,
    ] {
        let s = series.snap_nearest(4800.0);
        assert!(series.contains(s, 1e-6), "{series:?} snapped={s}");
        let [lo, hi] = series.snap_neighbors(4800.0);
        assert!(lo <= 4800.0 && hi >= 4800.0 && lo <= hi);
    }
    assert!((PreferredSeries::E12.snap_nearest(4800.0) - 4700.0).abs() < 1e-6);
    assert!((PreferredSeries::E96.snap_nearest(1001.0) - 1000.0).abs() < 1e-6);

    let limits = RatingLimits {
        v_max: ElectricPotential::from_base(100.0),
        i_max: ElectricCurrent::from_base(10.0),
        p_max: Power::from_base(25.0),
        t_max: ThermodynamicTemperature::from_base(423.15),
        derating: 0.8,
    };
    let ok = limits.check(
        ElectricPotential::from_base(70.0),
        ElectricCurrent::from_base(6.0),
        Power::from_base(15.0),
        ThermodynamicTemperature::from_base(380.0),
    );
    assert!(ok.is_within_limits() && ok.max_utilization() < 1.0);
    let bad = limits.check(
        ElectricPotential::from_base(85.0),
        ElectricCurrent::from_base(6.0),
        Power::from_base(15.0),
        ThermodynamicTemperature::from_base(380.0),
    );
    assert!(!bad.is_within_limits() && bad.violations[0] > 0.0);
}

#[test]
fn single_component_and_catalog_ranking() {
    // Minimize (R - 4850)^2 with E12 snapping -> must choose 4700 Ohm.
    let res = optimize_single_component(
        SingleComponentSpec {
            lower: 1000.0,
            upper: 20_000.0,
            series: Some(PreferredSeries::E12),
            max_iterations: 60,
        },
        |r| Ok((r - 4850.0).powi(2)),
        |r| r >= 4000.0,
    )
    .unwrap();
    assert!((res.continuous_value - 4850.0).abs() < 1.0);
    assert!(PreferredSeries::E12.contains(res.selected_value, 1e-6));
    assert!((res.selected_value - 4700.0).abs() < 1e-6);
    assert!(res.feasible);

    // Feasibility constraint forces upper neighbor when lower neighbor violates constraint.
    let res_f = optimize_single_component(
        SingleComponentSpec {
            lower: 1000.0,
            upper: 20_000.0,
            series: Some(PreferredSeries::E12),
            max_iterations: 60,
        },
        |r| Ok((r - 4850.0).powi(2)),
        |r| r >= 5000.0,
    )
    .unwrap();
    assert!(res_f.feasible && (res_f.selected_value - 5600.0).abs() < 1e-6);

    // Technology catalog ranking: eGaN beats IGBT at 1 MHz switching loss; SiC/IGBT beat 100 V SiMOS at 400 V.
    let parts = vec![
        CatalogCandidate {
            name: "SiMOS-100V".into(),
            payload: PowerSwitchTech::SiMosfet,
            objectives: vec![1.5, 0.9],
            constraint_violations: vec![(400.0_f64 / 80.0 - 1.0).max(0.0)],
        },
        CatalogCandidate {
            name: "eGaN-650V".into(),
            payload: PowerSwitchTech::EGanHemt,
            objectives: vec![0.4, 5.2],
            constraint_violations: vec![0.0],
        },
        CatalogCandidate {
            name: "SiC-1200V".into(),
            payload: PowerSwitchTech::SiCMosfet,
            objectives: vec![0.8, 6.5],
            constraint_violations: vec![0.0],
        },
        CatalogCandidate {
            name: "IGBT-1200V".into(),
            payload: PowerSwitchTech::Igbt,
            objectives: vec![6.0, 3.0],
            constraint_violations: vec![0.0],
        },
    ];
    let ranking = rank_component_catalog(&parts, &[1.0, 0.05]).unwrap();
    assert_eq!(ranking.rejected_count, 1);
    assert_eq!(ranking.ranked[0].0.payload, PowerSwitchTech::EGanHemt);
    assert!(!ranking.pareto_indices.is_empty());
}

#[test]
fn generic_group_optimizer_deterministic_replay_and_deb_dominance() {
    let vars = [
        GroupVariable::Continuous {
            name: "x".into(),
            lower: 1.0,
            upper: 10.0,
            series: Some(PreferredSeries::E24),
        },
        GroupVariable::Discrete {
            name: "mode".into(),
            count: 3,
        },
    ];
    let opts = GroupParetoOptions {
        population: 24,
        generations: 15,
        seed: 0xDEAD_BEEF,
        mutation_prob: 0.3,
        polish_steps: 2,
    };
    let eval = |cont: &[f64], disc: &[usize]| {
        let x = cont[0];
        let bonus = disc[0] as f64 * 0.5;
        Ok(GroupEvaluation {
            objectives: vec![x - bonus, (10.0 - x) + bonus],
            constraint_violations: vec![(3.0 - x).max(0.0)],
        })
    };
    let pf1 = pareto_optimize_component_group(&vars, opts, eval).unwrap();
    let pf2 = pareto_optimize_component_group(&vars, opts, eval).unwrap();
    assert!(pf1.feasible_count > 0);
    assert_eq!(pf1.front.len(), pf2.front.len());
    for (a, b) in pf1.front.iter().zip(&pf2.front) {
        assert_eq!(a.discrete, b.discrete);
        assert!((a.continuous[0] - b.continuous[0]).abs() < 1e-12);
        assert!(a.is_feasible());
        assert!(PreferredSeries::E24.contains(a.continuous[0], 1e-6));
    }
}

#[test]
fn canonical_power_stage_afe_rf_and_capacitor_bank_optimizers() {
    let opts = GroupParetoOptions {
        population: 32,
        generations: 20,
        seed: 42,
        mutation_prob: 0.25,
        polish_steps: 2,
    };

    // 1. Power stage 400 V -> 48 V: 100 V SiMOS must NEVER appear in feasible solutions.
    let (pf_hv, sols_hv) = optimize_power_stage_group(
        PowerStageSpec {
            v_in: ElectricPotential::from_base(400.0),
            v_out: ElectricPotential::from_base(48.0),
            i_out: ElectricCurrent::from_base(5.0),
            ambient_temp: ThermodynamicTemperature::from_base(313.15),
            max_ripple: ElectricPotential::from_base(1.0),
            f_sw_min: 100e3,
            f_sw_max: 1e6,
            i_sat: ElectricCurrent::from_base(15.0),
            voltage_derating: 0.8,
        },
        opts,
    )
    .unwrap();
    assert!(
        pf_hv.feasible_count > 0,
        "HV power stage found no feasible design"
    );
    for s in &sols_hv {
        if s.feasible {
            assert_ne!(s.switch_tech, PowerSwitchTech::SiMosfet);
            assert!(PreferredSeries::E12.contains(s.inductance_h, 1e-5));
            assert!(PreferredSeries::E12.contains(s.capacitance_f, 1e-5));
        }
    }

    // 2. AFE group optimizer: E96 resistors & target gain / bandwidth.
    let op_noisy = OpAmpMacro {
        gbw: Frequency::from_base(20e6),
        voltage_noise_v_per_rt_hz: 20e-9,
        ..Default::default()
    };
    let op_quiet = OpAmpMacro {
        gbw: Frequency::from_base(15e6),
        voltage_noise_v_per_rt_hz: 3e-9,
        ..Default::default()
    };
    let (pf_afe, sols_afe) = optimize_afe_group(
        &AfeSpec {
            opamps: vec![(op_noisy, 0.002), (op_quiet, 0.025)],
            target_gain: 10.0,
            min_bandwidth: Frequency::from_base(200e3),
            temperature: ThermodynamicTemperature::from_base(300.0),
        },
        opts,
    )
    .unwrap();
    assert!(pf_afe.feasible_count > 0, "AFE found no feasible design");
    for s in &sols_afe {
        assert!(PreferredSeries::E96.contains(s.r_f_ohm, 1e-5));
        assert!(PreferredSeries::E96.contains(s.r_g_ohm, 1e-5));
    }

    // 3. RF L-match amplifier stage optimizer: |S11| <= 0.316 (-10 dB return loss).
    let (pf_rf, sols_rf) = optimize_rf_stage_group(
        &RfStageSpec {
            devices: vec![
                RfStageDevice {
                    gm_s: 0.08,
                    c_in_f: 0.4e-12,
                    r_in_ohm: 45.0,
                    nf_min_db: 0.6,
                },
                RfStageDevice {
                    gm_s: 0.14,
                    c_in_f: 0.6e-12,
                    r_in_ohm: 35.0,
                    nf_min_db: 1.2,
                },
            ],
            frequency: Frequency::from_base(2.4e9),
            z0: ElectricalImpedance::from_base(50.0),
        },
        opts,
    )
    .unwrap();
    assert!(pf_rf.feasible_count > 0, "RF stage found no feasible match");
    assert!(sols_rf.iter().any(|s| s.s11_mag <= 0.316));

    // 4. Mixed-technology PDN capacitor bank optimizer (C0G + X7R + Polymer + EDLC)
    let c0g = CapacitorSpec::preset(
        CapacitorTechnology::C0gNp0,
        Capacitance::from_base(100e-9),
        ElectricalImpedance::from_base(0.03),
        Inductance::from_base(0.4e-9),
        ElectricPotential::from_base(16.0),
    );
    let x7r = CapacitorSpec::preset(
        CapacitorTechnology::X7r,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(0.01),
        Inductance::from_base(0.8e-9),
        ElectricPotential::from_base(10.0),
    );
    let poly = CapacitorSpec::preset(
        CapacitorTechnology::PolymerAluminum,
        Capacitance::from_base(220e-6),
        ElectricalImpedance::from_base(0.025),
        Inductance::from_base(3e-9),
        ElectricPotential::from_base(6.3),
    );
    let sc = Supercapacitor::new(SupercapacitorSpec {
        kind: SupercapacitorKind::Edlc,
        immediate_c0: Capacitance::from_base(0.5),
        immediate_kv_f_per_v: 0.05,
        immediate_r: ElectricalImpedance::from_base(0.08),
        delayed_r: ElectricalImpedance::from_base(0.5),
        delayed_c: Capacitance::from_base(0.1),
        longterm_r: ElectricalImpedance::from_base(2.0),
        longterm_c: Capacitance::from_base(0.05),
        leakage_r: ElectricalImpedance::from_base(1e4),
        rated_voltage: ElectricPotential::from_base(5.5),
        mass: Mass::from_base(0.01),
    })
    .unwrap();
    let bank_spec = CapBankSpec {
        entries: vec![
            CapBankEntry {
                spec: c0g,
                unit_cost: 0.05,
                unit_area_mm2: 1.0,
                max_count: 10,
            },
            CapBankEntry {
                spec: x7r,
                unit_cost: 0.12,
                unit_area_mm2: 3.2,
                max_count: 10,
            },
            CapBankEntry {
                spec: poly,
                unit_cost: 0.45,
                unit_area_mm2: 16.0,
                max_count: 6,
            },
        ],
        supercap: Some((sc, 2.5, 80.0)),
        v_nom: ElectricPotential::from_base(3.3),
        v_min: ElectricPotential::from_base(2.8),
        temperature: ThermodynamicTemperature::from_base(298.15),
        min_holdup_j: 0.5,
        target_mask: vec![
            (
                Frequency::from_base(1e3),
                ElectricalImpedance::from_base(1.0),
            ),
            (
                Frequency::from_base(1e5),
                ElectricalImpedance::from_base(0.2),
            ),
            (
                Frequency::from_base(1e7),
                ElectricalImpedance::from_base(0.2),
            ),
        ],
    };
    let (pf_b1, sols_b1) = optimize_capacitor_bank_group(&bank_spec, opts).unwrap();
    let (pf_b2, _) = optimize_capacitor_bank_group(&bank_spec, opts).unwrap();
    assert!(pf_b1.feasible_count > 0, "PDN bank found no feasible mix");
    assert_eq!(pf_b1.front.len(), pf_b2.front.len());
    assert!(
        sols_b1
            .iter()
            .any(|s| s.max_z_ratio <= 1.0 && s.holdup_energy_j >= 0.5)
    );
}

#[test]
fn adversarial_invalid_optimizer_inputs_return_errors() {
    let opts = GroupParetoOptions::default();
    assert!(
        optimize_power_stage_group(
            PowerStageSpec {
                v_in: ElectricPotential::from_base(5.0),
                v_out: ElectricPotential::from_base(12.0), // invalid: v_out > v_in
                i_out: ElectricCurrent::from_base(1.0),
                ambient_temp: ThermodynamicTemperature::from_base(300.0),
                max_ripple: ElectricPotential::from_base(0.1),
                f_sw_min: 100e3,
                f_sw_max: 500e3,
                i_sat: ElectricCurrent::from_base(5.0),
                voltage_derating: 0.8,
            },
            opts,
        )
        .is_err()
    );
    assert!(
        optimize_power_stage_group(
            PowerStageSpec {
                v_in: ElectricPotential::from_base(f64::NAN),
                v_out: ElectricPotential::from_base(5.0),
                i_out: ElectricCurrent::from_base(1.0),
                ambient_temp: ThermodynamicTemperature::from_base(300.0),
                max_ripple: ElectricPotential::from_base(0.1),
                f_sw_min: 100e3,
                f_sw_max: 500e3,
                i_sat: ElectricCurrent::from_base(5.0),
                voltage_derating: 0.8,
            },
            opts,
        )
        .is_err()
    );
    assert!(
        optimize_afe_group(
            &AfeSpec {
                opamps: vec![(OpAmpMacro::default(), 0.01)],
                target_gain: 0.5, // invalid < 1
                min_bandwidth: Frequency::from_base(1e5),
                temperature: ThermodynamicTemperature::from_base(300.0),
            },
            opts,
        )
        .is_err()
    );
    assert!(
        optimize_rf_stage_group(
            &RfStageSpec {
                devices: vec![],
                frequency: Frequency::from_base(2.4e9),
                z0: ElectricalImpedance::from_base(50.0),
            },
            opts,
        )
        .is_err()
    );
    assert!(
        optimize_capacitor_bank_group(
            &CapBankSpec {
                entries: vec![],
                supercap: None,
                v_nom: ElectricPotential::from_base(3.3),
                v_min: ElectricPotential::from_base(2.8),
                temperature: ThermodynamicTemperature::from_base(300.0),
                min_holdup_j: 0.0,
                target_mask: vec![],
            },
            opts,
        )
        .is_err()
    );
    assert!(
        optimize_single_component(
            SingleComponentSpec {
                lower: -1.0,
                upper: 10.0,
                series: Some(PreferredSeries::E12),
                max_iterations: 20,
            },
            |x| Ok(x * x),
            |_| true,
        )
        .is_err()
    );
}

#[test]
fn regression_issue_299_strict_eseries_bounds_pareto_spread_and_device_validation() {
    // Non-E12 upper bound 5000.0 must snap to 4700.0 (strictly inside E12), never clamped 5000.0.
    let res = optimize_single_component(
        SingleComponentSpec {
            lower: 1000.0,
            upper: 5000.0,
            series: Some(PreferredSeries::E12),
            max_iterations: 60,
        },
        |r| Ok((r - 4900.0).powi(2)),
        |_| true,
    )
    .unwrap();
    assert!(
        PreferredSeries::E12.contains(res.selected_value, 1e-6),
        "selected value must be strictly in E12, got {}",
        res.selected_value
    );
    assert!((res.selected_value - 4700.0).abs() < 1e-6);

    // Group optimizer with non-E12 bounds must emit strictly E12 values and keep trade-off spread.
    let vars = [GroupVariable::Continuous {
        name: "x".into(),
        lower: 1050.0,
        upper: 5000.0,
        series: Some(PreferredSeries::E12),
    }];
    let pf = pareto_optimize_component_group(
        &vars,
        GroupParetoOptions {
            population: 32,
            generations: 20,
            seed: 0x1234_5678,
            mutation_prob: 0.3,
            polish_steps: 2,
        },
        |c, _| {
            let x = c[0];
            Ok(GroupEvaluation {
                objectives: vec![x, 10_000.0 - x],
                constraint_violations: vec![0.0],
            })
        },
    )
    .unwrap();
    assert!(
        pf.front.len() >= 3,
        "expected spread Pareto front, got {}",
        pf.front.len()
    );
    for c in &pf.front {
        assert!(
            PreferredSeries::E12.contains(c.continuous[0], 1e-6),
            "non-E12 value emitted: {}",
            c.continuous[0]
        );
    }

    // Invalid per-device parameters in AFE and RF stage optimizers must return Err.
    let bad_op = OpAmpMacro {
        gbw: Frequency::from_base(-1e6),
        ..Default::default()
    };
    assert!(
        optimize_afe_group(
            &AfeSpec {
                opamps: vec![(bad_op, 0.01)],
                target_gain: 2.0,
                min_bandwidth: Frequency::from_base(1e4),
                temperature: ThermodynamicTemperature::from_base(300.0),
            },
            GroupParetoOptions::default(),
        )
        .is_err()
    );
    assert!(
        optimize_rf_stage_group(
            &RfStageSpec {
                devices: vec![RfStageDevice {
                    gm_s: -0.1,
                    c_in_f: 0.5e-12,
                    r_in_ohm: 50.0,
                    nf_min_db: 1.0,
                }],
                frequency: Frequency::from_base(2.4e9),
                z0: ElectricalImpedance::from_base(50.0),
            },
            GroupParetoOptions::default(),
        )
        .is_err()
    );
}
