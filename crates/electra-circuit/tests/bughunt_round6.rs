//! Bug Hunt Round 6 regression tests for `electra-circuit` (R6-7–R6-9, R6-11, R6-14, R6-15).

use aequitas::systems::si::quantities::{
    Angle, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Frequency, Inductance, Mass, ThermodynamicTemperature, Time,
};
use electra_ac::components::{
    CapacitorSpec, CapacitorTechnology, Supercapacitor, SupercapacitorKind, SupercapacitorSpec,
};
use electra_circuit::nonlinear::{HarmonicBalanceSpec, HbExcitation, NewtonOptions, TwoToneHbSpec};
use electra_circuit::optimize::{
    CapBankEntry, CapBankSpec, CatalogCandidate, GroupEvaluation, GroupParetoOptions,
    GroupVariable, OptimizeError, PowerStageSpec, PreferredSeries, SingleComponentSpec,
    optimize_capacitor_bank_group, optimize_power_stage_group, optimize_single_component,
    pareto_optimize_component_group, rank_component_catalog,
};
use electra_circuit::transient::circuit::qualify::{Campaign, Fault, Protection, Timeline, Window};
use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
use electra_circuit::{MnaOptions, parse, parse_nonlinear};

#[test]
fn r6_7_power_stage_huge_vout_returns_invalid_spec_instead_of_panicking() {
    let spec = PowerStageSpec {
        v_in: ElectricPotential::from_base(1.5e308),
        v_out: ElectricPotential::from_base(1.0e308),
        i_out: ElectricCurrent::from_base(2.0),
        ambient_temp: ThermodynamicTemperature::from_base(300.0),
        max_ripple: ElectricPotential::from_base(0.05),
        f_sw_min: 50e3,
        f_sw_max: 500e3,
        i_sat: ElectricCurrent::from_base(5.0),
        voltage_derating: 0.8,
    };
    let err = optimize_power_stage_group(spec, GroupParetoOptions::default()).unwrap_err();
    assert!(matches!(err, OptimizeError::InvalidSpec(_)), "got {err:?}");
}

#[test]
fn r6_8_component_group_overflow_nan_eseries_capbank_and_catalog_validation() {
    // 1. Wide bounds [-1e308, 1e308] must not overflow hi - lo in single or group optimizer.
    let single = optimize_single_component(
        SingleComponentSpec {
            lower: -1e308,
            upper: 1e308,
            series: None,
            max_iterations: 40,
        },
        |x| {
            assert!(x.is_finite(), "callback received non-finite x={x}");
            Ok((x * 1e-308 - 0.25).powi(2))
        },
        |_| true,
    )
    .expect("wide bounds single optimization must succeed");
    assert!(single.selected_value.is_finite());
    assert!(single.selected_objective.is_finite());

    let front = pareto_optimize_component_group(
        &[GroupVariable::Continuous {
            name: "x".into(),
            lower: -1e308,
            upper: 1e308,
            series: None,
        }],
        GroupParetoOptions {
            population: 8,
            generations: 4,
            polish_steps: 2,
            ..GroupParetoOptions::default()
        },
        |cont, _| {
            assert!(
                cont[0].is_finite(),
                "pareto callback received non-finite {}",
                cont[0]
            );
            let s = cont[0] * 1e-308;
            Ok(GroupEvaluation {
                objectives: vec![(s - 0.2).powi(2), (s + 0.2).powi(2)],
                constraint_violations: vec![],
            })
        },
    )
    .expect("wide bounds pareto optimization must succeed");
    assert!(!front.front.is_empty());

    // 2. optimize_single_component with series == None must NOT return Ok(NaN, feasible: true).
    let nan_res = optimize_single_component(
        SingleComponentSpec {
            lower: 1.0,
            upper: 10.0,
            series: None,
            max_iterations: 10,
        },
        |_| Ok(f64::NAN),
        |_| true,
    );
    assert!(
        nan_res.is_err(),
        "expected Err on NaN objective, got {nan_res:?}"
    );

    // 3. PreferredSeries::snap_nearest on smallest subnormal & snap_neighbors near f64::MAX.
    for series in [
        PreferredSeries::E6,
        PreferredSeries::E12,
        PreferredSeries::E24,
        PreferredSeries::E96,
        PreferredSeries::E192,
    ] {
        let sub = series.snap_nearest(f64::from_bits(1));
        assert!(
            sub.is_finite() && sub > 0.0,
            "{series:?} snap_nearest(subnormal) = {sub}"
        );
        let [lo, hi] = series.snap_neighbors(1.79e308);
        assert!(
            lo.is_finite() && hi.is_finite() && lo > 0.0 && lo <= hi,
            "{series:?} snap_neighbors(1.79e308) = [{lo}, {hi}]"
        );
    }

    // 4. optimize_capacitor_bank_group rejects usize::MAX max_count and invalid costs/areas.
    let cap_spec = CapacitorSpec::preset(
        CapacitorTechnology::X7r,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(0.01),
        Inductance::from_base(1e-9),
        ElectricPotential::from_base(25.0),
    );
    let base_bank = |max_count: usize, unit_cost: f64, unit_area_mm2: f64, supercap| CapBankSpec {
        entries: vec![CapBankEntry {
            spec: cap_spec,
            max_count,
            unit_cost,
            unit_area_mm2,
        }],
        supercap,
        v_nom: ElectricPotential::from_base(5.0),
        v_min: ElectricPotential::from_base(4.5),
        temperature: ThermodynamicTemperature::from_base(300.0),
        min_holdup_j: 0.0,
        target_mask: vec![(
            Frequency::from_base(1e6),
            ElectricalImpedance::from_base(1.0),
        )],
    };
    assert!(matches!(
        optimize_capacitor_bank_group(
            &base_bank(usize::MAX, 1.0, 1.0, None),
            GroupParetoOptions::default()
        ),
        Err(OptimizeError::InvalidSpec(_))
    ));
    assert!(matches!(
        optimize_capacitor_bank_group(
            &base_bank(4, -1.0, 1.0, None),
            GroupParetoOptions::default()
        ),
        Err(OptimizeError::InvalidSpec(_))
    ));
    assert!(matches!(
        optimize_capacitor_bank_group(
            &base_bank(4, 1.0, f64::NAN, None),
            GroupParetoOptions::default()
        ),
        Err(OptimizeError::InvalidSpec(_))
    ));
    let sc = Supercapacitor::new(SupercapacitorSpec {
        kind: SupercapacitorKind::Edlc,
        immediate_c0: Capacitance::from_base(1.0),
        immediate_kv_f_per_v: 0.0,
        immediate_r: ElectricalImpedance::from_base(0.1),
        delayed_r: ElectricalImpedance::from_base(0.5),
        delayed_c: Capacitance::from_base(0.2),
        longterm_r: ElectricalImpedance::from_base(2.0),
        longterm_c: Capacitance::from_base(0.1),
        leakage_r: ElectricalImpedance::from_base(1e4),
        rated_voltage: ElectricPotential::from_base(5.5),
        mass: Mass::from_base(0.01),
    })
    .unwrap();
    assert!(matches!(
        optimize_capacitor_bank_group(
            &base_bank(4, 1.0, 1.0, Some((sc, -0.5, 10.0))),
            GroupParetoOptions::default()
        ),
        Err(OptimizeError::InvalidSpec(_))
    ));

    // 5. rank_component_catalog rejects non-finite/negative weights and mismatched objective lengths.
    let c1 = CatalogCandidate {
        name: "A".into(),
        payload: 1u32,
        objectives: vec![1.0, 2.0],
        constraint_violations: vec![0.0],
    };
    let c2 = CatalogCandidate {
        name: "B".into(),
        payload: 2u32,
        objectives: vec![1.0, 2.0, 3.0],
        constraint_violations: vec![0.0],
    };
    assert!(matches!(
        rank_component_catalog(std::slice::from_ref(&c1), &[-1.0, 1.0]),
        Err(OptimizeError::InvalidSpec(_))
    ));
    assert!(matches!(
        rank_component_catalog(std::slice::from_ref(&c1), &[f64::NAN, 1.0]),
        Err(OptimizeError::InvalidSpec(_))
    ));
    assert!(matches!(
        rank_component_catalog(&[c1, c2], &[1.0, 1.0]),
        Err(OptimizeError::InvalidSpec(_))
    ));
}

#[test]
fn r6_9_hb_rejects_nonfinite_drive_and_commensurate_two_tones() {
    let deck = "\
V1 in 0 0
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-12 N=1.0)
.end
";
    let net = parse_nonlinear(deck).unwrap();

    // Non-finite amplitude or phase must be rejected immediately.
    for (amp, phase) in [
        (f64::NAN, 0.0),
        (f64::INFINITY, 0.0),
        (1.0, f64::NAN),
        (1.0, f64::INFINITY),
    ] {
        let spec = HarmonicBalanceSpec {
            source: "V1".into(),
            fundamental: Frequency::from_base(1e6),
            harmonics: 3,
            excitation: HbExcitation::Voltage {
                dc: ElectricPotential::from_base(0.5),
                amplitude: ElectricPotential::from_base(amp),
                phase: Angle::from_base(phase),
            },
            max_iterations: 20,
            tolerance: Dimensionless::from_base(1e-6),
        };
        assert!(
            net.harmonic_balance(&spec, NewtonOptions::default())
                .is_err(),
            "expected Err for amp={amp}, phase={phase}"
        );
    }

    // Two-tone non-finite amp1/amp2 and commensurate tones (f1 == f2 and f2 == 2*f1) must error.
    for (f1, f2, a1, a2) in [
        (1e6, 1.01e6, f64::NAN, 0.1),
        (1e6, 1.01e6, 0.1, f64::INFINITY),
        (1e6, 1e6, 0.1, 0.1),
        (1e6, 2e6, 0.1, 0.1),
    ] {
        let spec = TwoToneHbSpec {
            source: "V1".into(),
            f1: Frequency::from_base(f1),
            f2: Frequency::from_base(f2),
            max_order: 3,
            dc: ElectricPotential::from_base(0.5),
            amp1: ElectricPotential::from_base(a1),
            amp2: ElectricPotential::from_base(a2),
            max_iterations: 20,
            tolerance: Dimensionless::from_base(1e-6),
        };
        assert!(
            net.two_tone_harmonic_balance(&spec, NewtonOptions::default())
                .is_err(),
            "expected Err for f1={f1}, f2={f2}, a1={a1}, a2={a2}"
        );
    }
}

#[test]
fn r6_11_params_colon_without_space_and_bare_subckt_defaults_parse() {
    // 1. Nonlinear netlist: `params:r=1k` (no space) on both `.subckt` and `X`.
    let nl_deck = "\
.subckt myres a b params:r=2k
R1 a b {r}
.ends
V1 in 0 10
X1 in out myres params:r=1k
R2 out 0 1k
.end
";
    let nl = parse_nonlinear(nl_deck).expect("nonlinear params:r=... without space must parse");
    let op = nl.operating_point(NewtonOptions::default()).unwrap();
    let vout = op
        .volts
        .iter()
        .find(|(n, _)| &**n == "out")
        .unwrap()
        .1
        .into_base();
    assert!((vout - 5.0).abs() < 1e-6, "expected 5 V, got {vout}");

    // 2. Linear hierarchical netlist: `params:r=2kOhm` without space AND bare `r=2kOhm` default on `.subckt`.
    let lin_deck_colon = "\
.subckt myres a b params:r=2kOhm
R1 a b {r}
.ends
V1 in 0 10
X1 in out myres params:r=1kOhm
R2 out 0 1k
.end
";
    let lin1 = parse(lin_deck_colon).expect("linear params:r=... without space must parse");
    let op1 = lin1.operating_point_mna(MnaOptions::default()).unwrap();
    let vout1 = op1
        .probes
        .volts
        .iter()
        .find(|(n, _)| *n == "out")
        .unwrap()
        .1
        .into_base();
    assert!((vout1 - 5.0).abs() < 1e-6, "expected 5 V, got {vout1}");

    let lin_deck_bare = "\
.subckt myres a b r=2kOhm
R1 a b {r}
.ends
V1 in 0 10
X1 in out myres
R2 out 0 2k
.end
";
    let lin2 = parse(lin_deck_bare).expect("linear bare default r=2k on .subckt must parse");
    let op2 = lin2.operating_point_mna(MnaOptions::default()).unwrap();
    let vout2 = op2
        .probes
        .volts
        .iter()
        .find(|(n, _)| *n == "out")
        .unwrap()
        .1
        .into_base();
    assert!((vout2 - 5.0).abs() < 1e-6, "expected 5 V, got {vout2}");
}

#[test]
fn r6_14_timeline_rounded_validates_step_even_on_empty_timeline() {
    let empty = Timeline::new(&[]).unwrap();
    for bad in [0.0, -1e-9, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(
            empty.rounded(Time::from_base(bad)).is_err(),
            "expected error for step={bad}"
        );
    }
    let ok = empty.rounded(Time::from_base(1e-9)).unwrap();
    assert!(ok.windows().is_empty());
}

#[test]
fn r6_15_campaign_validates_timing_and_preserves_t0_on_negative_delays() {
    let mut net = SwitchedNetlist::new();
    let vbus = net.node();
    let load = net.node();
    net.voltage(vbus, GROUND, ElectricPotential::from_base(10.0))
        .unwrap();
    let sw = net
        .switch(vbus, load, ElectricalImpedance::from_base(1.0))
        .unwrap();
    net.resistor(load, GROUND, ElectricalImpedance::from_base(10.0))
        .unwrap();
    net.capacitor(load, GROUND, Capacitance::from_base(1e-9))
        .unwrap();

    // Pulse from 20 ns to 40 ns -> switch is OFF at t = 0 without fault.
    let gates = Timeline::new(&[Window {
        switch: sw,
        on: Time::from_base(20e-9),
        off: Time::from_base(40e-9),
    }])
    .unwrap();

    // 1. Invalid length / dead / delay must be rejected by Campaign::validate.
    for (length, dead, delay) in [
        (0.0, 0.0, 0.0),
        (-1e-6, 0.0, 0.0),
        (f64::NAN, 0.0, 0.0),
        (f64::INFINITY, 0.0, 0.0),
        (100e-9, -1e-9, 0.0),
        (100e-9, f64::NAN, 0.0),
        (100e-9, 0.0, -1e-9),
        (100e-9, 0.0, f64::NAN),
    ] {
        let prot = Protection {
            dead: Time::from_base(dead),
            delay: Time::from_base(delay),
            ..Protection::default()
        };
        let rest = net.clone().prepare::<1>().unwrap().rest();
        let c = Campaign {
            net: &net,
            gates: &gates,
            devices: &[],
            protection: prot,
            step: Time::from_base(1e-9),
            length: Time::from_base(length),
        };
        assert!(
            c.run(rest, [Fault::None]).is_err(),
            "expected Err for length={length}, dead={dead}, delay={delay}"
        );
    }

    let rest = net.clone().prepare::<1>().unwrap().rest();
    // 2. Negative Fault::Delays shifting the `on` edge from +20 ns to -10 ns must NOT turn the
    // switch ON at t = 0 (doc: "The state at time zero is that of the pattern without it.").
    let c = Campaign {
        net: &net,
        gates: &gates,
        devices: &[],
        protection: Protection::default(),
        step: Time::from_base(1e-9),
        length: Time::from_base(60e-9),
    };
    // Check at t = 5 ns (`from == until == 5 ns`): if the -30 ns delay falsely turned the switch
    // ON at t = 0, RC ~ 0.91 ns charges `load` to ~9 V by t = 5 ns and fails the check.
    let t_5ns = electra_circuit::Instant::new(Time::from_base(5e-9)).unwrap();
    let check_off = electra_circuit::transient::circuit::qualify::Check {
        from: t_5ns,
        until: t_5ns,
        level: electra_circuit::transient::circuit::Level::Voltage(
            load,
            GROUND,
            ElectricPotential::from_base(0.5),
        ),
        above: false,
    };
    let checks = [check_off];
    let c_checked = Campaign {
        protection: Protection {
            checks: &checks,
            ..Protection::default()
        },
        ..c
    };
    let rep = c_checked
        .run(rest, [Fault::Delays(vec![(sw, Time::from_base(-30e-9))])])
        .unwrap();
    assert!(
        rep.cases[0].check.is_none(),
        "negative Fault::Delays altered t = 0 switch state and triggered check: {:?}",
        rep.cases[0]
    );
}
