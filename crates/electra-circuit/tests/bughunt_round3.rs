//! Regression tests for Bug Hunt Round 3 (`#309`–`#312`, `#314`, `#320`).
use electra_circuit::nonlinear::{
    InitialConditions, NewtonOptions, NonlinearCircuit, TransientAccuracy,
};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, CurrentSlope, DiodeModel, Igbt, IgbtArchitecture, IgbtSpec,
    JunctionDiode, Phototransistor, Polarity, Recovery, SchottkyBipolar, ThermodynamicTemperature,
    TurnOff,
};
use electra_circuit::tolerance::{Spread, Study};
use electra_circuit::{
    BehavioralExpr, CrossingEdge, CrossingSpec, Dimensionless, ElectricCurrent, ElectricPotential,
    MeasureValue, Time, TranMeasure, TranSignal, parse, parse_nonlinear,
};
use std::process::Command;

#[test]
fn issue_309_behavioral_voltage_reports_buffer_branch_current() {
    let lin = parse("R1 out 0 1k\n").unwrap();
    let mut c = NonlinearCircuit::new(lin);
    c.behavioral_voltage("B1", ["out", "0"], BehavioralExpr::parse("5").unwrap())
        .unwrap();
    let op = c.operating_point(NewtonOptions::default()).unwrap();
    let v_out = op.voltage("out").unwrap().into_base();
    assert!((v_out - 5.0).abs() < 1e-12, "V(out) = {v_out}");
    let i_b1 = op.device("B1").unwrap();
    assert_eq!(i_b1.len(), 2);
    assert!(
        (i_b1[0].into_base() - (-5e-3)).abs() < 1e-12,
        "I(B1+) = {} A, expected -5 mA",
        i_b1[0].into_base()
    );
    assert!(
        (i_b1[1].into_base() - 5e-3).abs() < 1e-12,
        "I(B1-) = {} A, expected +5 mA",
        i_b1[1].into_base()
    );

    // Floating behavioral voltage source between two non-ground nodes:
    let lin2 = parse("Vsrc a 0 2\nRload b 0 2k\n").unwrap();
    let mut c2 = NonlinearCircuit::new(lin2);
    c2.behavioral_voltage(
        "Bshift",
        ["b", "a"],
        BehavioralExpr::parse("V(a) + 4").unwrap(),
    )
    .unwrap();
    let op2 = c2.operating_point(NewtonOptions::default()).unwrap();
    // V(b) = V(a) + (V(a) + 4) = 2 + 6 = 8 V, I(Rload) = 4 mA, so I(Bshift+) = -4 mA.
    assert!((op2.voltage("b").unwrap().into_base() - 8.0).abs() < 1e-12);
    let i_shift = op2.device("Bshift").unwrap();
    assert!((i_shift[0].into_base() - (-4e-3)).abs() < 1e-12);
    assert!((i_shift[1].into_base() - 4e-3).abs() < 1e-12);

    // Behavioral current source still reports its direct terminal current.
    let lin3 = parse("R1 out 0 1k\n").unwrap();
    let mut c3 = NonlinearCircuit::new(lin3);
    c3.behavioral_current("Bi", ["0", "out"], BehavioralExpr::parse("3e-3").unwrap())
        .unwrap();
    let op3 = c3.operating_point(NewtonOptions::default()).unwrap();
    assert!((op3.voltage("out").unwrap().into_base() - 3.0).abs() < 1e-12);
    let i_bi = op3.device("Bi").unwrap();
    assert!((i_bi[0].into_base() - 3e-3).abs() < 1e-12);
    assert!((i_bi[1].into_base() - (-3e-3)).abs() < 1e-12);
}

#[test]
fn issue_310_behavioral_zero_power_and_flat_unary_overflow_grad() {
    // 1. V(a)^0 at 0 V and subnormal 1e-320 V
    let e_pow = BehavioralExpr::parse("V(a)^0").unwrap();
    assert_eq!(e_pow.eval_with_grad(&[0.0]), Some((1.0, vec![0.0])));
    assert_eq!(e_pow.eval_with_grad(&[1e-320]), Some((1.0, vec![0.0])));
    assert_eq!(e_pow.eval_with_grad(&[-2.0]), Some((1.0, vec![0.0])));

    // 2. pwr(V(a), 0) at 0 V and subnormal 1e-320 V
    let e_pwr = BehavioralExpr::parse("pwr(V(a), 0)").unwrap();
    assert_eq!(e_pwr.eval_with_grad(&[0.0]), Some((1.0, vec![0.0])));
    assert_eq!(e_pwr.eval_with_grad(&[1e-320]), Some((1.0, vec![0.0])));

    // 3. Flat/step unary ops with overflowing inner slope (0.0 * inf must not yield NaN)
    let e_step = BehavioralExpr::parse("u(V(a)*exp(709)*1e10)").unwrap();
    assert_eq!(e_step.eval_with_grad(&[1e-200]), Some((1.0, vec![0.0])));

    // 4. Stack::merge independent zero-slope guard: 0 * overflowing_expr + V(b)
    let e_merge = BehavioralExpr::parse("0 * (V(a)*exp(709)*1e10) + V(b)").unwrap();
    assert_eq!(
        e_merge.eval_with_grad(&[1e-200, 3.0]),
        Some((3.0, vec![0.0, 1.0]))
    );

    // End-to-end operating point with V(a)^0 and pwr(V(a), 0) at V(a) = 0
    for rhs in ["V(a)^0", "pwr(V(a), 0)"] {
        let deck = format!("V1 a 0 0\nB1 out 0 V={rhs}\nR1 out 0 1k\n");
        let parsed = parse_nonlinear(&deck).unwrap();
        let net = parsed.build().unwrap();
        let op = net.operating_point(NewtonOptions::default()).unwrap();
        assert!((op.voltage("out").unwrap().into_base() - 1.0).abs() < 1e-12);
    }
}

#[test]
fn issue_311_meas_tran_linear_params_unit_checks_and_cli() {
    // 1. Linear .param expansion in .meas tran (including arithmetic expression with spaces)
    let linear_param_deck = "\
.param vdd=5V
.param vth={0.5 * vdd}
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in out 1k
C1 out 0 1n
.tran 100n 10u
.meas tran t_half when v(out)={vth} rise=1
.meas tran v_avg avg v(out) from=0 to=10u
.end
";
    let circuit = parse(linear_param_deck).unwrap();
    assert_eq!(circuit.tran_measures().len(), 2);
    let tran = circuit.transient().unwrap();
    let results = tran.measure_all(circuit.tran_measures()).unwrap();
    assert_eq!(results.len(), 2);
    assert!(matches!(results[0].value, MeasureValue::Time(t) if t.into_base() > 0.0));
    assert!(matches!(results[1].value, MeasureValue::Voltage(v) if v.into_base() > 0.0));

    // 2. Mismatched SI unit suffixes rejected in BOTH linear and nonlinear parsers
    let bad_decks = [
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)=2s rise=1\n",
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)=2.5V td=1V\n",
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad avg v(in) from=1V to=10u\n",
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad avg v(in) from=0 to=2A\n",
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when i(R1)=2V rise=1\n",
    ];
    for deck in bad_decks {
        assert!(parse(deck).is_err(), "linear parse should reject:\n{deck}");
        assert!(
            parse_nonlinear(deck).is_err(),
            "nonlinear parse should reject:\n{deck}"
        );
    }

    // Typed linear .param dimension mismatch (voltage param passed to time field td=)
    let bad_param_dim = "\
.param vth=2.5V
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in 0 1k
.tran 1u 20u
.meas tran bad when v(in)={vth} td={vth}
";
    assert!(parse(bad_param_dim).is_err());

    // Valid matching SI unit suffixes accepted in both linear and nonlinear parsers
    let good_units = "\
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in 0 1k
.tran 1u 20u
.meas tran t_ok when v(in)=2.5V td=0s rise=1
.meas tran v_avg avg v(in) from=0s to=10us
.meas tran i_hit when i(R1)=2.5mA rise=1
";
    assert!(parse(good_units).is_ok());
    assert!(parse_nonlinear(good_units).is_ok());

    // 3. CLI `electra tran` evaluates and prints `.meas tran` results for both linear and nonlinear decks
    let bin = env!("CARGO_BIN_EXE_electra");
    let tmp_dir = std::env::temp_dir();
    let lin_path = tmp_dir.join(format!("electra_311_lin_{}.cir", std::process::id()));
    std::fs::write(&lin_path, linear_param_deck).unwrap();
    let out_lin = Command::new(bin)
        .args(["tran", lin_path.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&lin_path);
    assert!(
        out_lin.status.success(),
        "linear CLI tran failed: {}",
        String::from_utf8_lossy(&out_lin.stderr)
    );
    let stdout_lin = String::from_utf8_lossy(&out_lin.stdout);
    assert!(
        stdout_lin.contains("meas t_half =") && stdout_lin.contains(" s\n"),
        "missing t_half measurement in linear CLI output:\n{stdout_lin}"
    );
    assert!(
        stdout_lin.contains("meas v_avg =") && stdout_lin.contains(" V\n"),
        "missing v_avg measurement in linear CLI output:\n{stdout_lin}"
    );

    let nl_deck = "\
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14 N=1)
.tran 500n 10u
.meas tran v_max max v(out) from=0 to=10u
.end
";
    let nl_path = tmp_dir.join(format!("electra_311_nl_{}.cir", std::process::id()));
    std::fs::write(&nl_path, nl_deck).unwrap();
    let out_nl = Command::new(bin)
        .args(["tran", nl_path.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&nl_path);
    assert!(
        out_nl.status.success(),
        "nonlinear CLI tran failed: {}",
        String::from_utf8_lossy(&out_nl.stderr)
    );
    let stdout_nl = String::from_utf8_lossy(&out_nl.stdout);
    assert!(
        stdout_nl.contains("meas v_max =") && stdout_nl.contains(" V\n"),
        "missing v_max measurement in nonlinear CLI output:\n{stdout_nl}"
    );
}

#[test]
fn issue_312_waveform_am_preserves_additive_offset_in_tolerance_study() {
    let deck = "V1 in 0 AM(2 1 100 1k 0)\nR1 in 0 1k\n.tran 50u 1m\n";
    let circuit = parse(deck).unwrap();
    let spec = circuit.tran_spec().unwrap();
    let net = NonlinearCircuit::new(circuit);

    let mut study = Study::new(&net, NewtonOptions::default());
    study
        .vary_voltage("V1", ElectricPotential::from_base(1.0), Spread::Uniform)
        .unwrap();
    let p_avg = study
        .measure_voltage(TranMeasure::avg(
            "v_avg",
            TranSignal::Voltage("in".into()),
            None,
            None,
        ))
        .unwrap();
    let samples = study
        .transient_monte_carlo(spec, TransientAccuracy::default(), 42, 5)
        .unwrap();
    let vals: Vec<f64> = samples.values(p_avg).map(|v| v.into_base()).collect();
    assert_eq!(vals.len(), 5);
    let min_v = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        max_v - min_v > 0.2,
        "AM waveform voltage offset should vary across Monte Carlo samples, got {vals:?}"
    );
}

#[test]
fn issue_314_semiconductor_igbt_pnp_hybrids_and_recovery_zero_forward() {
    // 1. IGBT drift-resistance denominator includes mos_gain (beta) in both collector_current & stamp
    let igbt = Igbt::new(IgbtSpec::preset(IgbtArchitecture::FieldStopTrench)).unwrap();
    let ic = igbt
        .collector_current(
            ElectricPotential::from_base(100.0),
            ElectricPotential::from_base(2.0),
        )
        .into_base();
    // With R_drift = 0.03 Ohm, beta = 8 A/V^2, alpha_pnp = 0.35, V_ce = 2 V, V_knee ≈ 0.7 V:
    // vc_fwd ≈ 1.3 V => I_mos <= vc_fwd / R_drift ≈ 43.33 A, I_c <= 43.33 / 0.65 ≈ 66.67 A.
    assert!(
        ic > 50.0 && ic < 67.0,
        "IGBT Ic at Vge=100V, Vce=2V should be limited by R_drift to ~66 A, got {ic} A"
    );

    // Stamp must agree closely with collector_current at the same operating bias
    let lin = parse("Vge g 0 100\nVce c 0 2\n").unwrap();
    let mut net = NonlinearCircuit::new(lin);
    igbt.stamp(&mut net, "Q1", ["c", "g", "0"]).unwrap();
    let op = net.operating_point(NewtonOptions::default()).unwrap();
    let i_stamp = op.device("Q1_Bigbt").unwrap()[0].into_base();
    assert!(
        (i_stamp - ic).abs() / ic < 1e-6,
        "IGBT stamp current {i_stamp} A disagrees with collector_current {ic} A"
    );

    // 2a. PNP SchottkyBipolar Baker clamp must not forward-bias in normal active mode
    let temp = ThermodynamicTemperature::from_base(300.0);
    let pnp = Bipolar::new(
        &BipolarSpec {
            polarity: Polarity::P,
            ..Default::default()
        },
        temp,
    )
    .unwrap();
    assert_eq!(pnp.polarity(), Polarity::P);
    let schottky_diode = DiodeModel::new(
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-7),
            Dimensionless::from_base(1.05),
            temp,
        )
        .unwrap(),
    );
    // PNP active mode: Ve = 5 V, Vb ≈ 4.3 V, Vc = 0 V => Vb > Vc (clamp reverse-biased for PNP!)
    let pnp_sb_lin = parse("Ve e 0 5\nRb b 0 100k\nRc c 0 100\n").unwrap();
    let mut pnp_sb_net = NonlinearCircuit::new(pnp_sb_lin);
    SchottkyBipolar {
        transistor: &pnp,
        clamp_diode: &schottky_diode,
    }
    .stamp(&mut pnp_sb_net, "Qsb", ["c", "b", "e"])
    .unwrap();
    let op_sb = pnp_sb_net
        .operating_point(NewtonOptions::default())
        .unwrap();
    let i_clamp = op_sb.device("Qsb_Ds").unwrap()[0].into_base();
    assert!(
        i_clamp.abs() < 1e-4,
        "PNP Baker clamp must stay reverse-biased in active mode, got I_clamp = {i_clamp} A"
    );
    assert!(
        op_sb.voltage("c").unwrap().into_base() > 0.1,
        "PNP collector should conduct current through Rc"
    );

    // 2b. PNP (and NPN) Phototransistor conducts normally under illumination without base blowup
    let npn = Bipolar::new(&BipolarSpec::default(), temp).unwrap();
    let npn_pt_lin = parse("Vcc vcc 0 5\nRc vcc c 1k\nVe e 0 0\n").unwrap();
    let mut npn_pt_net = NonlinearCircuit::new(npn_pt_lin);
    Phototransistor {
        transistor: &npn,
        responsivity_a_per_w: 0.5,
    }
    .stamp(&mut npn_pt_net, "Qptn", ["c", "e"], 20e-6)
    .unwrap();
    let op_npn_pt = npn_pt_net
        .operating_point(NewtonOptions::default())
        .unwrap();
    assert!((0.5..1.0).contains(&op_npn_pt.voltage("Qptn_base").unwrap().into_base()));
    assert!((3.5..4.5).contains(&op_npn_pt.voltage("c").unwrap().into_base()));

    let pnp_pt_lin = parse("Ve e 0 5\nRc c 0 1k\n").unwrap();
    let mut pnp_pt_net = NonlinearCircuit::new(pnp_pt_lin);
    Phototransistor {
        transistor: &pnp,
        responsivity_a_per_w: 0.5,
    }
    .stamp(&mut pnp_pt_net, "Qpt", ["c", "e"], 20e-6)
    .unwrap();
    let op_pt = pnp_pt_net
        .operating_point(NewtonOptions::default())
        .unwrap();
    let v_base = op_pt.voltage("Qpt_base").unwrap().into_base();
    let v_col = op_pt.voltage("c").unwrap().into_base();
    assert!(
        (3.5..5.0).contains(&v_base),
        "PNP phototransistor base voltage should be near Ve - 0.7V (~4.3V), got {v_base} V"
    );
    assert!(
        v_col > 0.5 && v_col < 5.0,
        "PNP phototransistor should amplify photocurrent into Rc, got V(c) = {v_col} V"
    );

    // 3. Recovery::turn_off(0 A, ramp) returns exact 0 peak/rise, and TurnOff::current never NaNs at rise == 0
    let rec = Recovery::new(Time::from_base(1e-6), Time::from_base(0.0)).unwrap();
    let off = rec
        .turn_off(
            ElectricCurrent::from_base(0.0),
            CurrentSlope::from_base(1e7),
        )
        .unwrap();
    assert_eq!(off.peak.into_base(), 0.0);
    assert_eq!(off.rise.into_base(), 0.0);
    for t in [-1e-6, 0.0, 1e-6] {
        let i = off.current(Time::from_base(t)).into_base();
        assert!(i.is_finite() && i == 0.0, "got {i} at t={t}");
    }

    let zero_rise = TurnOff {
        peak: ElectricCurrent::from_base(5.0),
        rise: Time::from_base(0.0),
        decay: Time::from_base(1e-6),
    };
    assert_eq!(zero_rise.current(Time::from_base(-1e-6)).into_base(), 0.0);
    assert_eq!(zero_rise.current(Time::from_base(0.0)).into_base(), -5.0);
    assert!(
        (zero_rise.current(Time::from_base(1e-6)).into_base() - (-5.0 * (-1.0_f64).exp())).abs()
            < 1e-12
    );
}

#[test]
fn issue_320_ic_on_vccs_td_crossing_empty_study_and_stacked_unary_exprs() {
    // 1. .ic V(out)=5 is enforced when a VCCS (G) connects out to ground
    let deck_g = "\
V1 ctrl 0 0
G1 out 0 ctrl 0 1m
R1 out 0 1k
C1 out 0 1u
.tran 100u 500u
";
    let net_g = NonlinearCircuit::new(parse(deck_g).unwrap());
    let spec_g = parse(deck_g).unwrap().tran_spec().unwrap();
    let mut ic = InitialConditions::default();
    ic.node_voltages
        .push(("out".to_owned(), ElectricPotential::from_base(5.0)));
    let tran_g = net_g
        .transient_with_ic(
            spec_g,
            &ic,
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let v0 = tran_g.samples[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base();
    assert!(
        (v0 - 5.0).abs() < 1e-4,
        ".ic V(out)=5 should be enforced across VCCS G1, got V(out, 0) = {v0} V"
    );

    // 2. find_crossing catches crossings occurring right at t = TD (both on-sample and mid-segment)
    let deck_ramp = "\
V1 in 0 PWL(0 0 10u 5)
R1 in 0 1k
.tran 1u 10u
";
    let tran_ramp = parse(deck_ramp).unwrap().transient().unwrap();
    // Exact crossing at t = 5 us (on a sample grid point) with TD = 5 us
    let m_on_sample = TranMeasure::when(
        "t_exact_sample",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::Rise(1),
            td: Some(Time::from_base(5e-6)),
        },
    );
    let val_sample = tran_ramp.measure(&m_on_sample).unwrap();
    assert!(
        (val_sample.into_base() - 5e-6).abs() < 1e-9,
        "expected crossing at t = TD = 5 us, got {val_sample:?}"
    );
    // Exact crossing at t = 5.5 us (mid-segment between 5 us and 6 us) with TD = 5.5 us
    let m_mid_seg = TranMeasure::when(
        "t_exact_mid",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.75,
            edge: CrossingEdge::Rise(1),
            td: Some(Time::from_base(5.5e-6)),
        },
    );
    let val_mid = tran_ramp.measure(&m_mid_seg).unwrap();
    assert!(
        (val_mid.into_base() - 5.5e-6).abs() < 1e-9,
        "expected mid-segment crossing at t = TD = 5.5 us, got {val_mid:?}"
    );

    // 3. Study::vary(&[], ...) rejects invalid Normal(0.0) / NaN instead of hanging monte_carlo
    let net_div = NonlinearCircuit::new(parse("V1 in 0 5\nR1 in out 1k\nR2 out 0 1k\n").unwrap());
    let mut study = Study::new(&net_div, NewtonOptions::default());
    assert!(
        study
            .vary(
                &[],
                Dimensionless::from_base(0.05),
                Spread::Normal {
                    deviations: Dimensionless::from_base(0.0),
                },
            )
            .is_err()
    );
    assert!(
        study
            .vary(
                &[],
                Dimensionless::from_base(0.05),
                Spread::Normal {
                    deviations: Dimensionless::from_base(f64::NAN),
                },
            )
            .is_err()
    );
    assert!(
        study
            .vary(&[], Dimensionless::from_base(f64::NAN), Spread::Uniform)
            .is_err()
    );

    // 4. Stacked unary ! / - / + operators parse and evaluate cleanly
    for (src, expected) in [
        ("!!1", 1.0),
        ("!!0", 0.0),
        ("!-1", 0.0),
        ("!+0", 1.0),
        ("-!1", 0.0),
        ("-!0", -1.0),
        ("-2^2", -4.0),
        ("!2^2", 0.0),
    ] {
        let expr = BehavioralExpr::parse(src).unwrap_or_else(|e| panic!("failed on {src}: {e}"));
        let got = expr.eval(&[]).unwrap();
        assert!(
            (got - expected).abs() < 1e-12,
            "{src}: expected {expected}, got {got}"
        );
    }
}

#[test]
fn review_pr323_ic_with_multiple_nonlinear_devices_does_not_panic() {
    // Two behavioral sources (or diode + behavioral source) with .ic must not panic in Session::report
    // when Closed::open has empty `ends` (terminals == 0).
    let deck = "\
V1 in 0 5
R1 in n1 1k
B1 n1 0 I=1e-6*V(n1)
B2 out 0 V=V(n1)
R2 out 0 1k
C1 out 0 1u
.tran 100u 500u
.ic V(n1)=0.5
";
    let parsed = parse_nonlinear(deck).unwrap();
    let tran = parsed
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let v_n1 = tran.samples[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("n1"))
        .unwrap()
        .1
        .into_base();
    assert!(
        (v_n1 - 0.5).abs() < 1e-4,
        "expected .ic V(n1)=0.5, got {v_n1}"
    );
}

#[test]
fn review_pr323_nonlinear_meas_rejects_mismatched_braced_and_garbage_units() {
    let bad_decks = [
        // Braced mismatched unit literal
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)={2s} rise=1\n",
        // Braced mismatched unit expression with spaces
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)={1ms + 1ms} rise=1\n",
        // Braced voltage in time window
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad avg v(in) from={1V} to=10u\n",
        // Unrecognized trailing unit letters on numeric literal (must not strip silently)
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)=2sec rise=1\n",
        // Non-finite labelled literal
        "V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)\nR1 in 0 1k\n.tran 1u 20u\n.meas tran bad when v(in)=1e999V rise=1\n",
    ];
    for deck in bad_decks {
        assert!(parse(deck).is_err(), "linear parse should reject:\n{deck}");
        assert!(
            parse_nonlinear(deck).is_err(),
            "nonlinear parse should reject:\n{deck}"
        );
    }

    // Valid nonlinear .param and dimensioned braced expressions must still work (including in .control)!
    let good_nl = "\
.param vdd=5
.param tstart=1u
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in out 1k
D1 out 0 DMOD
.model DMOD D(IS=1e-14 N=1)
.tran 500n 10u
.meas tran t_half when v(in) = {vdd / 2} td={tstart} rise=1
.control
meas tran v_avg avg v(out) from={0 + tstart} to={5us + 5us}
.endc
";
    let parsed_nl = parse_nonlinear(good_nl).expect("valid nonlinear .meas with params/braces");
    assert_eq!(parsed_nl.tran_measures().len(), 2);

    // Mismatched braced unit inside .control block must also be rejected!
    let bad_ctrl_nl = "\
V1 in 0 PULSE(0 5 0 1u 1u 10u 20u)
R1 in 0 1k
.tran 1u 20u
.control
meas tran bad when v(in) = {2s} rise=1
.endc
";
    assert!(parse_nonlinear(bad_ctrl_nl).is_err());
}

#[test]
fn review_pr323_find_crossing_edge_cases_at_td_and_plateaus() {
    // Triangle wave rising 0->5V (0..10u), plateau at 2.5V? Let's test multi-edge triangle:
    // 0u: 0V -> 4u: 5V (crosses 2.5V at 2u RISE)
    // 4u: 5V -> 8u: 0V (crosses 2.5V at 6u FALL)
    // 8u: 0V -> 12u: 5V (crosses 2.5V at 10u RISE)
    let deck = "\
V1 in 0 PWL(0 0 4u 5 8u 0 12u 5)
R1 in 0 1k
.tran 500n 12u
";
    let tran = parse(deck).unwrap().transient().unwrap();
    // CROSS=2 starting at TD=2u (1st crossing lands right on TD=2u -> CROSS=2 must be FALL at 6u)
    let m_cross2 = TranMeasure::when(
        "c2",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::Cross(2),
            td: Some(Time::from_base(2e-6)),
        },
    );
    let t_c2 = tran.measure(&m_cross2).unwrap().into_base();
    assert!((t_c2 - 6e-6).abs() < 1e-8, "expected 6 us, got {t_c2}");

    // CROSS=LAST with TD=2u -> 10u
    let m_last = TranMeasure::when(
        "clast",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::CrossLast,
            td: Some(Time::from_base(2e-6)),
        },
    );
    let t_last = tran.measure(&m_last).unwrap().into_base();
    assert!(
        (t_last - 10e-6).abs() < 1e-8,
        "expected 10 us, got {t_last}"
    );

    // FALL=1 landing right at TD=6u
    let m_fall_td = TranMeasure::when(
        "fall_td",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::Fall(1),
            td: Some(Time::from_base(6e-6)),
        },
    );
    let t_fall = tran.measure(&m_fall_td).unwrap().into_base();
    assert!((t_fall - 6e-6).abs() < 1e-8, "expected 6 us, got {t_fall}");

    // Exact-zero plateau at target: 0u:0V -> 2u:2.5V -> 6u:2.5V -> 8u:5V
    // Only 1 rise (at 2u); plateau 2u..6u and departure 6u..8u must not double-count!
    let deck_plateau = "\
V1 in 0 PWL(0 0 2u 2.5 6u 2.5 8u 5)
R1 in 0 1k
.tran 500n 8u
";
    let tran_p = parse(deck_plateau).unwrap().transient().unwrap();
    let m_rise1 = TranMeasure::when(
        "r1",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::Rise(1),
            td: Some(Time::from_base(2e-6)),
        },
    );
    assert!((tran_p.measure(&m_rise1).unwrap().into_base() - 2e-6).abs() < 1e-8);
    let m_rise2 = TranMeasure::when(
        "r2",
        CrossingSpec {
            signal: TranSignal::Voltage("in".into()),
            target: 2.5,
            edge: CrossingEdge::Rise(2),
            td: Some(Time::from_base(2e-6)),
        },
    );
    assert!(tran_p.measure(&m_rise2).is_err());
}

#[test]
fn review_pr323_behavioral_large_base_const_power_and_zero_inner_slope() {
    // Constant exponent with huge base: value and d/dV(a) are finite even though value*ln(base) overflows.
    let e1 = BehavioralExpr::parse("V(a)^1").unwrap();
    assert_eq!(e1.eval(&[1e308]), Some(1e308));
    assert_eq!(e1.eval_with_grad(&[1e308]), Some((1e308, vec![1.0])));

    let e2 = BehavioralExpr::parse("V(a)^2").unwrap();
    assert_eq!(e2.eval(&[1e154]), Some(1e308));
    assert_eq!(e2.eval_with_grad(&[1e154]), Some((1e308, vec![2e154])));

    let e3 = BehavioralExpr::parse("pwr(V(a), 1)").unwrap();
    assert_eq!(e3.eval(&[1e308]), Some(1e308));
    assert_eq!(e3.eval_with_grad(&[1e308]), Some((1e308, vec![1.0])));

    // Variable exponent where d/dV(b) = value*ln(a) = +inf MUST still reject eval_with_grad!
    for src in ["abs(V(a))^V(b)", "pwr(V(a), V(b))"] {
        let e_var = BehavioralExpr::parse(src).unwrap();
        assert_eq!(e_var.eval(&[1e308, 1.0]), Some(1e308));
        assert_eq!(e_var.eval_with_grad(&[1e308, 1.0]), None);
    }

    // Constant expression whose unary derivative overflows (+inf) must not poison unrelated variable slope (0.0 * inf = NaN).
    let e4 = BehavioralExpr::parse("ln(1e-320) + V(b)").unwrap();
    let (val, grad) = e4
        .eval_with_grad(&[1.0])
        .expect("ln(1e-320) + V(b) has finite value and finite gradient [1.0]");
    assert!((val - (1e-320_f64.ln() + 1.0)).abs() < 1e-12);
    assert_eq!(grad, vec![1.0]);
}

#[test]
fn review_pr323_expr_unary_not_in_power_exponent() {
    for (src, expected) in [
        ("2^!0", 2.0),
        ("2**!0", 2.0),
        ("2**!1", 1.0),
        ("2**-!0", 0.5),
        ("2**!-1", 1.0),
        ("2^!!1", 2.0),
    ] {
        let expr = BehavioralExpr::parse(src).unwrap_or_else(|e| panic!("failed on {src}: {e}"));
        let got = expr.eval(&[]).unwrap();
        assert!(
            (got - expected).abs() < 1e-12,
            "{src}: expected {expected}, got {got}"
        );
    }
    // Repeated unparenthesized power must remain rejected.
    assert!(BehavioralExpr::parse("2^3^4").is_err());
    assert!(BehavioralExpr::parse("2**3**4").is_err());
}
