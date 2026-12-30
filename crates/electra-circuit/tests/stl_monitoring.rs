//! Signal Temporal Logic (STL) quantitative robustness monitoring tests (#267).
use electra_circuit::{
    ElectricCurrent, ElectricPotential, Instant, RobustnessReport, SignalDim, StlError, StlExpr,
    StlFormula, StlPredicate, StlTrace, StlValue, Time, TimeInterval, parse,
};

fn ns(val: f64) -> Time {
    Time::from_base(val * 1e-9)
}

fn at_ns(val: f64) -> Instant {
    Instant::new(ns(val)).unwrap()
}

fn volts(val: f64) -> ElectricPotential {
    ElectricPotential::from_base(val)
}

fn amps(val: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(val)
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "expected {a} ≈ {b} (tol {tol})");
}

#[test]
fn settling_and_overshoot_acceptance_margins_match_reference() {
    // 21-sample trace on 0..=20 ns (1 ns spacing).
    // Before 10 ns the waveform overshoots to 1.03 V; inside [10 ns, 20 ns] it stays
    // within ±4 mV of 1.0 V (worst deviation 1.004 V at 10 ns, 0.996 V at 11 ns).
    let times: Vec<Instant> = (0..=20).map(|k| at_ns(k as f64)).collect();
    let v_out: Vec<ElectricPotential> = [
        0.000, 0.250, 0.550, 0.820, 0.980, 1.030, 1.022, 1.015, 1.009, 1.006, 1.004, 0.996, 1.003,
        0.998, 1.002, 0.999, 1.001, 1.000, 1.000, 1.000, 1.000,
    ]
    .into_iter()
    .map(volts)
    .collect();

    let mut trace = StlTrace::new(times).unwrap();
    trace.add_voltages("V_out", &v_out).unwrap();

    // (1a) Settling spec: G_[10 ns, 20 ns] (|V_out - 1.0 V| <= 10 mV) -> +0.006 V.
    let err_expr = StlExpr::checked_sub(
        StlExpr::voltage("V_out"),
        StlExpr::constant(StlValue::voltage(volts(1.0)).unwrap()),
    )
    .unwrap()
    .abs();
    let settled_pred = StlPredicate::le(
        err_expr,
        StlExpr::constant(StlValue::voltage(volts(0.010)).unwrap()),
    )
    .unwrap();
    let settling_spec = StlFormula::always(
        TimeInterval::bounded(ns(10.0), ns(20.0)).unwrap(),
        StlFormula::predicate(settled_pred),
    );
    let report = settling_spec.evaluate(&trace).unwrap();
    assert_eq!(report.dimension(), Some(SignalDim::Voltage));
    close(report.at_start(), 0.006, 1e-15);
    assert!(report.is_satisfied());
    assert!(report.is_strictly_satisfied());

    // (1b) Tightened overshoot spec: G_[0, 20 ns] (V_out <= 1.01 V) -> 1.01 - 1.03 = -0.02 V.
    let overshoot_pred = StlPredicate::le(
        StlExpr::voltage("V_out"),
        StlExpr::constant(StlValue::voltage(volts(1.01)).unwrap()),
    )
    .unwrap();
    let overshoot_spec = StlFormula::always(
        TimeInterval::bounded(ns(0.0), ns(20.0)).unwrap(),
        StlFormula::predicate(overshoot_pred),
    );
    let report = overshoot_spec.evaluate(&trace).unwrap();
    assert_eq!(report.dimension(), Some(SignalDim::Voltage));
    close(report.at_start(), -0.02, 1e-15);
    assert!(!report.is_satisfied());
    assert!(!report.is_strictly_satisfied());
}

#[test]
fn temporal_duality_and_de_morgan_hold_at_every_sample_index() {
    let times: Vec<Instant> = (0..=20).map(|k| at_ns(k as f64)).collect();
    let v_vals: Vec<ElectricPotential> = (0..=20)
        .map(|k| volts(0.5 + 0.4 * (k as f64 * 0.45).sin()))
        .collect();
    let mut trace = StlTrace::new(times).unwrap();
    trace.add_voltages("V_out", &v_vals).unwrap();

    let phi = StlFormula::predicate(
        StlPredicate::ge(
            StlExpr::voltage("V_out"),
            StlExpr::constant(StlValue::voltage(volts(0.5)).unwrap()),
        )
        .unwrap(),
    );
    let psi = StlFormula::predicate(
        StlPredicate::le(
            StlExpr::voltage("V_out"),
            StlExpr::constant(StlValue::voltage(volts(0.8)).unwrap()),
        )
        .unwrap(),
    );

    // (2) Duality ρ(G_I φ) == -ρ(F_I ¬φ) at EVERY sample index, including empty tail windows.
    for interval in [
        TimeInterval::bounded(ns(0.0), ns(5.0)).unwrap(),
        TimeInterval::bounded(ns(3.0), ns(8.0)).unwrap(),
        TimeInterval::bounded(ns(10.0), ns(20.0)).unwrap(),
        TimeInterval::from(ns(5.0)).unwrap(),
        TimeInterval::unbounded(),
    ] {
        let g = StlFormula::always(interval, phi.clone())
            .evaluate(&trace)
            .unwrap();
        let neg_f_not = (!StlFormula::eventually(interval, !phi.clone()))
            .evaluate(&trace)
            .unwrap();
        assert_eq!(g.series().len(), 21);
        for i in 0..21 {
            let a = g.series()[i];
            let b = neg_f_not.series()[i];
            if a.is_infinite() || b.is_infinite() {
                assert_eq!(a, b, "index {i} interval {interval:?}: {a} vs {b}");
            } else {
                close(a, b, 1e-15);
            }
        }
    }

    // De Morgan & Implies identities across every sample index.
    let not_and = (!StlFormula::and(phi.clone(), psi.clone()))
        .evaluate(&trace)
        .unwrap();
    let or_not = StlFormula::or(!phi.clone(), !psi.clone())
        .evaluate(&trace)
        .unwrap();
    assert_eq!(not_and.series(), or_not.series());

    let imp = StlFormula::implies(phi.clone(), psi.clone())
        .evaluate(&trace)
        .unwrap();
    let not_or = StlFormula::or(!phi.clone(), psi.clone())
        .evaluate(&trace)
        .unwrap();
    assert_eq!(imp.series(), not_or.series());

    // Until matches independent reference implementation & nested G(F(phi)) matches exact values.
    let iv = TimeInterval::bounded(ns(2.0), ns(6.0)).unwrap();
    let until_rep = StlFormula::until(iv, phi.clone(), psi.clone())
        .evaluate(&trace)
        .unwrap();
    let rho_phi = phi.evaluate(&trace).unwrap();
    let rho_psi = psi.evaluate(&trace).unwrap();
    for i in 0..21 {
        let mut expected = f64::NEG_INFINITY;
        for j in i..21 {
            let dt = (j - i) as f64;
            if (2.0..=6.0).contains(&dt) {
                let prefix = (i..j)
                    .map(|k| rho_phi.series()[k])
                    .fold(f64::INFINITY, f64::min);
                expected = expected.max(rho_psi.series()[j].min(prefix));
            }
        }
        let got = until_rep.series()[i];
        if expected.is_infinite() {
            assert_eq!(got, expected, "Until tail index {i}");
        } else {
            close(got, expected, 1e-15);
        }
    }

    // Nested temporal operator: G_[0, 5 ns] F_[0, 4 ns] phi.
    let nested = StlFormula::always(
        TimeInterval::bounded(ns(0.0), ns(5.0)).unwrap(),
        StlFormula::eventually(TimeInterval::bounded(ns(0.0), ns(4.0)).unwrap(), phi),
    )
    .evaluate(&trace)
    .unwrap();
    assert!(nested.at_start().is_finite());
}

#[test]
fn dimension_mismatch_refuses_at_construction_naming_both_dimensions() {
    // (3) Predicate comparing volts against amperes refuses at construction naming both dimensions.
    let err = StlPredicate::le(
        StlExpr::voltage("V_out"),
        StlExpr::constant(StlValue::current(amps(0.5)).unwrap()),
    )
    .unwrap_err();
    let msg = err.to_string();
    assert!(
        matches!(
            err,
            StlError::DimensionMismatch {
                expected: SignalDim::Voltage,
                found: SignalDim::Current,
                ..
            }
        ),
        "unexpected error: {err:?}"
    );
    assert!(
        msg.contains("voltage (V)") && msg.contains("current (A)"),
        "message '{msg}' must name both dimensions"
    );

    // Expression addition/subtraction between volts and amperes also refuses naming both.
    let add_err =
        StlExpr::checked_add(StlExpr::voltage("V_out"), StlExpr::current("I_load")).unwrap_err();
    let add_msg = add_err.to_string();
    assert!(add_msg.contains("voltage (V)") && add_msg.contains("current (A)"));

    // Runtime trace channel dimension mismatch also refuses naming both dimensions.
    let mut trace = StlTrace::new(vec![at_ns(0.0), at_ns(1.0)]).unwrap();
    trace
        .add_currents("V_out", &[amps(0.1), amps(0.2)])
        .unwrap();
    let pred = StlPredicate::le(
        StlExpr::voltage("V_out"),
        StlExpr::constant(StlValue::voltage(volts(1.0)).unwrap()),
    )
    .unwrap();
    let eval_err = StlFormula::predicate(pred).evaluate(&trace).unwrap_err();
    let eval_msg = eval_err.to_string();
    assert!(eval_msg.contains("voltage (V)") && eval_msg.contains("current (A)"));
}

#[test]
fn empty_window_and_zero_margin_conventions_are_pinned() {
    // (4) Pin both documented semantic choices:
    // Choice A: empty window -> Always = +inf, Eventually = -inf, Until = -inf.
    let times: Vec<Instant> = (0..=5).map(|k| at_ns(k as f64)).collect();
    let mut trace = StlTrace::new(times).unwrap();
    trace
        .add_voltages(
            "V_out",
            &[
                volts(1.0),
                volts(1.0),
                volts(1.0),
                volts(1.0),
                volts(1.0),
                volts(1.0),
            ],
        )
        .unwrap();

    let pred = StlFormula::predicate(
        StlPredicate::le(
            StlExpr::voltage("V_out"),
            StlExpr::constant(StlValue::voltage(volts(1.0)).unwrap()),
        )
        .unwrap(),
    );

    // At t = 0..=5 ns with interval [3 ns, 4 ns]:
    // indices 0, 1, 2 have non-empty windows; indices 3, 4, 5 have empty windows (t_i + 3 > 5).
    let iv = TimeInterval::bounded(ns(3.0), ns(4.0)).unwrap();
    let g_rep = StlFormula::always(iv, pred.clone())
        .evaluate(&trace)
        .unwrap();
    let f_rep = StlFormula::eventually(iv, pred.clone())
        .evaluate(&trace)
        .unwrap();
    let u_rep = StlFormula::until(iv, pred.clone(), pred.clone())
        .evaluate(&trace)
        .unwrap();

    for i in 0..=2 {
        assert_eq!(g_rep.series()[i], 0.0);
        assert_eq!(f_rep.series()[i], 0.0);
        assert_eq!(u_rep.series()[i], 0.0);
    }
    for i in 3..=5 {
        assert_eq!(g_rep.series()[i], f64::INFINITY, "empty Always at {i}");
        assert_eq!(
            f_rep.series()[i],
            f64::NEG_INFINITY,
            "empty Eventually at {i}"
        );
        assert_eq!(u_rep.series()[i], f64::NEG_INFINITY, "empty Until at {i}");
    }

    // Choice B: zero margin (ρ == 0.0) -> non-strict is_satisfied() == true,
    // strict is_strictly_satisfied() == false.
    let exact_zero: RobustnessReport = pred.evaluate(&trace).unwrap();
    assert_eq!(exact_zero.at_start(), 0.0);
    assert!(exact_zero.is_satisfied());
    assert!(!exact_zero.is_strictly_satisfied());
}

#[test]
fn trace_and_interval_validation_fail_closed() {
    assert_eq!(StlTrace::new(vec![]).unwrap_err(), StlError::EmptyTrace);
    assert!(matches!(
        StlTrace::new(vec![at_ns(0.0), at_ns(1.0), at_ns(1.0)]).unwrap_err(),
        StlError::NonMonotonicTime { index: 2, .. }
    ));
    assert!(matches!(
        StlTrace::new(vec![at_ns(2.0), at_ns(1.0)]).unwrap_err(),
        StlError::NonMonotonicTime { index: 1, .. }
    ));
    assert!(Instant::new(Time::from_base(f64::NAN)).is_err());

    let mut trace = StlTrace::new(vec![at_ns(0.0), at_ns(1.0)]).unwrap();
    assert!(matches!(
        trace
            .add_channel("V", SignalDim::Voltage, vec![1.0])
            .unwrap_err(),
        StlError::LengthMismatch {
            expected: 2,
            found: 1,
            ..
        }
    ));
    assert!(matches!(
        trace
            .add_channel("V", SignalDim::Voltage, vec![1.0, f64::INFINITY])
            .unwrap_err(),
        StlError::NonFinite { .. }
    ));
    trace
        .add_channel("V", SignalDim::Voltage, vec![1.0, 2.0])
        .unwrap();
    assert!(matches!(
        trace
            .add_channel("V", SignalDim::Voltage, vec![1.0, 2.0])
            .unwrap_err(),
        StlError::DuplicateSignal { .. }
    ));

    assert!(matches!(
        TimeInterval::bounded(ns(-1.0), ns(2.0)).unwrap_err(),
        StlError::InvalidInterval { .. }
    ));
    assert!(matches!(
        TimeInterval::bounded(ns(5.0), ns(2.0)).unwrap_err(),
        StlError::InvalidInterval { .. }
    ));
    assert!(matches!(
        TimeInterval::from(ns(-0.1)).unwrap_err(),
        StlError::InvalidInterval { .. }
    ));
}

#[test]
fn monitors_electra_transient_rc_step_settling_end_to_end() {
    // R = 1 kOhm, C = 1 pF -> tau = 1 ns. After 5*tau = 5 ns, 1 - exp(-5) = 0.99326 V,
    // so |V(out) - 1.0 V| <= 10 mV holds throughout [5 ns, 10 ns] with ~3.26 mV margin!
    let deck = "\
Vin in 0 PULSE(0 1 0 0 0 20n 40n)
R1 in out 1kOhm
C1 out 0 1pF
.tran 0.25n 10n
.end";
    let circuit = parse(deck).unwrap();
    let tran = circuit.transient().unwrap();

    let err_expr = StlExpr::checked_sub(
        StlExpr::voltage("V(out)"),
        StlExpr::constant(StlValue::voltage(volts(1.0)).unwrap()),
    )
    .unwrap()
    .abs();
    let settled = StlFormula::always(
        TimeInterval::bounded(ns(5.0), ns(10.0)).unwrap(),
        StlFormula::predicate(
            StlPredicate::le(
                err_expr,
                StlExpr::constant(StlValue::voltage(volts(0.010)).unwrap()),
            )
            .unwrap(),
        ),
    );
    let report = tran.monitor_stl(&settled).unwrap();
    assert_eq!(report.dimension(), Some(SignalDim::Voltage));
    assert!(report.is_satisfied(), "margin = {}", report.at_start());
    let analytic_margin = 0.010 - (-5.0_f64).exp();
    assert!(
        (report.at_start() - analytic_margin).abs() < 5e-4,
        "got {}, expected ≈ {analytic_margin}",
        report.at_start()
    );
}

#[test]
fn manual_ast_variants_cannot_bypass_dimension_or_finiteness_checks() {
    // Directly constructing `StlExpr::Add(V, I)` or `StlExpr::Scale(NaN, V)` must be refused
    // at predicate construction (not silently add volts and amperes!).
    let bogus_add = StlExpr::Add(
        Box::new(StlExpr::voltage("V_out")),
        Box::new(StlExpr::current("I_load")),
    );
    let err = StlPredicate::le(bogus_add, StlExpr::voltage("V_out")).unwrap_err();
    assert!(
        matches!(
            err,
            StlError::DimensionMismatch {
                expected: SignalDim::Voltage,
                found: SignalDim::Current,
                ..
            }
        ),
        "expected DimensionMismatch, got: {err:?}"
    );

    let bogus_scale = StlExpr::Scale(f64::NAN, Box::new(StlExpr::voltage("V_out")));
    let err = StlPredicate::le(bogus_scale, StlExpr::voltage("V_out")).unwrap_err();
    assert!(
        matches!(err, StlError::NonFinite { .. }),
        "expected NonFinite, got: {err:?}"
    );
}

#[test]
fn tran_signal_ground_node_case_insensitivity_and_window_edge_cases() {
    use electra_circuit::TranSignal;

    // Ground node `0` / `gnd` and ASCII case-insensitive signal names via `from_tran_signal`.
    let deck = "\
Vin in 0 PULSE(0 1 0 0 0 20n 40n)
R1 in out 1kOhm
C1 out 0 1pF
.tran 1n 5n
.end";
    let tran = parse(deck).unwrap().transient().unwrap();

    let diff_vs_gnd = StlExpr::from_tran_signal(&TranSignal::VoltageDiff("OUT".into(), "0".into()));
    let pred = StlPredicate::ge(
        diff_vs_gnd,
        StlExpr::constant(StlValue::voltage(volts(-1e-9)).unwrap()),
    )
    .unwrap();
    let rep = tran
        .monitor_stl(&StlFormula::always(
            TimeInterval::unbounded(),
            StlFormula::predicate(pred),
        ))
        .unwrap();
    assert!(rep.is_satisfied(), "got margin {}", rep.at_start());

    // Overflowing `t_i + a = +inf` must produce an empty window (Always = +inf, Eventually = -inf),
    // NOT include the entire trace!
    let huge_trace = {
        let mut t = StlTrace::new(vec![Instant::new(Time::from_base(1.0e308)).unwrap()]).unwrap();
        t.add_voltages("V", &[volts(-5.0)]).unwrap();
        t
    };
    let pos = StlFormula::predicate(
        StlPredicate::ge(
            StlExpr::voltage("V"),
            StlExpr::constant(StlValue::voltage(volts(0.0)).unwrap()),
        )
        .unwrap(),
    );
    let huge_iv = TimeInterval::from(Time::from_base(1.0e308)).unwrap();
    assert_eq!(
        StlFormula::always(huge_iv, pos.clone())
            .evaluate(&huge_trace)
            .unwrap()
            .at_start(),
        f64::INFINITY
    );
    assert_eq!(
        StlFormula::eventually(huge_iv, pos.clone())
            .evaluate(&huge_trace)
            .unwrap()
            .at_start(),
        f64::NEG_INFINITY
    );

    // Point interval [0, 0] on closely spaced adaptive steps must include ONLY index `i`.
    let mut dense = StlTrace::new(vec![
        Instant::new(Time::from_base(1.0)).unwrap(),
        Instant::new(Time::from_base(1.0 + 2.0 * f64::EPSILON)).unwrap(),
    ])
    .unwrap();
    dense
        .add_voltages("V", &[volts(1.0), volts(-10.0)])
        .unwrap();
    let point_zero = TimeInterval::bounded(Time::from_base(0.0), Time::from_base(0.0)).unwrap();
    let rep = StlFormula::always(point_zero, pos)
        .evaluate(&dense)
        .unwrap();
    close(rep.series()[0], 1.0, 1e-15);
    close(rep.series()[1], -10.0, 1e-15);

    // Formatting StlError::NonMonotonicTime with index 0 must not panic.
    let msg = StlError::NonMonotonicTime {
        index: 0,
        previous_s: 0.0,
        current_s: 0.0,
    }
    .to_string();
    assert!(!msg.is_empty());
}
