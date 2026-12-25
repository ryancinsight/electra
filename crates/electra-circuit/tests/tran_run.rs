//! Fixed-step trapezoidal transient runs against closed-form solutions.
use electra_circuit::{TranError, Transient, parse};

fn simulate(text: &str) -> Transient {
    parse(text).unwrap().transient().unwrap()
}

fn at(run: &Transient, t: f64) -> &electra_circuit::TranSample {
    let sample = run
        .samples
        .iter()
        .min_by(|a, b| {
            (a.time.into_base() - t)
                .abs()
                .total_cmp(&(b.time.into_base() - t).abs())
        })
        .unwrap();
    assert!((sample.time.into_base() - t).abs() < 1e-12);
    sample
}

fn volts(run: &Transient, t: f64, node: &str) -> f64 {
    at(run, t)
        .volts
        .iter()
        .find(|(name, _)| name.as_ref() == node)
        .unwrap()
        .1
        .into_base()
}

fn amperes(run: &Transient, t: f64, part: &str) -> f64 {
    at(run, t)
        .amperes
        .iter()
        .find(|(name, _)| name.as_ref() == part)
        .unwrap()
        .1
        .into_base()
}

#[test]
fn rc_charge_follows_the_exponential() {
    // tau = 1k * 1u = 1 ms; V(c) = 5 (1 - e^{-t/tau}). The source is a
    // pulse turning on just after t = 0 so the transient starts from
    // the uncharged state, as a DC source's operating point would
    // start from the charged one.
    let run = simulate("V1 in 0 PULSE(0 5 0 1u 1u 100m 200m)\nR1 in c 1k\nC1 c 0 1u\n.tran 10u 5m");
    // At one time constant the value sits within the trapezoid
    // first-step artifact: the stepped input starts with zero
    // capacitor current, so the first step integrates half the charge
    // (ngspice's companion model behaves identically). The artifact
    // decays with the transient itself.
    assert!((volts(&run, 1e-3, "c") - 5. * (1. - (-1f64).exp())).abs() < 1.2e-2);
    assert!((volts(&run, 5e-3, "c") - 5. * (1. - (-5f64).exp())).abs() < 1e-3);
    // The source current tracks the resistor current (5 - V(c)) / 1k.
    assert!((amperes(&run, 1e-3, "V1") + 5e-3 * (-1f64).exp()).abs() < 2e-5);
}

#[test]
fn rl_current_builds_with_its_time_constant() {
    // tau = L/R = 10 ms; I(L) = 1 (1 - e^{-t/tau}), reported as the
    // inductor's branch current.
    let run =
        simulate("V1 in 0 PULSE(0 10 0 1u 1u 100m 200m)\nR1 in a 10\nL1 a 0 0.1\n.tran 10u 30m");
    assert!((amperes(&run, 1e-2, "L1") - (1. - (-1f64).exp())).abs() < 1e-3);
    assert!((amperes(&run, 3e-2, "L1") - (1. - (-3f64).exp())).abs() < 1e-3);
    assert_eq!(volts(&run, 0., "a"), 0.);
}

#[test]
fn waveform_sources_drive_a_resistive_load_exactly() {
    let run = simulate("Vsrc in 0 SIN(0 50 5000)\nRload in 0 50\n.tran 0.2u 1m");
    assert!((volts(&run, 5e-5, "in") - 50.).abs() < 1e-9);
    assert!((volts(&run, 1.5e-4, "in") + 50.).abs() < 1e-9);
    let run =
        simulate("Vsrc in 0 PULSE(0 50 0 1e-6 1e-6 0.01 0.2)\nRload in 0 50\n.tran 0.1u 0.25");
    assert_eq!(volts(&run, 0.005, "in"), 50.);
    // The 10 ms pulse is off for the rest of its 200 ms period.
    assert_eq!(volts(&run, 0.1, "in"), 0.);
    assert_eq!(volts(&run, 0.205, "in"), 50.);
    assert_eq!(volts(&run, 0.211, "in"), 0.);
    // Halfway up the 1 us rise of the second period.
    assert!((volts(&run, 0.200_000_5, "in") - 25.).abs() < 1e-6);
}

#[test]
fn transient_starts_at_the_waveform_value_not_the_dc_qualifier() {
    let text = "V1 a 0 DC 5 SIN(0 1 1k)\nR1 a 0 50\n.tran 1u 1m";
    let circuit = parse(text).unwrap();
    let point = circuit.operating_point(Default::default()).unwrap();
    assert_eq!(point.volts[1].1.into_base(), 5.);
    let run = circuit.transient().unwrap();
    assert_eq!(volts(&run, 0., "a"), 0.);
    assert!((volts(&run, 2.5e-4, "a") - 1.).abs() < 1e-9);
}

#[test]
fn start_and_max_step_are_honored() {
    let run = simulate("V1 a 0 5\nR1 a 0 50\n.tran 1u 3m 2m");
    assert_eq!(run.samples.first().unwrap().time.into_base(), 2e-3);
    assert_eq!(run.samples.last().unwrap().time.into_base(), 3e-3);
    // TMAX below the print step subdivides the internal step; samples
    // still land on print steps and the taken step is reported.
    let run =
        simulate("V1 in 0 PULSE(0 5 0 1u 1u 100m 200m)\nR1 in c 1k\nC1 c 0 1u\n.tran 1m 5m 0 1u");
    assert_eq!(run.step.into_base(), 1e-6);
    assert_eq!(run.samples.len(), 6);
    assert!((volts(&run, 1e-3, "c") - 5. * (1. - (-1f64).exp())).abs() < 3e-3);
}

#[test]
fn controlled_sources_step_with_the_circuit() {
    // E1 doubles the RC node; the pair settles at twice the source.
    let run = simulate(
        "V1 in 0 PULSE(0 5 0 1u 1u 100m 200m)\nR1 in c 1k\nC1 c 0 1u\nE1 out 0 c 0 2\nRout out 0 1k\n.tran 10u 5m",
    );
    assert!((volts(&run, 5e-3, "out") - 10. * (1. - (-5f64).exp())).abs() < 2e-3);
}

#[test]
fn missing_directive_and_singular_systems_fail_closed() {
    let circuit = parse("V1 a 0 5\nR1 a 0 50").unwrap();
    assert!(matches!(
        circuit.transient(),
        Err(TranError::MissingDirective)
    ));
    // A node tied only to capacitors has no DC operating point.
    let circuit = parse("V1 in 0 5\nC1 in a 1u\nC2 a 0 1u\n.tran 1u 1m").unwrap();
    assert!(matches!(circuit.transient(), Err(TranError::Singular)));
}

#[test]
fn pulse_and_pwl_breakpoints_are_not_skipped_and_discontinuities_do_not_ring() {
    // A 10 us pulse occurring between 1 ms print steps (`TSTEP = 1m`) injects charge Q = I * dt
    // onto capacitor C; without breakpoint alignment the coarse 1 ms step would miss it entirely!
    let run =
        simulate("V1 in 0 PULSE(0 10 0.5m 1u 1u 10u 10m)\nR1 in c 1k\nC1 c 0 100u\n.tran 1m 2m");
    // Charge deposited during ~11 us at ~10V/1k = 10mA is Q ~ 110 nC -> V(c) ~ 1.1 mV (nonzero!).
    let vc_at_1m = volts(&run, 1e-3, "c");
    assert!(
        (vc_at_1m - 1.1e-3).abs() < 1e-4,
        "coarse step skipped narrow pulse: V(c at 1m)={vc_at_1m}"
    );
    assert!(run.residual_amperes.into_base() < 1e-12);
    assert!(run.residual_volts.into_base() < 1e-12);

    // PWL discontinuous step into an inductor + resistor: Backward Euler on the discontinuous
    // jump prevents trapezoidal ringing on inductor node voltage `a`.
    let pwl = simulate("V1 in 0 PWL(0 0 1m 0 1m 5 3m 5)\nL1 in a 10m\nR1 a 0 100\n.tran 100u 3m");
    // At t = 1m: Backward Euler across the 1m jump settles smoothly without alternating +/- overshoot.
    // Check inductor current monotonicity and node voltage `a` bounded cleanly in [0, 5].
    let mut prev_va = -1e-12;
    for s in &pwl.samples {
        let va = s
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == "a")
            .unwrap()
            .1
            .into_base();
        assert!(
            (-1e-12..=5. + 1e-12).contains(&va),
            "ringing overshoot va={va}"
        );
        if s.time.into_base() >= 1e-3 {
            assert!(
                va >= prev_va - 1e-9,
                "non-monotone ringing at t={}: {va} < {prev_va}",
                s.time.into_base()
            );
            prev_va = va;
        }
    }
    assert!(pwl.residual_amperes.into_base() < 1e-12);
    assert!(pwl.residual_volts.into_base() < 1e-12);
}
