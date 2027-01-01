//! Transient runs of linear decks: sources, print steps, controlled sources and limits.
use electra_circuit::{
    Dimensionless, TranError, TranSample, Transient, nonlinear::TransientAccuracy, parse,
};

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
        .find(|(name, _)| *name == node)
        .unwrap()
        .1
        .into_base()
}

fn amperes(run: &Transient, t: f64, part: &str) -> f64 {
    at(run, t)
        .amperes
        .iter()
        .find(|(name, _)| *name == part)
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
    // Behind the ramp of duration T the charge lags by tau ln((e^{T/tau} - 1) tau / T).
    let left = |t: f64| (-t / 1e-3).exp() * 1e-3_f64.exp_m1() / 1e-3;
    assert!((volts(&run, 1e-3, "c") - 5. * (1. - left(1e-3))).abs() < 1e-6);
    assert!((volts(&run, 5e-3, "c") - 5. * (1. - left(5e-3))).abs() < 1e-6);
    // The source current tracks the resistor current (5 - V(c)) / 1k.
    assert!((amperes(&run, 1e-3, "V1") + 5e-3 * left(1e-3)).abs() < 1e-9);
}

#[test]
fn rl_current_builds_with_its_time_constant() {
    // tau = L/R = 10 ms; I(L) = 1 (1 - e^{-t/tau}), reported as the
    // inductor's branch current.
    let run =
        simulate("V1 in 0 PULSE(0 10 0 1u 1u 100m 200m)\nR1 in a 10\nL1 a 0 0.1\n.tran 10u 30m");
    let left = |t: f64| (-t / 1e-2).exp() * 1e-4_f64.exp_m1() / 1e-4;
    assert!((amperes(&run, 1e-2, "L1") - (1. - left(1e-2))).abs() < 1e-6);
    assert!((amperes(&run, 3e-2, "L1") - (1. - left(3e-2))).abs() < 1e-6);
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
    // The gain of one takes the control of the only path to the reference away.
    let circuit = parse("V1 in 0 5\nR1 in 0 1\nE1 a 0 a 0 1\nR2 a 0 1\n.tran 1u 1m").unwrap();
    assert!(matches!(circuit.transient(), Err(TranError::Singular)));
}

#[test]
fn pulse_and_pwl_breakpoints_are_not_skipped_and_discontinuities_do_not_ring() {
    // A 10 us pulse occurring between 1 ms print steps (`TSTEP = 1m`) injects charge Q = I * dt
    // onto capacitor C; a solver that does not stop at the corners misses it.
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

    // The jump of the source reaches the resistor through the inductor without ringing.
    let pwl = simulate("V1 in 0 PWL(0 0 1m 0 1m 5 3m 5)\nL1 in a 10m\nR1 a 0 100\n.tran 100u 3m");
    // The node voltage rises steadily within [0, 5].
    let mut prev_va = -1e-12;
    for s in &pwl.samples {
        let va = s
            .volts
            .iter()
            .find(|(n, _)| *n == "a")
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

#[test]
fn the_accuracy_sets_the_error() {
    // Fifty periods without loss.
    let deck = "I1 0 a PWL(0 0 0 1)\nL1 a 0 10u\nC1 a 0 1u\n.tran 10u 1m";
    let circuit = parse(deck).unwrap();
    let error = |relative: f64| {
        let run = circuit
            .transient_within(TransientAccuracy {
                relative: Dimensionless::from_base(relative),
                ..TransientAccuracy::LINEAR
            })
            .unwrap();
        let speed = (10e-6_f64 * 1e-6).sqrt().recip();
        let want = |t: f64| (speed * t).sin() / (1e-6 * speed);
        let error = |s: &TranSample| (s.volts[1].into_base() - want(s.time.into_base())).abs();
        run.samples.iter().map(error).fold(0., f64::max)
    };
    let errors = [1e-4, 1e-6, 1e-8].map(error);
    assert!(
        errors[1] < 0.03 * errors[0] && errors[2] < 0.03 * errors[1],
        "{errors:?}"
    );
    assert!(errors[2] < 1e-5, "{errors:?}");
    for relative in [-1., f64::NAN] {
        let limits = TransientAccuracy {
            relative: Dimensionless::from_base(relative),
            ..TransientAccuracy::LINEAR
        };
        assert!(matches!(
            circuit.transient_within(limits),
            Err(TranError::Accuracy)
        ));
    }
    let text = TranError::Accuracy.to_string();
    assert!(
        text.contains("1e-10 relative, 1e-12 V and 1e-15 A"),
        "{text}"
    );
}

#[test]
fn a_period_below_the_resolution_of_time_is_an_error() {
    let run = |period: &str| {
        let deck = format!("V1 a 0 5\nV2 b a PULSE(0 5 0 0 0 1f {period})\nR1 b 0 1\n.tran 1u 1u");
        parse(&deck).unwrap().transient()
    };
    let error = run("2f").unwrap_err();
    assert!(
        matches!(&error, TranError::Period(name) if **name == *"V2"),
        "{error}"
    );
    assert!(run("1n").is_ok());
}

#[test]
fn the_program_takes_limits_and_refuses_the_flags_of_the_dc_solvers() {
    let path = std::env::temp_dir().join(format!("electra-tran-{}.cir", std::process::id()));
    std::fs::write(
        &path,
        "V1 a 0 SIN(0 5V 1kHz)\nR1 a b 1k\nC1 b 0 1u\n.tran 10us 0.1ms",
    )
    .unwrap();
    let electra = |flags: &[&str]| {
        let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_electra"));
        command.arg("tran").arg(&path).args(flags).output().unwrap()
    };
    let output = electra(&[
        "--rtol",
        "1e-9",
        "--atol-volts",
        "1e-12",
        "--atol-amps",
        "1e-15",
    ]);
    assert!(output.status.success());
    // One line for the run, and for each of 11 instants three nodes and one branch.
    assert_eq!(
        String::from_utf8(output.stdout).unwrap().lines().count(),
        1 + 11 * 4
    );
    for flags in [
        ["--solver", "mna"],
        ["--max-iterations", "3"],
        ["--rtol", "-1"],
    ] {
        assert!(!electra(&flags).status.success(), "{flags:?}");
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn linear_transient_reports_accepted_and_rejected_lte_stats() {
    // High-Q underdamped RLC driven near resonance with a coarse print step forces LTE rejections.
    let deck = "V1 in 0 SIN(0 1 160k)\nR1 in a 0.05\nL1 a b 1u\nC1 b 0 1u\n.tran 5u 50u";
    let run = parse(deck).unwrap().transient().unwrap();
    assert!(run.stats.accepted > 0, "{:?}", run.stats);
    assert!(run.stats.rejected_lte > 0, "{:?}", run.stats);
    assert_eq!(run.stats.rejected_newton, 0, "{:?}", run.stats);
    assert_eq!(run.stats.newton_iterations, 0, "{:?}", run.stats);
}
