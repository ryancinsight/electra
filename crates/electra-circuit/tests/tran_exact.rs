//! Transient runs of linear circuits against closed forms, with print steps that are long
//! beside the time constants and with sources that jump or have corners.
use electra_circuit::{TranError, Transient, parse};
use std::f64::consts::{PI, TAU};

fn run(deck: &str) -> Transient {
    parse(deck).unwrap().transient().unwrap()
}

/// Largest difference of a node voltage from a function of time over all samples.
fn volts(run: &Transient, node: &str, want: impl Fn(f64) -> f64) -> f64 {
    let error = |s: &electra_circuit::TranSample| {
        let (_, v) = s.volts.iter().find(|(name, _)| **name == *node).unwrap();
        (v.into_base() - want(s.time.into_base())).abs()
    };
    run.samples.iter().map(error).fold(0., f64::max)
}

fn amperes(run: &Transient, part: &str, want: impl Fn(f64) -> f64) -> f64 {
    let error = |s: &electra_circuit::TranSample| {
        let (_, i) = s.amperes.iter().find(|(name, _)| **name == *part).unwrap();
        (i.into_base() - want(s.time.into_base())).abs()
    };
    run.samples.iter().map(error).fold(0., f64::max)
}

/// Time after `start`, or zero before it.
fn after(t: f64, start: f64) -> f64 {
    (t - start).max(0.)
}

#[test]
fn a_step_acts_at_its_instant_and_not_a_print_step_before() {
    let charge = |t: f64| -5. * (-after(t, 1e-3) / 1e-3).exp_m1();
    let rc = run("V1 in 0 PWL(0 0 1m 0 1m 5)\nR1 in c 1k\nC1 c 0 1u\n.tran 0.1m 3m");
    assert!(volts(&rc, "c", charge) < 1e-6);
    let rl = run("V1 in 0 PWL(0 0 1m 0 1m 5)\nR1 in a 1\nL1 a 0 1m\n.tran 0.1m 3m");
    assert!(amperes(&rl, "L1", charge) < 1e-6);
    // A sample at the jump shows the circuit after it, and the start the one before.
    let node = |k: usize| rc.samples[k].volts[1].1.into_base();
    assert_eq!([node(9), node(10)], [0., 5.]);
    let source = |k: usize| rc.samples[k].amperes[0].1.into_base();
    assert!(source(9) == 0. && (source(10) + 5e-3).abs() < 1e-9);
    // A pulse without a rise time begins at its first level.
    let pulse = run("V1 in 0 PULSE(0 5 0 0 0 1 2)\nR1 in c 1k\nC1 c 0 1u\n.tran 0.1m 3m");
    assert!(volts(&pulse, "c", |t| -5. * (-t / 1e-3).exp_m1()) < 1e-6);
}

/// The rate of a capacitor across an ideal source follows the source, and so does that of an
/// inductor in series with one. The trapezoidal rule doubles and cancels it in turn.
#[test]
fn storage_at_an_ideal_source_follows_the_rate_of_the_source() {
    let slope = |t: f64| match t {
        t if t <= 0. => 0.,
        t if t <= 10.5e-6 => 0.5,
        t if t <= 39.5e-6 => 0.,
        t if t <= 50.5e-6 => -0.5,
        _ => 0.,
    };
    let ramp = run("V1 a 0 PULSE(0 5.25 0 10.5u 10.5u 29.5u 100u)\nC1 a 0 1u\n.tran 1u 60u");
    assert!(amperes(&ramp, "V1", |t| -slope(t)) < 1e-9);
    let coil = run("I1 0 a PULSE(0 5.25 0 10.5u 10.5u 29.5u 100u)\nL1 a 0 1u\n.tran 1u 60u");
    assert!(volts(&coil, "a", slope) < 1e-9);
    // Three samples in a radian. The circuit starts at rest and thus without a current.
    let sine = run("V1 a 0 SIN(0 1 1k)\nC1 a 0 1u\n.tran 50u 2m");
    let current = |t: f64| {
        if t > 0. {
            -TAU * 1e-3 * (TAU * 1e3 * t).cos()
        } else {
            0.
        }
    };
    assert!(amperes(&sine, "V1", current) < 1e-8);
    // The sensed charging current drives a second capacitor: the second derivative.
    let twice = run("V1 a 0 SIN(0 1 10k)\nC1 a 0 1u\nH1 b 0 V1 10\nC2 b 0 1u\n.tran 4u 0.2m");
    let curve = |t: f64| -10e-12 * (TAU * 1e4).powi(2) * (TAU * 1e4 * t).sin();
    assert!(amperes(&twice, "H1", curve) < 1e-6);
    // A jump charges the divider at once. Its currents are finite again after it.
    let divider = run("V1 a 0 PWL(0 0 1u 0 1u 5)\nC1 a b 1u\nC2 b 0 3u\nR1 b 0 1\n.tran 0.5u 6u");
    let decay = |t: f64| {
        if t > 0.9e-6 {
            1.25 * (-(t - 1e-6) / 4e-6).exp()
        } else {
            0.
        }
    };
    assert!(volts(&divider, "b", decay) < 1e-6);
    assert!(amperes(&divider, "V1", |t| -decay(t) / 4.) < 1e-6);
    // The charge of the jump passes at once, so the sensed current is zero around it, and so
    // is the voltage that it sets across another capacitor.
    let sensed = run("V1 a 0 PWL(0 0 1m 0 1m 5)\nC1 a 0 1u\nH1 b 0 V1 1\nC2 b 0 1u\n.tran 0.1m 2m");
    assert!(volts(&sensed, "b", |_| 0.) < 1e-9);
    // Through an inductor that voltage leaves a current of 1 Ohm times 5 uC over 1 mH.
    let kicked = run(
        "V1 a 0 PWL(0 0 1m 0 1m 5)\nC1 a 0 1u\nH1 b 0 V1 1\nL1 b c 1m\nR1 c 0 1\n.tran 0.1m 2m",
    );
    let kick = |t: f64| {
        if t > 0.99e-3 {
            -5e-3 * (-(t - 1e-3) / 1e-3).exp()
        } else {
            0.
        }
    };
    assert!(amperes(&kicked, "L1", kick) < 5e-9);
}

#[test]
fn a_print_step_above_the_time_constants_costs_no_accuracy() {
    // 10 ns and 1 ms at one source, printed every 10 us.
    let deck = "V1 in 0 PWL(0 0 0 5)\nR1 in a 10\nC1 a 0 1n\nR2 in b 1k\nC2 b 0 1u\n.tran 10u 3m";
    let stiff = run(deck);
    assert!(volts(&stiff, "a", |t| -5. * (-t / 1e-8).exp_m1()) < 1e-6);
    assert!(volts(&stiff, "b", |t| -5. * (-t / 1e-3).exp_m1()) < 1e-6);
    // Series RLC with 20 us per period, printed every 5 us.
    let (r, l, c) = (1_f64, 10e-6, 1e-6);
    let rate = r / (2. * l);
    let speed = (1. / (l * c) - rate * rate).sqrt();
    let ring =
        |t: f64| 1. - (-rate * t).exp() * ((speed * t).cos() + rate / speed * (speed * t).sin());
    let rlc = run("V1 in 0 PWL(0 0 0 1)\nR1 in a 1\nL1 a b 10u\nC1 b 0 1u\n.tran 5u 0.2m");
    assert!(volts(&rlc, "b", ring) < 1e-6);
    let flow = |t: f64| (-rate * t).exp() * (speed * t).sin() / (speed * l);
    assert!(amperes(&rlc, "L1", flow) < 1e-6);
    // The jump excites a ringing of 1.4 ns that lasts for many print steps of 1 us.
    let fast = run("V1 in 0 PWL(0 0 0 1)\nR1 in a 10u\nL1 a b 50p\nC1 b 0 1n\n.tran 1u 2u");
    let speed = (2e19_f64 - 1e10).sqrt();
    let ring = |t: f64| 1. - (-1e5 * t).exp() * (speed * t).cos();
    assert!(volts(&fast, "b", ring) < 2e-3);
}

#[test]
fn coupled_tanks_swing_in_both_modes() {
    // Equal tanks joined by a capacitor. A current step into one of them excites the mode of
    // equal voltages and the mode of opposite ones.
    let tanks = run(
        "I1 0 a PWL(0 0 0 1)\nL1 a 0 10u\nC1 a 0 1u\nC3 a b 0.1u\nL2 b 0 10u\nC2 b 0 1u\n.tran 2u 0.4m",
    );
    let mode = |c: f64, t: f64| {
        let speed = (10e-6_f64 * c).sqrt().recip();
        (speed * t).sin() / (c * speed) / 2.
    };
    let [even, odd] = [1e-6, 1.2e-6];
    assert!(volts(&tanks, "a", |t| mode(even, t) + mode(odd, t)) < 2e-5);
    assert!(volts(&tanks, "b", |t| mode(even, t) - mode(odd, t)) < 2e-5);
}

#[test]
fn sources_repeat_and_end_as_written() {
    // The period ends inside the plateau, and the next pulse begins at the first level.
    let cut = run("V1 a 0 PULSE(0 5 0 2u 2u 5u 6u)\nR1 a 0 1\n.tran 0.4u 20u");
    let shape = |t: f64| {
        let t = t - (t / 6e-6 + 1e-9).floor() * 6e-6;
        (t / 2e-6).min(1.) * 5.
    };
    assert!(volts(&cut, "a", shape) < 1e-9);
    // Such a jump reaches a capacitor without delay.
    let sawtooth = run("V1 a 0 PULSE(0 1 0 5u 0 0 5u)\nR1 a b 1\nC1 b 0 1u\n.tran 1u 15u");
    // On each ramp v = v0 e^{-t/tau} + (t - tau (1 - e^{-t/tau})) / 5us.
    let ramp = |v: f64, t: f64| v * (-t).exp() + (t + (-t).exp_m1()) / 5.;
    let ends = [0., ramp(0., 5.), ramp(ramp(0., 5.), 5.)];
    let tooth = |t: f64| {
        let k = ((t / 5e-6 - 1e-9).ceil() - 1.).max(0.);
        ramp(ends[k as usize], (t - k * 5e-6) / 1e-6)
    };
    assert!(volts(&sawtooth, "b", tooth) < 1e-6);
    // A sine that begins late keeps its value at the delay, so nothing jumps there.
    let sine = run("V1 a 0 SIN(1 2 1k 0.25m 500 30)\nR1 a b 1k\nC1 b 0 0.1u\n.tran 10u 2m");
    let shape = |t: f64| {
        let t = after(t, 0.25e-3);
        1. + 2. * (TAU * 1e3 * t + PI / 6.).sin() * (-500. * t).exp()
    };
    assert!(volts(&sine, "a", shape) < 1e-12);
    // x' = (u - x) / tau with u the damped sine: a forced part and a decaying one.
    let (tau, w) = (1e-4, TAU * 1e3);
    let (re, im) = (1. / tau - 500., w);
    let forced = |t: f64| {
        let angle = w * t + PI / 6. - im.atan2(re);
        2. / tau / re.hypot(im) * angle.sin() * (-500. * t).exp()
    };
    let filtered = |t: f64| {
        let t = after(t, 0.25e-3);
        1. + forced(t) + (1. - forced(0.)) * (-t / tau).exp()
    };
    assert!(volts(&sine, "b", filtered) < 1e-6);
}

/// The levels are those of ngspice 42 for the same card.
#[test]
fn a_pulse_without_a_period_comes_once() {
    let step = run("V1 in 0 PULSE(0 5)\nR1 in out 1k\nC1 out 0 1n\n.tran 10u 100u");
    // The rise takes the print step, and the width lasts to the end.
    assert!(volts(&step, "in", |t| (t / 1e-5).min(1.) * 5.) < 1e-12);
    let once = run("V1 in 0 PULSE(0 5 0 1u 1u 30u)\nR1 in out 1k\nC1 out 0 1n\n.tran 10u 100u");
    let level = |t: f64| if t > 5e-6 && t < 35e-6 { 5. } else { 0. };
    assert!(volts(&once, "in", level) < 1e-12);
}

/// A capacitor across a source that senses the current of both. In a short step its charge is
/// so large beside all other terms that these are lost, unless they are kept apart from it.
#[test]
fn a_capacitor_that_ties_two_nodes_leaves_the_other_parts_in_effect() {
    // The voltage of b is 4/5.5 of that of a, and the rest is that of the capacitor.
    let part = 4. / 5.5;
    let around = |volts: &str| format!("V1 0 a {volts}\nR1 b 0 4k\nH1 a b V1 1500\nC1 a b 16u\n");
    let ramps = run(&(around("PWL(0 0 1u 5 6u -1)") + ".tran 1u 20u"));
    let source = |t: f64| -(t / 1e-6).min(1.) * 5. + (after(t, 1e-6) / 5e-6).min(1.) * 6.;
    assert!(volts(&ramps, "b", |t| part * source(t)) < 1e-9);
    assert!(amperes(&ramps, "V1", |t| part * source(t) / 4e3) < 1e-12);
    // At a corner the current is that of the interval after it.
    let rate = |t: f64| match t {
        t if t < 0.5e-6 => 0.,
        t if t < 5.5e-6 => 1.2e6,
        _ => 0.,
    };
    let charging = |t: f64| part * source(t) / 4e3 - 16e-6 * (1. - part) * rate(t);
    assert!(amperes(&ramps, "H1", charging) < 1e-7);
    let jump = run(&(around("PWL(0 0 1u 0 1u 5)") + ".tran 1u 5u"));
    let level = |t: f64| if t > 0.5e-6 { -5. * part } else { 0. };
    assert!(volts(&jump, "b", level) < 1e-9);
    assert!(amperes(&jump, "H1", |t| level(t) / 4e3) < 1e-12);
    // One farad between two parts of a gigaohm keeps its charge of zero.
    let weak = run(
        "V1 in 0 PWL(0 0 1u 1)\nR1 in a 1G\nC1 a b 1\nR2 b 0 1G\nE1 x 0 b 0 2\nR3 x 0 1k\n.tran 1u 5u",
    );
    assert!(volts(&weak, "x", |t| (t / 1e-6).min(1.)) < 1e-9);
    // The impulse that the source senses comes back to the capacitors. Its rounding is left.
    let sensed = run(
        "V1 1 0 PWL(100u 1 100u -1)\nE1 1 2 1 0 0.25\nC1 1 2 0.3u\nC2 2 0 40u\nH1 2 3 V1 -2400\n\
         C3 2 3 1u\nH2 3 4 V1 2.4\nC4 3 4 1u\nR1 4 0 600\n.tran 50u 200u",
    );
    let level = |t: f64| if t < 90e-6 { 0.75 } else { -0.75 };
    assert!(volts(&sensed, "4", |t| level(t) * 600. / 2997.6) < 1e-6);
}

/// A long run meets the corners and the print steps at times that differ by rounding.
#[test]
fn long_runs_do_not_stop_at_rounded_instants() {
    let deck = "V1 in 0 PULSE(0 5 0 1u 1u 3u 10u)\nR1 in a 10\nC1 a 0 10n\n.tran 1u 20m 19.99m";
    let long = run(deck);
    // The pulse of 0.1 us time constant settles in every period.
    assert_eq!(long.samples.len(), 11);
    for (sample, want) in long.samples.iter().zip([0., 4.5, 5., 5., 5., 0.5]) {
        let got = sample.volts[2].1.into_base();
        assert!((got - want).abs() < 3e-4, "{got} {want}");
    }
    let fine = run(
        "V1 in 0 PULSE(0 5 10u 10u 10u 100u 250u)\nR1 in a 10\nL1 a b 10u\nC1 b 0 10n\n\
         .tran 1u 200u 0 10n",
    );
    assert_eq!(fine.step.into_base(), 1e-8);
    assert_eq!(fine.samples.len(), 201);
}

/// The mean of a pulse train of 1 MHz stays at the capacitor after many periods.
#[test]
fn a_long_pulse_train_does_not_end() {
    let train =
        run("V1 in 0 PULSE(0 1 0 100n 100n 400n 1u)\nR1 in a 1k\nC1 a 0 1u\n.tran 1m 60m 55m");
    assert_eq!(train.samples.len(), 6);
    assert!(volts(&train, "a", |_| 0.5) < 2e-4);
}

#[test]
fn the_first_report_is_at_the_start_time() {
    for (print, stop, start, time) in [
        ("0.1m", "6m", "4.9m", 4.9e-3),
        ("0.2u", "6u", "2.6u", 2.6e-6),
    ] {
        let deck = format!("V1 a 0 5\nR1 a 0 1\n.tran {print} {stop} {start}");
        let first = run(&deck).samples[0].time.into_base();
        assert!((first - time).abs() < 1e-12, "{first}");
    }
}

/// A corner of a slope on an output, in a circuit whose currents hold still there while the
/// voltages do not. The value is that of a run with a limit of 1e-9.
#[test]
fn a_corner_on_an_output_keeps_the_accuracy() {
    let deck = "V1 c b PWL(0 0 4u 1.2683460987341366 6u 2.7838758910823804)\n\
                G2 b a c b 4.831404002198937m\nC3 b c 1.1308525394707492n\n\
                R4 a 0 5562.921320966564\nC5 a 0 0.1993896753126721n\n\
                C6 b c 0.20262618062120964n\nF7 0 b V1 0.30008387125462654\n\
                R8 0 c 109.60507173436216\nG9 c a b a 9.73486143413742m\n.tran 1u 7.5u";
    let run = run(deck);
    let sample = &run.samples[6];
    assert!((sample.time.into_base() - 6e-6).abs() < 1e-18);
    let (_, v) = sample.volts.iter().find(|(n, _)| **n == *"a").unwrap();
    assert!((v.into_base() + 1.036_194_78).abs() < 1e-6, "{v:?}");
}

#[test]
fn a_run_starts_with_the_charge_and_flux_of_a_circuit_raised_from_zero() {
    // No charge reached the node between the capacitors.
    let island = run("V1 in 0 5\nC1 in a 1u\nR1 a b 1k\nC2 b 0 3u\n.tran 1u 10u");
    assert!(volts(&island, "a", |_| 1.25) < 1e-9);
    assert!(volts(&island, "b", |_| 1.25) < 1e-9);
    let driven = run("V1 in 0 PULSE(0 5 0 1u 1u 1 2)\nC1 in a 1u\nC2 a 0 1u\n.tran 1u 10u");
    assert!(volts(&driven, "a", |t| 2.5 * (t / 1e-6).min(1.)) < 1e-9);
    // Parallel inductors carry equal flux.
    let coils = run("V1 in 0 5\nR1 in a 10\nL1 a 0 1m\nL2 a 0 2m\n.tran 1u 10u");
    assert!(amperes(&coils, "L1", |_| 1. / 3.) < 1e-9);
    assert!(amperes(&coils, "L2", |_| 1. / 6.) < 1e-9);
    // An inductor across a source integrates it.
    let coil = run("V1 a 0 SIN(0 1 1k)\nL1 a 0 1m\n.tran 10u 1m");
    let flux = |t: f64| (1. - (TAU * 1e3 * t).cos()) / TAU;
    assert!(amperes(&coil, "L1", flux) < 1e-6);
    // So does a capacitor behind a transconductance. Feedback fixes the start instead.
    let open = run("V1 in 0 SIN(0 1 100k)\nG1 0 a in 0 1m\nC1 a 0 1n\n.tran 0.1u 20u");
    let charge = |t: f64| 10. * (1. - (TAU * 1e5 * t).cos()) / TAU;
    assert!(volts(&open, "a", charge) < 1e-5);
    let closed = run("V1 in 0 2\nG1 0 a in a 1m\nC1 a 0 1n\n.tran 0.1u 2u");
    assert!(volts(&closed, "a", |_| 2.) < 1e-9);
}

#[test]
fn a_circuit_without_a_start_names_the_cause() {
    let error = |deck: &str| parse(deck).unwrap().transient().unwrap_err();
    for (deck, name) in [
        ("I1 0 a 1m\nC1 a 0 1u\n.tran 1u 10u", "a"),
        ("V1 a 0 5\nL1 a 0 1m\n.tran 1u 10u", "L1"),
    ] {
        let error = error(deck);
        assert!(
            matches!(&error, TranError::Unsteady(n) if **n == *name),
            "{error}"
        );
    }
    let floating = error("V1 a 0 5\nR1 a 0 1\nR2 b c 1\nC1 b c 1u\n.tran 1u 10u");
    assert!(
        matches!(&floating, TranError::Floating(n) if **n == *"b"),
        "{floating}"
    );
}

/// Parallel inductors and a chain of capacitors inside an instance.
#[test]
fn storage_in_subcircuits_runs_like_the_flat_deck() {
    let nested = run(
        ".subckt tank a params: l=10uH c=1uF\nL1 a 0 {l}\nL2 a 0 {l}\nC1 a m {c}\nC2 m 0 {c}\n.ends\n\
         I1 0 x SIN(0 1 50k)\nX1 x tank c=2uF\nR1 x 0 5\n.tran 1u 50u",
    );
    let flat = run("I1 0 x SIN(0 1 50k)\nL1 x 0 5u\nC1 x 0 1u\nR1 x 0 5\n.tran 1u 50u");
    for (a, b) in nested.samples.iter().zip(&flat.samples) {
        assert!((a.volts[1].1.into_base() - b.volts[1].1.into_base()).abs() < 1e-6);
    }
}

/// ngspice 42 at internal steps of 2 ns and 1 ns, extrapolated to a step of zero.
#[test]
fn a_coupled_filter_agrees_with_ngspice() {
    let filter = run(
        "V1 in 0 PULSE(0 10 1u 0.1u 0.2u 5u 12u)\nR1 in a 5\nL1 a b 10u\nC1 b 0 10n\n\
                      C2 b c 1n\nL2 c 0 12u\nC3 c 0 10n\nR2 c 0 1k\n.tran 3u 30u",
    );
    let rows = [
        [0., 0.],
        [-1.1917609, -0.078773115],
        [3.0997521, 0.042975594],
        [-4.276739, -0.12993913],
        [1.7029275, 0.051814673],
        [0.40460966, -0.11864132],
        [1.2118204, 0.08899851],
        [-4.3128322, -0.15977977],
        [2.8472454, 0.053622182],
        [-0.033440751, -0.10868157],
        [0.6178731, 0.087115976],
    ];
    let row = |t: f64| rows[(t / 3e-6).round() as usize];
    assert!(volts(&filter, "c", |t| row(t)[0]) < 1e-5);
    assert!(amperes(&filter, "L1", |t| row(t)[1]) < 1e-6);
}
