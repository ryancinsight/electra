//! Transients with a controller, against solutions in closed form.
use electra_circuit::nonlinear::{
    Comparator, Control, Controller, InitialConditions, NonlinearCircuit, Outputs,
    TransientAccuracy,
};
use electra_circuit::{ElectricCurrent, ElectricPotential, Time, TranSpec, Transient, parse};

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}

fn second(t: f64) -> Time {
    Time::from_base(t)
}

fn spec(step: f64, stop: f64) -> TranSpec {
    TranSpec {
        step: second(step),
        stop: second(stop),
        start: second(0.),
        max_step: None,
    }
}

/// What a closure makes of each call, with a list of them.
struct Log<F> {
    calls: Vec<(f64, Vec<Option<bool>>)>,
    next: Option<f64>,
    act: F,
}

impl<F> Log<F> {
    fn new(act: F) -> Self {
        Self {
            calls: Vec::new(),
            next: None,
            act,
        }
    }
}

impl<F> Controller for Log<F>
where
    F: FnMut(f64, &[Option<bool>], &mut Outputs<'_>) -> Option<f64>,
{
    fn next_event(&mut self) -> Option<Time> {
        self.next.map(second)
    }

    fn act(
        &mut self,
        now: Time,
        above: &[Option<bool>],
        outputs: &mut Outputs<'_>,
    ) -> Result<(), String> {
        self.calls.push((now.into_base(), above.to_vec()));
        self.next = (self.act)(now.into_base(), above, outputs);
        Ok(())
    }
}

fn run(
    deck: &str,
    [step, stop, relative]: [f64; 3],
    comparators: &[Comparator],
    sources: &[&str],
    controller: &mut dyn Controller,
) -> Transient {
    let circuit = NonlinearCircuit::new(parse(deck).unwrap());
    let control = Control {
        comparators,
        sources,
        controller,
        signals: None,
    };
    let times = spec(step, stop);
    let ic = InitialConditions::default();
    let accuracy = TransientAccuracy {
        relative: electra_circuit::Dimensionless::from_base(relative),
        voltage_absolute: volt(1e-9),
        current_absolute: ElectricCurrent::from_base(1e-12),
    };
    circuit
        .transient_controlled(times, &ic, Default::default(), accuracy, control)
        .unwrap()
}

/// An oscillator of one comparator with hysteresis, one source and an RC: the period follows from
/// the two levels.
#[test]
fn a_relaxation_oscillator_has_its_period() {
    let (r, c, high, low, supply) = (1e3_f64, 1e-9, 2., 1., 3.);
    let mut log = Log::new(|_, above: &[Option<bool>], outputs: &mut Outputs<'_>| {
        let to = if above[0] == Some(true) { 0. } else { supply };
        outputs.ramp(0, volt(to), [second(1e-13); 2]);
        None
    });
    let sense = [Comparator::voltage("c", "0", volt(low), volt(high))];
    let deck = "V1 in 0 DC 0\nR1 in c 1k\nC1 c 0 1n";
    let result = run(deck, [1e-7, 2e-5, 1e-8], &sense, &["V1"], &mut log);
    let tau = r * c;
    let (up, down) = (
        tau * ((supply - low) / (supply - high)).ln(),
        tau * (high / low).ln(),
    );
    let first = tau * (supply / (supply - high)).ln();
    // One call at the start, and one at each change.
    assert_eq!(log.calls[0], (0., vec![Some(false)]));
    let mut expected = first;
    for (at, (time, above)) in log.calls[1..].iter().enumerate() {
        assert_eq!(above[0], Some(at % 2 == 0));
        // Each change can be off by the accuracy of the step that found it.
        let allowed = 1e-5 * tau * (at + 1) as f64;
        assert!((time - expected).abs() < allowed, "{at}: {time} {expected}");
        expected += if at % 2 == 0 { down } else { up };
    }
    assert_eq!(
        log.calls.len(),
        2 + ((2e-5 - first) / (up + down) * 2.) as usize
    );
    for sample in &result.samples[20..] {
        let v = sample
            .volts
            .iter()
            .find(|(name, _)| &**name == "c")
            .unwrap();
        assert!((low - 1e-3..high + 1e-3).contains(&v.1.into_base()));
    }
}

/// A pulse between two outputs, shorter than the steps, is found with both its edges, and the
/// controller's own events come at their times.
#[test]
fn own_events_and_short_pulses_are_met() {
    let mut count = 0;
    let mut log = Log::new(
        |now: f64, above: &[Option<bool>], outputs: &mut Outputs<'_>| {
            // Each event of its own gives a pulse of 1 ns.
            if now == [0., 1.25e-6, 1.251e-6][count.min(2)] {
                count += 1;
                outputs.ramp(0, volt(f64::from(count == 2)), [second(1e-10); 2]);
            }
            let _ = above;
            [None, Some(1.25e-6), Some(1.251e-6), None][count]
        },
    );
    let sense = [
        Comparator::voltage("out", "0", volt(0.501), volt(0.501)),
        Comparator::current(
            "V1",
            ElectricCurrent::from_base(-0.25e-3),
            ElectricCurrent::from_base(-0.25e-3),
        ),
    ];
    let deck = "V1 in 0 DC 0\nR1 in out 1k\nR2 out 0 1k";
    // The output reaches 0.5 V, which is not enough for its comparator.
    let result = run(deck, [1e-6, 3e-6, 1e-6], &sense, &["V1"], &mut log);
    assert_eq!(result.samples.len(), 4);
    let times: Vec<f64> = log.calls.iter().map(|(t, _)| *t).collect();
    // The current of the source is half the ramp over 1 kΩ, so it passes its level half way.
    let expected = [0., 1.25e-6, 1.250_05e-6, 1.251e-6, 1.251_05e-6];
    assert_eq!(times.len(), expected.len(), "{times:?}");
    for (time, expected) in times.iter().zip(expected) {
        assert!((time - expected).abs() < 2e-15, "{time} {expected}");
    }
    let states: Vec<_> = log.calls.iter().map(|(_, above)| above[1]).collect();
    assert_eq!(
        states,
        [Some(true), Some(true), Some(false), Some(false), Some(true)]
    );
    assert!(log.calls.iter().all(|(_, above)| above[0] == Some(false)));
}

/// The swing of a ring above its level lasts less than a step that the accuracy allows, and its
/// first two passings have known times.
#[test]
fn the_crest_of_a_ring_is_seen() {
    let (l, c) = (1e-6_f64, 1e-9_f64);
    let omega = (l * c).sqrt().recip();
    let mut log = Log::new(|now: f64, _: &[Option<bool>], outputs: &mut Outputs<'_>| {
        if now == 0. {
            outputs.ramp(0, volt(1.), [second(1e-13); 2]);
        }
        None
    });
    let level = 1.995;
    let sense = [
        Comparator::voltage("c", "0", volt(level), volt(level)),
        Comparator::current(
            "L1",
            ElectricCurrent::from_base(0.),
            ElectricCurrent::from_base(0.),
        ),
    ];
    let deck = "V1 in 0 DC 0\nL1 in c 1u\nC1 c 0 1n";
    run(deck, [5e-8, 1.9e-7, 1e-6], &sense, &["V1"], &mut log);
    // v = 1 - cos(ωt), i = sin(ωt) √(C/L).
    let crest = std::f64::consts::PI / omega;
    let half = (level - 1.0_f64).acos() / omega;
    let times: Vec<f64> = log.calls[1..].iter().map(|(t, _)| *t).collect();
    let expected = [crest - half, crest, crest + half];
    let found: Vec<f64> = times.iter().copied().filter(|t| *t > 1e-9).collect();
    assert_eq!(found.len(), 3, "{times:?}");
    for (time, expected) in found.iter().zip(expected) {
        assert!((time - expected).abs() < 1e-4 * crest, "{time} {expected}");
    }
}

#[test]
fn what_cannot_be_controlled_is_refused() {
    let try_it = |sources: &[&str], comparators: &[Comparator], over: f64, next: Option<f64>| {
        let deck = "V1 in 0 DC 0\nV2 b 0 SIN(0 1 1k)\nR1 in 0 1k\nR2 b 0 1k";
        let circuit = NonlinearCircuit::new(parse(deck).unwrap());
        let mut log = Log::new(|_, _: &[Option<bool>], outputs: &mut Outputs<'_>| {
            outputs.ramp(0, volt(1.), [second(over); 2]);
            next
        });
        let control = Control {
            comparators,
            sources,
            controller: &mut log,
            signals: None,
        };
        let times = spec(1e-6, 1e-5);
        let ic = InitialConditions::default();
        let accuracy = TransientAccuracy::default();
        circuit
            .transient_controlled(times, &ic, Default::default(), accuracy, control)
            .map_err(|e| e.to_string())
    };
    let sense = |node: &str, low: f64| [Comparator::voltage(node, "0", volt(low), volt(1.))];
    assert!(try_it(&["V1"], &sense("in", 0.), 1e-9, None).is_ok());
    for (sources, comparators, over, next, text) in [
        (&["V2"][..], sense("in", 0.), 1e-9, None, "V2"),
        (&["V3"], sense("in", 0.), 1e-9, None, "V3"),
        (&["R1"], sense("in", 0.), 1e-9, None, "R1"),
        (&["V1", "v1"], sense("in", 0.), 1e-9, None, "twice"),
        (&[], sense("in", 0.), 1e-9, None, "source number 0"),
        (&["V1"], sense("x", 0.), 1e-9, None, "V(x, 0)"),
        (&["V1"], sense("in", 2.), 1e-9, None, "low level"),
        (&["V1"], sense("in", 0.), 0., None, "line to"),
        (&["V1"], sense("in", 0.), f64::NAN, None, "line to"),
        (&["V1"], sense("in", 0.), 1e-9, Some(0.), "next event"),
        (&["V1"], sense("in", 0.), 1e-9, Some(f64::NAN), "next event"),
    ] {
        let error = try_it(sources, &comparators, over, next).unwrap_err();
        assert!(error.contains(text), "{error} ({text})");
    }
}

/// Comparators see the operating point at time zero: currents of inductors and of all kinds of
/// voltage sources, and a signal that is exactly at its level.
#[test]
fn comparators_begin_with_the_operating_point() {
    let deck = "V1 in 0 DC 2\nR1 in 0 1k\nE1 e 0 in 0 2\nR2 e 0 1k\nH1 h 0 V1 1k\nR3 h 0 1k\n\
                L1 in l 1u\nR4 l 0 1k";
    // I(V1) is -4 mA, which H1 turns into -4 V.
    for (part, ampere) in [("V1", -4e-3), ("E1", -4e-3), ("H1", 4e-3), ("L1", 2e-3)] {
        for (shift, expected) in [(-1e-3, true), (1e-3, false)] {
            let level = ElectricCurrent::from_base(ampere + shift);
            let sense = [Comparator::current(part, level, level)];
            let mut log = Log::new(|_, _: &[Option<bool>], _: &mut Outputs<'_>| None);
            run(deck, [1e-6, 1e-5, 1e-6], &sense, &[], &mut log);
            assert_eq!(log.calls, [(0., vec![Some(expected)])], "{part}");
        }
    }
    for volts in [1., 3.3, 5.] {
        let deck = format!("V1 in 0 PULSE(0 {volts} 0.5u 1n 1n 1 2)\nR1 in 0 1k");
        let sense = [Comparator::voltage("in", "0", volt(volts), volt(volts))];
        let mut log = Log::new(|_, _: &[Option<bool>], _: &mut Outputs<'_>| None);
        run(&deck, [1e-7, 2e-6, 1e-4], &sense, &[], &mut log);
        assert_eq!(log.calls.len(), 2, "{volts}");
        assert!((log.calls[1].0 - 0.501e-6).abs() < 1e-12, "{volts}");
    }
}

/// A source that jumps, and one that has a corner right at the level.
#[test]
fn changes_at_corners_are_met() {
    for relative in [1e-4, 1e-6, 1e-9] {
        for (deck, level, expected, allowed) in [
            ("PWL(0 0 1.5m 0 1.5m 1 4m 1)", 0.5, 1.5e-3, 1e-11),
            (
                "PWL(0 1 1m 1 2m 2)",
                1. + 1e-10,
                1e-3,
                2e-3 * relative + 1e-11,
            ),
            (
                "PWL(0 0 1m 0 2m 10)",
                1e-6,
                1e-3 + 1e-10,
                1e-4 * relative + 1e-11,
            ),
        ] {
            let deck = format!("V1 in 0 {deck}\nR1 in 0 1k");
            let sense = [Comparator::voltage("in", "0", volt(level), volt(level))];
            let mut log = Log::new(|_, _: &[Option<bool>], _: &mut Outputs<'_>| None);
            run(&deck, [1e-3, 4e-3, relative], &sense, &[], &mut log);
            assert_eq!(log.calls.len(), 2, "{deck}");
            let late = log.calls[1].0 - expected;
            assert!(
                (-1e-15..allowed).contains(&late),
                "{deck} {relative} {late}"
            );
        }
    }
}

/// The controller's event at the stop time comes, and a loop that switches without end is an
/// error.
#[test]
fn the_end_of_a_run_is_reached_or_refused() {
    let mut log =
        Log::new(|now, _: &[Option<bool>], _: &mut Outputs<'_>| (now < 1e-6).then_some(1e-6));
    run(
        "V1 in 0 DC 1\nR1 in 0 1k",
        [1e-7, 1e-6, 1e-4],
        &[],
        &["V1"],
        &mut log,
    );
    assert_eq!(log.calls.len(), 2);

    let mut log = Log::new(|_, above: &[Option<bool>], outputs: &mut Outputs<'_>| {
        let to = if above[0] == Some(true) { 0. } else { 1. };
        outputs.ramp(0, volt(to), [second(1e-9); 2]);
        None
    });
    let circuit = NonlinearCircuit::new(parse("V1 in 0 DC 0\nR1 in 0 1k").unwrap());
    let sense = [Comparator::voltage("in", "0", volt(0.5), volt(0.5))];
    let control = Control {
        comparators: &sense,
        sources: &["V1"],
        controller: &mut log,
        signals: None,
    };
    let (ic, accuracy) = (InitialConditions::default(), TransientAccuracy::LINEAR);
    let times = spec(1e-7, 1e-6);
    let result = circuit.transient_controlled(times, &ic, Default::default(), accuracy, control);
    let error = result.err().unwrap().to_string();
    assert!(error.contains("two levels"), "{error}");
}

/// The difference of two equal dividers is zero but for its rounding, which is no change.
#[test]
fn rounding_around_zero_is_no_change() {
    for at in 1..60 {
        let ratio = f64::from(at) * 0.37;
        let deck = format!(
            "V1 in 0 PWL(0 1 1u 1 2u 3 5u 3)\nR1 in x {}\nR2 x 0 {}\nC1 x 0 1p\n\
             R3 in y {}\nR4 y 0 {}\nC2 y 0 0.5p",
            1e3,
            1e3 * ratio,
            2e3,
            2e3 * ratio
        );
        let sense = [Comparator::voltage("x", "y", volt(0.), volt(0.))];
        let mut log = Log::new(|_, _: &[Option<bool>], _: &mut Outputs<'_>| None);
        run(&deck, [1e-7, 4e-6, 1e-4], &sense, &[], &mut log);
        assert_eq!(log.calls, [(0., vec![Some(true)])], "{ratio}");
    }
}
