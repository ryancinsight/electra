//! Shares of tolerances in the spread of a result, and runs that keep only some signals.
use aequitas::systems::si::quantities::{Dimensionless, ElectricPotential, Time};
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit, TransientAccuracy};
use electra_circuit::tolerance::{Analysis, Spread, Study, StudyError};
use electra_circuit::{
    CrossingEdge, CrossingSpec, TranMeasure, TranSignal, TranSpec, parse, parse_nonlinear,
};

fn part(x: f64) -> Dimensionless {
    Dimensionless::from_base(x)
}

/// The voltage is the sum of the currents, so that each share is the square of the step over the
/// sum of the squares. A part without effect has none.
#[test]
fn shares_of_a_sum_follow_the_squares() {
    let text = "I1 0 a 3\nI2 0 a 2\nI3 0 a 1\nR1 a 0 1\nR2 b 0 1\nV1 b 0 1";
    let net = NonlinearCircuit::new(parse(text).unwrap());
    let mut study = Study::new(&net, NewtonOptions::default());
    for source in ["I3", "I1", "R2", "I2"] {
        study.vary(&[source], part(0.1), Spread::Uniform).unwrap();
    }
    let out = study.voltage("a").unwrap();
    let trial = study.trial(Analysis::Dc, 7, 4000).unwrap();
    assert!(trial.samples().failures().is_empty() && trial.samples().total() == 24_000);
    let causes = trial.causes(out).unwrap();
    let expected = [
        ("I1", 9. / 14., 0.3),
        ("I2", 4. / 14., 0.2),
        ("I3", 1. / 14., 0.1),
        ("R2", 0., 0.),
    ];
    for (cause, (name, share, change)) in causes.iter().zip(expected) {
        assert_eq!(cause.parts, [name]);
        for (found, error) in [
            (cause.alone, cause.alone_error),
            (cause.total, cause.total_error),
        ] {
            let [found, error] = [found, error].map(Dimensionless::into_base);
            assert!(
                error < 0.03 && (found - share).abs() <= 4. * error + 1e-12,
                "{name} {found} {error}"
            );
        }
        // On a line the change is exact for any number of samples.
        let found = [cause.change, cause.change_error].map(ElectricPotential::into_base);
        assert!(
            (found[0] - change).abs() < 1e-9 && found[1] < 1e-9,
            "{name} {found:?}"
        );
    }
}

#[test]
fn the_direction_of_a_small_cause_is_right_with_few_rows() {
    let net = NonlinearCircuit::new(parse("I1 0 a 3\nI3 0 a 1\nR1 a 0 1").unwrap());
    let mut study = Study::new(&net, NewtonOptions::default());
    study.vary(&["I1"], part(0.1), Spread::Uniform).unwrap();
    study.vary(&["I3"], part(0.1), Spread::Uniform).unwrap();
    let out = study.voltage("a").unwrap();
    for seed in 0..100 {
        let causes = study
            .trial(Analysis::Dc, seed, 5)
            .unwrap()
            .causes(out)
            .unwrap();
        for cause in causes {
            let change = if cause.parts == ["I1"] { 0.3 } else { 0.1 };
            assert!((cause.change.into_base() - change).abs() < 1e-9);
        }
    }
    for rows in [usize::MAX, usize::MAX / 128, usize::MAX / 1000] {
        let error = study.trial(Analysis::Dc, 1, rows).unwrap_err();
        assert!(matches!(error, StudyError::TooManySamples));
    }
}

/// `V = R I` has an effect that both parts have only together.
#[test]
fn a_product_has_a_common_share() {
    let net = NonlinearCircuit::new(parse("I1 0 a 1\nR1 a 0 1").unwrap());
    let mut study = Study::new(&net, NewtonOptions::default());
    let [a, b] = [0.9, 0.6];
    study.vary(&["R1"], part(a), Spread::Uniform).unwrap();
    study.vary(&["I1"], part(b), Spread::Uniform).unwrap();
    let out = study.voltage("a").unwrap();
    let causes = study
        .trial(Analysis::Dc, 3, 20_000)
        .unwrap()
        .causes(out)
        .unwrap();
    let [r, i, both] = [a * a / 3., b * b / 3., a * a * b * b / 9.];
    let whole = r + i + both;
    for (cause, own) in causes.iter().zip([r, i]) {
        let near = |found: Dimensionless, error: Dimensionless, share: f64| {
            let [found, error] = [found, error].map(Dimensionless::into_base);
            assert!(
                error < 0.02 && (found - share).abs() < 4. * error,
                "{found} {share} {error}"
            );
        };
        near(cause.alone, cause.alone_error, own / whole);
        near(cause.total, cause.total_error, (own + both) / whole);
    }
    assert_eq!(causes[0].parts, ["R1"]);
}

/// The errors are what the estimates scatter by.
#[test]
fn the_errors_of_the_shares_are_honest() {
    let net = NonlinearCircuit::new(parse("I1 0 a 1\nI2 0 a 1\nR1 a 0 1").unwrap());
    let mut study = Study::new(&net, NewtonOptions::default());
    study.vary(&["I1"], part(0.5), Spread::Uniform).unwrap();
    study.vary(&["I2"], part(0.5), Spread::Uniform).unwrap();
    let out = study.voltage("a").unwrap();
    let mut inside = [0; 2];
    for seed in 0..200 {
        let causes = study
            .trial(Analysis::Dc, seed, 200)
            .unwrap()
            .causes(out)
            .unwrap();
        let cause = causes.iter().find(|c| c.parts == ["I1"]).unwrap();
        for (k, (found, error)) in [
            (cause.alone, cause.alone_error),
            (cause.total, cause.total_error),
        ]
        .into_iter()
        .enumerate()
        {
            let off = (found.into_base() - 0.5).abs();
            inside[k] += usize::from(off < 2. * error.into_base());
        }
    }
    // About 95 % of 200 for two standard errors.
    assert!(inside.iter().all(|n| (178..=199).contains(n)), "{inside:?}");
}

const DECK: &str = "* filter
V1 in 0 PULSE(0 5 1n 1n 1n 1 2)
R1 in a 1k
C1 a 0 10p
R2 a b 1k
C2 b 0 1p
D1 b 0 dm
.model dm D(IS=1e-14 RS=1)
.tran 0.2n 60n
.end";

fn spec() -> TranSpec {
    TranSpec {
        step: Time::from_base(0.2e-9),
        stop: Time::from_base(60e-9),
        start: Time::from_base(0.),
        max_step: None,
    }
}

fn rise(name: &str, signal: TranSignal) -> TranMeasure {
    let level = ElectricPotential::from_base(0.3);
    TranMeasure::when(
        name,
        CrossingSpec::voltage(signal, level, CrossingEdge::Rise(1), None),
    )
}

#[test]
fn delays_of_a_run_have_bounds_and_causes() {
    let deck = parse_nonlinear(DECK).unwrap();
    let net = deck.build().unwrap();
    let mut study = Study::new(&net, NewtonOptions::default());
    study.vary(&["R1"], part(0.1), Spread::Uniform).unwrap();
    study
        .vary_reactive(&["C1"], part(0.05), Spread::Uniform)
        .unwrap();
    study
        .vary_reactive(&["C2"], part(0.05), Spread::Uniform)
        .unwrap();
    let delay = study
        .measure_time(rise("delay", TranSignal::Voltage("b".into())))
        .unwrap();
    let corners = study
        .transient_corners(spec(), TransientAccuracy::default())
        .unwrap();
    let [least, most] = corners.bounds(delay).unwrap().map(Time::into_base);
    let analysis = Analysis::Transient(spec(), TransientAccuracy::default());
    let trial = study.trial(analysis, 1, 60).unwrap();
    for value in trial.samples().values(delay) {
        assert!((least..=most).contains(&value.into_base()));
    }
    let causes = trial.causes(delay).unwrap();
    let order: Vec<_> = causes.iter().map(|c| c.parts[0]).collect();
    assert_eq!(order, ["R1", "C1", "C2"]);
    assert!(causes.iter().all(|c| c.change.into_base() > 0.));
    // The same samples for any number of threads.
    let one = study.with_threads(1).trial(analysis, 1, 60).unwrap();
    assert_eq!(one.samples(), trial.samples());
}

#[test]
fn a_failed_sample_leaves_no_bounds() {
    let deck = parse_nonlinear(DECK).unwrap();
    let net = deck.build().unwrap();
    let mut study = Study::new(&net, NewtonOptions::default());
    study.vary(&["V1"], part(0.95), Spread::Uniform).unwrap();
    let late = study
        .measure_time(rise("late", TranSignal::Voltage("b".into())))
        .unwrap();
    let corners = study
        .transient_corners(spec(), TransientAccuracy::default())
        .unwrap();
    assert_eq!(corners.failures().len(), 1);
    assert!(corners.bounds(late).is_none());
}

#[test]
fn a_run_keeps_the_watched_signals_and_their_values() {
    let deck = parse_nonlinear(DECK).unwrap();
    let net = deck.build().unwrap();
    let (options, accuracy) = (NewtonOptions::default(), TransientAccuracy::default());
    let all = net.transient_within(spec(), options, accuracy).unwrap();
    let signals = [
        TranSignal::Current("v1".into()),
        TranSignal::VoltageDiff("B".into(), "gnd".into()),
    ];
    let some = net
        .transient_watching(spec(), options, accuracy, &signals)
        .unwrap();
    assert_eq!(all.samples.len(), some.samples.len());
    for (all, some) in all.samples.iter().zip(&some.samples) {
        assert_eq!((some.volts.len(), some.amperes.len()), (1, 1));
        assert!(
            all.time == some.time
                && all
                    .volts
                    .iter()
                    .any(|v| Some(v) == some.volts.iter().next())
        );
        assert_eq!(all.amperes, some.amperes);
    }
    let delay = |run: &electra_circuit::Transient| run.measure(&rise("t", signals[1].clone()));
    assert_eq!(delay(&all).unwrap(), delay(&some).unwrap());
    let other = rise("t", TranSignal::Voltage("a".into()));
    assert!(all.measure(&other).is_ok() && some.measure(&other).is_err());
    for wrong in [
        TranSignal::Voltage("x".into()),
        TranSignal::Current("R1".into()),
    ] {
        let error = net
            .transient_watching(spec(), options, accuracy, &[wrong])
            .unwrap_err();
        assert!(error.to_string().contains("no signal"));
    }
}
