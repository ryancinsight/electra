//! Switching times against closed forms, difference quotients and the event search.
use electra_circuit::transient::{
    Condition, LinearMode, ModeError, Pattern, Periodicity, Stage, Start, Time, TimingError,
    TimingOptions,
};
use std::f64::consts::PI;

fn seconds(t: f64) -> Time {
    Time::from_base(t)
}
fn options() -> TimingOptions {
    TimingOptions {
        tolerance: 1e-11,
        iterations: 40,
        reach: seconds(20e-9),
    }
}
fn at<const N: usize>(after: usize, weight: [f64; N], offset: f64, scale: f64) -> Condition<N> {
    Condition {
        after,
        weight,
        offset,
        scale,
    }
}
fn close(actual: f64, expected: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= absolute,
        "{actual:e} against {expected:e}"
    );
}

const L: f64 = 470e-9;
const C: f64 = 580e-12;

/// Capacitor with an inductor to a fixed level. State: node voltage, inductor current.
fn swing(level: f64, resistance: f64) -> LinearMode<2> {
    LinearMode::new([[0., -1. / C], [1. / L, -resistance / L]], [0., -level / L]).unwrap()
}
/// The same with the node held.
fn hold(level: f64, resistance: f64) -> LinearMode<2> {
    LinearMode::new([[0., 0.], [1. / L, -resistance / L]], [0., -level / L]).unwrap()
}

#[test]
fn half_a_swing_ends_at_the_current_zero() {
    let mode = swing(0., 0.);
    let stages = [Stage::<2, 1>::free(&mode, 0)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([40., 0.]),
    };
    let peak = 40. * (C / L).sqrt();
    let found = pattern
        .solve(&[at(1, [0., 1.], 0., peak)], [seconds(45e-9)], options())
        .unwrap();
    let expected = PI * (L * C).sqrt();
    close(found.unknowns[0].into_base(), expected, 1e-19);
    close(found.states[1][0], -40., 1e-8);
    // Slope of the current at its zero: node over inductance.
    close(found.slopes[0][0] * peak * L, -40., 1e-6);
}

#[test]
fn a_boost_lifts_a_swing_about_a_level_that_is_off_the_middle() {
    // From 40 V about 8 V a lossless swing would end at -24 V. A current built while the node
    // is held extends it to -40 V.
    let (v, level) = (40., 8.);
    let (boost, free) = (hold(level, 0.), swing(level, 0.));
    let stages = [Stage::<2, 2>::free(&boost, 0), Stage::free(&free, 1)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([v, 0.]),
    };
    let z = (L / C).sqrt();
    let found = pattern
        .solve(
            &[at(2, [1., 0.], v, v), at(2, [0., 1.], 0., v / z)],
            [seconds(10e-9), seconds(45e-9)],
            options(),
        )
        .unwrap();
    let current = ((v + level).powi(2) - (v - level).powi(2)).sqrt() / z;
    let boost_time = current * L / (v - level);
    let angle = PI - (z * current).atan2(v - level);
    close(found.unknowns[0].into_base(), boost_time, 1e-18);
    close(found.unknowns[1].into_base(), angle * (L * C).sqrt(), 1e-18);
    assert!(found.residual <= 1e-11);
}

/// Half bridge that holds the node through 0.1 ohm, an inductor to ground and a load
/// resistor. The node swings from one level to the other while the bridge is open.
/// Third state: charge from the held supply, which only adds up.
fn bridge(held: bool, polarity: f64) -> LinearMode<3> {
    let (load, on, wire) = (2e3, 0.1, 1.);
    let g = if held { 1. / on } else { 0. };
    LinearMode::new(
        [
            [-(g + 1. / load) / C, -1. / C, 0.],
            [1. / L, -wire / L, 0.],
            [-g, 0., 0.],
        ],
        [g * 40. * polarity / C, 0., g * 40. * polarity],
    )
    .unwrap()
}

#[test]
fn a_periodic_transition_arrives_where_the_event_search_sees_it() {
    let half = 100e-9;
    let (held, open) = (bridge(true, 1.), bridge(false, 1.));
    // The open time is the unknown and the hold fills the half period.
    let stages = [
        Stage::<3, 1>::new(&held, seconds(half), [-1.]),
        Stage::free(&open, 0),
    ];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::HalfWave,
            sums: [false, false, true],
        },
    };
    let found = pattern
        .solve(
            &[at(2, [1., 0., 0.], 40., 40.)],
            [seconds(12e-9)],
            options(),
        )
        .unwrap();
    let [hold_time, open_time] = [found.durations[0], found.durations[1]].map(Time::into_base);
    close(hold_time + open_time, half, 1e-22);
    // The period closes on its mirror image, and the charge starts at zero.
    close(found.states[2][0], -found.states[0][0], 1e-9);
    close(found.states[2][1], -found.states[0][1], 1e-9);
    assert_eq!(found.states[0][2], 0.);
    // The same instant from the event search, started from the state at the release.
    let seen = open
        .crossing(&found.states[1], &[1., 0., 0.], 40., seconds(half))
        .unwrap()
        .unwrap();
    close(seen.into_base(), open_time, 1e-17);
}

#[test]
fn slopes_of_a_periodic_pattern_match_difference_quotients() {
    let half = 250e-9;
    let (held, open) = (bridge(true, 1.), bridge(false, 1.));
    let stages = |fixed: [f64; 3]| {
        [
            Stage::<3, 2>::new(&held, seconds(fixed[0]), [-1., -1.]),
            Stage::new(&open, seconds(fixed[1]), [1., 0.]),
            Stage::new(&held, seconds(fixed[2]), [0., 1.]).clearing(1),
        ]
    };
    let conditions = [at(0, [0.3, 4., 0.], 0., 7.), at(3, [1., -2., 1e9], 0., 40.)];
    // A tolerance above every residual returns the start values with their slopes.
    let wide = TimingOptions {
        tolerance: 1e9,
        ..options()
    };
    let evaluate = |u: [f64; 2]| {
        let stages = stages([half, 0., 0.]);
        let found = Pattern {
            stages: &stages,
            start: Start::Periodic {
                periodicity: Periodicity::HalfWave,
                sums: [false, false, true],
            },
        }
        .solve(&conditions, u.map(seconds), wide)
        .unwrap();
        let value = |c: &Condition<3>| {
            c.weight
                .iter()
                .zip(&found.states[c.after])
                .map(|(w, x)| w * x)
                .sum::<f64>()
                / c.scale
        };
        (conditions.each_ref().map(value), found.slopes)
    };
    let u = [13e-9, 31e-9];
    let (_, slopes) = evaluate(u);
    for k in 0..2 {
        let step = 2e-14;
        let shifted = |sign: f64| {
            let mut v = u;
            v[k] += sign * step;
            evaluate(v).0
        };
        let (up, down) = (shifted(1.), shifted(-1.));
        for c in 0..2 {
            let quotient = (up[c] - down[c]) / (2. * step);
            let size = slopes[c].iter().fold(0_f64, |a, v| a.max(v.abs()));
            close(slopes[c][k], quotient, 1e-6 * size);
        }
    }
}

#[test]
fn spare_unknowns_change_as_little_as_possible() {
    // A current rises at 1 A/us in both intervals and must reach 3 A.
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    let stages = [Stage::<1, 2>::free(&ramp, 0), Stage::free(&ramp, 1)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    };
    let wide = TimingOptions {
        reach: seconds(1.),
        ..options()
    };
    let guess = [seconds(1e-6), seconds(0.2e-6)];
    let found = pattern.solve(&[at(2, [1.], -3., 1.)], guess, wide).unwrap();
    close(found.unknowns[0].into_base(), 1.9e-6, 1e-17);
    close(found.unknowns[1].into_base(), 1.1e-6, 1e-17);
    // Down to 0.5 A both would shorten by 0.35 us. The second one ends at zero and the
    // first one takes the rest.
    let found = pattern
        .solve(&[at(2, [1.], -0.5, 1.)], guess, wide)
        .unwrap();
    close(found.unknowns[0].into_base(), 0.5e-6, 1e-17);
    close(found.unknowns[1].into_base(), 0., 1e-17);
}

#[test]
fn unreachable_conditions_and_invalid_input_are_reported() {
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    let stages = [Stage::<1, 1>::free(&ramp, 0)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    };
    let solve = |conditions: &[Condition<1>], guess: f64| {
        pattern
            .solve(conditions, [seconds(guess)], options())
            .map(|t| t.unknowns[0].into_base())
    };
    // The current only rises, so it cannot reach -1 A.
    assert!(matches!(
        solve(&[at(1, [1.], 1., 1.)], 1e-9),
        Err(TimingError::Stalled(left)) if left >= 1.
    ));
    assert_eq!(
        solve(&[at(1, [1.], -1., 1.)], -1e-9),
        Err(TimingError::Duration)
    );
    let reach = at(1, [1.], -1., 1.);
    for bad in [
        at(2, [1.], -1., 1.),
        at(1, [f64::NAN], -1., 1.),
        at(1, [1.], -1., 0.),
    ] {
        assert_eq!(solve(&[bad], 1e-9), Err(TimingError::Input));
    }
    assert_eq!(solve(&[reach, reach], 1e-9), Err(TimingError::Input));
    // A lossless loop without a source has no periodic state of its own.
    let ring = swing(0., 0.);
    let stages = [Stage::<2, 1>::free(&ring, 0)];
    let lossless = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::HalfWave,
            sums: [false; 2],
        },
    }
    .solve(
        &[at(1, [0., 1.], 0., 1.)],
        [seconds(PI * (L * C).sqrt())],
        options(),
    );
    assert_eq!(
        lossless.unwrap_err(),
        TimingError::Mode(ModeError::Singular)
    );
}

/// An interval that must end at zero does not stop the others, also without a spare unknown.
#[test]
fn a_zero_interval_leaves_the_other_times_free() {
    // The start already swings to the answer, so the hold before it must vanish.
    let (still, ring) = (hold(0., 0.), swing(0., 0.));
    let stages = [Stage::<2, 2>::free(&still, 0), Stage::free(&ring, 1)];
    let (start, quarter) = ([40., 1.], (L * C).sqrt());
    let end = ring.over(seconds(quarter)).unwrap().apply(&start).unwrap();
    let conditions = [
        at(2, [1., 0.], -end[0], 40.),
        at(2, [0., 1.], -end[1], 40. / (L / C).sqrt()),
    ];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given(start),
    };
    for (first, second) in [(0., 0.95), (0., 1.), (0.02, 0.9), (0.3, 1.2), (0.5, 0.5)] {
        let guess = [first, second].map(|x| seconds(x * quarter));
        let found = pattern.solve(&conditions, guess, options()).unwrap();
        close(found.unknowns[0].into_base(), 0., 1e-9 * quarter);
        close(found.unknowns[1].into_base(), quarter, 1e-9 * quarter);
        // The times that come back are valid start values.
        let again = pattern.solve(&conditions, found.unknowns, options());
        assert!(again.is_ok());
    }
}

/// A repeated condition and one that already holds do not disturb the search.
#[test]
fn conditions_may_repeat_each_other() {
    let ramp = LinearMode::new([[0., 0.], [0., 0.]], [1e6, 0.]).unwrap();
    let stages = [Stage::<2, 3>::free(&ramp, 0)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([0., 0.3]),
    };
    let wide = TimingOptions {
        reach: seconds(1.),
        ..options()
    };
    let conditions = [
        at(1, [1., 0.], -3., 1.),
        at(1, [-2., 0.], 6., 1.),
        at(1, [0., 1.], -(0.1 + 0.2), 1.),
    ];
    let guess = [1e-6, 0., 0.].map(seconds);
    let found = pattern.solve(&conditions, guess, wide).unwrap();
    close(found.unknowns[0].into_base(), 3e-6, 1e-17);
    // One step is enough for a linear output, and it counts.
    let one = TimingOptions {
        iterations: 1,
        ..wide
    };
    assert!(pattern.solve(&conditions, guess, one).is_ok());
}

#[test]
fn invalid_intervals_are_refused() {
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    let good = Stage::<1, 1>::free(&ramp, 0);
    for bad in [
        Stage::fixed(&ramp, seconds(f64::NAN)),
        Stage::new(&ramp, seconds(0.), [f64::NAN]),
        good.clearing(1),
    ] {
        let stages = [bad, good];
        let found = Pattern {
            stages: &stages,
            start: Start::Given([0.]),
        }
        .solve(&[at(2, [1.], -3., 1.)], [seconds(1e-6)], options());
        assert_eq!(found.unwrap_err(), TimingError::Input);
    }
}

/// A ring without loss that a source drives for a whole number of its periods grows without
/// limit, so it has no periodic state.
#[test]
fn a_drive_at_resonance_without_loss_is_singular() {
    let (up, down) = (swing(40., 0.), swing(-40., 0.));
    let half = seconds(PI * (L * C).sqrt());
    let stages = [Stage::<2, 1>::free(&up, 0), Stage::fixed(&down, half)];
    let found = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::Full,
            sums: [false; 2],
        },
    }
    .solve(&[at(1, [0., 1.], 0., 1.)], [half], options());
    assert_eq!(found.unwrap_err(), TimingError::Mode(ModeError::Singular));
}

/// Cases in which intervals are zero at the start or at the answer, and a condition that holds
/// for all times.
#[test]
fn zero_intervals_are_held_and_released() {
    let ramp = |a: f64, b: f64| LinearMode::new([[0.; 2]; 2], [a * 1e6, b * 1e6]).unwrap();
    let wide = TimingOptions {
        reach: seconds(1.),
        ..options()
    };
    // From two zero intervals, one has to grow.
    let (first, second) = (ramp(1., 0.), ramp(1., 1.));
    let stages = [Stage::<2, 2>::free(&first, 0), Stage::free(&second, 1)];
    let found = Pattern {
        stages: &stages,
        start: Start::Given([0., 0.]),
    }
    .solve(
        &[at(2, [1., 0.], -0.187, 1.), at(2, [0., 1.], -0.187, 1.)],
        [seconds(0.); 2],
        wide,
    )
    .unwrap();
    close(found.unknowns[0].into_base(), 0., 1e-17);
    close(found.unknowns[1].into_base(), 0.187e-6, 1e-17);
    // The interval that is held first is not the one that must be zero in the end.
    let modes = [ramp(-0.74, -0.53), ramp(0.91, 0.57), ramp(0.30, 0.77)];
    let answer = [3.8e-9, 429.2e-9, 0.];
    let end: [f64; 2] = std::array::from_fn(|i| {
        let rate = [[-0.74e6, 0.91e6, 0.30e6], [-0.53e6, 0.57e6, 0.77e6]][i];
        rate.iter().zip(&answer).map(|(r, t)| r * t).sum()
    });
    let stages: [Stage<'_, 2, 3>; 3] = std::array::from_fn(|k| Stage::free(&modes[k], k));
    let found = Pattern {
        stages: &stages,
        start: Start::Given([0., 0.]),
    }
    .solve(
        &[at(3, [1., 0.], -end[0], 1.), at(3, [0., 1.], -end[1], 1.)],
        [41.9e-9, 10.0e-9, 765.7e-9].map(seconds),
        wide,
    )
    .unwrap();
    assert!(found.residual <= 1e-11);
    assert!(found.durations.iter().all(|d| d.into_base() >= 0.));
}
