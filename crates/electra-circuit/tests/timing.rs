//! Edge-case tests for `transient::timing` (singular closure, zero-duration clamping, scaling).
use electra_circuit::transient::{
    Condition, LinearMode, ModeError, Pattern, Periodicity, Stage, Start, Time, TimingError,
    TimingOptions,
};

fn seconds(t: f64) -> Time {
    Time::from_base(t)
}

fn options() -> TimingOptions {
    TimingOptions {
        tolerance: 1e-11,
        iterations: 40,
        reach: seconds(1.),
    }
}

#[test]
fn rejects_singular_full_and_half_wave_periodic_closures() {
    // Zero-dynamics mode M = I under full-wave closure (I - M = 0) is singular.
    let idle = LinearMode::new([[0.]], [0.]).unwrap();
    let stages = [Stage::<1, 1>::free(&idle, 0)];
    let err = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::Full,
            sums: [false],
        },
    }
    .solve(
        &[Condition {
            after: 1,
            weight: [1.],
            offset: 0.,
            scale: 1.,
        }],
        [seconds(1e-6)],
        options(),
    )
    .unwrap_err();
    assert_eq!(err, TimingError::Mode(ModeError::Singular));

    // When all states are pure accumulators (`sums = [true]`), closure is the identity and succeeds.
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    let stages = [Stage::<1, 1>::free(&ramp, 0)];
    let timed = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::Full,
            sums: [true],
        },
    }
    .solve(
        &[Condition {
            after: 1,
            weight: [1.],
            offset: -2.,
            scale: 1.,
        }],
        [seconds(1e-6)],
        options(),
    )
    .unwrap();
    assert!((timed.unknowns[0].into_base() - 2e-6).abs() < 1e-17);
    assert_eq!(timed.states[0][0], 0.);
}

#[test]
fn zero_duration_stage_clamping_and_full_blocking_stall_cleanly() {
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    // Single unknown already at 0, trying to reach -1 A stalls when held at 0.
    let stages = [Stage::<1, 1>::free(&ramp, 0)];
    let err = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    }
    .solve(
        &[Condition {
            after: 1,
            weight: [1.],
            offset: 1.,
            scale: 1.,
        }],
        [seconds(0.)],
        options(),
    )
    .unwrap_err();
    assert!(matches!(err, TimingError::Stalled(left) if (left - 1.).abs() < 1e-12));

    // Zero-duration fixed stage beside a free stage does not falsely block movement.
    let stages = [
        Stage::<1, 1>::fixed(&ramp, seconds(0.)),
        Stage::free(&ramp, 0),
    ];
    let timed = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    }
    .solve(
        &[Condition {
            after: 2,
            weight: [1.],
            offset: -1.5,
            scale: 1.,
        }],
        [seconds(0.)],
        options(),
    )
    .unwrap();
    assert!((timed.unknowns[0].into_base() - 1.5e-6).abs() < 1e-17);
    assert_eq!(timed.durations[0].into_base(), 0.);
}

#[test]
fn condition_scaling_supports_negative_scale_and_rejects_overflow_or_nonfinite() {
    let ramp = LinearMode::new([[0.]], [1e6]).unwrap();
    let stages = [Stage::<1, 1>::free(&ramp, 0)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    };

    // Negative scale reverses residual sign without affecting solution or slopes consistency.
    let timed = pattern
        .solve(
            &[Condition {
                after: 1,
                weight: [1.],
                offset: -2.5,
                scale: -5.,
            }],
            [seconds(1e-6)],
            options(),
        )
        .unwrap();
    assert!((timed.unknowns[0].into_base() - 2.5e-6).abs() < 1e-17);
    assert!((timed.slopes[0][0] - (-2e5)).abs() < 1e-6);

    // Subnormal scale causing division overflow reports ModeError::Range.
    let overflow = pattern
        .solve(
            &[Condition {
                after: 1,
                weight: [1.],
                offset: 1.,
                scale: 1e-315,
            }],
            [seconds(1e-6)],
            options(),
        )
        .unwrap_err();
    assert_eq!(overflow, TimingError::Mode(ModeError::Range));

    // Non-finite options or condition scale are rejected as TimingError::Input.
    let bad_opts = TimingOptions {
        tolerance: f64::INFINITY,
        ..options()
    };
    assert_eq!(
        pattern
            .solve(
                &[Condition {
                    after: 1,
                    weight: [1.],
                    offset: -1.,
                    scale: 1.,
                }],
                [seconds(1e-6)],
                bad_opts,
            )
            .unwrap_err(),
        TimingError::Input
    );
    assert_eq!(
        pattern
            .solve(
                &[Condition {
                    after: 1,
                    weight: [1.],
                    offset: -1.,
                    scale: f64::INFINITY,
                }],
                [seconds(1e-6)],
                options(),
            )
            .unwrap_err(),
        TimingError::Input
    );
}
