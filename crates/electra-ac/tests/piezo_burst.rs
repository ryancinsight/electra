//! Burst-envelope transmit specification: burst timing (burst length,
//! PRF, duty cycle), envelope shapes and composition with the bimorph
//! electrical drive.
//!
//! Every expected value below is either a definition (duty = burst x PRF),
//! a closed-form shape value, or an independent numerical integral of the
//! envelope samples; nothing is transcribed from the implementation.
use electra_ac::piezo::burst::{BurstEnvelope, BurstError, BurstTiming, EnvelopeShape, PulseTrain};
use electra_ac::{Dimensionless, Frequency, Time};

fn ms(v: f64) -> Time {
    Time::from_base(v * 1e-3)
}

fn hz(v: f64) -> Frequency {
    Frequency::from_base(v)
}

/// The reference train used by most tests: 10 ms bursts at 5 Hz
/// (200 ms period, 5 % duty), the pulsed pattern of the Ye et al.
/// cortical neuromodulation protocols.
fn reference_train() -> PulseTrain {
    PulseTrain::from_burst_and_prf(ms(10.0), hz(5.0)).unwrap()
}

// ---- Part A: burst timing -------------------------------------------------

#[test]
fn burst_and_prf_derive_period_and_duty() {
    let train = reference_train();
    assert_eq!(train.burst_length(), ms(10.0));
    assert_eq!(train.pulse_repetition_frequency(), hz(5.0));
    assert!((train.period().into_base() - 0.2).abs() < 1e-15);
    assert!((train.duty_cycle().into_base() - 0.05).abs() < 1e-15);
}

#[test]
fn burst_and_duty_derive_prf() {
    let train = PulseTrain::from_burst_and_duty(ms(10.0), Dimensionless::from_base(0.05)).unwrap();
    assert!((train.pulse_repetition_frequency().into_base() - 5.0).abs() < 1e-12);
    assert!((train.period().into_base() - 0.2).abs() < 1e-15);
    assert_eq!(train.burst_length(), ms(10.0));
}

#[test]
fn prf_and_duty_derive_burst() {
    let train = PulseTrain::from_prf_and_duty(hz(5.0), Dimensionless::from_base(0.05)).unwrap();
    assert!((train.burst_length().into_base() - 0.01).abs() < 1e-15);
    assert_eq!(train.pulse_repetition_frequency(), hz(5.0));
}

#[test]
fn burst_longer_than_period_is_rejected() {
    // 10 ms bursts at 200 Hz would need a duty cycle of 2.
    assert_eq!(
        PulseTrain::from_burst_and_prf(ms(10.0), hz(200.0)),
        Err(BurstError::Duty)
    );
}

#[test]
fn duty_outside_unit_interval_is_rejected() {
    assert_eq!(
        PulseTrain::from_burst_and_duty(ms(10.0), Dimensionless::from_base(1.5)),
        Err(BurstError::Duty)
    );
    assert_eq!(
        PulseTrain::from_burst_and_duty(ms(10.0), Dimensionless::from_base(0.0)),
        Err(BurstError::Duty)
    );
    assert_eq!(
        PulseTrain::from_prf_and_duty(hz(5.0), Dimensionless::from_base(-0.1)),
        Err(BurstError::Duty)
    );
}

#[test]
fn nonpositive_or_nonfinite_timing_is_rejected() {
    assert_eq!(
        PulseTrain::from_burst_and_prf(ms(0.0), hz(5.0)),
        Err(BurstError::Timing)
    );
    assert_eq!(
        PulseTrain::from_burst_and_prf(ms(-1.0), hz(5.0)),
        Err(BurstError::Timing)
    );
    assert_eq!(
        PulseTrain::from_burst_and_prf(ms(10.0), hz(0.0)),
        Err(BurstError::Timing)
    );
    assert_eq!(
        PulseTrain::from_burst_and_prf(Time::from_base(f64::NAN), hz(5.0)),
        Err(BurstError::Timing)
    );
    assert_eq!(
        PulseTrain::from_burst_and_duty(ms(10.0), Dimensionless::from_base(f64::INFINITY)),
        Err(BurstError::Duty)
    );
}

#[test]
fn changing_burst_length_leaves_prf_fixed_and_moves_duty() {
    let longer = reference_train().with_burst_length(ms(20.0)).unwrap();
    assert_eq!(longer.pulse_repetition_frequency(), hz(5.0));
    assert_eq!(longer.period(), reference_train().period());
    assert!((longer.duty_cycle().into_base() - 0.10).abs() < 1e-15);
}

#[test]
fn changing_prf_leaves_burst_fixed_and_moves_duty() {
    let faster = reference_train()
        .with_pulse_repetition_frequency(hz(10.0))
        .unwrap();
    assert_eq!(faster.burst_length(), ms(10.0));
    assert!((faster.duty_cycle().into_base() - 0.10).abs() < 1e-15);
    // Raising the PRF past 1 / burst length is a duty violation, not a
    // silent disagreement.
    assert_eq!(
        reference_train().with_pulse_repetition_frequency(hz(200.0)),
        Err(BurstError::Duty)
    );
}
// ---- Part B: envelope shapes ----------------------------------------------

fn reference_envelope(shape: EnvelopeShape) -> BurstEnvelope {
    BurstEnvelope::new(BurstTiming::Pulsed(reference_train()), shape).unwrap()
}

#[test]
fn rectangular_envelope_gates_on_burst_and_period() {
    let env = reference_envelope(EnvelopeShape::Rectangular);
    assert_eq!(env.at(Time::default()), 1.0);
    assert_eq!(env.at(ms(5.0)), 1.0);
    assert_eq!(env.at(ms(10.0)), 0.0, "burst end is exclusive");
    assert_eq!(env.at(ms(100.0)), 0.0);
    assert_eq!(env.at(ms(199.0)), 0.0);
    assert_eq!(env.at(ms(200.0)), 1.0, "second period starts");
    assert_eq!(env.at(ms(205.0)), 1.0);
    assert_eq!(
        env.at(ms(-1.0)),
        0.0,
        "no excitation before the train starts"
    );
}

#[test]
fn envelope_is_periodic() {
    let env = reference_envelope(EnvelopeShape::RaisedCosine { ramp: ms(2.0) });
    for t_ms in [0.0, 0.5, 1.0, 3.0, 9.0, 10.0, 50.0, 199.0] {
        let base = env.at(ms(t_ms));
        for k in 1..=5 {
            // Periodic up to the rounding of `t % period` (a few ulps);
            // exact bit equality across periods is not claimed.
            let shifted = env.at(ms(t_ms + 200.0 * f64::from(k)));
            assert!(
                (shifted - base).abs() < 1e-12,
                "t = {t_ms} ms, period {k}: {shifted} vs {base}"
            );
        }
    }
}

#[test]
fn linear_ramp_sample_points() {
    let env = reference_envelope(EnvelopeShape::LinearRamp { ramp: ms(2.0) });
    assert_eq!(env.at(ms(0.0)), 0.0);
    assert!((env.at(ms(1.0)) - 0.5).abs() < 1e-15);
    assert_eq!(env.at(ms(2.0)), 1.0);
    assert_eq!(env.at(ms(5.0)), 1.0);
    assert_eq!(env.at(ms(8.0)), 1.0);
    assert!((env.at(ms(9.0)) - 0.5).abs() < 1e-15);
    assert_eq!(env.at(ms(10.0)), 0.0);
    assert_eq!(env.at(ms(15.0)), 0.0);
}

#[test]
fn raised_cosine_sample_points() {
    let env = reference_envelope(EnvelopeShape::RaisedCosine { ramp: ms(2.0) });
    assert_eq!(env.at(ms(0.0)), 0.0);
    // Quarter ramp: 0.5 * (1 - cos(pi/4)).
    let quarter = 0.5 * (1.0 - (std::f64::consts::FRAC_PI_4).cos());
    assert!((env.at(ms(0.5)) - quarter).abs() < 1e-15);
    assert!((env.at(ms(1.0)) - 0.5).abs() < 1e-15);
    assert_eq!(env.at(ms(2.0)), 1.0);
    assert_eq!(env.at(ms(8.0)), 1.0);
    assert!((env.at(ms(9.0)) - 0.5).abs() < 1e-15);
    assert_eq!(env.at(ms(10.0)), 0.0);
}

#[test]
fn zero_ramp_shapes_reduce_to_rectangular() {
    for shape in [
        EnvelopeShape::LinearRamp {
            ramp: Time::default(),
        },
        EnvelopeShape::RaisedCosine {
            ramp: Time::default(),
        },
    ] {
        let env = reference_envelope(shape);
        let rect = reference_envelope(EnvelopeShape::Rectangular);
        for t_ms in [0.0, 1.0, 5.0, 9.999, 10.0, 100.0] {
            assert_eq!(env.at(ms(t_ms)), rect.at(ms(t_ms)), "t = {t_ms} ms");
        }
    }
}

#[test]
fn ramp_longer_than_half_burst_is_rejected() {
    assert_eq!(
        BurstEnvelope::new(
            BurstTiming::Pulsed(reference_train()),
            EnvelopeShape::LinearRamp { ramp: ms(6.0) },
        ),
        Err(BurstError::Ramp)
    );
    assert_eq!(
        BurstEnvelope::new(
            BurstTiming::Pulsed(reference_train()),
            EnvelopeShape::RaisedCosine { ramp: ms(-1.0) },
        ),
        Err(BurstError::Ramp)
    );
    // A ramp of exactly half the burst (triangular / full Hann window) is
    // the boundary case and is accepted.
    assert!(
        BurstEnvelope::new(
            BurstTiming::Pulsed(reference_train()),
            EnvelopeShape::RaisedCosine { ramp: ms(5.0) },
        )
        .is_ok()
    );
}

/// Midpoint-rule integral of `f` over one period of the reference train.
fn period_integral(env: &BurstEnvelope, square: bool) -> f64 {
    let n = 200_000usize;
    let period = 0.2;
    let dt = period / n as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let a = env.at(Time::from_base((i as f64 + 0.5) * dt));
        sum += if square { a * a } else { a };
    }
    sum * dt / period
}

#[test]
fn mean_envelope_matches_independent_integral() {
    for shape in [
        EnvelopeShape::Rectangular,
        EnvelopeShape::LinearRamp { ramp: ms(2.0) },
        EnvelopeShape::RaisedCosine { ramp: ms(2.0) },
        EnvelopeShape::RaisedCosine { ramp: ms(5.0) },
    ] {
        let env = reference_envelope(shape);
        let numeric = period_integral(&env, false);
        assert!(
            (env.mean() - numeric).abs() < 2e-5,
            "{shape:?}: analytic {} vs numeric {numeric}",
            env.mean()
        );
        let numeric_sq = period_integral(&env, true);
        assert!(
            (env.mean_square() - numeric_sq).abs() < 2e-5,
            "{shape:?}: analytic {} vs numeric {numeric_sq}",
            env.mean_square()
        );
    }
}

#[test]
fn mean_envelope_closed_forms() {
    // Rectangular: mean = mean square = duty.
    let env = reference_envelope(EnvelopeShape::Rectangular);
    assert!((env.mean() - 0.05).abs() < 1e-15);
    assert!((env.mean_square() - 0.05).abs() < 1e-15);
    // Ramped shapes lose exactly one ramp of area: mean = (burst - ramp) / period.
    let env = reference_envelope(EnvelopeShape::LinearRamp { ramp: ms(2.0) });
    assert!((env.mean() - 0.04).abs() < 1e-15);
    // Linear ramps: mean square = (burst - 4 ramp / 3) / period.
    assert!((env.mean_square() - (0.010 - 4.0 * 0.002 / 3.0) / 0.2).abs() < 1e-15);
    // Raised-cosine ramps: mean square = (burst - 5 ramp / 4) / period.
    let env = reference_envelope(EnvelopeShape::RaisedCosine { ramp: ms(2.0) });
    assert!((env.mean() - 0.04).abs() < 1e-15);
    assert!((env.mean_square() - (0.010 - 5.0 * 0.002 / 4.0) / 0.2).abs() < 1e-15);
}
