//! Burst-envelope transmit specification: burst timing (burst length,
//! PRF, duty cycle), envelope shapes and composition with the bimorph
//! electrical drive.
//!
//! Every expected value below is either a definition (duty = burst x PRF),
//! a closed-form shape value, or an independent numerical integral of the
//! envelope samples; nothing is transcribed from the implementation.
use electra_ac::piezo::burst::{BurstError, PulseTrain};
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
