//! Burst-envelope specification for pulsed transmit drive.
//!
//! A pulsed ultrasound protocol is specified by its *envelope*: how long
//! each burst lasts, how often bursts repeat, and how the carrier
//! amplitude rises and falls within a burst. This module models that
//! envelope as three composable components:
//!
//! - [`PulseTrain`] (with [`BurstTiming`]) fixes the burst timing:
//!   burst length, pulse repetition frequency (PRF) and duty cycle.
//! - `EnvelopeShape` fixes the amplitude profile within one burst:
//!   rectangular, linear ramps, or raised-cosine ramps.
//! - `BurstEnvelope` combines timing and shape into the dimensionless
//!   envelope function `a(t)`, and `BurstDrive` composes an envelope with
//!   the bimorph [`ElectricalDrive`](super::beam::ElectricalDrive) so a
//!   caller can ask for the excitation at any instant.
//!
//! # Timing: two authoritative quantities, one derived
//!
//! Burst length `T_b`, period `T = 1 / PRF` and duty cycle
//! `d = T_b / T = T_b * PRF` are three quantities with one constraint, so
//! exactly two of them are independent. [`PulseTrain`] makes the
//! authoritative pair explicit in its constructors
//! (`from_burst_and_prf`, `from_burst_and_duty`, `from_prf_and_duty`);
//! the third quantity is always derived from the stored pair, never
//! stored separately, so the three can never silently disagree. A pair
//! that implies a duty cycle above 1 (a burst longer than its period)
//! is rejected with [`BurstError::Duty`]. Once constructed,
//! `with_burst_length` and `with_pulse_repetition_frequency` each move
//! one stored quantity and re-derive the duty cycle.
//!
//! # Continuous transmission
//!
//! [`BurstTiming::Continuous`] is the steady-state special case: the
//! envelope is identically 1 and a `BurstDrive` built on it returns the
//! wrapped [`ElectricalDrive`](super::beam::ElectricalDrive) unchanged at
//! every instant. Note that a *pulsed* train at 100 % duty is not
//! continuous transmission: its envelope shape still applies once per
//! period.
//!
//! # Validity regime
//!
//! The envelope is the *commanded* excitation, in the time domain, for
//! periodic burst trains that start at `t = 0`. It is an analytic
//! function of time — no sampling, quantisation or solver error is
//! involved. The model does not include any delivery physics: amplifier
//! slew, current limiting and thermal droop, matching-network ringing
//! and transducer-Q envelope distortion all act between the commanded
//! envelope and the delivered one and are outside this module (they need
//! a transient chain solve, which this crate does not have). Burst
//! patterns that are not a single periodic train — nested theta-burst
//! patterns, chirped PRF, one-shot bursts — are likewise not
//! representable here; a theta burst can be approximated by its inner or
//! outer train, not both.

use crate::{Dimensionless, Frequency, Time};
use core::fmt;

/// Relative slack in the duty-cycle check: an authoritative pair whose
/// implied duty cycle exceeds 1 by at most this fraction is read as a
/// duty cycle of exactly 1 (the burst fills its period), absorbing the
/// rounding of `1 / PRF` and of the caller's own inputs. Anything larger
/// is a genuine inconsistency and is rejected.
const DUTY_SLACK: f64 = 1e-12;

/// Invalid burst timing, duty cycle or envelope shape.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BurstError {
    /// A burst length, period or PRF is not finite and positive.
    Timing,
    /// A duty cycle is not in `(0, 1]`, or the authoritative pair implies
    /// a duty cycle above 1 (a burst longer than its period).
    Duty,
    /// A ramp duration is not finite and nonnegative, or exceeds half
    /// the burst length (the ramps would overlap).
    Ramp,
}

impl fmt::Display for BurstError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Timing => "burst length, period and PRF must be finite and positive",
            Self::Duty => "duty cycle must lie in (0, 1] and the burst must fit its period",
            Self::Ramp => "ramp duration must be finite, nonnegative and at most half the burst",
        })
    }
}
impl std::error::Error for BurstError {}

/// Timing of a periodic burst train: a burst length and a repetition
/// period. The duty cycle is derived, never stored, so burst length,
/// PRF and duty cycle cannot disagree; see the module documentation for
/// the authoritative-pair rule.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PulseTrain {
    burst: Time,
    period: Time,
}

impl PulseTrain {
    fn checked(burst: f64, period: f64) -> Result<Self, BurstError> {
        if !burst.is_finite() || burst <= 0.0 || !period.is_finite() || period <= 0.0 {
            return Err(BurstError::Timing);
        }
        if burst > period * (1.0 + DUTY_SLACK) {
            return Err(BurstError::Duty);
        }
        Ok(Self {
            burst: Time::from_base(burst.min(period)),
            period: Time::from_base(period),
        })
    }

    fn checked_duty(duty: f64) -> Result<f64, BurstError> {
        if duty.is_finite() && duty > 0.0 && duty <= 1.0 {
            Ok(duty)
        } else {
            Err(BurstError::Duty)
        }
    }

    fn checked_prf(prf: f64) -> Result<f64, BurstError> {
        if prf.is_finite() && prf > 0.0 {
            Ok(1.0 / prf)
        } else {
            Err(BurstError::Timing)
        }
    }

    /// Construct from burst length and PRF; the duty cycle is derived.
    pub fn from_burst_and_prf(burst: Time, prf: Frequency) -> Result<Self, BurstError> {
        Self::checked(burst.into_base(), Self::checked_prf(prf.into_base())?)
    }

    /// Construct from burst length and duty cycle; the PRF is derived.
    pub fn from_burst_and_duty(burst: Time, duty: Dimensionless) -> Result<Self, BurstError> {
        let duty = Self::checked_duty(duty.into_base())?;
        let burst = burst.into_base();
        Self::checked(burst, burst / duty)
    }

    /// Construct from PRF and duty cycle; the burst length is derived.
    pub fn from_prf_and_duty(prf: Frequency, duty: Dimensionless) -> Result<Self, BurstError> {
        let duty = Self::checked_duty(duty.into_base())?;
        let period = Self::checked_prf(prf.into_base())?;
        Self::checked(duty * period, period)
    }

    /// On-time of each burst.
    pub fn burst_length(&self) -> Time {
        self.burst
    }

    /// Repetition period, `1 / PRF`.
    pub fn period(&self) -> Time {
        self.period
    }

    /// Pulse repetition frequency, `1 / period`.
    pub fn pulse_repetition_frequency(&self) -> Frequency {
        Frequency::from_base(1.0 / self.period.into_base())
    }

    /// Duty cycle, `burst / period`, always in `(0, 1]`.
    pub fn duty_cycle(&self) -> Dimensionless {
        Dimensionless::from_base(self.burst.into_base() / self.period.into_base())
    }

    /// A copy with a new burst length; the period (and so the PRF) is
    /// unchanged and the duty cycle is re-derived.
    pub fn with_burst_length(&self, burst: Time) -> Result<Self, BurstError> {
        Self::checked(burst.into_base(), self.period.into_base())
    }

    /// A copy with a new PRF; the burst length is unchanged and the
    /// duty cycle is re-derived.
    pub fn with_pulse_repetition_frequency(&self, prf: Frequency) -> Result<Self, BurstError> {
        Self::checked(self.burst.into_base(), Self::checked_prf(prf.into_base())?)
    }
}

/// When bursts occur: one periodic train, or continuous transmission.
///
/// The continuous case is the existing steady-state behaviour of the
/// transmit chain, kept as a special case of the envelope model rather
/// than as a separate code path.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BurstTiming {
    /// Continuous transmission: the envelope is identically 1.
    Continuous,
    /// A periodic burst train.
    Pulsed(PulseTrain),
}
