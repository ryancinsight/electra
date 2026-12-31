//! Burst-envelope specification for pulsed transmit drive.
//!
//! A pulsed ultrasound protocol is specified by its *envelope*: how long
//! each burst lasts, how often bursts repeat, and how the carrier
//! amplitude rises and falls within a burst. This module models that
//! envelope as three composable components:
//!
//! - [`PulseTrain`] (with [`BurstTiming`]) fixes the burst timing:
//!   burst length, pulse repetition frequency (PRF) and duty cycle.
//! - [`EnvelopeShape`] fixes the amplitude profile within one burst:
//!   rectangular, linear ramps, or raised-cosine ramps.
//! - [`BurstEnvelope`] combines timing and shape into the dimensionless
//!   envelope function `a(t)`, and [`BurstDrive`] composes an envelope with
//!   the bimorph [`ElectricalDrive`] so a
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
//! wrapped [`ElectricalDrive`] unchanged at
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
//! envelope and the delivered one and are outside this module. The transient
//! module of `electra-circuit` solves the ringing of the element behind a
//! source resistance (`BurstResponse`). Burst
//! patterns that are not a single periodic train — nested theta-burst
//! patterns, chirped PRF, one-shot bursts — are likewise not
//! representable here; a theta burst can be approximated by its inner or
//! outer train, not both.

use super::beam::ElectricalDrive;
use crate::{Dimensionless, ElectricFieldStrength, ElectricPotential, Frequency, Time};
use core::fmt;

/// Relative slack in the duty-cycle check: an authoritative pair whose
/// implied duty cycle exceeds 1 by at most this fraction is read as a
/// duty cycle of exactly 1 (the burst fills its period), absorbing the
/// rounding of `1 / PRF` and of the caller's own inputs. Anything larger
/// is a genuine inconsistency and is rejected. A ramp of half the burst has the
/// same slack.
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

/// Amplitude profile within one burst, as a function of the local burst
/// time `tau in [0, T_b]`. The profile is 0 at the burst edges for the
/// ramped shapes and 1 on the plateau between the ramps.
///
/// The ramp duration is the duration of *each* ramp (up and down are
/// symmetric); it may be at most half the burst length, so a ramp of
/// exactly `T_b / 2` gives a triangular (linear) or full Hann
/// (raised-cosine) burst with no plateau. A zero ramp reduces both
/// ramped shapes to [`EnvelopeShape::Rectangular`]. New shapes are added
/// as variants here; every variant is defined on the whole burst and
/// takes values in `[0, 1]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EnvelopeShape {
    /// Full amplitude for the whole burst, switching on and off
    /// instantaneously at the burst edges.
    Rectangular,
    /// Linear ramps up and down, each of duration `ramp`, with a
    /// full-amplitude plateau between them.
    LinearRamp {
        /// Duration of each ramp.
        ramp: Time,
    },
    /// Raised-cosine (Hann) ramps up and down, each of duration `ramp`,
    /// with a full-amplitude plateau between them. The ramp is
    /// `0.5 (1 - cos(pi tau / ramp))` up and its mirror down, so the
    /// profile is smooth (continuous first derivative) at the plateau.
    RaisedCosine {
        /// Duration of each ramp.
        ramp: Time,
    },
}

impl EnvelopeShape {
    /// Ramp duration in seconds (0 for the rectangular shape).
    fn ramp(&self) -> f64 {
        match self {
            Self::Rectangular => 0.0,
            Self::LinearRamp { ramp } | Self::RaisedCosine { ramp } => ramp.into_base(),
        }
    }

    /// The shape with its ramp limited to `half` a burst, in seconds, when it exceeds that
    /// by rounding only.
    fn within(self, half: f64) -> Result<Self, BurstError> {
        if self.ramp() <= half {
            return Ok(self);
        }
        if self.ramp() > half * (1.0 + DUTY_SLACK) {
            return Err(BurstError::Ramp);
        }
        let ramp = Time::from_base(half);
        Ok(match self {
            Self::Rectangular => Self::Rectangular,
            Self::LinearRamp { .. } => Self::LinearRamp { ramp },
            Self::RaisedCosine { .. } => Self::RaisedCosine { ramp },
        })
    }

    /// Shape value at local burst time `tau` in a burst of length
    /// `burst` (both seconds, `0 <= tau < burst`). The caller
    /// guarantees the ramp fits the burst (see [`BurstEnvelope::new`]).
    fn at(&self, tau: f64, burst: f64) -> f64 {
        match self {
            Self::Rectangular => 1.0,
            Self::LinearRamp { .. } => {
                let ramp = self.ramp();
                if ramp <= 0.0 || (tau >= ramp && tau <= burst - ramp) {
                    1.0
                } else if tau < ramp {
                    tau / ramp
                } else {
                    (burst - tau) / ramp
                }
            }
            Self::RaisedCosine { .. } => {
                let ramp = self.ramp();
                if ramp <= 0.0 || (tau >= ramp && tau <= burst - ramp) {
                    1.0
                } else if tau < ramp {
                    0.5 * (1.0 - (core::f64::consts::PI * tau / ramp).cos())
                } else {
                    0.5 * (1.0 + (core::f64::consts::PI * (tau - (burst - ramp)) / ramp).cos())
                }
            }
        }
    }

    /// Integrals of the shape and of its square over one burst of
    /// length `burst` (seconds). Both ramped shapes have ramp area
    /// `ramp / 2` per ramp; the squared integrals differ (linear ramps
    /// contribute `ramp / 3` per ramp, raised-cosine ramps
    /// `3 ramp / 8`).
    fn integrals(&self, burst: f64) -> (f64, f64) {
        let ramp = self.ramp();
        match self {
            Self::Rectangular => (burst, burst),
            Self::LinearRamp { .. } => (burst - ramp, burst - 4.0 * ramp / 3.0),
            Self::RaisedCosine { .. } => (burst - ramp, burst - 5.0 * ramp / 4.0),
        }
    }
}

/// A complete burst envelope: when bursts occur ([`BurstTiming`]) and
/// the amplitude profile within each burst ([`EnvelopeShape`]).
///
/// The envelope function `a(t)` is dimensionless, in `[0, 1]`, and is
/// defined for all `t`: a pulsed train starts at `t = 0` (the envelope
/// is 0 before that and in the off part of each period, the interval
/// `[T_b, T)` of each period), and the burst interval within a period is
/// `[0, T_b)`, so a rectangular envelope switches off exactly at
/// `t = T_b`. At later burst edges the period and the time carry their own
/// rounding, so a time computed as `k / PRF` can fall on either side of the
/// edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BurstEnvelope {
    timing: BurstTiming,
    shape: EnvelopeShape,
}

impl BurstEnvelope {
    /// Combine a timing and a shape. The shape's ramp must be finite,
    /// nonnegative and — for a pulsed train — at most half the burst
    /// length.
    pub fn new(timing: BurstTiming, shape: EnvelopeShape) -> Result<Self, BurstError> {
        let ramp = shape.ramp();
        if !ramp.is_finite() || ramp < 0.0 {
            return Err(BurstError::Ramp);
        }
        let shape = match timing {
            BurstTiming::Continuous => shape,
            BurstTiming::Pulsed(train) => shape.within(train.burst_length().into_base() / 2.0)?,
        };
        Ok(Self { timing, shape })
    }

    /// The continuous-transmission envelope: identically 1. This is the
    /// special case that reproduces the existing steady-state drive
    /// behaviour exactly.
    pub fn continuous() -> Self {
        Self {
            timing: BurstTiming::Continuous,
            shape: EnvelopeShape::Rectangular,
        }
    }

    /// When the bursts of this envelope occur.
    pub fn timing(&self) -> BurstTiming {
        self.timing
    }

    /// The amplitude profile within each burst.
    pub fn shape(&self) -> EnvelopeShape {
        self.shape
    }

    /// Envelope value `a(t)` at time `t`. Non-finite times give 0.
    pub fn at(&self, time: Time) -> Dimensionless {
        Dimensionless::from_base(self.value(time.into_base()))
    }

    fn value(&self, t: f64) -> f64 {
        match self.timing {
            BurstTiming::Continuous => {
                if t.is_finite() {
                    1.0
                } else {
                    0.0
                }
            }
            BurstTiming::Pulsed(train) => {
                if !t.is_finite() || t < 0.0 {
                    return 0.0;
                }
                let period = train.period().into_base();
                let burst = train.burst_length().into_base();
                let tau = t % period;
                if tau >= burst {
                    0.0
                } else {
                    self.shape.at(tau, burst)
                }
            }
        }
    }

    /// Time average of `a(t)` over one period (1 for continuous
    /// transmission). For a pulsed train this is the duty cycle reduced
    /// by the ramp area: `(T_b - ramp) / T` for both ramped shapes,
    /// `T_b / T` for the rectangular shape.
    pub fn mean(&self) -> Dimensionless {
        let value = match self.timing {
            BurstTiming::Continuous => 1.0,
            BurstTiming::Pulsed(train) => {
                self.shape.integrals(train.burst_length().into_base()).0
                    / train.period().into_base()
            }
        };
        Dimensionless::from_base(value)
    }

    /// Time average of `a(t)^2` over one period (1 for continuous
    /// transmission) — the factor by which burst gating scales a
    /// mean-square (intensity-like) quantity relative to continuous
    /// transmission at the same peak amplitude.
    pub fn mean_square(&self) -> Dimensionless {
        let value = match self.timing {
            BurstTiming::Continuous => 1.0,
            BurstTiming::Pulsed(train) => {
                self.shape.integrals(train.burst_length().into_base()).1
                    / train.period().into_base()
            }
        };
        Dimensionless::from_base(value)
    }
}

/// An [`ElectricalDrive`] gated by a [`BurstEnvelope`]: the commanded
/// transmit excitation over time.
///
/// The composition is deliberately thin: the envelope scales the
/// drive's amplitude, nothing else. Feeding the scaled drive into the
/// bimorph solver (or any other consumer) at a sequence of times is the
/// caller's loop; this type answers the per-instant questions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BurstDrive {
    drive: ElectricalDrive,
    envelope: BurstEnvelope,
}

impl BurstDrive {
    /// Gate a drive with an envelope. The drive's own finiteness is
    /// validated where it is consumed (as before this composition
    /// existed, e.g. by `BeamLoad`); the envelope is already validated
    /// by its constructor.
    pub fn new(drive: ElectricalDrive, envelope: BurstEnvelope) -> Self {
        Self { drive, envelope }
    }

    /// The underlying steady-state drive: the excitation at envelope
    /// peak.
    pub fn drive(&self) -> ElectricalDrive {
        self.drive
    }

    /// The envelope this drive is gated by.
    pub fn envelope(&self) -> BurstEnvelope {
        self.envelope
    }

    /// Envelope value `a(t)` at time `t`; see [`BurstEnvelope::at`].
    pub fn envelope_at(&self, time: Time) -> Dimensionless {
        self.envelope.at(time)
    }

    /// The drive scaled by the envelope at time `t`: `Off` stays `Off`;
    /// the voltage or field of the other variants is multiplied by
    /// `a(t)`. In the off part of a period the result is the wrapped
    /// variant at zero amplitude, not `Off`. With a continuous envelope
    /// the result is the wrapped drive itself, unchanged, at every
    /// instant — the steady-state behaviour this module extends.
    pub fn drive_at(&self, time: Time) -> ElectricalDrive {
        let a = self.envelope.value(time.into_base());
        match self.drive {
            ElectricalDrive::Off => ElectricalDrive::Off,
            ElectricalDrive::VoltagePerLayer(v) => {
                ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(v.into_base() * a))
            }
            ElectricalDrive::UniformField(e) => {
                ElectricalDrive::UniformField(ElectricFieldStrength::from_base(e.into_base() * a))
            }
        }
    }

    /// Unit-peak carrier waveform sample, `a(t) cos(2 pi f t)`: the
    /// time-domain excitation shape, to be scaled by the caller's
    /// carrier amplitude (the wrapped drive's voltage or field). With a
    /// continuous envelope this is the bare carrier.
    pub fn waveform_at(&self, time: Time, carrier: Frequency) -> Dimensionless {
        let env = self.envelope.value(time.into_base());
        if env == 0.0 {
            return Dimensionless::from_base(0.0);
        }
        let product = carrier.into_base() * time.into_base();
        if !product.is_finite() {
            return Dimensionless::from_base(0.0);
        }
        // Whole cycles drop out first, so late times keep their phase.
        let cycles = product.fract();
        Dimensionless::from_base(env * (core::f64::consts::TAU * cycles).cos())
    }
}
