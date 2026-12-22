use super::TwoPort;
use crate::{Complex64, Dimensionless, Frequency, Time};

/// Even-mode eigenvalue of a symmetric scattering matrix.
///
/// Distinct from [`OddModeGain`] so the two cannot be exchanged by position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EvenModeGain(Dimensionless);

impl EvenModeGain {
    /// Wrap a dimensionless even-mode gain. Finiteness is checked by the model.
    #[inline]
    #[must_use]
    pub const fn from_dimensionless(gain: Dimensionless) -> Self {
        Self(gain)
    }

    /// The stored dimensionless gain.
    #[inline]
    #[must_use]
    pub const fn dimensionless(self) -> Dimensionless {
        self.0
    }
}

/// Odd-mode eigenvalue of a symmetric scattering matrix.
///
/// Distinct from [`EvenModeGain`] so the two cannot be exchanged by position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OddModeGain(Dimensionless);

impl OddModeGain {
    /// Wrap a dimensionless odd-mode gain. Finiteness is checked by the model.
    #[inline]
    #[must_use]
    pub const fn from_dimensionless(gain: Dimensionless) -> Self {
        Self(gain)
    }

    /// The stored dimensionless gain.
    #[inline]
    #[must_use]
    pub const fn dimensionless(self) -> Dimensionless {
        self.0
    }
}

/// Causal reciprocal two-port fit with real modal gains and a common delay.
///
/// The even and odd gains are the eigenvalues of the symmetric scattering
/// matrix before multiplication by the all-pass delay. The model is passive
/// at every frequency exactly when both gain magnitudes are at most one.
///
/// ```compile_fail,E0308
/// use electra_ac::{Dimensionless, Time, interconnect::{DelayedReciprocalModel, EvenModeGain, OddModeGain}};
/// let even = EvenModeGain::from_dimensionless(Dimensionless::from_base(1.0));
/// let odd = OddModeGain::from_dimensionless(Dimensionless::from_base(-1.0));
/// let _ = DelayedReciprocalModel::new(Time::from_base(0.0), odd, even);
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DelayedReciprocalModel {
    delay: f64,
    even_gain: f64,
    odd_gain: f64,
}

impl DelayedReciprocalModel {
    /// Construct a model from a nonnegative delay and finite modal gains.
    pub fn new(delay: Time, even_gain: EvenModeGain, odd_gain: OddModeGain) -> Option<Self> {
        let delay = delay.into_base();
        let even_gain = even_gain.dimensionless().into_base();
        let odd_gain = odd_gain.dimensionless().into_base();
        (delay.is_finite() && delay >= 0. && even_gain.is_finite() && odd_gain.is_finite())
            .then_some(Self {
                delay,
                even_gain,
                odd_gain,
            })
    }

    /// Return one minus the largest scattering singular value.
    pub fn passivity_margin(self) -> f64 {
        1. - self.even_gain.abs().max(self.odd_gain.abs())
    }

    /// Project both orthogonal power-wave modes onto the passive unit interval.
    ///
    /// This is the nearest passive model in the modal Euclidean norm. It is not
    /// a sample-wise clipping rule: the repaired modal bound holds over the
    /// model's complete frequency domain.
    pub fn project_passive(self) -> Self {
        Self {
            delay: self.delay,
            even_gain: self.even_gain.clamp(-1., 1.),
            odd_gain: self.odd_gain.clamp(-1., 1.),
        }
    }

    /// Evaluate at a finite nonnegative frequency in hertz.
    ///
    /// Returns `None` when the input or the computed phase is unrepresentable.
    pub fn at(self, frequency: Frequency) -> Option<TwoPort> {
        let frequency = frequency.into_base();
        let angle = -crate::angular::cycle() * (frequency * self.delay);
        if !frequency.is_finite() || frequency < 0. || !angle.is_finite() {
            return None;
        }
        let phase = Complex64::cis(angle);
        let port = TwoPort {
            reflection: phase * (self.even_gain * 0.5 + self.odd_gain * 0.5),
            transmission: phase * (self.even_gain * 0.5 - self.odd_gain * 0.5),
        };
        [port.reflection, port.transmission]
            .iter()
            .all(|value| value.re.is_finite() && value.im.is_finite())
            .then_some(port)
    }
}
