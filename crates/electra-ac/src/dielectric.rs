//! Causal dielectric loss with a nearly constant loss tangent.
//!
//! A loss tangent that does not depend on frequency needs a permittivity that falls
//! with frequency, or the material would respond before the field arrives
//! (Kramers–Kronig). A flat distribution of Debye relaxations between two corner
//! frequencies has both and a closed form (A. R. Djordjevic et al., *IEEE Trans.
//! Electromagn. Compat.* 43, 662, 2001):
//!
//! ```text
//! eps(w) = eps_inf + K ln((w2 + j w) / (w1 + j w))
//! ```
//!
//! [`DielectricLoss`] fixes `eps_inf` and `K` from the loss tangent at one
//! frequency. The factor multiplies a permittivity or capacitance measured there.
use crate::{Complex64, Dimensionless, Frequency};

/// Invalid loss tangent, reference frequency or band.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DielectricError {
    /// The loss tangent must be finite and nonnegative.
    LossTangent,
    /// Frequencies must be finite and positive, the corners ascending.
    Frequency,
    /// The loss is so high that the permittivity would turn negative above the band.
    Passivity,
}
impl core::fmt::Display for DielectricError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::LossTangent => "loss tangent must be finite and nonnegative",
            Self::Frequency => "dielectric frequencies must be finite, positive and ascending",
            Self::Passivity => "loss tangent is too high for a causal material over this band",
        })
    }
}
impl std::error::Error for DielectricError {}

/// Relative dispersion and loss of a dielectric. The default is lossless.
///
/// ```
/// use electra_ac::{Dimensionless, Frequency, dielectric::DielectricLoss};
/// let hz = Frequency::from_base;
/// let laminate = DielectricLoss::new(Dimensionless::from_base(0.02), hz(1e9), [hz(1e3), hz(1e12)])?;
/// let at_reference = laminate.factor(hz(1e9))?.into_base();
/// assert!((at_reference.re - 1.).abs() < 1e-15 && (at_reference.im + 0.02).abs() < 1e-17);
/// // Three decades lower the permittivity is higher and the loss tangent alike.
/// let low = laminate.factor(hz(1e6))?.into_base();
/// assert!((low.re - 1.0880).abs() < 1e-4 && (-low.im / low.re - 0.0184).abs() < 1e-4);
/// # Ok::<(), electra_ac::dielectric::DielectricError>(())
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct DielectricLoss {
    /// Strength of the relaxation, `K` over the reference permittivity.
    strength: f64,
    /// Real part of the logarithm at the reference frequency.
    offset: f64,
    /// Corner frequencies in Hz.
    band: [f64; 2],
}

impl DielectricLoss {
    /// Material with the loss tangent `tangent` at the frequency `at` and relaxations
    /// between the corners `band`. The loss `eps''` varies by less than 7 % from one
    /// decade above the lower corner to one decade below the upper one, and vanishes
    /// outside the band.
    pub fn new(
        tangent: Dimensionless,
        at: Frequency,
        band: [Frequency; 2],
    ) -> Result<Self, DielectricError> {
        let (tangent, at) = (tangent.into_base(), at.into_base());
        let band = band.map(Frequency::into_base);
        if !(tangent.is_finite() && tangent >= 0.) {
            return Err(DielectricError::LossTangent);
        }
        if !(at.is_finite() && at > 0. && band[0] > 0. && band[1] > band[0] && band[1].is_finite())
        {
            return Err(DielectricError::Frequency);
        }
        let reference = logarithm(at, band);
        let loss = Self {
            strength: tangent / -reference.im,
            offset: reference.re,
            band,
        };
        // The logarithm vanishes far above the band.
        if loss.strength * loss.offset < 1. {
            Ok(loss)
        } else {
            Err(DielectricError::Passivity)
        }
    }

    /// Complex permittivity at a frequency over the real permittivity at the reference
    /// frequency, `eps' - j eps''` under `exp(+j w t)`. It is real at DC.
    pub fn factor(self, frequency: Frequency) -> Result<Dimensionless<Complex64>, DielectricError> {
        let hz = frequency.into_base();
        if !(hz.is_finite() && hz >= 0.) {
            return Err(DielectricError::Frequency);
        }
        let one = Complex64::from(1.);
        if self.strength == 0. {
            return Ok(Dimensionless::from_base(one));
        }
        let shift = logarithm(hz, self.band) - self.offset;
        Ok(Dimensionless::from_base(one + shift * self.strength))
    }
}

/// `ln((f2 + j f) / (f1 + j f))` without cancellation in either component.
fn logarithm(f: f64, [f1, f2]: [f64; 2]) -> Complex64 {
    // |f2 + j f|^2 / |f1 + j f|^2 - 1 = (f2 - f1)(f2 + f1) / (f1^2 + f^2).
    let size = f1.hypot(f);
    let excess = ((f2 - f1) / size) * ((f2 + f1) / size);
    let angle = ((f2 - f1) * (f / size)).atan2(f1 * (f2 / size) + f * (f / size));
    Complex64::new(0.5 * excess.ln_1p(), -angle)
}
