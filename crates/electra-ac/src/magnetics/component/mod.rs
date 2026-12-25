//! Inductors and transformers from windings, a core and lumped capacitances.
mod inductor;
mod transformer;

use super::winding::WindingError;
use crate::{Capacitance, Complex64, ElectricalImpedance, Frequency, Inductance};
pub use inductor::Inductor;
pub use transformer::{Transformer, TransformerSpec, WindingCapacitance};

/// Invalid part, load or frequency, or a result outside the numeric range.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ComponentError {
    /// Magnetizing inductance must be finite and positive.
    Inductance,
    /// The signed turns ratio must be finite and nonzero.
    TurnsRatio,
    /// Core-loss resistance must be finite and positive.
    CoreLoss,
    /// Winding capacitance must be finite and nonnegative.
    Capacitance,
    /// Load admittance must be finite with a nonnegative conductance.
    Load,
    /// Frequency must be finite and positive.
    Frequency,
    /// A result exceeds the numeric range.
    DynamicRange,
    /// A winding could not be solved.
    Winding(WindingError),
}
impl From<WindingError> for ComponentError {
    fn from(error: WindingError) -> Self {
        Self::Winding(error)
    }
}
impl std::fmt::Display for ComponentError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Inductance => "magnetizing inductance must be finite and positive",
            Self::TurnsRatio => "signed turns ratio must be finite and nonzero",
            Self::CoreLoss => "core-loss resistance must be finite and positive",
            Self::Capacitance => "winding capacitance must be finite and nonnegative",
            Self::Load => "load admittance must be finite and passive",
            Self::Frequency => "frequency must be finite and positive",
            Self::DynamicRange => "winding component exceeded the numeric range",
            Self::Winding(error) => return error.fmt(f),
        })
    }
}
impl std::error::Error for ComponentError {}

/// Magnetizing inductance of a core with its loss as a parallel resistance.
#[derive(Clone, Copy, Debug)]
struct Magnetizing {
    inductance: f64,
    /// Conductance of the core loss, zero for a lossless core.
    loss: f64,
}
impl Magnetizing {
    fn new(
        inductance: Inductance,
        loss: Option<ElectricalImpedance>,
    ) -> Result<Self, ComponentError> {
        let l = inductance.into_base();
        if !(l.is_finite() && l > 0.) {
            return Err(ComponentError::Inductance);
        }
        let loss = match loss.map(ElectricalImpedance::into_base) {
            None => 0.,
            Some(r) if r.is_finite() && r > 0. => r.recip(),
            Some(_) => return Err(ComponentError::CoreLoss),
        };
        Ok(Self {
            inductance: l,
            loss,
        })
    }

    /// Admittance at an angular frequency.
    fn admittance(self, w: f64) -> Complex64 {
        Complex64::new(self.loss, -(w * self.inductance).recip())
    }
}

/// Capacitance in base units if it is finite and nonnegative.
fn capacitance(value: Capacitance) -> Result<f64, ComponentError> {
    let c = value.into_base();
    if c.is_finite() && c >= 0. {
        Ok(c)
    } else {
        Err(ComponentError::Capacitance)
    }
}

/// Angular frequency of a finite positive frequency.
fn angular(frequency: Frequency) -> Result<f64, ComponentError> {
    let w = std::f64::consts::TAU * frequency.into_base();
    if w.is_finite() && w > 0. {
        Ok(w)
    } else {
        Err(ComponentError::Frequency)
    }
}
