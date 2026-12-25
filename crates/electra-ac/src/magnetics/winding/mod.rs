//! Resistance and leakage of transformer and inductor windings over frequency.
//!
//! The layers lie in the window of a core with a high permeability. The field in
//! the window then runs parallel to the layers. It rises from zero on one side of
//! the winding to `N I / b` on the other, where `b` is the breadth of the window.
//! In an interleaved transformer each section between two planes without field is
//! a winding of its own.
//!
//! - [`FoilWinding`] is the exact solution for foils of the full breadth
//!   (P. L. Dowell, *Proc. IEE* 113, 1387, 1966).
//! - [`WireWinding`] is the exact two-dimensional solution for round wires in
//!   regular layers, with the distortion of the field between neighbouring turns.
//! - [`LitzWinding`] homogenizes bundles of thin strands.
//! - [`SeriesWinding`] holds a measured resistance and leakage inductance.
//!
//! Every winding returns the series impedance of its own space: the conductors and
//! the field between half a layer pitch below the first and above the last layer.
//! The magnetizing inductance of the core, the space between two windings and the
//! winding capacitance are separate parts, see
//! [`Inductor`](super::Inductor) and [`Transformer`](super::Transformer).
//!
//! Limits: turns are straight over the skin depth, the field along the breadth has
//! no end effects and the core has no air gap near the winding. The fringing field
//! of a gap adds loss that needs a field solver.
mod foil;
mod lattice;
mod litz;

mod wire;

use crate::{
    Complex64, ElectricalImpedance, Frequency, Inductance, Length, conductor::ConductorError,
};
pub use foil::{FoilSpec, FoilWinding};
pub use litz::{LitzSpec, LitzWinding};

pub use wire::{WireLayers, WireWinding};

/// Invalid winding or a failure of its field solution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WindingError {
    /// A count is zero or a length is not finite and positive.
    Layout,
    /// Neighbouring conductors would touch or overlap.
    Overlap,
    /// A resistance or inductance is negative or not finite.
    Series,
    /// The iteration between the layers did not settle.
    Convergence,
    /// A conductor or its frequency is invalid.
    Conductor(ConductorError),
}
impl From<ConductorError> for WindingError {
    fn from(error: ConductorError) -> Self {
        Self::Conductor(error)
    }
}
impl core::fmt::Display for WindingError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Layout => "winding counts and lengths must be positive and finite",
            Self::Overlap => "winding pitch is too small for the conductor",
            Self::Series => "winding resistance and leakage must be finite and nonnegative",
            Self::Convergence => "winding field iteration did not converge",
            Self::Conductor(error) => return error.fmt(f),
        })
    }
}
impl std::error::Error for WindingError {}

/// A winding as a series impedance. Components take any implementation as a type
/// parameter, so each combination compiles to direct calls.
pub trait Winding {
    /// Resistance and leakage reactance at a finite nonnegative frequency under
    /// exp(+jωt). At DC the reactance is zero.
    fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, WindingError>;
}

/// Winding with a constant resistance and leakage inductance.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SeriesWinding {
    resistance: ElectricalImpedance,
    leakage: Inductance,
}
impl SeriesWinding {
    /// Both values must be finite and nonnegative.
    pub fn new(resistance: ElectricalImpedance, leakage: Inductance) -> Result<Self, WindingError> {
        let valid = |v: f64| v.is_finite() && v >= 0.;
        if !valid(resistance.into_base()) || !valid(leakage.into_base()) {
            return Err(WindingError::Series);
        }
        Ok(Self {
            resistance,
            leakage,
        })
    }
}
impl Winding for SeriesWinding {
    fn impedance(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, WindingError> {
        let hz = frequency.into_base();
        if !(hz.is_finite() && hz >= 0.) {
            return Err(ConductorError::Frequency.into());
        }
        let reactance = std::f64::consts::TAU * hz * self.leakage.into_base();
        finite(Complex64::new(self.resistance.into_base(), reactance))
    }
}

fn finite(z: Complex64) -> Result<ElectricalImpedance<Complex64>, WindingError> {
    if z.is_finite() {
        Ok(ElectricalImpedance::from_base(z))
    } else {
        Err(ConductorError::DynamicRange.into())
    }
}

/// Lengths in base units if all are finite and positive.
fn lengths<const N: usize>(values: [Length; N]) -> Result<[f64; N], WindingError> {
    let values = values.map(Length::into_base);
    if values.iter().all(|v| v.is_finite() && *v > 0.) {
        Ok(values)
    } else {
        Err(WindingError::Layout)
    }
}
