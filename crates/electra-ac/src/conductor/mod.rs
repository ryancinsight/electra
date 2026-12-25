//! Skin and proximity effect of round wires and tubular conductors.
//!
//! Both effects follow from the diffusion of the axial electric field `E` into a
//! straight conductor, `E'' + E'/r = (1 + j)^2 E / delta^2`, with the skin depth
//! `delta = 1 / sqrt(pi f mu sigma)`. The solutions here are exact for a circular
//! cross section and keep double precision from DC to a skin depth far below
//! the radius.
//!
//! - [`RoundWire::impedance`] and [`Tube`] cover the current of the conductor itself.
//! - [`RoundWire::transverse`] covers a uniform field from other conductors.
//!   The two losses add without a cross term (J. A. Ferreira, *IEEE Trans. Power
//!   Electron.* 9, 127, 1994).
//!
//! Limits: the conductor is straight and long, its material linear and
//! homogeneous, and its surface smooth. Displacement current in the metal is
//! neglected. A conductor so close that its field varies over the wire needs a
//! field solver. Conductivity is a value at the operating temperature.
//!
//! Reference: S. Ramo, J. R. Whinnery, T. Van Duzer, *Fields and Waves in
//! Communication Electronics* (1994), section 4.5.
pub(crate) mod diffusion;
mod tube;
mod wire;

use crate::{
    Frequency, Length, MagneticPermeability, ReciprocalTemperature, ThermodynamicTemperature,
};
use aequitas::systems::si::{
    constants::VACUUM_PERMEABILITY,
    quantities::{ElectricalConductivity, ElectricalImpedance},
};
use core::ops::{Div, Mul};
pub use tube::Tube;
pub use wire::RoundWire;
pub(crate) use wire::response;

/// Series impedance per unit length of a conductor, in Ω/m.
pub type ImpedancePerLength<T = f64> = <ElectricalImpedance<T> as Div<Length<T>>>::Output;
/// Specific resistance of a material, in Ω·m.
pub type Resistivity<T = f64> = <ElectricalImpedance<T> as Mul<Length<T>>>::Output;
/// Impedance per unit length and squared field per ampere, in Ω·m.
pub type TransverseImpedance<T = f64> = <ElectricalImpedance<T> as Mul<Length<T>>>::Output;

/// Invalid conductor, frequency or unrepresentable result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConductorError {
    /// Conductivity and permeability must be finite and positive.
    Metal,
    /// Radii must be finite, positive and in ascending order.
    Radius,
    /// Frequency must be finite and nonnegative.
    Frequency,
    /// A result exceeds the numeric range.
    DynamicRange,
}
impl core::fmt::Display for ConductorError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Metal => "conductivity and permeability must be finite and positive",
            Self::Radius => "conductor radii must be finite, positive and ascending",
            Self::Frequency => "frequency must be finite and nonnegative",
            Self::DynamicRange => "conductor calculation exceeded the numeric range",
        })
    }
}
impl std::error::Error for ConductorError {}

/// Resistivity of annealed copper of 100 % conductivity at [`ANNEALED_COPPER_REFERENCE`],
/// [NBS Handbook 100, section 1.1](https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook100.pdf)
pub const ANNEALED_COPPER_RESISTIVITY: Resistivity = Resistivity::from_base(1.7241e-8);
/// Relative rise of the resistance of annealed copper per kelvin, referred to
/// [`ANNEALED_COPPER_REFERENCE`]. It is the coefficient for constant mass, which includes
/// the thermal expansion.
pub const ANNEALED_COPPER_COEFFICIENT: ReciprocalTemperature =
    ReciprocalTemperature::from_base(0.003_93);
/// Reference temperature of the copper data, 20 °C.
pub const ANNEALED_COPPER_REFERENCE: ThermodynamicTemperature =
    ThermodynamicTemperature::from_base(293.15);

/// Linear, homogeneous conductor material.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metal {
    conductivity: ElectricalConductivity,
    permeability: MagneticPermeability,
}
impl Metal {
    /// Conductor with the permeability of vacuum, such as copper or silver.
    pub fn new(conductivity: ElectricalConductivity) -> Result<Self, ConductorError> {
        Self::magnetic(conductivity, VACUUM_PERMEABILITY)
    }

    /// Nonmagnetic conductor from its resistivity.
    pub fn from_resistivity(resistivity: Resistivity) -> Result<Self, ConductorError> {
        Self::new(ElectricalConductivity::from_base(
            resistivity.into_base().recip(),
        ))
    }

    /// Annealed copper of 100 % conductivity at a temperature, by the linear law of
    /// [`ANNEALED_COPPER_RESISTIVITY`] and [`ANNEALED_COPPER_COEFFICIENT`].
    ///
    /// The handbook takes the law as linear up to 200 °C and probably from -100 °C to
    /// 300 °C. It gives the resistance of a conductor whose dimensions are taken at 20 °C.
    ///
    /// ```
    /// use electra_ac::{ThermodynamicTemperature, conductor::Metal};
    /// let at = |kelvin| Metal::annealed_copper(ThermodynamicTemperature::from_base(kelvin));
    /// let cold = at(293.15)?.conductivity().into_base();
    /// let hot = at(373.15)?.conductivity().into_base();
    /// assert!((cold / 58.0e6 - 1.).abs() < 1e-4);
    /// assert!((cold / hot - 1.3144).abs() < 1e-12);
    /// # Ok::<(), electra_ac::conductor::ConductorError>(())
    /// ```
    pub fn annealed_copper(temperature: ThermodynamicTemperature) -> Result<Self, ConductorError> {
        let rise = temperature.into_base() - ANNEALED_COPPER_REFERENCE.into_base();
        let ratio = 1. + ANNEALED_COPPER_COEFFICIENT.into_base() * rise;
        Self::from_resistivity(ANNEALED_COPPER_RESISTIVITY * ratio)
    }

    /// Conductor with a constant permeability.
    pub fn magnetic(
        conductivity: ElectricalConductivity,
        permeability: MagneticPermeability,
    ) -> Result<Self, ConductorError> {
        let (sigma, mu) = (conductivity.into_base(), permeability.into_base());
        if !(sigma.is_finite() && sigma > 0. && mu.is_finite() && mu > 0.) {
            return Err(ConductorError::Metal);
        }
        Ok(Self {
            conductivity,
            permeability,
        })
    }

    /// Conductivity in S/m.
    pub fn conductivity(self) -> ElectricalConductivity {
        self.conductivity
    }

    /// Permeability in H/m.
    pub fn permeability(self) -> MagneticPermeability {
        self.permeability
    }

    /// Depth at which a plane field has decayed to 1/e. Infinite at DC.
    pub fn skin_depth(self, frequency: Frequency) -> Result<Length, ConductorError> {
        let hz = frequency.into_base();
        if !(hz.is_finite() && hz >= 0.) {
            return Err(ConductorError::Frequency);
        }
        let product = core::f64::consts::PI
            * hz
            * (self.permeability.into_base() * self.conductivity.into_base());
        Ok(Length::from_base(product.sqrt().recip()))
    }
}
