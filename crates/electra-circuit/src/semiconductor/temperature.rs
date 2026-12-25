//! Change of a junction's saturation current with temperature.
use super::ThermodynamicTemperature;
use crate::{Dimensionless, ElectricPotential};
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};

/// Saturation current of a junction away from the temperature of its data sheet.
///
/// This is the law of SPICE for a gap that does not change with temperature:
/// `IS(T) = IS(T₀) · (T/T₀)^(XTI/n) · exp((T/T₀ − 1) · Eg/(n·kT/q))`.
/// The forward voltage of a silicon diode at constant current then falls with temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SaturationLaw {
    /// Temperature at which the saturation current is known. SPICE calls it TNOM.
    pub reference: ThermodynamicTemperature,
    /// Band gap energy over the elementary charge. SPICE calls it EG.
    pub gap: ElectricPotential,
    /// Power of the temperature. SPICE calls it XTI.
    pub exponent: Dimensionless,
}

impl SaturationLaw {
    /// Default values of SPICE: 300.15 K, 1.11 V and 3.
    #[must_use]
    pub fn silicon() -> Self {
        Self {
            reference: ThermodynamicTemperature::from_base(300.15),
            gap: ElectricPotential::from_base(1.11),
            exponent: Dimensionless::from_base(3.),
        }
    }

    /// Natural logarithm of the saturation current at `kelvin` over that at the reference.
    pub(super) fn growth(&self, kelvin: f64, emission: f64) -> Option<f64> {
        let reference = self.reference.into_base();
        let (gap, exponent) = (self.gap.into_base(), self.exponent.into_base());
        let positive = |v: f64| v.is_finite() && v > 0.;
        if !(positive(reference) && positive(kelvin) && positive(emission))
            || !(gap.is_finite() && gap >= 0. && exponent.is_finite())
        {
            return None;
        }
        // The difference is exact for temperatures within a factor of two.
        let rise = (kelvin - reference) / reference;
        let gap_kelvin = gap * ELEMENTARY_CHARGE.into_base() / BOLTZMANN_CONSTANT.into_base();
        let growth = (exponent * rise.ln_1p() + rise * (gap_kelvin / kelvin)) / emission;
        growth.is_finite().then_some(growth)
    }
}

/// Band gap of silicon in volt, as SPICE uses it for junction potentials.
pub(super) fn silicon_gap(kelvin: f64) -> f64 {
    1.16 - 7.02e-4 * kelvin * kelvin / (kelvin + 1108.)
}
