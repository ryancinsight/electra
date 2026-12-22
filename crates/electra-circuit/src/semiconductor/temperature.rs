//! Saturation-current temperature law shared by the ideal junctions.
use super::ThermodynamicTemperature;
use crate::{Dimensionless, ElectricCurrent};
use aequitas::systems::si::{
    constants::BOLTZMANN_CONSTANT, quantities::Energy, units::ElectronVolt,
};

/// SPICE saturation-current parameters. Temperatures are absolute, and EG
/// is an energy (use `Energy::from_unit::<ElectronVolt>(...)` for deck values).
#[derive(Clone, Copy, Debug)]
pub struct JunctionTemperatureLaw {
    /// TNOM at which the supplied saturation current was measured.
    pub nominal_temperature: ThermodynamicTemperature,
    /// EG, the nonnegative activation energy.
    pub activation_energy: Energy,
    /// XTI, the saturation-current temperature exponent.
    pub exponent: Dimensionless,
}

impl Default for JunctionTemperatureLaw {
    /// Silicon defaults with TNOM = 27 °C (300.15 K).
    fn default() -> Self {
        Self {
            nominal_temperature: ThermodynamicTemperature::from_base(300.15),
            activation_energy: Energy::from_unit::<ElectronVolt>(1.11),
            exponent: Dimensionless::from_base(3.),
        }
    }
}

impl JunctionTemperatureLaw {
    /// Prepare IS once for the requested operating point. With r = T/TNOM,
    /// ln(IS/ISnom) = [XTI ln(r) + EG/(k T) (r - 1)] / N.
    pub(super) fn saturation_at(
        self,
        nominal: ElectricCurrent,
        emission: Dimensionless,
        temperature: ThermodynamicTemperature,
    ) -> Option<ElectricCurrent> {
        let t = temperature.into_base();
        let t0 = self.nominal_temperature.into_base();
        let eg = self.activation_energy.into_base();
        let xti = self.exponent.into_base();
        let n = emission.into_base();
        let i0 = nominal.into_base();
        if ![t, t0, n, i0].iter().all(|x| x.is_finite() && *x > 0.)
            || !eg.is_finite()
            || eg < 0.
            || !xti.is_finite()
        {
            return None;
        }
        if t == t0 || (eg == 0. && xti == 0.) {
            return Some(nominal);
        }
        // Retain close temperature differences and avoid exponentiating a
        // potentially overflowing ratio before applying the nominal current.
        let delta = (t - t0) / t0;
        let log_ratio = if delta.abs() < 0.5 {
            delta.ln_1p()
        } else {
            t.ln() - t0.ln()
        };
        let activation = (eg / BOLTZMANN_CONSTANT.into_base()) * (delta / t);
        let log_scale = (xti * log_ratio + activation) / n;
        let current = (i0.ln() + log_scale).exp();
        (current.is_finite() && current > 0.).then(|| ElectricCurrent::from_base(current))
    }
}
