//! Resistance of copper against temperature.
use crate::rail::Resistivity;
use electra_ac::{ReciprocalTemperature, ThermodynamicTemperature};

/// Linear resistance law of a conductor whose dimensions are taken at a reference temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Material {
    resistivity: Resistivity,
    coefficient: ReciprocalTemperature,
    reference: ThermodynamicTemperature,
}

impl Material {
    /// Annealed copper of 100 % conductivity: 0.017241 Ω mm²/m and 0.00393 /°C at 20 °C.
    ///
    /// The coefficient is the one for constant mass, which includes thermal expansion. It
    /// therefore applies to the resistance of a track with its dimensions at 20 °C.
    /// [NBS Handbook 100, §1.1](https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook100.pdf)
    pub const ANNEALED_COPPER: Self = Self {
        resistivity: Resistivity::from_base(1.7241e-8),
        coefficient: ReciprocalTemperature::from_base(0.003_93),
        reference: ThermodynamicTemperature::from_base(293.15),
    };

    /// Describe another conductor. Resistivity and temperature must be positive, and the
    /// coefficient must not be negative.
    pub fn new(
        resistivity: Resistivity,
        coefficient: ReciprocalTemperature,
        reference: ThermodynamicTemperature,
    ) -> Option<Self> {
        let [rho, alpha, at] = [
            resistivity.into_base(),
            coefficient.into_base(),
            reference.into_base(),
        ];
        ([rho, alpha, at].iter().all(|v| v.is_finite()) && rho > 0. && alpha >= 0. && at > 0.)
            .then_some(Self {
                resistivity,
                coefficient,
                reference,
            })
    }

    /// Resistivity and temperature coefficient referred to another temperature.
    ///
    /// Use both when an analysis starts from an ambient other than the reference of the
    /// data. Returns `None` where the linear law gives no positive resistivity.
    pub fn at(
        self,
        temperature: ThermodynamicTemperature,
    ) -> Option<(Resistivity, ReciprocalTemperature)> {
        let alpha = self.coefficient.into_base();
        let ratio = 1. + alpha * (temperature.into_base() - self.reference.into_base());
        (ratio.is_finite() && ratio > 0.).then(|| {
            (
                Resistivity::from_base(self.resistivity.into_base() * ratio),
                ReciprocalTemperature::from_base(alpha / ratio),
            )
        })
    }
}
