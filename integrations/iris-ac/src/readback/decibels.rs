use electra_ac::{AmplitudeLevel, Decibel, Dimensionless, ElectricPotential, Neper};

fn amplitude_level<D>(value: electra_ac::Quantity<f64, D>) -> Option<AmplitudeLevel> {
    let amplitude = value.into_base();
    if !(amplitude.is_finite() && amplitude >= 0.) {
        return None;
    }
    if amplitude == 0. {
        // `from_ratio` rejects a zero amplitude. `log10(0)` is −∞, which is the
        // reading a logarithmic axis uses for a zero sample.
        return Some(AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
    }
    AmplitudeLevel::from_ratio(value, electra_ac::Quantity::from_base(1.))
}

fn decibels(level: AmplitudeLevel) -> f64 {
    // An amplitude ratio squared is the corresponding power ratio, so a
    // decibel reading of that power level is `20·log10` of the amplitude.
    level.square_law_power().in_unit::<Decibel>()
}

/// Voltage gain in decibels, relative to a unit amplitude ratio.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GainDb(AmplitudeLevel);

impl GainDb {
    /// Convert a nonnegative linear voltage gain.
    pub fn from_magnitude(gain: Dimensionless) -> Option<Self> {
        amplitude_level(gain).map(Self)
    }

    /// Numeric gain in dB.
    pub fn decibels(self) -> f64 {
        decibels(self.0)
    }
}

/// Absolute RMS voltage level in dBV, relative to one volt RMS.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoltageDbv(AmplitudeLevel);

impl VoltageDbv {
    /// Convert a nonnegative RMS voltage in SI base units.
    pub fn from_rms(voltage: ElectricPotential) -> Option<Self> {
        amplitude_level(voltage).map(Self)
    }

    /// Numeric level in dBV.
    pub fn decibels_relative_to_one_volt(self) -> f64 {
        decibels(self.0)
    }
}
