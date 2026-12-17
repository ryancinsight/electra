use electra_ac::noise::{SpectralRoot, VoltageAmplitudeSpectralDensity, VoltageNoisePsd};

/// One-sided voltage amplitude spectral density in V/√Hz.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoltageNoiseAsd(VoltageAmplitudeSpectralDensity);

impl VoltageNoiseAsd {
    /// Take the square root of a finite, nonnegative one-sided voltage PSD.
    pub fn from_psd(density: VoltageNoisePsd) -> Option<Self> {
        let value = density.into_base();
        if !(value.is_finite() && value >= 0.) {
            return None;
        }
        Some(Self(SpectralRoot::sqrt(density)))
    }

    /// The aequitas amplitude spectral density.
    #[must_use]
    pub const fn amplitude(self) -> VoltageAmplitudeSpectralDensity {
        self.0
    }

    /// Numeric amplitude spectral density in V/√Hz.
    pub fn volts_per_root_hertz(self) -> f64 {
        self.0.into_base()
    }
}
