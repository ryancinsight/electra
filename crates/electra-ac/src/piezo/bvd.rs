//! Butterworth–Van Dyke electrical port with one or more motional modes.
use crate::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    PortImpedance,
    pdn::{BankError, SeriesCapacitor, parallel_impedance, series_admittance},
};
use std::f64::consts::TAU;

/// Series resistance, inductance and capacitance of one motional mode.
#[derive(Clone, Copy, Debug, Default)]
pub struct MotionalBranch {
    /// Mechanical and radiation loss.
    pub resistance: ElectricalImpedance,
    /// Modal mass in electrical units.
    pub inductance: Inductance,
    /// Modal compliance in electrical units.
    pub capacitance: Capacitance,
}

impl MotionalBranch {
    /// Branch from its compliance, series resonance and quality factor:
    /// `L = 1 / (w^2 C)` and `R = w L / Q`. All three must be positive and finite;
    /// a quality factor that is not returns [`BankError::Resistance`].
    pub fn resonant(
        capacitance: Capacitance,
        series: Frequency,
        quality: f64,
    ) -> Result<Self, BankError> {
        let (c, w) = (capacitance.into_base(), TAU * series.into_base());
        if !(c.is_finite() && c > 0.) {
            return Err(BankError::Capacitance);
        }
        if !(w.is_finite() && w > 0.) {
            return Err(BankError::Frequency);
        }
        let l = 1. / (w * w * c);
        let r = w * l / quality;
        if !(l.is_normal() && l > 0.) {
            return Err(BankError::Inductance);
        }
        if !(r.is_normal() && r > 0.) {
            return Err(BankError::Resistance);
        }
        let branch = Self {
            resistance: ElectricalImpedance::from_base(r),
            inductance: Inductance::from_base(l),
            capacitance,
        };
        branch.series()?;
        Ok(branch)
    }

    /// The same mode in a fluid, from its loaded resonance and quality factor.
    ///
    /// The compliance stays. The added mass scales the inductance with the
    /// square of the frequency ratio, `L' = L (f / f')^2`.
    pub fn immersed(self, series: Frequency, quality: f64) -> Result<Self, BankError> {
        Self::resonant(self.capacitance, series, quality)
    }

    fn series(self) -> Result<SeriesCapacitor, BankError> {
        if self.inductance.into_base() <= 0. {
            return Err(BankError::Inductance);
        }
        SeriesCapacitor::new(self.capacitance, self.resistance, self.inductance)
    }
}

/// `MODES` motional branches in parallel with one clamped capacitance.
///
/// The current of each branch is proportional to the velocity of its mode, so
/// [`Self::motional_admittance`] gives the modal motion per unit voltage.
#[derive(Clone, Copy, Debug)]
pub struct BvdLoad<const MODES: usize = 1> {
    clamped: Capacitance,
    modes: [MotionalBranch; MODES],
}

impl BvdLoad<1> {
    /// Element from a measured impedance sweep: the clamped capacitance, the series
    /// and parallel resonances of the lossless port and the motional resistance.
    /// `Cm = C0 ((fp / fs)^2 - 1)`, so `parallel` must exceed `series`.
    pub fn from_resonances(
        clamped: Capacitance,
        series: Frequency,
        parallel: Frequency,
        resistance: ElectricalImpedance,
    ) -> Result<Self, BankError> {
        let (fs, fp) = (series.into_base(), parallel.into_base());
        if !(fs > 0. && fp > fs && fp.is_finite()) {
            return Err(BankError::Frequency);
        }
        let c = clamped.into_base() * (fp - fs) * (fp + fs) / (fs * fs);
        let l = 1. / ((TAU * fs).powi(2) * c);
        Self::new(
            resistance,
            Inductance::from_base(l),
            Capacitance::from_base(c),
            clamped,
        )
    }

    /// Construct a single-mode load. Motional inductance and both capacitances must be positive.
    pub fn new(
        r: ElectricalImpedance,
        l: Inductance,
        c: Capacitance,
        clamped: Capacitance,
    ) -> Result<Self, BankError> {
        Self::with_modes(
            clamped,
            [MotionalBranch {
                resistance: r,
                inductance: l,
                capacitance: c,
            }],
        )
    }
}

impl<const MODES: usize> BvdLoad<MODES> {
    /// Construct a load with a shared clamped capacitance. Every inductance and
    /// capacitance must be positive and every resistance nonnegative.
    pub fn with_modes(
        clamped: Capacitance,
        modes: [MotionalBranch; MODES],
    ) -> Result<Self, BankError> {
        let load = Self { clamped, modes };
        load.clamped_branch()?;
        for mode in modes {
            mode.series()?;
        }
        Ok(load)
    }
    fn clamped_branch(&self) -> Result<SeriesCapacitor, BankError> {
        SeriesCapacitor::new(
            self.clamped,
            ElectricalImpedance::default(),
            Inductance::default(),
        )
    }
    /// Clamped capacitance between the electrodes.
    pub fn clamped(&self) -> Capacitance {
        self.clamped
    }
    /// Motional branches in construction order.
    pub fn modes(&self) -> &[MotionalBranch; MODES] {
        &self.modes
    }
    /// Electrical input impedance at the electrodes, including the open DC limit.
    pub fn at(&self, frequency: Frequency) -> Result<PortImpedance, BankError> {
        let modes = self.modes.iter().map(|mode| mode.series());
        parallel_impedance(modes.chain([self.clamped_branch()]), frequency)
    }
    /// Current of each motional branch per volt across the electrodes, zero at DC.
    /// A lossless branch driven at its series resonance returns
    /// [`BankError::DynamicRange`].
    pub fn motional_admittance(
        &self,
        frequency: Frequency,
    ) -> Result<[ElectricConductance<Complex64>; MODES], BankError> {
        let mut out = [ElectricConductance::from_base(Complex64::new(0., 0.)); MODES];
        for (value, mode) in out.iter_mut().zip(&self.modes) {
            *value = ElectricConductance::from_base(series_admittance(mode.series()?, frequency)?);
        }
        Ok(out)
    }
}
