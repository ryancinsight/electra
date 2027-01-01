//! Two-terminal capacitors with series resistance, inductance and dielectric loss.
use super::BankError;
use crate::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    dielectric::DielectricLoss,
};

/// A branch that a [`CapacitorBank`](super::CapacitorBank) connects in parallel.
/// The bank is compiled once per branch type.
pub trait CapacitorBranch: Copy {
    /// Series impedance at a strictly positive frequency under exp(+jωt).
    fn impedance(self, frequency: Frequency) -> Result<ElectricalImpedance<Complex64>, BankError>;
}

/// A passive series RLC branch with capacitance in F, ESR in Ω and ESL in H.
#[derive(Clone, Copy, Debug)]
pub struct SeriesCapacitor {
    capacitance: Capacitance,
    esr: ElectricalImpedance,
    esl: Inductance,
}

impl SeriesCapacitor {
    /// Construct a branch with positive capacitance and nonnegative ESR and ESL.
    ///
    /// ```compile_fail
    /// use electra_ac::{pdn::SeriesCapacitor, Capacitance, ElectricalImpedance, Inductance};
    /// let c = Capacitance::from_base(100e-9);
    /// let r = ElectricalImpedance::from_base(0.05);
    /// let l = Inductance::from_base(0.5e-9);
    /// let _ = SeriesCapacitor::new(l, r, c);
    /// ```
    pub fn new(
        capacitance: Capacitance,
        esr: ElectricalImpedance,
        esl: Inductance,
    ) -> Result<Self, BankError> {
        if !capacitance.as_base().is_finite() || capacitance.into_base() <= 0.0 {
            return Err(BankError::Capacitance);
        }
        if !esr.as_base().is_finite() || esr.into_base() < 0.0 {
            return Err(BankError::Resistance);
        }
        if !esl.as_base().is_finite() || esl.into_base() < 0.0 {
            return Err(BankError::Inductance);
        }
        Ok(Self {
            capacitance,
            esr,
            esl,
        })
    }
}

impl CapacitorBranch for SeriesCapacitor {
    #[inline]
    fn impedance(self, frequency: Frequency) -> Result<ElectricalImpedance<Complex64>, BankError> {
        let tau = crate::angular::cycle();
        let inductive: ElectricalImpedance = (frequency * self.esl) * tau;
        let susceptance: ElectricConductance = (frequency * self.capacitance) * tau;
        let capacitive = susceptance.into_base().recip();
        let reactance = inductive.into_base() - capacitive;
        if !reactance.is_finite()
            || capacitive == 0.0
            || (self.esl.into_base() != 0.0 && inductive.into_base() == 0.0)
        {
            return Err(BankError::DynamicRange);
        }
        Ok(ElectricalImpedance::from_base(Complex64::new(
            self.esr.into_base(),
            reactance,
        )))
    }
}

/// A [`SeriesCapacitor`] whose dielectric has a loss tangent.
///
/// The impedance is `ESR + j w ESL + 1 / (j w C k(w))`, with the relative
/// permittivity `k` of the dielectric. The effective series resistance therefore
/// falls as `tan(delta) / (w C)` until the constant ESR of the electrodes and leads
/// takes over. The capacitance is that at the reference frequency of the loss.
///
/// ```
/// use electra_ac::{Capacitance, Dimensionless, ElectricalImpedance, Frequency, Inductance};
/// use electra_ac::{dielectric::DielectricLoss, pdn::*};
/// let hz = Frequency::from_base;
/// // 100 nF X7R part: 1.5 % at 1 kHz, 10 mohm electrodes, 0.5 nH.
/// let loss = DielectricLoss::new(Dimensionless::from_base(0.015), hz(1e3), [hz(1.), hz(1e10)])?;
/// let part = DissipativeCapacitor::new(SeriesCapacitor::new(Capacitance::from_base(100e-9),
///     ElectricalImpedance::from_base(0.01), Inductance::from_base(0.5e-9))?, loss);
/// let esr = |f| part.impedance(hz(f)).map(|z| z.into_base().re);
/// assert!((esr(1e3)? - 23.87).abs() < 0.01);
/// assert!((esr(1e8)? - 0.0103).abs() < 1e-4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct DissipativeCapacitor {
    series: SeriesCapacitor,
    loss: DielectricLoss,
}

impl DissipativeCapacitor {
    /// Add dielectric loss to a capacitor with constant ESR and ESL.
    pub fn new(series: SeriesCapacitor, loss: DielectricLoss) -> Self {
        Self { series, loss }
    }
}

impl CapacitorBranch for DissipativeCapacitor {
    #[inline]
    fn impedance(self, frequency: Frequency) -> Result<ElectricalImpedance<Complex64>, BankError> {
        let factor = self
            .loss
            .factor(frequency)
            .map_err(|_| BankError::Frequency)?
            .into_base();
        let lossless = self.series.impedance(frequency)?;
        // 1/(jwC) (1/k - 1), so that the reactance keeps the digits of ESL and C.
        let susceptance: ElectricConductance =
            (frequency * self.series.capacitance) * crate::angular::cycle();
        let excess = (Complex64::from(1.) - factor) / factor / susceptance.into_base();
        let total = lossless.into_base() + Complex64::new(excess.im, -excess.re);
        if !(total.re.is_finite() && total.im.is_finite()) {
            return Err(BankError::DynamicRange);
        }
        Ok(ElectricalImpedance::from_base(total))
    }
}
