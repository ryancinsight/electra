use super::{ComponentError, Magnetizing, angular, capacitance};
use crate::{
    Capacitance, Complex64, ElectricalImpedance, Frequency, Inductance, PortImpedance,
    magnetics::winding::Winding,
};

/// Inductor with a lossy winding and core and its self-capacitance.
///
/// The winding is in series with the magnetizing inductance, which the core loss
/// shunts. The winding capacitance lies across both and sets the self-resonance.
/// It is one lumped value, so the model ends below the second resonance of the
/// winding, where the wire is still short against a quarter wave.
///
/// ```
/// use electra_ac::{Capacitance, ElectricalImpedance, Frequency, Inductance};
/// use electra_ac::magnetics::{Inductor, winding::SeriesWinding};
/// let coil = Inductor::new(Inductance::from_base(10e-6),
///     SeriesWinding::new(ElectricalImpedance::from_base(0.5), Inductance::default())?,
///     Some(ElectricalImpedance::from_base(20e3)), Capacitance::from_base(8e-12))?;
/// let resonance = coil.self_resonance();
/// assert!((resonance.into_base() / 17.794e6 - 1.).abs() < 1e-4);
/// // There the currents of coil and capacitance cancel and the core loss is left.
/// let port = coil.at(resonance)?.magnitude().into_base();
/// assert!((port - 19.84e3).abs() < 10.);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Inductor<W> {
    core: Magnetizing,
    winding: W,
    capacitance: f64,
}

impl<W: Winding> Inductor<W> {
    /// Combine the inductance of the core, a winding, the parallel resistance of the
    /// core loss and the self-capacitance of the winding.
    pub fn new(
        inductance: Inductance,
        winding: W,
        core_loss: Option<ElectricalImpedance>,
        self_capacitance: Capacitance,
    ) -> Result<Self, ComponentError> {
        Ok(Self {
            core: Magnetizing::new(inductance, core_loss)?,
            winding,
            capacitance: capacitance(self_capacitance)?,
        })
    }

    /// Resonance of the magnetizing inductance with the self-capacitance, without loss
    /// or leakage. Infinite without capacitance.
    pub fn self_resonance(&self) -> Frequency {
        let product = self.core.inductance.sqrt() * self.capacitance.sqrt();
        Frequency::from_base((crate::angular::cycle() * product).recip())
    }

    /// Impedance at the terminals at a positive frequency.
    pub fn at(&self, frequency: Frequency) -> Result<PortImpedance, ComponentError> {
        let w = angular(frequency)?;
        let one = Complex64::from(1.);
        let coil = self.winding.impedance(frequency)?.into_base() + one / self.core.admittance(w);
        let denom = one + coil * Complex64::new(0., w * self.capacitance);
        if !coil.is_finite() || !denom.is_finite() {
            return Err(ComponentError::DynamicRange);
        }
        if denom == Complex64::default() {
            return Ok(PortImpedance::Open);
        }
        let port = coil / denom;
        if port.is_finite() {
            Ok(PortImpedance::Finite(ElectricalImpedance::from_base(port)))
        } else {
            Err(ComponentError::DynamicRange)
        }
    }
}
