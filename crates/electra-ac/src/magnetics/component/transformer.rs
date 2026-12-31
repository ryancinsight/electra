use super::{ComponentError, Magnetizing, angular, capacitance};
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency,
    Inductance, PortImpedance,
    magnetics::{TransformerPoint, winding::Winding},
};

/// Capacitances of a two-winding transformer.
#[derive(Clone, Copy, Debug, Default)]
pub struct WindingCapacitance {
    /// Across the primary terminals.
    pub primary: Capacitance,
    /// Across the secondary terminals.
    pub secondary: Capacitance,
    /// Between the driven primary terminal and the secondary output terminal.
    pub between: Capacitance,
}

/// Core and capacitances of a [`Transformer`].
#[derive(Clone, Copy, Debug)]
pub struct TransformerSpec {
    /// Signed ratio of secondary to primary turns.
    pub ratio: Dimensionless,
    /// Magnetizing inductance seen from the primary.
    pub magnetizing: Inductance,
    /// Core loss as a resistance across the primary, `None` for a lossless core.
    pub core_loss: Option<ElectricalImpedance>,
    /// Winding capacitances.
    pub capacitance: WindingCapacitance,
}

/// Two-winding transformer with winding loss, leakage, core loss and capacitance.
///
/// Each winding is a series impedance in front of an ideal transformer, with the
/// magnetizing inductance and the core loss across the primary side of it. Primary
/// and secondary share their return terminal. The capacitances are lumped at the
/// terminals, which holds up to the first resonance with the leakage inductance.
///
/// ```
/// use electra_ac::{Dimensionless, ElectricConductance, ElectricalImpedance, Frequency, Inductance};
/// use electra_ac::magnetics::{Transformer, TransformerSpec, WindingCapacitance, winding::SeriesWinding};
/// let winding = |r, l| SeriesWinding::new(ElectricalImpedance::from_base(r), Inductance::from_base(l));
/// let step_up = Transformer::new(winding(0.1, 50e-9)?, winding(10., 5e-6)?, TransformerSpec {
///     ratio: Dimensionless::from_base(10.), magnetizing: Inductance::from_base(20e-6),
///     core_loss: None, capacitance: WindingCapacitance::default() })?;
/// let load = ElectricConductance::from_base(1e-3.into());
/// let gain = step_up.at(Frequency::from_base(1e6), load)?.gain.into_base();
/// assert!((gain.re - 9.7435).abs() < 1e-4 && (gain.im + 0.5918).abs() < 1e-4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Transformer<P, S> {
    primary: P,
    secondary: S,
    ratio: f64,
    core: Magnetizing,
    /// Primary, secondary and mutual capacitance.
    capacitance: [f64; 3],
}

impl<P: Winding, S: Winding> Transformer<P, S> {
    /// Combine two windings with a core.
    pub fn new(primary: P, secondary: S, spec: TransformerSpec) -> Result<Self, ComponentError> {
        let ratio = spec.ratio.into_base();
        if !ratio.is_finite() || ratio == 0. {
            return Err(ComponentError::TurnsRatio);
        }
        Ok(Self {
            primary,
            secondary,
            ratio,
            core: Magnetizing::new(spec.magnetizing, spec.core_loss)?,
            capacitance: [
                capacitance(spec.capacitance.primary)?,
                capacitance(spec.capacitance.secondary)?,
                capacitance(spec.capacitance.between)?,
            ],
        })
    }

    /// Voltage gain and input impedance at a positive frequency with a load admittance
    /// across the secondary. Zero admittance is an open secondary.
    pub fn at(
        &self,
        frequency: Frequency,
        load: ElectricConductance<Complex64>,
    ) -> Result<TransformerPoint, ComponentError> {
        let load = load.into_base();
        if !load.is_finite() || load.re < 0. {
            return Err(ComponentError::Load);
        }
        let w = angular(frequency)?;
        let [cp, cs, between] = self.capacitance.map(|c| Complex64::new(0., w * c));
        let zp = self.primary.impedance(frequency)?.into_base();
        let zs = self.secondary.impedance(frequency)?.into_base();
        let core = self.core.admittance(w);
        let one = Complex64::from(1.);
        // Unknowns for one volt at the input: core voltage e and secondary current i,
        // which enters the winding at its terminal. Eliminating `1 / (1 + zs * shunt)`
        // avoids the removable singularity at secondary resonance. The input current is
        // the sum of the physical branch currents, so a high magnetizing impedance keeps
        // its digits.
        let n = self.ratio;
        let n2 = n * n;
        let shunt = load + cs + between;
        let d = one + zs * shunt;
        let zp_core = one + zp * core;
        let denom = d * zp_core + zp * shunt * n2;
        let e = (d + zp * between * n) / denom;
        let i = (between * zp_core - shunt * n) / denom;
        let output = (Complex64::from(n) + between * (zs * zp_core + zp * n2)) / denom;
        let input = e * core - i * n + cp + between * (one - output);
        if !output.is_finite() || !input.is_finite() {
            return Err(ComponentError::DynamicRange);
        }
        let input_impedance = if input == Complex64::default() {
            PortImpedance::Open
        } else {
            let port = one / input;
            if !port.is_finite() {
                return Err(ComponentError::DynamicRange);
            }
            PortImpedance::Finite(ElectricalImpedance::from_base(port))
        };
        Ok(TransformerPoint {
            gain: Dimensionless::from_base(output),
            input_impedance,
        })
    }
}
