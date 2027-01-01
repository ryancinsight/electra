//! Coaxial line with skin effect in both conductors and dielectric loss.
use super::{CoaxSection, Line, TwoPort};
use crate::{
    Capacitance, ElectricConductance, ElectricalImpedance, Frequency, Inductance, Length,
    MagneticPermeability, Permittivity,
    conductor::{ImpedancePerLength, RoundWire, Tube},
    dielectric::DielectricLoss,
};
use aequitas::systems::si::{constants::VACUUM_PERMEABILITY, quantities::ElectricalConductivity};

/// Telegrapher coefficients of a uniform line at one frequency.
#[derive(Clone, Copy, Debug)]
pub struct LineCoefficients {
    /// Series resistance in Ω/m.
    pub resistance: ImpedancePerLength,
    /// Series inductance in H/m, with the field inside the conductors.
    pub inductance: MagneticPermeability,
    /// Shunt conductance in S/m.
    pub conductance: ElectricalConductivity,
    /// Shunt capacitance in F/m.
    pub capacitance: Permittivity,
}

impl LineCoefficients {
    /// Integrate the coefficients over a route.
    pub fn line(self, length: Length) -> Option<Line> {
        let metres = length.into_base();
        Line::new(
            ElectricalImpedance::from_base(self.resistance.into_base() * metres),
            Inductance::from_base(self.inductance.into_base() * metres),
            ElectricConductance::from_base(self.conductance.into_base() * metres),
            Capacitance::from_base(self.capacitance.into_base() * metres),
        )
    }
}

/// Coaxial line of a round wire in a solid tube with a nonmagnetic insulator.
///
/// The conductors carry their exact internal impedances, so resistance and
/// inductance follow the skin effect from DC to any frequency at which only the TEM
/// mode propagates. The insulator follows [`DielectricLoss`]. A braided or served
/// shield has a higher resistance than the tube.
///
/// ```
/// use electra_ac::{Dimensionless, Frequency, Length, Permittivity};
/// use electra_ac::{conductor::*, dielectric::DielectricLoss, interconnect::CoaxCable};
/// use aequitas::systems::si::quantities::ElectricalConductivity;
/// let mm = |v: f64| Length::from_base(v * 1e-3);
/// let copper = Metal::new(ElectricalConductivity::from_base(5.8e7))?;
/// let cable = CoaxCable::new(RoundWire::new(mm(0.455), copper)?,
///     Tube::new(mm(1.475), mm(0.1), copper)?, Permittivity::from_base(2.25 * 8.854e-12),
///     DielectricLoss::default()).unwrap();
/// let slow = cable.coefficients(Frequency::from_base(1e3)).unwrap();
/// let fast = cable.coefficients(Frequency::from_base(1e8)).unwrap();
/// assert!((slow.resistance.into_base() - 0.0446).abs() < 1e-3);
/// assert!((fast.resistance.into_base() - 1.21).abs() < 0.01);
/// assert!(slow.inductance.into_base() > 1.2 * fast.inductance.into_base());
/// # Ok::<(), ConductorError>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct CoaxCable {
    center: RoundWire,
    shield: Tube,
    /// Coefficients of the field between the conductors.
    external: CoaxSection,
    loss: DielectricLoss,
}

impl CoaxCable {
    /// Wire centred in the bore of the shield. `permittivity` holds at the reference
    /// frequency of `loss`. The wire must fit into the bore.
    pub fn new(
        center: RoundWire,
        shield: Tube,
        permittivity: Permittivity,
        loss: DielectricLoss,
    ) -> Option<Self> {
        let external = CoaxSection::new(
            center.radius(),
            shield.inner(),
            permittivity,
            VACUUM_PERMEABILITY,
        )?;
        Some(Self {
            center,
            shield,
            external,
            loss,
        })
    }

    /// Series and shunt coefficients at a positive frequency.
    pub fn coefficients(self, frequency: Frequency) -> Option<LineCoefficients> {
        let w = crate::angular::angular(frequency).into_base();
        if !(w.is_finite() && w > 0.) {
            return None;
        }
        let internal = (self.center.impedance(frequency).ok()?
            + self.shield.inner_impedance(frequency).ok()?)
        .into_base();
        let external = self.external.inductance_per_length.into_base();
        let factor = self.loss.factor(frequency).ok()?.into_base();
        let shunt = self.external.capacitance_per_length.into_base();
        let resistance = internal.re;
        let inductance = external + internal.im / w;
        let conductance = -factor.im * w * shunt;
        let capacitance = factor.re * shunt;
        if !(resistance.is_finite()
            && inductance.is_finite()
            && conductance.is_finite()
            && capacitance.is_finite())
        {
            return None;
        }
        Some(LineCoefficients {
            resistance: ImpedancePerLength::from_base(resistance),
            inductance: MagneticPermeability::from_base(inductance),
            conductance: ElectricalConductivity::from_base(conductance),
            capacitance: Permittivity::from_base(capacitance),
        })
    }

    /// Scattering coefficients of a route between equal real references.
    pub fn at(
        self,
        length: Length,
        frequency: Frequency,
        reference: ElectricalImpedance,
    ) -> Option<TwoPort> {
        self.coefficients(frequency)?
            .line(length)?
            .at(frequency, reference)
    }
}
