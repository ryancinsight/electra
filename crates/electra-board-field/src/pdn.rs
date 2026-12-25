//! Board-geometry parasitics for capacitor-bank comparisons.
use electra_ac::{
    Capacitance, Complex64, ElectricalImpedance, Frequency, Inductance, Length,
    conductor::{ConductorError, ImpedancePerLength, Metal, RoundWire, Tube},
    pdn::{BankError, SeriesCapacitor},
};

use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
use std::f64::consts::{PI, TAU};

/// Invalid geometry, component input, or unrepresentable impedance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PdnError {
    /// Every geometric length must be finite and positive, and the plating must fit in the
    /// drilled hole.
    Geometry,
    /// A power/return pair requires a center pitch larger than its drill diameter.
    ViaClearance,
    /// Capacitance must be positive while component ESR and ESL must be nonnegative.
    Component,
    /// A feed impedance exceeds the numeric range.
    DynamicRange,
}

impl std::fmt::Display for PdnError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Geometry => "via dimensions are out of range",
            Self::ViaClearance => "via-pair pitch must exceed drill diameter",
            Self::Component => "capacitor values must be finite and passive",
            Self::DynamicRange => "board impedance calculation exceeded the numeric range",
        })
    }
}

impl std::error::Error for PdnError {}

impl From<ConductorError> for PdnError {
    fn from(error: ConductorError) -> Self {
        match error {
            ConductorError::Metal | ConductorError::Radius => Self::Geometry,
            ConductorError::Frequency | ConductorError::DynamicRange => Self::DynamicRange,
        }
    }
}

/// Plating of one via. A hole that the plating fills carries its current like a wire.
#[derive(Clone, Copy, Debug)]
enum Barrel {
    Tube(Tube),
    Wire(RoundWire),
}

impl Barrel {
    fn impedance(
        self,
        frequency: Frequency,
    ) -> Result<ImpedancePerLength<Complex64>, ConductorError> {
        match self {
            Self::Tube(tube) => tube.outer_impedance(frequency),
            Self::Wire(wire) => wire.impedance(frequency),
        }
    }
}

/// One plated power via and one plated return via through a homogeneous board.
#[derive(Clone, Copy, Debug)]
pub struct ViaPair {
    length: Length,
    barrel: Barrel,
    /// Resistance of uniform current in both barrels.
    resistance: ElectricalImpedance,
    /// Inductance of the field outside the copper.
    inductance: Inductance,
}

impl ViaPair {
    /// Prepare the barrels and the quasi-static inductance of the loop between them.
    ///
    /// The plating covers the wall of the drilled hole, so the drill diameter is the outer
    /// diameter of the barrel.
    pub fn new(
        length: Length,
        drill_diameter: Length,
        plating_thickness: Length,
        center_pitch: Length,
        metal: Metal,
    ) -> Result<Self, PdnError> {
        let [height, drill, plating, pitch] = [
            length.into_base(),
            drill_diameter.into_base(),
            plating_thickness.into_base(),
            center_pitch.into_base(),
        ];
        if ![height, drill, plating, pitch]
            .into_iter()
            .all(|value| value.is_finite() && value > 0.0)
        {
            return Err(PdnError::Geometry);
        }
        if 2.0 * plating > drill {
            return Err(PdnError::Geometry);
        }
        if pitch <= drill {
            return Err(PdnError::ViaClearance);
        }
        let bore = 0.5 * drill - plating;
        let barrel = if bore > 0.0 {
            Barrel::Tube(Tube::new(
                Length::from_base(bore),
                plating_thickness,
                metal,
            )?)
        } else {
            Barrel::Wire(RoundWire::new(Length::from_base(0.5 * drill), metal)?)
        };
        let direct = barrel.impedance(Frequency::default())?.into_base().re;
        let resistance = 2.0 * height * direct;
        let inductance = VACUUM_PERMEABILITY.into_base() * height / PI * (pitch / drill).acosh();
        // Reject finite inputs whose derived parasitic was erased by underflow.
        if ![resistance, inductance]
            .into_iter()
            .all(|value| value.is_finite() && value > 0.0)
        {
            return Err(PdnError::DynamicRange);
        }
        Ok(Self {
            length,
            barrel,
            resistance: ElectricalImpedance::from_base(resistance),
            inductance: Inductance::from_base(inductance),
        })
    }

    /// Series impedance of the feed pair under the exp(+jωt) convention.
    ///
    /// It includes the skin effect and the field inside the plating. The current is taken as
    /// uniform around each barrel, so the higher loss on the sides that face each other is
    /// left out.
    pub fn impedance(
        self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, PdnError> {
        let hertz = frequency.into_base();
        if !hertz.is_finite() || hertz <= 0.0 {
            return Err(PdnError::DynamicRange);
        }
        let reactance = TAU * hertz * self.inductance.into_base();
        if !reactance.is_finite() || reactance <= 0.0 {
            return Err(PdnError::DynamicRange);
        }
        let copper =
            self.barrel.impedance(frequency)?.into_base() * (2.0 * self.length.into_base());
        Ok(ElectricalImpedance::from_base(Complex64::new(
            copper.re,
            copper.im + reactance,
        )))
    }
}

/// Add one dedicated power/return via pair to a capacitor's ESR and ESL.
///
/// Both are constant in [`SeriesCapacitor`], so the via pair adds the resistance of uniform
/// current and the inductance of the field outside its copper.
pub fn placed_capacitor(
    capacitance: Capacitance,
    component_esr: ElectricalImpedance,
    component_esl: Inductance,
    connection: ViaPair,
) -> Result<SeriesCapacitor, PdnError> {
    SeriesCapacitor::new(capacitance, component_esr, component_esl)
        .map_err(|_| PdnError::Component)?;
    let resistance = component_esr.into_base() + connection.resistance.into_base();
    let inductance = component_esl.into_base() + connection.inductance.into_base();
    if !resistance.is_finite()
        || !inductance.is_finite()
        || resistance == component_esr.into_base()
        || inductance == component_esl.into_base()
    {
        return Err(PdnError::DynamicRange);
    }
    SeriesCapacitor::new(
        capacitance,
        ElectricalImpedance::from_base(resistance),
        Inductance::from_base(inductance),
    )
    .map_err(|error| match error {
        BankError::DynamicRange | BankError::Frequency => PdnError::DynamicRange,
        BankError::Capacitance | BankError::Resistance | BankError::Inductance => {
            PdnError::Component
        }
    })
}
