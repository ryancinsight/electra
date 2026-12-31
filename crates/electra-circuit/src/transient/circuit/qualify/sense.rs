//! What a current read across a closed transistor is worth when it changes fast.
use crate::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{Inductance, Time},
};

/// A reading of the voltage across a resistance in series with a coil: the transistor itself or
/// a shunt, with the wires inside the sensed loop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurrentSense {
    /// Resistance that carries the current.
    pub resistance: ElectricalImpedance,
    /// Largest relative error of the known resistance: part to part and temperature.
    pub spread: f64,
    /// Inductance inside the sensed loop.
    pub inductance: Inductance,
    /// Largest offset of the comparator or amplifier.
    pub offset: ElectricPotential,
    /// Largest unknown part of the delay between the wanted and the real instant.
    pub delay: Time,
    /// Largest random deviation of that instant from period to period.
    pub jitter: Time,
}

/// Errors of one reading, as currents. All but `jitter` stay the same from period to period, so
/// no averaging removes them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SenseError {
    /// From the offset.
    pub offset: ElectricCurrent,
    /// From the error of the resistance.
    pub scale: ElectricCurrent,
    /// From the voltage that the change of the current makes across the wires.
    pub wires: ElectricCurrent,
    /// From the unknown delay.
    pub delay: ElectricCurrent,
    /// From the random deviation of the instant.
    pub jitter: ElectricCurrent,
}

impl SenseError {
    /// Sum of the errors that stay, all taken in one direction, to first order: the spread of the
    /// resistance also scales the other terms.
    #[must_use]
    pub fn constant(&self) -> ElectricCurrent {
        self.offset + self.scale + self.wires + self.delay
    }
}

impl CurrentSense {
    /// Errors at an instant with the current `current`, while `across` drives `coil`.
    ///
    /// ```
    /// use electra_circuit::{ElectricCurrent, ElectricPotential, ElectricalImpedance};
    /// use electra_circuit::transient::{Inductance, Time};
    /// use electra_circuit::transient::circuit::qualify::CurrentSense;
    /// let sense = CurrentSense {
    ///     resistance: ElectricalImpedance::from_base(0.1), spread: 0.2,
    ///     inductance: Inductance::from_base(0.1e-9), offset: ElectricPotential::from_base(2e-3),
    ///     delay: Time::from_base(0.5e-9), jitter: Time::from_base(0.1e-9),
    /// };
    /// // 20 V across 500 nH is 40 mA/ns: 0.1 nH in the loop reads as 40 mA.
    /// let e = sense.error(ElectricCurrent::from_base(0.1), ElectricPotential::from_base(20.),
    ///     Inductance::from_base(500e-9));
    /// let near = |a: ElectricCurrent, b: f64| (a.into_base() - b).abs() < 1e-12;
    /// assert!(near(e.wires, 0.04) && near(e.offset, 0.02) && near(e.scale, 0.02));
    /// assert!(near(e.delay, 0.02) && near(e.jitter, 0.004) && near(e.constant(), 0.1));
    /// ```
    #[must_use]
    pub fn error(
        &self,
        current: ElectricCurrent,
        across: ElectricPotential,
        coil: Inductance,
    ) -> SenseError {
        let amp = |v: f64| ElectricCurrent::from_base(v.abs());
        let ohm = self.resistance.into_base();
        let slope = across.into_base() / coil.into_base();
        SenseError {
            offset: amp(self.offset.into_base() / ohm),
            scale: amp(self.spread * current.into_base()),
            wires: amp(self.inductance.into_base() * slope / ohm),
            delay: amp(self.delay.into_base() * slope),
            jitter: amp(self.jitter.into_base() * slope),
        }
    }

    /// The same path after each channel has read zero at an instant without current: the offset
    /// is gone down to `rest`, the change of the offset between two such instants.
    #[must_use]
    pub fn zeroed(self, rest: ElectricPotential) -> Self {
        Self {
            offset: rest,
            ..self
        }
    }
}
