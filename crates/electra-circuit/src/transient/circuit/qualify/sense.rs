//! What a current read across a closed transistor is worth when it changes fast.
use super::super::CircuitError;
use crate::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{Inductance, ModeError, Time},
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

    fn check_finite(&self) -> Result<(), CircuitError> {
        let vals = [
            self.offset.into_base(),
            self.scale.into_base(),
            self.wires.into_base(),
            self.delay.into_base(),
            self.jitter.into_base(),
        ];
        if vals.into_iter().all(|v| v.is_finite() && v >= 0.) {
            Ok(())
        } else {
            Err(CircuitError::Mode(ModeError::Interval))
        }
    }

    /// Exact worst-case readout current error `|I_hat - I_true|` under shunt resistance
    /// relative tolerance `spread >= 0`.
    ///
    /// Because the controller divides the measured sense voltage by nominal resistance `R_nom`,
    /// `offset` and `wires` (voltage errors divided by `R_nom`) remain unscaled, `scale` already
    /// accounts for `spread * |I|`, and the delayed-sampling current increments (`delay + jitter`)
    /// are scaled by `(1 + spread)` when `R_true = R_nom * (1 + spread)`.
    pub fn worst_case_readout(&self, spread: f64) -> Result<ElectricCurrent, CircuitError> {
        self.check_finite()?;
        if !(spread.is_finite() && spread >= 0.) {
            return Err(CircuitError::Mode(ModeError::Interval));
        }
        let total = self.scale
            + self.offset
            + self.wires
            + (self.delay + self.jitter) * Dimensionless::from_base(1. + spread);
        if total.into_base().is_finite() {
            Ok(total)
        } else {
            Err(CircuitError::Mode(ModeError::Interval))
        }
    }

    /// Exact worst-case overcurrent trip overshoot `I_actual_max - I_thresh` under shunt
    /// resistance relative tolerance `0 <= spread < 1`.
    ///
    /// When `R_true = R_nom * (1 - spread)` is at its lower bound, the comparator threshold is
    /// not reached until actual current exceeds `I_thresh` by `(scale + offset + wires) /
    /// (1 - spread)`. After comparator detection, inductor current continues ramping during
    /// `delay + jitter` independently of `R_shunt`.
    pub fn worst_case_trip(&self, spread: f64) -> Result<ElectricCurrent, CircuitError> {
        self.check_finite()?;
        if !(spread.is_finite() && (0. ..1.).contains(&spread)) {
            return Err(CircuitError::Mode(ModeError::Interval));
        }
        let inv = Dimensionless::from_base((1. - spread).recip());
        let total = (self.scale + self.offset + self.wires) * inv + self.delay + self.jitter;
        if total.into_base().is_finite() {
            Ok(total)
        } else {
            Err(CircuitError::Mode(ModeError::Interval))
        }
    }
}

impl CurrentSense {
    /// Construct and validate a [`CurrentSense`] path.
    ///
    /// Requires finite `resistance > 0`, `spread >= 0`, `inductance >= 0`, `offset >= 0`,
    /// `delay >= 0`, and `jitter >= 0`.
    pub fn new(
        resistance: ElectricalImpedance,
        spread: f64,
        inductance: Inductance,
        offset: ElectricPotential,
        delay: Time,
        jitter: Time,
    ) -> Result<Self, CircuitError> {
        let sense = Self {
            resistance,
            spread,
            inductance,
            offset,
            delay,
            jitter,
        };
        sense.validate()?;
        Ok(sense)
    }

    /// Validate all fields of this current-sense specification for finiteness and physical bounds.
    pub fn validate(&self) -> Result<(), CircuitError> {
        let r = self.resistance.into_base();
        let l = self.inductance.into_base();
        let off = self.offset.into_base();
        let d = self.delay.into_base();
        let j = self.jitter.into_base();
        let ok = r.is_finite()
            && r > 0.
            && self.spread.is_finite()
            && self.spread >= 0.
            && l.is_finite()
            && l >= 0.
            && off.is_finite()
            && off >= 0.
            && d.is_finite()
            && d >= 0.
            && j.is_finite()
            && j >= 0.;
        if ok {
            Ok(())
        } else {
            Err(CircuitError::Mode(ModeError::Interval))
        }
    }

    /// Checked version of [`Self::error`] validating `resistance > 0`, `coil > 0`,
    /// `spread >= 0`, non-negative sense parameters, and finiteness of all inputs and outputs.
    pub fn checked_error(
        &self,
        current: ElectricCurrent,
        across: ElectricPotential,
        coil: Inductance,
    ) -> Result<SenseError, CircuitError> {
        self.validate()?;
        let i = current.into_base();
        let v = across.into_base();
        let c = coil.into_base();
        if !(i.is_finite() && v.is_finite() && c.is_finite() && c > 0.) {
            return Err(CircuitError::Mode(ModeError::Interval));
        }
        let err = self.error(current, across, coil);
        err.check_finite()?;
        Ok(err)
    }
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
