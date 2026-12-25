//! Physical values at the deck boundary. Formal dimensions survive through binding.
use super::number::magnitude;
use crate::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance,
};
use aequitas::systems::si::quantities::Time;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Unit {
    Gain,
    Siemens,
    Ohm,
    Volt,
    Ampere,
    Second,
    Farad,
    Henry,
}

impl Unit {
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Gain => "x",
            Self::Siemens => "S",
            Self::Ohm => "Ohm",
            Self::Volt => "V",
            Self::Ampere => "A",
            Self::Second => "s",
            Self::Farad => "F",
            Self::Henry => "H",
        }
    }
    pub fn device(name: &str) -> Result<Self, String> {
        match name.as_bytes().first().map(u8::to_ascii_uppercase) {
            Some(b'R' | b'H') => Ok(Self::Ohm),
            Some(b'E' | b'F') => Ok(Self::Gain),
            Some(b'G') => Ok(Self::Siemens),
            Some(b'V') => Ok(Self::Volt),
            Some(b'I') => Ok(Self::Ampere),
            Some(b'C') => Ok(Self::Farad),
            Some(b'L') => Ok(Self::Henry),
            _ => Err(format!("unsupported element {name}")),
        }
    }
    /// Read a magnitude that this unit or no unit follows.
    pub fn number(self, token: &str) -> Result<f64, String> {
        if let Some(value) = magnitude(token) {
            return Ok(value);
        }
        let number = match Self::labelled(token) {
            Some((number, unit)) if unit == self => number,
            Some((_, unit)) => {
                return Err(format!("expected {}, got {}", self.symbol(), unit.symbol()));
            }
            None => token,
        };
        magnitude(number)
            .ok_or_else(|| format!("invalid finite {} magnitude '{number}'", self.symbol()))
    }
    /// Split a token that ends in the symbol of a unit.
    fn labelled(token: &str) -> Option<(&str, Self)> {
        // The plural would read as a time in seconds.
        let plural = token
            .len()
            .checked_sub(4)
            .and_then(|at| token.split_at_checked(at));
        if let Some((number, unit)) = plural
            && unit.eq_ignore_ascii_case("ohms")
        {
            return Some((number, Self::Ohm));
        }
        [
            Self::Ohm,
            Self::Volt,
            Self::Ampere,
            Self::Second,
            Self::Siemens,
            Self::Farad,
            Self::Henry,
            Self::Gain,
        ]
        .into_iter()
        .find_map(|unit| {
            let symbol = unit.symbol();
            let (number, suffix) =
                token.split_at_checked(token.len().saturating_sub(symbol.len()))?;
            let matches = suffix == symbol
                || !matches!(
                    unit,
                    Self::Second | Self::Siemens | Self::Farad | Self::Henry
                ) && suffix.eq_ignore_ascii_case(symbol);
            matches.then_some((number, unit))
        })
    }
    pub fn value(self, token: &str) -> Result<Value, String> {
        let value = self.number(token)?;
        Ok(self.base(value))
    }
    /// The typed value of an already-parsed base-unit magnitude.
    pub fn base(self, value: f64) -> Value {
        match self {
            Self::Gain => Value::Gain(Dimensionless::from_base(value)),
            Self::Siemens => Value::Conductance(ElectricConductance::from_base(value)),
            Self::Ohm => Value::Resistance(ElectricalImpedance::from_base(value)),
            Self::Volt => Value::Voltage(ElectricPotential::from_base(value)),
            Self::Ampere => Value::Current(ElectricCurrent::from_base(value)),
            Self::Second => Value::Time(Time::from_base(value)),
            Self::Farad => Value::Capacitance(Capacitance::from_base(value)),
            Self::Henry => Value::Inductance(Inductance::from_base(value)),
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum Value {
    Gain(Dimensionless),
    Conductance(ElectricConductance),
    Resistance(ElectricalImpedance),
    Voltage(ElectricPotential),
    Current(ElectricCurrent),
    Time(Time),
    Capacitance(Capacitance),
    Inductance(Inductance),
}
impl Value {
    pub fn unit(self) -> Unit {
        match self {
            Self::Gain(_) => Unit::Gain,
            Self::Conductance(_) => Unit::Siemens,
            Self::Resistance(_) => Unit::Ohm,
            Self::Voltage(_) => Unit::Volt,
            Self::Current(_) => Unit::Ampere,
            Self::Time(_) => Unit::Second,
            Self::Capacitance(_) => Unit::Farad,
            Self::Inductance(_) => Unit::Henry,
        }
    }

    /// Read a value whose unit the token itself names.
    pub fn literal(token: &str) -> Result<Self, String> {
        let (_, unit) = Unit::labelled(token).ok_or_else(|| {
            format!("parameter default '{token}' needs a unit (Ohm, V, A, s, S, F, H or x)")
        })?;
        unit.value(token)
    }
}
