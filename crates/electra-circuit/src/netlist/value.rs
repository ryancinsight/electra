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
    pub fn value(self, token: &str) -> Result<Value, String> {
        let value = magnitude(token)
            .ok_or_else(|| format!("invalid finite {} magnitude '{token}'", self.symbol()))?;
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

    pub fn literal(token: &str, expected: Option<Unit>) -> Result<Self, String> {
        for unit in [
            Unit::Ohm,
            Unit::Volt,
            Unit::Ampere,
            Unit::Second,
            Unit::Siemens,
            Unit::Farad,
            Unit::Henry,
            Unit::Gain,
        ] {
            let symbol = unit.symbol();
            if let Some((number, suffix)) =
                token.split_at_checked(token.len().saturating_sub(symbol.len()))
                && (suffix == symbol
                    || !matches!(
                        unit,
                        Unit::Second | Unit::Siemens | Unit::Farad | Unit::Henry
                    ) && suffix.eq_ignore_ascii_case(symbol))
            {
                if let Some(want) = expected
                    && want != unit
                {
                    return Err(format!("expected {}, got {}", want.symbol(), unit.symbol()));
                }
                return unit.value(number);
            }
        }
        expected
            .ok_or_else(|| {
                format!("parameter default '{token}' needs a unit (Ohm, V, A, s, S, F, H or x)")
            })?
            .value(token)
    }
}
