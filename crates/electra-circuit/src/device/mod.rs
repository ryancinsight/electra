//! Constitutive laws for linear dependent sources, in SI quantities.
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    SourceValue,
};

#[derive(Debug, Clone, Copy)]
pub(crate) enum Controlled {
    VoltageGain([usize; 2], Dimensionless),
    Transconductance([usize; 2], ElectricConductance),
    CurrentGain(usize, Dimensionless),
    Transresistance(usize, ElectricalImpedance),
}

impl Controlled {
    pub fn voltage_output(self) -> bool {
        matches!(self, Self::VoltageGain(..) | Self::Transresistance(..))
    }

    /// Whether the source follows a current.
    pub fn senses(self) -> bool {
        matches!(self, Self::CurrentGain(..) | Self::Transresistance(..))
    }

    /// The same law with its coefficient multiplied by a factor.
    pub fn scaled(self, factor: f64) -> Self {
        match self {
            Self::VoltageGain(pair, k) => Self::VoltageGain(pair, k * factor),
            Self::Transconductance(pair, g) => Self::Transconductance(pair, g * factor),
            Self::CurrentGain(s, k) => Self::CurrentGain(s, k * factor),
            Self::Transresistance(s, r) => Self::Transresistance(s, r * factor),
        }
    }

    pub fn response(
        self,
        drop: impl Fn(usize, usize) -> ElectricPotential,
        current: impl Fn(usize) -> ElectricCurrent,
    ) -> SourceValue {
        match self {
            Self::VoltageGain([a, b], k) => SourceValue::Voltage(drop(a, b) * k),
            Self::Transconductance([a, b], g) => SourceValue::Current(g * drop(a, b)),
            Self::CurrentGain(s, k) => SourceValue::Current(current(s) * k),
            Self::Transresistance(s, r) => SourceValue::Voltage(r * current(s)),
        }
    }
}
