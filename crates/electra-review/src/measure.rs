//! Physical values of a report: typed on the way in, a number with a unit on the way out.
use aequitas::Quantity;
use aequitas::systems::si::dimensions;
use std::fmt;

/// A value of a finding, in SI base units with the symbol of its unit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measure {
    value: f64,
    unit: Unit,
}

macro_rules! units {
    ($($(#[$doc:meta])* $name:ident = $symbol:literal),* $(,)?) => {
        /// Dimension of a [`Measure`].
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub enum Unit {
            /// Plain number, such as a count of order lines.
            Count,
            /// Share of a whole, shown in percent.
            Share,
            $($(#[$doc])* $name),*
        }
        impl Unit {
            /// Symbol of the SI unit. A count and a share have none.
            #[must_use]
            pub fn symbol(self) -> &'static str {
                match self { Self::Count | Self::Share => "", $(Self::$name => $symbol),* }
            }
        }
        $(impl From<Quantity<f64, dimensions::$name>> for Measure {
            fn from(value: Quantity<f64, dimensions::$name>) -> Self {
                Self { value: value.into_base(), unit: Unit::$name }
            }
        })*
    };
}
units!(
    /// Volt.
    ElectricPotential = "V",
    /// Ampere.
    ElectricCurrent = "A",
    /// Ohm.
    ElectricalImpedance = "Ω",
    /// Farad.
    Capacitance = "F",
    /// Henry.
    Inductance = "H",
    /// Watt.
    Power = "W",
    /// Second.
    Time = "s",
    /// Hertz.
    Frequency = "Hz",
);

impl Measure {
    /// A number of things.
    #[must_use]
    pub fn count(value: usize) -> Self {
        Self {
            value: value as f64,
            unit: Unit::Count,
        }
    }
    /// A share of a whole, where one is all of it.
    #[must_use]
    pub fn share(value: f64) -> Self {
        Self {
            value,
            unit: Unit::Share,
        }
    }
    /// The number in the SI unit.
    #[must_use]
    pub fn value(self) -> f64 {
        self.value
    }
    /// Its dimension.
    #[must_use]
    pub fn unit(self) -> Unit {
        self.unit
    }
}

impl fmt::Display for Measure {
    /// Up to four digits with an SI prefix, as `4.7 kΩ`, `62.5 mW` or `83 %`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.unit {
            Unit::Count => write!(f, "{}", self.value),
            Unit::Share => write!(f, "{} %", digits(self.value * 100.)),
            unit => {
                let (scaled, prefix) = scale(self.value);
                write!(f, "{} {prefix}{}", digits(scaled), unit.symbol())
            }
        }
    }
}

/// Up to four digits, without zeros at the end.
fn digits(value: f64) -> String {
    let whole = value.abs().max(1.).log10().floor() as usize;
    let text = format!("{value:.*}", 3_usize.saturating_sub(whole));
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        text
    }
}

/// Move a value to the range of 1 to 1000 with the prefix that says so.
fn scale(value: f64) -> (f64, &'static str) {
    const PREFIXES: [(f64, &str); 9] = [
        (1e9, "G"),
        (1e6, "M"),
        (1e3, "k"),
        (1., ""),
        (1e-3, "m"),
        (1e-6, "µ"),
        (1e-9, "n"),
        (1e-12, "p"),
        (1e-15, "f"),
    ];
    if value == 0. || !value.is_finite() {
        return (value, "");
    }
    // A value that the four digits round up to 1000 belongs to the next prefix.
    let size = value.abs() * (1. + 5e-5);
    let last = PREFIXES[PREFIXES.len() - 1];
    let (factor, prefix) = PREFIXES
        .into_iter()
        .find(|(factor, _)| size >= *factor)
        .unwrap_or(last);
    (value / factor, prefix)
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::quantities::{Capacitance, ElectricalImpedance, Power};

    #[test]
    fn numbers_read_as_an_engineer_writes_them() {
        let ohms = |v| Measure::from(ElectricalImpedance::from_base(v)).to_string();
        assert_eq!(ohms(4700.), "4.7 kΩ");
        assert_eq!(ohms(49.9), "49.9 Ω");
        assert_eq!(ohms(999.99), "1 kΩ");
        assert_eq!(ohms(0.), "0 Ω");
        let c = Measure::from(Capacitance::from_base(100e-9));
        assert_eq!(c.to_string(), "100 nF");
        assert_eq!(c.unit().symbol(), "F");
        assert_eq!(
            Measure::from(Power::from_base(0.0625)).to_string(),
            "62.5 mW"
        );
        assert_eq!(Measure::share(0.8347).to_string(), "83.47 %");
        assert_eq!(Measure::count(12).to_string(), "12");
    }
}
