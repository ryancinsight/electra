//! What the texts of a schematic say about a resistor, capacitor or inductor.
use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricPotential, ElectricalImpedance, Inductance, Power,
};
use std::collections::BTreeMap;

/// Kind of a two-terminal passive part.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Passive {
    /// Resistor.
    Resistor,
    /// Capacitor.
    Capacitor,
    /// Inductor.
    Inductor,
}

/// Nominal value.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub enum Nominal {
    /// Of a resistor. Zero is a jumper.
    Resistance(ElectricalImpedance),
    /// Of a capacitor.
    Capacitance(Capacitance),
    /// Of an inductor.
    Inductance(Inductance),
}

impl Nominal {
    /// Number in the SI unit.
    #[must_use]
    pub fn base(self) -> f64 {
        match self {
            Self::Resistance(r) => r.into_base(),
            Self::Capacitance(c) => c.into_base(),
            Self::Inductance(l) => l.into_base(),
        }
    }
    /// The value of the same kind with another number.
    pub(crate) fn with_base(self, value: f64) -> Self {
        match self {
            Self::Resistance(_) => Self::Resistance(ElectricalImpedance::from_base(value)),
            Self::Capacitance(_) => Self::Capacitance(Capacitance::from_base(value)),
            Self::Inductance(_) => Self::Inductance(Inductance::from_base(value)),
        }
    }
}

/// Insulator of a capacitor, with the best one for a stable value last.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Dielectric {
    /// Class 2 ceramic that loses most of its value with voltage and temperature: Y5V, Z5U.
    HighLoss,
    /// Class 2 ceramic to 85 °C: X5R.
    X5r,
    /// Class 2 ceramic to 105 °C: X6S and X6T.
    X6s,
    /// Class 2 ceramic to 125 °C and more: X7R, X7S, X7T, X8R and X8L.
    X7r,
    /// Class 1 ceramic: C0G, also written NP0, and U2J.
    C0g,
}

impl Dielectric {
    pub(super) fn parse(text: &str) -> Option<Self> {
        Some(match text.to_ascii_uppercase().as_str() {
            "Y5V" | "Z5U" | "Y5U" => Self::HighLoss,
            "X5R" => Self::X5r,
            "X6S" | "X6T" => Self::X6s,
            "X7R" | "X7S" | "X7T" | "X7U" | "X8R" | "X8L" => Self::X7r,
            "C0G" | "COG" | "NP0" | "NPO" | "U2J" => Self::C0g,
            _ => return None,
        })
    }
    /// Whether the value falls with the voltage across it.
    #[must_use]
    pub fn loses_value(self) -> bool {
        self != Self::C0g
    }
}

/// Construction of a capacitor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Construction {
    /// Multilayer or disc ceramic.
    Ceramic,
    /// Solid tantalum with manganese dioxide.
    Tantalum,
    /// Tantalum or aluminium with a conductive polymer.
    Polymer,
    /// Aluminium electrolytic.
    Aluminium,
    /// Plastic film.
    Film,
}

/// Size of a chip part by its imperial code.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Chip(u16);

/// Imperial code, metric code, and for a common thick film resistor of this size the rated
/// power in watts and the largest working voltage in volts. Values of the Yageo RC series.
const CHIPS: [(u16, &str, f64, f64); 9] = [
    (201, "0603", 0.05, 25.),
    (402, "1005", 0.0625, 50.),
    (603, "1608", 0.1, 75.),
    (805, "2012", 0.125, 150.),
    (1206, "3216", 0.25, 200.),
    (1210, "3225", 0.5, 200.),
    (1218, "3246", 1., 200.),
    (2010, "5025", 0.75, 200.),
    (2512, "6332", 1., 200.),
];

impl Chip {
    fn imperial(digits: &str) -> Option<Self> {
        let code = (digits.len() == 4).then(|| digits.parse().ok())??;
        let known = CHIPS.iter().any(|chip| chip.0 == code);
        known.then_some(Self(code))
    }
    fn metric(digits: &str) -> Option<Self> {
        let digits = if digits == "6432" { "6332" } else { digits };
        let found = CHIPS.iter().find(|chip| chip.1 == digits);
        found.map(|chip| Self(chip.0))
    }
    /// Size in the name of a footprint, such as `R_0402_1005Metric`, `RESC1005X40N` or `C0603`.
    fn footprint(name: &str) -> Option<Self> {
        name.split(['_', '-', ' ', '.']).find_map(|word| {
            let digits = word.trim_start_matches(|c: char| c.is_ascii_alphabetic());
            let letters = &word[..word.len() - digits.len()];
            if ["RESC", "CAPC", "INDC"].contains(&letters) {
                return Self::metric(digits.get(..4)?);
            }
            (letters.len() < 4).then(|| Self::imperial(digits))?
        })
    }
    /// Rated power of a common thick film resistor of this size.
    #[must_use]
    pub fn power(self) -> Power {
        Power::from_base(self.row().2)
    }
    /// Largest working voltage of a common thick film resistor of this size.
    #[must_use]
    pub fn voltage(self) -> ElectricPotential {
        ElectricPotential::from_base(self.row().3)
    }
    fn row(self) -> &'static (u16, &'static str, f64, f64) {
        let row = CHIPS.iter().find(|chip| chip.0 == self.0);
        row.expect("a size is only made from this table")
    }
}

impl std::fmt::Display for Chip {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:04}", self.0)
    }
}

/// Value and ratings of a passive part. What the schematic does not say is `None`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Spec {
    /// Nominal value.
    pub nominal: Option<Nominal>,
    /// Allowed relative deviation of the value.
    pub tolerance: Option<Dimensionless>,
    /// Rated voltage.
    pub voltage: Option<ElectricPotential>,
    /// Rated power.
    pub power: Option<Power>,
    /// Ceramic dielectric.
    pub dielectric: Option<Dielectric>,
    /// Construction of a capacitor.
    pub construction: Option<Construction>,
    /// Size of a chip part.
    pub chip: Option<Chip>,
}

impl Spec {
    /// Read the value text, the fields and the footprint of a part. A field with a rating
    /// goes before the value text.
    pub(crate) fn read(
        kind: Passive,
        value: &str,
        fields: &BTreeMap<String, String>,
        footprint: &str,
    ) -> Self {
        let mut spec = Self::default();
        let field = |names| texts(fields, names);
        for word in field(&["Tolerance", "Tol"]) {
            spec.tolerance = spec.tolerance.or_else(|| tolerance(word));
        }
        for word in field(&[
            "Voltage",
            "Voltage Rating",
            "Rated Voltage",
            "Voltage Rated",
        ]) {
            spec.voltage = spec.voltage.or_else(|| volts(word));
        }
        for word in field(&["Power", "Power Rating", "Rated Power"]) {
            spec.power = spec.power.or_else(|| watts(word));
        }
        for word in field(&["Dielectric", "Temperature Coefficient"]) {
            spec.dielectric = spec.dielectric.or_else(|| Dielectric::parse(word));
        }
        for word in field(&["Case", "Package", "Size"]) {
            spec.chip = spec.chip.or_else(|| Chip::imperial(word));
        }
        let value = &joined(value);
        for word in words(value) {
            if spec.nominal.is_none()
                && let Some(nominal) = nominal(kind, word)
            {
                spec.nominal = Some(nominal);
                continue;
            }
            spec.tolerance = spec.tolerance.or_else(|| tolerance(word));
            spec.voltage = spec.voltage.or_else(|| volts(word));
            spec.power = spec.power.or_else(|| watts(word));
            spec.dielectric = spec.dielectric.or_else(|| Dielectric::parse(word));
            let digits = word.trim_start_matches(|c: char| c.is_ascii_alphabetic());
            spec.chip = spec.chip.or_else(|| Chip::imperial(digits));
        }
        for word in field(&["Val", "Resistance", "Capacitance", "Inductance"]) {
            spec.nominal = spec.nominal.or_else(|| nominal(kind, word));
        }
        let name = footprint.rsplit(':').next().unwrap_or(footprint);
        spec.chip = spec.chip.or_else(|| Chip::footprint(name));
        if kind == Passive::Capacitor {
            spec.construction = construction(&spec, value, footprint);
        }
        spec
    }

    /// Take from the part number of a ceramic capacitor what the texts leave out.
    pub(super) fn complete(&mut self, number: &str) {
        let (dielectric, volts) = super::number::ceramic(number);
        self.dielectric = self.dielectric.or(dielectric);
        self.voltage = self.voltage.or(volts.map(ElectricPotential::from_base));
        if dielectric.is_some() {
            self.construction = Some(Construction::Ceramic);
        }
    }

    /// Whether a part with this spec can stand in for one with `other`: the same value, and
    /// each thing that `other` states is stated here and at least as good.
    #[must_use]
    pub fn covers(&self, other: &Self) -> bool {
        fn holds<T>(own: Option<T>, needed: Option<T>, good: impl Fn(T, T) -> bool) -> bool {
            match (own, needed) {
                (_, None) => true,
                (Some(own), Some(needed)) => good(own, needed),
                (None, Some(_)) => false,
            }
        }
        self.nominal == other.nominal
            && holds(self.tolerance, other.tolerance, |a, b| a <= b)
            && holds(self.voltage, other.voltage, |a, b| a >= b)
            && holds(self.power, other.power, |a, b| a >= b)
            && holds(self.dielectric, other.dielectric, |a, b| a >= b)
            && holds(self.construction, other.construction, |a, b| a == b)
    }
}

/// Words of the fields with one of some names, in any case.
fn texts<'f>(
    fields: &'f BTreeMap<String, String>,
    names: &'static [&'static str],
) -> impl Iterator<Item = &'f str> {
    let named = |name: &str| names.iter().any(|n| name.eq_ignore_ascii_case(n));
    fields
        .iter()
        .filter(move |(name, _)| named(name))
        .flat_map(|(_, text)| words(text))
}

/// Construction from what the dielectric, the text and the footprint say.
fn construction(spec: &Spec, value: &str, footprint: &str) -> Option<Construction> {
    if spec.dielectric.is_some() {
        return Some(Construction::Ceramic);
    }
    let text = format!("{value} {footprint}").to_ascii_lowercase();
    let has = |names: &[&str]| names.iter().any(|name| text.contains(name));
    if has(&["polymer", "poscap", "oscon", "os-con"]) {
        Some(Construction::Polymer)
    } else if has(&["tantal", "cp_eia"]) {
        Some(Construction::Tantalum)
    } else if has(&["cp_elec", "cp_radial", "cp_axial", "electrolytic"]) {
        Some(Construction::Aluminium)
    } else if has(&["c_rect", "film"]) {
        Some(Construction::Film)
    } else {
        // A chip of these sizes without a polarity mark is a multilayer ceramic.
        (spec.chip.is_some() && !has(&["cp_", "polar"])).then_some(Construction::Ceramic)
    }
}

/// Take out the space between a number and its unit, as in `5 mohm` or `25 V`.
fn joined(text: &str) -> String {
    const PREFIXES: [&str; 10] = ["", "k", "K", "M", "m", "u", "\u{b5}", "\u{3bc}", "n", "p"];
    const UNITS: [&str; 9] = ["F", "H", "V", "W", "R", "ohm", "ohms", "Ω", "\u{2126}"];
    let unit = |word: &str| {
        let word = word.split([',', ';', '/', ')']).next().unwrap_or(word);
        let prefixed = |unit| {
            word.strip_suffix(unit)
                .is_some_and(|p| PREFIXES.contains(&p))
        };
        word == "%" || word == "k" || word == "K" || UNITS.into_iter().any(prefixed)
    };
    let mut out = String::with_capacity(text.len());
    for word in text.split_whitespace() {
        let number = out.ends_with(|c: char| c.is_ascii_digit());
        if !(out.is_empty() || number && unit(word)) {
            out.push(' ');
        }
        out.push_str(word);
    }
    out
}

/// Words of a value text. A slash stays in a fraction of a watt, such as `1/4W`.
fn words(text: &str) -> impl Iterator<Item = &str> {
    text.split([' ', '\t', '_', ';', '|', '(', ')', '@'])
        .flat_map(|word| {
            let whole = word.split_once('/').is_some_and(|(top, bottom)| {
                top.parse::<u8>().is_ok()
                    && strip_unit(bottom, &["W"]).is_some_and(|n| n.parse::<u8>().is_ok())
            });
            word.split(move |c| c == '/' && !whole)
        })
        .map(|word| word.trim_matches(|c: char| c == ',' || c == '\u{a0}'))
        .filter(|word| !word.is_empty())
}

/// Take a unit off the end, in any case.
fn strip_unit<'a>(word: &'a str, units: &[&str]) -> Option<&'a str> {
    units.iter().find_map(|unit| {
        let at = word.len().checked_sub(unit.len())?;
        let tail = word.get(at..)?;
        // Letters outside ASCII, as Ω, compare as they are.
        (tail.eq_ignore_ascii_case(unit)).then(|| &word[..at])
    })
}

/// A number with a decimal point or comma, and only digits beside it.
fn decimal(text: &str) -> Option<String> {
    let text = text.replace(',', ".");
    let digits = text.bytes().filter(u8::is_ascii_digit).count();
    (digits > 0
        && text.len() - digits <= 1
        && text.bytes().all(|b| b.is_ascii_digit() || b == b'.'))
    .then_some(text)
}

/// Correctly rounded value of a decimal text times a power of ten, so that `0.1u` and `100n`
/// give the same number.
fn power_of_ten(digits: &str, exponent: i32) -> Option<f64> {
    format!("{digits}e{exponent}").parse().ok()
}

fn tolerance(word: &str) -> Option<Dimensionless> {
    let word = word.trim_start_matches(['±', '+', '/', '-']);
    let digits = decimal(word.strip_suffix('%')?)?;
    let part = power_of_ten(&digits, -2)?;
    (part > 0. && part < 1.).then(|| Dimensionless::from_base(part))
}

fn volts(word: &str) -> Option<ElectricPotential> {
    // `6V3` is 6.3 V, `2kV` is 2000 V.
    let (digits, exponent) = match strip_unit(word, &["VDC", "V"]) {
        Some(rest) => match strip_unit(rest, &["k"]) {
            Some(rest) => (decimal(rest)?, 3),
            None => (decimal(rest)?, 0),
        },
        None => {
            let (whole, part) = word.split_once(['V', 'v'])?;
            let digits = [whole, part];
            let plain = |d: &str| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit());
            (digits.iter().all(|d| plain(d))).then(|| (format!("{whole}.{part}"), 0))?
        }
    };
    let value = power_of_ten(&digits, exponent)?;
    (value > 0.).then(|| ElectricPotential::from_base(value))
}

fn watts(word: &str) -> Option<Power> {
    let rest = strip_unit(word, &["W"])?;
    let value = if let Some((top, bottom)) = rest.split_once('/') {
        f64::from(top.parse::<u8>().ok()?) / f64::from(bottom.parse::<u8>().ok()?)
    } else if let Some(rest) = rest.strip_suffix('m') {
        power_of_ten(&decimal(rest)?, -3)?
    } else {
        power_of_ten(&decimal(rest)?, 0)?
    };
    (value > 0. && value.is_finite()).then(|| Power::from_base(value))
}

/// Value of a passive part as KiCad users write it: `4k7`, `4,7K`, `10kR`, `R47`, `0.1uF`, `4u7`.
///
/// `M` is a million and `m` a thousandth of an ohm. A bare number is ohms for a resistor and
/// unknown for the others, as is a capacitor or inductor in `M`.
fn nominal(kind: Passive, word: &str) -> Option<Nominal> {
    let units: &[&str] = match kind {
        Passive::Resistor => &["ohms", "ohm", "Ω", "\u{2126}", "R"],
        Passive::Capacitor => &["F"],
        Passive::Inductor => &["H"],
    };
    if kind == Passive::Resistor
        && let Some(digits) = word.strip_prefix(['R', 'r'])
        && (1..=3).contains(&digits.len())
        && digits.bytes().all(|b| b.is_ascii_digit())
    {
        let value = format!("0.{digits}").parse().ok()?;
        return Some(Nominal::Resistance(ElectricalImpedance::from_base(value)));
    }
    let named = strip_unit(word, units);
    let rest = named.unwrap_or(word);
    let letter = rest
        .char_indices()
        .find(|(_, c)| !matches!(c, '0'..='9' | '.' | ','));
    let (digits, exponent) = match letter {
        None => {
            if kind != Passive::Resistor {
                return None;
            }
            (decimal(rest)?, 0)
        }
        Some((at, letter)) => {
            let exponent = exponent(kind, letter)?;
            let tail = &rest[at + letter.len_utf8()..];
            let mut digits = decimal(&rest[..at])?;
            if !tail.is_empty() {
                // The letter stands for the decimal point.
                if digits.contains('.') || !tail.bytes().all(|b| b.is_ascii_digit()) {
                    return None;
                }
                digits = format!("{digits}.{tail}");
            }
            (digits, exponent)
        }
    };
    let value = power_of_ten(&digits, exponent)?;
    match kind {
        Passive::Resistor => Some(Nominal::Resistance(ElectricalImpedance::from_base(value))),
        _ if value <= 0. => None,
        Passive::Capacitor => Some(Nominal::Capacitance(Capacitance::from_base(value))),
        Passive::Inductor => Some(Nominal::Inductance(Inductance::from_base(value))),
    }
}

fn exponent(kind: Passive, letter: char) -> Option<i32> {
    Some(match (kind, letter) {
        (Passive::Resistor, 'R' | 'r' | 'Ω' | '\u{2126}') => 0,
        (Passive::Resistor, 'k' | 'K') => 3,
        (Passive::Resistor, 'M') => 6,
        (Passive::Resistor, 'G') => 9,
        (_, 'm') => -3,
        (_, 'u' | 'U' | '\u{b5}' | '\u{3bc}') => -6,
        (Passive::Capacitor | Passive::Inductor, 'n' | 'N') => -9,
        (Passive::Capacitor | Passive::Inductor, 'p' | 'P') => -12,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value(kind: Passive, text: &str) -> Option<f64> {
        Spec::read(kind, text, &BTreeMap::new(), "")
            .nominal
            .map(Nominal::base)
    }

    #[test]
    fn reads_the_ways_to_write_a_value() {
        let r = |text| value(Passive::Resistor, text);
        for (text, ohms) in [
            ("4k7", 4700.),
            ("4,7K", 4700.),
            ("4.7k", 4700.),
            ("10kR", 10e3),
            ("470", 470.),
            ("470R", 470.),
            ("4R7", 4.7),
            ("2M2", 2.2e6),
            ("5mΩ", 5e-3),
            ("5 mohm", 5e-3),
            ("4.7 k", 4700.),
            ("10 1%", 10.),
            ("R005", 0.005),
            ("R47", 0.47),
            ("0R", 0.),
            ("10k 1%", 10e3),
            ("R0402_2K87_1%_0.063W_100PPM", 2870.),
        ] {
            assert_eq!(r(text), Some(ohms), "{text}");
        }
        for text in [
            "", "R", "RES", "DNP", "10k7k", "1.5k5", "BEAD", "4.7.k", "-5",
        ] {
            assert_eq!(r(text), None, "{text}");
        }
        let c = |text| value(Passive::Capacitor, text);
        assert_eq!(c("0.1uF"), c("100n"));
        assert_eq!(c("100NF"), Some(100e-9));
        assert_eq!(c("4u7"), Some(4.7e-6));
        assert_eq!(c("6,8uF"), Some(6.8e-6));
        assert_eq!(c("100\u{b5}F"), Some(100e-6));
        assert_eq!(c("22uF/25V"), Some(22e-6));
        assert_eq!(c("10 uF"), Some(10e-6));
        for text in ["100", "0.1", "10MF", "0", "0pF", "104"] {
            assert_eq!(c(text), None, "{text}");
        }
        assert_eq!(value(Passive::Inductor, "2,2uH"), Some(2.2e-6));
        assert_eq!(value(Passive::Inductor, "10UH"), Some(10e-6));
        assert_eq!(value(Passive::Inductor, "600R@100MHz"), None);
    }

    #[test]
    fn reads_ratings_from_the_text_the_fields_and_the_footprint() {
        let none = BTreeMap::new();
        let text = "CC1206_10UF_25V_10%_X7R";
        let c = Spec::read(Passive::Capacitor, text, &none, "");
        assert_eq!(c.voltage, Some(ElectricPotential::from_base(25.)));
        assert_eq!(c.tolerance, Some(Dimensionless::from_base(0.1)));
        assert_eq!(c.dielectric, Some(Dielectric::X7r));
        assert_eq!(c.construction, Some(Construction::Ceramic));
        assert_eq!(c.chip.unwrap().to_string(), "1206");
        let c = Spec::read(
            Passive::Capacitor,
            "10uF 6V3",
            &none,
            "Capacitor_SMD:C_0603_1608Metric",
        );
        assert_eq!(c.voltage, Some(ElectricPotential::from_base(6.3)));
        assert_eq!(c.chip.unwrap().to_string(), "0603");
        let c = Spec::read(
            Passive::Capacitor,
            "100u",
            &none,
            "Capacitor_THT:CP_Radial_D6.3mm",
        );
        assert_eq!(
            (c.construction, c.chip),
            (Some(Construction::Aluminium), None)
        );

        let r = Spec::read(
            Passive::Resistor,
            "1k 1/4W 5%",
            &none,
            "Resistors SMD:RESC3216X60N",
        );
        assert_eq!(r.power, Some(Power::from_base(0.25)));
        assert_eq!(r.chip.unwrap().to_string(), "1206");
        let fields = [("Tolerance", "±1%"), ("power", "100mW"), ("Voltage", " ")];
        let fields = fields.map(|(k, v)| (k.to_owned(), v.to_owned())).into();
        let r = Spec::read(Passive::Resistor, "1k 5%", &fields, "");
        assert_eq!(r.tolerance, Some(Dimensionless::from_base(0.01)));
        assert_eq!(r.power, Some(Power::from_base(0.1)));
        assert_eq!(r.voltage, None);
    }

    #[test]
    fn a_better_part_covers_a_plain_one() {
        let none = BTreeMap::new();
        let c = |text| Spec::read(Passive::Capacitor, text, &none, "C_0603");
        assert!(c("100n 50V X7R").covers(&c("100n 16V X5R")));
        assert!(c("100n 50V X7R").covers(&c("0.1uF")));
        assert!(!c("100n").covers(&c("100n 16V")));
        assert!(!c("100n 50V X5R").covers(&c("100n 16V X7R")));
        assert!(!c("100n 50V").covers(&c("47n")));
    }
}
