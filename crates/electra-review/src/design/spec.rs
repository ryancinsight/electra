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

impl Passive {
    /// Letter of its references.
    fn letter(self) -> &'static str {
        match self {
            Self::Resistor => "R",
            Self::Capacitor => "C",
            Self::Inductor => "L",
        }
    }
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

/// Ceramic of a capacitor by its EIA code.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Dielectric {
    /// Class 2, +22 % and -82 % from -30 °C to 85 °C.
    Y5v,
    /// Class 2, +22 % and -56 % from -30 °C to 85 °C.
    Y5u,
    /// Class 2, +22 % and -56 % from 10 °C to 85 °C.
    Z5u,
    /// Class 2, 15 % to 85 °C.
    X5r,
    /// Class 2, 22 % to 105 °C.
    X6s,
    /// Class 2, +22 % and -33 % to 105 °C.
    X6t,
    /// Class 2, 15 % to 125 °C.
    X7r,
    /// Class 2, 22 % to 125 °C.
    X7s,
    /// Class 2, +22 % and -33 % to 125 °C.
    X7t,
    /// Class 2, +22 % and -56 % to 125 °C.
    X7u,
    /// Class 2, 15 % to 150 °C.
    X8r,
    /// Class 2, +15 % and -40 % to 150 °C.
    X8l,
    /// Class 1 with -750 ppm/K, 7.5 % to 125 °C.
    U2j,
    /// Class 1 with 30 ppm/K, also written NP0, 0.3 % to 125 °C.
    C0g,
}

/// Name, dielectric, temperature range in °C and largest change of the value in it in percent.
const DIELECTRICS: [(&str, Dielectric, [i16; 2], f32); 17] = [
    ("Y5V", Dielectric::Y5v, [-30, 85], 82.),
    ("Y5U", Dielectric::Y5u, [-30, 85], 56.),
    ("Z5U", Dielectric::Z5u, [10, 85], 56.),
    ("X5R", Dielectric::X5r, [-55, 85], 15.),
    ("X6S", Dielectric::X6s, [-55, 105], 22.),
    ("X6T", Dielectric::X6t, [-55, 105], 33.),
    ("X7R", Dielectric::X7r, [-55, 125], 15.),
    ("X7S", Dielectric::X7s, [-55, 125], 22.),
    ("X7T", Dielectric::X7t, [-55, 125], 33.),
    ("X7U", Dielectric::X7u, [-55, 125], 56.),
    ("X8R", Dielectric::X8r, [-55, 150], 15.),
    ("X8L", Dielectric::X8l, [-55, 150], 40.),
    ("U2J", Dielectric::U2j, [-55, 125], 7.5),
    ("C0G", Dielectric::C0g, [-55, 125], 0.3),
    ("COG", Dielectric::C0g, [-55, 125], 0.3),
    ("NP0", Dielectric::C0g, [-55, 125], 0.3),
    ("NPO", Dielectric::C0g, [-55, 125], 0.3),
];

impl Dielectric {
    pub(super) fn parse(text: &str) -> Option<Self> {
        let named = |row: &&(&str, Self, _, _)| text.eq_ignore_ascii_case(row.0);
        DIELECTRICS.iter().find(named).map(|row| row.1)
    }
    /// Place in a part number that spells out a dielectric.
    pub(super) fn spelled(upper: &str) -> Option<(usize, Self)> {
        let named = DIELECTRICS.iter().filter(|row| row.0.len() == 3);
        named
            .filter_map(|row| Some((upper.find(row.0)?, row.1)))
            .next()
    }
    /// Whether the value falls with the voltage across it.
    #[must_use]
    pub fn loses_value(self) -> bool {
        !matches!(self, Self::C0g | Self::U2j)
    }
    /// Whether a capacitor with this dielectric keeps its value at least as well as one with
    /// `other`, over at least the same temperatures.
    #[must_use]
    pub fn covers(self, other: Self) -> bool {
        let row = |kind| DIELECTRICS.iter().find(|row| row.1 == kind);
        let (Some(own), Some(needed)) = (row(self), row(other)) else {
            return false;
        };
        own.2[0] <= needed.2[0] && own.2[1] >= needed.2[1] && own.3 <= needed.3
    }
}

/// Construction of a capacitor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Construction {
    /// Multilayer or disc ceramic.
    Ceramic,
    /// Solid tantalum with manganese dioxide.
    Tantalum,
    /// Molded chip, which can be a tantalum or a polymer capacitor.
    Molded,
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
    /// goes before the value text. Also returns the words of the value text that say something
    /// else, in capital letters and in order, such as a current or a special type.
    pub(crate) fn read(
        kind: Passive,
        value: &str,
        fields: &BTreeMap<String, String>,
        footprint: &str,
    ) -> (Self, Vec<String>) {
        let mut spec = Self::default();
        let field = |names| texts(fields, names);
        spec.tolerance = field(&["Tolerance", "Tol"]).find_map(|w| tolerance(&w));
        spec.voltage = field(&[
            "Voltage",
            "Voltage Rating",
            "Rated Voltage",
            "Voltage Rated",
        ])
        .find_map(|w| volts(&w));
        spec.power = field(&["Power", "Power Rating", "Rated Power"]).find_map(|w| watts(&w));
        spec.dielectric =
            field(&["Dielectric", "Temperature Coefficient"]).find_map(|w| Dielectric::parse(&w));
        spec.chip = field(&["Case", "Package", "Size"]).find_map(|w| Chip::imperial(&w));

        let value = joined(value);
        let mut rest: Vec<&str> = words(&value).collect();
        spec.nominal = take_nominal(kind, &mut rest).or_else(|| {
            let mut stated = field(&["Val", "Resistance", "Capacitance", "Inductance"]);
            stated.find_map(|w| nominal(kind, &w).map(|(value, _)| value))
        });
        rest.retain(|word| {
            // Each word fills what a field left open, and counts as read in any case.
            fn fill<T>(slot: &mut Option<T>, found: Option<T>) -> bool {
                let read = found.is_some();
                *slot = slot.take().or(found);
                read
            }
            let digits = word.trim_start_matches(|c: char| c.is_ascii_alphabetic());
            let letters = word.len() - digits.len();
            !(fill(&mut spec.tolerance, tolerance(word))
                || fill(&mut spec.voltage, volts(word))
                || fill(&mut spec.power, watts(word))
                || fill(&mut spec.dielectric, Dielectric::parse(word))
                || letters <= 2 && fill(&mut spec.chip, Chip::imperial(digits))
                || kind.letter().eq_ignore_ascii_case(word))
        });
        let name = footprint.rsplit(':').next().unwrap_or(footprint);
        spec.chip = spec.chip.or_else(|| Chip::footprint(name));
        if kind == Passive::Capacitor {
            spec.construction = construction(&spec, &value, footprint);
        }
        let mut rest: Vec<String> = rest.iter().map(|word| word.to_ascii_uppercase()).collect();
        // Fields that rate the part in another way count like words of the value.
        rest.extend(fields.iter().filter_map(|(name, text)| {
            let name = name.to_ascii_uppercase();
            let rates = OTHER_RATINGS.iter().any(|word| name.contains(word));
            let states = text.contains(|c: char| c.is_ascii_alphanumeric());
            let read = Dielectric::parse(text.trim()).is_some();
            (rates && states && !read).then(|| format!("{name}={}", text.to_ascii_uppercase()))
        }));
        rest.sort_unstable();
        (spec, rest)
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
            && holds(self.dielectric, other.dielectric, Dielectric::covers)
            && holds(self.construction, other.construction, |a, b| a == b)
    }
}

/// Words in the names of fields with a rating that [`Spec`] does not hold.
const OTHER_RATINGS: [&str; 14] = [
    "CURRENT",
    "IRMS",
    "ISAT",
    "DCR",
    "ESR",
    "RIPPLE",
    "TEMP",
    "TCR",
    "GRADE",
    "MATERIAL",
    "IMPEDANCE",
    "COMPOSITION",
    "TECHNOLOGY",
    "PULSE",
];

/// Words of the fields with one of some names, in any case.
fn texts(
    fields: &BTreeMap<String, String>,
    names: &'static [&'static str],
) -> impl Iterator<Item = String> {
    let named = |name: &str| names.iter().any(|n| name.eq_ignore_ascii_case(n));
    fields
        .iter()
        .filter(move |(name, _)| named(name))
        .flat_map(|(_, text)| {
            let text = joined(text);
            let words: Vec<String> = words(&text).map(str::to_owned).collect();
            words
        })
}

/// Take the nominal value out of the words of a value text.
///
/// A number with a unit or a prefix goes before a bare one, and the size code of a chip is no
/// value. The value is unknown if two words could be it, or if
/// a word that is left looks like a unit that could not be read.
fn take_nominal(kind: Passive, words: &mut Vec<&str>) -> Option<Nominal> {
    let found: Vec<(usize, Nominal, bool)> = words
        .iter()
        .enumerate()
        .filter_map(|(at, word)| nominal(kind, word).map(|(value, named)| (at, value, named)))
        .collect();
    let named: Vec<_> = found.iter().filter(|(_, _, named)| *named).collect();
    let bare: Vec<_> = found
        .iter()
        .filter(|(at, _, named)| {
            // A size code alone is no value.
            !named && Chip::imperial(words[*at]).is_none()
        })
        .collect();
    let (at, value) = match (&named[..], &bare[..]) {
        ([(at, value, _)], _) => (*at, *value),
        ([], [(at, value, _)]) => {
            let unit = |word: &&str| {
                let lower = word.to_ascii_lowercase();
                lower.contains("ohm")
                    || lower.contains("meg")
                    || lower.contains("kilo")
                    || word.contains(['Ω', '\u{2126}'])
                    || word
                        .strip_suffix(['k', 'K', 'm', 'M', 'R'])
                        .is_some_and(|digits| digits.bytes().all(|b| b.is_ascii_digit()))
                        && *word != "R"
            };
            if words.iter().any(unit) {
                return None;
            }
            (*at, *value)
        }
        _ => return None,
    };
    words.remove(at);
    // `4 k 7` can be 4 kΩ or 4.7 kΩ.
    let digit = |word: &&str| word.len() == 1 && word.bytes().all(|b| b.is_ascii_digit());
    (kind != Passive::Resistor || !words.iter().any(digit)).then_some(value)
}

/// Construction from what the dielectric, the text and the footprint say.
fn construction(spec: &Spec, value: &str, footprint: &str) -> Option<Construction> {
    if spec.dielectric.is_some() {
        return Some(Construction::Ceramic);
    }
    let value = value.to_ascii_lowercase();
    let footprint = footprint.to_ascii_lowercase();
    let says = |names: &[&str]| names.iter().any(|name| value.contains(name));
    let shows = |names: &[&str]| names.iter().any(|name| footprint.contains(name));
    if says(&["polymer", "poscap", "oscon", "os-con"]) {
        Some(Construction::Polymer)
    } else if says(&["tantal"]) {
        Some(Construction::Tantalum)
    } else if shows(&["tantal", "cp_eia"]) {
        Some(Construction::Molded)
    } else if shows(&["cp_elec", "cp_radial", "cp_axial"]) || says(&["electrolytic"]) {
        Some(Construction::Aluminium)
    } else if shows(&["c_rect"]) || says(&["film"]) {
        Some(Construction::Film)
    } else {
        // A chip of these sizes without a polarity mark is a multilayer ceramic.
        (spec.chip.is_some() && !shows(&["cp_", "polar"])).then_some(Construction::Ceramic)
    }
}

/// Take out the space between a number and its unit, as in `5 mohm`, `4 K7` or `25 V`.
fn joined(text: &str) -> String {
    let unit = |word: &str| {
        let word = word.split([',', ';', '/', ')']).next().unwrap_or(word);
        let digits = word.trim_end_matches(|c: char| c.is_ascii_digit());
        let lower = word.to_ascii_lowercase();
        let front = ["meg", "k", "m", "u", "\u{b5}", "\u{3bc}", "n", "p", "g"]
            .iter()
            .find_map(|prefix| lower.strip_prefix(prefix))
            .unwrap_or(&lower);
        let whole = [
            "", "ohm", "ohms", "\u{3c9}", "Ω", "\u{2126}", "r", "f", "h", "v", "w", "vdc", "%",
        ];
        whole.contains(&front)
            || whole.contains(&lower.as_str())
            // The letter that stands for a decimal point.
            || digits.len() == 1 && word.len() <= 3 && ["k", "r"].contains(&digits.to_ascii_lowercase().as_str())
            || digits == "M" && word.len() <= 3
    };
    let mut out = String::with_capacity(text.len());
    for word in text.split_whitespace() {
        let last = out.rsplit([' ', '_', '/', ';']).next().unwrap_or_default();
        let number = decimal(last).is_some();
        if !(out.is_empty() || number && unit(word)) {
            out.push(' ');
        }
        out.push_str(word);
    }
    out
}

/// Words of a value text. A slash stays in a fraction of a watt, such as `1/4W`. A comma or a
/// hyphen after a letter parts words, and one between digits does not.
fn words(text: &str) -> impl Iterator<Item = &str> {
    let mut before = ' ';
    let part = move |c: char| {
        let after_letter = !before.is_ascii_digit() && before != ' ';
        before = c;
        [' ', '\t', '_', ';', '|', '(', ')', '@', '\n'].contains(&c)
            || [',', '-'].contains(&c) && after_letter
    };
    text.split(part)
        .flat_map(|word| {
            let whole = word
                .split_once('/')
                .is_some_and(|(top, bottom)| fraction(top, bottom).is_some());
            word.split(move |c| c == '/' && !whole)
        })
        .map(|word| word.trim_matches(|c: char| c == ',' || c == '\u{a0}'))
        .filter(|word| !word.is_empty())
}

/// Rated power as a fraction, `1/16` to `3/4` watt.
fn fraction(top: &str, bottom: &str) -> Option<f64> {
    let below: u8 = strip_unit(bottom, &["W"])?.parse().ok()?;
    let above: u8 = top.parse().ok()?;
    let usual = [2, 3, 4, 5, 8, 10, 16, 20, 32].contains(&below);
    (usual && (1..=3).contains(&above) && above < below)
        .then(|| f64::from(above) / f64::from(below))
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

/// A number with a decimal point or comma, and only digits beside it. `10,000` is refused, since
/// it can be ten or ten thousand, and so is `0710`, which is a piece of a part number.
fn decimal(text: &str) -> Option<String> {
    let mut front = text.bytes();
    if front.next() == Some(b'0') && front.next().is_some_and(|b| b.is_ascii_digit()) {
        return None;
    }
    if let Some((whole, part)) = text.split_once(',')
        && part.len() == 3
        && !whole.trim_start_matches('0').is_empty()
    {
        return None;
    }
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
    let value = if let Some((top, bottom)) = word.split_once('/') {
        fraction(top, bottom)?
    } else if let Some(rest) = rest.strip_suffix('m') {
        power_of_ten(&decimal(rest)?, -3)?
    } else {
        power_of_ten(&decimal(rest)?, 0)?
    };
    (value > 0. && value.is_finite()).then(|| Power::from_base(value))
}

/// Value of a passive part as KiCad users write it, and whether a unit, a prefix or a letter in
/// place of the point names it: `4k7`, `4,7K`, `10kOhm`, `10E`, `R47`, `0.1uF`, `4u7`.
///
/// `M` is a million and `m` a thousandth of an ohm. A bare number is ohms for a resistor and
/// unknown for the others, as is a capacitor or inductor in `M`.
fn nominal(kind: Passive, word: &str) -> Option<(Nominal, bool)> {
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
        return Some((
            Nominal::Resistance(ElectricalImpedance::from_base(value)),
            true,
        ));
    }
    // In capitals this is a milliohm in one list and a megohm in another.
    if word.contains("MOHM") {
        return None;
    }
    let stated = strip_unit(word, units).or_else(|| {
        // `10E` is ten ohms in many lists. `4E7` can be 4.7 or a power of ten.
        let plain = word
            .strip_suffix(['E', 'e'])
            .filter(|_| kind == Passive::Resistor);
        plain.filter(|digits| decimal(digits).is_some())
    });
    let rest = stated.unwrap_or(word);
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
            let meg = rest[at..]
                .get(..3)
                .is_some_and(|m| m.eq_ignore_ascii_case("meg"));
            let (exponent, length) = if meg && kind == Passive::Resistor {
                (6, 3)
            } else {
                (exponent(kind, letter)?, letter.len_utf8())
            };
            let tail = &rest[at + length..];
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
    let value = match kind {
        Passive::Resistor => Nominal::Resistance(ElectricalImpedance::from_base(value)),
        _ if value <= 0. => return None,
        Passive::Capacitor => Nominal::Capacitance(Capacitance::from_base(value)),
        Passive::Inductor => Nominal::Inductance(Inductance::from_base(value)),
    };
    Some((value, stated.is_some() || letter.is_some()))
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
        let (spec, _) = Spec::read(kind, text, &BTreeMap::new(), "");
        spec.nominal.map(Nominal::base)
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
            ("10 kOhm", 10e3),
            ("4.7 KOhms", 4700.),
            ("5 mOhm", 5e-3),
            ("2.2 MOhm", 2.2e6),
            ("1 M", 1e6),
            ("1 Meg", 1e6),
            ("1MEG", 1e6),
            ("4 K7", 4700.),
            ("10E", 10.),
            ("0402 10k", 10e3),
            ("0603 100R", 100.),
            ("0805_10K", 10e3),
            ("2512 0.005R", 0.005),
            ("1206 47", 47.),
            ("100/1W", 100.),
            ("47/5W", 47.),
            ("1/4W 47k", 47e3),
            ("0,047", 0.047),
            ("1200", 1200.),
            ("R_470_0402", 470.),
            ("10k-1%", 10e3),
        ] {
            assert_eq!(r(text), Some(ohms), "{text}");
        }
        for text in [
            "",
            "R",
            "RES",
            "DNP",
            "10k7k",
            "1.5k5",
            "BEAD",
            "4.7.k",
            "-5",
            "10,000",
            "4E7",
            "10 kilo ohm",
            "10 megaohms",
            "0402",
            "10k 22k",
            "1/4W",
            "1206",
            "4 k 7",
            "5 MOHM",
            "10MOHM",
            "RC0603JR-07100R",
            "RC0402FR-0710K",
            "100 0603 K",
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
        let read = |kind, text: &str, fields: &BTreeMap<String, String>, footprint: &str| {
            Spec::read(kind, text, fields, footprint).0
        };
        let text = "CC1206_10UF_25V_10%_X7R";
        let c = read(Passive::Capacitor, text, &none, "");
        assert_eq!(c.voltage, Some(ElectricPotential::from_base(25.)));
        assert_eq!(c.tolerance, Some(Dimensionless::from_base(0.1)));
        assert_eq!(c.dielectric, Some(Dielectric::X7r));
        assert_eq!(c.construction, Some(Construction::Ceramic));
        assert_eq!(c.chip.unwrap().to_string(), "1206");
        let c = read(
            Passive::Capacitor,
            "10uF 6V3",
            &none,
            "Capacitor_SMD:C_0603_1608Metric",
        );
        assert_eq!(c.voltage, Some(ElectricPotential::from_base(6.3)));
        assert_eq!(c.chip.unwrap().to_string(), "0603");
        let c = read(
            Passive::Capacitor,
            "100u",
            &none,
            "Capacitor_THT:CP_Radial_D6.3mm",
        );
        assert_eq!(
            (c.construction, c.chip),
            (Some(Construction::Aluminium), None)
        );

        let r = read(
            Passive::Resistor,
            "1k 1/4W 5%",
            &none,
            "Resistors SMD:RESC3216X60N",
        );
        assert_eq!(r.power, Some(Power::from_base(0.25)));
        assert_eq!(r.chip.unwrap().to_string(), "1206");
        let fields = [("Tolerance", "±1%"), ("power", "100mW"), ("Voltage", " ")];
        let fields = fields.map(|(k, v)| (k.to_owned(), v.to_owned())).into();
        let r = read(Passive::Resistor, "1k 5%", &fields, "");
        assert_eq!(r.tolerance, Some(Dimensionless::from_base(0.01)));
        assert_eq!(r.power, Some(Power::from_base(0.1)));
        assert_eq!(r.voltage, None);
        for text in ["10uF,25V", "10uF-25V", "10 uF 25 V", "0805 10uF/25VDC"] {
            let c = read(Passive::Capacitor, text, &none, "");
            assert_eq!(c.nominal.map(Nominal::base), Some(10e-6), "{text}");
            assert_eq!(c.voltage, Some(ElectricPotential::from_base(25.)), "{text}");
        }
        let fields = [("Voltage".to_owned(), "6.3 V".to_owned())].into();
        let c = read(Passive::Capacitor, "1000 pf", &fields, "");
        assert_eq!(c.voltage, Some(ElectricPotential::from_base(6.3)));
        assert_eq!(c.nominal.map(Nominal::base), Some(1e-9));
        let r = read(Passive::Resistor, "100/1W", &none, "");
        assert_eq!(r.power, Some(Power::from_base(1.)));
    }

    #[test]
    fn words_that_say_something_else_are_kept() {
        let rest = |kind, text| Spec::read(kind, text, &BTreeMap::new(), "").1;
        assert_eq!(rest(Passive::Inductor, "10uH 3A"), ["3A"]);
        assert_eq!(
            rest(Passive::Capacitor, "100nF X2 275VAC"),
            ["275VAC", "X2"]
        );
        assert_eq!(rest(Passive::Resistor, "10k NTC"), ["NTC"]);
        assert_eq!(rest(Passive::Resistor, "R_0R_22.4A_0603"), ["22.4A"]);
        let fields = [("Rated Current".to_owned(), "3 A".to_owned())].into();
        let (_, words) = Spec::read(Passive::Inductor, "10uH", &fields, "");
        assert_eq!(words, ["RATED CURRENT=3 A"]);
        for text in ["C_10u_25V_0603", "CC0402_100NF_16V_10%_X7R", "0.1 uF / 50V"] {
            assert!(rest(Passive::Capacitor, text).is_empty(), "{text}");
        }
    }

    #[test]
    fn a_better_part_covers_a_plain_one() {
        let none = BTreeMap::new();
        let c = |text| Spec::read(Passive::Capacitor, text, &none, "C_0603").0;
        assert!(c("100n 50V X7R").covers(&c("100n 16V X5R")));
        assert!(c("100n 50V X7R").covers(&c("0.1uF")));
        assert!(!c("100n").covers(&c("100n 16V")));
        assert!(!c("100n 50V X5R").covers(&c("100n 16V X7R")));
        for (better, worse) in [
            ("X7R", "X7S"),
            ("X7S", "X7T"),
            ("X8R", "X7R"),
            ("C0G", "U2J"),
            ("U2J", "X7R"),
            ("X5R", "Y5V"),
        ] {
            let [better, worse] = [better, worse].map(|name| Dielectric::parse(name).unwrap());
            assert!(
                better.covers(worse) && !worse.covers(better),
                "{better:?} {worse:?}"
            );
        }
        // One lasts at a higher temperature, the other keeps its value better.
        let [hot, steady] = [Dielectric::X8r, Dielectric::C0g];
        assert!(!hot.covers(steady) && !steady.covers(hot));
        assert!(!c("100n 50V").covers(&c("47n")));
    }
}
