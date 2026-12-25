//! What a schematic does not say: voltages and currents in use, limits, and accepted findings.
use aequitas::Quantity;
use aequitas::systems::si::quantities::{
    Capacitance, ElectricCurrent, ElectricPotential, Frequency,
};
use std::collections::BTreeMap;
use std::fmt;

/// Conditions of one net.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NetConditions {
    /// Lowest and highest steady voltage to ground.
    pub voltage: Option<[ElectricPotential; 2]>,
    /// Largest steady current that the net delivers.
    pub current: Option<ElectricCurrent>,
    /// Capacitance to ground of the wiring and all inputs.
    pub capacitance: Option<Capacitance>,
    /// Clock frequency of a bus.
    pub clock: Option<Frequency>,
}

/// Conditions of one part.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PartConditions {
    /// Switching frequency of a converter.
    pub frequency: Option<Frequency>,
    /// Forward voltage of a diode at its working current.
    pub drop: Option<ElectricPotential>,
}

/// Voltage limits for the parts, as shares of their ratings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Profile {
    /// Limits that catch clear risks. They are those of Electra and no standard.
    #[default]
    Industrial,
    /// NASA EEE-INST-002 with addendum 1, table 4 of the sections C1 and R2.
    Nasa,
    /// ECSS-Q-ST-30-11C Rev. 2, table 6-30. It holds the limits of chip resistors only,
    /// and the solid tantalum, ceramic and film capacitors stay open.
    Ecss,
}

/// Finding that the user accepts, with the reason.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Acceptance {
    /// Identifier of the rule.
    pub rule: String,
    /// References. A finding is accepted if all of its parts are here. Empty for all findings of
    /// the rule.
    pub parts: Vec<String>,
    /// Why.
    pub reason: String,
}

/// Operating conditions of a design.
///
/// Read one statement per line. `#` begins a comment.
///
/// ```
/// use electra_review::Conditions;
/// let text = "\
/// profile nasa
/// net VBUS voltage 4.5..5.5V current 1.5A
/// net SDA capacitance 120pF clock 400kHz
/// part U4 frequency 570kHz
/// accept redundant-parts R1 R2: the pair shares the power";
/// let conditions: Conditions = text.parse()?;
/// let bus = conditions.net("sda").unwrap();
/// assert_eq!(bus.capacitance.unwrap().into_base(), 120e-12);
/// # Ok::<(), electra_review::ConditionsError>(())
/// ```
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Conditions {
    nets: BTreeMap<String, NetConditions>,
    parts: BTreeMap<String, PartConditions>,
    /// Limits for the parts.
    pub profile: Profile,
    /// Accepted findings.
    pub accepted: Vec<Acceptance>,
}

/// Line of the conditions that cannot be read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConditionsError {
    /// Line number from one.
    pub line: usize,
    /// What is wrong.
    pub reason: String,
}

impl fmt::Display for ConditionsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.reason)
    }
}
impl std::error::Error for ConditionsError {}

impl Conditions {
    fn read(text: &str) -> Result<Self, ConditionsError> {
        let mut out = Self::default();
        for (at, line) in text.lines().enumerate() {
            let line = line.split('#').next().unwrap_or_default().trim();
            out.statement(line).map_err(|reason| ConditionsError {
                line: at + 1,
                reason,
            })?;
        }
        Ok(out)
    }

    fn statement(&mut self, line: &str) -> Result<(), String> {
        let mut words = line.split_whitespace();
        match words.next() {
            None => Ok(()),
            Some("profile") => {
                self.profile = match words.next() {
                    Some("industrial") => Profile::Industrial,
                    Some("nasa") => Profile::Nasa,
                    Some("ecss") => Profile::Ecss,
                    _ => return Err("expected profile industrial, nasa or ecss".to_owned()),
                };
                words
                    .next()
                    .map_or(Ok(()), |w| Err(format!("unexpected '{w}'")))
            }
            Some("net") => {
                let name = words.next().ok_or("expected the name of a net")?;
                let net = self.nets.entry(name.to_ascii_uppercase()).or_default();
                let mut any = false;
                while let Some(what) = words.next() {
                    let text = words.next().ok_or_else(|| format!("{what} has no value"))?;
                    match what {
                        "voltage" => net.voltage = Some(range(text)?),
                        "current" => net.current = Some(positive(text, "A")?),
                        "capacitance" => net.capacitance = Some(positive(text, "F")?),
                        "clock" => net.clock = Some(positive(text, "Hz")?),
                        _ => return Err(format!("unknown condition '{what}' of a net")),
                    }
                    any = true;
                }
                any.then_some(())
                    .ok_or_else(|| "a net needs a condition".to_owned())
            }
            Some("part") => {
                let name = words.next().ok_or("expected the reference of a part")?;
                let part = self.parts.entry(name.to_ascii_uppercase()).or_default();
                let mut any = false;
                while let Some(what) = words.next() {
                    let text = words.next().ok_or_else(|| format!("{what} has no value"))?;
                    match what {
                        "frequency" => part.frequency = Some(positive(text, "Hz")?),
                        "drop" => part.drop = Some(positive(text, "V")?),
                        _ => return Err(format!("unknown condition '{what}' of a part")),
                    }
                    any = true;
                }
                any.then_some(())
                    .ok_or_else(|| "a part needs a condition".to_owned())
            }
            Some("accept") => {
                let (head, reason) = line.split_once(':').ok_or("a reason follows a colon")?;
                let mut words = head.split_whitespace().skip(1);
                let rule = words.next().ok_or("expected a rule")?.to_owned();
                if crate::rules::find(&rule).is_none() {
                    return Err(format!("unknown rule '{rule}'"));
                }
                let reason = reason.trim().to_owned();
                if reason.is_empty() {
                    return Err("an accepted finding needs a reason".to_owned());
                }
                let parts = words.map(str::to_owned).collect();
                self.accepted.push(Acceptance {
                    rule,
                    parts,
                    reason,
                });
                Ok(())
            }
            Some(word) => Err(format!(
                "expected net, part, accept or profile, not '{word}'"
            )),
        }
    }

    /// Conditions of a net, by its name in any case.
    #[must_use]
    pub fn net(&self, name: &str) -> Option<&NetConditions> {
        self.nets.get(&name.to_ascii_uppercase())
    }

    /// Conditions of a part, by its reference in any case.
    #[must_use]
    pub fn part(&self, reference: &str) -> Option<&PartConditions> {
        self.parts.get(&reference.to_ascii_uppercase())
    }

    /// Set the conditions of a part.
    pub fn set_part(&mut self, reference: &str, conditions: PartConditions) {
        self.parts
            .insert(reference.to_ascii_uppercase(), conditions);
    }

    /// References with conditions, in capital letters.
    pub fn references(&self) -> impl Iterator<Item = &str> {
        self.parts.keys().map(String::as_str)
    }

    /// Set the conditions of a net.
    pub fn set_net(&mut self, name: &str, conditions: NetConditions) {
        self.nets.insert(name.to_ascii_uppercase(), conditions);
    }

    /// Names of the nets with conditions, in capital letters.
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.nets.keys().map(String::as_str)
    }
}

impl std::str::FromStr for Conditions {
    type Err = ConditionsError;
    fn from_str(text: &str) -> Result<Self, ConditionsError> {
        Self::read(text)
    }
}

/// A number with an SI prefix and its unit, both of which can be left out.
fn number(text: &str, unit: &str) -> Result<f64, String> {
    let bad = || format!("'{text}' is not a value in {unit}");
    let rest = text.strip_suffix(unit).unwrap_or(text);
    let (digits, exponent) = match rest.chars().next_back() {
        Some('p') => (&rest[..rest.len() - 1], -12),
        Some('n') => (&rest[..rest.len() - 1], -9),
        Some('u') => (&rest[..rest.len() - 1], -6),
        Some('µ' | 'μ') => (&rest[..rest.len() - 2], -6),
        Some('m') => (&rest[..rest.len() - 1], -3),
        Some('k') => (&rest[..rest.len() - 1], 3),
        Some('M') => (&rest[..rest.len() - 1], 6),
        _ => (rest, 0),
    };
    let plain = |b: u8| b.is_ascii_digit() || matches!(b, b'.' | b'-' | b'+');
    if digits.is_empty() || !digits.bytes().all(plain) {
        return Err(bad());
    }
    let value: f64 = format!("{digits}e{exponent}").parse().map_err(|_| bad())?;
    value.is_finite().then_some(value).ok_or_else(bad)
}

fn positive<D>(text: &str, unit: &str) -> Result<Quantity<f64, D>, String> {
    let value = number(text, unit)?;
    if value > 0. {
        Ok(Quantity::from_base(value))
    } else {
        Err(format!("'{text}' is not positive"))
    }
}

/// `5V`, or `4.5..5.5V`.
fn range(text: &str) -> Result<[ElectricPotential; 2], String> {
    let (low, high) = text.split_once("..").unwrap_or((text, text));
    let ends = [number(low, "V")?, number(high, "V")?];
    if ends[0] > ends[1] {
        return Err(format!("'{text}' begins with its higher end"));
    }
    Ok(ends.map(ElectricPotential::from_base))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_wrong_line_is_named() {
        for (text, line, part) in [
            ("net VCC voltage", 1, "no value"),
            ("\nnet VCC", 2, "needs a condition"),
            ("net VCC voltage 5..3", 1, "higher end"),
            ("net VCC voltage 5A", 1, "not a value in V"),
            ("net VCC current -1", 1, "not positive"),
            ("net VCC colour 5", 1, "unknown condition"),
            ("profile mil", 1, "expected profile"),
            ("accept redundant-parts R1", 1, "reason"),
            ("accept redundant-parts R1: ", 1, "needs a reason"),
            ("accept nothing R1: x", 1, "unknown rule"),
            ("part U1", 1, "needs a condition"),
            ("part U1 drop -1V", 1, "not positive"),
            ("part U1 colour 1", 1, "unknown condition"),
            ("volts 5", 1, "expected net"),
        ] {
            let error = text.parse::<Conditions>().unwrap_err();
            assert_eq!(error.line, line, "{text}");
            assert!(error.reason.contains(part), "{text}: {error}");
        }
    }

    #[test]
    fn values_take_prefixes_and_units() {
        let text = "net A voltage -12 # low\nnet a current 250mA\nnet B voltage 9..36V clock 1M";
        let conditions: Conditions = text.parse().unwrap();
        let a = conditions.net("A").unwrap();
        assert_eq!(a.voltage.unwrap()[1].into_base(), -12.);
        assert_eq!(a.current.unwrap().into_base(), 0.25);
        let b = conditions.net("b").unwrap();
        assert_eq!(
            b.voltage.unwrap().map(ElectricPotential::into_base),
            [9., 36.]
        );
        assert_eq!(b.clock.unwrap().into_base(), 1e6);
        assert_eq!(conditions.names().collect::<Vec<_>>(), ["A", "B"]);
    }
}
