//! Dielectric and rated voltage in the part numbers of ceramic capacitors.
use super::Dielectric::{self, C0g, X5r, X6s, X7r};

/// Two-letter voltage codes that Murata, TDK and others share.
const CODES: [(&str, f64); 15] = [
    ("0G", 4.),
    ("0J", 6.3),
    ("1A", 10.),
    ("1C", 16.),
    ("1E", 25.),
    ("YA", 35.),
    ("1V", 35.),
    ("1H", 50.),
    ("1J", 63.),
    ("1K", 80.),
    ("2A", 100.),
    ("2D", 200.),
    ("2E", 250.),
    ("2J", 630.),
    ("3A", 1000.),
];

/// What the number of a capacitor of Murata, TDK, Kemet, Samsung or Yageo says.
pub(super) fn ceramic(number: &str) -> (Option<Dielectric>, Option<f64>) {
    let upper = number.trim().to_ascii_uppercase();
    let at = |from: usize, len: usize| upper.get(from..from + len).unwrap_or_default();
    let code = |text: &str| CODES.iter().find(|(c, _)| *c == text).map(|(_, v)| *v);
    let digits = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    if ["GRM", "GCM", "GRT", "GCJ", "GRJ"].contains(&at(0, 3)) && digits(at(3, 2)) {
        // GRM 18 8 R6 1E 475 K: size, thickness, dielectric, voltage, value, tolerance.
        let dielectric = match at(6, 2) {
            "5C" => Some(C0g),
            "R6" => Some(X5r),
            "C8" => Some(X6s),
            "R7" | "C7" | "D7" => Some(X7r),
            _ => None,
        };
        return (dielectric, code(at(8, 2)));
    }
    if ["C", "CGA"].iter().any(|front| {
        upper
            .strip_prefix(front)
            .is_some_and(|rest| rest.starts_with(|c: char| c.is_ascii_digit()))
    }) && let Some((place, dielectric)) = named(&upper)
    {
        // C 1608 X5R 1E 106 M: size, dielectric, voltage, value, tolerance.
        return (Some(dielectric), code(at(place + 3, 2)));
    }
    if at(0, 1) == "C" && digits(at(1, 4)) && at(5, 1) == "C" {
        // C 0402 C 104 J 4 R: size, series, value, tolerance, voltage, dielectric.
        let volts = match at(10, 1) {
            "9" => 6.3,
            "8" => 10.,
            "4" => 16.,
            "3" => 25.,
            "6" => 35.,
            "5" => 50.,
            "1" => 100.,
            "2" => 200.,
            _ => return (None, None),
        };
        let dielectric = match at(11, 1) {
            "G" => Some(C0g),
            "P" => Some(X5r),
            "R" => Some(X7r),
            _ => None,
        };
        return (dielectric, dielectric.is_some().then_some(volts));
    }
    if at(0, 2) == "CL" && digits(at(2, 2)) && digits(at(5, 3)) {
        // CL 10 A 106 K P: size, dielectric, value, tolerance, voltage.
        let dielectric = match at(4, 1) {
            "C" => Some(C0g),
            "A" => Some(X5r),
            "X" => Some(X6s),
            "B" => Some(X7r),
            _ => None,
        };
        let volts = match at(9, 1) {
            "R" => Some(4.),
            "Q" => Some(6.3),
            "P" => Some(10.),
            "O" => Some(16.),
            "A" => Some(25.),
            "L" => Some(35.),
            "B" => Some(50.),
            "C" => Some(100.),
            _ => None,
        };
        return (dielectric, volts);
    }
    if at(0, 2) == "CC"
        && digits(at(2, 4))
        && let Some((place, dielectric)) = named(&upper)
    {
        // CC 0402 K R X7R 7 BB 104: size, tolerance, packing, dielectric, voltage, value.
        let volts = match at(place + 3, 1) {
            "4" => Some(4.),
            "5" => Some(6.3),
            "6" => Some(10.),
            "7" => Some(16.),
            "8" => Some(25.),
            "9" => Some(50.),
            "0" => Some(100.),
            _ => None,
        };
        return (Some(dielectric), volts);
    }
    (None, None)
}

/// Place and kind of a dielectric that a number spells out.
fn named(upper: &str) -> Option<(usize, Dielectric)> {
    [
        "C0G", "NP0", "NPO", "X5R", "X6S", "X7R", "X7S", "X7T", "X8R", "X8L",
    ]
    .into_iter()
    .find_map(|name| Some((upper.find(name)?, Dielectric::parse(name)?)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_state_the_dielectric_and_the_voltage() {
        // Each from a public parts list that also states both in words.
        for (number, dielectric, volts) in [
            ("GRM188R61E475KE15", X5r, 25.),
            ("GRM155R71H104KE14D", X7r, 50.),
            ("GRM1555C1H102JA01D", C0g, 50.),
            ("GRM32ER60J227ME05L", X5r, 6.3),
            ("C1608X5R1E106M080AC", X5r, 25.),
            ("C1005X6S1A105K050BC", X6s, 10.),
            ("C0402C102J4RACTU", X7r, 16.),
            ("CL10A106KP8NNNC", X5r, 10.),
            ("CC0402KRX7R7BB104", X7r, 16.),
        ] {
            assert_eq!(ceramic(number), (Some(dielectric), Some(volts)), "{number}");
        }
        for number in [
            "",
            "C",
            "100nF",
            "CC1206_10UF_25V",
            "GRM",
            "TPS5430DDA",
            "CL05",
            "C0402",
            "µ",
        ] {
            assert_eq!(ceramic(number), (None, None), "{number}");
        }
    }
}
