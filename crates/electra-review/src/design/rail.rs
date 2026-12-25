//! Which nets are supplies, and what their names say about their voltage.
use aequitas::systems::si::quantities::ElectricPotential;

/// Words that begin the name of a supply.
const PREFIXES: [&str; 17] = [
    "AVCC", "AVDD", "DVCC", "DVDD", "IOVDD", "VDDIO", "VCCIO", "VCC", "VDD", "VBUS", "VBAT",
    "VSYS", "VIN", "PWR", "VPP", "BATT", "VEE",
];
/// Words that can follow the voltage in the name of a supply. Others, as in `3V3_EN` or
/// `5V_PGOOD`, name a signal.
const SUFFIXES: [&str; 28] = [
    "", "A", "D", "F", "P", "IO", "AUX", "REG", "EXT", "SYS", "SW", "USB", "IN", "OUT", "STBY",
    "SB", "MCU", "RF", "ANA", "DIG", "CORE", "LDO", "BUCK", "ISO", "MAIN", "SENS", "VDD", "VCC",
];

/// Whether a net is a reference: node `0`, or a ground by its name.
pub(super) fn ground(name: &str) -> bool {
    let name = local(name);
    let word = |word: &str| {
        ["GND", "VSS", "EARTH", "CHASSIS"]
            .iter()
            .any(|ground| word.starts_with(ground) || word.ends_with(ground))
    };
    name == "0" || word(&name.to_ascii_uppercase())
}

/// Last part of a hierarchical name.
fn local(name: &str) -> &str {
    name.rsplit(['/', '.']).next().unwrap_or(name)
}

/// What a name says about a supply: `None` for a signal, and else the voltage if it holds one.
pub(super) fn supply(name: &str) -> Option<Option<ElectricPotential>> {
    // A decimal point can be in the number, so take the sheet path off by the slash alone.
    let name = name.rsplit('/').next().unwrap_or(name);
    let upper = name.to_ascii_uppercase();
    let signed = upper.starts_with(['+', '-']);
    let bare = upper.trim_start_matches(['+', '-']);
    if let Some(volts) = volts(bare) {
        let volts = if upper.starts_with('-') {
            -volts
        } else {
            volts
        };
        return Some(Some(ElectricPotential::from_base(volts)));
    }
    let mut rest = PREFIXES
        .iter()
        .filter_map(|prefix| bare.strip_prefix(prefix))
        .min_by_key(|rest| rest.len());
    if rest.is_none() && (upper.starts_with("P") || upper.starts_with("V")) {
        // `P12V` and `V3V3`.
        rest = Some(&bare[1..]).filter(|rest| volts(rest).is_some());
    }
    if let Some(rest) = rest {
        let rest = rest.trim_start_matches(['_', '-', '+']);
        if let Some(volts) = volts(rest) {
            return Some(Some(ElectricPotential::from_base(volts)));
        }
        // `VCC`, `VDDA`, `VCC_PLL`, but not `VBUS_DET` or `VIN_SENSE`.
        let known = SUFFIXES.contains(&rest) || rest.bytes().all(|b| b.is_ascii_digit());
        return (known || rest.contains("PLL")).then_some(None);
    }
    // `+5F` is a supply behind a filter. `+IN` and `-SENSE` are signals.
    (signed && bare.starts_with(|c: char| c.is_ascii_digit())).then_some(None)
}

/// Voltage at the front of a name such as `P3V3_CLK`, whose last word can name a supply for one
/// part of the board or a signal. Its parts have to tell.
pub(super) fn unsure(name: &str) -> Option<ElectricPotential> {
    let name = name.rsplit('/').next().unwrap_or(name);
    let (front, _) = name.rsplit_once('_')?;
    supply(front).flatten()
}

/// Whether the name of a pin is that of a supply input.
pub(crate) fn supply_pin(name: &str) -> bool {
    const NAMES: [&str; 16] = [
        "VCC", "VDD", "AVCC", "AVDD", "DVDD", "VCCIO", "VDDIO", "IOVDD", "VCCA", "VCCB", "VDDA",
        "VDDD", "VDDQ", "VCORE", "VCCINT", "VCCAUX",
    ];
    let upper = name.to_ascii_uppercase();
    let bare = upper.trim_end_matches(|c: char| c.is_ascii_digit() || c == '_');
    NAMES.contains(&bare)
}

/// Voltage in `3V3`, `3.3V`, `12V`, `1V8_IO` or `5VREG`.
fn volts(text: &str) -> Option<f64> {
    let at = text.find('V')?;
    let (whole, tail) = (&text[..at], &text[at + 1..]);
    let digits = tail.len() - tail.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let (part, suffix) = tail.split_at(digits);
    let suffix = suffix.trim_start_matches(['_', '-']);
    let plain = whole.bytes().all(|b| b.is_ascii_digit() || b == b'.');
    if whole.is_empty() || !plain || !SUFFIXES.contains(&suffix) {
        return None;
    }
    let number = if part.is_empty() {
        whole.to_owned()
    } else if whole.contains('.') {
        return None;
    } else {
        format!("{whole}.{part}")
    };
    // Beyond a kilovolt a name is more likely a part number.
    number.parse().ok().filter(|v| (0.3..=1000.).contains(v))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn supplies_are_known_by_their_names() {
        let volts = |name| supply(name).flatten().map(ElectricPotential::into_base);
        for (name, value) in [
            ("+3V3", 3.3),
            ("+3.3V", 3.3),
            ("3V3", 3.3),
            ("P12V", 12.),
            ("P1V8", 1.8),
            ("5VREG", 5.),
            ("+5V", 5.),
            ("-12V", -12.),
            ("+12VA", 12.),
            ("+1V8_IO", 1.8),
            ("VDD_3V3", 3.3),
            ("VCC3V3", 3.3),
            ("Power/+1.2V", 1.2),
        ] {
            assert_eq!(volts(name), Some(value), "{name}");
        }
        for name in [
            "VCC", "VDD", "VDDA", "+BATT", "VBUS", "USB/VBUS", "+5F", "VCC_PLL", "VDD2",
        ] {
            assert_eq!(supply(name), Some(None), "{name}");
        }
        for name in [
            "3V3_EN",
            "5V_PGOOD",
            "VBUS_DET",
            "SDA",
            "PWR_LED",
            "LED5",
            "N5",
            "V_REF",
            "D+",
            "D-",
            "+",
            "USB_D+",
            "V",
            "P0.13",
            "-",
            "VIN_SENSE",
            "+IN",
            "12-V7",
            "PA1",
        ] {
            assert_eq!(supply(name), None, "{name}");
        }
    }

    #[test]
    fn grounds_are_known_by_their_names() {
        for name in [
            "0",
            "GND",
            "AGND",
            "GNDA",
            "Sheet/DGND",
            "VSS",
            "VSSA",
            "PGND",
            "GND_ISO",
            "GNDPLL",
        ] {
            assert!(ground(name), "{name}");
        }
        for name in ["GROUNDHOG_CS", "SDA", "VCC", "N0"] {
            assert!(!ground(name), "{name}");
        }
    }
}
