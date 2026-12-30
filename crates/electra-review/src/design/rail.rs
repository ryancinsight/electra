//! Which nets are supplies, and what their names say about their voltage.
use aequitas::systems::si::quantities::ElectricPotential;

/// Words that begin the name of a supply.
const PREFIXES: [&str; 16] = [
    "AVCC", "AVDD", "DVCC", "DVDD", "IOVDD", "VDDIO", "VCCIO", "VCC", "VDD", "VBUS", "VBAT",
    "VSYS", "VIN", "VPP", "BATT", "VEE",
];
/// Words that can follow the voltage or the prefix in the name of a supply. Others, as in
/// `3V3_EN`, `5V_PGOOD` or `3V3_SW`, name a signal or the switch node of a converter.
const SUFFIXES: [&str; 25] = [
    "", "A", "D", "F", "IO", "AUX", "REG", "EXT", "SYS", "USB", "IN", "OUT", "STBY", "SB", "MCU",
    "RF", "ANA", "DIG", "CORE", "LDO", "BUCK", "ISO", "MAIN", "VDD", "VCC",
];

/// Last sheet of a hierarchical name.
fn local(name: &str) -> &str {
    name.rsplit('/').next().unwrap_or(name)
}

/// Whether a net is a reference: node `0` of the netlist, or a ground by its name.
pub(crate) fn ground(name: &str) -> bool {
    let upper = local(name).to_ascii_uppercase();
    let words: Vec<&str> = upper.split(|c: char| !c.is_ascii_alphanumeric()).collect();
    // `GND_SENSE` and `GND_DET` read a ground.
    let reads = [
        "SENSE", "SNS", "DET", "EN", "FB", "LIFT", "OK", "SW", "FAULT", "FLT", "TEMP", "CTRL",
        "MON", "ALERT",
    ];
    let reference = |word: &&str| {
        let front = ["GND", "VSS"].iter().any(|front| word.starts_with(front));
        front && word.len() <= 6
            || word.ends_with("GND") && word.len() <= 7
            || ["EARTH", "CHASSIS", "GROUND", "0V"].contains(word)
    };
    name == "0" || words.iter().any(reference) && !words.iter().any(|word| reads.contains(word))
}

/// What a name says about a supply: `None` for a signal, and else the voltage if it holds one.
pub(super) fn supply(name: &str) -> Option<Option<ElectricPotential>> {
    let upper = local(name).to_ascii_uppercase();
    // `24V-` is mostly the return of `24V+`, and nothing says which of them is a ground.
    if upper.ends_with('-') {
        return None;
    }
    let sign = if upper.starts_with('-') { -1. } else { 1. };
    let signed = upper.starts_with(['+', '-']);
    let bare = if signed { &upper[1..] } else { upper.as_str() };
    let known = |volts: f64| Some(Some(ElectricPotential::from_base(volts)));
    if let Some(volts) = volts(bare) {
        return known(sign * volts);
    }
    if signed {
        // `+5.0` and `+12` are supplies. `+5F` is one behind a filter. `+IN` and `+3V3_EN` are signals.
        if let Some(volts) = plain(bare) {
            return known(sign * volts);
        }
        return if bare.starts_with(|c: char| c.is_ascii_digit()) {
            let num_len = bare.len()
                - bare
                    .trim_start_matches(|c: char| c.is_ascii_digit() || c == '.')
                    .len();
            let (num, rest) = bare.split_at(num_len);
            let suffix = rest.strip_prefix(['_', '-']).unwrap_or(rest);
            (plain(num).is_some() && SUFFIXES[1..].contains(&suffix)).then_some(None)
        } else {
            // `-VCC_5V` and `-V12V`.
            supply(bare).map(|volts| volts.map(|volts| if sign < 0. { -volts } else { volts }))
        };
    }
    let front = PREFIXES
        .iter()
        .filter(|prefix| bare.starts_with(*prefix))
        .max_by_key(|prefix| prefix.len());
    let Some(front) = front else {
        // `P12V` and `V3V3`.
        let rest = bare.strip_prefix(['P', 'V'])?;
        return volts(rest).and_then(known);
    };
    let rest = &bare[front.len()..];
    let tail = rest.strip_prefix('_').unwrap_or(rest);
    if let Some(minus) = tail.strip_prefix('-') {
        // `VEE-5V` and `VCC_-5V` are negative. In `VDD-3V3` the hyphen can be a separator.
        let volts = volts(minus).or_else(|| plain(minus))?;
        let negative = *front == "VEE" || rest.starts_with('_');
        return if negative { known(-volts) } else { Some(None) };
    }
    if let Some(volts) = volts(tail.strip_prefix('+').unwrap_or(tail)) {
        return if *front == "VEE" {
            Some(None)
        } else {
            known(volts)
        };
    }
    if let Some(volts) = tail.contains('.').then(|| plain(tail)).flatten() {
        return if *front == "VEE" {
            Some(None)
        } else {
            known(volts)
        };
    }
    // `VCC`, `VDDA`, `VDD2` and `VCC_PSPLL`, but not `VBUS_DET`, `VIN+` or `VCC_PLL_EN`.
    let last = tail.rsplit('_').next().unwrap_or(tail);
    let index = tail.bytes().all(|b| b.is_ascii_digit());
    (rest.is_empty()
        || !tail.is_empty() && index
        || SUFFIXES[1..].contains(&tail)
        || last.ends_with("PLL"))
    .then_some(None)
}

/// Voltage at the front of a name such as `P3V3_CLK`, whose last word can name a supply for one
/// part of the board or a signal. Its parts have to tell.
pub(super) fn unsure(name: &str) -> Option<ElectricPotential> {
    let (front, _) = local(name).rsplit_once('_')?;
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

/// Whether the name of a pin is mostly that of a supply input, but not always.
pub(crate) fn input_pin(name: &str) -> bool {
    const NAMES: [&str; 14] = [
        "VIN", "PVIN", "AVIN", "VBUS", "VM", "VMOT", "VMOTOR", "VS", "VIO", "VBB", "VP", "VSUP",
        "VDDH", "V+",
    ];
    let bare = name.trim_end_matches(|c: char| c.is_ascii_digit() || c == '_');
    NAMES.iter().any(|known| bare.eq_ignore_ascii_case(known))
}

/// Whether a pin of a converter switches between its supply and ground.
pub(crate) fn switch_pin(name: &str) -> bool {
    // `SW1` and `SW_2` are pins of one converter with several outputs.
    let bare = name.trim_end_matches(|c: char| c.is_ascii_digit() || c == '_');
    let known = ["SW", "LX", "PH", "PHASE", "VSW", "SWITCH"];
    known.iter().any(|switch| bare.eq_ignore_ascii_case(switch))
}

/// A plain number of volts. Beyond a kilovolt a name is more likely a part number.
fn plain(text: &str) -> Option<f64> {
    let digits = text.bytes().all(|b| b.is_ascii_digit() || b == b'.');
    let value = digits.then(|| text.parse().ok())??;
    (0.3..=1000.).contains(&value).then_some(value)
}

/// Voltage in `3V3`, `3.3V`, `12V`, `1V8_IO` or `5VREG`.
fn volts(text: &str) -> Option<f64> {
    let at = text.find('V')?;
    let (whole, tail) = (&text[..at], &text[at + 1..]);
    let digits = tail.len() - tail.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let (part, suffix) = tail.split_at(digits);
    let suffix = suffix.strip_prefix(['_', '-']).unwrap_or(suffix);
    if whole.is_empty() || !SUFFIXES.contains(&suffix) {
        return None;
    }
    if part.is_empty() {
        return plain(whole);
    }
    if whole.contains('.') {
        return None;
    }
    plain(&format!("{whole}.{part}"))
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
            ("+5.0", 5.),
            ("+12", 12.),
            ("-12V", -12.),
            ("+12VA", 12.),
            ("+1V8_IO", 1.8),
            ("VDD_3V3", 3.3),
            ("VCC3V3", 3.3),
            ("VCC_5.0", 5.),
            ("VEE_-5V", -5.),
            ("VEE-5V", -5.),
            ("VCC_-5V", -5.),
            ("-VCC_5V", -5.),
            ("-V12V", -12.),
            ("Power/+1.2V", 1.2),
        ] {
            assert_eq!(volts(name), Some(value), "{name}");
        }
        for name in [
            "VCC",
            "VDD",
            "VDDA",
            "+BATT",
            "VBUS",
            "USB/VBUS",
            "+5F",
            "+5_AUX",
            "-5A",
            "VCC_PLL",
            "VCC_PSPLL",
            "VDD2",
            "VEE",
            "VEE_5V",
            "VDD-3V3",
            "+VCC",
            "VDD_CORE",
        ] {
            assert_eq!(supply(name), Some(None), "{name}");
        }
        for name in [
            "3V3_EN",
            "5V_PGOOD",
            "3V3_SW",
            "+3V3_EN",
            "+5V_PGOOD",
            "+3V3_SW",
            "+12V_FAULT",
            "-5V_EN",
            "+5_EN",
            "+0.01F",
            "+10000F",
            "VBUS_DET",
            "SDA",
            "PWR_LED",
            "PWR_SW",
            "LED5",
            "N5",
            "V_REF",
            "D+",
            "D-",
            "+",
            "USB_D+",
            "V",
            "P0.13",
            "P1.0",
            "-",
            "+IN",
            "VIN+",
            "24V-",
            "12V-",
            "VIN-",
            "VIN_P",
            "VIN_SENSE",
            "VCC_PLL_EN",
            "12-V7",
            "PA1",
            "SPI1.0",
            "VBATTERY_OK",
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
            "0V",
            "GROUND",
            "Ethernet/VSS",
            "gnd",
        ] {
            assert!(ground(name), "{name}");
        }
        for name in [
            "GROUNDHOG_CS",
            "SDA",
            "VCC",
            "N0",
            "P0.0",
            "P1.0",
            "GPIO1.0",
            "SPI1.0",
            "+5.0",
            "VCC_5.0",
            "Sheet/0",
            "GND_SENSE",
            "GND_FAULT",
            "CHASSIS_TEMP",
            "D0",
            "10V",
        ] {
            assert!(!ground(name), "{name}");
        }
    }
}
