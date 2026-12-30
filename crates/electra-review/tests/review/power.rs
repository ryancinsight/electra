//! Power circuits that are compared with their alternatives.
use crate::sheet::Sheet;
use electra_review::{Basis, Finding, Level, Verdict};

/// Linear regulator from 12 V to 5 V.
fn regulator() -> Sheet {
    Sheet::default().part(
        "U1",
        "LM7805",
        &[],
        &[
            ("1", "V_{IN}", "+12V"),
            ("2", "GND", "GND"),
            ("3", "V_{OUT}", "+5V"),
        ],
    )
}

fn gain(finding: &Finding, at: usize) -> [f64; 2] {
    [
        finding.gains[at].before.value(),
        finding.gains[at].after.value(),
    ]
}

#[test]
fn a_hot_linear_regulator_is_compared_with_a_converter() {
    let rule = "linear-regulator-loss";
    let found = regulator().check(rule, "net +5V current 0.5A");
    assert_eq!(
        (found[0].level, found[0].verdict),
        (Level::Warning, Verdict::Review)
    );
    // 7 V at half an ampere.
    let [before, after] = gain(&found[0], 0);
    assert!(
        (before - 3.5).abs() < 1e-9 && (0.05..0.5).contains(&after),
        "{after}"
    );
    let [low, high] = gain(&found[0], 1);
    assert!(
        (low - 5. / 12.).abs() < 1e-9 && high > 0.85 && high < 0.98,
        "{high}"
    );
    assert!((high - 2.5 / (2.5 + after)).abs() < 1e-9);
    // 20 mA are not worth a change.
    assert!(regulator().check(rule, "net +5V current 20mA").is_empty());
    // Close to its output a regulator does as well.
    assert!(
        regulator()
            .check(rule, "net +12V voltage 6V\nnet +5V current 0.5A")
            .is_empty()
    );
}

#[test]
fn a_missing_current_is_asked_for_with_the_one_that_matters() {
    let found = regulator().check("linear-regulator-loss", "");
    assert_eq!(found[0].verdict, Verdict::Open);
    assert!(
        found[0].advice.contains("`net +5V current 0.5A`"),
        "{}",
        found[0].advice
    );
    // 0.5 W / 7 V.
    assert!((found[0].evidence[0].value.unwrap().value() - 0.5 / 7.).abs() < 1e-12);
}

#[test]
fn an_analog_load_is_named() {
    let sheet = regulator().part(
        "U2",
        "ADC",
        &[],
        &[("1", "AVDD", "+5V"), ("2", "AVDD", "+5V")],
    );
    let found = sheet.check("linear-regulator-loss", "net +5V current 0.5A");
    assert!(
        found[0].message.ends_with("analog supply pin of U2."),
        "{}",
        found[0].message
    );
}

#[test]
fn a_part_that_is_no_linear_regulator_stays_out() {
    let rule = "linear-regulator-loss";
    let part = |value, extra: (&str, &str, &str)| {
        Sheet::default()
            .part(
                "U1",
                value,
                &[],
                &[("1", "VIN", "+12V"), ("3", "VOUT", "+5V"), extra],
            )
            .check(rule, "net +5V current 1A")
            .len()
    };
    assert_eq!(part("AP2112K-5.0", ("5", "EN", "+12V")), 1);
    assert_eq!(part("LMZ31704", ("5", "EN", "+12V")), 0);
    // The name begins like that of a linear part, and the pins say otherwise.
    assert_eq!(part("TPS7A", ("5", "SW", "X")), 0);
}

/// Step-down converter from 12 V with a diode.
fn buck(output: &str) -> Sheet {
    Sheet::default()
        .part(
            "U1",
            "TPS54331",
            &[],
            &[("2", "VIN", "+12V"), ("8", "PH", "SW"), ("7", "GND", "GND")],
        )
        .part("D1", "B340A", &[], &[("1", "K", "SW"), ("2", "A", "GND")])
        .two("L1", "6.8uH", "L_Coil", ["SW", output])
}

#[test]
fn a_diode_in_a_converter_is_compared_with_a_transistor() {
    let rule = "diode-rectifier";
    let found = buck("+1V5").check(rule, "net +1V5 current 3A\npart U1 frequency 570kHz");
    let [before, after] = gain(&found[0], 0);
    assert!(before - after > 0.2, "{before} {after}");
    assert_eq!(found[0].parts, ["D1", "L1", "U1"]);
    let basis = |what: &str| {
        &found[0]
            .evidence
            .iter()
            .find(|fact| fact.what == what)
            .unwrap()
            .basis
    };
    assert_eq!(*basis("switching frequency"), Basis::Conditions);
    assert_eq!(*basis("inductance"), Basis::Schematic);
    assert!(matches!(
        basis("forward voltage of the diode"),
        Basis::Assumed(_)
    ));
    // The diode carries 3 A for 7/8 of the time, at about 0.5 V.
    assert!(
        found[0].message.contains("1.2") || found[0].message.contains("1.3"),
        "{}",
        found[0].message
    );
    // With an output close to the input it conducts for a small part of the time.
    let near = buck("+9V").check(rule, "net +9V current 0.5A");
    assert!(near.is_empty(), "{near:?}");
}

#[test]
fn a_step_up_converter_is_known_by_its_diode() {
    let boost = Sheet::default()
        .part(
            "U1",
            "LT1373",
            &[],
            &[("5", "VIN", "+5V"), ("8", "VSW", "SW")],
        )
        .part(
            "D1",
            "MBRS130",
            &[],
            &[("1", "K", "+12V"), ("2", "A", "SW")],
        )
        .two("L1", "22uH", "L_Coil", ["+5V", "SW"]);
    let found = boost.check("diode-rectifier", "net +12V current 1A");
    // The whole load passes the diode, at a bit more than 0.35 V.
    let [before, after] = gain(&found[0], 0);
    assert!(before - after > 0.2, "{before} {after}");
    assert_eq!(found[0].nets, ["+5V", "+12V"]);
}

#[test]
fn a_converter_with_unknown_voltages_asks_for_them() {
    let sheet = Sheet::default()
        .part(
            "U1",
            "TPS54331",
            &[],
            &[("2", "VIN", "RAW"), ("8", "PH", "SW")],
        )
        .part("D1", "B340A", &[], &[("1", "K", "SW"), ("2", "A", "GND")])
        .two("L1", "6.8uH", "L_Coil", ["SW", "+5V"]);
    let found = sheet.check("diode-rectifier", "");
    assert_eq!(found[0].verdict, Verdict::Open);
    let advice = &found[0].advice;
    assert!(
        advice.contains("`net RAW voltage 12V`, `net +5V current 0.5A`"),
        "{advice}"
    );
    // A diode that emits or clamps is no rectifier of a supply.
    let clamp = Sheet::default()
        .part(
            "U1",
            "MCU",
            &[],
            &[("1", "VDD", "+3V3"), ("2", "PA1", "IN")],
        )
        .part("D1", "BAT54", &[], &[("1", "K", "+3V3"), ("2", "A", "IN")]);
    assert!(clamp.check("diode-rectifier", "").is_empty());
    assert!(clamp.check("series-diode", "").is_empty());
}

/// Schottky diode between a plug and the supply.
fn protected(value: &str) -> Sheet {
    Sheet::default()
        .part("J1", "Power", &[], &[("1", "~", "PLUG"), ("2", "~", "GND")])
        .part("D1", value, &[], &[("1", "K", "+12V"), ("2", "A", "PLUG")])
}

#[test]
fn a_diode_in_a_supply_is_compared_with_an_ideal_one() {
    let rule = "series-diode";
    let conditions = "net +12V current 10A\npart D1 drop 0.465V";
    let found = protected("STPS20M60").check(rule, conditions);
    // The two numbers that TI SLVAE57 gives for 10 A.
    let [before, after] = gain(&found[0], 0);
    assert!((before - 4.65).abs() < 1e-9 && (after - 0.35).abs() < 1e-9);
    assert_eq!(found[0].level, Level::Warning);
    assert!(
        protected("SS34")
            .check(rule, "net +12V current 0.1A")
            .is_empty()
    );
    assert_eq!(protected("SS34").check(rule, "")[0].verdict, Verdict::Open);
    for value in ["LED red", "SMBJ12A", "D_TVS", "BZX84C5V1"] {
        assert!(protected(value).check(rule, "").is_empty(), "{value}");
    }
}

/// Parts of a rule's findings.
fn parts(sheet: &Sheet, rule: &str, conditions: &str) -> Vec<Vec<String>> {
    let found = sheet.check(rule, conditions);
    found.into_iter().map(|finding| finding.parts).collect()
}

#[test]
fn a_diode_that_carries_no_supply_is_left_alone() {
    let rule = "series-diode";
    let with = |sheet: Sheet, value: &str, anode: &str, cathode: &str| {
        let pins = [("1", "K", cathode), ("2", "A", anode)];
        sheet.part("D1", value, &[], &pins)
    };
    // Over a regulator it conducts only when the input falls, also without voltages in the names.
    let over = with(regulator(), "1N4007", "+5V", "+12V");
    assert!(over.check(rule, "net +12V current 1A").is_empty());
    let pins = [("1", "ADJ", "ADJ"), ("2", "VO", "VOUT"), ("3", "VI", "VCC")];
    let adjustable = Sheet::default().part("U1", "LM317", &[], &pins);
    let over = with(adjustable, "1N4007", "VDD", "VCC");
    let named = over.check(rule, "net VCC current 1A").len();
    let pins = [("1", "ADJ", "ADJ"), ("2", "VO", "VDD"), ("3", "VI", "VCC")];
    let adjustable = Sheet::default().part("U1", "LM317", &[], &pins);
    let back = with(adjustable, "1N4007", "VDD", "VCC");
    assert_eq!(
        (named, back.check(rule, "net VCC current 1A").len()),
        (1, 0)
    );
    // It takes over the current of a coil outside of the board.
    let load = Sheet::default()
        .part(
            "J1",
            "Valve",
            &[],
            &[("1", "~", "+24V"), ("2", "~", "DRAIN")],
        )
        .part(
            "Q1",
            "AO3400",
            &[],
            &[("1", "G", "G1"), ("2", "S", "GND"), ("3", "D", "DRAIN")],
        );
    let wheel = with(load, "SS34", "DRAIN", "+24V");
    assert!(wheel.check(rule, "net +24V current 3A").is_empty());
    // Another part joins the same nets.
    let pmos = [("1", "G", "G1"), ("2", "S", "+12V"), ("3", "D", "PLUG")];
    let ends = [("1", "~", "+12V"), ("2", "~", "PLUG")];
    let regulator = [
        ("1", "IN", "+12V"),
        ("2", "GND", "GND"),
        ("3", "OUT", "PLUG"),
    ];
    let current = "net +12V current 5A";
    assert_eq!(protected("SS54").check(rule, current).len(), 1);
    for (reference, value, pins) in [
        ("Q1", "AO4407", &pmos[..]),
        ("JP1", "Jumper", &ends[..]),
        ("R1", "0R", &ends[..]),
        ("U1", "TLE4275", &regulator[..]),
    ] {
        let sheet = protected("SS54").part(reference, value, &[], pins);
        assert!(sheet.check(rule, current).is_empty(), "{reference}");
    }
    // The gate of a transistor that parts another supply carries none, and neither does a
    // capacitor across the diode.
    let other = [("1", "G", "VBUS"), ("2", "S", "+12V"), ("3", "D", "VBAT")];
    let usb = with(Sheet::default(), "SS54", "VBUS", "+12V");
    let sheet = usb.part("Q1", "AO3407", &[], &other);
    assert_eq!(sheet.check(rule, current).len(), 1);
    let sheet = protected("SS54").part("C1", "1n", &[], &ends);
    assert_eq!(sheet.check(rule, current).len(), 1);
    // A line between two plugs only passes the board.
    let line = Sheet::default()
        .part("J1", "A", &[], &[("1", "~", "LINE")])
        .part("J2", "B", &[], &[("1", "~", "LINE")]);
    let line = with(line, "BAT54", "LINE", "+3V3");
    assert!(line.check(rule, "net +3V3 current 1A").is_empty());
    // It holds a signal from a connector.
    let signal = Sheet::default()
        .part("J1", "Sensor", &[], &[("1", "~", "SENSE")])
        .part("U1", "MCU", &[], &[("1", "PA1", "SENSE")]);
    let clamp = with(signal, "BAT54", "SENSE", "+3V3");
    assert!(clamp.check(rule, "net +3V3 current 1A").is_empty());
}

#[test]
fn only_a_stated_current_of_the_fed_supply_counts() {
    let rule = "series-diode";
    // Two in parallel share it.
    let pins = [("1", "K", "+12V"), ("2", "A", "PLUG")];
    let twice = protected("SS34").part("D2", "SS34", &[], &pins);
    assert!(twice.check(rule, "net +12V current 6A").is_empty());
    // That of the net before it can go to other places.
    let sheet = Sheet::default().part("D1", "SS34", &[], &[("1", "K", "VSYS"), ("2", "A", "VBUS")]);
    let asked = sheet.check(rule, "net VBUS current 2A");
    assert_eq!(asked[0].verdict, Verdict::Open);
    assert!(
        asked[0].advice.contains("net VSYS current"),
        "{}",
        asked[0].advice
    );
    // One of two sources feeds at a time.
    let other = [("1", "K", "+12V"), ("2", "A", "VBAT")];
    let either = protected("SS34").part("D2", "SS34", &[], &other);
    let found = either.check(rule, "net +12V current 2A");
    assert_eq!(found.len(), 2);
    assert!(
        found[0].message.contains("while it feeds it"),
        "{}",
        found[0].message
    );
}

#[test]
fn a_synchronous_transistor_beside_the_diode_is_seen() {
    let rule = "diode-rectifier";
    let sheet = |low: [&str; 2]| {
        let pins = [("1", "G", "LG"), ("2", "S", low[1]), ("3", "D", low[0])];
        buck("+5V").part("Q2", "AO4406", &[], &pins)
    };
    let current = "net +5V current 5A";
    assert!(sheet(["SW", "GND"]).check(rule, current).is_empty());
    let found = sheet(["X", "GND"]).check(rule, current);
    assert_eq!(found.len(), 1);
    // A resistor below it senses the current.
    assert!(sheet(["SW", "CS"]).check(rule, current).is_empty());
    // The control switch outside joins the input.
    let high = [("1", "G", "HG"), ("2", "S", "SW"), ("3", "D", "+12V")];
    let outside = buck("+5V").part("Q1", "AO4406", &[], &high);
    assert_eq!(outside.check(rule, current).len(), 1);
    // The inside of the circuit is not in the drawing.
    assert!(found[0].evidence.iter().any(|fact| fact.value.is_none()));
    let asked = buck("+5V").check(rule, "");
    assert!(
        asked[0].message.contains("the schematic shows no"),
        "{}",
        asked[0].message
    );
}

#[test]
fn the_input_of_a_converter_is_the_pin_with_the_surest_name() {
    let rule = "diode-rectifier";
    let pins = [("7", "VCC", "+9V"), ("8", "VIN", "+48V"), ("1", "SW", "SW")];
    let sheet = Sheet::default()
        .part("U1", "LM5576", &[], &pins)
        .part("D1", "B560C", &[], &[("1", "K", "SW"), ("2", "A", "GND")])
        .two("L1", "33uH", "L_Coil", ["SW", "+5V"]);
    let found = sheet.check(rule, "net +5V current 3A");
    assert_eq!(found[0].evidence[0].value.unwrap().value(), 48.);
}

#[test]
fn a_switch_on_the_low_side_is_no_step_up_converter() {
    let pins = [("1", "SW", "SW"), ("5", "VIN", "+24V")];
    let sheet = Sheet::default()
        .part("U1", "PT4115", &[], &pins)
        .part("D1", "SS24", &[], &[("1", "K", "+24V"), ("2", "A", "SW")])
        .two("L1", "47uH", "L_Coil", ["LEDN", "SW"]);
    let conditions = "net +24V current 1A\nnet LEDN voltage 14";
    assert!(sheet.check("diode-rectifier", conditions).is_empty());
    // Its supply pin can have a name that is not known.
    let pins = [("1", "SW", "SW"), ("5", "VBAT", "+24V")];
    let sheet = Sheet::default()
        .part("U1", "CAT4201", &[], &pins)
        .part("D1", "SS24", &[], &[("1", "K", "+24V"), ("2", "A", "SW")])
        .two("L1", "22uH", "L_Coil", ["LEDN", "SW"]);
    assert!(sheet.check("diode-rectifier", conditions).is_empty());
}

#[test]
fn an_unknown_coil_suits_the_stated_frequency() {
    let pins = [("2", "VIN", "+24V"), ("8", "PH", "SW")];
    let sheet = Sheet::default()
        .part("U1", "LM2576", &[], &pins)
        .part("D1", "SB540", &[], &[("1", "K", "SW"), ("2", "A", "GND")])
        .two("L1", "COIL", "L_Coil", ["SW", "+5V"]);
    let found = sheet.check(
        "diode-rectifier",
        "net +5V current 3A\npart U1 frequency 52kHz",
    );
    // 5 V (1 - 5/24) / (0.3 x 3 A x 52 kHz).
    let fact = found[0]
        .evidence
        .iter()
        .find(|fact| fact.what == "inductance");
    let henry = fact.unwrap().value.unwrap().value();
    assert!((henry - 84.58e-6).abs() < 0.01e-6, "{henry}");
    let [before, after] = gain(&found[0], 0);
    assert!(
        (before - 1.773).abs() < 0.01 && (after - 1.106).abs() < 0.01,
        "{before} {after}"
    );
}

#[test]
fn the_current_that_matters_follows_from_the_same_diode() {
    let ampere = |finding: &Finding| finding.evidence[0].value.unwrap().value();
    let at = |value| {
        let found = protected(value).check("series-diode", "");
        assert!(matches!(found[0].evidence[0].basis, Basis::Assumed(_)));
        ampere(&found[0])
    };
    // 0.35 I + 0.05 I² = 0.5 and 0.75 I + 0.05 I² = 0.5.
    let root = |onset: f64| ((onset * onset + 0.1_f64).sqrt() - onset) / 0.1;
    assert!((at("SS34") - root(0.35)).abs() < 1e-9 && (at("1N4007") - root(0.75)).abs() < 1e-9);
    // With this current the rule reports that heat.
    let conditions = format!("net +12V current {}A", at("SS34"));
    let found = protected("SS34").check("series-diode", &conditions);
    assert!((gain(&found[0], 0)[0] - 0.5).abs() < 1e-6);
    let stated = protected("SS34").check("series-diode", "part D1 drop 0.5V");
    assert_eq!(
        (ampere(&stated[0]), &stated[0].evidence[0].basis),
        (1., &Basis::Calculated)
    );
}

#[test]
fn the_name_of_a_maker_makes_no_linear_regulator() {
    let rule = "linear-regulator-loss";
    let pins = [("1", "VIN", "+12V"), ("3", "VOUT", "+3V3")];
    let part = |library, value| {
        let sheet = Sheet::default().draw(library).part("U1", value, &[], &pins);
        parts(&sheet, rule, "net +3V3 current 2A").len()
    };
    assert_eq!(part("Linear_Technology:LTM8063", "LTM8063"), 0);
    assert_eq!(part("Lib:78SR", "78SR-3.3"), 0);
    assert_eq!(part("Regulator_Linear:X", "X"), 1);
    assert_eq!(part("Lib:X", "78M33"), 1);
    // Two regulators on one output share its current.
    let twice = Sheet::default()
        .part("U1", "78M33", &[], &pins)
        .part("U2", "78M33", &[], &pins);
    assert!(twice.check(rule, "net +3V3 current 2A").is_empty());
}

#[test]
fn every_part_of_the_alternative_is_in_the_evidence() {
    let found = regulator().check("linear-regulator-loss", "net +5V current 0.5A");
    let [_, after] = gain(&found[0], 0);
    let fact = found[0].evidence.last().unwrap();
    assert_eq!(fact.value.unwrap().value(), after);
    let Basis::Assumed(why) = fact.basis else {
        panic!("{fact:?}")
    };
    for part in [
        "120 mΩ",
        "above 3 A",
        "5 V",
        "10 ns",
        "20 ns",
        "0.7 V",
        "2 %",
        "1 mA",
    ] {
        assert!(why.contains(part), "{part}");
    }
}

#[test]
fn a_part_that_is_not_there_is_named() {
    let conditions = "part U7 frequency 1MHz\npart U1 frequency 1MHz"
        .parse()
        .unwrap();
    let report = electra_review::review(&buck("+5V").design(), &conditions);
    assert_eq!(report.unknown_parts, ["U7"]);
    let mut sarif = Vec::new();
    report.write_sarif("a.kicad_sch", &mut sarif).unwrap();
    assert!(
        String::from_utf8(sarif)
            .unwrap()
            .contains("name the part U7")
    );
}

/// R7-15 (#369): `diode-rectifier` must not emit spurious positive-rail findings on negative rails
/// such as `-12 V -> -5 V`.
#[test]
fn r7_15_rectifier_skips_negative_rails() {
    let neg_buck = Sheet::default()
        .part(
            "U1",
            "LM2596",
            &[],
            &[
                ("1", "VIN", "-12V"),
                ("2", "OUT", "SW"),
                ("3", "GND", "GND"),
            ],
        )
        .part("D1", "SS34", &[], &[("1", "K", "SW"), ("2", "A", "GND")])
        .part("L1", "33u", &[], &[("1", "~", "SW"), ("2", "~", "-5V")]);
    let found = neg_buck.check("diode-rectifier", "net -5V current 2A");
    assert!(
        found.is_empty(),
        "negative-rail stage must not trigger positive-rail rectifier finding: {found:?}"
    );
}
