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
