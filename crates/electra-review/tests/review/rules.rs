//! Every rule on a design that has its pattern, and on ones that look alike and are right.

use crate::sheet::Sheet;
use electra_review::{Basis, Level, Verdict};

const R0402: &str = "Resistor_SMD:R_0402_1005Metric";
const R0603: &str = "Resistor_SMD:R_0603_1608Metric";
const C0402: &str = "Capacitor_SMD:C_0402_1005Metric";
const C0805: &str = "Capacitor_SMD:C_0805_2012Metric";
const TANTALUM: &str = "Capacitor_Tantalum_SMD:CP_EIA-3216-18_Kemet-A";

fn sheet() -> Sheet {
    Sheet::default()
}

#[test]
fn a_capacitor_near_its_rating_is_found_by_the_chosen_profile() {
    let on = |value, footprint, net| sheet().two("C1", value, footprint, [net, "GND"]);
    let rule = "capacitor-voltage";
    // 12 V on 16 V is 75 %: within the industrial limit and beyond that of NASA.
    let mild = on("10uF 16V X7R", C0805, "+12V");
    assert!(mild.check(rule, "").is_empty());
    let found = mild.check(rule, "profile nasa");
    assert_eq!(
        (found[0].level, found[0].verdict),
        (Level::Warning, Verdict::Found)
    );
    assert!(found[0].advice.contains("25 V"), "{}", found[0].advice);
    assert_eq!(found[0].gains[0].after.to_string(), "48 %");
    // Above the rating it is an error with any profile, also one without a limit.
    for profile in ["", "profile nasa", "profile ecss"] {
        let found = on("10uF 10V", C0805, "+12V").check(rule, profile);
        assert_eq!(found[0].level, Level::Error, "{profile}");
    }
    // Solid tantalum has half.
    assert_eq!(on("10uF 16V", TANTALUM, "+12V").check(rule, "").len(), 1);
    // The conditions go before the name, and without a voltage nothing is known.
    assert!(
        on("10uF 16V", TANTALUM, "+12V")
            .check(rule, "net +12V voltage 5")
            .is_empty()
    );
    assert!(on("10uF 6V3", C0805, "VCC").check(rule, "").is_empty());
    let found = on("10uF 6V3", C0805, "VCC").check(rule, "net vcc voltage 4.5..5.5V");
    assert_eq!(found[0].evidence[0].basis, Basis::Conditions);
    // Between two supplies the difference counts.
    let bridge = sheet().two("C1", "1uF 16V", C0805, ["+12V", "-12V"]);
    assert_eq!(bridge.check(rule, "")[0].level, Level::Error);
}

#[test]
fn a_capacitor_that_is_not_fitted_has_no_stress() {
    for value in ["10uF 6V3 DNP", "NA(10uF/6.3V)", "10uF/6.3V/DNF"] {
        let absent = sheet().two("C1", value, C0805, ["+12V", "GND"]);
        assert!(absent.check("capacitor-voltage", "").is_empty(), "{value}");
    }
}

#[test]
fn a_hot_resistor_is_found() {
    let rule = "resistor-load";
    let on = |value, footprint| sheet().two("R1", value, footprint, ["+12V", "GND"]);
    // 144 V² / 1 kΩ = 144 mW, above the 100 mW that are usual for 0603.
    let found = on("1k", R0603).check(rule, "");
    assert_eq!(
        (found[0].level, found[0].verdict),
        (Level::Error, Verdict::Review)
    );
    assert_eq!(found[0].evidence[1].value.to_string(), "144 mW");
    assert!(on("10k", R0603).check(rule, "").is_empty());
    assert!(on("1k 0.25W", R0603).check(rule, "").is_empty());
    let stated = on("1k 0.15W", R0603).check(rule, "");
    assert_eq!(
        (stated[0].level, stated[0].verdict),
        (Level::Warning, Verdict::Found)
    );
    // The voltage alone can be too much for a small part.
    let high = sheet().two("R1", "1M", R0402, ["HV", "GND"]);
    let found = high.check(rule, "net HV voltage 100");
    assert!(
        found[0].advice.contains("two in series"),
        "{}",
        found[0].advice
    );
}

#[test]
fn the_curve_of_a_class_2_ceramic_is_asked_for() {
    let rule = "capacitor-bias";
    let on = |value| {
        sheet()
            .two("C1", value, C0402, ["+3V3", "GND"])
            .check(rule, "")
    };
    assert_eq!(on("4.7uF 6.3V X5R")[0].verdict, Verdict::Open);
    assert!(on("4.7uF 16V X5R").is_empty());
    assert!(on("4.7uF 6.3V C0G").is_empty());
    assert!(on("100nF 6.3V X5R").is_empty());
    let tantalum = sheet().two("C1", "4.7uF 6.3V", TANTALUM, ["+3V3", "GND"]);
    assert!(tantalum.check(rule, "").is_empty());
}

/// Two circuits on a bus with the given pull-ups on its data line.
fn bus(pulls: &[(&str, &str)]) -> Sheet {
    let mut sheet = sheet()
        .part(
            "U1",
            "MCU",
            &[],
            &[("1", "PB7", "I2C_SDA"), ("2", "VDD", "+3V3")],
        )
        .part(
            "U2",
            "EEPROM",
            &[],
            &[("5", "SDA", "I2C_SDA"), ("8", "VCC", "+3V3")],
        );
    for (reference, value) in pulls {
        sheet = sheet.two(reference, value, R0402, ["+3V3", "I2C_SDA"]);
    }
    sheet
}

#[test]
fn a_bus_needs_one_pull_up_of_the_right_size() {
    let rule = "i2c-pull-up";
    let check = |pulls: &[(&str, &str)], conditions| bus(pulls).check(rule, conditions);
    assert!(check(&[("R1", "4k7")], "").is_empty());

    let missing = check(&[], "");
    assert_eq!(
        (missing[0].level, missing[0].verdict),
        (Level::Warning, Verdict::Review)
    );
    assert!(
        missing[0].message.contains("U1, U2"),
        "{}",
        missing[0].message
    );

    // (3.3 V - 0.4 V) / 3 mA = 967 Ω.
    let strong = check(&[("R1", "820")], "");
    assert_eq!(strong[0].verdict, Verdict::Found);
    assert!(strong[0].advice.contains("966.7 Ω"), "{}", strong[0].advice);

    let twice = check(&[("R1", "4k7"), ("R2", "4k7")], "");
    assert!(twice[0].message.contains("2.35 kΩ"), "{}", twice[0].message);

    // 300 ns / (100 pF ln(7/3)) = 3.541 kΩ in fast mode.
    let conditions = "net I2C_SDA capacitance 100p clock 400k";
    let slow = check(&[("R1", "4k7")], conditions);
    assert_eq!(slow[0].verdict, Verdict::Found);
    assert!(slow[0].advice.contains("3.541 kΩ"), "{}", slow[0].advice);
    assert!(check(&[("R1", "3k3")], conditions).is_empty());

    // Even without wiring, 100 kΩ is too weak for two devices.
    assert_eq!(check(&[("R1", "100k")], "")[0].verdict, Verdict::Review);
}

#[test]
fn a_plug_or_a_test_point_is_no_reason_to_miss_a_pull_up() {
    let bus = |reference| {
        sheet().part("U1", "MCU", &[], &[("1", "PB7", "SDA")]).part(
            reference,
            "Other",
            &[],
            &[("1", "~", "SDA")],
        )
    };
    assert!(bus("J1").check("i2c-pull-up", "").is_empty());
    assert!(bus("TP1").check("i2c-pull-up", "").is_empty());
    assert_eq!(bus("U2").check("i2c-pull-up", "").len(), 1);
}

#[test]
fn a_pull_up_behind_a_series_resistor_counts() {
    let sheet = sheet()
        .part("U1", "MCU", &[], &[("1", "PB7", "SDA_MCU")])
        .part("U2", "EEPROM", &[], &[("5", "SDA", "SDA")])
        .two("R1", "33", R0402, ["SDA_MCU", "SDA"])
        .two("R2", "4k7", R0402, ["SDA", "+3V3"]);
    assert!(sheet.check("i2c-pull-up", "").is_empty());
}

#[test]
fn a_supply_pin_needs_a_capacitor() {
    let rule = "no-decoupling";
    let circuit = || {
        sheet()
            .part(
                "U1",
                "74HC00",
                &[],
                &[("14", "VCC", "+5V"), ("7", "GND", "GND")],
            )
            .part("J1", "Power", &[], &[("1", "~", "+5V"), ("2", "~", "GND")])
    };
    assert_eq!(circuit().check(rule, "")[0].parts, ["U1"]);
    let held = circuit().two("C1", "100n", C0402, ["+5V", "GND"]);
    assert!(held.check(rule, "").is_empty());
    // The capacitor can be on the other side of a link.
    let linked = sheet()
        .part(
            "U1",
            "74HC00",
            &[],
            &[("14", "VCC", "+5V_U1"), ("7", "GND", "GND")],
        )
        .two("R1", "0R", R0402, ["+5V", "+5V_U1"])
        .two("C1", "100n", C0402, ["+5V", "GND"]);
    assert!(linked.check(rule, "").is_empty());
}

/// Relay with a transistor.
fn relay() -> Sheet {
    sheet()
        .part(
            "K1",
            "G5V-1",
            &[],
            &[
                ("2", "A1", "+12V"),
                ("9", "A2", "COIL"),
                ("5", "~", "NO"),
                ("10", "~", "COM"),
            ],
        )
        .part(
            "Q1",
            "2N7002",
            &[],
            &[("1", "G", "DRIVE"), ("2", "S", "GND"), ("3", "D", "COIL")],
        )
}

#[test]
fn a_switched_coil_needs_a_clamp() {
    let rule = "coil-without-clamp";
    let found = relay().check(rule, "");
    assert_eq!(found[0].parts, ["K1", "Q1"]);
    let diode = &[("1", "K", "+12V"), ("2", "A", "COIL")];
    assert!(
        relay()
            .part("D1", "1N4148", &[], diode)
            .check(rule, "")
            .is_empty()
    );
    let snubber =
        relay()
            .two("R1", "100", R0402, ["COIL", "SNUB"])
            .two("C1", "100n", C0402, ["SNUB", "GND"]);
    assert!(snubber.check(rule, "").is_empty());
    // A driver circuit has its own clamps.
    let driver = sheet()
        .part(
            "K1",
            "Relay",
            &[],
            &[("1", "A1", "+12V"), ("2", "A2", "COIL")],
        )
        .part("U1", "ULN2003", &[], &[("16", "1C", "COIL")]);
    assert!(driver.check(rule, "").is_empty());
}

#[test]
fn a_gate_needs_a_resistor_beside_a_port() {
    let rule = "floating-gate";
    let drive = |pin| {
        sheet()
            .part(
                "Q1",
                "2N7002",
                &[],
                &[("1", "G", "DRIVE"), ("2", "S", "GND"), ("3", "D", "OUT")],
            )
            .part("U1", "MCU", &[], &[("7", pin, "DRIVE")])
    };
    assert_eq!(drive("PA3").check(rule, "")[0].parts, ["Q1", "U1"]);
    assert!(drive("LO").check(rule, "").is_empty());
    let held = drive("PA3").two("R1", "100k", R0402, ["DRIVE", "GND"]);
    assert!(held.check(rule, "").is_empty());
    // A resistor in series holds nothing.
    let series = sheet()
        .part(
            "Q1",
            "2N7002",
            &[],
            &[("1", "G", "GATE"), ("2", "S", "GND"), ("3", "D", "OUT")],
        )
        .two("R1", "100", R0402, ["GATE", "DRIVE"])
        .part("U1", "MCU", &[], &[("7", "GPIO4", "DRIVE")]);
    assert_eq!(series.check(rule, "").len(), 1);
}

#[test]
fn one_value_on_several_lines_is_brought_together() {
    let rule = "same-value-lines";
    let spelled = sheet()
        .two("R1", "4,7K", R0402, ["A", "B"])
        .two("R2", "4k7", R0402, ["C", "D"])
        .two("R3", "4k7", R0402, ["E", "F"]);
    let found = spelled.check(rule, "");
    assert_eq!((found.len(), found[0].verdict), (1, Verdict::Found));
    assert_eq!(found[0].advice, "Use '4k7' for all of them.");

    // The better part replaces the plain one, and that needs a look at the price.
    let rated = sheet().two("C1", "100n 50V X7R", C0402, ["A", "B"]).two(
        "C2",
        "100n 16V X5R",
        C0402,
        ["C", "D"],
    );
    let found = rated.check(rule, "");
    assert_eq!(found[0].verdict, Verdict::Review);
    assert_eq!(found[0].advice, "Use '100n 50V X7R' for all of them.");
    // Neither of two parts is better in all.
    let apart = sheet().two("C1", "100n 50V X5R", C0402, ["A", "B"]).two(
        "C2",
        "100n 16V X7R",
        C0402,
        ["C", "D"],
    );
    assert!(apart.check(rule, "").is_empty());
}

#[test]
fn resistors_change_their_size_only_if_the_load_is_proven() {
    let rule = "same-value-lines";
    let sizes = |supply: &str, value| {
        sheet()
            .two("R1", value, R0402, [supply, "A"])
            .two("R2", value, R0402, [supply, "B"])
            .two("R3", value, R0603, [supply, "C"])
    };
    let found = sizes("+3V3", "10k").check(rule, "");
    assert_eq!(found[0].parts, ["R1", "R2", "R3"]);
    assert_eq!(found[0].evidence[1].value.to_string(), "1.089 mW");
    // 3.3² / 100 = 109 mW can be too much for 0402, and nothing is known about VCC.
    assert!(sizes("+3V3", "100").check(rule, "").is_empty());
    assert!(sizes("VCC", "10k").check(rule, "").is_empty());
}

/// Pull-up resistors at the inputs of a circuit.
fn pulls(values: &[&str]) -> Sheet {
    let mut sheet = sheet();
    for (k, value) in values.iter().enumerate() {
        let [r, u, net] = [format!("R{k}"), format!("U{k}"), format!("IRQ{k}_N")];
        sheet = sheet.part(&u, "Logic", &[], &[("1", "INT", &net)]).two(
            &r,
            value,
            R0402,
            ["+3V3", &net],
        );
    }
    sheet
}

#[test]
fn close_pull_ups_move_to_a_common_value() {
    let rule = "near-values";
    let found = pulls(&["10k", "10k", "4k7", "5k1", "12k"]).check(rule, "");
    assert_eq!(found[0].gains[0].before.value(), 4.);
    // 10 kΩ is within a factor of two of 5.1 kΩ and 12 kΩ, and not of 4.7 kΩ, so one of the
    // two low values stays beside it.
    assert_eq!(found[0].gains[0].after.value(), 2.);
    assert_eq!(found[0].verdict, Verdict::Review);
    // A value in use elsewhere stays on the list, so to move away from it saves nothing.
    let fixed = pulls(&["10k", "12k"]).two("R9", "12k", R0402, ["X", "Y"]);
    assert_eq!(fixed.check(rule, "")[0].parts, ["R0"]);
    assert!(pulls(&["10k", "10k"]).check(rule, "").is_empty());
    assert!(pulls(&["10k", "100k"]).check(rule, "").is_empty());
}

#[test]
fn a_resistor_that_sets_something_stays() {
    let set = |pin: &str| {
        sheet()
            .part("U1", "Charger", &[], &[("1", pin, "A1")])
            .two("R1", "10k", R0402, ["GND", "A1"])
            .part("U2", "Logic", &[], &[("1", "EN", "A2")])
            .two("R2", "12k", R0402, ["GND", "A2"])
    };
    assert_eq!(set("EN").check("near-values", "").len(), 1);
    for pin in ["ISET", "FB", "RSET", "VREF", "ILIM", "~"] {
        assert!(set(pin).check("near-values", "").is_empty(), "{pin}");
    }
}

#[test]
fn a_stated_range_goes_before_the_guess() {
    let range = [("Footprint", R0402), ("Electra.Range", "9k..11k")];
    let sheet = sheet()
        .part("R1", "10k", &range, &[("1", "~", "A"), ("2", "~", "B")])
        .part("R2", "9k1", &range, &[("1", "~", "C"), ("2", "~", "D")]);
    let found = sheet.check("near-values", "");
    assert_eq!((found.len(), found[0].verdict), (1, Verdict::Found));
}

#[test]
fn a_pair_that_one_part_replaces_is_found() {
    let rule = "redundant-parts";
    // 1.8 kΩ + 200 Ω = 2 kΩ, and 2 kΩ is in use already.
    let series = |known: bool| {
        let sheet =
            sheet()
                .two("R1", "1k8 1%", R0402, ["A", "M"])
                .two("R2", "200 1%", R0402, ["M", "B"]);
        if known {
            sheet.two("R3", "2k 1%", R0402, ["C", "D"])
        } else {
            sheet
        }
    };
    let found = series(true).check(rule, "");
    assert_eq!(found[0].parts, ["R1", "R2"]);
    assert_eq!(found[0].advice, "Use one part of 2 kΩ.");
    assert_eq!(found[0].gains[1].before.value(), 3.);
    assert_eq!(found[0].gains[1].after.value(), 1.);
    // Two lines become one, also if the value is new.
    assert_eq!(series(false).check(rule, "").len(), 1);
    // With both values in use elsewhere, the single value only adds a line.
    let used =
        series(false)
            .two("R4", "1k8 1%", R0402, ["C", "D"])
            .two("R5", "200 1%", R0402, ["E", "F"]);
    assert!(used.check(rule, "").is_empty());
    // A small resistor in series is there to inject a signal or to damp.
    let inject =
        sheet()
            .two("R1", "53k6 1%", R0402, ["A", "M"])
            .two("R2", "49.9 1%", R0402, ["M", "B"]);
    assert!(inject.check(rule, "").is_empty());
    // A tap in the middle makes a divider.
    let tapped = series(true).part("U1", "ADC", &[], &[("1", "IN", "M")]);
    assert!(tapped.check(rule, "").is_empty());
}

#[test]
fn equal_parts_share_their_load() {
    let rule = "redundant-parts";
    let twin = |nets: [&str; 2]| {
        sheet().two("R1", "2k", "R_1206_3216Metric", nets).two(
            "R2",
            "2k",
            "R_1206_3216Metric",
            nets,
        )
    };
    assert!(twin(["A", "B"]).check(rule, "").is_empty());
    // 3.3² / 1000 = 11 mW needs no second part.
    assert_eq!(twin(["+3V3", "GND"]).check(rule, "").len(), 1);
    // 24² / 1000 = 576 mW does.
    assert!(twin(["+24V", "GND"]).check(rule, "").is_empty());
    // Capacitors on a supply are there for their places.
    let bypass =
        sheet()
            .two("C1", "10uF", C0805, ["+3V3", "GND"])
            .two("C2", "100n", C0805, ["+3V3", "GND"]);
    assert!(bypass.check(rule, "").is_empty());
}

#[test]
fn repeated_pairs_are_one_finding() {
    let mut sheet = sheet();
    for k in 0..4 {
        let [a, b, x, m, y] = ["Ca", "Cb", "X", "M", "Y"].map(|n| format!("{n}{k}"));
        let [a, b] = [a.replace('a', "1"), b.replace('b', "2")];
        sheet = sheet
            .two(&a, "100n", C0402, [&x, &m])
            .two(&b, "100n", C0402, [&m, &y]);
    }
    let found = sheet.check("redundant-parts", "");
    assert_eq!((found.len(), found[0].parts.len()), (1, 8));
    assert!(found[0].advice.contains("block"), "{}", found[0].advice);
}

#[test]
fn a_value_that_nobody_makes_is_found() {
    let rule = "odd-value";
    let r = |value| sheet().two("R1", value, R0402, ["A", "B"]).check(rule, "");
    assert!(r("50k")[0].advice.contains("49.9 kΩ"));
    for value in ["49k9", "4k7", "0R", "0.05", "50k 0.1%", "1M"] {
        assert!(r(value).is_empty(), "{value}");
    }
    let c = |value| sheet().two("C1", value, C0402, ["A", "B"]).check(rule, "");
    assert_eq!(c("50nF").len(), 1);
    assert!(c("5pF").is_empty() && c("47nF").is_empty() && c("51pF").is_empty());
}
