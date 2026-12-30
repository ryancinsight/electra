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
fn the_flags_of_kicad_say_what_is_fitted_and_ordered() {
    let rule = "capacitor-voltage";
    let nets = ["+12V", "GND"];
    let flagged = |flags| sheet().flag(flags).two("C1", "10uF 6V3", C0805, nets);
    assert_eq!(flagged("(dnp no)").check(rule, "").len(), 1);
    assert!(flagged("(dnp yes)").check(rule, "").is_empty());
    // A part that the assembler does not order is still on the board.
    assert_eq!(flagged("(in_bom no)").check(rule, "").len(), 1);
    // A field of older designs can say it as well.
    for (text, count) in [
        ("DNP", 0),
        ("1", 0),
        ("no", 1),
        ("False", 1),
        ("0", 1),
        ("", 1),
    ] {
        let fields = [("Footprint", C0805), ("DNP", text)];
        let pins = [("1", "~", "+12V"), ("2", "~", "GND")];
        let sheet = sheet().part("C1", "10uF 6V3", &fields, &pins);
        assert_eq!(sheet.check(rule, "").len(), count, "{text}");
    }
    let two = |flags| {
        sheet()
            .two("R1", "4,7K", R0402, ["A", "B"])
            .flag(flags)
            .two("R2", "4k7", R0402, ["C", "D"])
    };
    assert_eq!(two("").check("same-value-lines", "").len(), 1);
    assert!(two("(in_bom no)").check("same-value-lines", "").is_empty());
}

#[test]
fn a_molded_capacitor_can_be_polymer() {
    let on = |value| sheet().two("C1", value, TANTALUM, ["+5V", "GND"]);
    let found = on("47uF 6.3V").check("capacitor-voltage", "");
    assert_eq!(found[0].verdict, Verdict::Review);
    assert!(
        found[0]
            .evidence
            .iter()
            .any(|fact| fact.value.is_none() && matches!(fact.basis, Basis::Assumed(_)))
    );
    let stated = on("47uF 6.3V tantalum").check("capacitor-voltage", "");
    assert_eq!(stated[0].verdict, Verdict::Found);
}

#[test]
fn names_that_look_like_supplies_are_signals() {
    let rule = "resistor-load";
    // 1 kΩ from 12 V to ground has too much power, and one to a port does not go to ground.
    let to = |net| {
        sheet()
            .two("R1", "1k", R0603, ["+12V", net])
            .check(rule, "")
    };
    assert_eq!(to("GND").len(), 1);
    for net in ["P1.0", "SPI1.0", "MOTOR_SW", "VIN+", "24V-", "GND_FAULT"] {
        assert!(to(net).is_empty(), "{net}");
    }
    // A converter switches this one, whatever its name.
    let switched = |pin| {
        sheet()
            .two("R1", "1k", R0603, ["12V", "GND"])
            .part("U1", "Converter", &[], &[("1", pin, "12V")])
            .check(rule, "")
            .len()
    };
    assert_eq!(
        (switched("VIN"), switched("SW"), switched("LX1")),
        (1, 0, 0)
    );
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
    assert_eq!(found[0].evidence[1].value.unwrap().to_string(), "144 mW");
    assert!(on("10k", R0603).check(rule, "").is_empty());
    assert!(on("1k 0.25W", R0603).check(rule, "").is_empty());
    let stated = on("1k 0.15W", R0603).check(rule, "");
    assert_eq!(
        (stated[0].level, stated[0].verdict),
        (Level::Warning, Verdict::Found)
    );
    // 0.47 Ω on a supply is an error, and a value that repeats the reference is none.
    let named = |reference| sheet().two(reference, "R47", R0603, ["+3V3", "GND"]);
    assert_eq!(named("R1").check(rule, "").len(), 1);
    assert!(named("R47").check(rule, "").is_empty());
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

    // A device alone is no bus.
    let alone = sheet().part("U1", "MCU", &[], &[("1", "PB7", "SDA")]).two(
        "R1",
        "200k",
        R0402,
        ["SDA", "+3V3"],
    );
    assert!(alone.check(rule, "").is_empty());
    // The resistors on the supply that belong to other lines do not count.
    let mut fast = sheet().two("R9", "220", R0402, ["+3V3", "LED"]);
    for line in ["SDA", "SCL"] {
        let [mcu, other, pull] = ["U1", "U2", "R1"].map(|part| format!("{part}{line}"));
        fast = fast
            .part(&mcu, "MCU", &[], &[("1", "IO", line)])
            .part(&other, "Sensor", &[], &[("1", "IO", line)])
            .two(&pull, "330", R0402, ["+3V3", line]);
    }
    let plus = "net SDA clock 1M capacitance 100p\nnet SCL clock 1M capacitance 100p";
    assert!(fast.check(rule, plus).is_empty());
    let both = fast.check(rule, "net SDA clock 400k\nnet SCL clock 400k");
    assert_eq!((both.len(), both[0].parts.len()), (2, 1));
    // Two supplies are a fault, and a weak second resistor is none.
    let split = bus(&[("R1", "4k7")]).two("R2", "4k7", R0402, ["+5V", "I2C_SDA"]);
    let split = split.check(rule, "");
    assert!(
        split[0].message.contains("to +3V3 and to +5V"),
        "{}",
        split[0].message
    );
    assert!(check(&[("R1", "4k7"), ("R2", "100k")], "").is_empty());
    // Only the resistors that count are in the sum: 4.7 kΩ and 40.2 kΩ.
    let many = [("R1", "4k7"), ("R2", "40k2"), ("R3", "47k"), ("R4", "47k")];
    let twice = check(&many, "");
    assert!(
        twice[0].message.contains("R1, R2, together 4.208 kΩ"),
        "{}",
        twice[0].message
    );
    // Supplies whose ranges meet can be the same.
    let meet = bus(&[("R1", "4k7")]).two("R2", "4k7", R0402, ["3V3_SYS", "I2C_SDA"]);
    let near = meet.check(rule, "net +3V3 voltage 3.2..3.4V");
    assert_eq!(
        (near[0].level, near[0].verdict),
        (Level::Note, Verdict::Found)
    );
    let far = meet.check(rule, "net +3V3 voltage 3.4..3.6V");
    assert!(
        far[0].message.contains("different voltages"),
        "{}",
        far[0].message
    );
    // One that is drawn and not fitted is left out on purpose.
    assert!(check(&[("R1", "4k7 DNP")], "").is_empty());

    // (3.3 V - 0.4 V) / 3 mA = 967 Ω, unless the bus runs in fast mode plus.
    let strong = check(&[("R1", "820")], "");
    assert_eq!(strong[0].verdict, Verdict::Review);
    assert!(strong[0].advice.contains("966.7 Ω"), "{}", strong[0].advice);
    let clocked = check(&[("R1", "820")], "net I2C_SDA clock 400k");
    assert_eq!(clocked[0].verdict, Verdict::Found);
    // There every device sinks 20 mA, so the least is 145 Ω.
    let plus = "net I2C_SDA capacitance 100p clock 1M";
    assert!(check(&[("R1", "820")], plus).is_empty());
    let strong = check(&[("R1", "100")], plus);
    assert!(strong[0].advice.contains("145 Ω"), "{}", strong[0].advice);
    // 300 ns / (400 pF ln(7/3)) = 885 Ω is below the least of 967 Ω.
    let heavy = "net I2C_SDA capacitance 400p clock 400k";
    let none = check(&[("R1", "2k2")], heavy);
    assert!(
        none[0].advice.starts_with("No single resistor fits"),
        "{}",
        none[0].advice
    );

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

    // R6-10: an unknown-voltage second pull-up rail must not blind strong() on a known rail.
    let mixed = bus(&[("R1", "820")]).two("R2", "10k", R0402, ["VCC", "I2C_SDA"]);
    let found = mixed.check(rule, "");
    assert_eq!(found.len(), 1, "expected strong pull-up finding: {found:?}");
    assert!(
        found[0].advice.contains("966.7 Ω"),
        "expected strong() finding despite unknown VCC rail, got: {}",
        found[0].advice
    );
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
    // Capacitors have other letters and more pins as well.
    let electrolytic = circuit().two("EC1", "100u", "CP_Radial_D6.3mm", ["+5V", "GND"]);
    assert!(electrolytic.check(rule, "").is_empty());
    let through = [("1", "~", "+5V"), ("2", "~", "GND"), ("3", "~", "OUT")];
    assert!(
        circuit()
            .part("C1", "1u", &[], &through)
            .check(rule, "")
            .is_empty()
    );
    for reference in ["C1A", "C101B", "C12_A", "C1_CH1", "CA1", "BC1"] {
        let held = circuit().two(reference, "100n", C0402, ["+5V", "GND"]);
        assert!(held.check(rule, "").is_empty(), "{reference}");
    }
    // The ground of a circuit can have any name.
    let pins = [("14", "VCC", "+5V"), ("7", "GND", "COM")];
    let floating = sheet().part("U1", "74HC00", &[], &pins).part(
        "J1",
        "Power",
        &[],
        &[("1", "~", "+5V"), ("2", "~", "COM")],
    );
    assert_eq!(floating.check(rule, "").len(), 1);
    let held = floating.two("C1", "100n", C0402, ["+5V", "COM"]);
    assert!(held.check(rule, "").is_empty());
    // Whether a module holds its own is not known.
    assert_eq!(circuit().check(rule, "")[0].verdict, Verdict::Review);
    // The type of a pin tells a supply whose name does not.
    let converter = |pin| {
        sheet()
            .part("U1", "Converter", &[], &[("1", pin, "FUSED")])
            .part("J1", "Power", &[], &[("1", "~", "FUSED")])
            .check(rule, "")
            .len()
    };
    let pins = ["VIN!power_in", "VIN!input", "ZQ!power_in", "P0.15!power_in"];
    assert_eq!(pins.map(converter), [1, 0, 0, 0]);
    // A simulation has ideal sources.
    let ideal = circuit().part(
        "V1",
        "5",
        &[("Sim.Device", "V")],
        &[("1", "+", "+5V"), ("2", "-", "GND")],
    );
    assert!(ideal.check(rule, "").is_empty());
    // A part that is not fitted feeds nothing.
    let open = sheet()
        .part("U1", "Driver", &[], &[("1", "VDD", "IO")])
        .flag("(dnp yes)")
        .two("R1", "0R", R0402, ["+5V", "IO"]);
    assert!(open.check(rule, "").is_empty());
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
    assert_eq!(found[0].verdict, Verdict::Review);
    // The diodes of a half bridge take over the current.
    let high = [("1", "G", "HIGH"), ("2", "S", "COIL"), ("3", "D", "+12V")];
    let bridge = relay().part("Q2", "2N7002", &[], &high);
    assert!(bridge.check(rule, "").is_empty());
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
    // The library tells a motor from a circuit that drives one and from a plug.
    let on = |name, reference| {
        let coil = [("1", "~", "+12V"), ("2", "~", "COIL")];
        let gate = [("1", "G", "DRIVE"), ("2", "S", "GND"), ("3", "D", "COIL")];
        sheet()
            .draw(name)
            .part(reference, "x", &[], &coil)
            .part("Q1", "2N7002", &[], &gate)
            .check(rule, "")
            .len()
    };
    assert_eq!(
        (on("Motor:Motor_DC", "M1"), on("Lib:RELAY_5V", "RY1")),
        (1, 1)
    );
    assert_eq!(
        (on("Lib:JST_MOTOR", "J1"), on("Driver_Motor:DRV8825", "U1")),
        (0, 0)
    );
    let terminal = on("Connector:Screw_Terminal_01x02", "K1");
    assert_eq!((terminal, on("Connector_Generic:X", "MOT1")), (0, 0));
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

    // A field that only one of them has can name another part.
    let odd = |field, order: [usize; 2]| {
        let part = |sheet: Sheet, k: usize| {
            let fields = [("Footprint", R0402), (field, "C99999")];
            let [r, a, b] = ["R", "A", "B"].map(|name| format!("{name}{k}"));
            let pins = [("1", "~", a.as_str()), ("2", "~", b.as_str())];
            sheet.part(&r, ["10K", "10k"][k], &fields[..2 - k], &pins)
        };
        part(part(sheet(), order[0]), order[1]).check(rule, "")
    };
    for order in [[0, 1], [1, 0]] {
        for field in ["LCSC", "Datasheet", "Description"] {
            assert_eq!(odd(field, order)[0].verdict, Verdict::Review, "{field}");
        }
    }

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
fn parts_that_differ_in_words_or_numbers_stay_apart() {
    let rule = "same-value-lines";
    let l = "Inductor_SMD:L_1210_3225Metric";
    let two = |kind: &str, [a, b]: [&str; 2], footprint| {
        sheet()
            .two(&format!("{kind}1"), a, footprint, ["A", "B"])
            .two(&format!("{kind}2"), b, footprint, ["C", "D"])
            .check(rule, "")
            .len()
    };
    assert_eq!(two("L", ["10uH 3A", "10uH"], l), 0);
    assert_eq!(two("L", ["10uH 3A", "3A 10uH"], l), 1);
    assert_eq!(two("C", ["100nF X2 275VAC", "100nF"], C0805), 0);
    assert_eq!(two("R", ["10k NTC", "10k"], R0402), 0);
    // The better dielectric can replace the worse one, and is no other way to write it.
    for (better, worse) in [
        ("X7R", "X7T"),
        ("X7R", "X7S"),
        ("C0G", "U2J"),
        ("X8R", "X7R"),
    ] {
        for order in [[better, worse, worse], [worse, better, better]] {
            let mut sheet = sheet();
            for (k, kind) in order.into_iter().enumerate() {
                let [c, a, b] = [format!("C{k}"), format!("A{k}"), format!("B{k}")];
                let value = format!("2.2uF 100V {kind}");
                sheet = sheet.two(&c, &value, C0805, [&a, &b]);
            }
            let found = sheet.check(rule, "");
            assert_eq!(found[0].verdict, Verdict::Review);
            assert!(found[0].advice.contains(better), "{}", found[0].advice);
        }
    }
    // The drawing tells a thermistor.
    let thermistor = sheet()
        .draw("Device:Thermistor_NTC")
        .two("R1", "10K", R0402, ["A", "B"])
        .two("R2", "10k", R0402, ["C", "D"])
        .two("R3", "10k", R0402, ["E", "F"]);
    assert!(thermistor.check(rule, "").is_empty());
    // A rating in a field that is not read keeps parts apart, and so does a special drawing.
    let field = |[(a, rated), (b, other)]: [(&str, &str); 2]| {
        let part = |sheet: Sheet, reference, value, rated, nets: [&str; 2]| {
            let fields = [("Footprint", l), ("Current", rated)];
            let pins = [("1", "~", nets[0]), ("2", "~", nets[1])];
            sheet.part(reference, value, &fields, &pins)
        };
        let first = part(sheet(), "L1", a, rated, ["A", "B"]);
        part(first, "L2", b, other, ["C", "D"])
            .check(rule, "")
            .len()
    };
    assert_eq!(field([("10uH", "3A"), ("10 uH", "0.5A")]), 0);
    assert_eq!(field([("10uH", "3A"), ("10 uH", "3A")]), 1);

    let numbered = |[a, b]: [(&str, &str); 2]| {
        let part = |sheet: Sheet, reference, (value, number), nets: [&str; 2]| {
            let fields = [("Footprint", C0402), ("MPN", number)];
            sheet.part(
                reference,
                value,
                &fields,
                &[("1", "~", nets[0]), ("2", "~", nets[1])],
            )
        };
        let first = part(sheet(), "C1", a, ["A", "B"]);
        part(first, "C2", b, ["C", "D"]).check(rule, "")
    };
    // Two part numbers without ratings can stand for anything.
    assert!(numbered([("100n", "XYZ-1"), ("100n", "XYZ-2")]).is_empty());
    let one = |value, number, footprint| {
        let fields = [("Footprint", footprint), ("MPN", number)];
        let numbered = sheet().part("X1", "", &[], &[]).part(
            "R1",
            value,
            &fields,
            &[("1", "~", "A"), ("2", "~", "B")],
        );
        numbered
            .two("R2", value, footprint, ["C", "D"])
            .two("R3", value, footprint, ["E", "F"])
            .check(rule, "")
    };
    // The number can stand for more than the value says, so only its part can replace others.
    for (value, number) in [("10k", "ERA-2AEB103X"), ("0R", "PMR03EZPJ000")] {
        let found = one(value, number, R0402);
        assert_eq!(found[0].verdict, Verdict::Review);
        assert_eq!(
            found[0].advice,
            format!("Use '{value}' [{number}] for all of them.")
        );
    }
    let known = numbered([("100n 50V X7R", "XYZ-1"), ("100n 16V X7R", "XYZ-2")]);
    assert_eq!((known.len(), known[0].verdict), (1, Verdict::Review));
    assert_eq!(
        known[0].advice,
        "Use '100n 50V X7R' [XYZ-1] for all of them."
    );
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
    assert_eq!(found[0].evidence[1].value.unwrap().to_string(), "1.089 mW");
    // 3.3² / 100 = 109 mW can be too much for 0402, and nothing is known about VCC.
    assert!(sizes("+3V3", "100").check(rule, "").is_empty());
    assert!(sizes("VCC", "10k").check(rule, "").is_empty());
    // A supply that no voltage is known of can be the highest, whatever its name.
    let hidden = sizes("+3V3", "10k").part("U1", "Driver", &[], &[("1", "VM!power_in", "MOTORS")]);
    assert!(hidden.check(rule, "").is_empty());
    assert_eq!(hidden.check(rule, "net MOTORS voltage 5").len(), 1);
    assert!(hidden.check(rule, "net MOTORS voltage 48").is_empty());
    let driver = sizes("+5V", "10k").draw("Driver_Motor:DRV8825").part(
        "U1",
        "DRV8825",
        &[],
        &[("1", "VMA!power_in", "VMOT")],
    );
    assert!(driver.check(rule, "").is_empty());
    for (reference, pin) in [
        ("U1", "VIN!input"),
        ("U1", "VOUT!power_out"),
        ("VR1", "IN!power_in"),
    ] {
        let hidden = sizes("+5V", "10k").part(reference, "x", &[], &[("1", pin, "RAW")]);
        assert!(hidden.check(rule, "").is_empty(), "{reference} {pin}");
    }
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
    // Unrated capacitors only compare at the same voltage.
    let bypass = |supplies: [&str; 2]| {
        sheet()
            .two("C1", "100n", C0402, [supplies[0], "GND"])
            .two("C2", "68n", C0402, [supplies[1], "GND"])
            .check(rule, "")
            .len()
    };
    let same = [["+3V3", "+3V3"], ["+3V3", "3V3_SYS"], ["VCC", "VCC"]];
    assert_eq!(same.map(bypass), [1, 1, 1]);
    assert_eq!([["+3V3", "+24V"], ["VIN", "VCC"]].map(bypass), [0, 0]);
    // A better part holds its place for a reason, and so does one with another word.
    assert!(pulls(&["10k 1% 1/4W", "12k"]).check(rule, "").is_empty());
    assert!(pulls(&["10k 0.1%", "12k 5%"]).check(rule, "").is_empty());
    assert!(pulls(&["10k 200V", "12k"]).check(rule, "").is_empty());
    assert_eq!(pulls(&["10k 5%", "12k 5%"]).check(rule, "").len(), 1);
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
    for pin in [
        "ISET", "FB", "RSET", "VREF", "ILIM", "OSC", "UVLO", "FSW", "RS", "CTL", "MODE1", "CLSB",
        "~",
    ] {
        assert!(set(pin).check("near-values", "").is_empty(), "{pin}");
    }
    // The library says that this one takes no digital level.
    let typed = |kind| {
        let pins = [("1", kind, "A1"), ("2", "VCC!power_in", "+3V3")];
        sheet()
            .part("U1", "Charger", &[], &pins)
            .two("R1", "10k", R0402, ["GND", "A1"])
            .part("U2", "Logic", &[], &[("1", "EN", "A2")])
            .two("R2", "12k", R0402, ["GND", "A2"])
            .check("near-values", "")
            .len()
    };
    assert_eq!((typed("ON!input"), typed("ON!passive")), (1, 0));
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
    // One part does not do what a special one is there for.
    for pair in [
        ["10k NTC", "22k"],
        ["1k5", "10k NTC"],
        ["10R fusible", "4R7"],
        ["10R fusible", "4R7 fusible"],
    ] {
        let special =
            sheet()
                .two("R1", pair[0], R0402, ["A", "B"])
                .two("R2", pair[1], R0402, ["A", "B"]);
        assert!(special.check(rule, "").is_empty(), "{pair:?}");
    }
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
    for value in ["5pF", "47nF", "51pF", "102nF", "191pF", "825pF"] {
        assert!(c(value).is_empty(), "{value}");
    }
    assert!(r("5.3k NTC").is_empty());
}

#[test]
fn redundant_equal_capacitors_and_inductors_do_not_use_resistor_load_check() {
    // Two equal parallel capacitors or inductors between two non-supply nets with known
    // voltage (where resistor `load_fits` evaluates `0^2 / sum <= 0.5 * P_rated` -> `Some(true)`)
    // must NOT be falsely flagged as redundant.
    let cond = "net A voltage 3.3V\nnet B voltage 3.3V";
    let caps = sheet()
        .two("C1", "10uF", C0805, ["A", "B"])
        .two("C2", "10uF", C0805, ["A", "B"]);
    assert!(caps.check("redundant-parts", cond).is_empty());

    let inductors = sheet()
        .two("L1", "10uH", "L_0805_2012Metric", ["A", "B"])
        .two("L2", "10uH", "L_0805_2012Metric", ["A", "B"]);
    assert!(inductors.check("redundant-parts", cond).is_empty());
}

#[test]
fn i2c_pullup_handles_unknown_first_rail_and_distinct_equal_voltage_rails() {
    use electra_review::Level;

    // 1. Unknown-voltage first pull-up followed by conflicting 3V3 and 5V pulls must still
    //    report the split-voltage warning.
    let split_unknown_first = sheet()
        .part(
            "U1",
            "MCU",
            &[],
            &[("1", "SDA", "I2C_SDA"), ("2", "GND", "GND")],
        )
        .part(
            "U2",
            "SENS",
            &[],
            &[("1", "SDA", "I2C_SDA"), ("2", "GND", "GND")],
        )
        .two("R1", "4.7k", R0402, ["I2C_SDA", "VCC_AUX"])
        .two("R2", "4.7k", R0402, ["I2C_SDA", "+3V3"])
        .two("R3", "4.7k", R0402, ["I2C_SDA", "+5V"]);
    let found = split_unknown_first.check("i2c-pull-up", "");
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].level, Level::Warning);
    assert!(
        found[0].message.contains("different voltages"),
        "{}",
        found[0].message
    );

    // 2. Two pull-ups to distinct equal-voltage rails (+3V3 and VCC_3V3) whose parallel value
    //    is too low (500 Ohm) must still trigger the strong-pull-up sink-current warning.
    let strong_two_rails = sheet()
        .part(
            "U1",
            "MCU",
            &[],
            &[("1", "SDA", "I2C_SDA"), ("2", "GND", "GND")],
        )
        .part(
            "U2",
            "SENS",
            &[],
            &[("1", "SDA", "I2C_SDA"), ("2", "GND", "GND")],
        )
        .two("R1", "1k", R0402, ["I2C_SDA", "+3V3"])
        .two("R2", "1k", R0402, ["I2C_SDA", "VCC_3V3"]);
    let found = strong_two_rails.check("i2c-pull-up", "");
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].level, Level::Warning);
    assert!(
        found[0].message.contains("below the least of"),
        "{}",
        found[0].message
    );
}

/// R7-13 (#369): `floating-gate` must not produce an order-dependent false negative when two
/// non-rail resistors touch a gate net.
#[test]
fn r7_13_floating_gate_two_resistors_order_independent() {
    let rule = "floating-gate";
    let build = |r_first_to_drive: bool| {
        let s = sheet()
            .part(
                "Q1",
                "2N7002",
                &[],
                &[("1", "G", "GATE"), ("2", "S", "GND"), ("3", "D", "OUT")],
            )
            .part("U1", "MCU", &[], &[("7", "GPIO4", "DRIVE")])
            .part("U2", "MCU", &[], &[("8", "GPIO5", "ALT")]);
        if r_first_to_drive {
            s.two("R1", "100", R0402, ["GATE", "DRIVE"])
                .two("R2", "100", R0402, ["GATE", "ALT"])
        } else {
            s.two("R2", "100", R0402, ["GATE", "ALT"])
                .two("R1", "100", R0402, ["GATE", "DRIVE"])
        }
    };
    assert_eq!(
        build(true).check(rule, "").len(),
        1,
        "two resistors to GPIO ports without rail pull-down must flag floating-gate (order A)"
    );
    assert_eq!(
        build(false).check(rule, "").len(),
        1,
        "two resistors to GPIO ports without rail pull-down must flag floating-gate (order B)"
    );
}

#[test]
fn r10_3_redundant_parts_ignores_three_or_more_in_parallel() {
    let rule = "redundant-parts";
    // Three parallel resistors: previously R2->R3 was falsely flagged because `other > id` hid R1.
    let bank3 = sheet()
        .two("R1", "1k8 1%", R0402, ["A", "B"])
        .two("R2", "2k2 1%", R0402, ["A", "B"])
        .two("R3", "3k3 1%", R0402, ["A", "B"]);
    assert!(
        bank3.check(rule, "").is_empty(),
        "3-part parallel bank must not flag its last two parts"
    );

    // Three equal parallel resistors on a low-voltage rail also must not flag last two.
    let equal3 = sheet()
        .two("R1", "2k", "R_1206_3216Metric", ["+3V3", "GND"])
        .two("R2", "2k", "R_1206_3216Metric", ["+3V3", "GND"])
        .two("R3", "2k", "R_1206_3216Metric", ["+3V3", "GND"]);
    assert!(equal3.check(rule, "").is_empty());
}

#[test]
fn r10_4_redundant_parts_ignores_series_chains_of_three_or_more() {
    let rule = "redundant-parts";
    // 3 equal series blocking capacitors must not emit overlapping pairs (C1,C2) and (C2,C3).
    let cap_chain = sheet()
        .two("C1", "100n", C0402, ["A", "M1"])
        .two("C2", "100n", C0402, ["M1", "M2"])
        .two("C3", "100n", C0402, ["M2", "B"]);
    assert!(
        cap_chain.check(rule, "").is_empty(),
        "3-part series chain must not emit overlapping pairs"
    );

    // 3 series resistors must not emit overlapping pairs.
    let res_chain = sheet()
        .two("R1", "1k8 1%", R0402, ["A", "M1"])
        .two("R2", "200 1%", R0402, ["M1", "M2"])
        .two("R3", "1k8 1%", R0402, ["M2", "B"]);
    assert!(res_chain.check(rule, "").is_empty());

    // Isolated 2-resistor series pair terminating into an IC pin and a capacitor is still found.
    let isolated = sheet()
        .part("U1", "OpAmp", &[], &[("1", "OUT", "A")])
        .two("R1", "1k8 1%", R0402, ["A", "M"])
        .two("R2", "200 1%", R0402, ["M", "B"])
        .two("C1", "100n", C0402, ["B", "GND"]);
    assert_eq!(isolated.check(rule, "").len(), 1);
}

#[test]
fn r10_12_redundant_parts_respects_footprint_and_ratings_and_preserves_tolerance_max() {
    let rule = "redundant-parts";
    let r1206 = "Resistor_SMD:R_1206_3216Metric";

    // Incompatible footprints (0402 vs 1206) must not merge even when values sum cleanly.
    let diff_fp =
        sheet()
            .two("R1", "1k8 1%", R0402, ["A", "M"])
            .two("R2", "200 1%", r1206, ["M", "B"]);
    assert!(diff_fp.check(rule, "").is_empty());

    // Incompatible power ratings on same footprint must not merge.
    let diff_pwr =
        sheet()
            .two("R1", "1k8 1%", R0402, ["A", "M"])
            .two("R2", "200 1% 0.5W", R0402, ["M", "B"]);
    assert!(diff_pwr.check(rule, "").is_empty());

    // Incompatible voltage ratings must not merge.
    let diff_v =
        sheet()
            .two("R1", "1k8 1%", R0402, ["A", "M"])
            .two("R2", "200 1% 200V", R0402, ["M", "B"]);
    assert!(diff_v.check(rule, "").is_empty());

    // Incompatible capacitor dielectrics must not merge.
    let diff_diel = sheet().two("C1", "100n 50V X7R", C0402, ["A", "B"]).two(
        "C2",
        "10n 50V C0G",
        C0402,
        ["A", "B"],
    );
    assert!(diff_diel.check(rule, "").is_empty());

    // Compatible footprint/ratings differing only in tolerance still merge using max tolerance.
    let diff_tol =
        sheet()
            .two("R1", "1k8 1%", R0402, ["A", "M"])
            .two("R2", "200 5%", R0402, ["M", "B"]);
    let found = diff_tol.check(rule, "");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].parts, ["R1", "R2"]);
}

#[test]
fn r10_5_same_value_lines_does_not_replace_explicitly_rated_larger_resistor_with_unrated_small() {
    let rule = "same-value-lines";
    let r1206 = "Resistor_SMD:R_1206_3216Metric";
    // Unrated 0402 must NOT replace explicitly rated 1206 200V 0.5W on a 3.3V board.
    let rated_big = sheet()
        .two("R1", "10k", R0402, ["+3V3", "A"])
        .two("R2", "10k", R0402, ["+3V3", "B"])
        .two("R3", "10k 200V 0.5W", r1206, ["+3V3", "C"]);
    assert!(rated_big.check(rule, "").is_empty());

    // Explicitly power-rated alone also stays protected.
    let pwr_big = sheet()
        .two("R1", "10k", R0402, ["+3V3", "A"])
        .two("R2", "10k", R0402, ["+3V3", "B"])
        .two("R3", "10k 0.5W", r1206, ["+3V3", "C"]);
    assert!(pwr_big.check(rule, "").is_empty());

    // Explicitly voltage-rated alone also stays protected.
    let volt_big = sheet()
        .two("R1", "10k", R0402, ["+3V3", "A"])
        .two("R2", "10k", R0402, ["+3V3", "B"])
        .two("R3", "10k 200V", r1206, ["+3V3", "C"]);
    assert!(volt_big.check(rule, "").is_empty());
}

#[test]
fn r10_6_near_values_does_not_deadlock_unrated_capacitors_across_rails() {
    let rule = "near-values";
    // Unrated 100n and 68n bypass caps on BOTH +3V3 and +12V must consolidate on each rail
    // rather than marking each other as fixed across separate voltage groups.
    let two_rails = sheet()
        .two("C1", "100n", C0402, ["+3V3", "GND"])
        .two("C2", "68n", C0402, ["+3V3", "GND"])
        .two("C3", "100n", C0402, ["+12V", "GND"])
        .two("C4", "68n", C0402, ["+12V", "GND"]);
    let found = two_rails.check(rule, "");
    assert_eq!(
        found.len(),
        2,
        "each rail voltage group should consolidate independently without cross-rail deadlock"
    );
}
