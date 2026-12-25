//! SIN, PULSE and PWL source specifications at the deck boundary, plus
//! the DC/AC qualifiers and unit-suffixed values of standard source cards.
//! DC analyses see the source's DC value: the explicit `DC` value when
//! given, otherwise the waveform's value before t = 0.
use electra_circuit::parse;
use std::collections::HashMap;

fn volts(text: &str) -> HashMap<String, f64> {
    let circuit = parse(text).unwrap();
    let point = circuit.operating_point(Default::default()).unwrap();
    point
        .volts
        .into_iter()
        .map(|(name, v)| (name.to_owned(), v.into_base()))
        .collect()
}

fn amperes(text: &str) -> HashMap<String, f64> {
    let circuit = parse(text).unwrap();
    let point = circuit.operating_point(Default::default()).unwrap();
    point
        .amperes
        .into_iter()
        .map(|(name, i)| (name.to_owned(), i.into_base()))
        .collect()
}

#[test]
fn sin_and_pulse_sources_have_their_t0_value_at_dc() {
    // SIN(0 50 5000) and PULSE(0 50 ...) both sit at zero at t = 0.
    let v = volts("Vsrc in 0 SIN(0 50 5000)\nRload in 0 50");
    assert_eq!(v["in"], 0.);
    let v = volts("Vsrc in 0 PULSE(0 50 0 1e-6 1e-6 0.01 0.2)\nRload in 0 50");
    assert_eq!(v["in"], 0.);
    // A phase-shifted SIN starts at its phase value.
    let v = volts("Vsrc in 0 SIN(1 2 1000 0 0 90)\nRload in 0 50");
    assert!((v["in"] - 3.).abs() < 1e-12);
}

#[test]
fn pwl_source_dc_value_is_its_first_point() {
    let v = volts("Vsrc in 0 PWL( 0.0 3.0 1e-3 50.0 )\nRload in 0 50");
    assert_eq!(v["in"], 3.);
}

#[test]
fn explicit_dc_value_wins_over_the_waveform() {
    let v = volts("Vsrc in 0 DC 5 SIN(0 1 1k)\nRload in 0 50");
    assert_eq!(v["in"], 5.);
}

#[test]
fn qualifiers_and_unit_suffixes_are_accepted() {
    let v = volts("Vsrc in 0 DC 5V AC 1V 90\nRload in 0 50");
    assert_eq!(v["in"], 5.);
    // An AC-only source has the SPICE DC value zero.
    let v = volts("Vsrc in 0 AC 1\nRload in 0 50");
    assert_eq!(v["in"], 0.);
    let i = amperes("Isrc in 0 DC 250mA\nRload in 0 50");
    assert_eq!(i["Isrc"], 0.25);
    // The source draws its 0.25 A out of node `in`, so the resistor
    // current (defined from `in` to ground) is the negative of it.
    assert!((i["Rload"] + 0.25).abs() < 1e-15);
}

#[test]
fn continuation_lines_extend_flat_and_hierarchical_cards() {
    // Sampled decks write long PWL tables across '+' continuations.
    let text = "Vsrc in 0 PWL( 0.0 3.0\n+ 1e-3 50.0\n+ 2e-3 50.0 )\nRload in 0 50";
    let v = volts(text);
    assert_eq!(v["in"], 3.);
    // Hierarchical decks share the same '+' continuation joining.
    let hier = ".subckt half a\n+ b\nR1 a b\n+ 1k\nR2 b 0 2k\n.ends\nVsrc in 0 PWL( 0.0 9.0\n+ 1e-3 18.0 )\nX1 in out\n+ half";
    let v = volts(hier);
    assert!((v["out"] - 6.).abs() < 1e-12);
    // A continuation with nothing before it fails closed in both readers.
    assert!(parse("+ 1 2 3\nV1 a 0 5\nR1 a 0 1").is_err());
    assert!(parse("+ 1 2 3\n.subckt d a\nR1 a 0 1\n.ends\nX1 in d\nV1 in 0 5").is_err());
}

#[test]
fn a_waveform_that_jumps_at_zero_starts_with_its_first_level() {
    for card in ["PULSE(3 5 0 0 0 1 2)", "PWL(0 3 0 5)", "PWL(-1 3 0 3 0 5)"] {
        assert_eq!(
            volts(&format!("V1 a 0 {card}\nR1 a 0 1"))["a"],
            3.,
            "{card}"
        );
    }
    // A negative delay moves the start into the pulse.
    let v = volts("V1 a 0 PULSE(0 5 -1u 2u 2u 5u 20u)\nR1 a 0 1");
    assert!((v["a"] - 2.5).abs() < 1e-12);
}

#[test]
fn arguments_take_units_and_loose_parentheses() {
    let last = |card: &str| {
        let circuit = parse(&format!("V1 a 0 {card}\nR1 a 0 1\n.tran 10us 0.25ms"));
        let run = circuit.unwrap().transient().unwrap();
        run.samples.last().unwrap().volts[1].1.into_base()
    };
    for card in [
        "SIN(0 5 1k)",
        "SIN (0 5 1k)",
        "sin ( 0 , 5 , 1k )",
        "SIN 0 5 1k",
        "DC 1 SIN 0 5 1k AC 1 90",
        "SIN(0V 5V 1kHz 0s 0 0)",
        "SIN(0 5000mV 1000Hz)",
        "PWL(0 0 0.25ms 5V)",
        "PWL 0,0 0.25ms,5V",
        "PULSE(0 5V 0.1ms 1us 1us 1ms 2ms)",
    ] {
        assert!((last(card) - 5.).abs() < 1e-12, "{card}");
    }
    for card in [
        "SIN(0 5A 1k)",
        "SIN(0 5 1ms)",
        "PULSE(0 5 1V)",
        "SIN((0 5 1k)",
        "SIN(0 5 1k",
        "SIN 0 5 1k)",
    ] {
        assert!(
            parse(&format!("V1 a 0 {card}\nR1 a 0 1")).is_err(),
            "{card}"
        );
    }
}

#[test]
fn comments_end_a_card() {
    let text =
        "Vsrc in 0 9V ; supply\n; a note\nR1 in out 1k $ upper\n+ ; nothing more\nR2 out 0 2kohms";
    assert!((volts(text)["out"] - 6.).abs() < 1e-12);
    let nested = ".subckt half a b ; pins\nR1 a b 1k\nR2 b 0 2k $ load\n.ends ; half\nV1 in 0 9\nX1 in out half";
    assert!((volts(nested)["out"] - 6.).abs() < 1e-12);
    // A dollar sign inside a name is part of it.
    assert_eq!(volts("V1 a$1 0 9\nR1 a$1 0 1")["a$1"], 9.);
}

#[test]
fn malformed_waveforms_fail_at_parse() {
    for text in [
        "V1 a 0 SIN(1)\nR1 a 0 1",
        "V1 a 0 SIN(0 1 -5)\nR1 a 0 1",
        "V1 a 0 PULSE(0 1 0 0 0 0 0)\nR1 a 0 1",
        "V1 a 0 PWL(0 1 2)\nR1 a 0 1",
        "V1 a 0 PWL(1m 1 0 2)\nR1 a 0 1",
        "V1 a 0 PWL(0 1\nR1 a 0 1",
        "V1 a 0 TRNOISE(1 1n)\nR1 a 0 1",
        "V1 a 0 SFFM(0)\nR1 a 0 1",
        "V1 a 0 SFFM(0 1 -1)\nR1 a 0 1",
        "V1 a 0 AM(1 1 100)\nR1 a 0 1",
        "V1 a 0 AM(1 1 -100 1k)\nR1 a 0 1",
        "V1 a 0 EXP(0)\nR1 a 0 1",
        "V1 a 0 EXP(0 1 0 -1u)\nR1 a 0 1",
        "V1 a 0 EXP(0 1 1m 1u 0.5m)\nR1 a 0 1",
        "V1 a 0 DC\nR1 a 0 1",
        "V1 a 0 5V3\nR1 a 0 1",
        "E1 a 0 b 0 SIN(0 1 1k)\nR1 a 0 1\nR2 b 0 1",
    ] {
        assert!(parse(text).is_err(), "{text}");
    }
}
