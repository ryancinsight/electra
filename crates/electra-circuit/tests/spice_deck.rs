//! Title lines and independent source cards in the form that SPICE decks use.
use electra_ac::Complex64;
use electra_circuit::{Circuit, parse, parse_ac, parse_file};
use std::process::Command;

fn volts(circuit: &Circuit, node: &str) -> f64 {
    let result = circuit.operating_point(Default::default()).unwrap();
    let (_, volts) = result.volts.into_iter().find(|(n, _)| *n == node).unwrap();
    volts.into_base()
}

const DIVIDER: &str = "R1 in out 1k\nR2 out 0 2kOhm\n.op\n.end";

#[test]
fn a_first_line_without_a_trait_of_a_card_is_the_title() {
    for title in [
        "A simple resistor network",
        "RC low pass filter",
        "  Voltage divider -- nominal ",
        "Vin divider",
        "test",
    ] {
        let circuit = parse(&format!("{title}\nVin in 0 9\n{DIVIDER}")).unwrap();
        assert_eq!(circuit.title(), Some(title.trim()));
        assert!((volts(&circuit, "out") - 6.).abs() < 1e-12);
    }
    let circuit = parse(&format!("Vin in 0 9\n{DIVIDER}")).unwrap();
    assert_eq!(circuit.title(), None);
    assert!((volts(&circuit, "out") - 6.).abs() < 1e-12);
}

/// A mistake in a card on the first line must not turn the card into a title.
#[test]
fn a_faulty_card_on_the_first_line_is_reported() {
    for card in [
        "D1 a b model",
        "Dclamp a 0 model",
        "Vin in 0 9x",
        "Rload in out 1kk",
        "Rload in out {load}",
        "Cload in out -.5u",
        ".ac dec 10 1 1k",
        "Rload out gnd",
        "Vin a b AC",
        "+ goes on",
        "RC filter 2",
    ] {
        let error = parse(&format!("{card}\nV9 in 0 9\n{DIVIDER}")).unwrap_err();
        assert_eq!(error.line, 1, "{card}");
        let hint = error.message.ends_with("; begin a title with *");
        assert_eq!(hint, !card.starts_with('.'), "{error}");
    }
}

/// Neither an instance nor its nodes and model need a digit.
#[test]
fn an_instance_on_the_first_line_is_a_part() {
    let deck = "Xamp in out amp\n.subckt amp a b\nR1 a b 1k\n.ends\nV1 in 0 9\nR2 out 0 2k";
    assert!((volts(&parse(deck).unwrap(), "out") - 6.).abs() < 1e-12);
}

#[test]
fn diagnostics_count_the_title_line() {
    let error = parse(&format!("Vin divider\n\nVin in 0 9z\n{DIVIDER}")).unwrap_err();
    assert_eq!(error.line, 3);
    // Two sources that impose different voltages are found after reading.
    let error = parse(&format!("Vb divider\nVa in 0 9\nVb in 0 8\n{DIVIDER}")).unwrap_err();
    assert_eq!(error.line, 3);
}

#[test]
fn source_cards_take_the_constant_part() {
    for (card, want) in [
        ("DC 9", 9.),
        ("dc 9V ac 1V", 9.),
        ("9V AC 1 90", 9.),
        ("AC 1 90 DC 9", 9.),
        ("9000mV", 9.),
        ("AC 1", 0.),
        ("SIN(0 1 1k)", 0.),
        ("DC 0 PULSE(0 5 0 1n 1n 1u 2u)", 0.),
    ] {
        let circuit = parse(&format!("V1 in 0 {card}\n{DIVIDER}")).unwrap();
        assert!((volts(&circuit, "in") - want).abs() < 1e-12, "{card}");
    }
    let circuit = parse("I1 0 out DC 3mA AC 1m\nR2 out 0 2k").unwrap();
    assert!((volts(&circuit, "out") - 6.).abs() < 1e-12);
    for card in [
        "",
        "DC",
        "9 9",
        "DC 9 DC 9",
        "9 DC 9",
        "AC",
        "AC -1",
        "AC 1 AC 1",
        "AC 1 9 9",
        "AC 1 junk",
        "9A",
        "DC 9 AC 1A",
        "TRNOISE(1 1n)",
        "SIN(0)",
    ] {
        let error = parse(&format!("V1 in 0 {card}\n{DIVIDER}")).unwrap_err();
        assert_eq!(error.line, 1, "{card}");
    }
}

/// The values are those that ngspice 42 prints. There `1F` is a femto and `1M` a milli too.
#[test]
fn scale_factors_and_units_read_as_in_spice() {
    for (value, ohms) in [
        ("1MEGohm", 1e6),
        ("1Mohm", 1e-3),
        ("1mil", 25.4e-6),
        ("5ohms", 5.),
        ("10Kohms", 1e4),
        ("1g", 1e9),
        ("1e3k", 1e6),
        ("1F", 1e-15),
    ] {
        let circuit = parse(&format!("I1 0 a 1\nR1 a 0 {value}")).unwrap();
        assert!((volts(&circuit, "a") / ohms - 1.).abs() < 1e-12, "{value}");
    }
    for value in ["2k5", "1kk", "5s", "5volts"] {
        assert!(
            parse(&format!("I1 0 a 1\nR1 a 0 {value}")).is_err(),
            "{value}"
        );
    }
}

#[test]
fn hierarchical_decks_take_titles_and_source_forms() {
    let deck = "Two level divider\n.param supply=9V\n.subckt divider in out\nRa in out 1k\n\
                Rb out 0 2k\n.ends\nVin in 0 DC {supply} AC 1\nXa in out divider\n.op\n.end";
    let circuit = parse(deck).unwrap();
    assert_eq!(circuit.title(), Some("Two level divider"));
    assert!((volts(&circuit, "out") - 6.).abs() < 1e-12);
    let error = parse(&deck.replace("Ra in out 1k", "Ra in out 1q")).unwrap_err();
    assert_eq!(error.line, 4);
}

/// Only the root file has a title. The first line of an included file is a card.
#[test]
fn an_included_file_has_no_title() {
    let folder = std::env::temp_dir().join(format!("electra-title-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let root = folder.join("root.cir");
    std::fs::write(&root, format!("Root deck\n.include part.cir\n{DIVIDER}")).unwrap();
    std::fs::write(folder.join("part.cir"), "Vin in 0 DC 9\n").unwrap();
    let circuit = parse_file(&root).unwrap();
    assert_eq!(circuit.title(), Some("Root deck"));
    std::fs::write(folder.join("part.cir"), "Included sources\nVin in 0 DC 9\n").unwrap();
    let error = parse_file(&root).unwrap_err();
    assert!(error.path.ends_with("part.cir"));
    assert_eq!(error.error.line, 1);
    let output = Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["op".as_ref(), folder.join("part.cir").as_os_str()])
        .output()
        .unwrap();
    std::fs::remove_dir_all(&folder).unwrap();
    // The program names the line that it did not read as a part.
    let notes = String::from_utf8(output.stderr).unwrap();
    assert!(notes.starts_with("title: Included sources\n"), "{notes}");
}

#[test]
fn ac_decks_take_titles_and_ignore_the_constant_part() {
    let deck =
        parse_ac("RC filter\nVin in 0 DC 5V AC 2V 90\nR1 in out 1kOhm\nC1 out 0 1n").unwrap();
    assert_eq!(deck.title(), Some("RC filter"));
    assert_eq!(deck.nodes(), ["0", "in", "out"]);
    let drive = deck.boundary()[1].unwrap().into_base();
    assert_eq!(drive, Complex64::new(0., 2.));
    // The same card can serve the transient analysis, and can go on in the next line.
    let deck =
        parse_ac("RC filter\nVin in 0 SIN(0 1 1k)\n+ AC 2 90 ; drive\nR1 in out 1k\nC1 out 0 1n");
    let drive = deck.unwrap().boundary()[1].unwrap().into_base();
    assert_eq!(drive, Complex64::new(0., 2.));
    for (card, line) in [("DC 5", 2), ("DC x AC 1", 2), ("AC 1 5 5", 2)] {
        let error = parse_ac(&format!("RC filter\nVin in 0 {card}\nR1 in 0 1")).unwrap_err();
        assert_eq!(error.line, line, "{card}");
    }
}
