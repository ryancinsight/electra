//! `M`, `SCALE`, `TC`, `TC1` and `TC2` of resistors, capacitors and inductors.
use electra_circuit::nonlinear::NewtonOptions;
use electra_circuit::{PrintedData, parse_nonlinear, run_control};
use std::f64::consts::TAU;

/// Voltage of 1 mA through the resistor `card` between `a` and the reference.
fn ohms(card: &str, rest: &str) -> f64 {
    let deck = format!("* value\nI1 0 a 1m\n{card}\n{rest}\n.end");
    let deck = parse_nonlinear(&deck).unwrap_or_else(|error| panic!("{card}: {error}"));
    let point = deck.operating_point(NewtonOptions::default()).unwrap();
    let (_, volts) = point.volts.iter().find(|(name, _)| &**name == "a").unwrap();
    volts.into_base() / 1e-3
}

#[test]
fn resistors_follow_their_fields() {
    let warm = ".temp 77";
    for (card, rest, want) in [
        ("R1 a 0 1k M=4", "", 250.),
        ("R1 a 0 1k scale=3 m=2", "", 1500.),
        ("R1 a 0 1k TC=1m", "", 1000.),
        ("R1 a 0 1k TC=1m", warm, 1050.),
        ("R1 a 0 1k tc = 1m , 20u", warm, 1100.),
        ("R1 a 0 1k TC1=1m TC2=20u M=2", warm, 550.),
        ("R1 a 0 R=1k TC1=-2m", warm, 900.),
        ("R1 a 0 1k TC=1m", ".options temp=77 tnom=67", 1010.),
        ("R1 a 0 {2*r} TC={c}", ".param r=500 c=1m\n.temp 77", 1050.),
        (
            "X1 a 0 pair\n.subckt pair p q\nR1 p q 1kOhm M=2\n.ends",
            "",
            500.,
        ),
    ] {
        let found = ohms(card, rest);
        assert!((found / want - 1.).abs() < 1e-9, "{card}: {found} {want}");
    }
}

#[test]
fn capacitors_and_inductors_follow_their_fields() {
    // The susceptance of each at 1 MHz.
    for (card, want) in [
        ("C1 a 0 1n M=3 TC=1m", TAU * 1e6 * 3.15e-9),
        ("C1 a 0 C=1nF scale=2", TAU * 1e6 * 2e-9),
        ("L1 a 0 1u M=4 TC1=-1m", -1. / (TAU * 1e6 * 0.2375e-6)),
    ] {
        let deck = format!(
            "* value\nI1 0 a 0 AC 1\nR1 a 0 1g\n{card}\n.ac lin 1 1meg 1meg\n.temp 77\n.end"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let points = deck.ac_sweep(NewtonOptions::default()).unwrap();
        let mut volts = points[0].volts.iter();
        let (_, volts) = volts.find(|(name, _)| &**name == "a").unwrap();
        let found = -1. / volts.into_base().im;
        assert!((found / want - 1.).abs() < 1e-9, "{card}: {found} {want}");
    }
}

#[test]
fn a_changed_value_keeps_its_fields() {
    let report = run_control(
        "* alter\nV1 a 0 6\nR1 a 0 1k M=2\n.control\nalter R1 3k\nop\nprint i(v1)\n.endc\n",
    )
    .unwrap();
    let PrintedData::Scalar(found) = report.prints[0].data else {
        panic!("no scalar");
    };
    assert!((found + 4e-3).abs() < 1e-12, "{found}");
}

#[test]
fn other_fields_are_refused() {
    for card in [
        "R1 a 0 1k TEMP=50",
        "R1 a 0 1k DTEMP=5",
        "R1 a 0 1k M=0",
        "R1 a 0 1k M=-1",
        "R1 a 0 1k M=1 M=2",
        "R1 a 0 1k TC=1m TC1=1m",
        "R1 a 0 1k TC=x",
        "R1 a 0 1k W=1u",
        "R1 a 0 1k 2 M=1",
        "R1 a 0 1k TC=-1",
        "C1 a 0 1n IC=1\nR1 a 0 1",
    ] {
        let deck = format!("* refused\nI1 0 a 1m\n{card}\n.temp 77\n.end");
        let error = parse_nonlinear(&deck)
            .err()
            .unwrap_or_else(|| panic!("{card}"));
        assert!(error.to_string().contains("line 3"), "{card}: {error}");
    }
}
