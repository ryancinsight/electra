//! SPICE title lines across flat, AC and hierarchical decks (aligned with PR #213).
use electra_circuit::{parse, parse_ac};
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

#[test]
fn titled_flat_deck_solves_like_the_untitled_deck() {
    let titled = volts("burst case from ngspice deck\nVsrc in 0 50\nRload in 0 50");
    let plain = volts("Vsrc in 0 50\nRload in 0 50");
    assert_eq!(titled, plain);
    assert_eq!(titled["in"], 50.);
}

#[test]
fn first_line_with_card_traits_is_still_a_card() {
    assert!(parse("R1 a b\nV1 a 0 5\nR2 a 0 5").is_err());
    assert!(parse("V1 a b AC\nV2 a 0 5\nR1 a 0 5").is_err());
    assert!(parse("RC filter 2\nV1 a 0 5\nR1 a 0 5").is_err());
}

#[test]
fn title_only_deck_is_an_empty_circuit_error() {
    assert!(parse("nothing but a title").is_err());
}

#[test]
fn titled_ac_deck_parses() {
    let deck = parse_ac("the lowpass filter\nR1 in out 1k\nC1 out 0 1u\nV1 in 0 AC 1").unwrap();
    assert_eq!(deck.title(), Some("the lowpass filter"));
    parse_ac("R1 in out 1k\nC1 out 0 1u\nV1 in 0 AC 1").unwrap();
}

#[test]
fn titled_hierarchical_deck_solves() {
    let text = "two dividers in a trenchcoat\nX1 a half\nV1 a 0 10\n.subckt half p\nR1 p q 1k\nR2 q 0 1k\n.ends";
    let v = volts(text);
    assert_eq!(v["a"], 10.);
}

#[test]
fn continuation_cannot_attach_to_a_title_line() {
    assert!(parse("the lowpass filter\n+ in 0 5\nR1 in 0 10").is_err());
    assert!(
        parse("the lowpass filter\n+ in 0 5\n.subckt d a b\nR1 a b 1\n.ends\nX1 in 0 d").is_err()
    );
}
