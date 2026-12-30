//! The `.tran` request at the deck boundary: directive, control-block
//! command, validation, and the hierarchy reader.
use electra_circuit::{Time, TranSpec, parse};

fn seconds(t: f64) -> Time {
    Time::from_base(t)
}

#[test]
fn directive_is_stored_with_its_defaults() {
    let circuit = parse("V1 a 0 5\nR1 a 0 50\n.tran 1u 20m").unwrap();
    assert_eq!(
        circuit.tran_spec(),
        Some(TranSpec {
            step: seconds(1e-6),
            stop: seconds(20e-3),
            start: seconds(0.),
            max_step: None,
        })
    );
    let circuit = parse("V1 a 0 5\nR1 a 0 50\n.tran 1u 20m 5m 2u").unwrap();
    let spec = circuit.tran_spec().unwrap();
    assert_eq!(spec.start, seconds(5e-3));
    assert_eq!(spec.max_step, Some(seconds(2e-6)));
    assert_eq!(spec.internal_step(), seconds(2e-6));
}

#[test]
fn control_block_tran_is_the_executed_request() {
    let text = "V1 a 0 PULSE(0 1 0)\nR1 a 0 50\n.control\ntran 1u 20m\n.endc\n.end";
    let circuit = parse(text).unwrap();
    assert_eq!(circuit.tran_spec().unwrap().stop, seconds(20e-3));
    // The control command wins over a .tran directive.
    let text = "V1 a 0 5\nR1 a 0 50\n.tran 1u 10m\n.control\ntran 2u 20m\n.endc";
    let spec = parse(text).unwrap().tran_spec().unwrap();
    assert_eq!((spec.step, spec.stop), (seconds(2e-6), seconds(20e-3)));
}

#[test]
fn hierarchy_decks_carry_the_directive_and_control_block() {
    let text = ".subckt load a b\nR1 a b 50\n.ends\nV1 in 0 5\nX1 in 0 load\n.tran 1u 20m";
    let circuit = parse(text).unwrap();
    assert_eq!(circuit.tran_spec().unwrap().stop, seconds(20e-3));
    let text = ".subckt load a b\nR1 a b 50\n.ends\nV1 in 0 5\nX1 in 0 load\n.tran 1u 10m\n.control\ntran 2u 20m\n.endc";
    let spec = parse(text).unwrap().tran_spec().unwrap();
    assert_eq!((spec.step, spec.stop), (seconds(2e-6), seconds(20e-3)));
}

#[test]
fn malformed_requests_fail_at_parse() {
    for text in [
        "V1 a 0 5\nR1 a 0 50\n.tran 1u",
        "V1 a 0 5\nR1 a 0 50\n.tran 0 20m",
        "V1 a 0 5\nR1 a 0 50\n.tran 1u -1",
        "V1 a 0 5\nR1 a 0 50\n.tran 1u 20m 25m",
        "V1 a 0 5\nR1 a 0 50\n.tran 1u 20m 0 0",
        "V1 a 0 5\nR1 a 0 50\n.tran 1u 20m\n.tran 1u 30m",
        "V1 a 0 5\nR1 a 0 50\n.tran 1u 20m UIC",
        "V1 a 0 5\nR1 a 0 50\n.control\nforeach x 1 2\n.endc",
        "V1 a 0 5\nR1 a 0 50\n.control\ntran 1u 20m",
        "V1 a 0 5\nR1 a 0 50\n.control\ntran 1u 20m\ntran 1u 30m\n.endc",
        ".subckt load a b\n.tran 1u 1m\nR1 a b 50\n.ends\nX1 in 0 load\nV1 in 0 5",
        ".subckt load a b\n.control\ntran 1u 1m\n.endc\nR1 a b 50\n.ends\nX1 in 0 load\nV1 in 0 5",
    ] {
        assert!(parse(text).is_err(), "{text}");
    }
    // No request is stored when the deck carries none.
    assert_eq!(parse("V1 a 0 5\nR1 a 0 50").unwrap().tran_spec(), None);
}
