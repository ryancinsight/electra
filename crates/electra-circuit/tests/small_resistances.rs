//! Resistances far below the impedance of the circuit around them.
use electra_circuit::{Transient, parse};
use std::fmt::Write;

/// Ladder of inductors and capacitors, as of a line, with a resistance in each section.
fn ladder(ohms: f64) -> Transient {
    const SECTIONS: u32 = 30;
    let count = f64::from(SECTIONS);
    let mut deck = String::from("* ladder\nV1 s 0 PULSE(0 1 1n 2n 2n 1 2)\nR1 s n0 50\n");
    for k in 0..SECTIONS {
        let next = k + 1;
        let [henries, farads] = [250e-9 / count, 100e-12 / count];
        writeln!(
            deck,
            "RS{k} n{k} m{k} {ohms:e}\nL{k} m{k} n{next} {henries:e}\nC{k} n{next} 0 {farads:e}"
        )
        .unwrap();
    }
    writeln!(deck, "R2 n{SECTIONS} 0 50\n.tran 0.1n 20n\n.end").unwrap();
    parse(&deck).unwrap().transient().unwrap()
}

/// The rounding of a potential over a small resistance is a current, which must not charge the
/// capacitors beside it. It did, and the steps went down with the resistance to keep the error
/// of that small: a million of them at 1e-10 ohm.
#[test]
fn they_need_no_shorter_steps() {
    let plain = ladder(1e-6);
    for ohms in [1e-9, 1e-10] {
        let small = ladder(ohms);
        assert!(
            small.stats.accepted < 4 * plain.stats.accepted,
            "{ohms:e}: {} {}",
            small.stats.accepted,
            plain.stats.accepted
        );
        for (a, b) in plain.samples.iter().zip(&small.samples) {
            for ((name, a), (_, b)) in a.volts.iter().zip(&b.volts) {
                let (a, b) = (a.into_base(), b.into_base());
                assert!((a - b).abs() < 1e-5, "{ohms:e} {name}: {a} {b}");
            }
        }
    }
}

/// Without a capacitor at its ends, such a resistance covers the conductances beside it in the
/// factors of the equations.
#[test]
fn they_do_not_cover_the_conductances_beside_them() {
    let run = |ohms: f64| {
        let deck = format!(
            "* series\nV1 a 0 SIN(0 1 1meg)\nR1 a b 50\nRS b c {ohms:e}\nL1 c d 1u\nR3 d 0 10\n\
             C1 d 0 1n\n.tran 10n 1u\n.end"
        );
        parse(&deck).unwrap().transient().unwrap()
    };
    let plain = run(1e-6);
    for ohms in [1e-9, 1e-11, 1e-12] {
        let small = run(ohms);
        let [found, want] = [&small, &plain].map(|run| run.stats.accepted);
        assert!(found < want + want / 4, "{ohms:e}: {found} {want}");
        for (a, b) in plain.samples.iter().zip(&small.samples) {
            for ((name, a), (_, b)) in a.volts.iter().zip(&b.volts) {
                let (a, b) = (a.into_base(), b.into_base());
                assert!((a - b).abs() < 1e-6, "{ohms:e} {name}: {a} {b}");
            }
        }
    }
}
