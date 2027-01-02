//! Resistances far below the impedance of the circuit around them.
use electra_circuit::nonlinear::{NewtonOptions, ShootingSpec, TransientAccuracy};
use electra_circuit::{Time, Transient, parse, parse_nonlinear};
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

/// Between inductors alone, short steps have a solution too, at every accuracy (#517). The current
/// of both inductors is one, so a decay and the step of the source have a closed form.
#[test]
fn they_may_lie_between_inductors() {
    for ohms in [1., 0.1, 1e-2, 2e-3, 1e-3, 1e-5, 1e-6, 1e-8, 1e-10] {
        let deck = format!(
            "* cut\nI0 0 1 1\nRg2 2 0 10\nL1 1 2 3u\nRs 1 4 {ohms:e}\nL2 4 3 3u\n\
             V6 0 3 PULSE(0 1 20n 1n 1n 1)\n.tran 1n 60n\n.end"
        );
        for (accuracy, allowed) in [
            (TransientAccuracy::default(), 1e-6),
            (TransientAccuracy::FINEST, 1e-9),
        ] {
            let deck = electra_circuit::parse_nonlinear(&deck).unwrap();
            let run = deck.transient(Default::default(), accuracy).unwrap();
            let count = run.stats.accepted + run.stats.rejected_lte + run.stats.rejected_newton;
            println!("{ohms:e} {:?}", run.stats);
            assert!(count < 1_000, "{ohms:e}: {count}");
            let found = run.samples.last().unwrap();
            // I(L1) = I0 - I(L2). The loop L1, L2, Rg, V6 has 6 µH and 10 Ω.
            let current = found.amperes.get("L1").unwrap().into_base();
            let tau = 6e-6 / (10. + ohms);
            let start = ohms / (10. + ohms);
            let ramp = |t: f64| t + tau * (-t / tau).exp_m1();
            let drive = (ramp(40e-9) - ramp(39e-9)) / 1e-9 / (10. + ohms);
            let want = start - drive;
            assert!(
                (current - want).abs() < allowed,
                "{ohms:e} {current} {want}"
            );
        }
    }
}

/// The sample at a jump shows a fast charge before it has moved, also beside a tiny resistance
/// between inductors (#523).
#[test]
fn a_jump_beside_them_has_its_value() {
    for ohms in [1e-3, 1e-6, 1e-8, 1e-11] {
        let deck = format!(
            "* jump\nI0 0 1 1\nRg 2 0 10\nL1 1 2 3u\nRs 1 4 {ohms:e}\nL2 4 3 3u\n\
             V6 0 3 PWL(0 0 20n 0 20n 1)\nRr 3 9 1\nCr 9 0 0.1p\n.tran 5n 60n\n.end"
        );
        let deck = electra_circuit::parse_nonlinear(&deck).unwrap();
        let run = deck
            .transient(Default::default(), TransientAccuracy::default())
            .unwrap();
        let volts = |at: usize| run.samples[at].volts.get("9").unwrap().into_base();
        assert!(volts(4).abs() < 1e-2, "{ohms:e} {}", volts(4));
        assert!((volts(5) + 1.).abs() < 1e-3, "{ohms:e} {}", volts(5));
    }
}

/// Sources before and after them in the deck keep their currents, and so does what senses these.
#[test]
fn sources_around_them_keep_their_currents() {
    for sensing in ["", "F1 0 7 V6 3\nR7 7 0 2\nH1 8 0 V9 4\nR8 8 0 1\n"] {
        let run = |ohms: &str| {
            let deck = format!(
                "* order\nV9 9 0 2\nR9 9 0 5\nI0 0 1 1\nRg 2 0 10\nL1 1 2 3u\nRs 1 4 {ohms}\n\
                 L2 4 3 3u\nV6 0 3 PULSE(0 1 20n 1n 1n 1)\n{sensing}.tran 1n 60n\n.end"
            );
            let deck = electra_circuit::parse_nonlinear(&deck).unwrap();
            let run = deck.transient(Default::default(), TransientAccuracy::default());
            let run = run.unwrap();
            let last = run.samples.last().unwrap();
            let volts = last.volts.iter().map(|(_, volts)| volts.into_base());
            let amperes = last.amperes.iter().map(|(_, amperes)| amperes.into_base());
            volts.chain(amperes).collect::<Vec<f64>>()
        };
        // Only the second one has its own current.
        for (before, after) in run("10.1m").into_iter().zip(run("9.9m")) {
            assert!((before - after).abs() < 1e-3, "{sensing}: {before} {after}");
        }
    }
}

/// The lead of a diode between inductors needs no more iterations than before (#517).
#[test]
fn a_diode_between_inductors_keeps_its_iterations() {
    let deck = "* lead\n.model D1 D(IS=1e-9 RS=9m CJO=50p TT=5n)\nV1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\n\
                L1 1 3 50n\nD1 3 4 D1\nL2 4 5 10n\nR1 5 0 10\nC1 5 0 1n\n.tran 1n 200n\n.end";
    let deck = electra_circuit::parse_nonlinear(deck).unwrap();
    let run = deck.transient(Default::default(), TransientAccuracy::LINEAR);
    let count = run.unwrap().stats.newton_iterations;
    assert!(count < 25_000, "{count}");
}

/// A diode that is on holds a charge, whose conductance in a very short step hides that of the
/// inductors on both sides. The values are those of ngspice with steps of 5 ps.
#[test]
fn a_diode_between_inductors_has_a_short_run() {
    const NGSPICE: [(usize, f64); 7] = [
        (12, 1.086946),
        (30, 5.625016),
        (48, 4.528736),
        (60, 0.945015),
        (100, 0.162581),
        (130, 5.632963),
        (160, 0.942977),
    ];
    let cases = [
        ("50n", "10n", &NGSPICE[..]),
        ("200n", "10n", &[]),
        // Each short step after the corner at 47 ns has a solution, but one of rounding.
        ("10n", "1f", &[]),
    ];
    for (before, behind, known) in cases {
        let deck = format!(
            "* d\n.model D1 D(IS=1e-9 RS=1m CJO=50p TT=5n)\n\
             V1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\nL1 1 3 {before}\nD1 3 4 D1\n\
             L2 4 5 {behind}\nR1 5 0 10\nC1 5 0 1n\n.tran 1n 200n\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let run = deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR);
        let run = run.unwrap();
        assert!(run.stats.accepted < 20_000, "{:?}", run.stats);
        for (at, volts) in known {
            let found = run.samples[*at].volts.get("5").unwrap().into_base();
            assert!((found - volts).abs() < 3e-4, "{at}: {found} {volts}");
        }
    }
}

/// A tie that is lost beside the conductance of the resistance does not hold its nodes.
#[test]
fn a_weak_tie_holds_no_tiny_resistance() {
    for tie in ["Rt 3 0 1meg", "Rt 3 t 1meg\nCt t 0 1f"] {
        let runs = ["1p", "1u"].map(|ohms| {
            let deck = format!(
                "* t\nV1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\nL1 1 3 50n\nRs 3 4 {ohms}\n{tie}\n\
                 L2 4 5 10n\nR1 5 0 10\nC1 5 0 1n\n.tran 1n 200n\n.end\n"
            );
            let deck = parse_nonlinear(&deck).unwrap();
            let run = deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR);
            run.unwrap()
        });
        for (tiny, small) in runs[0].samples.iter().zip(&runs[1].samples) {
            let [a, b] = [tiny, small].map(|s| s.volts.get("5").unwrap().into_base());
            assert!((a - b).abs() < 2e-4, "{a} {b}");
        }
    }
}

/// Rings after a ramp of 10 ps. Their first steps have a large error that is not rounding, so no
/// longer step may go past them to the 5 V at which they end.
#[test]
fn a_ring_after_a_corner_is_not_passed_over() {
    let ring = |parts: [&str; 3], accuracy| {
        let [ohms, henries, farads] = parts;
        let deck = format!(
            "* ring\nV1 1 0 PWL(0 0 1.999m 0 1.99900001m 5 10 5)\nR1 1 2 {ohms}\n\
             L1 2 3 {henries}\nC1 3 0 {farads}\n.tran 1m 3m\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let run = deck.transient(NewtonOptions::default(), accuracy).unwrap();
        run.samples[2].volts.get("3").unwrap().into_base()
    };
    // Periods of 4.4 ns and 0.2 ns.
    let slow = ring(["0.1", "100n", "5p"], TransientAccuracy::LINEAR);
    assert!((slow - 2.323).abs() < 0.1, "{slow}");
    for parts in [["0.1", "100n", "5p"], ["1m", "1n", "1p"]] {
        let volts = ring(parts, TransientAccuracy::default());
        assert!((volts - 5.).abs() > 0.5, "{parts:?}: {volts}");
    }
}

/// The same at the finest accuracy, where the steps after a corner are shortest.
#[test]
fn islands_of_inductors_keep_the_finest_accuracy() {
    let parts = [
        "D1 3 4 D1",
        "Rs 3 4 1p\nRt 3 0 1meg",
        // Two islands with a shared inductor between them.
        "D1 3 m D1\nLm m n 1n\nR2 n 4 1u",
    ];
    for middle in parts {
        let deck = format!(
            "* i\n.model D1 D(IS=1e-9 RS=1m CJO=50p TT=5n)\nV1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\n\
             L1 1 3 50n\n{middle}\nL2 4 5 10n\nR1 5 0 10\nC1 5 0 1n\n.tran 1n 110n\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let [fine, finest] = [TransientAccuracy::LINEAR, TransientAccuracy::FINEST]
            .map(|accuracy| deck.transient(NewtonOptions::default(), accuracy).unwrap());
        for (a, b) in fine.samples.iter().zip(&finest.samples) {
            let [a, b] = [a, b].map(|sample| sample.volts.get("5").unwrap().into_base());
            assert!((a - b).abs() < 1e-4, "{middle}: {a} {b}");
        }
    }
}

/// The state at the end of 20 periods, by which the run has settled, is that of shooting.
#[test]
fn a_periodic_state_has_islands_too() {
    let deck = "* p\n.model D1 D(IS=1e-9 RS=10m CJO=50p TT=5n)\nV1 1 0 SIN(0 5 1meg)\n\
                L1 1 3 1u\nD1 3 4 D1\nL2 4 5 1u\nR1 5 0 10\nC1 5 0 10n\n.tran 10n 20u\n.end\n";
    let deck = parse_nonlinear(deck).unwrap();
    let options = NewtonOptions::default();
    let run = deck.transient(options, TransientAccuracy::LINEAR).unwrap();
    let spec = ShootingSpec {
        samples_per_period: 100,
        ..ShootingSpec::new(Time::from_base(1e-6))
    };
    let found = deck
        .shooting_pss(&spec, options, TransientAccuracy::LINEAR)
        .unwrap();
    for (a, b) in run.samples[1900..].iter().zip(&found.waveform.samples) {
        let [a, b] = [a, b].map(|sample| sample.volts.get("5").unwrap().into_base());
        assert!((a - b).abs() < 1e-3, "{a} {b}");
    }
}

/// Only an inductor leads to the gate, whose charge flows out through the channel side.
#[test]
fn a_gate_behind_an_inductor_takes_its_charge() {
    let model = "VDMOS(VTO=2 KP=5 RD=10m RS=5m CGS=1n CGDMAX=1n CGDMIN=100p CJO=300p IS=1e-12)";
    let run = |inductor: &str, accuracy| {
        let deck = format!(
            "* g\n.model M1 {model}\nV1 in 0 PULSE(0 5 5n 2n 2n 40n 100n)\nR1 in a 10\n\
             {inductor}\nM1 d g 0 M1\nRD dd d 10\nVD dd 0 10\n.tran 1n 60n\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        deck.transient(NewtonOptions::default(), accuracy).unwrap()
    };
    let fine = TransientAccuracy::LINEAR;
    // A large resistance beside the inductor ties the gate to the rest without an island.
    let (island, tied) = (run("L1 a g 20n", fine), run("L1 a g 20n\nRt a g 1g", fine));
    for (a, b) in island.samples.iter().zip(&tied.samples) {
        for node in ["g", "d"] {
            let [a, b] = [a, b].map(|sample| sample.volts.get(node).unwrap().into_base());
            assert!((a - b).abs() < 1e-3, "{node}: {a} {b}");
        }
    }
    assert!(
        run("L1 a g 20n", TransientAccuracy::default())
            .stats
            .accepted
            < 1000
    );
}

/// A behavioral current leaves the island of the diode, as one of a source does.
#[test]
fn a_behavioral_current_leaves_an_island() {
    let run = |source: &str, accuracy| {
        let deck = format!(
            "* b\n.model D1 D(IS=1e-9 RS=1m CJO=50p TT=5n)\nV1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\n\
             L1 1 3 50n\nD1 3 4 D1\nL2 4 5 10n\nR1 5 0 10\nC1 5 0 1n\n{source}\n.tran 1n 110n\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        deck.transient(NewtonOptions::default(), accuracy).unwrap()
    };
    let fine = TransientAccuracy::LINEAR;
    for (behavioral, linear) in [
        ("B1 4 0 I=0.01*V(5)", "G1 4 0 5 0 0.01"),
        ("B1 4 3 I=0.01*V(5)", "G1 4 3 5 0 0.01"),
    ] {
        let (a, b) = (run(behavioral, fine), run(linear, fine));
        for (a, b) in a.samples.iter().zip(&b.samples) {
            let [a, b] = [a, b].map(|sample| sample.volts.get("5").unwrap().into_base());
            assert!((a - b).abs() < 1e-4, "{behavioral}: {a} {b}");
        }
    }
    run("B1 4 0 I=0.01*V(5)*V(5)", TransientAccuracy::FINEST);
}

/// Beside the charge of the diode, a tie of some megohms is lost in the shortest steps.
#[test]
fn a_tie_beside_an_inductor_is_lost_in_short_steps() {
    for tie in ["Rt 1 3 10meg", "Rt 4 5 1g"] {
        let deck = format!(
            "* t\n.model D1 D(IS=1e-9 RS=1m CJO=50p TT=5n)\nV1 1 0 PULSE(0 5 5n 2n 2n 40n 100n)\n\
             L1 1 3 50n\nD1 3 4 D1\nL2 4 5 10n\nR1 5 0 10\nC1 5 0 1n\nR9 4 3 1meg\n{tie}\n\
             .tran 1n 60n\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let run = |accuracy| deck.transient(NewtonOptions::default(), accuracy).unwrap();
        let (coarse, fine) = (
            run(TransientAccuracy::LINEAR),
            run(TransientAccuracy::FINEST),
        );
        for (a, b) in coarse.samples.iter().zip(&fine.samples) {
            let [a, b] = [a, b].map(|sample| sample.volts.get("5").unwrap().into_base());
            assert!((a - b).abs() < 1e-3, "{tie}: {a} {b}");
        }
    }
}
