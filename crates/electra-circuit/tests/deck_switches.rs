//! Switches (`S` and `W` cards) and sources that sense the current of an inductor.
use electra_circuit::nonlinear::{NewtonOptions, TransientAccuracy};
use electra_circuit::{Transient, parse, parse_nonlinear};

fn op(deck: &str, node: &str) -> f64 {
    let deck = parse_nonlinear(deck).unwrap();
    let point = deck.operating_point(NewtonOptions::default()).unwrap();
    let volts = point.volts.iter().find(|(name, _)| &**name == node);
    volts.unwrap().1.into_base()
}

fn column(run: &Transient, node: &str) -> Vec<(f64, f64)> {
    let find = |sample: &electra_circuit::TranSample| {
        let volts = sample.volts.iter().find(|(name, _)| &**name == node);
        (sample.time.into_base(), volts.unwrap().1.into_base())
    };
    run.samples.iter().map(find).collect()
}

/// Resistance on the smooth course between an open and a closed switch.
fn course(control: f64, [open, closed]: [f64; 2], [high, low]: [f64; 2]) -> f64 {
    let x = ((control - 0.5 * (open + closed)) / (0.5 * (closed - open))).clamp(-1., 1.);
    let half = 0.5 * (high.ln() - low.ln());
    (0.5 * (high.ln() + low.ln()) - half * (1.5 * x - 0.5 * x * x * x)).exp()
}

#[test]
fn resistance_follows_the_control() {
    for control in [-1., 0.4, 0.5, 0.7, 1., 1.2, 1.5, 3.] {
        for (card, ends, ohms) in [
            ("SW(VT=1 VH=-0.5 RON=2 ROFF=1meg)", [0.5, 1.5], [1e6, 2.]),
            (
                "VSWITCH(VON=0.5 VOFF=1.5 RON=2 ROFF=1meg)",
                [1.5, 0.5],
                [1e6, 2.],
            ),
            ("VSWITCH", [0., 1.], [1e6, 1.]),
        ] {
            let deck = format!(
                "* s\nV1 a 0 10\nR1 a b 1k\nVc c 0 {control}\nS1 b 0 c 0 m\n.model m {card}\n.end"
            );
            let r = course(control, ends, ohms);
            let (want, found) = (10. * r / (1e3 + r), op(&deck, "b"));
            assert!(
                (found / want - 1.).abs() < 1e-6,
                "{card} {control}: {found} {want}"
            );
        }
        let deck = format!(
            "* w\nV1 a 0 10\nR1 a b 1k\nIc 0 c {control}\nVs c 0 0\nW1 b 0 Vs m\n\
             .model m ISWITCH(ION=1.5 IOFF=0.5 RON=2 ROFF=1meg)\n.end"
        );
        let r = course(control, [0.5, 1.5], [1e6, 2.]);
        let (want, found) = (10. * r / (1e3 + r), op(&deck, "b"));
        assert!(
            (found / want - 1.).abs() < 1e-6,
            "W {control}: {found} {want}"
        );
    }
}

/// A switch in a subcircuit charges a capacitor and lets it go.
#[test]
fn a_switch_charges_a_capacitor() {
    let deck = "* charge\n.subckt gate p n c params: r=10\nS1 p n c 0 m\n\
                .model m SW(VT=2.5 VH=-0.5 RON={r} ROFF=1t)\n.ends\nV1 a 0 5\n\
                Vc c 0 PULSE(0 5 10n 1n 1n 100n 1u)\nX1 a b c gate r=100\nC1 b 0 100p\nR2 b 0 1g\n\
                .tran 1n 200n\n.end";
    let run = parse_nonlinear(deck)
        .unwrap()
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let wave = column(&run, "b");
    let at = |t: f64| wave.iter().find(|(at, _)| *at >= t).unwrap();
    assert!(at(9e-9).1.abs() < 1e-2);
    // From 30 ns to 50 ns the switch is closed with 100 ohm.
    let ((t0, v0), (t1, v1)) = (at(30e-9), at(50e-9));
    let want = 5. - (5. - v0) * (-(t1 - t0) / 1e-8).exp();
    assert!((v1 - want).abs() < 1e-3, "{v1} {want}");
    assert!((at(195e-9).1 - at(125e-9).1).abs() < 1e-3);
}

#[test]
fn sources_sense_the_current_of_an_inductor() {
    let deck = |sensed: &str| {
        format!(
            "* sense\nV1 a 0 PULSE(0 1 0 1n 1n 1 2)\nR1 a b 50\nL1 b 0 1u\n{sensed}\nR2 c 0 10\n\
             .tran 1n 100n\n.end"
        )
    };
    let compare = |run: &Transient, gain: f64| {
        for ((t, sensed), (_, b)) in column(run, "c").into_iter().zip(column(run, "b")) {
            let source = (t / 1e-9).min(1.);
            let current = (source - b) / 50.;
            assert!((sensed - gain * current).abs() < 1e-6, "{t:e} {sensed}");
        }
        assert!(column(run, "c").iter().any(|(_, v)| *v > 0.009 * gain));
    };
    for (card, gain) in [("F1 0 c L1 2", 20.), ("H1 c 0 l1 30", 30.)] {
        let run = parse(&deck(card)).unwrap().transient().unwrap();
        compare(&run, gain);
    }
    for (card, gain) in [
        ("F1 0 c L1 2", 20.),
        ("B1 0 c I=2*I(L1)", 20.),
        ("B1 0 c I=I(L1)\nB2 0 c I=I(L1)", 20.),
        ("F1 0 c L1 1\nB2 0 c I=I(L1)", 20.),
    ] {
        let run = parse_nonlinear(&deck(card))
            .unwrap()
            .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
            .unwrap();
        compare(&run, gain);
    }
    let nested = ".subckt s a c\nL1 a 0 1u\nF1 0 c L1 2\n.ends\nV1 a 0 PULSE(0 1 0 1n 1n 1 2)\n\
                  R1 a b 50\nX1 b c s\nR2 c 0 10\n.tran 1n 100n\n";
    compare(&parse(nested).unwrap().transient().unwrap(), 20.);
}

#[test]
fn wrong_switches_are_named() {
    for (cards, reason) in [
        ("S1 b 0 c 0 m\n.model m SW(VT=1 VH=0.1)", "VH below zero"),
        ("S1 b 0 c 0 m\n.model m SW(VT=1)", "VH below zero"),
        ("W1 b 0 V1 m\n.model m CSW(IT=1m)", "IH below zero"),
        (
            "S1 b 0 c 0 m\n.model m VSWITCH(RON=0)",
            "positive resistances",
        ),
        (
            "S1 b 0 c 0 m\n.model m VSWITCH(VON=1 VOFF=1)",
            "different controls",
        ),
        ("S1 b 0 c 0 m\n.model m VSWITCH(LSER=1n)", "lser"),
        ("W1 b 0 V1 m\n.model m VSWITCH", "another kind"),
        ("S1 b 0 c 0 m\n.model m ISWITCH", "another kind"),
        ("W1 b 0 V1", "expected"),
        ("W1 b 0", "expected"),
        ("W1 b", "expected"),
        ("W1 b 0 R1 m\n.model m ISWITCH", "R1"),
        ("D1 b 0 m\n.model m VSWITCH", "another kind"),
    ] {
        let deck = format!("* x\nV1 a 0 1\nVc c 0 1\nR1 a b 1k\n{cards}\n.end");
        let found = match parse_nonlinear(&deck) {
            Err(error) => error.to_string(),
            Ok(deck) => {
                let point = deck.operating_point(NewtonOptions::default());
                point.map(|_| ()).expect_err(cards).to_string()
            }
        };
        let found = found.to_ascii_lowercase();
        assert!(
            found.contains(&reason.to_ascii_lowercase()),
            "{cards}: {found}"
        );
    }
}

/// The transient of a linear deck and that of a deck with devices start in the same state.
#[test]
fn loops_of_inductors_start_as_in_linear_decks() {
    let decks = [
        // A controlled source that depends on the current is a resistance.
        "V1 a 0 5\nH1 a out Vs 10\nL1 out x 1u\nVs x 0 0\n.tran 10n 1u",
        "V1 a 0 5\nH1 a out L1 10\nL1 out 0 1u\n.tran 10n 1u",
        "V1 a 0 5\nH1 a b Vs 0.1\nL1 b x 10u\nVs x o 0\nE1 o 0 a 0 0.5\n.tran 10n 1u",
        // Ones that do not need a loop.
        "V1 a 0 0\nE1 b 0 a 0 2\nL1 b 0 1u\nR1 b 0 1\n.tran 10n 1u",
        // The flux, not the order, splits a current.
        "I1 0 b 1\nR1 b 0 10\nL1 b 0 1u\nL2 b 0 2u\n.tran 10n 1u",
        "I1 0 b 1\nR1 b 0 10\nL2 b 0 2u\nL1 0 b 1u\nL3 b 0 3u\n.tran 10n 1u",
        "I1 0 b 1\nR1 b 0 10\nL1 b 0 1u\nL2 b 0 1u\nK1 L1 L2 0.5\n.tran 10n 1u",
        "I1 0 b 1\nR1 b 0 10\nL1 b 0 4u\nL2 c 0 1u\nL3 c b 2u\nK1 L1 L2 0.5\nK2 L1 L3 -0.3\n.tran 10n 1u",
        "I1 0 b 1\nR1 b 0 10\nL1 b 0 1u\nL2 b m 2u\nVm m 0 0\nF1 0 c Vm 10\nR2 c 0 1\n\
         L3 b 0 2u\n.tran 10n 1u",
        // The voltage of a controlled source has a flux, too.
        "I0 0 1 1\nL1 1 0 1u\nE1 2 0 1 0 2\nL2 2 0 1u\n.tran 10n 1u",
        "I0 0 1 1\nR0 1 0 10\nL1 1 0 1u\nE1 2 0 1 0 2\nVs 2 3 0\nF1 1 0 Vs 2\nL2 3 0 1u\n.tran 10n 1u",
        // A current that senses another one of the loop, and a chain of two loops.
        "V1 1 2 0\nL2 1 3 1.4u\nI3 2 0 1.4\nF4 2 3 L2 1.2\nL6 3 2 2.3u\nR1 1 0 1k\n.tran 10n 1u",
        "I1 0 4 1\nL1 4 0 1.7u\nL5 4 m 4.9u\nR1 m 0 3\nH6 3 4 L5 3.5\nL0 3 4 1.9u\n.tran 10n 1u",
        "I0 0 1 1\nRg1 1 0 3.7\nRg2 2 0 3.7\nL1 3 1 4.59u\nL2 1 2 3.37u\nL3 1 0 1.13u\nH6 1 3 L2 5.3\n\
         .tran 10n 1u",
    ];
    for deck in decks {
        let deck = format!("* loop\n{deck}\n.end");
        let (options, accuracy) = Default::default();
        let linear = parse(&deck).unwrap().transient().unwrap();
        let other = parse_nonlinear(&deck)
            .unwrap()
            .transient(options, accuracy)
            .unwrap();
        for (a, b) in linear.samples.iter().zip(&other.samples) {
            for ((name, a), (_, b)) in a.amperes.iter().zip(&b.amperes) {
                let (a, b) = (a.into_base(), b.into_base());
                assert!((a - b).abs() < 1e-6, "{deck} {name}: {a} {b}");
            }
            for ((name, a), (_, b)) in a.volts.iter().zip(&b.volts) {
                let (a, b) = (a.into_base(), b.into_base());
                assert!((a - b).abs() < 1e-5, "{deck} {name}: {a} {b}");
            }
        }
    }
    // Any current of a loop that holds a voltage fixes it.
    for name in ["L1", "L2"] {
        let deck =
            format!("* given\nV1 a 0 1\nL1 a b 1u\nL2 b 0 1u\n.ic I({name})=1\n.tran 10n 1u\n.end");
        let (options, accuracy) = Default::default();
        let run = parse_nonlinear(&deck)
            .unwrap()
            .transient(options, accuracy)
            .unwrap();
        for (_, amperes) in run.samples.last().unwrap().amperes.iter().skip(1) {
            assert!(
                (amperes.into_base() - 1.5).abs() < 1e-6,
                "{name} {amperes:?}"
            );
        }
    }
}

/// A given current leaves the others to their fluxes, in any order of the cards.
#[test]
fn a_given_current_leaves_the_split_of_the_others() {
    let cards = ["L1 b 0 1u", "L2 b 0 1u", "L3 b 0 1u"];
    for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
        for (coupling, want) in [("", [0.4, 0.3, 0.3]), ("K1 L1 L2 0.5\n", [0.4, 0.2, 0.4])] {
            let lines = order.map(|at| cards[at]).join("\n");
            let deck = format!(
                "* ic\nI1 0 b 1\nR1 b 0 10\n{lines}\n{coupling}.ic I(L1)=0.4\n.tran 10n 1u\n.end"
            );
            let deck = parse_nonlinear(&deck).unwrap();
            let (options, accuracy) = Default::default();
            let run = deck.transient(options, accuracy).unwrap();
            for (at, want) in want.into_iter().enumerate() {
                let name = format!("L{}", at + 1);
                let mut amperes = run.samples[0].amperes.iter();
                let found = amperes.find(|(known, _)| **known == *name).unwrap().1;
                assert!(
                    (found.into_base() - want).abs() < 1e-9,
                    "{order:?} {name} {found:?}"
                );
            }
        }
    }
}

/// Given potentials and currents change what a loop of inductors shares, and no circulating
/// current is left.
#[test]
fn given_potentials_leave_no_current_in_loops() {
    let start = |cards: &str| {
        let deck = parse_nonlinear(&format!("* clamp\n{cards}\n.tran 10n 1u\n.end")).unwrap();
        let (options, accuracy) = Default::default();
        let run = deck.transient(options, accuracy).unwrap();
        let amperes = run.samples[0].amperes.iter();
        let inductors = amperes.filter(|(name, _)| name.starts_with('L') && !name.contains('#'));
        inductors.map(|(_, i)| i.into_base()).collect::<Vec<f64>>()
    };
    let feed = "V1 a 0 1\nR1 a b 1\nC1 b 0 1n\nR2 b c 1\n";
    for (cards, want) in [
        ("L1 c 0 1u\nL2 c 0 2u\n.ic V(b)=0", vec![0., 0.]),
        ("L1 c 0 1u\nL2 c 0 2u\n.ic V(b)=3", vec![2., 1.]),
        // Another loop, through ground, with a given potential.
        (
            "L1 c 0 1u\nL2 c 0 2u\nR3 a d 1\nC2 d 0 1n\nL3 d 0 1u\n.ic V(b)=0 V(d)=0.5",
            vec![0., 0., 1.],
        ),
        // With the node of the loop itself given, its inductors keep their currents.
        ("L1 c 0 1u\nL2 c 0 2u\n.ic V(c)=0.2", vec![1. / 3., 1. / 6.]),
        // A given current in front of the loop, which another source senses.
        (
            "L1 c 0 1u\nL2 c 0 2u\nL3 c d 1u\nR3 d 0 1\nF1 0 e L3 1\nR4 e 0 1\n.ic I(L3)=0.1 V(b)=1.1",
            vec![2. / 3., 1. / 3., 0.1],
        ),
    ] {
        let found = start(&format!("{feed}{cards}"));
        for (found, want) in found.iter().zip(&want) {
            assert!((found - want).abs() < 1e-9, "{cards}: {found} {want}");
        }
        assert_eq!(found.len(), want.len());
    }
}

#[test]
fn a_switch_without_its_model_says_so() {
    let deck = parse_nonlinear("* s\nV1 b 0 1\nV2 c 0 1\nS1 b 0 c 0 mm\n.end");
    let error = deck.err().unwrap();
    assert!(error.to_string().contains("unknown model mm"), "{error}");
}
