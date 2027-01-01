//! Nodes where only inductors and current sources meet: their currents have to cancel beyond
//! the working precision, or short steps turn what is left over into a voltage.
use aequitas::systems::si::quantities::Time;
use electra_circuit::nonlinear::{NewtonOptions, NonlinearError, TransientAccuracy};
use electra_circuit::{TranSpec, Transient, parse_nonlinear};

fn attempt(parts: &str, accuracy: TransientAccuracy) -> Result<Transient, NonlinearError> {
    let deck = format!("* cut set\n{parts}\nV6 0 3 PULSE(0 1 20n 1n 1n 1)\n.end");
    let time = |t: f64| Time::from_base(t);
    let spec = TranSpec {
        step: time(1e-9),
        stop: time(60e-9),
        start: time(0.),
        max_step: None,
    };
    let net = parse_nonlinear(&deck).unwrap();
    let net = net.build().unwrap();
    net.transient_within(spec, NewtonOptions::default(), accuracy)
}

fn run(parts: &str, accuracy: TransientAccuracy) -> Transient {
    attempt(parts, accuracy).unwrap_or_else(|e| panic!("{parts} {accuracy:?} {e:?}"))
}

fn volts(run: &Transient, name: &str) -> f64 {
    let end = run.samples.last().unwrap();
    let node = end.volts.iter().find(|(n, _)| &**n == name);
    node.unwrap().1.into_base()
}

/// Current of a loop of `henries` and 10 Ω that the edge has charged, at the last output.
fn current(henries: f64) -> f64 {
    let (tau, edge, end) = (henries / 10., 1e-9, 40e-9);
    // Response to a ramp from 0 to 1 V over the edge, at a time after it.
    let ramp = |t: f64| t + tau * (-t / tau).exp_m1();
    (ramp(end) - ramp(end - edge)) / edge / 10.
}

#[test]
fn steps_do_not_shrink_where_only_inductors_and_sources_meet() {
    let decks = [
        ("I0 0 1 1\nRg2 2 0 10\nL1 1 2 3u\nL2 1 3 3u", 6e-6),
        // Coupled ones in series add twice the mutual inductance.
        (
            "I0 0 1 1\nRg2 2 0 10\nL1 2 1 3u\nL2 1 3 3u\nK1 L1 L2 0.5",
            9e-6,
        ),
    ];
    for (deck, henries) in decks {
        for (accuracy, steps, error) in [
            (TransientAccuracy::default(), 100, 3e-5),
            (TransientAccuracy::LINEAR, 200, 1e-7),
            (TransientAccuracy::FINEST, 1000, 1e-9),
        ] {
            let run = run(deck, accuracy);
            let (stats, found) = (run.stats, volts(&run, "2"));
            assert!(stats.accepted < steps, "{deck} {stats:?}");
            assert!(stats.rejected_lte <= stats.accepted / 4, "{deck} {stats:?}");
            // Without the edge all of the current goes the way without resistance.
            let expected = -10. * current(henries);
            assert!(
                (found - expected).abs() < error,
                "{deck} {found} {expected} {stats:?}"
            );
        }
    }
}

/// The cut set holds more than one node, and a short step gives conductances that are lost
/// beside that of the small resistance.
#[test]
fn a_small_resistance_between_the_inductors_does_not_stop_the_run() {
    for (ohms, accuracy) in [
        ("1m", TransientAccuracy::default()),
        ("1m", TransientAccuracy::LINEAR),
        ("10u", TransientAccuracy::LINEAR),
    ] {
        let deck = format!("I0 0 1 1\nRg2 2 0 10\nL1 1 2 3u\nRs 1 4 {ohms}\nL2 4 3 3u");
        let run = run(&deck, accuracy);
        let (stats, found) = (run.stats, volts(&run, "2"));
        assert!(stats.accepted < 200, "{ohms} {stats:?}");
        // The resistance takes up to its own voltage at 1 A, over 10 Ω.
        assert!(
            (found + 10. * current(6e-6)).abs() < 1.1e-3,
            "{ohms} {found} {stats:?}"
        );
    }
}

/// Steps that have a solution but miss a fast ring are no way out of short ones without any.
#[test]
fn a_ring_beside_a_tiny_resistance_is_right_or_an_error() {
    let parts = |middle: &str| {
        format!("I0 0 1 1\nRg 2 0 10\nL1 1 2 3u\n{middle} 3 3u\nRr 3 9 1\nLr 9 10 1n\nCr 10 0 10p")
    };
    let exact = run(&parts("L2 1"), TransientAccuracy::LINEAR);
    for ohms in ["1n", "1u", "10u", "100u", "10m"] {
        let deck = parts(&format!("Rs 1 4 {ohms}\nL2 4"));
        let Ok(found) = attempt(&deck, TransientAccuracy::default()) else {
            continue;
        };
        for (a, b) in found.samples.iter().zip(&exact.samples) {
            let at = |sample: &electra_circuit::TranSample| {
                let node = sample.volts.iter().find(|(n, _)| &**n == "10");
                node.unwrap().1.into_base()
            };
            assert!(
                (at(a) - at(b)).abs() < 3e-3,
                "{ohms} {:?} {} {}",
                a.time,
                at(a),
                at(b)
            );
        }
    }
}
