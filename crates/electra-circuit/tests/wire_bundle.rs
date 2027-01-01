//! Bundles of wires as netlists, and the edges of a clock.
use electra_ac::interconnect::{BundleError, Twist, Wire, WireBundle};
use electra_circuit::nonlinear::{NewtonOptions, TransientAccuracy};
use electra_circuit::{
    Dimensionless, ElectricalImpedance, Time, TranSignal, Transient, parse, parse_nonlinear,
};
use std::f64::consts::{PI, TAU};

type Length = aequitas::systems::si::quantities::Length;

/// Impedance of free space.
const Z0: f64 = 376.730_313_668;

fn mm(value: f64) -> Length {
    Length::from_base(value * 1e-3)
}

fn wire(x: f64, y: f64, radius: f64) -> Wire {
    Wire {
        center: [mm(x), mm(y)],
        radius: mm(radius),
    }
}

fn twist(a: usize, b: usize) -> Twist {
    Twist {
        wires: [a, b],
        sections: 1,
    }
}

fn bundle(wires: &[Wire], shield: f64, permittivity: f64) -> WireBundle {
    WireBundle::new(wires, mm(shield), Dimensionless::from_base(permittivity)).unwrap()
}

#[test]
fn impedances_are_those_of_known_lines() {
    for off in [0., 0.3, 0.6, 0.93] {
        let one = bundle(&[wire(off, 0., 0.05)], 1., 2.1);
        let exact = ((1. + 0.05 * 0.05 - off * off) / (2. * 0.05_f64)).acosh();
        let want = Z0 / 2.1_f64.sqrt() / TAU * exact;
        let found = one.impedance(0).unwrap().into_base();
        assert!((found / want - 1.).abs() < 1e-6, "{off}: {found} {want}");
    }
    // A pair far from its shield.
    for (apart, error) in [(0.22, 1e-4), (0.3, 1e-6), (0.4, 1e-6), (1., 1e-6)] {
        let pair = bundle(
            &[wire(apart / 2., 0., 0.1), wire(-apart / 2., 0., 0.1)],
            1e3,
            1.,
        );
        let want = Z0 / PI * (apart / 0.2_f64).acosh();
        let found = pair.pair_impedance(0, 1).unwrap().into_base();
        assert!((found / want - 1.).abs() < error, "{apart}: {found} {want}");
    }
    let found = bundle(&[wire(0., 0., 0.05)], 1., 4.)
        .delay(mm(1000.))
        .into_base();
    assert!((found * 299_792_458. / 2. - 1.).abs() < 1e-9);
}

/// Driven together or against each other through the impedance of the mode, two wires pass a
/// step without a reflection and without a part in the other mode.
#[test]
fn a_netlist_carries_each_mode_at_its_impedance() {
    let pair = bundle(&[wire(0.3, 0., 0.03), wire(-0.3, 0., 0.03)], 0.75, 2.1);
    let long = mm(1000.);
    let [own, shared] = [0, 1].map(|b| pair.inductance(0, b, long).unwrap().into_base());
    let delay = pair.delay(long).into_base();
    let ohm = ElectricalImpedance::from_base(1e-6);
    let part = pair
        .to_spice_subckt("cable", long, 60, &[ohm; 2], &[])
        .unwrap();
    for sign in [1., -1.] {
        let z = (own + sign * shared) / delay;
        let deck = format!(
            "* mode\n{part}V1 s 0 PULSE(0 1 1n 2n 2n 1 2)\nE1 t 0 s 0 {sign}\nR1 s a {z}\n\
             R2 t b {z}\nR3 c 0 {z}\nR4 d 0 {z}\nX1 a b c d 0 cable\n.tran 0.1n 20n\n.end"
        );
        let run = parse(&deck).unwrap().transient().unwrap();
        for sample in &run.samples {
            let volts = |node: &str| {
                let mut volts = sample.volts.iter();
                volts
                    .find(|(name, _)| &**name == node)
                    .unwrap()
                    .1
                    .into_base()
            };
            let t = sample.time.into_base();
            let ramp = |t: f64| 0.5 * ((t - 1e-9) / 2e-9).clamp(0., 1.);
            assert!((volts("c") - ramp(t - delay)).abs() < 0.02, "{sign} {t:e}");
            assert!((volts("a") - ramp(t)).abs() < 0.02, "{sign} {t:e}");
            assert!((volts("d") - sign * volts("c")).abs() < 1e-6);
        }
    }
}

/// Crosstalk moves the edges of a clock, and less so with a twisted pair.
#[test]
fn crosstalk_moves_the_edges_of_a_clock() {
    let ring = |at: usize| {
        let angle = TAU * at as f64 / 4.;
        wire(0.5 * angle.cos(), 0.5 * angle.sin(), 0.03)
    };
    let cable = bundle(&[0, 1, 2, 3].map(ring), 0.9, 2.1);
    let long = mm(1000.);
    let sections = cable.sections(long, Time::from_base(2e-9)).unwrap();
    assert!((20..40).contains(&sections), "{sections}");
    let shift = |twisted: &[Twist], data: bool| {
        let ohm = ElectricalImpedance::from_base(5.);
        let part = cable
            .to_spice_subckt("cable", long, 24, &[ohm; 4], twisted)
            .unwrap();
        // Data on one wire beside a clock on two with opposite signs, and one wire at rest.
        let data = if data {
            "PULSE(0 3 7n 2n 2n 33n 90n)"
        } else {
            "0"
        };
        let deck = format!(
            "* clock\n{part}V1 p 0 PULSE(0 3 0 2n 2n 48n 100n)\nV2 n 0 PULSE(3 0 0 2n 2n 48n 100n)\n\
             V3 x 0 {data}\nV4 y 0 0\nR1 x a1 60\nR2 p a2 60\nR3 n a3 60\nR4 y a4 60\n\
             X1 a1 a2 a3 a4 b1 b2 b3 b4 0 cable\nC1 b1 0 20p\nC2 b2 0 5p\nC3 b3 0 5p\nC4 b4 0 20p\n\
             D1 0 b1 dm\n.model dm D\n.tran 0.2n 1u\n.end"
        );
        let run = parse_nonlinear(&deck)
            .unwrap()
            .transient(NewtonOptions::default(), TransientAccuracy::default())
            .unwrap();
        let clock = TranSignal::VoltageDiff("b2".into(), "b3".into());
        let found = run
            .measure_clock(&clock, 0., true, Time::from_base(100e-9), None)
            .unwrap();
        assert_eq!((found.edges, found.missing, found.extra), (10, 0, 0));
        assert!(found.rms <= found.peak_to_peak);
        found.peak_to_peak.into_base()
    };
    let (quiet, plain, twisted) = (
        shift(&[], false),
        shift(&[], true),
        shift(&[twist(1, 2)], true),
    );
    assert!(quiet < 5e-12, "{quiet:e} {plain:e} {twisted:e}");
    assert!(
        plain > 20e-12 && twisted < 0.25 * plain,
        "{plain:e} {twisted:e}"
    );
}

fn drawn(edges: &[f64]) -> Transient {
    let mut points = String::from("0 -1");
    for t in edges {
        points += &format!(
            " {:e} -1 {:e} 1 {:e} 1 {:e} -1",
            t - 1e-9,
            t + 1e-9,
            t + 3e-9,
            t + 5e-9
        );
    }
    let deck = format!("* clock\nV1 c 0 PWL({points})\nR1 c 0 1\n.tran 0.5n 700n\n.end");
    parse(&deck).unwrap().transient().unwrap()
}

#[test]
fn edges_are_counted_against_an_ideal_clock() {
    let clock = TranSignal::Voltage("c".into());
    let period = Time::from_base(100e-9);
    // The third edge is late, the fourth is missing, and a false one follows the fifth.
    let run = drawn(&[20e-9, 120e-9, 224e-9, 420e-9, 450e-9, 520e-9, 620e-9]);
    let found = run.measure_clock(&clock, 0., true, period, None).unwrap();
    assert_eq!((found.edges, found.missing, found.extra), (6, 1, 1));
    assert!((found.phase.into_base() - 20e-9).abs() < 1e-12);
    assert!((found.peak_to_peak.into_base() - 4e-9).abs() < 1e-12);
    let rms = (16_f64 * 5. / 36.).sqrt() * 1e-9;
    assert!((found.rms.into_base() - rms).abs() < 1e-12);
    // Edges on both sides of half a period from a false first one.
    let mut edges: Vec<f64> = (0..8).map(|k| 70e-9 + 100e-9 * f64::from(k)).collect();
    (0..8).for_each(|k| edges[k] += if k % 2 == 0 { 0.2e-9 } else { -0.2e-9 });
    edges.insert(0, 20e-9);
    let found = drawn(&edges[..7])
        .measure_clock(&clock, 0., true, period, None)
        .unwrap();
    assert_eq!((found.edges, found.missing, found.extra), (6, 0, 1));
    assert!((found.peak_to_peak.into_base() - 0.4e-9).abs() < 1e-12);
    // An early first edge does not set the phase.
    let run = drawn(&[20e-9, 130e-9, 230e-9, 330e-9]);
    let found = run.measure_clock(&clock, 0., true, period, None).unwrap();
    assert!((found.phase.into_base() - 30e-9).abs() < 1e-12);
    assert!(run.measure_clock(&clock, 5., true, period, None).is_err());
    assert!(
        run.measure_clock(&clock, 0., true, Time::default(), None)
            .is_err()
    );
}

#[test]
fn wrong_bundles_are_refused() {
    let one = Dimensionless::from_base(1.);
    let make = |wires: &[Wire], permittivity| WireBundle::new(wires, mm(1.), permittivity).err();
    let fine = [wire(0.3, 0., 0.05), wire(-0.3, 0., 0.05)];
    assert_eq!(make(&fine, one), None);
    assert_eq!(make(&[], one), Some(BundleError::Value));
    assert_eq!(
        make(&fine, Dimensionless::from_base(0.5)),
        Some(BundleError::Value)
    );
    assert_eq!(
        make(&[wire(f64::NAN, 0., 0.1)], one),
        Some(BundleError::Value)
    );
    assert_eq!(
        make(&[fine[0], wire(0.39, 0., 0.05)], one),
        Some(BundleError::Touch(0, 1))
    );
    assert_eq!(
        make(&[fine[0], wire(0.95, 0., 0.06)], one),
        Some(BundleError::Touch(1, 2))
    );
    assert_eq!(
        make(&[fine[0], wire(0.4001, 0., 0.05)], one).map(|e| matches!(e, BundleError::Close(_))),
        Some(true)
    );
    let cable = bundle(&fine, 1., 1.);
    let ohm = [ElectricalImpedance::from_base(1.); 2];
    let net = |name: &str, sections, twisted: &[Twist]| {
        cable
            .to_spice_subckt(name, mm(10.), sections, &ohm, twisted)
            .err()
    };
    assert_eq!(net("x", 1, &[twist(0, 1)]), None);
    assert_eq!(net("x y", 1, &[]), Some(BundleError::Name));
    assert_eq!(net("x", 0, &[]), Some(BundleError::Sections));
    assert_eq!(net("x", 1, &[twist(0, 0)]), Some(BundleError::Pair(0, 0)));
    assert_eq!(net("x", 1, &[twist(0, 2)]), Some(BundleError::Pair(0, 2)));
    let none = cable.sections(mm(1000.), Time::default());
    assert_eq!(none, Err(BundleError::Value));
    assert!(
        cable
            .to_spice_subckt("x", mm(10.), 1, &ohm[..1], &[])
            .is_err()
    );
}

/// Wires that screen others, and pairs of unequal wires, keep to what a deck can hold.
#[test]
fn decks_of_many_wires_are_valid() {
    let ring = |count: usize, distance: f64| {
        (0..count).map(move |at| {
            let angle = TAU * at as f64 / count as f64;
            wire(distance * angle.cos(), distance * angle.sin(), 0.1)
        })
    };
    let wires: Vec<Wire> = std::iter::once(wire(0., 0., 0.1))
        .chain(ring(6, 0.22))
        .collect();
    let cable = bundle(&wires, 0.36, 2.1);
    let ohm = ElectricalImpedance::from_base(0.1);
    let part = cable
        .to_spice_subckt("cable", mm(100.), 4, &[ohm; 7], &[twist(1, 2)])
        .unwrap();
    let ends: String = (1..=7).map(|k| format!(" b{k}")).collect();
    let loads: String = (1..=7).map(|k| format!("RL{k} b{k} 0 50\n")).collect();
    let feeds: String = (1..=7).map(|k| format!("RS{k} s a{k} 50\n")).collect();
    let starts = ends.replace('b', "a");
    let deck = format!("* many\n{part}V1 s 0 1\n{feeds}X1{starts}{ends} 0 cable\n{loads}.end");
    assert!(parse(&deck).is_ok());
    assert!(parse_nonlinear(&deck).is_ok());
    // The thick wire stays thick in the place of the thin one.
    let cable = bundle(&[wire(0.3, 0., 0.03), wire(-0.3, 0., 0.1)], 1., 2.1);
    let part = cable
        .to_spice_subckt("cable", mm(1000.), 2, &[ohm; 2], &[twist(0, 1)])
        .unwrap();
    let values = |name: &str| -> Vec<f64> {
        let lines = part.lines().filter(|line| line.starts_with(name));
        lines
            .map(|line| line.rsplit(' ').next().unwrap().parse().unwrap())
            .collect()
    };
    for wire in ["L1_", "L2_"] {
        let found = values(wire);
        assert!((found[0] / found[1] - 1.).abs() < 1e-6, "{wire} {found:?}");
    }
    assert!(values("L1_")[0] > 1.4 * values("L2_")[0]);
}
