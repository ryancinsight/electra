//! Capacitors and inductors that follow a curve, against closed forms, quadrature
//! of the continuous law and ngspice.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, Time,
        circuit::{
            CapacitanceCurve, CircuitError, Conduction, Element, GROUND, InductanceCurve, Level,
            Node, Switch, SwitchedCircuit, SwitchedNetlist, qualify::TransistorSpec,
        },
    },
};

fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn henry(v: f64) -> Inductance {
    Inductance::from_base(v)
}
fn sec(v: f64) -> Time {
    Time::from_base(v)
}
fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance * b.abs(), "{a:e} against {b:e}");
}

/// Junction of 1 nF at zero bias, 0.8 V and grading 0.4, blocking up to 60 V. The
/// voltage is that of a transistor, positive when it blocks.
const JUNCTION: [f64; 3] = [1e-9, 0.8, 0.4];
fn slope(v: f64) -> f64 {
    JUNCTION[0] * (1. + v / JUNCTION[1]).powf(-JUNCTION[2])
}
fn charge(v: f64) -> f64 {
    let [c, vj, m] = JUNCTION;
    c * vj / (1. - m) * ((1. + v / vj).powf(1. - m) - 1.)
}
fn output(pieces: usize) -> CapacitanceCurve {
    use aequitas::systems::si::quantities::ElectricCharge;
    CapacitanceCurve::fitted([volt(0.), volt(60.)], pieces, |v| {
        ElectricCharge::from_base(charge(v.into_base()))
    })
    .unwrap()
}
/// Integral by the midpoint rule after `v = a + (b - a) (3 u^2 - 2 u^3)`, which takes
/// up the inverse square roots at both ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000;
    (0..n)
        .map(|k| {
            let u = (f64::from(k) + 0.5) / f64::from(n);
            f(a + (b - a) * u * u * (3. - 2. * u)) * 6. * u * (1. - u)
        })
        .sum::<f64>()
        * (b - a)
        / f64::from(n)
}

#[test]
fn curves_keep_charge_and_energy() {
    let curve = output(40);
    assert_eq!(curve.pieces(), 40);
    for v in [0.7, 5., 33., 60.] {
        let missed = curve.stored(volt(v)).into_base() - charge(v);
        assert!(missed.abs() < 1e-3 * charge(60.), "{missed:e} C at {v} V");
        close(curve.slope(volt(v)).into_base(), slope(v), 0.1);
        let missed = curve.energy(volt(v)).into_base() - integral(0., v, |x| x * slope(x));
        assert!(
            missed.abs() < 1e-3 * energy(0., 60.),
            "{missed:e} J at {v} V"
        );
    }
    close(curve.stored(volt(60.)).into_base(), charge(60.), 1e-14);

    // The same law as a junction over its forward voltage.
    let one = Dimensionless::from_base;
    let junction = CapacitanceCurve::junction(
        farad(1e-9),
        volt(0.8),
        one(0.4),
        one(0.5),
        [volt(-60.), volt(0.8)],
        200,
    )
    .unwrap();
    for v in [-60., -7., -0.3] {
        close(junction.slope(volt(v)).into_base(), slope(-v), 0.03);
        close(junction.stored(volt(v)).into_base(), -charge(-v), 1e-3);
    }
    // Tangent above half of the built-in voltage, as in SPICE.
    let forward = 1e-9 / 0.5_f64.powf(1.4) * (1. - 0.5 * 1.4 + 0.4 * 0.7 / 0.8);
    close(junction.slope(volt(0.7)).into_base(), forward, 0.02);
    // The logarithmic law at a grading of one.
    let abrupt = CapacitanceCurve::junction(
        farad(1e-9),
        volt(1.),
        one(1.),
        one(0.),
        [volt(-9.), volt(0.)],
        64,
    )
    .unwrap();
    close(
        abrupt.stored(volt(-9.)).into_base(),
        -1e-9 * 10_f64.ln(),
        1e-12,
    );

    // Data sheet points: the charge is the area below the straight lines.
    let points = [(0., 1e-9), (10., 4e-10), (50., 1e-10)].map(|(v, c)| (volt(v), farad(c)));
    let sheet = CapacitanceCurve::tabulated(&points, 60).unwrap();
    close(sheet.stored(volt(50.)).into_base(), 7e-9 + 10e-9, 1e-12);
    close(sheet.slope(volt(30.)).into_base(), 2.5e-10, 0.05);
    close(sheet.slope(volt(80.)).into_base(), 1e-10, 0.05);
    // Every point counts, also with a ripple that evenly spaced samples would miss.
    let ripple: Vec<_> = (0..=16)
        .map(|k| {
            let c = if k % 2 == 0 { 1e-9 } else { 2e-9 };
            (volt(f64::from(k)), farad(c))
        })
        .collect();
    let rippled = CapacitanceCurve::tabulated(&ripple, 512).unwrap();
    for k in 0..16 {
        let (low, high) = (f64::from(k) + 0.05, f64::from(k) + 0.95);
        let (low, high) = if k % 2 == 0 { (low, high) } else { (high, low) };
        close(rippled.slope(volt(low)).into_base(), 1.05e-9, 0.05);
        close(rippled.slope(volt(high)).into_base(), 1.95e-9, 0.05);
    }
    let both = sheet.mirrored().unwrap();
    assert_eq!(both.pieces(), 2 * sheet.pieces() - 1);
    for v in [0.1, 9.7, 31., 70.] {
        assert_eq!(both.slope(volt(-v)), both.slope(volt(v)));
        close(
            both.stored(volt(-v)).into_base(),
            -sheet.stored(volt(v)).into_base(),
            1e-12,
        );
        close(
            both.energy(volt(-v)).into_base(),
            sheet.energy(volt(v)).into_base(),
            1e-12,
        );
    }
}

#[test]
fn invalid_curves_are_refused() {
    let bad = Err(CircuitError::Component);
    let steps = |first: f64, rest: &[(f64, f64)]| {
        let rest: Vec<_> = rest.iter().map(|&(v, c)| (volt(v), farad(c))).collect();
        CapacitanceCurve::steps(farad(first), &rest)
    };
    assert_eq!(steps(0., &[]), bad);
    assert_eq!(steps(1e-9, &[(1., -1e-9)]), bad);
    assert_eq!(steps(1e-9, &[(1., 1e-9), (1., 2e-9)]), bad);
    assert_eq!(steps(1e-9, &[(f64::NAN, 1e-9)]), bad);
    assert_eq!(steps(1e-9, &[(f64::INFINITY, 1e-9)]), bad);
    let range = [volt(0.), volt(1.)];
    let falling = CapacitanceCurve::fitted(range, 4, |v| farad(-1e-9) * v);
    assert_eq!(falling, bad);
    // Rises from end to end, but not in between.
    let dip = |v: electra_circuit::ElectricPotential| {
        let v = v.into_base();
        aequitas::systems::si::quantities::ElectricCharge::from_base(1e-9 * (v - (6. * v).sin()))
    };
    assert_eq!(CapacitanceCurve::fitted(range, 4, dip), bad);
    assert_eq!(CapacitanceCurve::fitted(range, 0, |v| farad(1e-9) * v), bad);
    let points = [(volt(0.), farad(1e-9))];
    assert_eq!(CapacitanceCurve::tabulated(&points, 4), bad);

    // A curve that is a straight line needs one piece and stays a linear part.
    let line = CapacitanceCurve::fitted(range, 50, |v| farad(1e-9) * v).unwrap();
    assert_eq!(line.pieces(), 1);
    // Windings with a curve have no fixed mutual inductance.
    let mut net = SwitchedNetlist::new();
    let core = InductanceCurve::saturating(henry(1e-3), henry(1e-5), amp(1.), amp(5.), 20);
    let first = net.node();
    let first = net
        .nonlinear_inductor(first, GROUND, &core.unwrap())
        .unwrap();
    let second = net.node();
    let second = net.inductor(second, GROUND, henry(1e-3)).unwrap();
    let coupled = net.couple(second, first, Dimensionless::from_base(0.5));
    assert_eq!(coupled, Err(CircuitError::Coupling));
}

/// Energy of the continuous law between two voltages, `v (1 + v / vj)^-m` integrated
/// by parts.
fn energy(from: f64, to: f64) -> f64 {
    let [c, vj, m] = JUNCTION;
    let f = |v: f64| {
        let u = 1. + v / vj;
        c * vj * vj * (u.powf(2. - m) / (2. - m) - u.powf(1. - m) / (1. - m))
    };
    f(to) - f(from)
}

#[test]
fn a_ring_approaches_the_continuous_law() {
    // From rest at 1 V the node swings about the supply. L i^2 / 2 is the work of the
    // supply less the stored energy, so half a period is the integral of dq / i.
    let (coil, supply, start) = (1e-6, 20., 1.);
    let excess = |v: f64| supply * (charge(v) - charge(start)) - energy(start, v);
    let (mut top, mut high) = (supply, 60.);
    for _ in 0..100 {
        let v = 0.5 * (top + high);
        if excess(v) > 0. {
            top = v;
        } else {
            high = v;
        }
    }
    let half = integral(start, top, |v| slope(v) * (0.5 * coil / excess(v)).sqrt());

    for pieces in [8, 16, 32, 64, 128, 256] {
        let mut net = SwitchedNetlist::new();
        let (rail, node) = (net.node(), net.node());
        net.voltage(rail, GROUND, volt(supply)).unwrap();
        let part = net.inductor(rail, node, henry(coil)).unwrap();
        let cap = net
            .nonlinear_capacitor(node, GROUND, &output(pieces))
            .unwrap();
        let circuit: SwitchedCircuit<2> = net.prepare().unwrap();
        let mut run = circuit
            .run(circuit.state(&[(cap, volt(start))], &[]).unwrap())
            .unwrap();
        let gates = circuit.gates(&[]);
        let turn = Level::Current(part.into(), amp(0.));
        let before = circuit.stored_energy(run.state()).into_base();
        let first = run.until(&gates, turn, sec(1e-6), |_| {}).unwrap();
        let time = first.expect("the ring turns").into_base();
        let peak = circuit.voltage(run.state(), cap).unwrap().into_base();
        // The work of the supply is all that the ring gains, after many periods too.
        run.advance(&gates, sec(1e-4), |_| {}).unwrap();
        let v = circuit.voltage(run.state(), cap).unwrap().into_base();
        let work = supply
            * (output(pieces).stored(volt(v)) - output(pieces).stored(volt(start))).into_base();
        let after = circuit.stored_energy(run.state()).into_base();
        close(after - before, work, 1e-9);
        // The error falls with the square of the number of pieces.
        let allowed = 0.3 / (pieces * pieces) as f64;
        close(time, half, allowed);
        close(peak, top, allowed);
    }
}

/// Ramp of a saturating core and charge of a curved output by a constant current:
/// flux and charge follow from the drive alone, for any curve.
#[test]
fn flux_and_charge_follow_the_drive() {
    let core =
        InductanceCurve::saturating(henry(100e-6), henry(5e-6), amp(2.), amp(12.), 30).unwrap();
    let mut net = SwitchedNetlist::new();
    let rail = net.node();
    net.voltage(rail, GROUND, volt(10.)).unwrap();
    let coil = net.nonlinear_inductor(rail, GROUND, &core).unwrap();
    let circuit: SwitchedCircuit<1> = net.prepare().unwrap();
    let mut run = circuit
        .run(circuit.state(&[], &[(coil, amp(-7.))]).unwrap())
        .unwrap();
    let start = core.stored(amp(-7.)).into_base();
    for k in 1..=20 {
        run.advance(&circuit.gates(&[]), sec(3e-6), |_| {}).unwrap();
        let flux = core
            .stored(circuit.current(run.state(), coil).unwrap())
            .into_base();
        close(flux, start + 10. * 3e-6 * f64::from(k), 1e-11);
    }
    assert!(circuit.current(run.state(), coil).unwrap().into_base() > 12.);

    // Both transistors of a half bridge hold a node that a current moves from rail to
    // rail. The capacitance of the upper one closes a loop with the supply decoupling.
    let (bus, amps) = (40., 1.);
    let mut net = SwitchedNetlist::new();
    let (rail, node) = (net.node(), net.node());
    let c_rail = net.capacitor(rail, GROUND, farad(1e-6)).unwrap();
    let c_upper = net.nonlinear_capacitor(rail, node, &output(50)).unwrap();
    net.nonlinear_capacitor(node, GROUND, &output(50)).unwrap();
    net.current(node, GROUND, amp(amps)).unwrap();
    let circuit: SwitchedCircuit<2> = net.prepare().unwrap();
    // The states are the supply and the voltage across the upper transistor.
    let mut run = circuit
        .run(circuit.state(&[(c_rail, volt(bus))], &[]).unwrap())
        .unwrap();
    let curve = output(50);
    let level = Level::Voltage(node, GROUND, volt(1e-3));
    let time = run
        .until(&circuit.gates(&[]), level, sec(1e-6), |_| {})
        .unwrap()
        .unwrap()
        .into_base();
    let supply = circuit.voltage(run.state(), c_rail).unwrap().into_base();
    let upper = circuit.voltage(run.state(), c_upper).unwrap().into_base();
    let q = |v: f64| curve.stored(volt(v)).into_base();
    // The upper charge comes from the supply, whose voltage sags by it.
    close(1e-6 * (bus - supply), q(upper), 1e-9);
    close(amps * time, q(upper) + q(bus) - q(supply - upper), 1e-11);
}

/// 25 V through 5 ohm and 0.5 uH into the curved output beside 500 ohm. ngspice 42
/// integrates the continuous charge with steps of 10 ps and 5 ps, extrapolated.
#[test]
fn step_into_a_curved_output_follows_ngspice() {
    let mut net = SwitchedNetlist::new();
    let (rail, inner, node) = (net.node(), net.node(), net.node());
    net.voltage(rail, GROUND, volt(25.)).unwrap();
    net.resistor(rail, inner, ohm(5.)).unwrap();
    let coil = net.inductor(inner, node, henry(0.5e-6)).unwrap();
    let cap = net.nonlinear_capacitor(node, GROUND, &output(400)).unwrap();
    net.resistor(node, GROUND, ohm(500.)).unwrap();
    let circuit: SwitchedCircuit<2> = net.prepare().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    let mut now = 0.;
    for (time, v, i) in REFERENCE {
        run.advance(&circuit.gates(&[]), sec(time - now), |_| {})
            .unwrap();
        now = time;
        let a = circuit.voltage(run.state(), cap).unwrap().into_base();
        let b = circuit.current(run.state(), coil).unwrap().into_base();
        assert!((a - v).abs() < 2e-4, "{a} V against {v} V at {time:e} s");
        assert!((b - i).abs() < 1e-5, "{b} A against {i} A at {time:e} s");
    }
}
/// Time, node voltage and coil current.
const REFERENCE: [(f64, f64, f64); 5] = [
    (20e-9, 20.17393378, 0.6838905092),
    (60e-9, 16.48901228, -0.3392654974),
    (110e-9, 38.17012153, 0.0270858495),
    (200e-9, 23.23944388, -0.0714448030),
    (299e-9, 23.97129702, 0.0986678050),
];

/// A curve whose pieces all have one slope is the linear part, whatever its limits
/// are, and a node may come to rest on a limit.
#[test]
fn limits_leave_no_trace() {
    let build = |curve: Option<CapacitanceCurve>| {
        let mut net = SwitchedNetlist::new();
        let (rail, node) = (net.node(), net.node());
        net.voltage(rail, GROUND, volt(10.)).unwrap();
        let gate = net.switch(rail, node, ohm(20.)).unwrap();
        let other = net.switch(node, GROUND, ohm(20.)).unwrap();
        let cap = match curve {
            Some(c) => net.nonlinear_capacitor(node, GROUND, &c).unwrap(),
            None => net.capacitor(node, GROUND, farad(1e-9)).unwrap(),
        };
        let circuit: SwitchedCircuit<1> = net.prepare().unwrap();
        (circuit, gate, other, cap)
    };
    let limits = [-3., 0., 2.5, 5., 10.].map(|v| (volt(v), farad(1e-9)));
    let curve = CapacitanceCurve::steps(farad(1e-9), &limits).unwrap();
    let (curved, gate, other, cap_c) = build(Some(curve));
    let (linear, _, _, cap_l) = build(None);
    let (mut a, mut b) = (
        curved.run(curved.rest()).unwrap(),
        linear.run(linear.rest()).unwrap(),
    );
    let mut intervals = 0;
    for k in 0..40 {
        // Short steps, and long ones that end on the limits at 10 V and 0 V.
        let time = sec(if k % 4 < 2 { 15e-9 } else { 5e-6 });
        let closed = [if k % 2 == 0 { gate } else { other }];
        a.advance(&curved.gates(&closed), time, |_| intervals += 1)
            .unwrap();
        b.advance(&linear.gates(&closed), time, |_| {}).unwrap();
        let va = curved.voltage(a.state(), cap_c).unwrap().into_base();
        let vb = linear.voltage(b.state(), cap_l).unwrap().into_base();
        assert!((va - vb).abs() < 1e-12);
    }
    assert!(intervals < 200, "{intervals} intervals");
}

/// Half bridge whose transistors have curved outputs, with free-wheeling diodes, a
/// saturating coil and a load. Random parts and gate patterns keep the energy balance,
/// every curved part stays on its piece, and the periodic state repeats.
#[test]
fn random_bridges_balance_energy_on_their_curves() {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut events = 0;
    for _ in 0..20 {
        let mut span = |low: f64, high: f64| low * (high / low).powf(next());
        let bus = span(5., 50.);
        let mut net = SwitchedNetlist::new();
        let (rail, node, out) = (net.node(), net.node(), net.node());
        let supply = net.voltage(rail, GROUND, volt(bus)).unwrap();
        let mut stage = |net: &mut SwitchedNetlist, from, to| {
            let gate = net.switch(from, to, ohm(span(0.05, 1.))).unwrap();
            let body = net.diode(to, from, volt(span(0.3, 2.)), ohm(span(0.05, 1.)));
            let points = [
                (volt(0.), farad(span(3e-10, 3e-9))),
                (volt(0.2 * bus), farad(span(1e-10, 3e-10))),
                (volt(bus), farad(span(3e-11, 1e-10))),
            ];
            let curve = CapacitanceCurve::tabulated(&points, 12).unwrap();
            let plate = net.nonlinear_capacitor(from, to, &curve).unwrap();
            (gate, body.unwrap(), plate, curve)
        };
        let high = stage(&mut net, rail, node);
        let low = stage(&mut net, node, GROUND);
        let core = InductanceCurve::saturating(
            henry(span(1e-6, 1e-5)),
            henry(span(1e-7, 1e-6)),
            amp(span(0.2, 2.)),
            amp(20.),
            16,
        )
        .unwrap();
        let coil = net.nonlinear_inductor(node, out, &core).unwrap();
        let c_out = net.capacitor(out, GROUND, farad(span(1e-9, 1e-7))).unwrap();
        let load = net.resistor(out, GROUND, ohm(span(1., 100.))).unwrap();
        let parts: Vec<Element> = vec![
            supply.into(),
            high.0.into(),
            high.1.into(),
            low.0.into(),
            low.1.into(),
            load.into(),
        ];
        // The upper voltage, the output and the current of the coil.
        let circuit = net.prepare::<3>().unwrap();
        let start = circuit
            .state(
                &[
                    (high.2, volt(span(0.1, bus))),
                    (c_out, volt(span(0.1, bus))),
                ],
                &[],
            )
            .unwrap();
        let mut run = circuit.run(start).unwrap();
        let (mut taken, mut size) = (0., 0.);
        let period = span(3e-7, 3e-6);
        let steps = [vec![high.0], vec![], vec![low.0], vec![]];
        let times = [0.4 * period, 0.05 * period, 0.5 * period, 0.05 * period];
        let pattern: Vec<_> = steps
            .iter()
            .zip(times)
            .map(|(closed, time)| (circuit.gates(closed), sec(time)))
            .collect();
        for (gates, time) in pattern.iter().cycle().take(12) {
            run.advance(gates, *time, |i| {
                events += 1;
                for &p in &parts {
                    let joules = i.energy(p).unwrap().into_base();
                    taken += joules;
                    size += joules.abs();
                }
                for part in [0., 0.4, 1.] {
                    let x = i.state(i.duration * part).unwrap();
                    let v = i.phase.voltage(node, GROUND).unwrap().at(&x);
                    // The charge current follows the piece that holds.
                    let slope = i.phase.mode().rate(x.as_raw())[0];
                    for (stage, across, sign) in [(&high, volt(bus) - v, 1.), (&low, v, -1.)] {
                        let amps = i.phase.current(stage.2).unwrap().at(&x).into_base();
                        let [below, above] = [-1e-6, 1e-6]
                            .map(|d| stage.3.slope(across + volt(d)).into_base() * sign * slope);
                        let fits = |a: f64| (amps - a).abs() <= 1e-9 * (amps.abs() + 1e-3);
                        assert!(fits(below) || fits(above), "{amps} A, {below} or {above}");
                    }
                }
            })
            .unwrap();
        }
        let first = circuit.stored_energy(&start).into_base();
        let last = circuit.stored_energy(run.state()).into_base();
        let miss = (taken + last - first).abs();
        assert!(miss < 1e-9 * (size + first), "{miss:e} of {size:e}");

        // Newton's method lands where a long run settles.
        let orbit = circuit.periodic(&pattern, circuit.rest()).unwrap();
        let settled = orbit.intervals()[0].start;
        // One run gives the same orbit with what it has prepared.
        let again = run.periodic(&pattern, circuit.rest()).unwrap();
        assert_eq!(again.intervals()[0].start, settled);
        run.restart(settled).unwrap();
        for (gates, time) in pattern.iter().cycle().take(4 * 50) {
            run.advance(gates, *time, |_| {}).unwrap();
        }
        for (a, b) in run.state().as_raw().iter().zip(settled.as_raw()) {
            assert!((a - b).abs() < 1e-6 * (bus + b.abs()), "{a} against {b}");
        }
        let sum: f64 = parts
            .iter()
            .map(|&p| orbit.energy(p).unwrap().into_base())
            .sum();
        let own = orbit.energy(load).unwrap().into_base();
        assert!(sum.abs() < 1e-8 * own, "{sum:e} of {own:e}");
        let _ = coil;
    }
    assert!(events > 2000, "{events} intervals");
}

/// Three coils that meet in one node keep their balance, also when one of them has a
/// curve with a limit at zero and opens with its current at rounding level. A pattern
/// that leaves a real current without a path is refused by its own name.
#[test]
fn curved_coils_meet_in_one_node() {
    let build = || {
        let mut net = SwitchedNetlist::new();
        let [a, b, c, star] = [(); 4].map(|()| net.node());
        net.voltage(a, GROUND, volt(5.)).unwrap();
        let gate = net.switch(a, b, ohm(0.5)).unwrap();
        net.resistor(b, GROUND, ohm(100.)).unwrap();
        net.resistor(c, GROUND, ohm(3.)).unwrap();
        let limits = [(-0.6, 1e-7), (0., 4e-7), (0.2, 1.3e-6)].map(|(i, l)| (amp(i), henry(l)));
        let curve = InductanceCurve::steps(henry(3e-6), &limits).unwrap();
        net.nonlinear_inductor(b, star, &curve).unwrap();
        net.nonlinear_inductor(star, c, &curve).unwrap();
        net.inductor(star, GROUND, henry(4e-7)).unwrap();
        (net, gate)
    };
    let (net, gate) = build();
    let circuit = net.prepare::<3>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    for k in 0..200 {
        let closed = [gate];
        let gates = circuit.gates(if k % 2 == 0 { &closed } else { &[] });
        run.advance(&gates, sec(3e-7), |i| {
            let [a, b, c] = *i.start.as_raw();
            assert!((a - b - c).abs() < 1e-12, "{a} A into {b} A and {c} A");
        })
        .unwrap();
    }
    // Without the resistor that takes it over, the current of the first coil stops.
    let mut net = SwitchedNetlist::new();
    let [rail, node] = [(); 2].map(|()| net.node());
    net.voltage(rail, GROUND, volt(5.)).unwrap();
    let gate = net.switch(rail, node, ohm(0.5)).unwrap();
    let limits = [(amp(0.), henry(4e-7))];
    let curve = InductanceCurve::steps(henry(3e-6), &limits).unwrap();
    net.nonlinear_inductor(node, GROUND, &curve).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    run.advance(&circuit.gates(&[gate]), sec(1e-6), |_| {})
        .unwrap();
    let off = run.advance(&circuit.gates(&[]), sec(1e-6), |_| {});
    assert_eq!(off, Err(CircuitError::InterruptedCurrent));

    // So does a constant current into a limited switch that leads nowhere.
    let mut net = SwitchedNetlist::new();
    let [rail, node, end] = [(); 3].map(|()| net.node());
    net.voltage(rail, GROUND, volt(5.)).unwrap();
    net.capacitor(rail, GROUND, farad(1e-9)).unwrap();
    net.inductor(rail, GROUND, henry(1e-6)).unwrap();
    net.current(GROUND, node, amp(0.8)).unwrap();
    let gate = net.limited_switch(node, end, ohm(0.1), amp(0.5)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    let on = run.advance(&circuit.gates(&[gate]), sec(1e-6), |_| {});
    assert_eq!(on, Err(CircuitError::InterruptedCurrent));
}

/// A circuit that only one diode ties to the reference. Nothing returns through the
/// diode, so its current is zero and not the rounding of the coil beside it.
#[test]
fn a_single_diode_to_the_reference_carries_nothing() {
    let mut net = SwitchedNetlist::new();
    let [a, b, c] = [(); 3].map(|()| net.node());
    net.voltage(b, a, volt(-5.984)).unwrap();
    net.capacitor(b, c, farad(1.6e-9)).unwrap();
    net.inductor(c, b, henry(2.26e-6)).unwrap();
    net.resistor(c, b, ohm(0.74185)).unwrap();
    net.resistor(a, c, ohm(3.6174)).unwrap();
    let tie = net.diode(GROUND, b, volt(0.38578), ohm(0.039416)).unwrap();
    let circuit = net.prepare::<2>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    run.advance(&circuit.gates(&[]), sec(1e-6), |i| {
        let amps = i.phase.current(tie).unwrap().at(&i.start).into_base();
        assert_eq!(amps, 0.);
    })
    .unwrap();
}

/// A bridge between 40 V and -40 V with a load, and beside it `loads` others, each behind two open
/// transistors with a common source. Nothing but `leak` across each of the two gives this
/// source a path.
fn open_pairs(
    pieces: usize,
    loads: u32,
    leak: Option<f64>,
) -> (SwitchedNetlist, [Switch; 2], [Element; 2], Vec<[Node; 2]>) {
    use aequitas::systems::si::quantities::ElectricCharge;
    // The charge rises with the root of 1 + v / 10 V, and goes on straight below zero.
    let law = |c: f64| {
        move |v: ElectricPotential| {
            let v = v.into_base();
            let q = 20. * ((1. + v.max(0.) / 10.).sqrt() - 1.);
            ElectricCharge::from_base(c * if v < 0. { v } else { q })
        }
    };
    let part = |on: f64, c: f64| TransistorSpec {
        on: ohm(on),
        saturation: amp(200.),
        reverse: volt(2.),
        capacitance: CapacitanceCurve::fitted([volt(0.), volt(100.)], pieces, law(c)).unwrap(),
    };
    let mut net = SwitchedNetlist::new();
    // Each rail with 1 nH, damped by 5 ohm.
    let mut rail = |v: f64| {
        let [a, b, c] = std::array::from_fn(|_| net.node());
        let source = net.voltage(a, GROUND, volt(v)).unwrap();
        net.resistor(a, b, ohm(0.02)).unwrap();
        net.inductor(b, c, henry(1e-9)).unwrap();
        net.resistor(a, c, ohm(5.)).unwrap();
        (Element::from(source), c)
    };
    let ((plus, high), (minus, low)) = (rail(40.), rail(-40.));
    // A series ring at 2 MHz with a quality factor of 3 beside the capacitance.
    let load = |net: &mut SwitchedNetlist, at: Node, c: f64| {
        let (a, b, own) = (net.node(), net.node(), 0.05 * c);
        let l = 1. / ((4e6 * std::f64::consts::PI).powi(2) * own);
        net.capacitor(at, GROUND, farad(c)).unwrap();
        net.resistor(at, a, ohm((l / own).sqrt() / 3.)).unwrap();
        net.inductor(a, b, henry(l)).unwrap();
        net.capacitor(b, GROUND, farad(own)).unwrap();
    };
    let (node, used) = (net.node(), net.node());
    let up = net.transistor(high, node, &part(0.5, 20e-12)).unwrap();
    let down = net.transistor(node, low, &part(0.5, 20e-12)).unwrap();
    net.resistor(node, used, ohm(10.)).unwrap();
    load(&mut net, used, 100e-12);
    let behind = (1..=loads)
        .map(|k| {
            let (source, other) = (net.node(), net.node());
            let c = 100e-12 * f64::from(k);
            for at in [node, other] {
                net.transistor(at, source, &part(0.1, 0.4 * c)).unwrap();
                if let Some(r) = leak {
                    net.resistor(at, source, ohm(r)).unwrap();
                }
            }
            net.capacitor(source, GROUND, farad(12e-12)).unwrap();
            net.resistor(other, GROUND, ohm(1e6)).unwrap();
            load(&mut net, other, c);
            [source, other]
        })
        .collect();
    (net, [up.channel, down.channel], [plus, minus], behind)
}
/// 230 ns on each side and 20 ns between.
fn sides<const N: usize>(
    circuit: &SwitchedCircuit<N>,
    [up, down]: [Switch; 2],
) -> [(Conduction, Time); 4] {
    let (off, on, dead) = (circuit.gates(&[]), sec(230e-9), sec(20e-9));
    let [up, down] = [up, down].map(|s| circuit.gates(&[s]));
    [(up, on), (off.clone(), dead), (down, on), (off, dead)]
}

/// The charge of a common source comes back after each period but for the rounding of all
/// intervals, which grows with their number. The search must not take it for a drift.
#[test]
fn nodes_between_open_transistors_find_their_period() {
    for pieces in [1, 6, 24] {
        let (net, bridge, ..) = open_pairs(pieces, 3, None);
        let circuit: SwitchedCircuit<20> = net.prepare().unwrap();
        let orbit = circuit.periodic(&sides(&circuit, bridge), circuit.rest());
        let orbit = orbit.unwrap_or_else(|e| panic!("{pieces} pieces: {e}"));
        assert!(orbit.closure() < 1e-9, "{pieces}: {}", orbit.closure());
        assert!(orbit.power(Element::from(bridge[0])).is_ok());
    }
}

/// With 10 megohm across each open transistor the common source has one level. ngspice 42 after 400
/// periods with the continuous charge, steps of 0.1 ns and edges of 0.05 ns: voltage of the common
/// source, swing of the load behind it, whose mean still settles then, and power of the bridge.
#[test]
fn an_open_pair_follows_ngspice() {
    let (net, bridge, rails, behind) = open_pairs(96, 1, Some(10e6));
    let circuit: SwitchedCircuit<12> = net.prepare().unwrap();
    let pattern = sides(&circuit, bridge);
    let orbit = circuit.periodic(&pattern, circuit.rest()).unwrap();
    let power = |r: Element| -orbit.power(r).unwrap().into_base();
    close(rails.into_iter().map(power).sum(), 1.94353, 2e-3);
    let at = |time: f64| {
        let mut left = time;
        for i in orbit.intervals() {
            let own = i.duration.into_base();
            if left < own {
                let x = i.state(sec(left)).unwrap();
                let level = |n: Node| i.phase.voltage(n, GROUND).unwrap().at(&x).into_base();
                return behind[0].map(level);
            }
            left -= own;
        }
        panic!("{time} is not in the period");
    };
    let reference = [(229.5e-9, -4.509), (249.5e-9, -4.601), (479.5e-9, -39.057)];
    for (time, source) in reference {
        let [v, _] = at(time);
        assert!((v - source).abs() < 0.02, "{v} V against {source} V");
    }
    let swing = at(229.5e-9)[1] - at(479.5e-9)[1];
    assert!((swing - 5.663).abs() < 0.01, "{swing} V");
}
