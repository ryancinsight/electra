//! Assembled switched circuits against closed forms, energy balance and the
//! hand-derived piezo equations.
use aequitas::systems::si::quantities::Energy;
use electra_ac::{
    Frequency,
    piezo::{BvdLoad, MotionalBranch},
};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, Inductance, LinearMode, PortDrive, Time,
        circuit::{
            Capacitor, CircuitError, CircuitState, Diode, Element, GROUND, Level, Node,
            SwitchState, SwitchedCircuit, SwitchedNetlist,
        },
        piezo_mode,
    },
};
use std::f64::consts::{PI, TAU};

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

#[test]
fn piezo_part_reproduces_the_hand_derived_port() {
    let hz = Frequency::from_base;
    let load = BvdLoad::with_modes(
        farad(250e-12),
        [
            MotionalBranch::resonant(farad(83e-12), hz(2e6), 3.).unwrap(),
            MotionalBranch::resonant(farad(9e-12), hz(6.1e6), 20.).unwrap(),
        ],
    )
    .unwrap();
    let mut net = SwitchedNetlist::new();
    let (rail, plate) = (net.node(), net.node());
    net.voltage(rail, GROUND, volt(10.)).unwrap();
    let gate = net.switch(rail, plate, ohm(50.)).unwrap();
    let element = net.piezo(plate, GROUND, &load).unwrap();
    let circuit: SwitchedCircuit<5> = net.prepare().unwrap();
    // The assembled state is [v, vm1, vm2, i1, i2]; the port has [v, i1, vm1, i2, vm2].
    let order = [0, 2, 4, 1, 3];
    for (closed, drive) in [
        (vec![], PortDrive::Open),
        (
            vec![gate],
            PortDrive::Source {
                voltage: volt(10.),
                resistance: ohm(50.),
            },
        ),
    ] {
        let phase = circuit.phase(&circuit.gates(&closed)).unwrap();
        let port: LinearMode<5> = piezo_mode(&load, drive).unwrap();
        let x = [4., -1., 0.5, 3e-3, -2e-3];
        let y = [x[0], x[3], x[1], x[4], x[2]];
        for t in [1e-9, 130e-9, 5e-6] {
            let a = phase.mode().over(sec(t)).unwrap().apply(&x).unwrap();
            let b = port.over(sec(t)).unwrap().apply(&y).unwrap();
            for (k, &j) in order.iter().enumerate() {
                assert!((a[k] - b[j]).abs() < 1e-12 * (1. + b[j].abs()));
            }
        }
    }
    let phase = circuit.phase(&circuit.gates(&[gate])).unwrap();
    let i = phase.current(element.motion[1]).unwrap();
    let s = circuit.state(&[], &[(element.motion[1], amp(7.))]).unwrap();
    assert_eq!(i.at(&s).into_base(), 7.);
}

#[test]
fn capacitor_loops_share_charge() {
    // 100 pF from a to ground, 40 pF from b to ground, 60 pF between them: a loop.
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    let first = net.capacitor(a, GROUND, farad(100e-12)).unwrap();
    let second = net.capacitor(b, GROUND, farad(40e-12)).unwrap();
    let bridge = net.capacitor(a, b, farad(60e-12)).unwrap();
    let r = net.resistor(a, GROUND, ohm(1e3)).unwrap();
    assert_eq!(
        net.clone().prepare::<3>().unwrap_err(),
        CircuitError::States { needed: 2 }
    );
    let circuit = net.prepare::<2>().unwrap();
    let mut x = circuit.rest();
    circuit.set_voltage(&mut x, first, volt(5.)).unwrap();
    circuit.set_voltage(&mut x, second, volt(3.)).unwrap();
    assert_eq!(
        circuit.set_voltage(&mut x, bridge, volt(1.)),
        Err(CircuitError::State)
    );
    // b floats: its charge stays. a sees 100 + 60 || 40 = 124 pF.
    let gates = circuit.gates(&[]);
    let t = 200e-9;
    let end = circuit.advance(&gates, x, sec(t)).unwrap();
    let decay = (-t / (1e3 * 124e-12)).exp();
    let v0 = circuit.voltage(&end, first).unwrap().into_base();
    let v1 = circuit.voltage(&end, second).unwrap().into_base();
    close(v0, 5. * decay, 1e-13);
    close(v1, 3. + 0.6 * (v0 - 5.), 1e-13);
    let phase = circuit.phase(&gates).unwrap();
    // The bridge current is 24 pF dva/dt and enters b.
    let i = phase.current(bridge).unwrap().at(&x).into_base();
    close(i, 24e-12 * phase.mode().rate(x.as_raw())[0], 1e-13);
    close(phase.current(second).unwrap().at(&x).into_base(), i, 1e-13);
    let lost = circuit.stored_energy(&x) - circuit.stored_energy(&end);
    close(
        phase.energy(r, &x, sec(t)).unwrap().into_base(),
        lost.into_base(),
        1e-12,
    );
}

#[test]
fn current_limit_ramps_then_settles() {
    // 60 V through 5 ohm limited to 1.2 A into 1 nF: a ramp until 6 V are left.
    let mut net = SwitchedNetlist::new();
    let (rail, out) = (net.node(), net.node());
    let supply = net.voltage(rail, GROUND, volt(60.)).unwrap();
    let gate = net.limited_switch(rail, out, ohm(5.), amp(1.2)).unwrap();
    let load = net.capacitor(out, GROUND, farad(1e-9)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    let mut seen = Vec::new();
    let gates = circuit.gates(&[gate]);
    let mut supplied = 0.;
    let mut heat = 0.;
    run.advance(&gates, sec(100e-9), |i| {
        seen.push((i.phase.conduction().switch(gate), i.duration.into_base()));
        supplied -= i.energy(supply).unwrap().into_base();
        heat += i.energy(gate).unwrap().into_base();
    })
    .unwrap();
    assert_eq!(seen.len(), 2);
    assert_eq!(seen[0].0, SwitchState::Forward);
    close(seen[0].1, 54. * 1e-9 / 1.2, 1e-12);
    assert_eq!(seen[1].0, SwitchState::Closed);
    let v = 60. - 6. * (-(100e-9 - seen[0].1) / 5e-9_f64).exp();
    close(
        circuit.voltage(run.state(), load).unwrap().into_base(),
        v,
        1e-13,
    );
    close(supplied, 60. * 1e-9 * v, 1e-12);
    close(heat, supplied - 0.5e-9 * v * v, 1e-12);
    // The reverse limit mirrors it.
    let mut net = SwitchedNetlist::new();
    let (rail, out) = (net.node(), net.node());
    net.voltage(rail, GROUND, volt(-60.)).unwrap();
    let gate = net.limited_switch(rail, out, ohm(5.), amp(1.2)).unwrap();
    let load_rev = net.capacitor(out, GROUND, farad(1e-9)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let end = circuit
        .advance(&circuit.gates(&[gate]), circuit.rest(), sec(100e-9))
        .unwrap();
    close(
        circuit.voltage(&end, load_rev).unwrap().into_base(),
        -v,
        1e-13,
    );
}

#[test]
fn resonant_transition_ends_at_zero_current() {
    // An inductor closed onto a charged capacitor through a small loss rings half a cycle.
    let (l, c, r, v0) = (2e-6, 400e-12, 2., 50.);
    let mut net = SwitchedNetlist::new();
    let (plate, coil) = (net.node(), net.node());
    let store = net.capacitor(plate, GROUND, farad(c)).unwrap();
    let gate = net.switch(plate, coil, ohm(r)).unwrap();
    let leg = net.inductor(coil, GROUND, henry(l)).unwrap();
    let circuit = net.prepare::<2>().unwrap();
    let mut x = circuit.rest();
    circuit.set_voltage(&mut x, store, volt(v0)).unwrap();
    let mut run = circuit.run(x).unwrap();
    let t = run
        .until(
            &circuit.gates(&[gate]),
            Level::Current(leg.into(), amp(0.)),
            sec(1e-6),
            |_| {},
        )
        .unwrap()
        .unwrap()
        .into_base();
    let alpha = r / (2. * l);
    let w = (1. / (l * c) - alpha * alpha).sqrt();
    close(t, PI / w, 1e-12);
    close(
        circuit.voltage(run.state(), store).unwrap().into_base(),
        -v0 * (-alpha * PI / w).exp(),
        1e-12,
    );
    // The switch then opens at rounding-level current, and the node holds its voltage.
    let held = circuit.voltage(run.state(), store).unwrap().into_base();
    run.advance(&circuit.gates(&[]), sec(1e-6), |_| {}).unwrap();
    close(
        circuit.voltage(run.state(), store).unwrap().into_base(),
        held,
        1e-15,
    );
    assert!(circuit.current(run.state(), leg).unwrap().into_base().abs() < 1e-14);
}

#[test]
fn opening_a_live_inductor_is_an_error_without_a_path() {
    let build = |diode: bool| {
        let mut net = SwitchedNetlist::new();
        let (rail, swing) = (net.node(), net.node());
        net.voltage(rail, GROUND, volt(10.)).unwrap();
        let gate = net.switch(rail, swing, ohm(1.)).unwrap();
        let coil = net.inductor(swing, GROUND, henry(1e-3)).unwrap();
        if diode {
            net.diode(GROUND, swing, volt(0.5), ohm(0.1)).unwrap();
        }
        (net.prepare::<1>().unwrap(), gate, coil)
    };
    for diode in [false, true] {
        let (circuit, gate, coil) = build(diode);
        let mut run = circuit.run(circuit.rest()).unwrap();
        run.advance(&circuit.gates(&[gate]), sec(1e-3), |_| {})
            .unwrap();
        let i0 = circuit.current(run.state(), coil).unwrap().into_base();
        let off = run.advance(&circuit.gates(&[]), sec(1e-2), |_| {});
        if diode {
            // i falls from i0 toward -0.5 V / 0.1 ohm and stops at zero.
            off.unwrap();
            assert!(
                i0 > 6.
                    && circuit
                        .current(run.state(), coil)
                        .unwrap()
                        .into_base()
                        .abs()
                        < 1e-12
            );
        } else {
            assert_eq!(off, Err(CircuitError::InterruptedCurrent));
        }
    }
}

struct Converter<const N: usize> {
    circuit: SwitchedCircuit<N>,
    gate: electra_circuit::transient::circuit::Switch,
    parts: Vec<Element>,
}

fn buck(load: f64) -> Converter<2> {
    let mut net = SwitchedNetlist::new();
    let (bus, swing, out) = (net.node(), net.node(), net.node());
    let supply = net.voltage(bus, GROUND, volt(12.)).unwrap();
    let gate = net.switch(bus, swing, ohm(1e-3)).unwrap();
    let free = net.diode(GROUND, swing, volt(0.), ohm(1e-3)).unwrap();
    net.inductor(swing, out, henry(20e-6)).unwrap();
    net.capacitor(out, GROUND, farad(200e-6)).unwrap();
    let r = net.resistor(out, GROUND, ohm(load)).unwrap();
    Converter {
        circuit: net.prepare().unwrap(),
        gate,
        parts: vec![supply.into(), gate.into(), free.into(), r.into()],
    }
}

#[test]
fn buck_reaches_the_textbook_ratio_in_both_modes() {
    // 100 kHz, 25 % duty. The mode border is at R = 2 L f / (1 - D) = 5.33 ohm.
    let (period, duty) = (10e-6, 0.25);
    for (load, ratio, phases) in [
        (1., duty, 2),
        // M = 2 / (1 + sqrt(1 + 8 L / (R T D^2))), discontinuous current.
        (
            100.,
            2. / (1. + (1_f64 + 8. * 20e-6 / (100. * period * duty * duty)).sqrt()),
            3,
        ),
    ] {
        let c = buck(load);
        let pattern = [
            (c.circuit.gates(&[c.gate]), sec(duty * period)),
            (c.circuit.gates(&[]), sec((1. - duty) * period)),
        ];
        let orbit = c.circuit.periodic(&pattern, c.circuit.rest()).unwrap();
        assert_eq!(orbit.intervals().len(), phases);
        let mean: f64 = orbit.intervals()[0].start.as_raw()[0] / 12.;
        // The formulas hold for a stiff output and lossless switches.
        close(mean, ratio, 4e-3);
        balance(&orbit, &c.parts, 1e-9);
    }
}

fn balance<const N: usize>(
    orbit: &electra_circuit::transient::circuit::Orbit<'_, N>,
    parts: &[Element],
    tolerance: f64,
) {
    let taken: Vec<f64> = parts
        .iter()
        .map(|&p| orbit.energy(p).unwrap().into_base())
        .collect();
    let size: f64 = taken.iter().map(|e| e.abs()).sum();
    let sum: f64 = taken.iter().sum();
    assert!(sum.abs() < tolerance * size, "{sum:e} of {size:e}");
}

#[test]
fn flyback_transfers_through_coupled_windings() {
    // 1:2 windings with 1 % leakage and a clamp on the primary; continuous current.
    let mut net = SwitchedNetlist::new();
    let (bus, drain, hot, out, clamp) =
        (net.node(), net.node(), net.node(), net.node(), net.node());
    let supply = net.voltage(bus, GROUND, volt(24.)).unwrap();
    let primary = net.inductor(bus, drain, henry(50e-6)).unwrap();
    let secondary = net.inductor(GROUND, hot, henry(200e-6)).unwrap();
    net.couple(primary, secondary, Dimensionless::from_base(0.995))
        .unwrap();
    let gate = net.switch(drain, GROUND, ohm(5e-3)).unwrap();
    let rectifier = net.diode(hot, out, volt(0.7), ohm(0.02)).unwrap();
    let snub = net.diode(drain, clamp, volt(0.7), ohm(0.05)).unwrap();
    net.capacitor(clamp, GROUND, farad(1e-6)).unwrap();
    let bleed = net.resistor(clamp, bus, ohm(500.)).unwrap();
    net.capacitor(out, GROUND, farad(100e-6)).unwrap();
    let load = net.resistor(out, GROUND, ohm(50.)).unwrap();
    let circuit = net.prepare::<4>().unwrap();
    let t = 10e-6;
    let pattern = [
        (circuit.gates(&[gate]), sec(0.5 * t)),
        (circuit.gates(&[]), sec(0.5 * t)),
    ];
    let orbit = circuit.periodic(&pattern, circuit.rest()).unwrap();
    // n Vin D / (1 - D) = 48 V less the diode drop and the leakage.
    let v = orbit.intervals()[0].start.as_raw()[1];
    assert!((44. ..48.).contains(&v), "{v}");
    let parts: Vec<Element> = vec![
        supply.into(),
        gate.into(),
        rectifier.into(),
        snub.into(),
        bleed.into(),
        load.into(),
    ];
    balance(&orbit, &parts, 1e-8);
}

#[test]
fn bridge_rectifies_a_floating_source() {
    // The source floats, so at first nothing defines its level.
    let mut net = SwitchedNetlist::new();
    let (a, b, plus) = (net.node(), net.node(), net.node());
    let inner = net.node();
    net.voltage(inner, b, volt(-20.)).unwrap();
    net.resistor(inner, a, ohm(1.)).unwrap();
    let diodes = [(a, plus), (b, plus), (GROUND, a), (GROUND, b)]
        .map(|(p, n)| net.diode(p, n, volt(0.6), ohm(0.05)).unwrap());
    let store = net.capacitor(plus, GROUND, farad(1e-6)).unwrap();
    let circuit = net.prepare::<1>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    let mut on = Vec::new();
    run.advance(&circuit.gates(&[]), sec(50e-6), |i| {
        on = diodes.map(|d| i.phase.conduction().diode(d)).to_vec();
    })
    .unwrap();
    assert_eq!(on, [false, true, true, false]);
    close(
        circuit.voltage(run.state(), store).unwrap().into_base(),
        18.8,
        1e-13,
    );
}

#[test]
fn impossible_circuits_are_refused() {
    let mut net = SwitchedNetlist::new();
    let (a, b) = (net.node(), net.node());
    assert_eq!(net.resistor(a, a, ohm(1.)), Err(CircuitError::Connection));
    assert_eq!(net.resistor(a, b, ohm(0.)), Err(CircuitError::Component));
    assert_eq!(
        net.diode(a, b, volt(-0.1), ohm(1.)),
        Err(CircuitError::Component)
    );
    net.voltage(a, GROUND, volt(1.)).unwrap();
    net.voltage(b, GROUND, volt(1.)).unwrap();
    net.voltage(a, b, volt(1.)).unwrap();
    assert_eq!(net.prepare::<0>().unwrap_err(), CircuitError::VoltageLoop);
    // Three windings that each couple by -0.6 would store negative energy.
    let mut net = SwitchedNetlist::new();
    let n: Vec<Node> = (0..3).map(|_| net.node()).collect();
    let l: Vec<_> = n
        .iter()
        .map(|&n| net.inductor(n, GROUND, henry(1e-6)).unwrap())
        .collect();
    for (i, j) in [(0, 1), (1, 2), (0, 2)] {
        net.couple(l[i], l[j], Dimensionless::from_base(-0.6))
            .unwrap();
    }
    assert_eq!(net.prepare::<3>().unwrap_err(), CircuitError::Coupling);
}

#[test]
fn integral_matches_closed_forms_over_many_time_constants() {
    let (r, c) = (1e3, 1e-9);
    let mode = LinearMode::new([[-1. / (r * c)]], [5. / (r * c)]).unwrap();
    for ratio in [1e-3, 0.1, 1., 30., 1e6] {
        let t = ratio * r * c;
        // Charge that the source still delivers: (5 - 2) C (1 - exp(-t / RC)).
        let q = mode.integral(&[2.], &[-1. / r], 5. / r, sec(t)).unwrap();
        close(q, -3. * c * (-ratio).exp_m1(), 1e-9_f64.max(1e-16 * ratio));
    }
    // A lossless ring over a whole number of quarter cycles.
    let w = TAU * 1e6;
    let ring = LinearMode::new([[0., -w], [w, 0.]], [0., 0.]).unwrap();
    let area = ring
        .integral(&[1., 0.], &[1., 0.], 0., sec(10.25e-6))
        .unwrap();
    close(area, 1. / w, 1e-11);
}

/// Random ladders of every part keep their energy balance through all events.
#[test]
fn random_circuits_balance_energy_through_events() {
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut events = 0;
    let mut worst = 0_f64;
    for _ in 0..25 {
        let mut span = |low: f64, high: f64| low * (high / low).powf(next());
        let mut net = SwitchedNetlist::new();
        let n: Vec<Node> = (0..4).map(|_| net.node()).collect();
        let bus = span(1., 100.);
        let mut parts: Vec<Element> = vec![
            net.voltage(n[0], GROUND, volt(bus)).unwrap().into(),
            net.current(GROUND, n[2], amp(span(1e-3, 0.1)))
                .unwrap()
                .into(),
            net.resistor(n[3], GROUND, ohm(span(1., 1e4)))
                .unwrap()
                .into(),
            net.diode(GROUND, n[1], volt(span(0.1, 1.)), ohm(span(0.01, 1.)))
                .unwrap()
                .into(),
            net.diode(n[1], n[0], volt(span(0.1, 1.)), ohm(span(0.01, 1.)))
                .unwrap()
                .into(),
            net.diode(n[2], n[0], volt(span(0.1, 1.)), ohm(span(0.01, 1.)))
                .unwrap()
                .into(),
        ];
        let limit = span(0.05, 5.);
        let gate = net
            .limited_switch(n[0], n[1], ohm(span(0.1, 20.)), amp(limit))
            .unwrap();
        parts.push(gate.into());
        let diodes: Vec<Diode> = parts
            .iter()
            .filter_map(|p| match p {
                Element::Diode(d) => Some(*d),
                _ => None,
            })
            .collect();
        let one = net.inductor(n[1], n[2], henry(span(1e-7, 1e-4))).unwrap();
        let two = net.inductor(n[2], n[3], henry(span(1e-7, 1e-4))).unwrap();
        net.couple(one, two, Dimensionless::from_base(span(0.01, 0.9)))
            .unwrap();
        let c2 = net
            .capacitor(n[2], GROUND, farad(span(1e-11, 1e-8)))
            .unwrap();
        let c3 = net
            .capacitor(n[3], GROUND, farad(span(1e-11, 1e-8)))
            .unwrap();
        net.capacitor(n[2], n[3], farad(span(1e-12, 1e-9))).unwrap();
        let circuit = net.prepare::<4>().unwrap();
        let start = circuit
            .state(
                &[(c2, volt(span(1., 50.))), (c3, volt(-span(1., 50.)))],
                &[],
            )
            .unwrap();
        let mut run = circuit.run(start).unwrap();
        let (mut taken, mut size) = (0., 0.);
        for k in 0..6 {
            let closed = [gate];
            let gates = circuit.gates(if k % 2 == 0 { &closed } else { &[] });
            run.advance(&gates, sec(span(1e-8, 1e-5)), |i| {
                events += 1;
                for part in [0., 0.01, 0.3, 0.7, 1.] {
                    let x = i.state(i.duration * part).unwrap();
                    let amps = |p: Element| i.phase.current(p).unwrap().at(&x).into_base();
                    // A conducting diode carries no reverse current and a switch
                    // stays within its limit.
                    for &d in &diodes {
                        worst = worst.max(-amps(d.into()) / limit);
                    }
                    worst = worst.max(amps(gate.into()).abs() / limit - 1.);
                    // A blocking diode sees less than its largest forward drop.
                    for (d, [from, to]) in
                        diodes
                            .iter()
                            .zip([[GROUND, n[1]], [n[1], n[0]], [n[2], n[0]]])
                    {
                        if !i.phase.conduction().diode(*d) {
                            let v = i.phase.voltage(from, to).unwrap().at(&x).into_base();
                            worst = worst.max((v - 1.) / bus);
                        }
                    }
                }
                for &p in &parts {
                    let e = i.energy(p).unwrap().into_base();
                    taken += e;
                    size += e.abs();
                }
            })
            .unwrap();
        }
        let stored: Energy = circuit.stored_energy(run.state()) - circuit.stored_energy(&start);
        let first = circuit.stored_energy(&start).into_base();
        let miss = (taken + stored.into_base()).abs();
        assert!(miss < 1e-8 * (size + first), "{miss:e} of {size:e}");
    }
    assert!(events > 500, "{events} intervals");
    assert!(worst < 1e-6, "condition missed by {worst:e}");
}

/// A current-limited half bridge with clamp diodes and a series inductor drives a
/// two-mode element. ngspice integrates the same parts with 5 ps steps.
#[test]
fn limited_pulser_follows_ngspice() {
    let mode = |r: f64, l: f64, c: f64| MotionalBranch {
        resistance: ohm(r),
        inductance: henry(l),
        capacitance: farad(c),
    };
    let element = BvdLoad::with_modes(
        farad(250e-12),
        [mode(318., 76e-6, 83e-12), mode(90., 75.6e-6, 9e-12)],
    )
    .unwrap();
    let mut net = SwitchedNetlist::new();
    let [hp, hn, out, tap, plate] = [(); 5].map(|()| net.node());
    net.voltage(hp, GROUND, volt(60.)).unwrap();
    net.voltage(hn, GROUND, volt(-60.)).unwrap();
    let high = net.limited_switch(hp, out, ohm(8.), amp(1.2)).unwrap();
    let low = net.limited_switch(hn, out, ohm(8.), amp(1.2)).unwrap();
    net.diode(out, hp, volt(0.7), ohm(0.5)).unwrap();
    net.diode(hn, out, volt(0.7), ohm(0.5)).unwrap();
    net.capacitor(out, GROUND, farad(60e-12)).unwrap();
    net.resistor(out, tap, ohm(2.)).unwrap();
    let series = net.inductor(tap, plate, henry(1.5e-6)).unwrap();
    let piezo = net.piezo(plate, GROUND, &element).unwrap();
    let circuit = net.prepare::<7>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    // Samples every 25 ns. The gates switch halfway through the 10 ps edges.
    let mut samples = include_str!("../../../examples/switched/limited-pulser.dat")
        .lines()
        .map(|line| -> Vec<f64> { line.split(' ').map(|v| v.parse().unwrap()).collect() });
    let mut sample = samples.next();
    let mut time = 0.;
    let mut worst = [0_f64; 4];
    let steps = [
        (vec![], 0.005e-9),
        (vec![high], 210e-9),
        (vec![], 40e-9),
        (vec![low], 210e-9),
        (vec![], 40e-9),
    ];
    let cycle = steps[1..].iter().cycle().take(12);
    for (closed, length) in steps[..1].iter().chain(cycle) {
        run.advance(&circuit.gates(closed), sec(*length), |i| {
            let end = time + i.duration.into_base();
            while let Some(s) = sample.as_ref().filter(|s| s[0] * 1e-9 <= end) {
                let x = i.state(sec((s[0] * 1e-9 - time).max(0.))).unwrap();
                let v = |n| i.phase.voltage(n, GROUND).unwrap().at(&x).into_base();
                let a = |p| i.phase.current(p).unwrap().at(&x).into_base();
                let got = [v(out), v(plate), a(series), a(piezo.motion[0])];
                for ((worst, got), (want, size)) in worst
                    .iter_mut()
                    .zip(got)
                    .zip(s[1..].iter().zip([60., 60., 0.5, 0.1]))
                {
                    *worst = worst.max((got - want).abs() / size);
                }
                sample = samples.next();
            }
            time = end;
        })
        .unwrap();
    }
    assert!(sample.is_none(), "all samples compared");
    assert!(worst.iter().all(|w| *w < 3e-6), "{worst:?}");
}

struct Stage {
    circuit: SwitchedCircuit<3>,
    gate: electra_circuit::transient::circuit::Switch,
    diode: Diode,
}
/// Buck converter with the capacitance of its switch node.
fn stage(bus: f64, diode: f64, node: f64, [l, c, r]: [f64; 3]) -> Stage {
    let mut net = SwitchedNetlist::new();
    let [rail, swing, out] = [(); 3].map(|()| net.node());
    net.voltage(rail, GROUND, volt(bus)).unwrap();
    let gate = net.switch(rail, swing, ohm(0.01)).unwrap();
    let diode = net.diode(GROUND, swing, volt(0.7), ohm(diode)).unwrap();
    net.capacitor(swing, GROUND, farad(node)).unwrap();
    net.inductor(swing, out, henry(l)).unwrap();
    net.capacitor(out, GROUND, farad(c)).unwrap();
    net.resistor(out, GROUND, ohm(r)).unwrap();
    Stage {
        circuit: net.prepare().unwrap(),
        gate,
        diode,
    }
}
/// Output voltage and lowest diode current of the periodic state at 25 % duty.
fn settle(s: &Stage, period: f64) -> (f64, f64) {
    let pattern = [
        (s.circuit.gates(&[s.gate]), sec(0.25 * period)),
        (s.circuit.gates(&[]), sec(0.75 * period)),
    ];
    let orbit = s.circuit.periodic(&pattern, s.circuit.rest()).unwrap();
    let mut least = 0_f64;
    for i in orbit.intervals() {
        for part in 0..=20 {
            let x = i.state(i.duration * (f64::from(part) / 20.)).unwrap();
            least = least.min(i.phase.current(s.diode).unwrap().at(&x).into_base());
        }
    }
    (orbit.intervals()[0].start.as_raw()[1], least)
}

/// Milliohms beside picofarads: the diode must stop although its current changes
/// a hundred billion times slower than the fastest part of the circuit could.
#[test]
fn diodes_stop_in_stiff_converters() {
    // ngspice-42 gives a mean of 26.59 V for the same parts.
    let (v, least) = settle(&stage(48., 0.005, 200e-12, [10e-6, 20e-6, 50.]), 4e-6);
    assert!((v - 26.59).abs() < 0.05, "{v}");
    assert!(least > -1e-7, "{least:e}");
    for diode in [0.05, 0.001] {
        // ngspice-42: a mean of 253.38 V with 50 mohm and 1 nF.
        for (node, low, high) in [(1e-9, 253., 253.6), (1e-10, 268., 269.5)] {
            let parts = [100e-6, 10e-6, 400.];
            let (v, least) = settle(&stage(400., diode, node, parts), 10e-6);
            assert!((low..high).contains(&v), "{diode} {node:e}: {v}");
            assert!(least > -1e-6, "{diode} {node:e}: {least:e}");
        }
    }
}

/// A diode in series with an inductor stops at the very instant at which a run
/// waits for zero current. The run must report it, whichever is found first.
#[test]
fn a_level_that_coincides_with_an_event_is_reached() {
    for k in 0..200 {
        let k = f64::from(k);
        let (v, l, c) = (
            20. + 0.37 * k,
            1e-6 * (1. + 0.013 * k),
            1e-9 * (1. + 0.029 * k),
        );
        let mut net = SwitchedNetlist::new();
        let [rail, a, b, out] = [(); 4].map(|()| net.node());
        net.voltage(rail, GROUND, volt(v)).unwrap();
        let gate = net.switch(rail, a, ohm(0.05 + 0.001 * k)).unwrap();
        net.diode(a, b, volt(0.6), ohm(0.02)).unwrap();
        let coil = net.inductor(b, out, henry(l)).unwrap();
        net.capacitor(out, GROUND, farad(c)).unwrap();
        let circuit = net.prepare::<2>().unwrap();
        let mut run = circuit.run(circuit.rest()).unwrap();
        let level = Level::Current(coil.into(), amp(0.));
        let gates = circuit.gates(&[gate]);
        let t = run.until(&gates, level, sec(1e-6), |_| {}).unwrap();
        let t = t.unwrap_or_else(|| panic!("case {k}: zero current missed"));
        close(t.into_base(), PI * (l * c).sqrt(), 1e-2);
        // The switch may open there.
        let x = *run.state();
        run.advance(&circuit.gates(&[]), sec(1e-6), |_| {})
            .unwrap_or_else(|e| panic!("case {k}: {e} at {x:?} {run:?}"));
        close(run.state().as_raw()[0], 2. * (v - 0.6), 5e-2);
    }
}

#[test]
fn bleed_resistors_survive_beside_a_closed_switch() {
    for bleed in [1e8, 1e10, 1e12] {
        let mut net = SwitchedNetlist::new();
        let [rail, a, b] = [(); 3].map(|()| net.node());
        net.voltage(rail, GROUND, volt(10.)).unwrap();
        net.resistor(rail, a, ohm(bleed)).unwrap();
        let gate = net.switch(a, b, ohm(1e-3)).unwrap();
        net.resistor(b, GROUND, ohm(bleed)).unwrap();
        let circuit = net.prepare::<0>().unwrap();
        let phase = circuit.phase(&circuit.gates(&[gate])).unwrap();
        let zero = circuit.rest();
        close(
            phase.voltage(a, GROUND).unwrap().at(&zero).into_base(),
            10. * (bleed + 1e-3) / (2. * bleed + 1e-3),
            1e-14,
        );
        close(
            phase.current(gate).unwrap().at(&zero).into_base(),
            10. / (2. * bleed + 1e-3),
            1e-12,
        );
    }
}

#[test]
fn energy_needs_a_defined_voltage() {
    // Two equal current sources in series: nothing fixes the node between them.
    let mut net = SwitchedNetlist::new();
    let [a, b] = [(); 2].map(|()| net.node());
    net.resistor(b, GROUND, ohm(10.)).unwrap();
    let one = net.current(GROUND, a, amp(1.)).unwrap();
    net.current(a, b, amp(1.)).unwrap();
    let circuit = net.prepare::<0>().unwrap();
    let phase = circuit.phase(&circuit.gates(&[])).unwrap();
    assert_eq!(
        phase.energy(one, &circuit.rest(), sec(1.)).unwrap_err(),
        CircuitError::Floating
    );
}

/// A run that meets more patterns than it keeps, twice, never uses the equations of
/// another pattern: every step equals the same step of a new run.
#[test]
fn kept_patterns_do_not_mix() {
    let mut net = SwitchedNetlist::new();
    let (bus, out) = (net.node(), net.node());
    net.voltage(bus, GROUND, volt(10.)).unwrap();
    net.resistor(out, GROUND, ohm(100.)).unwrap();
    net.capacitor(out, GROUND, farad(1e-6)).unwrap();
    let banks = [1., 2., 4., 8., 16., 32.].map(|r| net.switch(bus, out, ohm(r)).unwrap());
    let circuit = net.prepare::<1>().unwrap();
    let mut run = circuit.run(circuit.rest()).unwrap();
    for step in (0..64).chain((0..64).rev()).chain([5, 9, 5, 9]) {
        let closed: Vec<_> = (0..6).filter(|k| step >> k & 1 == 1).collect();
        let gates = circuit.gates(&closed.iter().map(|&k| banks[k]).collect::<Vec<_>>());
        let single = circuit.advance(&gates, *run.state(), sec(1e-7)).unwrap();
        run.advance(&gates, sec(1e-7), |i| {
            assert_eq!(i.phase.conduction(), &gates);
        })
        .unwrap();
        assert_eq!(run.state(), &single);
    }
}

/// The sampled state of a phase follows the exact map from the shortest to the
/// longest times, in any order of the calls, and refuses the same durations.
#[test]
fn sampled_states_follow_the_exact_map() {
    let mut net = SwitchedNetlist::new();
    let [bus, swing, out] = [(); 3].map(|()| net.node());
    net.voltage(bus, GROUND, volt(48.)).unwrap();
    let gate = net.switch(bus, swing, ohm(0.01)).unwrap();
    let c_swing = net.capacitor(swing, GROUND, farad(200e-12)).unwrap();
    let coil = net.inductor(swing, out, henry(10e-6)).unwrap();
    let c_out = net.capacitor(out, GROUND, farad(20e-6)).unwrap();
    net.resistor(out, GROUND, ohm(50.)).unwrap();
    let circuit = net.prepare::<3>().unwrap();
    let start = circuit
        .state(
            &[(c_swing, volt(-0.7)), (c_out, volt(20.))],
            &[(coil, amp(1.5))],
        )
        .unwrap();
    for closed in [&[gate][..], &[]] {
        let phase = circuit.phase(&circuit.gates(closed)).unwrap();
        for exponent in [-6, -15, -9, -12, -7, -10, -8, -13, -11, -14] {
            for part in [1., 2.3, 7.1] {
                let time = sec(part * 10_f64.powi(exponent));
                let exact = phase
                    .mode()
                    .over(time)
                    .unwrap()
                    .apply(start.as_raw())
                    .unwrap();
                let sampled = phase.state(&start, time).unwrap();
                for ((a, b), size) in sampled.as_raw().iter().zip(exact).zip([48., 48., 5.]) {
                    assert!((a - b).abs() < 1e-10 * size, "{time:?}: {a} {b}");
                }
            }
        }
        assert_eq!(phase.state(&start, sec(0.)).unwrap(), start);
        for time in [-1e-9, f64::NAN, f64::INFINITY, 1e300] {
            assert!(phase.state(&start, sec(time)).is_err(), "{time}");
        }
        let mut bad = circuit.rest();
        assert_eq!(
            circuit.set_voltage(&mut bad, c_swing, volt(f64::NAN)),
            Err(CircuitError::State)
        );
    }
}

/// A diode with its anode, cathode and forward voltage.
type Placed = (Diode, Node, Node, f64);

/// Follow a pattern from a state and check every diode in every interval.
fn conforms<const N: usize>(
    circuit: &SwitchedCircuit<N>,
    diodes: &[Placed],
    start: CircuitState<N>,
    closed: &[electra_circuit::transient::circuit::Switch],
    length: f64,
) -> usize {
    let mut run = circuit.run(start).unwrap();
    let (mut count, mut time) = (0, 0.);
    run.advance(&circuit.gates(closed), sec(length), |i| {
        count += 1;
        time += i.duration.into_base();
        for part in [0., 0.3, 1.] {
            let x = i.state(i.duration * part).unwrap();
            for &(diode, anode, cathode, drop) in diodes {
                let amps = i.phase.current(diode).unwrap().at(&x).into_base();
                assert!(amps > -1e-7, "{amps:e} A at {time:e} s");
                // A string of blocking diodes leaves the levels between them open.
                if let Ok(v) = i.phase.voltage(anode, cathode)
                    && !i.phase.conduction().diode(diode)
                {
                    let v = v.at(&x).into_base();
                    assert!(v < drop + 1e-7, "{v} V at {time:e} s");
                }
            }
        }
    })
    .unwrap();
    close(time, length, 1e-9);
    count
}

/// Transformer-coupled full-bridge rectifier behind a half bridge.
fn rectifier(
    bus: f64,
    limit: f64,
    [couple, primary, secondary, coupling]: [f64; 4],
    diodes: [(f64, f64); 4],
    [store, load]: [f64; 2],
    node: Option<f64>,
) -> (
    SwitchedNetlist,
    electra_circuit::transient::circuit::Switch,
    Vec<Placed>,
) {
    let mut net = SwitchedNetlist::new();
    let [rail, swing, hot, a, b, plus] = [(); 6].map(|()| net.node());
    net.voltage(rail, GROUND, volt(bus)).unwrap();
    let high = net
        .limited_switch(rail, swing, ohm(5e-3), amp(limit))
        .unwrap();
    net.capacitor(swing, hot, farad(couple)).unwrap();
    let first = net.inductor(hot, GROUND, henry(primary)).unwrap();
    let second = net.inductor(a, b, henry(secondary)).unwrap();
    net.couple(first, second, Dimensionless::from_base(coupling))
        .unwrap();
    let ends = [(a, plus), (b, plus), (GROUND, a), (GROUND, b)];
    let mut list: Vec<_> = ends
        .into_iter()
        .zip(diodes)
        .map(|((p, n), (drop, on))| {
            let part = net.diode(p, n, volt(drop), ohm(on)).unwrap();
            (part, p, n, drop)
        })
        .collect();
    for (p, n) in [(swing, rail), (GROUND, swing)] {
        let part = net.diode(p, n, volt(0.6), ohm(5e-3)).unwrap();
        list.push((part, p, n, 0.6));
    }
    net.capacitor(plus, GROUND, farad(store)).unwrap();
    net.resistor(plus, GROUND, ohm(load)).unwrap();
    if let Some(node) = node {
        net.capacitor(swing, GROUND, farad(node)).unwrap();
    }
    (net, high, list)
}

/// A winding that carries nothing keeps its diodes at exactly zero. It must neither
/// end an interval again and again nor slow the search down to its base step.
#[test]
fn idle_windings_do_not_stall_a_run() {
    let drops = [
        (0.855, 0.028),
        (0.99, 3.7e-3),
        (0.286, 0.108),
        (0.463, 0.218),
    ];
    let windings = [0.318e-6, 7.66e-6, 2.26e-6, 0.356];
    let (net, high, list) = rectifier(51.3, 0.703, windings, drops, [0.229e-6, 41.9], None);
    let circuit = net.prepare::<4>().unwrap();
    let count = conforms(&circuit, &list, circuit.rest(), &[high], 19.8e-6);
    assert!(count < 1000, "{count}");

    let drops = [(0.26, 0.04), (0.46, 3.4e-3), (0.69, 0.053), (0.46, 0.0133)];
    let windings = [44.7e-9, 18.9e-6, 333e-6, -0.947];
    let store = [0.449e-6, 99.4];
    let (net, high, list) = rectifier(5.1, 5.22, windings, drops, store, Some(17e-12));
    let circuit = net.prepare::<5>().unwrap();
    let count = conforms(&circuit, &list, circuit.rest(), &[high], 10.1e-6);
    assert!(count < 1000, "{count}");
}

/// When a diode current ends, rounding of the two patterns differs by the ratio of
/// their resistances. The pattern whose conditions move the right way must win.
#[test]
fn a_diode_beside_a_large_resistor_lets_go() {
    let mut net = SwitchedNetlist::new();
    let [bus, left, right, hot, plus] = [(); 5].map(|()| net.node());
    net.voltage(bus, GROUND, volt(224.57718404855814)).unwrap();
    let l = 3.0066289827481203e-6;
    let coils = [
        net.inductor(bus, left, henry(l)).unwrap(),
        net.inductor(right, bus, henry(l)).unwrap(),
        net.inductor(hot, GROUND, henry(1.0017920742055136e-6))
            .unwrap(),
    ];
    let side = 0.9192817939700739;
    for (a, b, k) in [(0, 1, 0.9477131896598701), (0, 2, side), (1, 2, side)] {
        net.couple(coils[a], coils[b], Dimensionless::from_base(k))
            .unwrap();
    }
    let c_left = net
        .capacitor(left, GROUND, farad(2.514459184712662e-12))
        .unwrap();
    let c_right = net
        .capacitor(right, GROUND, farad(2.101894318378399e-12))
        .unwrap();
    let list: Vec<_> = [
        (hot, plus, 0.5583165433140241, 0.01612132172572728),
        (GROUND, hot, 0.7816645018147252, 0.0090790365560736),
    ]
    .into_iter()
    .map(|(p, n, drop, on)| {
        let part = net.diode(p, n, volt(drop), ohm(on)).unwrap();
        (part, p, n, drop)
    })
    .collect();
    let c_plus = net
        .capacitor(plus, GROUND, farad(1.453737631756612e-7))
        .unwrap();
    net.resistor(plus, GROUND, ohm(163.0449524167355)).unwrap();
    net.resistor(hot, GROUND, ohm(10000.)).unwrap();
    let circuit = net.prepare::<6>().unwrap();
    let start = circuit
        .state(
            &[
                (c_left, volt(-27.710042068873296)),
                (c_right, volt(46.75711916938056)),
                (c_plus, volt(-13.087562599288782)),
            ],
            &[(coils[2], amp(0.6634180188094945))],
        )
        .unwrap();
    let count = conforms(&circuit, &list, start, &[], 1e-6);
    assert!(count > 100, "{count}");
}

/// A current rises to its limit over microseconds beside a time constant of
/// femtoseconds. The rounding level must not run ahead of it.
#[test]
fn a_slow_current_meets_its_limit_beside_a_fast_node() {
    let mut net = SwitchedNetlist::new();
    let [bus, left, right, mid, end] = [(); 5].map(|()| net.node());
    net.voltage(bus, GROUND, volt(304.848)).unwrap();
    let gates = [
        net.limited_switch(bus, left, ohm(1.417e-3), amp(1.08315))
            .unwrap(),
        net.switch(bus, right, ohm(1.045e-3)).unwrap(),
        net.switch(right, GROUND, ohm(0.1613)).unwrap(),
    ];
    let list: Vec<Placed> = [
        (left, bus, 0.278, 0.218),
        (right, bus, 0.411, 6.49e-3),
        (GROUND, left, 0.586, 1.62e-3),
        (GROUND, right, 0.451, 0.0916),
    ]
    .into_iter()
    .map(|(p, n, drop, on)| {
        let part = net.diode(p, n, volt(drop), ohm(on)).unwrap();
        (part, p, n, drop)
    })
    .collect();
    let c_left = net.capacitor(left, GROUND, farad(2.263e-12)).unwrap();
    let l1 = net.inductor(left, mid, henry(2.695e-7)).unwrap();
    net.resistor(mid, end, ohm(0.8997)).unwrap();
    let c_end = net.capacitor(end, right, farad(1.0098e-9)).unwrap();
    let l2 = net.inductor(end, right, henry(9.46e-6)).unwrap();
    let circuit = net.prepare::<4>().unwrap();
    let start = circuit
        .state(
            &[(c_left, volt(-23.85)), (c_end, volt(6.043))],
            &[(l1, amp(0.)), (l2, amp(0.2428))],
        )
        .unwrap();
    let count = conforms(&circuit, &list, start, &gates, 25e-6);
    assert!((3..1000).contains(&count), "{count}");
}

/// A node that rings through zero while other states hold still or run free: the
/// search must keep every state that acts on the diode.
#[test]
fn a_ringing_node_turns_on_its_diode() {
    let mut net = SwitchedNetlist::new();
    let [a, b, c, d, e, f] = [(); 6].map(|()| net.node());
    let coils = [
        (e, GROUND, 7.38e-6),
        (c, e, 0.1379e-3),
        (a, GROUND, 0.17077e-3),
    ]
    .map(|(p, n, l)| net.inductor(p, n, henry(l)).unwrap());
    net.couple(coils[0], coils[1], Dimensionless::from_base(0.2667))
        .unwrap();
    let caps: Vec<Capacitor> = [
        (d, f, 25.47e-9),
        (a, f, 52.48e-9),
        (GROUND, d, 10.61e-9),
        (c, d, 1.593e-9),
        (a, e, 250e-9),
        (b, d, 50.74e-9),
    ]
    .into_iter()
    .map(|(p, n, value)| net.capacitor(p, n, farad(value)).unwrap())
    .collect();
    for (p, n, value) in [(c, d, 137.68), (a, f, 179.53), (b, a, 5226.)] {
        net.resistor(p, n, ohm(value)).unwrap();
    }
    let list: Vec<Placed> = [(f, a, 0.7, 0.0214), (c, d, 0., 0.0314)]
        .into_iter()
        .map(|(p, n, drop, on)| {
            let part = net.diode(p, n, volt(drop), ohm(on)).unwrap();
            (part, p, n, drop)
        })
        .collect();
    let circuit = net.prepare::<9>().unwrap();
    let start = circuit
        .state(
            &[
                (caps[0], volt(10.93)),
                (caps[1], volt(-20.04)),
                (caps[2], volt(-48.9)),
                (caps[3], volt(-28.42)),
                (caps[4], volt(-33.78)),
                (caps[5], volt(3.562)),
            ],
            &[
                (coils[0], amp(-1.946)),
                (coils[1], amp(0.)),
                (coils[2], amp(-1.501)),
            ],
        )
        .unwrap();
    let count = conforms(&circuit, &list, start, &[], 20e-6);
    assert!(count > 25, "{count}");
}
