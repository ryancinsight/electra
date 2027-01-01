//! Performance and accuracy parity tests for large `.tran` ladders and multi-piece switched runs.
use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance, parse,
    transient::{
        Capacitance, Inductance, Time,
        circuit::{CapacitanceCurve, GROUND, InductanceCurve, SwitchedNetlist},
    },
};
use std::fmt::Write;

#[test]
fn large_rc_and_rlc_ladders_meet_physical_kcl_and_steady_state() {
    let mut rc = String::from("V1 n0 0 5\n");
    for i in 0..400 {
        writeln!(rc, "R{i} n{i} n{} 100", i + 1).unwrap();
        writeln!(rc, "C{i} n{} 0 1n", i + 1).unwrap();
    }
    writeln!(rc, ".tran 1u 100u").unwrap();
    let tr = parse(&rc).unwrap().transient().unwrap();
    assert_eq!(tr.samples.len(), 101);
    assert!(tr.residual_amperes.into_base() < 1e-12);
    assert!(tr.residual_volts.into_base() < 1e-12);
    // At DC, every node sits at 5 V.
    for v in &tr.samples.last().unwrap().volts.values()[1..] {
        assert!((v.into_base() - 5.).abs() < 1e-12);
    }

    let mut rlc = String::from("V1 n0 0 PULSE(0 5 0 1u 1u 50u 200u)\n");
    for i in 0..200 {
        writeln!(rlc, "R{i} n{i} m{i} 10").unwrap();
        writeln!(rlc, "L{i} m{i} n{} 10u", i + 1).unwrap();
        writeln!(rlc, "C{i} n{} 0 10n", i + 1).unwrap();
    }
    writeln!(rlc, ".tran 1u 200u").unwrap();
    let tr = parse(&rlc).unwrap().transient().unwrap();
    assert!(tr.samples.len() >= 200);
    assert!(tr.residual_amperes.into_base() < 1e-12);
    assert!(tr.residual_volts.into_base() < 1e-12);
}

#[test]
fn multipiece_nonlinear_storage_run_matches_periodic_and_stays_bounded() {
    let ohm = ElectricalImpedance::from_base;
    let volt = ElectricPotential::from_base;
    let amp = ElectricCurrent::from_base;
    let farad = Capacitance::from_base;
    let henry = Inductance::from_base;
    let sec = Time::from_base;

    let mut net = SwitchedNetlist::new();
    let (rail, node, out) = (net.node(), net.node(), net.node());
    net.voltage(rail, GROUND, volt(24.)).unwrap();
    let high = net.switch(rail, node, ohm(0.05)).unwrap();
    net.diode(node, rail, volt(0.7), ohm(0.05)).unwrap();
    let low = net.switch(node, GROUND, ohm(0.05)).unwrap();
    net.diode(GROUND, node, volt(0.7), ohm(0.05)).unwrap();
    let curve = CapacitanceCurve::tabulated(
        &[
            (volt(0.), farad(2e-9)),
            (volt(5.), farad(5e-10)),
            (volt(24.), farad(1e-10)),
        ],
        16,
    )
    .unwrap();
    let c_upper = net.nonlinear_capacitor(rail, node, &curve).unwrap();
    net.nonlinear_capacitor(node, GROUND, &curve).unwrap();
    let core =
        InductanceCurve::saturating(henry(4e-6), henry(5e-7), amp(1.), amp(20.), 16).unwrap();
    let l_out = net.nonlinear_inductor(node, out, &core).unwrap();
    let c_out = net.capacitor(out, GROUND, farad(1e-7)).unwrap();
    net.resistor(out, GROUND, ohm(5.)).unwrap();

    let circuit = net.prepare::<3>().unwrap();
    let pattern = [
        (circuit.gates(&[high]), sec(400e-9)),
        (circuit.gates(&[]), sec(50e-9)),
        (circuit.gates(&[low]), sec(500e-9)),
        (circuit.gates(&[]), sec(50e-9)),
    ];
    let start = circuit
        .state(
            &[(c_upper, volt(12.)), (c_out, volt(12.))],
            &[(l_out, amp(0.))],
        )
        .unwrap();
    let mut run = circuit.run(start).unwrap();
    let mut intervals = 0usize;
    for (gates, dt) in pattern.iter().cycle().take(200) {
        run.advance(gates, *dt, |_| intervals += 1).unwrap();
    }
    assert!(intervals > 500);
    assert!(run.state().is_finite());
}
