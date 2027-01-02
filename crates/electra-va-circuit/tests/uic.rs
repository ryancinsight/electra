//! Transients of Verilog-A modules that start without an operating point.
use electra_circuit::nonlinear::{
    InitialConditions, NewtonOptions, NonlinearCircuit, TransientAccuracy,
};
use electra_circuit::semiconductor::ThermodynamicTemperature;
use electra_circuit::{ElectricPotential, Transient, parse};
use electra_va_circuit::VaCompactPlugin;
use std::sync::Arc;

/// Largest difference between a voltage of a run and a function of the time.
fn off(run: &Transient, node: &str, exact: impl Fn(f64) -> f64) -> f64 {
    assert!(run.samples.len() > 50);
    assert_eq!(run.samples[0].time.into_base(), 0.);
    let off = run.samples.iter().map(|sample| {
        let time = sample.time.into_base();
        (sample.volts.get(node).unwrap().into_base() - exact(time)).abs()
    });
    off.fold(0., f64::max)
}

/// Run `deck` with a Verilog-A module `m(a, c)` between `a` and the reference, from `.ic V(a)=1`.
fn module(contributions: &str, deck: &str) -> Transient {
    let source = format!(
        "module m(a, c);\n inout a, c;\n electrical a, c, ai;\n analog begin\n{contributions}\n end\nendmodule\n"
    );
    let warm = ThermodynamicTemperature::from_base(300.15);
    let model = VaCompactPlugin::from_source(&source, warm, &[]).unwrap();
    let linear = parse(&format!("* va\n{deck}\n.end\n")).unwrap();
    let spec = linear.tran_spec().unwrap();
    let mut net = NonlinearCircuit::new(linear);
    net.compact_model("U1", &["a", "0"], Arc::new(model))
        .unwrap();
    let start = InitialConditions::default()
        .without_operating_point()
        .with_node_voltage("a", ElectricPotential::from_base(1.));
    let options = NewtonOptions::default();
    let run = net.transient_with_ic(spec, &start, options, TransientAccuracy::LINEAR);
    run.unwrap()
}

/// The order in which a module states its branches does not matter.
#[test]
fn a_module_starts_with_the_charge_of_its_lead() {
    let lead = "I(a, ai) <+ V(a, ai) / 100;";
    let inner = "I(ai, c) <+ V(ai, c) / 1e5 + ddt(1n * V(ai, c));";
    for both in [[lead, inner], [inner, lead]] {
        let run = module(&both.concat(), "R1 a 0 1k\n.tran 10n 2u");
        // 1 nF behind 100 ohm discharges into 1 kohm and 100 kohm.
        let tau = 1e-9 / (1. / 1100. + 1e-5);
        assert!(off(&run, "a", |t| (-t / tau).exp() / 1.1) < 1e-5);
    }
}

/// The current inside a module starts from zero, whatever its voltage.
#[test]
fn a_module_with_an_inductance_starts_without_a_current() {
    let branch = "V(a, c) <+ 25.0 * I(a, c) + ddt(10u * I(a, c)); I(a, ai) <+ V(a, ai) / 1.0;";
    let run = module(branch, "V1 in 0 5\nR1 in a 100\n.tran 1n 400n");
    let settled = 5. * 25. / 125.;
    let exact = |t: f64| settled + (5. - settled) * (-t * 125. / 10e-6).exp();
    assert!(off(&run, "a", exact) < 1e-4);
}
