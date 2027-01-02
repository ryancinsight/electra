//! Issue #604: `analysis()` answers for the analysis that evaluates the Verilog-A model.

use std::sync::Arc;

use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, NoiseSpec, NonlinearCircuit};
use electra_circuit::semiconductor::{CompactModelPlugin, ThermodynamicTemperature};
use electra_circuit::{ElectricPotential, Time, TranSpec, parse};
use electra_va::{AnalysisGuard, AnalysisKind, VaCompiledModule};
use electra_va_circuit::VaCompactPlugin;

const TEMP_K: f64 = 300.15;

/// A 1 kohm resistor whose current is scaled by the `analysis()` answers, one bit each.
const PROBE: &str = r#"
module probe(a, b);
  inout a, b;
  electrical a, b;
  real k;
  analog begin
    k = 1.0;
    if (analysis("dc")) k = k + 2.0;
    if (analysis("static")) k = k + 4.0;
    if (analysis("tran")) k = k + 8.0;
    if (analysis("ic")) k = k + 16.0;
    if (analysis("ac")) k = k + 32.0;
    if (analysis("noise")) k = k + 64.0;
    if (analysis("nodeset")) k = k + 128.0;
    I(a, b) <+ k * V(a, b) / 1000.0;
  end
endmodule
"#;

/// The same answers, as a 1 mA current sink, so that the probe adds no conductance.
const SINK: &str = r#"
module sink(a, b);
  inout a, b;
  electrical a, b;
  real k;
  analog begin
    k = 1.0;
    if (analysis("dc")) k = k + 2.0;
    if (analysis("static")) k = k + 4.0;
    if (analysis("tran")) k = k + 8.0;
    if (analysis("ic")) k = k + 16.0;
    if (analysis("ac")) k = k + 32.0;
    if (analysis("noise")) k = k + 64.0;
    if (analysis("nodeset")) k = k + 128.0;
    I(a, b) <+ k * 1u;
  end
endmodule
"#;

const DC: f64 = 1.0 + 2.0 + 4.0 + 128.0;
const TRAN_OP: f64 = 1.0 + 4.0 + 8.0 + 16.0 + 128.0;
const TRAN: f64 = 1.0 + 8.0;
const AC_OP: f64 = 1.0 + 4.0 + 32.0;
const AC: f64 = 1.0 + 32.0;
const NOISE_OP: f64 = 1.0 + 4.0 + 64.0;

fn plugin() -> Arc<dyn CompactModelPlugin> {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    Arc::new(VaCompactPlugin::from_source(PROBE, temp, &[]).unwrap())
}

/// Divider: 1 V source, 1 kohm, probe to ground. Node `a` is `1 / (1 + k)`.
fn divider(source: &str) -> NonlinearCircuit<'static> {
    let deck = format!("{source}\nR1 in a 1k\n");
    let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
    net.compact_model("X1", &["a", "0"], plugin()).unwrap();
    net
}

fn k_of(va: f64) -> f64 {
    (1.0 - va) / va
}

#[test]
fn dc_operating_point_and_sweep_answer_dc_static_nodeset() {
    let net = divider("V1 in 0 1.0");
    let pt = net.operating_point(NewtonOptions::default()).unwrap();
    let k = k_of(pt.voltage("a").unwrap().into_base());
    assert!((k - DC).abs() < 1e-9, "dc k = {k}");

    let net = divider("V1 in 0 1.0");
    let mut sweep = net
        .sweep_source(
            "V1",
            electra_circuit::SweepRange::Voltage(electra_circuit::LinearSweep {
                start: ElectricPotential::from_base(0.5),
                stop: ElectricPotential::from_base(1.0),
                step: ElectricPotential::from_base(0.5),
            }),
            NewtonOptions::default(),
        )
        .unwrap();
    let mut n = 0;
    let mut source = 0.5;
    while let Some(s) = sweep.next_point().unwrap() {
        let k = k_of(s.result.voltage("a").unwrap().into_base() / source);
        source += 0.5;
        assert!((k - DC).abs() < 1e-9, "sweep k = {k}");
        n += 1;
    }
    assert!(n > 0);
}

#[test]
fn ac_operating_point_and_ac_stamp_answer_ac() {
    let net = divider("V1 in 0 1.0");
    let ss = net.small_signal(NewtonOptions::default()).unwrap();
    let k = k_of(ss.dc().voltage("a").unwrap().into_base());
    assert!((k - AC_OP).abs() < 1e-9, "ac op k = {k}");

    let one = AcExcitation::Voltage(ElectricPotential::from_base(electra_ac::Complex64::new(
        1.0, 0.0,
    )));
    let ac = net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", one)
        .unwrap();
    let va = ac
        .solve(electra_ac::Frequency::from_base(1e3))
        .unwrap()
        .voltage("a")
        .unwrap()
        .into_base()
        .norm();
    let k = k_of(va);
    assert!((k - AC).abs() < 1e-6, "ac k = {k}");
}

#[test]
fn transient_initial_point_is_tran_op_and_steps_are_tran() {
    let net = divider("V1 in 0 1.0");
    let spec = TranSpec {
        step: Time::from_base(1e-9),
        stop: Time::from_base(5e-9),
        start: Time::from_base(0.0),
        max_step: None,
    };
    let run = net
        .transient_within(spec, NewtonOptions::default(), Default::default())
        .unwrap();
    let ks: Vec<(f64, f64)> = (0..run.samples.len())
        .map(|i| {
            let s = &run.samples[i];
            (s.time.into_base(), k_of(sample_voltage(s, "a")))
        })
        .collect();
    println!("{ks:?}");
    assert!((ks[0].1 - TRAN_OP).abs() < 1e-6, "tran op {ks:?}");
    for &(_, k) in &ks[1..] {
        assert!((k - TRAN).abs() < 1e-6, "tran {ks:?}");
    }
}

fn sample_voltage(s: &electra_circuit::TranSample, node: &str) -> f64 {
    s.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .expect("node voltage present")
        .1
        .into_base()
}

/// Output noise of a Verilog-A current sink at `a` whose noise density is `V(a)`, so it depends
/// on the bias voltage and hence on the sink's `k` at the bias point. The sink adds no
/// conductance, so the noise transfer does not depend on `k`. `fixed` replaces the sink by one
/// with a constant `k`.
fn sink_noise(fixed: Option<f64>) -> f64 {
    let mut net = NonlinearCircuit::new(parse("V1 in 0 0.8\nR1 in a 1k\n").unwrap());
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    let src = match fixed {
        None => SINK.replace(
            "    I(a, b) <+ k * 1u;\n",
            "    I(a, b) <+ k * 1u;\n    I(a, b) <+ white_noise(V(a, b) * V(a, b));\n",
        ),
        Some(k) => format!(
            "module fixed(a, b); inout a, b; electrical a, b; analog begin I(a, b) <+ {k} * 1u; I(a, b) <+ white_noise(V(a, b) * V(a, b)); end endmodule"
        ),
    };
    assert!(src.contains("white_noise"), "{src}");
    let sink: Arc<dyn CompactModelPlugin> =
        Arc::new(VaCompactPlugin::from_source(&src, temp, &[]).unwrap());
    net.compact_model("X1", &["a", "0"], sink).unwrap();
    let ss = net.small_signal(NewtonOptions::default()).unwrap();
    let spec = NoiseSpec {
        output_positive: "a".into(),
        output_negative: None,
        input_source: None,
        temperature: temp,
    };
    ss.noise_sweep(&spec, &[electra_ac::Frequency::from_base(1e6)])
        .unwrap()
        .points[0]
        .output
        .into_base()
}

#[test]
fn noise_operating_point_answers_noise_and_static() {
    let probe = sink_noise(None);
    let noise_op = sink_noise(Some(NOISE_OP));
    let ac_op = sink_noise(Some(AC_OP));
    println!("{probe:e} {noise_op:e} {ac_op:e}");
    assert!(
        (probe - noise_op).abs() <= 1e-9 * noise_op,
        "{probe:e} vs {noise_op:e}"
    );
    assert!(
        (noise_op - ac_op).abs() > 1e-6 * noise_op,
        "references must differ"
    );
}

#[test]
fn standalone_evaluation_matches_no_analysis_and_noise_evaluation_matches_noise() {
    let inst = VaCompiledModule::compile_str(PROBE)
        .unwrap()
        .instantiate_default(TEMP_K)
        .unwrap();
    let k = inst.eval(&[1.0, 0.0]).unwrap().currents[0] * 1000.0;
    assert!((k - 1.0).abs() < 1e-12, "standalone k = {k}");
    {
        let _g = AnalysisGuard::enter(AnalysisKind::Dc);
        let k = inst.eval(&[1.0, 0.0]).unwrap().currents[0] * 1000.0;
        assert!((k - DC).abs() < 1e-12, "guarded dc k = {k}");
    }
    let k = inst.eval(&[1.0, 0.0]).unwrap().currents[0] * 1000.0;
    assert!((k - 1.0).abs() < 1e-12, "restored k = {k}");
}

#[test]
fn unknown_analysis_names_are_rejected() {
    let src = PROBE.replace("analysis(\"dc\")", "analysis(\"dcsweep\")");
    let err = VaCompiledModule::compile_str(&src).unwrap_err();
    let text = format!("{err:?}");
    assert!(
        text.contains("unknown `analysis(...)` name 'dcsweep'"),
        "{text}"
    );
}

#[test]
fn several_analysis_names_match_any() {
    let src = PROBE.replace("analysis(\"dc\")", "analysis(\"dc\", \"tran\")");
    let inst = VaCompiledModule::compile_str(&src)
        .unwrap()
        .instantiate_default(TEMP_K)
        .unwrap();
    let _g = AnalysisGuard::enter(AnalysisKind::Tran);
    let k = inst.eval(&[1.0, 0.0]).unwrap().currents[0] * 1000.0;
    assert!((k - (TRAN + 2.0)).abs() < 1e-12, "k = {k}");
}
