//! Integration tests for transient/AC Monte Carlo, reactive tolerances, and per-sample failures.
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearCircuit, TransientAccuracy,
};
use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
use electra_circuit::tolerance::{SampleFailureKind, Spread, Study};
use electra_circuit::{
    CrossingEdge, CrossingSpec, Dimensionless, ElectricCurrent, ElectricPotential, Frequency,
    TranMeasure, TranSignal, parse,
};
use std::f64::consts::TAU;

fn pct(p: f64) -> Dimensionless {
    Dimensionless::from_base(p / 100.)
}

#[test]
fn transient_monte_carlo_is_thread_count_independent_and_prefix_stable() {
    let deck = "\
V1 in 0 PULSE(0 1 0 1p 1p 10n 20n)
R1 in out 1k
C1 out 0 1p
.tran 20p 4n
";
    let circuit = parse(deck).unwrap();
    let spec = circuit.tran_spec().unwrap();
    let net = NonlinearCircuit::new(circuit);

    let build = |threads: usize| {
        let mut study = Study::new(&net, NewtonOptions::default()).with_threads(threads);
        study.vary(&["R1"], pct(5.), Spread::Uniform).unwrap();
        study
            .vary_reactive(&["C1"], pct(10.), Spread::Uniform)
            .unwrap();
        let t_half = study
            .measure_time(TranMeasure::when(
                "t_half",
                CrossingSpec::voltage(
                    TranSignal::Voltage("out".into()),
                    ElectricPotential::from_base(0.5),
                    CrossingEdge::Rise(1),
                    None,
                ),
            ))
            .unwrap();
        (study, t_half)
    };

    let (s1, p1) = build(1);
    let (s4, p4) = build(4);
    let acc = TransientAccuracy::default();
    let r1 = s1.transient_monte_carlo(spec, acc, 42, 32).unwrap();
    let r4 = s4.transient_monte_carlo(spec, acc, 42, 32).unwrap();
    assert_eq!(r1.failures(), &[]);
    assert_eq!(r1.total(), 32);
    assert_eq!(r1.succeeded(), 32);

    let v1: Vec<u64> = r1.values(p1).map(|t| t.into_base().to_bits()).collect();
    let v4: Vec<u64> = r4.values(p4).map(|t| t.into_base().to_bits()).collect();
    assert_eq!(v1, v4, "results must be bit-identical across thread counts");

    // Prefix stability: 16 draws equals the first 16 of 32 draws.
    let r16 = s1.transient_monte_carlo(spec, acc, 42, 16).unwrap();
    let v16: Vec<u64> = r16.values(p1).map(|t| t.into_base().to_bits()).collect();
    assert_eq!(v16, v1[..16]);

    // Mean half-crossing matches ln(2) * R * C within statistical spread.
    let want = 2_f64.ln() * 1e-9;
    let mean = r1.mean(p1).into_base();
    assert!((mean - want).abs() < 0.1 * want, "mean={mean} want={want}");
}

#[test]
fn tolerant_dc_and_corners_collect_failures_without_aborting() {
    let junction = JunctionDiode::new(
        ElectricCurrent::from_base(1e-14),
        Dimensionless::from_base(1.),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    let model = DiodeModel::new(junction);
    // At nominal V1=0.6 V, ideal diode converges cleanly. At V1=0.6+30=30.6 V, it fails with UnboundedJunction.
    let mut shorted = NonlinearCircuit::new(parse("V1 a 0 0.6").unwrap());
    shorted.diode("D1", ["a", "0"], &model).unwrap();

    let mut study = Study::new(&shorted, NewtonOptions::default());
    study
        .vary_voltage("V1", ElectricPotential::from_base(30.), Spread::Uniform)
        .unwrap();
    let i_v1 = study.current("V1").unwrap();

    let corners = study.corners_tolerant().unwrap();
    assert_eq!(corners.total(), 2);
    assert_eq!(corners.succeeded(), 1);
    assert_eq!(corners.failures().len(), 1);
    assert_eq!(corners.failures()[0].sample, 1);
    assert_eq!(corners.failures()[0].kind, SampleFailureKind::Solver);
    assert!(
        corners.failures()[0].message.contains("D1"),
        "{}",
        corners.failures()[0]
    );
    let vals: Vec<f64> = corners.values(i_v1).map(|i| i.into_base()).collect();
    assert!(vals[0].is_finite() && vals[1].is_nan());
    // Summary statistics exclude failed NaN rows.
    assert!(corners.mean(i_v1).into_base().is_finite());
    let [lo, hi] = corners.range(i_v1);
    assert!(lo.into_base().is_finite() && hi.into_base().is_finite());
    assert!(
        corners
            .quantile(i_v1, Dimensionless::from_base(0.5))
            .is_some()
    );

    // Monte Carlo tolerant completes all draws even with failing high-voltage draws.
    let mc = study.monte_carlo_tolerant(7, 24).unwrap();
    assert_eq!(mc.total(), 24);
    assert!(
        !mc.failures().is_empty(),
        "expected some failing high-V draws"
    );
    assert!(mc.succeeded() > 0, "expected some converging low-V draws");
    assert!(mc.mean(i_v1).into_base().is_finite());
}

#[test]
fn ac_corners_and_monte_carlo_match_rc_transfer_magnitude() {
    let deck = "V1 in 0 0\nR1 in out 1k\nC1 out 0 1u\n";
    let net = NonlinearCircuit::new(parse(deck).unwrap());
    let mut study = Study::new(&net, NewtonOptions::default()).with_threads(2);
    study.vary(&["R1"], pct(10.), Spread::Uniform).unwrap();
    study
        .vary_reactive(&["C1"], pct(10.), Spread::Uniform)
        .unwrap();
    let v_out = study.ac_voltage_magnitude("out").unwrap();

    let f0 = 1. / (TAU * 1e3 * 1e-6);
    let exc = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
    let corners = study
        .ac_corners("V1", exc, Frequency::from_base(f0))
        .unwrap();
    assert_eq!(corners.failures(), &[]);
    let [lo, hi] = corners.range(v_out);
    // At nominal fc, wRC = 1; corners are wRC in [0.81, 1.21].
    let want_hi = (1. + 0.81_f64.powi(2)).sqrt().recip();
    let want_lo = (1. + 1.21_f64.powi(2)).sqrt().recip();
    assert!(
        (lo.into_base() - want_lo).abs() < 1e-12,
        "{lo:?} vs {want_lo}"
    );
    assert!(
        (hi.into_base() - want_hi).abs() < 1e-12,
        "{hi:?} vs {want_hi}"
    );

    let mc = study
        .ac_monte_carlo("V1", exc, Frequency::from_base(f0), 99, 64)
        .unwrap();
    assert_eq!(mc.failures(), &[]);
    let mean = mc.mean(v_out).into_base();
    assert!((mean - std::f64::consts::FRAC_1_SQRT_2).abs() < 0.05);
}

#[test]
fn round14_zero_probe_studies_execute_samples_and_validate_ac_source() {
    // R14-6a: Zero-probe DC corner study on a failing diode corner must actually run samples
    // and report failures instead of falsely reporting 100% pass rate.
    let junction = JunctionDiode::new(
        ElectricCurrent::from_base(1e-14),
        Dimensionless::from_base(1.),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    let model = DiodeModel::new(junction);
    let mut shorted = NonlinearCircuit::new(parse("V1 a 0 0.6").unwrap());
    shorted.diode("D1", ["a", "0"], &model).unwrap();
    let mut dc_study = Study::new(&shorted, NewtonOptions::default());
    dc_study
        .vary_voltage("V1", ElectricPotential::from_base(30.), Spread::Uniform)
        .unwrap();
    // No probes registered (`width == 0`)!
    assert!(
        dc_study.corners().is_err(),
        "R14-6a: zero-probe DC corners must fail on non-converging corner"
    );
    let dc_tol = dc_study.corners_tolerant().unwrap();
    assert_eq!(dc_tol.total(), 2);
    assert_eq!(dc_tol.failures().len(), 1);
    assert_eq!(dc_tol.succeeded(), 1);

    // R14-6b: Zero-probe AC corner study with nonexistent source name must record failures
    // instead of silently succeeding with 100% pass rate.
    let deck = "V1 in 0 0\nR1 in out 1k\nC1 out 0 1u\n";
    let net = NonlinearCircuit::new(parse(deck).unwrap());
    let mut ac_study = Study::new(&net, NewtonOptions::default());
    ac_study.vary(&["R1"], pct(10.), Spread::Uniform).unwrap();
    let exc = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1., 0.)));
    let ac_res = ac_study
        .ac_corners("NONEXISTENT_SRC", exc, Frequency::from_base(1e3))
        .unwrap();
    assert_eq!(ac_res.total(), 2);
    assert_eq!(
        ac_res.failures().len(),
        2,
        "R14-6b: zero-probe AC study must run samples and record bad source failures"
    );
    assert_eq!(ac_res.succeeded(), 0);

    // R14-6c: Zero-probe transient study on a circuit with failing corner must record failures.
    let tran_circuit = parse("V1 a 0 0.6\n.tran 1n 10n\n").unwrap();
    let spec = tran_circuit.tran_spec().unwrap();
    let mut tran_shorted = NonlinearCircuit::new(tran_circuit);
    tran_shorted.diode("D1", ["a", "0"], &model).unwrap();
    let mut tran_study = Study::new(&tran_shorted, NewtonOptions::default());
    tran_study
        .vary_voltage("V1", ElectricPotential::from_base(30.), Spread::Uniform)
        .unwrap();
    let tran_res = tran_study
        .transient_corners(spec, TransientAccuracy::default())
        .unwrap();
    assert_eq!(tran_res.total(), 2);
    assert_eq!(
        tran_res.failures().len(),
        1,
        "R14-6c: zero-probe transient study must run samples and record failing corner"
    );
    assert_eq!(tran_res.succeeded(), 1);

    // Multi-batch + multi-thread zero-probe Monte Carlo (`draws > BATCH`) and `draws == 0`.
    let mc_zero_probe = Study::new(&shorted, NewtonOptions::default()).with_threads(4);
    let mut mc_study = mc_zero_probe;
    mc_study
        .vary_voltage("V1", ElectricPotential::from_base(30.), Spread::Uniform)
        .unwrap();
    let mc_res = mc_study.monte_carlo_tolerant(11, 70).unwrap();
    assert_eq!(mc_res.total(), 70);
    assert!(!mc_res.failures().is_empty());
    assert_eq!(mc_res.succeeded() + mc_res.failures().len(), 70);
    let mc_empty = mc_study.monte_carlo_tolerant(11, 0).unwrap();
    assert_eq!(mc_empty.total(), 0);
    assert_eq!(mc_empty.succeeded(), 0);
}
