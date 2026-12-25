//! Tests for Relaxed Vector Fitting rational macromodels.
use electra_ac::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    interconnect::Line,
    vector_fit::{VectorFitOptions, fit_rational},
};
use std::f64::consts::TAU;

#[test]
fn recovers_multi_pole_rational_function_accurately() {
    let p_real = Complex64::new(-2. * TAU * 100., 0.);
    let p_c1 = Complex64::new(-0.08 * TAU * 500., TAU * 500.);
    let p_c2 = Complex64::new(-0.08 * TAU * 500., -TAU * 500.);
    let r_real = Complex64::new(300., 0.);
    let r_c1 = Complex64::new(150., -40.);
    let r_c2 = Complex64::new(150., 40.);
    let d_true = 0.25;

    let mut samples = Vec::new();
    for i in 0..80 {
        let f = 10. * 10_f64.powf(3. * (i as f64) / 79.);
        let s = Complex64::new(0., TAU * f);
        let h = Complex64::new(d_true, 0.)
            + r_real / (s - p_real)
            + r_c1 / (s - p_c1)
            + r_c2 / (s - p_c2);
        samples.push((Frequency::from_base(f), h));
    }
    let model = fit_rational(
        &samples,
        VectorFitOptions {
            order: 3,
            iterations: 10,
            relax: true,
            enforce_stability: true,
            fit_constant: true,
            fit_proportional: false,
        },
    )
    .unwrap();
    assert!(
        model.is_stable(),
        "poles must lie in LHP: {:?}",
        model.poles
    );
    assert!(
        model.rms_error < 1e-8,
        "expected tight rational recovery, got rms={}",
        model.rms_error
    );
    assert!((model.constant - d_true).abs() < 1e-7);
    let subckt = model.to_spice_subckt("test_fit");
    assert!(subckt.contains(".subckt test_fit in out ref"));
    assert!(subckt.contains(".ends test_fit"));
}

#[test]
fn fits_lossy_transmission_line_s21_stably() {
    let z0 = ElectricalImpedance::from_base(50.);
    let line = Line::new(
        ElectricalImpedance::from_base(1.5),
        Inductance::from_base(25e-9),
        ElectricConductance::from_base(2e-4),
        Capacitance::from_base(10e-12),
    )
    .unwrap();
    let mut samples = Vec::new();
    for i in 0..100 {
        let f = 1e6 * 10_f64.powf(2.7 * (i as f64) / 99.);
        let tp = line.at(Frequency::from_base(f), z0).unwrap();
        samples.push((Frequency::from_base(f), tp.transmission));
    }
    let model = fit_rational(
        &samples,
        VectorFitOptions {
            order: 8,
            iterations: 10,
            relax: true,
            enforce_stability: true,
            fit_constant: true,
            fit_proportional: false,
        },
    )
    .unwrap();
    assert!(model.is_stable());
    assert!(
        model.rms_error < 5e-2,
        "expected reasonable S21 fit, got rms={}",
        model.rms_error
    );
}
