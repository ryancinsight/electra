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
    let subckt = model.to_spice_subckt("test_fit").unwrap();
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

#[test]
fn real_eigenvalues_handles_real_conjugate_and_companion_matrices() {
    use electra_ac::vector_fit::real_eigenvalues;

    // Diagonal + 2x2 rotation block: eigenvalues 3, -7, -2 +/- 5j.
    let mut m = vec![
        3., 0., 0., 0., 0., -7., 0., 0., 0., 0., -2., 5., 0., 0., -5., -2.,
    ];
    let mut eigs = real_eigenvalues(4, &mut m).unwrap();
    eigs.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));
    let want = [
        Complex64::new(-7., 0.),
        Complex64::new(-2., -5.),
        Complex64::new(-2., 5.),
        Complex64::new(3., 0.),
    ];
    for (a, b) in eigs.iter().zip(&want) {
        assert!(
            (a.re - b.re).abs() < 1e-11 && (a.im - b.im).abs() < 1e-11,
            "{eigs:?}"
        );
    }

    // 10x10 Frobenius companion matrix for (s - 1)(s - 2)...(s - 10).
    let n = 10usize;
    let mut coeffs = vec![1.0_f64];
    for r in 1..=n {
        let mut next = vec![0.0_f64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] -= (r as f64) * c;
            next[i + 1] += c;
        }
        coeffs = next;
    }
    let mut comp = vec![0.0_f64; n * n];
    for i in 1..n {
        comp[i * n + (i - 1)] = 1.;
    }
    for i in 0..n {
        comp[i * n + (n - 1)] = -coeffs[i];
    }
    let mut roots = real_eigenvalues(n, &mut comp).unwrap();
    roots.sort_by(|a, b| a.re.total_cmp(&b.re));
    for (k, z) in roots.iter().enumerate() {
        let expected = (k + 1) as f64;
        assert!(
            (z.re - expected).abs() < 1e-5 && z.im.abs() < 1e-5,
            "{roots:?}"
        );
    }
}

#[test]
fn eigenvalues_do_not_depend_on_the_unit() {
    use electra_ac::vector_fit::real_eigenvalues;
    for unit in [1e-30, 1., 1e30] {
        // Without a diagonal, and with entries of very different sizes.
        let mut matrix = vec![0., 1e6 * unit, -1e-6 * unit, 0.];
        let found = real_eigenvalues(2, &mut matrix).unwrap();
        for value in found {
            assert!((value.im.abs() / unit - 1.).abs() < 1e-12 && value.re == 0.);
        }
    }
}

/// Tiny and huge matrices have the eigenvalues of the ordinary one, times their size.
#[test]
fn real_eigenvalues_scale_with_the_matrix() {
    use electra_ac::vector_fit::real_eigenvalues;
    let matrix = [4., 1., 2., 0.5, 3., 1., 1., 0.25, 2.];
    let sorted = |size: f64| {
        let mut scaled = matrix.map(|v: f64| v * size);
        let mut found = real_eigenvalues(3, &mut scaled).unwrap();
        found.sort_by(|a, b| b.re.total_cmp(&a.re));
        found
    };
    let known = sorted(1.);
    for size in [1e-300, 1e-100, 1e-60, 1e100, 1e300] {
        for (found, known) in sorted(size).iter().zip(&known) {
            assert!((*found / size - known).norm() < 1e-12, "{size:e} {found:?}");
        }
    }
    let found = real_eigenvalues(2, &mut [f64::MAX, 0., 0., 1.]).unwrap();
    assert!(found.iter().any(|v| v.re == f64::MAX));
    assert_eq!(real_eigenvalues(3, &mut [0.; 9]).unwrap().len(), 3);
    assert!(real_eigenvalues(2, &mut [1., f64::NAN, 0., 1.]).is_none());
}
