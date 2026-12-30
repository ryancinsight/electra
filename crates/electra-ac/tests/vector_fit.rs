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

#[test]
fn differentiator_maps_one_megahertz_to_radians_per_second() {
    let model = electra_ac::vector_fit::RationalModel {
        poles: vec![],
        residues: vec![],
        constant: 0.,
        proportional: 1.,
        rms_error: 0.,
        max_error: 0.,
    };
    let s = model.at(Frequency::from_base(1e6));
    assert_eq!(s.re, 0.);
    assert!((s.im - 6_283_185.307_179_586).abs() <= 1e-9);
    assert_eq!(model.at(Frequency::from_base(0.)).im, 0.);
}

#[test]
fn r6_16_extreme_frequency_sweeps_non_relaxed_and_overflow_checks() {
    use electra_ac::Complex64;
    use electra_ac::vector_fit::{VectorFitError, VectorFitOptions, fit_rational};

    // 1. Extreme low & high frequency sweeps where `fmin * fmax` would underflow/overflow.
    for (f_lo, f_hi) in [(1e-180_f64, 1e-170_f64), (1e155_f64, 1e165_f64)] {
        let f_mid = f_lo.sqrt() * f_hi.sqrt();
        let p = -std::f64::consts::TAU * f_mid;
        let samples: Vec<(Frequency, Complex64)> = (0..16)
            .map(|i| {
                let t = i as f64 / 15.0;
                let f = f_lo * (f_hi / f_lo).powf(t);
                let s = Complex64::new(0.0, std::f64::consts::TAU * f);
                let h = Complex64::new(1.0, 0.0) / (Complex64::new(1.0, 0.0) - s / p);
                (Frequency::from_base(f), h)
            })
            .collect();
        let model = fit_rational(
            &samples,
            VectorFitOptions {
                order: 2,
                iterations: 5,
                fit_constant: true,
                fit_proportional: false,
                relax: true,
                ..VectorFitOptions::default()
            },
        )
        .expect("extreme frequency sweep must not underflow/overflow w_scale");
        assert!(model.rms_error.is_finite());
        assert!(model.max_error < 1e-6, "max_error={}", model.max_error);
    }

    // 2. `relax: false` must converge cleanly without allocating a rank-deficient zero column.
    let samples: Vec<(Frequency, Complex64)> = (0..24)
        .map(|i| {
            let f = 10.0_f64.powf(1.0 + 4.0 * i as f64 / 23.0);
            let s = Complex64::new(0.0, std::f64::consts::TAU * f);
            let p1 = Complex64::new(-2.0 * std::f64::consts::PI * 500.0, 0.0);
            let p2 = Complex64::new(-2.0 * std::f64::consts::PI * 5_000.0, 0.0);
            let h = Complex64::new(1000.0, 0.0) / (s - p1)
                + Complex64::new(5000.0, 0.0) / (s - p2)
                + Complex64::new(0.25, 0.0);
            (Frequency::from_base(f), h)
        })
        .collect();
    let model = fit_rational(
        &samples,
        VectorFitOptions {
            order: 2,
            iterations: 8,
            fit_constant: true,
            fit_proportional: false,
            relax: false,
            ..VectorFitOptions::default()
        },
    )
    .expect("relax=false should fit cleanly");
    assert!(model.rms_error < 1e-6, "rms_error={}", model.rms_error);

    // 3. Near-f64::MAX amplitude scaling where un-scaling residues overflows must return Err, not Ok(Inf).
    let huge_samples: Vec<(Frequency, Complex64)> = (0..16)
        .map(|i| {
            let f = 1e6 + 1e5 * i as f64;
            let s = Complex64::new(0.0, std::f64::consts::TAU * f);
            let p = Complex64::new(-1e6, 0.0);
            let h = Complex64::new(1e307, 0.0) / (Complex64::new(1.0, 0.0) - s / p);
            (Frequency::from_base(f), h)
        })
        .collect();
    let res = fit_rational(
        &huge_samples,
        VectorFitOptions {
            order: 2,
            iterations: 5,
            fit_constant: true,
            fit_proportional: false,
            relax: true,
            ..VectorFitOptions::default()
        },
    );
    match res {
        Err(VectorFitError::Convergence) => {}
        Ok(m) => {
            assert!(
                m.residues
                    .iter()
                    .all(|r| r.re.is_finite() && r.im.is_finite())
                    && m.constant.is_finite()
                    && m.proportional.is_finite()
                    && m.rms_error.is_finite()
                    && m.max_error.is_finite(),
                "fit_rational returned non-finite un-scaled model: {m:?}"
            );
        }
        Err(other) => panic!("unexpected error: {other:?}"),
    }
}

#[test]
fn matrix_passivity_enforcement_preserves_non_reciprocity_with_zero_feedthrough() {
    use electra_ac::vector_fit::fit_rational_matrix;
    let w0 = std::f64::consts::TAU * 100e6;
    let samples: Vec<(Frequency, Vec<Complex64>)> = (0..=40)
        .map(|k| {
            let f = k as f64 * 10e6;
            let s = Complex64::new(0.0, std::f64::consts::TAU * f);
            let s21 = Complex64::new(1.03, 0.0) / (Complex64::new(1.0, 0.0) + s / w0);
            let z = Complex64::new(0.0, 0.0);
            (Frequency::from_base(f), vec![z, z, s21, z])
        })
        .collect();
    let opts = VectorFitOptions {
        order: 2,
        iterations: 10,
        relax: true,
        enforce_stability: true,
        fit_constant: true,
        fit_proportional: false,
    };
    let mut model = fit_rational_matrix(2, 2, &samples, opts).expect("fit succeeds");
    // Strictly proper isolator (D = 0, symmetric) must not be falsely symmetrized!
    model.constant = vec![0.0; 4];
    let check_freqs: Vec<Frequency> = samples.iter().map(|(f, _)| *f).collect();
    let report = model.enforce_scattering_passivity_with_data(&samples, &check_freqs, 1e-6);
    assert!(report.is_passive);
    let at_50m = model.at(Frequency::from_base(50e6));
    assert!(
        at_50m[1].norm() < 1e-2,
        "isolator reverse S12 leaked: {}",
        at_50m[1].norm()
    );
    assert!(
        at_50m[2].norm() > 0.75,
        "isolator forward S21 was destroyed: {}",
        at_50m[2].norm()
    );
}

#[test]
fn passivity_report_detects_high_q_inter_sample_pole_violation() {
    use electra_ac::AngularFrequency;
    use electra_ac::vector_fit::RationalMatrixModel;
    let f0 = 100.37123e6;
    let w0 = std::f64::consts::TAU * f0;
    let alpha = -w0 / 1000.0; // Q = 500
    let p = Complex64::new(alpha, w0);
    let r = Complex64::new(0.35 * alpha.abs(), 0.0);
    let model = RationalMatrixModel {
        rows: 1,
        cols: 1,
        poles: vec![
            AngularFrequency::from_base(p),
            AngularFrequency::from_base(p.conj()),
        ],
        residues: vec![vec![r], vec![r.conj()]],
        constant: vec![0.8],
        proportional: vec![0.0],
        rms_error: 0.0,
        max_error: 0.0,
    };
    // Coarse 2 MHz grid completely brackets f0 = 100.37123 MHz.
    let coarse: Vec<Frequency> = (0..=100)
        .map(|k| Frequency::from_base(k as f64 * 2e6))
        .collect();
    let rep = model.passivity_report(&coarse, 1e-6);
    assert!(
        !rep.is_passive,
        "high-Q inter-sample non-passive pole must be caught"
    );
    assert!(
        (rep.max_singular_value - 1.15).abs() < 1e-3,
        "expected peak ~1.15, got {}",
        rep.max_singular_value
    );
}
