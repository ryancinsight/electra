//! Round-8 bug hunt regression tests for `electra-ac` (`R8-1`, `R8-5`, `R8-6`, `R8-8`, `R8-16`).

use electra_ac::quantum::{
    HangerResonator, ResonatorError, extract_bbq_from_admittance, fit_hanger_s21,
};
use electra_ac::touchstone::TouchstoneNP;
use electra_ac::vector_fit::{RationalMatrixModel, VectorFitOptions, fit_rational_matrix};
use electra_ac::{
    Angle, AngularFrequency, Capacitance, Complex64, ElectricalImpedance, Frequency, Inductance,
};

/// R8-1 (#378): `matrix_max_singular_value` / `passivity` must not overflow huge active
/// matrices into `NaN -> 0.0` (false passive), must not break early on small matrices, and must
/// not underflow sub-`1e-162` matrices to `0.0`.
#[test]
fn r8_1_touchstone_max_singular_value_scales_across_extremes() {
    let z0 = ElectricalImpedance::from_base(50.0);
    let make_2x2 = |mat: [Complex64; 4]| TouchstoneNP {
        ports: 2,
        references: vec![z0; 2],
        points: vec![(Frequency::from_base(1e9), mat.to_vec())],
    };

    // Huge active matrix (|S| = 1e160): previously overflowed S^H S -> NaN -> .max(0.0) = 0.0 (passive!).
    let huge = make_2x2([
        Complex64::new(1e160, 0.0),
        Complex64::new(0.0, 0.0),
        Complex64::new(0.0, 0.0),
        Complex64::new(1e160, 0.0),
    ]);
    assert!(
        !huge.is_passive(1e-9),
        "huge active S-matrix must NEVER be reported passive"
    );
    let huge_model = RationalMatrixModel {
        rows: 2,
        cols: 2,
        poles: Vec::new(),
        residues: Vec::new(),
        constant: vec![1e160, 0.0, 0.0, 1e160],
        proportional: vec![0.0; 4],
        rms_error: 0.0,
        max_error: 0.0,
    };
    let rep_huge = huge_model.passivity_report(&[Frequency::from_base(1e9)], 1e-9);
    assert!(!rep_huge.is_passive);
    assert!(
        (rep_huge.max_singular_value - 1e160).abs() <= 1e148,
        "expected sigma_max ~ 1e160, got {}",
        rep_huge.max_singular_value
    );

    // Small matrix (|S| = 1e-10, rank-1 all-ones): true sigma_max = 2e-10, NOT sqrt(2)*1e-10.
    let small_model = RationalMatrixModel {
        rows: 2,
        cols: 2,
        poles: Vec::new(),
        residues: Vec::new(),
        constant: vec![1e-10; 4],
        proportional: vec![0.0; 4],
        rms_error: 0.0,
        max_error: 0.0,
    };
    let rep_small = small_model.passivity_report(&[Frequency::from_base(1e9)], 1e-9);
    assert!(rep_small.is_passive);
    assert!(
        (rep_small.max_singular_value - 2e-10).abs() <= 1e-22,
        "expected sigma_max = 2e-10, got {}",
        rep_small.max_singular_value
    );

    // Tiny matrix (|S| = 1e-200): previously underflowed S^H S to 0.0.
    let tiny_model = RationalMatrixModel {
        rows: 2,
        cols: 2,
        poles: Vec::new(),
        residues: Vec::new(),
        constant: vec![1e-200, 0.0, 0.0, 1e-200],
        proportional: vec![0.0; 4],
        rms_error: 0.0,
        max_error: 0.0,
    };
    let rep_tiny = tiny_model.passivity_report(&[Frequency::from_base(1e9)], 1e-9);
    assert!(rep_tiny.is_passive);
    assert!(
        (rep_tiny.max_singular_value - 1e-200).abs() <= 1e-212,
        "expected sigma_max = 1e-200, got {}",
        rep_tiny.max_singular_value
    );
}

/// R8-5 (#378): `enforce_scattering_passivity_with_data` must keep `self.poles` aligned with
/// `group_poles` order (even when input conjugate poles are in `(-beta, +beta)` order) and must
/// refresh `rms_error`/`max_error` on early fallback paths.
#[test]
fn r8_5_passivity_with_data_updates_poles_and_refreshes_fallback_errors() {
    let w0 = 2.0 * std::f64::consts::PI * 1e9;
    // Deliberately put conjugate pair in (-beta, +beta) order so group_poles reorders them.
    let p_neg = Complex64::new(-0.15 * w0, -w0);
    let p_pos = Complex64::new(-0.15 * w0, w0);
    let r_neg = Complex64::new(0.05 * w0, 0.12 * w0);
    let r_pos = Complex64::new(0.05 * w0, -0.12 * w0);

    let mut model = RationalMatrixModel {
        rows: 1,
        cols: 1,
        poles: vec![
            AngularFrequency::from_base(p_neg),
            AngularFrequency::from_base(p_pos),
        ],
        residues: vec![vec![r_neg], vec![r_pos]],
        constant: vec![0.4],
        proportional: vec![0.0],
        rms_error: 0.0,
        max_error: 0.0,
    };

    let freqs: Vec<Frequency> = (1..=40)
        .map(|k| Frequency::from_base(0.2e9 + k as f64 * 0.05e9))
        .collect();
    let data: Vec<(Frequency, Vec<Complex64>)> = freqs
        .iter()
        .map(|&f| {
            let z = model.at(f)[0];
            let m = z.norm();
            let capped = if m > 0.95 { z * (0.95 / m) } else { z };
            (f, vec![capped])
        })
        .collect();
    assert!(
        !model.passivity_report(&freqs, 1e-6).is_passive,
        "initial model should violate passivity near resonance"
    );

    let rep = model.enforce_scattering_passivity_with_data(&data, &freqs, 1e-6);
    assert!(rep.is_passive, "model must be passive after enforcement");
    assert!(
        model.rms_error < 0.2,
        "swapped conjugate residues would cause huge RMS error; got {}",
        model.rms_error
    );

    // Verify early fallback (DC-only data) refreshes rms_error and max_error.
    let mut fallback_model = RationalMatrixModel {
        rows: 1,
        cols: 1,
        poles: vec![AngularFrequency::from_base(Complex64::new(-1e9, 0.0))],
        residues: vec![vec![Complex64::new(0.5e9, 0.0)]],
        constant: vec![1.2],
        proportional: vec![0.0],
        rms_error: 999.0,
        max_error: 999.0,
    };
    let dc_data = vec![(Frequency::from_base(0.0), vec![Complex64::new(0.9, 0.0)])];
    let fb_rep = fallback_model.enforce_scattering_passivity_with_data(&dc_data, &freqs, 1e-6);
    assert!(fb_rep.is_passive);
    let expected_err =
        (fallback_model.at(Frequency::from_base(0.0))[0] - Complex64::new(0.9, 0.0)).norm();
    assert!(
        (fallback_model.rms_error - expected_err).abs() < 1e-12
            && (fallback_model.max_error - expected_err).abs() < 1e-12,
        "fallback path must refresh rms_error/max_error: got rms={}, max={}, expected={}",
        fallback_model.rms_error,
        fallback_model.max_error,
        expected_err
    );
}

/// R8-6 (#378): small-magnitude (`<= 5e-13`) non-reciprocal matrices must NOT be falsely
/// symmetrized by `fit_rational_matrix` or `enforce_scattering_passivity_with_data`.
#[test]
fn r8_6_small_non_reciprocal_matrix_is_not_symmetrized() {
    let freqs: Vec<Frequency> = (1..=20)
        .map(|k| Frequency::from_base(k as f64 * 1e8))
        .collect();
    let p = Complex64::new(-2.0 * std::f64::consts::PI * 5e8, 0.0);
    let amp = 1e-13;
    let samples: Vec<(Frequency, Vec<Complex64>)> = freqs
        .iter()
        .map(|&f| {
            let s = Complex64::new(0.0, 2.0 * std::f64::consts::PI * f.into_base());
            let h = Complex64::new(amp * (-p.re), 0.0) / (s - p);
            (
                f,
                vec![
                    Complex64::new(0.0, 0.0),
                    h,
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
            )
        })
        .collect();
    let opts = VectorFitOptions {
        order: 2,
        iterations: 6,
        fit_constant: true,
        fit_proportional: false,
        enforce_stability: true,
        relax: true,
    };
    let model = fit_rational_matrix(2, 2, &samples, opts).unwrap();
    let est = model.at(freqs[0]);
    assert!(
        est[1].norm() > 0.5 * amp,
        "S12 should stay ~{amp}, got {:?}",
        est[1]
    );
    assert!(
        est[2].norm() < 0.05 * amp,
        "S21 must NOT be symmetrized to S12! got S12={:?}, S21={:?}",
        est[1],
        est[2]
    );
}

/// R8-8 (#378): `extract_bbq_from_admittance` must accept sweeps that include DC (`0 Hz`).
#[test]
fn r8_8_bbq_from_admittance_accepts_dc_sample() {
    let l_j = Inductance::from_base(10e-9);
    let c_env = 100e-15;
    let r_env = 5000.0;
    let l_env = 10e-9;
    let mut freqs = vec![Frequency::from_base(0.0)];
    for k in 0..40 {
        freqs.push(Frequency::from_base(2e9 + k as f64 * 0.15e9));
    }
    let y_samples: Vec<Complex64> = freqs
        .iter()
        .map(|&f| {
            let s = Complex64::new(0.0, 2.0 * std::f64::consts::PI * f.into_base());
            let y_rc = Complex64::new(1.0 / r_env, 0.0) + s * c_env;
            let z_lr = Complex64::new(1.0, 0.0) + s * l_env;
            y_rc + Complex64::new(1.0, 0.0) / z_lr
        })
        .collect();
    let opts = VectorFitOptions {
        order: 4,
        iterations: 8,
        fit_constant: true,
        fit_proportional: true,
        enforce_stability: true,
        relax: true,
    };
    let bbq = extract_bbq_from_admittance(&freqs, &y_samples, l_j, opts, 500);
    assert!(
        bbq.is_ok(),
        "extract_bbq_from_admittance should ignore 0 Hz for f_min instead of failing: {:?}",
        bbq.err()
    );
}

/// R8-16 (#378): `fit_hanger_s21` must succeed on noiseless high-Q and deeply undercoupled
/// superconducting resonators, and `half_wave_coupled` must reject `coupling_q_mag` overflow.
#[test]
fn r8_16_hanger_resonator_high_q_undercoupled_fit_and_half_wave_overflow() {
    let fr = 6.0e9;
    let qi = 2.0e6;
    let qc = 2.0e8;
    let phi = 0.15;
    let res =
        HangerResonator::new(Frequency::from_base(fr), qi, qc, Angle::from_base(phi)).unwrap();
    let fwhm = res.linewidth().into_base();
    let samples: Vec<(Frequency, Complex64)> = (-20..=20)
        .map(|k| {
            let f = Frequency::from_base(fr + k as f64 * 0.25 * fwhm);
            (f, res.s21(f))
        })
        .collect();

    let fit = fit_hanger_s21(&samples).expect("high-Q undercoupled fit must succeed");
    assert!(
        (fit.resonant_frequency.into_base() - fr).abs() < 1e-3 * fwhm,
        "f_r mismatch: got {}, expected {fr}",
        fit.resonant_frequency.into_base()
    );
    assert!(
        (fit.internal_q - qi).abs() / qi < 1e-6,
        "Q_i mismatch: got {}, expected {qi}",
        fit.internal_q
    );
    assert!(
        (fit.coupling_q_mag - qc).abs() / qc < 1e-6,
        "|Q_c| mismatch: got {}, expected {qc}",
        fit.coupling_q_mag
    );
    assert!(
        (fit.mismatch_phase.into_base() - phi).abs() < 1e-6,
        "phi mismatch: got {}, expected {phi}",
        fit.mismatch_phase.into_base()
    );

    let f_ov = Frequency::from_base(1.0);
    let zr = ElectricalImpedance::from_base(1.0);
    let zf = ElectricalImpedance::from_base(1.0);
    let cc = Capacitance::from_base(1.9e-155);
    assert!(
        HangerResonator::quarter_wave_coupled(f_ov, 1e6, cc, zr, zf).is_ok(),
        "quarter-wave should be finite just below f64::MAX"
    );
    let hw = HangerResonator::half_wave_coupled(f_ov, 1e6, cc, zr, zf);
    assert_eq!(
        hw.unwrap_err(),
        ResonatorError::InvalidParameter,
        "half_wave_coupled must reject overflowed coupling_q_mag"
    );
}

/// R8-5 hardening: `enforce_scattering_passivity_with_data` must fall back cleanly instead of
/// panicking on mismatched `data` matrix dimensions or poisoning the model on non-finite data.
#[test]
fn r8_5_passivity_with_data_falls_back_on_mismatched_or_non_finite_data() {
    let base_model = || RationalMatrixModel {
        rows: 2,
        cols: 2,
        poles: vec![AngularFrequency::from_base(Complex64::new(-1.0e9, 0.0))],
        residues: vec![vec![
            Complex64::new(0.5e9, 0.0),
            Complex64::new(0.2e9, 0.0),
            Complex64::new(0.2e9, 0.0),
            Complex64::new(0.5e9, 0.0),
        ]],
        constant: vec![1.2, 0.0, 0.0, 1.2],
        proportional: vec![0.0; 4],
        rms_error: 0.0,
        max_error: 0.0,
    };
    let check_freqs: Vec<Frequency> = [1e6, 1e8, 1e9, 1e10]
        .into_iter()
        .map(Frequency::from_base)
        .collect();

    // (a) Mismatched matrix length in `data` (1 element for a 2x2 model) must not panic.
    let mut m_bad_len = base_model();
    let bad_len_data = vec![(Frequency::from_base(1e9), vec![Complex64::new(0.5, 0.0)])];
    let rep_len =
        m_bad_len.enforce_scattering_passivity_with_data(&bad_len_data, &check_freqs, 1e-6);
    assert!(
        rep_len.is_passive,
        "mismatched data must fall back to passive model"
    );

    // (b) Non-finite matrix entry or negative frequency in `data` must not poison the model.
    let mut m_nan = base_model();
    let nan_data = vec![(
        Frequency::from_base(1e9),
        vec![
            Complex64::new(f64::NAN, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.5, 0.0),
        ],
    )];
    let rep_nan = m_nan.enforce_scattering_passivity_with_data(&nan_data, &check_freqs, 1e-6);
    assert!(
        rep_nan.is_passive && rep_nan.max_singular_value.is_finite(),
        "non-finite data must fall back cleanly without NaN poisoning: {rep_nan:?}"
    );
    assert!(
        m_nan.constant.iter().all(|v| v.is_finite())
            && m_nan
                .residues
                .iter()
                .all(|rm| rm.iter().all(|z| z.re.is_finite() && z.im.is_finite())),
        "model coefficients must stay finite after non-finite data fallback"
    );
}
