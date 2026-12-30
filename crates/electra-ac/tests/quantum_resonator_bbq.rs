//! Analytical verification of Track 2 hanger resonators and Black-Box Quantization (BBQ).
use aequitas::systems::si::constants::{ELEMENTARY_CHARGE, PLANCK_CONSTANT};
use aequitas::systems::si::quantities::{
    Angle, Capacitance, ElectricalImpedance, Frequency, Inductance,
};
use electra_ac::Complex64;
use electra_ac::quantum::{
    HangerResonator, extract_bbq_from_admittance, extract_bbq_from_rational, fit_hanger_s21,
};
use electra_ac::vector_fit::{RationalModel, VectorFitOptions};
use std::f64::consts::TAU;

#[test]
fn hanger_resonator_diameter_corrected_fit_recovers_asymmetric_parameters() {
    let fr_true = 6.25e9;
    let qi_true = 250_000.0;
    let qc_true = 40_000.0;
    let phi_true = 0.22; // asymmetric feedline mismatch
    let res = HangerResonator::new(
        Frequency::from_base(fr_true),
        qi_true,
        qc_true,
        Angle::from_base(phi_true),
    )
    .unwrap();

    // Sample S_21 across +/- 4 linewidths around f_r.
    let bw = res.linewidth().into_base();
    let samples: Vec<(Frequency, Complex64)> = (-30..=30)
        .map(|k| {
            let f = Frequency::from_base(fr_true + (k as f64 / 30.0) * 4.0 * bw);
            (f, res.s21(f))
        })
        .collect();

    let fit = fit_hanger_s21(&samples).unwrap();
    assert!((fit.resonant_frequency.into_base() - fr_true).abs() / fr_true < 1e-11);
    assert!((fit.loaded_q - res.loaded_q()).abs() / res.loaded_q() < 1e-9);
    assert!((fit.internal_q - qi_true).abs() / qi_true < 1e-8);
    assert!((fit.coupling_q_mag - qc_true).abs() / qc_true < 1e-8);
    assert!((fit.mismatch_phase.into_base() - phi_true).abs() < 1e-9);
    assert!(fit.rms_residual < 1e-12);

    // Quarter-wave vs half-wave coupling Q scaling.
    let q4 = HangerResonator::quarter_wave_coupled(
        Frequency::from_base(6e9),
        1e6,
        Capacitance::from_base(5e-15),
        ElectricalImpedance::from_base(50.0),
        ElectricalImpedance::from_base(50.0),
    )
    .unwrap();
    let q2 = HangerResonator::half_wave_coupled(
        Frequency::from_base(6e9),
        1e6,
        Capacitance::from_base(5e-15),
        ElectricalImpedance::from_base(50.0),
        ElectricalImpedance::from_base(50.0),
    )
    .unwrap();
    assert!((q2.coupling_q_mag - 2.0 * q4.coupling_q_mag).abs() / q4.coupling_q_mag < 1e-12);
}

#[test]
fn bbq_single_transmon_matches_exact_ec_anharmonicity_and_purcell_t1() {
    // Single transmon: parallel C_q = 80 fF, R_loss = 20 MOhm, L_J = 10 nH.
    // Linear environment admittance seen by the junction is Y_env(s) = 1/R_loss + s * C_q.
    let cq = 80e-15;
    let r_loss = 20e6;
    let lj = 10e-9;
    let y_env = RationalModel {
        poles: vec![],
        residues: vec![],
        constant: 1.0 / r_loss,
        proportional: cq,
        rms_error: 0.0,
        max_error: 0.0,
    };

    let bbq = extract_bbq_from_rational(
        &y_env,
        Inductance::from_base(lj),
        Frequency::from_base(1e9),
        Frequency::from_base(12e9),
        2000,
    )
    .unwrap();
    assert_eq!(bbq.modes.len(), 1);
    let m = bbq.modes[0];

    let f_exact = 1.0 / (TAU * (lj * cq).sqrt());
    assert!((m.frequency.into_base() - f_exact).abs() / f_exact < 1e-12);
    assert!((m.effective_capacitance.into_base() - cq).abs() / cq < 1e-12);
    assert!((m.participation_ratio.into_base() - 1.0).abs() < 1e-12);

    // Exact transmon anharmonicity: alpha / (2 pi) = -E_C / h = -e^2 / (2 C_q h)!
    let q_e = *ELEMENTARY_CHARGE.as_base();
    let h = *PLANCK_CONSTANT.as_base();
    let alpha_exact_hz = -(q_e * q_e) / (2.0 * cq * h);
    assert!(
        (m.self_kerr.into_base() - alpha_exact_hz).abs() / alpha_exact_hz.abs() < 1e-12,
        "self_kerr={} ref={}",
        m.self_kerr.into_base(),
        alpha_exact_hz
    );

    // Exact Purcell T_1 = R_loss * C_q!
    let t1_exact = r_loss * cq;
    assert!((m.purcell_t1.into_base() - t1_exact).abs() / t1_exact < 1e-12);
}

#[test]
fn bbq_two_mode_qubit_resonator_via_vector_fit_satisfies_epr_and_kerr_relations() {
    // Transmon (L_J = 10 nH, C_q = 80 fF -> ~5.63 GHz) capacitively coupled via C_g = 6 fF
    // to a readout resonator (L_r = 2.0 nH, C_r = 250 fF -> ~7.12 GHz, R_r = 500 kOhm, Q_r ~ 5600).
    let lj = 10e-9;
    let cq = 80e-15;
    let cg = 6e-15;
    let lr = 2.0e-9;
    let cr = 250e-15;
    let rr = 500e3;

    // Exact environment admittance seen across L_J:
    // Y_env(s) = s C_q + (s C_g * Y_res(s)) / (s C_g + Y_res(s))
    // where Y_res(s) = 1/R_r + s C_r + 1/(s L_r).
    let y_env_fn = |f_hz: f64| -> Complex64 {
        let s = Complex64::new(0.0, TAU * f_hz);
        let y_res = Complex64::new(1.0 / rr, 0.0) + s * cr + Complex64::new(1.0, 0.0) / (s * lr);
        let y_g = s * cg;
        s * cq + (y_g * y_res) / (y_g + y_res)
    };

    let n_pts = 160;
    let freqs: Vec<Frequency> = (0..n_pts)
        .map(|i| Frequency::from_base(3.0e9 + (7.0e9 * i as f64) / (n_pts - 1) as f64))
        .collect();
    let samples: Vec<Complex64> = freqs.iter().map(|f| y_env_fn(f.into_base())).collect();

    let opts = VectorFitOptions {
        order: 2,
        iterations: 12,
        relax: true,
        enforce_stability: true,
        fit_constant: true,
        fit_proportional: true,
    };
    let bbq = extract_bbq_from_admittance(&freqs, &samples, Inductance::from_base(lj), opts, 4000)
        .unwrap();

    assert_eq!(
        bbq.modes.len(),
        2,
        "expected 2 hybridized modes (qubit + readout)"
    );
    let q_mode = bbq.modes[0];
    let r_mode = bbq.modes[1];

    // Qubit-like mode holds majority of junction participation; readout-like mode holds small EPR.
    assert!(q_mode.participation_ratio.into_base() > 0.90);
    assert!(
        r_mode.participation_ratio.into_base() > 1e-4
            && r_mode.participation_ratio.into_base() < 0.1
    );
    // EPR sum rule: p_q + p_r == 1.0!
    assert!(
        (bbq.total_participation().into_base() - 1.0).abs() < 1e-3,
        "EPR sum={}",
        bbq.total_participation().into_base()
    );

    // Nigg et al. (2012) cross-Kerr identity: chi_01 = -2 * sqrt(|chi_00| * |chi_11|) exact!
    let chi_00 = bbq.kerr_hz(0, 0);
    let chi_11 = bbq.kerr_hz(1, 1);
    let chi_01 = bbq.kerr_hz(0, 1);
    let chi_ref = -2.0 * (chi_00.abs() * chi_11.abs()).sqrt();
    assert!((chi_01 - chi_ref).abs() / chi_ref.abs() < 1e-12);

    // Purcell T_1 of the qubit must be finite and much longer than the readout resonator decay time.
    assert!(q_mode.purcell_t1.into_base().is_finite());
    assert!(q_mode.purcell_t1.into_base() > 5.0 * r_mode.purcell_t1.into_base());
}

#[test]
fn bbq_finds_weakly_coupled_high_q_resonator_mode_with_coarse_scan() {
    // Realistic cQED: transmon L_J = 10 nH, C_q = 80 fF (~5.63 GHz) weakly coupled via C_g = 2 fF
    // to a high-Q (Q = 50,000) readout resonator at 7.12 GHz.
    // Exact Y_env(s) has a sharp pole pair at 7.12 GHz whose zero-crossing window is < 3 MHz wide!
    // Even with coarse scan_points = 128 across 1-12 GHz (~90 MHz spacing), pole-guided scanning must find BOTH modes.
    let lj: f64 = 10e-9;
    let cq: f64 = 80e-15;
    let cg: f64 = 2e-15;
    let lr: f64 = 2.0e-9;
    let cr: f64 = 250e-15;
    let rr: f64 = 4.5e6; // Q_r ~ 50,000

    let w_r = 1.0 / (lr * (cr + cg)).sqrt();
    let alpha_r = 1.0 / (2.0 * rr * (cr + cg));
    // Exact rational expansion of s C_q + (s C_g * Y_res)/(s C_g + Y_res):
    // Y_env(s) = s * (C_q + C_g*C_r/(C_g+C_r)) + constant_term + residues / (s - p) + conj
    // Fit accurately on a dense grid around the resonator + broadband, then extract with coarse scan_points = 128.
    let y_env_fn = |f_hz: f64| -> Complex64 {
        let s = Complex64::new(0.0, TAU * f_hz);
        let y_res = Complex64::new(1.0 / rr, 0.0) + s * cr + Complex64::new(1.0, 0.0) / (s * lr);
        let y_g = s * cg;
        s * cq + (y_g * y_res) / (y_g + y_res)
    };
    let f_r = w_r / TAU;
    let mut freqs = Vec::new();
    for i in 0..60 {
        freqs.push(Frequency::from_base(3.0e9 + (7.0e9 * i as f64) / 59.0));
    }
    for i in -20..=20 {
        freqs.push(Frequency::from_base(f_r * (1.0 + 2e-4 * i as f64)));
    }
    freqs.sort_by(|a, b| a.into_base().total_cmp(&b.into_base()));
    freqs.dedup_by(|a, b| (a.into_base() - b.into_base()).abs() < 1.0);
    let samples: Vec<Complex64> = freqs.iter().map(|f| y_env_fn(f.into_base())).collect();

    let opts = VectorFitOptions {
        order: 2,
        iterations: 15,
        relax: true,
        enforce_stability: true,
        fit_constant: true,
        fit_proportional: true,
    };
    let _ = alpha_r;
    let bbq = extract_bbq_from_admittance(&freqs, &samples, Inductance::from_base(lj), opts, 128)
        .unwrap();
    assert_eq!(
        bbq.modes.len(),
        2,
        "coarse scan_points=128 missed narrow high-Q readout mode! found {} mode(s)",
        bbq.modes.len()
    );
}

#[test]
fn hanger_resonator_uncalibrated_vna_fit_recovers_delay_gain_phase_and_asymmetric_q() {
    use aequitas::systems::si::quantities::Time;
    use electra_ac::quantum::fit_hanger_s21_with_background;

    let fr_true = 6.25e9;
    let qi_true = 180_000.0;
    let qc_true = 35_000.0; // overcoupled (Q_i > Q_c => full 2*pi phase wrap across resonance!)
    let phi_true = -0.28; // nonzero impedance mismatch asymmetry
    let gain_true = 0.42; // -7.5 dB feedline insertion loss (a != 1)
    let alpha_true = 1.15; // nonzero background phase offset
    let tau_true = 47.3e-9; // 47.3 ns VNA cable electrical delay (wraps > 180 deg across sweep!)

    let res = HangerResonator {
        resonant_frequency: Frequency::from_base(fr_true),
        internal_q: qi_true,
        coupling_q_mag: qc_true,
        mismatch_phase: Angle::from_base(phi_true),
        feedline_gain: gain_true,
        feedline_phase: Angle::from_base(alpha_true),
        electrical_delay: Time::from_base(tau_true),
    };
    res.validate().unwrap();

    // Sample across +/- 5 linewidths (around +/- 1 MHz) on an uncalibrated VNA sweep.
    let bw = res.linewidth().into_base();
    let samples: Vec<(Frequency, Complex64)> = (-40..=40)
        .map(|k| {
            let f = Frequency::from_base(fr_true + (k as f64 / 40.0) * 5.0 * bw);
            (f, res.s21(f))
        })
        .collect();

    let fit = fit_hanger_s21_with_background(&samples).unwrap();
    assert!(
        (fit.resonant_frequency.into_base() - fr_true).abs() / fr_true < 1e-10,
        "f_r mismatch: fit={} true={fr_true}",
        fit.resonant_frequency.into_base()
    );
    assert!(
        (fit.loaded_q - res.loaded_q()).abs() / res.loaded_q() < 1e-7,
        "Q_l mismatch: fit={} true={}",
        fit.loaded_q,
        res.loaded_q()
    );
    assert!(
        (fit.internal_q - qi_true).abs() / qi_true < 1e-6,
        "Q_i mismatch: fit={} true={qi_true}",
        fit.internal_q
    );
    assert!(
        (fit.coupling_q_mag - qc_true).abs() / qc_true < 1e-6,
        "|Q_c| mismatch: fit={} true={qc_true}",
        fit.coupling_q_mag
    );
    assert!(
        (fit.mismatch_phase.into_base() - phi_true).abs() < 1e-6,
        "phi mismatch: fit={} true={phi_true}",
        fit.mismatch_phase.into_base()
    );
    assert!(
        (fit.feedline_gain - gain_true).abs() / gain_true < 1e-7,
        "gain a mismatch: fit={} true={gain_true}",
        fit.feedline_gain
    );
    assert!(
        (fit.electrical_delay.into_base() - tau_true).abs() / tau_true < 1e-7,
        "delay tau mismatch: fit={} true={tau_true}",
        fit.electrical_delay.into_base()
    );
    // Check background phase alpha (modulo 2*pi):
    let d_alpha = (fit.feedline_phase.into_base() - alpha_true + std::f64::consts::PI)
        .rem_euclid(TAU)
        - std::f64::consts::PI;
    assert!(
        d_alpha.abs() < 1e-3,
        "background phase alpha mismatch: fit={} true={alpha_true} diff={d_alpha}",
        fit.feedline_phase.into_base()
    );
    assert!(
        fit.rms_residual < 1e-10,
        "expected tiny RMS residual, got {}",
        fit.rms_residual
    );
}

#[test]
fn hanger_resonator_uncalibrated_vna_fit_handles_high_q_cryo_attenuation_narrow_span_and_noise() {
    use aequitas::systems::si::quantities::Time;
    use electra_ac::quantum::fit_hanger_s21_with_background;

    // 1. High-Q superconducting resonators with -60 dB and -80 dB cryogenic feedline attenuation:
    for &(qi, qc, gain_db) in &[
        (2_000_000.0, 1_000_000.0, -60.0_f64),
        (10_000_000.0, 5_000_000.0, -80.0_f64),
    ] {
        let gain = 10.0_f64.powf(gain_db / 20.0);
        let fr_true = 6.0e9;
        let res = HangerResonator {
            resonant_frequency: Frequency::from_base(fr_true),
            internal_q: qi,
            coupling_q_mag: qc,
            mismatch_phase: Angle::from_base(0.15),
            feedline_gain: gain,
            feedline_phase: Angle::from_base(-0.9),
            electrical_delay: Time::from_base(60e-9),
        };
        let bw = res.linewidth().into_base();
        let samples: Vec<(Frequency, Complex64)> = (-40..=40)
            .map(|k| {
                let f = Frequency::from_base(fr_true + (k as f64 / 40.0) * 5.0 * bw);
                (f, res.s21(f))
            })
            .collect();
        let fit = fit_hanger_s21_with_background(&samples)
            .expect("high-Q cryo-attenuated VNA fit must succeed");
        assert!(
            (fit.internal_q - qi).abs() / qi < 1e-6,
            "Q_i mismatch at {gain_db} dB: fit={} true={qi}",
            fit.internal_q
        );
        assert!(
            (fit.coupling_q_mag - qc).abs() / qc < 1e-6,
            "|Q_c| mismatch at {gain_db} dB: fit={} true={qc}",
            fit.coupling_q_mag
        );
    }

    // 2. Narrow span (+/- 1.5 linewidths) with nonzero delay and overcoupled resonator:
    {
        let fr_true = 6.25e9;
        let qi_true = 180_000.0;
        let qc_true = 35_000.0;
        let tau_true = 47.3e-9;
        let res = HangerResonator {
            resonant_frequency: Frequency::from_base(fr_true),
            internal_q: qi_true,
            coupling_q_mag: qc_true,
            mismatch_phase: Angle::from_base(-0.25),
            feedline_gain: 0.42,
            feedline_phase: Angle::from_base(1.15),
            electrical_delay: Time::from_base(tau_true),
        };
        let bw = res.linewidth().into_base();
        let samples: Vec<(Frequency, Complex64)> = (-30..=30)
            .map(|k| {
                let f = Frequency::from_base(fr_true + (k as f64 / 30.0) * 1.5 * bw);
                (f, res.s21(f))
            })
            .collect();
        let fit = fit_hanger_s21_with_background(&samples).expect("narrow span fit failed");
        assert!(
            (fit.internal_q - qi_true).abs() / qi_true < 1e-6,
            "narrow span Q_i mismatch: fit={} true={qi_true}",
            fit.internal_q
        );
    }

    // 3. Noisy VNA sweeps (SNR = 20 dB) across undercoupled, critical, and overcoupled regimes
    //    plus negative cable delay and background phase near the +/- pi branch cut:
    let mut seed: u64 = 0x1234_5678_9abc_def0;
    let mut next_u = || -> f64 {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    };
    let mut next_gauss = || -> (f64, f64) {
        let u1 = next_u().max(1e-12);
        let u2 = next_u();
        let r = (-2.0 * u1.ln()).sqrt();
        (r * (TAU * u2).cos(), r * (TAU * u2).sin())
    };
    for &(label, qi_true, qc_true, tau_true, snr_db) in &[
        ("undercoupled_20dB", 50_000.0, 150_000.0, 35.0e-9, 20.0_f64),
        ("critical_20dB", 80_000.0, 80_000.0, -18.5e-9, 20.0_f64),
        ("overcoupled_20dB", 200_000.0, 40_000.0, 35.0e-9, 20.0_f64),
    ] {
        let fr_true = 5.5e9;
        let gain_true = 0.25;
        let res = HangerResonator {
            resonant_frequency: Frequency::from_base(fr_true),
            internal_q: qi_true,
            coupling_q_mag: qc_true,
            mismatch_phase: Angle::from_base(0.2),
            feedline_gain: gain_true,
            feedline_phase: Angle::from_base(2.9),
            electrical_delay: Time::from_base(tau_true),
        };
        let bw = res.linewidth().into_base();
        let sigma = gain_true * 10.0_f64.powf(-snr_db / 20.0) / std::f64::consts::SQRT_2;
        let samples: Vec<(Frequency, Complex64)> = (-100..=100)
            .map(|k| {
                let f = Frequency::from_base(fr_true + (k as f64 / 100.0) * 5.0 * bw);
                let (nr, ni) = next_gauss();
                (f, res.s21(f) + Complex64::new(sigma * nr, sigma * ni))
            })
            .collect();
        let fit = fit_hanger_s21_with_background(&samples).expect("noisy VNA fit failed");
        let qi_err = (fit.internal_q - qi_true).abs() / qi_true;
        let qc_err = (fit.coupling_q_mag - qc_true).abs() / qc_true;
        assert!(qi_err < 0.12, "{label}: Q_i err {qi_err}");
        assert!(qc_err < 0.12, "{label}: Q_c err {qc_err}");
    }
}
