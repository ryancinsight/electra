//! Statistical NRZ eye-diagram and BER vertical-bathtub channel analyzer.
//!
//! Computes Peak Distortion Analysis (worst-case ISI), exact discrete PDF convolution of
//! pre/post ISI cursors with Gaussian noise tails, statistical eye height at a target BER,
//! and horizontal eye width across one UI.
use crate::{
    Complex64, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency, Time,
    interconnect::Line, vector_fit::RationalModel,
};
use std::error::Error;
use std::f64::consts::{SQRT_2, TAU};
use std::fmt;

/// Specification for statistical eye-diagram and BER evaluation.
#[derive(Clone, Copy, Debug)]
pub struct EyeSpec {
    /// Signaling bit rate in Hz (`UI = 1 / bit_rate`).
    pub bit_rate: Frequency,
    /// Peak-to-peak launch voltage swing (`±0.5 * swing`).
    pub swing: ElectricPotential,
    /// Input- or output-referred RMS additive Gaussian noise voltage.
    pub rms_noise: ElectricPotential,
    /// Target bit error rate (e.g. `1e-12`).
    pub target_ber: Dimensionless,
    /// Time samples per unit interval (`>= 4`).
    pub samples_per_ui: usize,
    /// Number of pre-cursor ISI taps.
    pub pre_cursors: usize,
    /// Number of post-cursor ISI taps.
    pub post_cursors: usize,
}

/// Eye-diagram opening and vertical BER bathtub metrics.
#[derive(Clone, Debug, PartialEq)]
pub struct EyeMetrics {
    /// Peak single-bit pulse response voltage (`swing * h_0`).
    pub main_cursor: ElectricPotential,
    /// Worst-case Peak Distortion Analysis eye height (`max(0, swing * (h_0 - Σ|h_k|))`).
    pub worst_case_height: ElectricPotential,
    /// Statistical eye height opening at `target_ber`.
    pub statistical_height: ElectricPotential,
    /// Contiguous horizontal eye opening at `target_ber`.
    pub eye_width: Time,
    /// Sampled vertical bathtub curve `(threshold_voltage, ber)` across the eye opening.
    pub vertical_bathtub: Vec<(ElectricPotential, f64)>,
}

/// Error returned by the eye-diagram analyzer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EyeError {
    /// Invalid [`EyeSpec`] parameter or sampling interval.
    InvalidSpec,
    /// Empty or insufficient pulse response buffer.
    InsufficientSamples,
}

impl fmt::Display for EyeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidSpec => "invalid eye-diagram analysis specification",
            Self::InsufficientSamples => "insufficient pulse-response samples",
        })
    }
}

impl Error for EyeError {}

/// Complementary error function `erfc(x)` using Abramowitz & Stegun 7.1.26 (error `< 1.5e-7`).
fn erfc_approx(x: f64) -> f64 {
    if x < 0. {
        return 2. - erfc_approx(-x);
    }
    let t = 1. / (1. + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    (poly * (-x * x).exp()).clamp(0., 2.)
}

/// Gaussian tail probability `P(Z > z) = 0.5 * erfc(z / sqrt(2))`.
fn q_func(z: f64) -> f64 {
    0.5 * erfc_approx(z / SQRT_2)
}

fn validate_spec(spec: &EyeSpec) -> Result<(), EyeError> {
    let br = spec.bit_rate.into_base();
    let sw = spec.swing.into_base();
    let sigma = spec.rms_noise.into_base();
    let ber = spec.target_ber.into_base();
    if !(br.is_finite()
        && br > 0.
        && sw.is_finite()
        && sw > 0.
        && sigma.is_finite()
        && sigma >= 0.
        && ber.is_finite()
        && ber > 0.
        && ber < 0.5
        && spec.samples_per_ui >= 4)
    {
        return Err(EyeError::InvalidSpec);
    }
    Ok(())
}

/// Evaluate eye opening and vertical BER bathtub from a discrete NRZ UI pulse response `pulse`.
pub fn analyze_pulse_response(
    pulse: &[f64],
    dt: Time,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    let dt_s = dt.into_base();
    if !(dt_s.is_finite() && dt_s > 0.) {
        return Err(EyeError::InvalidSpec);
    }
    if pulse.len() < spec.samples_per_ui {
        return Err(EyeError::InsufficientSamples);
    }
    let spu = spec.samples_per_ui;
    let swing = spec.swing.into_base();
    let sigma = spec.rms_noise.into_base();
    let target_ber = spec.target_ber.into_base();

    let (peak_idx, &h0) = pulse
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
        .ok_or(EyeError::InsufficientSamples)?;
    let h_peak = h0.abs();
    if h_peak == 0. {
        return Ok(EyeMetrics {
            main_cursor: ElectricPotential::from_base(0.),
            worst_case_height: ElectricPotential::from_base(0.),
            statistical_height: ElectricPotential::from_base(0.),
            eye_width: Time::from_base(0.),
            vertical_bathtub: Vec::new(),
        });
    }

    let extract_taps = |center: usize| -> (f64, Vec<f64>) {
        let main = pulse[center].abs();
        let mut isi = Vec::new();
        for k in 1..=spec.pre_cursors {
            if let Some(i) = center.checked_sub(k * spu) {
                let v = pulse[i].abs();
                if v > 1e-12 * h_peak {
                    isi.push(v);
                }
            }
        }
        for k in 1..=spec.post_cursors {
            let i = center + k * spu;
            if i < pulse.len() {
                let v = pulse[i].abs();
                if v > 1e-12 * h_peak {
                    isi.push(v);
                }
            }
        }
        (main, isi)
    };

    let (main_val, isi_taps) = extract_taps(peak_idx);
    let isi_sum: f64 = isi_taps.iter().sum();
    let pda_height = (swing * (main_val - isi_sum)).max(0.);

    // Exact discrete ISI PDF via histogram convolution on a fine symmetric grid.
    let v_half = 0.5 * swing * (main_val + isi_sum) + 6. * sigma.max(1e-6 * swing);
    let n_bins = 256usize;
    let eval_stat_height = |main: f64, taps: &[f64]| -> (f64, Vec<(f64, f64)>) {
        let mut isi_pdf = vec![0.0_f64; 2 * n_bins + 1];
        let dv = v_half / (n_bins as f64);
        isi_pdf[n_bins] = 1.;
        for &tap in taps {
            let shift = ((0.5 * swing * tap) / dv).round() as usize;
            let mut next = vec![0.0_f64; 2 * n_bins + 1];
            for (i, &p) in isi_pdf.iter().enumerate() {
                if p == 0. {
                    continue;
                }
                let lo = i.saturating_sub(shift);
                let hi = (i + shift).min(2 * n_bins);
                next[lo] += 0.5 * p;
                next[hi] += 0.5 * p;
            }
            isi_pdf = next;
        }
        let mu_1 = 0.5 * swing * main;
        let ber_at = |v: f64| -> f64 {
            let mut err = 0.;
            for (i, &p) in isi_pdf.iter().enumerate() {
                if p == 0. {
                    continue;
                }
                let isi_v = (i as isize - n_bins as isize) as f64 * dv;
                let sample = mu_1 + isi_v;
                let q = if sigma > 0. {
                    q_func((sample - v) / sigma)
                } else if v >= sample {
                    1.
                } else {
                    0.
                };
                err += p * q;
            }
            err.clamp(0., 1.)
        };
        let mut bathtub = Vec::with_capacity(33);
        for s in 0..=32 {
            let v = -0.5 * swing * main + swing * main * (s as f64) / 32.;
            // Symmetric NRZ eye BER at threshold v is 0.5*(ber(v) + ber(-v)).
            bathtub.push((v, 0.5 * (ber_at(v) + ber_at(-v))));
        }
        // Bisect positive threshold v in [0, 0.5*swing*main] where ber_at(v) == target_ber.
        let mut lo = 0.;
        let mut hi = mu_1;
        let height = if ber_at(0.) >= target_ber {
            0.
        } else {
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                if ber_at(mid) <= target_ber {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            2. * lo
        };
        (height, bathtub)
    };

    let (stat_h, raw_bathtub) = eval_stat_height(main_val, &isi_taps);
    let vertical_bathtub = raw_bathtub
        .into_iter()
        .map(|(v, b)| (ElectricPotential::from_base(v), b))
        .collect();

    // Scan all sampling phases modulo one UI to find the optimal eye center and horizontal width.
    let mut open_phase = vec![false; spu];
    let mut best_stat_h = stat_h;
    for (phase, is_open) in open_phase.iter_mut().enumerate() {
        let mut idx = phase;
        let mut best_idx = phase;
        while idx < pulse.len() {
            if pulse[idx].abs() > pulse[best_idx].abs() {
                best_idx = idx;
            }
            idx += spu;
        }
        let (m, taps) = extract_taps(best_idx);
        let (h, _) = eval_stat_height(m, &taps);
        if h > 0. {
            *is_open = true;
            if h > best_stat_h {
                best_stat_h = h;
            }
        }
    }
    let mut max_run = 0usize;
    let mut cur_run = 0usize;
    // Double scan handles an open eye spanning across phase wrap boundary 0 / spu.
    for i in 0..(2 * spu) {
        if open_phase[i % spu] {
            cur_run += 1;
            max_run = max_run.max(cur_run);
        } else {
            cur_run = 0;
        }
    }
    let eye_width_s = (max_run.min(spu) as f64) * dt_s;

    Ok(EyeMetrics {
        main_cursor: ElectricPotential::from_base(swing * main_val),
        worst_case_height: ElectricPotential::from_base(pda_height),
        statistical_height: ElectricPotential::from_base(stat_h),
        eye_width: Time::from_base(eye_width_s),
        vertical_bathtub,
    })
}

/// Evaluate eye opening directly from a stable [`RationalModel`] using exact closed-form
/// step/UI-pulse response `p(t) = u(t) - u(t - UI)`.
pub fn analyze_rational_channel(
    model: &RationalModel,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    let ui = spec.bit_rate.into_base().recip();
    let spu = spec.samples_per_ui;
    let dt = ui / (spu as f64);
    let total_uis = spec.pre_cursors + spec.post_cursors + 8;
    let n = total_uis * spu;

    let step = |t: f64| -> f64 {
        if t < 0. {
            return 0.;
        }
        let mut s = model.constant;
        for (&p, &r) in model.poles.iter().zip(&model.residues) {
            if p.re.hypot(p.im) > 0. {
                let term = (r / p) * ((p * t).exp() - Complex64::new(1., 0.));
                s += term.re;
            }
        }
        s
    };

    let mut pulse = Vec::with_capacity(n);
    for i in 0..n {
        let t = (i as f64) * dt;
        pulse.push(step(t) - step(t - ui));
    }
    analyze_pulse_response(&pulse, Time::from_base(dt), spec)
}

/// Evaluate eye opening of a uniform [`Line`] terminated in `reference` via sampled inverse DFT
/// of its frequency-domain transmission `S21(f)`.
pub fn analyze_line_channel(
    line: Line,
    reference: ElectricalImpedance,
    spec: &EyeSpec,
) -> Result<EyeMetrics, EyeError> {
    validate_spec(spec)?;
    let ui = spec.bit_rate.into_base().recip();
    let spu = spec.samples_per_ui;
    let dt = ui / (spu as f64);
    let n = ((spec.pre_cursors + spec.post_cursors + 8) * spu).next_power_of_two();
    let df = 1. / ((n as f64) * dt);
    let nyq = n / 2;
    let dc_s21 = line
        .at(Frequency::from_base(1e-3 * df), reference)
        .ok_or(EyeError::InvalidSpec)?
        .transmission
        .re;

    // Sample S21(f) weighted by ideal rectangular UI pulse spectrum sinc(f*UI)*exp(-j*pi*f*UI).
    let mut spec_h = vec![Complex64::new(0., 0.); nyq + 1];
    spec_h[0] = Complex64::new(dc_s21, 0.);
    for (k, slot) in spec_h.iter_mut().enumerate().take(nyq + 1).skip(1) {
        let f = (k as f64) * df;
        let s21 = line
            .at(Frequency::from_base(f), reference)
            .ok_or(EyeError::InvalidSpec)?
            .transmission;
        let x = std::f64::consts::PI * f * ui;
        let sinc = if x == 0. { 1. } else { x.sin() / x };
        let phase = Complex64::new((-x).cos(), (-x).sin());
        *slot = s21 * sinc * phase;
    }

    let mut pulse = vec![0.; n];
    let scale = 1. / (n as f64);
    let ui_scale = ui / dt;
    for (i, out) in pulse.iter_mut().enumerate() {
        let mut sum = spec_h[0].re;
        for (k, &hk) in spec_h.iter().enumerate().take(nyq).skip(1) {
            let theta = TAU * (k as f64) * (i as f64) * scale;
            let (s, c) = theta.sin_cos();
            sum += 2. * (hk.re * c - hk.im * s);
        }
        let theta_n = std::f64::consts::PI * (i as f64);
        sum += spec_h[nyq].re * theta_n.cos();
        *out = sum * scale * ui_scale;
    }
    analyze_pulse_response(&pulse, Time::from_base(dt), spec)
}
