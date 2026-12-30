//! Hanger / notch superconducting microwave resonator scattering model and
//! diameter-corrected parameter extraction (Khalil et al. 2012; Probst et al. 2015).
//!
//! Transmission through a side-coupled (hanger / notch) resonator on a feedline:
//! ```text
//! S_21(f) = a * exp(j (alpha - 2 pi f tau)) * [ 1 - (Q_l / |Q_c|) exp(j phi) / (1 + 2 j Q_l (f/f_r - 1)) ]
//! ```
//! where the loaded quality factor satisfies the diameter-corrected relation
//! `1 / Q_l = 1 / Q_i + Re(exp(j phi) / |Q_c|) = 1 / Q_i + cos(phi) / |Q_c|`.
//!
//! References:
//! - M. S. Khalil et al., *J. Appl. Phys.* 111:054510 (2012).
//! - S. Probst et al., *Rev. Sci. Instrum.* 86:024706 (2015).
use crate::{Angle, Capacitance, Complex64, Dimensionless, ElectricalImpedance, Frequency, Time};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

/// Invalid resonator parameters or failed S21 fit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResonatorError {
    /// Resonant frequency, quality factors, or coupling parameters are invalid.
    InvalidParameter,
    /// Not enough valid frequency samples to extract resonator parameters.
    InsufficientData,
    /// Circle/Lorentzian fit failed to converge to a physical resonance.
    FitFailed,
}

impl fmt::Display for ResonatorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidParameter => "resonator parameters must be finite and physically valid",
            Self::InsufficientData => {
                "at least 5 frequency samples are required for resonator fitting"
            }
            Self::FitFailed => "hanger resonator parameter extraction failed to converge",
        })
    }
}

impl Error for ResonatorError {}

/// Hanger (notch) resonator parameters including feedline impedance-mismatch asymmetry `phi`.
#[derive(Clone, Copy, Debug)]
pub struct HangerResonator {
    /// Resonant frequency `f_r`.
    pub resonant_frequency: Frequency,
    /// Internal (unloaded) quality factor `Q_i > 0`.
    pub internal_q: f64,
    /// Magnitude of complex coupling quality factor `|Q_c| > 0`.
    pub coupling_q_mag: f64,
    /// Impedance-mismatch asymmetry phase `phi` (`|phi| < pi/2`).
    pub mismatch_phase: Angle,
    /// Feedline insertion amplitude scale `a > 0` (`1.0` for lossless calibrated line).
    pub feedline_gain: f64,
    /// Feedline constant phase offset `alpha`.
    pub feedline_phase: Angle,
    /// Feedline cable electrical delay `tau`.
    pub electrical_delay: Time,
}

impl HangerResonator {
    /// Construct a calibrated lossless-feedline hanger resonator (`gain = 1, alpha = 0, tau = 0`).
    pub fn new(
        resonant_frequency: Frequency,
        internal_q: f64,
        coupling_q_mag: f64,
        mismatch_phase: Angle,
    ) -> Result<Self, ResonatorError> {
        let res = Self {
            resonant_frequency,
            internal_q,
            coupling_q_mag,
            mismatch_phase,
            feedline_gain: 1.0,
            feedline_phase: Angle::default(),
            electrical_delay: Time::from_base(0.0),
        };
        res.validate()?;
        Ok(res)
    }

    /// Construct a capacitively coupled quarter-wave (`lambda / 4`) hanger resonator from
    /// resonator characteristic impedance `z_res`, feedline impedance `z_feed`, coupling
    /// capacitance `c_c`, and internal quality factor `q_i`.
    ///
    /// Coupling quality factor: `Q_c = pi / (2 omega_r^2 C_c^2 Z_res Z_feed)` (for a two-sided
    /// feedline seeing `Z_feed / 2` in parallel, `Q_c = pi / (omega_r^2 C_c^2 Z_res Z_feed)` —
    /// specifically `kappa_ext = omega_r^2 C_c^2 (Z_feed / 2) / (pi / (4 omega_r Z_res))`
    /// `= (2 / pi) omega_r^3 C_c^2 Z_res Z_feed => Q_c = pi / (2 omega_r^2 C_c^2 Z_res Z_feed)`).
    pub fn quarter_wave_coupled(
        resonant_frequency: Frequency,
        internal_q: f64,
        coupling_capacitance: Capacitance,
        resonator_impedance: ElectricalImpedance,
        feedline_impedance: ElectricalImpedance,
    ) -> Result<Self, ResonatorError> {
        let fr = resonant_frequency.into_base();
        let cc = coupling_capacitance.into_base();
        let zr = resonator_impedance.into_base();
        let zf = feedline_impedance.into_base();
        if !(fr.is_finite()
            && fr > 0.0
            && cc.is_finite()
            && cc > 0.0
            && zr.is_finite()
            && zr > 0.0
            && zf.is_finite()
            && zf > 0.0)
        {
            return Err(ResonatorError::InvalidParameter);
        }
        let omega = TAU * fr;
        let qc = PI / (2.0 * omega * omega * cc * cc * zr * zf);
        Self::new(resonant_frequency, internal_q, qc, Angle::default())
    }

    /// Construct a capacitively coupled half-wave (`lambda / 2`) hanger resonator.
    ///
    /// Coupling quality factor is twice that of a `lambda/4` resonator with the same `C_c`
    /// (`Q_c = pi / (omega_r^2 C_c^2 Z_res Z_feed)`).
    pub fn half_wave_coupled(
        resonant_frequency: Frequency,
        internal_q: f64,
        coupling_capacitance: Capacitance,
        resonator_impedance: ElectricalImpedance,
        feedline_impedance: ElectricalImpedance,
    ) -> Result<Self, ResonatorError> {
        let mut r = Self::quarter_wave_coupled(
            resonant_frequency,
            internal_q,
            coupling_capacitance,
            resonator_impedance,
            feedline_impedance,
        )?;
        r.coupling_q_mag *= 2.0;
        r.validate()?;
        Ok(r)
    }

    /// Validate all fields.
    pub fn validate(&self) -> Result<(), ResonatorError> {
        let fr = self.resonant_frequency.into_base();
        let tau = self.electrical_delay.into_base();
        if !(fr.is_finite()
            && fr > 0.0
            && self.internal_q.is_finite()
            && self.internal_q > 0.0
            && self.coupling_q_mag.is_finite()
            && self.coupling_q_mag > 0.0
            && self.mismatch_phase.into_base().is_finite()
            && self.mismatch_phase.into_base().abs() < 0.5 * PI
            && self.feedline_gain.is_finite()
            && self.feedline_gain > 0.0
            && self.feedline_phase.into_base().is_finite()
            && tau.is_finite())
        {
            return Err(ResonatorError::InvalidParameter);
        }
        Ok(())
    }

    /// Real part of inverse coupling quality factor `Re(1 / Q_c) = cos(phi) / |Q_c|`.
    #[must_use]
    pub fn coupling_q_real_inv(&self) -> f64 {
        self.mismatch_phase.into_base().cos() / self.coupling_q_mag
    }

    /// Loaded quality factor `Q_l = (1 / Q_i + cos(phi) / |Q_c|)^{-1}`.
    #[must_use]
    pub fn loaded_q(&self) -> f64 {
        (self.internal_q.recip() + self.coupling_q_real_inv()).recip()
    }

    /// Full-width at half-maximum linewidth `kappa / (2 pi) = f_r / Q_l`.
    #[must_use]
    pub fn linewidth(&self) -> Frequency {
        Frequency::from_base(self.resonant_frequency.into_base() / self.loaded_q())
    }

    /// Photon ring-down time `tau_p = Q_l / (2 pi f_r)`.
    #[must_use]
    pub fn ringdown_time(&self) -> Time {
        Time::from_base(self.loaded_q() / (TAU * self.resonant_frequency.into_base()))
    }

    /// Evaluate complex forward transmission `S_21(f)`.
    #[must_use]
    pub fn s21(&self, frequency: Frequency) -> Complex64 {
        let f = frequency.into_base();
        let fr = self.resonant_frequency.into_base();
        let ql = self.loaded_q();
        let phase_bg =
            self.feedline_phase.into_base() - TAU * f * self.electrical_delay.into_base();
        let bg = Complex64::new(phase_bg.cos(), phase_bg.sin()) * self.feedline_gain;
        let phi = self.mismatch_phase.into_base();
        let num = Complex64::new(phi.cos(), phi.sin()) * (ql / self.coupling_q_mag);
        let den = Complex64::new(1.0, 2.0 * ql * (f / fr - 1.0));
        bg * (Complex64::new(1.0, 0.0) - num / den)
    }

    /// Dimensionless notch depth ratio `|S_21(f_r)| / a` on resonance (for `phi = 0`, equals `Q_l / Q_i`).
    #[must_use]
    pub fn resonance_transmission_ratio(&self) -> Dimensionless {
        let s = self.s21(self.resonant_frequency);
        Dimensionless::from_base(s.norm() / self.feedline_gain)
    }
}

/// Fitted hanger-resonator parameters returned by [`fit_hanger_s21`].
#[derive(Clone, Copy, Debug)]
pub struct ResonatorFit {
    /// Extracted resonant frequency `f_r`.
    pub resonant_frequency: Frequency,
    /// Extracted loaded quality factor `Q_l`.
    pub loaded_q: f64,
    /// Extracted diameter-corrected internal quality factor `Q_i`.
    pub internal_q: f64,
    /// Extracted complex coupling quality factor magnitude `|Q_c|`.
    pub coupling_q_mag: f64,
    /// Extracted impedance-mismatch asymmetry phase `phi`.
    pub mismatch_phase: Angle,
    /// RMS complex residual over the input samples.
    pub rms_residual: f64,
}

/// Extract `(f_r, Q_l, Q_i, |Q_c|, phi)` from calibrated complex hanger `S_21(f)` samples
/// (after removing cable delay, so off-resonant `S_21 -> 1`) via the exact Khalil/Probst
/// diameter-correction algebraic circle & Lorentzian fit.
///
/// Rewrites `1 - S_21(f) = (Q_l / |Q_c|) e^{j phi} / (1 + 2 j Q_l (f/f_r - 1))`, so
/// `w(f) = 1 / (1 - S_21(f)) = (|Q_c| / Q_l) e^{-j phi} * (1 + 2 j Q_l (f/f_r - 1))`
/// is an **exact complex affine function** of frequency `f`: `w(f) = c_0 + c_1 * f`!
/// Complex linear least squares on `w(f)` weighted by `|1 - S_21|^2` recovers all five
/// parameters in closed form to near machine precision!
pub fn fit_hanger_s21(samples: &[(Frequency, Complex64)]) -> Result<ResonatorFit, ResonatorError> {
    if samples.len() < 5 {
        return Err(ResonatorError::InsufficientData);
    }
    // Verify finite data and center frequency for numerical conditioning.
    let mut f_mean = 0.0;
    for &(f, s) in samples {
        let hz = f.into_base();
        if !(hz.is_finite() && hz > 0.0 && s.re.is_finite() && s.im.is_finite()) {
            return Err(ResonatorError::InvalidParameter);
        }
        f_mean += hz;
    }
    f_mean /= samples.len() as f64;

    // Normalize both frequency detuning `u = (f - f_mean) / df_max` and notch amplitude
    // `d_hat = (1 - S_21) / d_scale` so the normal equations are O(1) for arbitrarily high-Q
    // or weakly coupled resonators.
    let mut df_max = 0.0_f64;
    let mut d2_max = 0.0_f64;
    for &(f, s) in samples {
        df_max = df_max.max((f.into_base() - f_mean).abs());
        d2_max = d2_max.max((Complex64::new(1.0, 0.0) - s).norm_sqr());
    }
    if !(df_max.is_finite() && df_max > 0.0 && d2_max.is_finite() && d2_max > 0.0) {
        return Err(ResonatorError::FitFailed);
    }
    let d_scale = d2_max.sqrt();

    // Weighted linear least squares on y_hat(u) = d_scale / (1 - S_21) = a_hat + b_hat * u,
    // weighted by w_i = (|1 - S_21|^2 / d2_max)^2 = r_i^2 (equivalent to unweighted residual in S_21).
    // Note that `w_i * y_hat_i = r_i * conj(d_hat_i)`, avoiding division by tiny `1 - S_21`.
    let mut s_w = 0.0;
    let mut s_wx = 0.0;
    let mut s_wxx = 0.0;
    let mut s_wy = Complex64::new(0.0, 0.0);
    let mut s_wxy = Complex64::new(0.0, 0.0);

    for &(f, s) in samples {
        let d = Complex64::new(1.0, 0.0) - s;
        let d_hat = Complex64::new(d.re / d_scale, d.im / d_scale);
        let r = d_hat.norm_sqr();
        if r < 1e-24 {
            continue;
        }
        let u = (f.into_base() - f_mean) / df_max;
        let w = r * r;
        let wy = Complex64::new(d_hat.re * r, -d_hat.im * r);
        s_w += w;
        s_wx += w * u;
        s_wxx += w * u * u;
        s_wy += wy;
        s_wxy += wy * u;
    }

    let det = s_w * s_wxx - s_wx * s_wx;
    if !(det.is_finite() && det > 1e-24 * (s_w * s_wxx).max(f64::MIN_POSITIVE)) {
        return Err(ResonatorError::FitFailed);
    }
    // Normal equations: [s_w, s_wx; s_wx, s_wxx] [a_hat; b_hat] = [s_wy; s_wxy].
    let a_hat = (s_wy * s_wxx - s_wxy * s_wx) / det;
    let b_hat = (s_wxy * s_w - s_wy * s_wx) / det;

    // Recall y_hat(u) = d_scale * z0 * (1 + 2 j Q_l (f - f_r) / f_r)
    //                 = d_scale * z0 * [1 + 2 j Q_l (f_mean - f_r) / f_r]
    //                   + d_scale * z0 * (2 j Q_l df_max / f_r) * u
    // So:
    //   a_hat / b_hat = (f_mean - f_r) / df_max - j * f_r / (2 Q_l df_max)
    //   z0 = -j * b_hat * f_r / (2 Q_l df_max d_scale).
    if !(b_hat.re.is_finite() && b_hat.im.is_finite() && b_hat.norm_sqr() > 1e-30) {
        return Err(ResonatorError::FitFailed);
    }
    let ratio = a_hat / b_hat;
    let fr = f_mean - df_max * ratio.re;
    let ql = -fr / (2.0 * df_max * ratio.im);
    if !(fr.is_finite() && fr > 0.0 && ql.is_finite() && ql > 0.0) {
        return Err(ResonatorError::FitFailed);
    }
    let scale = fr / (2.0 * ql * df_max * d_scale);
    let z0 = Complex64::new(b_hat.im * scale, -b_hat.re * scale);
    let qc_mag = z0.norm() * ql;
    let phi = (-z0.im).atan2(z0.re);
    let inv_qi = ql.recip() - phi.cos() / qc_mag;
    if !(qc_mag.is_finite() && qc_mag > 0.0 && inv_qi.is_finite() && inv_qi > 0.0) {
        return Err(ResonatorError::FitFailed);
    }
    let qi = inv_qi.recip();

    // Compute RMS complex S_21 residual.
    let model = HangerResonator::new(Frequency::from_base(fr), qi, qc_mag, Angle::from_base(phi))?;
    let mut err2 = 0.0;
    for &(f, s) in samples {
        err2 += (model.s21(f) - s).norm_sqr();
    }
    let rms_residual = (err2 / samples.len() as f64).sqrt();

    Ok(ResonatorFit {
        resonant_frequency: Frequency::from_base(fr),
        loaded_q: ql,
        internal_q: qi,
        coupling_q_mag: qc_mag,
        mismatch_phase: Angle::from_base(phi),
        rms_residual,
    })
}

/// Fitted hanger-resonator and uncalibrated feedline background parameters returned by
/// [`fit_hanger_s21_with_background`].
#[derive(Clone, Copy, Debug)]
pub struct BackgroundResonatorFit {
    /// Extracted resonant frequency `f_r`.
    pub resonant_frequency: Frequency,
    /// Extracted loaded quality factor `Q_l`.
    pub loaded_q: f64,
    /// Extracted diameter-corrected internal quality factor `Q_i`.
    pub internal_q: f64,
    /// Extracted complex coupling quality factor magnitude `|Q_c|`.
    pub coupling_q_mag: f64,
    /// Extracted impedance-mismatch asymmetry phase `phi`.
    pub mismatch_phase: Angle,
    /// Extracted feedline insertion amplitude scale `a > 0`.
    pub feedline_gain: f64,
    /// Extracted feedline constant phase offset `alpha` wrapped to `(-pi, pi]`.
    pub feedline_phase: Angle,
    /// Extracted feedline cable electrical delay `tau`.
    pub electrical_delay: Time,
    /// RMS complex `S_21` residual over the input samples.
    pub rms_residual: f64,
}

impl BackgroundResonatorFit {
    /// Construct a [`HangerResonator`] from the fitted parameters.
    #[must_use]
    pub fn to_resonator(&self) -> HangerResonator {
        HangerResonator {
            resonant_frequency: self.resonant_frequency,
            internal_q: self.internal_q,
            coupling_q_mag: self.coupling_q_mag,
            mismatch_phase: self.mismatch_phase,
            feedline_gain: self.feedline_gain,
            feedline_phase: self.feedline_phase,
            electrical_delay: self.electrical_delay,
        }
    }
}

/// Extract cable delay `tau`, insertion amplitude `a`, background phase `alpha`, and
/// diameter-corrected `(f_r, Q_l, Q_i, |Q_c|, phi)` directly from an uncalibrated VNA
/// `S_21(f)` sweep:
/// ```text
/// S_21(f) = a * exp(j (alpha - 2 pi f tau)) * [ 1 - (Q_l / |Q_c|) e^{j phi} / (1 + 2 j Q_l (f/f_r - 1)) ]
/// ```
///
/// Uses wing-slope unwrapped phase estimation (immune to `2 pi` overcoupled resonance wraps)
/// followed by variable-projection complex rational least squares and 1D Gauss–Newton
/// refinement over `tau`.
pub fn fit_hanger_s21_with_background(
    samples: &[(Frequency, Complex64)],
) -> Result<BackgroundResonatorFit, ResonatorError> {
    if samples.len() < 7 {
        return Err(ResonatorError::InsufficientData);
    }
    let mut sorted: Vec<(f64, Complex64)> = Vec::with_capacity(samples.len());
    for &(f, s) in samples {
        let hz = f.into_base();
        if !(hz.is_finite() && hz > 0.0 && s.re.is_finite() && s.im.is_finite()) {
            return Err(ResonatorError::InvalidParameter);
        }
        sorted.push((hz, s));
    }
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n = sorted.len();
    let f_min = sorted[0].0;
    let f_max = sorted[n - 1].0;
    let span = f_max - f_min;
    if !(span > 0.0 && span.is_finite()) {
        return Err(ResonatorError::InvalidParameter);
    }
    let f_mean = sorted.iter().map(|&(f, _)| f).sum::<f64>() / n as f64;
    let half_span = 0.5 * span;
    let s_scale = (sorted.iter().map(|&(_, s)| s.norm_sqr()).sum::<f64>() / n as f64)
        .sqrt()
        .max(1e-30);
    let inv_s_scale = 1.0 / s_scale;

    // 1. Estimate initial cable delay tau_0 from linear phase slopes on the outer frequency wings
    //    separately (immune to 2*pi phase wraps across an overcoupled resonance!).
    let wing = (n / 5).clamp(2, n / 2);
    let slope_of = |slice: &[(f64, Complex64)]| -> Option<f64> {
        if slice.len() < 2 {
            return None;
        }
        let mut phases = Vec::with_capacity(slice.len());
        let mut prev = slice[0].1.im.atan2(slice[0].1.re);
        phases.push(prev);
        for &(_, s) in &slice[1..] {
            let raw = s.im.atan2(s.re);
            let mut delta = raw - prev;
            while delta > PI {
                delta -= TAU;
            }
            while delta < -PI {
                delta += TAU;
            }
            prev += delta;
            phases.push(prev);
        }
        let m = slice.len() as f64;
        let fm = slice.iter().map(|&(f, _)| f).sum::<f64>() / m;
        let pm = phases.iter().sum::<f64>() / m;
        let mut num = 0.0;
        let mut den = 0.0;
        for (&(f, _), &p) in slice.iter().zip(&phases) {
            let df = f - fm;
            num += df * (p - pm);
            den += df * df;
        }
        (den > 0.0).then_some(num / den)
    };
    let s_left = slope_of(&sorted[..wing]);
    let s_right = slope_of(&sorted[n - wing..]);
    let tau_init = match (s_left, s_right) {
        (Some(a), Some(b)) => -0.5 * (a + b) / TAU,
        (Some(a), None) | (None, Some(a)) => -a / TAU,
        (None, None) => 0.0,
    };

    // Normalized variable-projection evaluator for fixed `(f_r, Q_l, tau)`:
    // Solves the exact 2x2 noise-free Hermitian linear least-squares system for
    // `S_21(f) = c_1 * phi_1(f) + c_2 * phi_2(f)`, eliminating errors-in-variables bias.
    let eval_vp =
        |fr: f64, ql: f64, tau: f64| -> Option<(BackgroundResonatorFit, Vec<Complex64>)> {
            if !(fr.is_finite() && fr > 0.0 && ql.is_finite() && ql > 0.0 && tau.is_finite()) {
                return None;
            }
            let g11 = n as f64;
            let mut g12 = Complex64::new(0.0, 0.0);
            let mut g22 = 0.0_f64;
            let mut rhs1 = Complex64::new(0.0, 0.0);
            let mut rhs2 = Complex64::new(0.0, 0.0);
            for &(f, s) in &sorted {
                let df = f - f_mean;
                let ang = TAU * df * tau;
                let rot_pos = Complex64::new(ang.cos(), ang.sin()); // conj(phi_1) = exp(+j 2 pi df tau)
                let z_rot = s * rot_pos * inv_s_scale;
                let den = Complex64::new(1.0, 2.0 * ql * (f / fr - 1.0));
                let inv_den = Complex64::new(1.0, 0.0) / den;
                let k2 = -inv_den; // conj(phi_1) * phi_2
                g12 += k2;
                g22 += k2.norm_sqr();
                rhs1 += z_rot;
                rhs2 += k2.conj() * z_rot;
            }
            let det = g11 * g22 - g12.norm_sqr();
            if !(det.is_finite() && det > 1e-24 * g11 * g22.max(1e-30)) {
                return None;
            }
            let c1_norm = (rhs1 * g22 - g12 * rhs2) / det;
            let c2_norm = (rhs2 * g11 - g12.conj() * rhs1) / det;
            let c_bg_centered = c1_norm * s_scale;
            let a_gain = c_bg_centered.norm();
            if !(a_gain.is_finite() && a_gain > 0.0) {
                return None;
            }
            let d0 = c2_norm / c1_norm;
            let d0_mag = d0.norm();
            if !(d0_mag.is_finite() && d0_mag > 1e-15) {
                return None;
            }
            let qc_mag = ql / d0_mag;
            let phi = d0.im.atan2(d0.re);
            if !(phi.is_finite() && phi.abs() < 0.5 * PI) {
                return None;
            }
            let inv_qi = ql.recip() - phi.cos() / qc_mag;
            if !(inv_qi.is_finite() && inv_qi > 0.0) {
                return None;
            }
            let qi = inv_qi.recip();

            let alpha_centered = c_bg_centered.im.atan2(c_bg_centered.re);
            let cycles = f_mean * tau;
            let frac_cycles = cycles - cycles.floor();
            let alpha = wrap_angle_pi(alpha_centered + TAU * frac_cycles);

            let mut residuals = Vec::with_capacity(n);
            let mut err2 = 0.0;
            for &(f, s) in &sorted {
                let df = f - f_mean;
                let phase_bg = alpha_centered - TAU * df * tau;
                let bg = Complex64::new(phase_bg.cos(), phase_bg.sin()) * a_gain;
                let den = Complex64::new(1.0, 2.0 * ql * (f / fr - 1.0));
                let s_hat = bg * (Complex64::new(1.0, 0.0) - d0 / den);
                let r = s_hat - s;
                err2 += r.norm_sqr();
                residuals.push(r);
            }
            let rms_residual = (err2 / n as f64).sqrt();
            Some((
                BackgroundResonatorFit {
                    resonant_frequency: Frequency::from_base(fr),
                    loaded_q: ql,
                    internal_q: qi,
                    coupling_q_mag: qc_mag,
                    mismatch_phase: Angle::from_base(phi),
                    feedline_gain: a_gain,
                    feedline_phase: Angle::from_base(alpha),
                    electrical_delay: Time::from_base(tau),
                    rms_residual,
                },
                residuals,
            ))
        };

    // Normalized Sanathanan-Koerner initializer for a fixed cable delay `tau`:
    // uses dimensionless frequency `x_i = (f_i - f_mean) / half_span in [-1, 1]` and
    // unit-RMS `z_rot_i` so the 3x3 normal equations stay O(1) well-conditioned even at
    // Q_l = 1e8 and -100 dB cryogenic attenuation.
    let eval_tau = |tau: f64| -> Option<(BackgroundResonatorFit, Vec<Complex64>)> {
        let mut z_rot = Vec::with_capacity(n);
        let mut xs = Vec::with_capacity(n);
        for &(f, s) in &sorted {
            let df = f - f_mean;
            let ang = TAU * df * tau;
            let rot = Complex64::new(ang.cos(), ang.sin());
            z_rot.push(s * rot * inv_s_scale);
            xs.push(df / half_span);
        }

        let mut weights = vec![1.0_f64; n];
        let mut u = [Complex64::new(0.0, 0.0); 3];
        for pass in 0..3 {
            // Normal equations A^H W A u = A^H W b where row_i = [x_i, 1, Z_i], b_i = x_i * Z_i.
            let mut ata = [[Complex64::new(0.0, 0.0); 3]; 3];
            let mut atb = [Complex64::new(0.0, 0.0); 3];
            for i in 0..n {
                let row = [
                    Complex64::new(xs[i], 0.0),
                    Complex64::new(1.0, 0.0),
                    z_rot[i],
                ];
                let rhs = z_rot[i] * xs[i];
                let w = weights[i];
                for r in 0..3 {
                    let rc = row[r].conj() * w;
                    atb[r] += rc * rhs;
                    for c in 0..3 {
                        ata[r][c] += rc * row[c];
                    }
                }
            }
            u = solve_complex_3x3(ata, atb)?;
            if pass < 2 {
                let pole = u[2];
                for i in 0..n {
                    let d2 = (Complex64::new(xs[i], 0.0) - pole).norm_sqr().max(1e-24);
                    weights[i] = 1.0 / d2;
                }
            }
        }

        let pole = u[2];
        let fr = f_mean + half_span * pole.re;
        let ql = fr / (2.0 * half_span * pole.im);
        eval_vp(fr, ql, tau)
    };

    // 2. Coarse bracket + golden-section search around `tau_init` (and `0.0` fallback) to land
    //    inside the quadratic basin of the global minimum.
    let tau_scale = 0.25 / span;
    let mut best_tau = tau_init;
    let mut best_fit = eval_tau(tau_init);
    let mut best_rms = best_fit
        .as_ref()
        .map(|(f, _)| f.rms_residual)
        .unwrap_or(f64::INFINITY);

    for candidate in [
        0.0,
        tau_init - 2.0 * tau_scale,
        tau_init - tau_scale,
        tau_init - 0.25 * tau_scale,
        tau_init + 0.25 * tau_scale,
        tau_init + tau_scale,
        tau_init + 2.0 * tau_scale,
    ] {
        if let Some((f, res)) = eval_tau(candidate)
            && f.rms_residual < best_rms
        {
            best_rms = f.rms_residual;
            best_tau = candidate;
            best_fit = Some((f, res));
        }
    }

    // Golden-section narrowing on [best_tau - tau_scale, best_tau + tau_scale].
    let mut lo = best_tau - tau_scale;
    let mut hi = best_tau + tau_scale;
    let phi_g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = hi - phi_g * (hi - lo);
    let mut x2 = lo + phi_g * (hi - lo);
    let mut f1 = eval_tau(x1)
        .map(|(f, _)| f.rms_residual)
        .unwrap_or(f64::INFINITY);
    let mut f2 = eval_tau(x2)
        .map(|(f, _)| f.rms_residual)
        .unwrap_or(f64::INFINITY);
    for _ in 0..30 {
        if f1 < f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - phi_g * (hi - lo);
            f1 = eval_tau(x1)
                .map(|(f, _)| f.rms_residual)
                .unwrap_or(f64::INFINITY);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + phi_g * (hi - lo);
            f2 = eval_tau(x2)
                .map(|(f, _)| f.rms_residual)
                .unwrap_or(f64::INFINITY);
        }
    }
    let tau_gs = 0.5 * (lo + hi);
    if let Some((f, res)) = eval_tau(tau_gs)
        && f.rms_residual < best_rms
    {
        best_tau = tau_gs;
        best_fit = Some((f, res));
    }

    // 3. Joint variable-projection 3-parameter Levenberg-Marquardt polish over `(f_r, Q_l, tau)`
    //    using dimensionless O(1) variables `[u_fr, log_ql, u_tau]`. Eliminates errors-in-variables
    //    bias on noisy VNA traces while converging to machine precision on noiseless sweeps!
    let (mut cur_fit, mut cur_res) = best_fit
        .or_else(|| eval_tau(best_tau))
        .ok_or(ResonatorError::FitFailed)?;
    let tau_norm = 1.0 / (TAU * span);
    let mut theta = [
        (cur_fit.resonant_frequency.into_base() - f_mean) / half_span,
        cur_fit.loaded_q.ln(),
        cur_fit.electrical_delay.into_base() / tau_norm,
    ];
    let eval_theta = |th: [f64; 3]| -> Option<(BackgroundResonatorFit, Vec<Complex64>)> {
        let fr = f_mean + half_span * th[0];
        let ql = th[1].clamp(-20.0, 25.0).exp();
        let tau = th[2] * tau_norm;
        eval_vp(fr, ql, tau)
    };
    let mut lambda_lm = 1e-3_f64;
    for _ in 0..45 {
        if cur_fit.rms_residual < 1e-14 * s_scale {
            break;
        }
        let mut jac = [[0.0_f64; 3]; 3];
        let mut grad = [0.0_f64; 3];
        let mut cols: [Vec<Complex64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut jac_ok = true;
        for k in 0..3 {
            let h = 1e-6 * theta[k].abs().max(1.0);
            let mut th_p = theta;
            let mut th_m = theta;
            th_p[k] += h;
            th_m[k] -= h;
            let (Some((_, rp)), Some((_, rm))) = (eval_theta(th_p), eval_theta(th_m)) else {
                jac_ok = false;
                break;
            };
            let mut col = Vec::with_capacity(n);
            for i in 0..n {
                col.push((rp[i] - rm[i]) * (inv_s_scale / (2.0 * h)));
            }
            cols[k] = col;
        }
        if !jac_ok {
            break;
        }
        for r in 0..3 {
            let mut g_r = 0.0;
            for (dr, &res_raw) in cols[r].iter().zip(&cur_res) {
                let res_i = res_raw * inv_s_scale;
                g_r += dr.re * res_i.re + dr.im * res_i.im;
            }
            grad[r] = g_r;
            for c in r..3 {
                let mut sum = 0.0;
                for (dr, dc) in cols[r].iter().zip(&cols[c]) {
                    sum += dr.re * dc.re + dr.im * dc.im;
                }
                jac[r][c] = sum;
                jac[c][r] = sum;
            }
        }

        let mut accepted = false;
        for _ in 0..10 {
            let mut a_lm = jac;
            for k in 0..3 {
                a_lm[k][k] += lambda_lm * jac[k][k].max(1e-12);
            }
            let rhs_lm = [-grad[0], -grad[1], -grad[2]];
            let Some(step) = solve_real_3x3(a_lm, rhs_lm) else {
                lambda_lm *= 10.0;
                continue;
            };
            let step_norm = step[0].hypot(step[1]).hypot(step[2]);
            if !step_norm.is_finite() {
                lambda_lm *= 10.0;
                continue;
            }
            let cand_theta = [theta[0] + step[0], theta[1] + step[1], theta[2] + step[2]];
            if let Some((cand_fit, cand_res)) = eval_theta(cand_theta)
                && cand_fit.rms_residual < cur_fit.rms_residual
            {
                let rel_improv = (cur_fit.rms_residual - cand_fit.rms_residual)
                    / cur_fit.rms_residual.max(1e-30);
                theta = cand_theta;
                cur_fit = cand_fit;
                cur_res = cand_res;
                lambda_lm = (lambda_lm * 0.3).max(1e-12);
                accepted = true;
                if step_norm < 1e-11 && rel_improv < 1e-12 {
                    break;
                }
                break;
            }
            lambda_lm *= 5.0;
            if lambda_lm > 1e12 {
                break;
            }
        }
        if !accepted {
            break;
        }
    }

    // Recompute exact RMS residual directly through `HangerResonator::s21` for consistency.
    let model = cur_fit.to_resonator();
    model.validate()?;
    let mut err2 = 0.0;
    for &(f, s) in samples {
        err2 += (model.s21(f) - s).norm_sqr();
    }
    cur_fit.rms_residual = (err2 / samples.len() as f64).sqrt();
    Ok(cur_fit)
}

#[allow(clippy::needless_range_loop)]
fn solve_real_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        let mut piv_abs = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            let v = row[col].abs();
            if v > piv_abs {
                piv_abs = v;
                piv = r;
            }
        }
        if !(piv_abs > 1e-30 && piv_abs.is_finite()) {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        for r in (col + 1)..3 {
            let factor = a[r][col] / diag;
            a[r][col] = 0.0;
            for c in (col + 1)..3 {
                a[r][c] -= factor * a[col][c];
            }
            b[r] -= factor * b[col];
        }
    }
    let mut x = [0.0; 3];
    for r in (0..3).rev() {
        let mut sum = b[r];
        for c in (r + 1)..3 {
            sum -= a[r][c] * x[c];
        }
        x[r] = sum / a[r][r];
        if !x[r].is_finite() {
            return None;
        }
    }
    Some(x)
}

fn wrap_angle_pi(angle: f64) -> f64 {
    let mut a = (angle + PI).rem_euclid(TAU) - PI;
    if a <= -PI {
        a += TAU;
    }
    a
}

#[allow(clippy::needless_range_loop)]
fn solve_complex_3x3(mut a: [[Complex64; 3]; 3], mut b: [Complex64; 3]) -> Option<[Complex64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        let mut piv_norm = a[col][col].norm_sqr();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            let n2 = row[col].norm_sqr();
            if n2 > piv_norm {
                piv_norm = n2;
                piv = r;
            }
        }
        if !(piv_norm > 1e-36 && piv_norm.is_finite()) {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        for r in (col + 1)..3 {
            let factor = a[r][col] / diag;
            a[r][col] = Complex64::new(0.0, 0.0);
            for c in (col + 1)..3 {
                a[r][c] -= factor * a[col][c];
            }
            b[r] -= factor * b[col];
        }
    }
    let mut x = [Complex64::new(0.0, 0.0); 3];
    for r in (0..3).rev() {
        let mut sum = b[r];
        for c in (r + 1)..3 {
            sum -= a[r][c] * x[c];
        }
        x[r] = sum / a[r][r];
        if !(x[r].re.is_finite() && x[r].im.is_finite()) {
            return None;
        }
    }
    Some(x)
}
