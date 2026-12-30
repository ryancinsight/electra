//! Cyclostationary / Periodic Small-Signal Noise (`PNOISE`) and Oscillator Phase Noise
//! (Hajimiri–Lee ISF & Leeson models).
//!
//! 1. **Harmonic conversion-matrix PNOISE** (`solve_pnoise_conversion_matrix`):
//!    Given a time-periodic linearized admittance trajectory `G(t), C(t)` and cyclostationary
//!    current noise PSD `S_i(t)` over one fundamental period `T_0 = 1 / f_0` (e.g., sampled from
//!    a [`super::HarmonicBalancePoint`] or [`super::ShootingResult`] orbit), forms the Toeplitz
//!    harmonic conversion matrix `Y_conv(Delta_f)` across sidebands `k in [-H, +H]` at offset
//!    frequency `Delta_f` and solves for the exact folded output voltage noise PSD:
//!    `S_v,out(Delta_f) = sum_{m,n=-H}^{H} H_{0,m}(Delta_f) * S_{i,m-n} * conj(H_{0,n}(Delta_f))`
//!    where `H = Y_conv^{-1}` and `S_{i,m-n}` is the `(m - n)`-th Fourier harmonic of `S_i(t)`.
//! 2. **Oscillator phase noise & timing jitter** (`isf_phase_noise`, `leeson_phase_noise`):
//!    Computes single-sideband phase noise `L(Delta_f)` (dBc/Hz) across `1/f^3`, `1/f^2`, and
//!    white noise-floor regimes using the Hajimiri–Lee (1998) Impulse Sensitivity Function
//!    (`Gamma_rms`, `Gamma_dc`) or Leeson's (1966) tank equation, together with exact
//!    band-integrated RMS timing jitter `sigma_t` (`Time`).
//!
//! References:
//! - A. Hajimiri & T. H. Lee, *IEEE J. Solid-State Circuits* 33(2):179–194 (1998).
//! - J. Roychowdhury, D. Long & P. Feldmann, *IEEE J. Solid-State Circuits* 33(3):324–336 (1998).
//! - D. B. Leeson, *Proc. IEEE* 54(2):329–330 (1966).
use crate::semiconductor::{ElectricCharge, ThermodynamicTemperature};
use crate::{Capacitance, Dimensionless, ElectricConductance, Frequency, Time};
use aequitas::systems::si::constants::BOLTZMANN_CONSTANT;
use aequitas::systems::si::quantities::{Angle, CurrentNoisePsd, Power, VoltageNoisePsd};
use electra_ac::Complex64;
use std::error::Error;
use std::f64::consts::TAU;
use std::fmt;

const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();

/// Failure during PNOISE or phase-noise analysis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PnoiseError {
    /// Invalid frequency, harmonic count, temperature, or oscillator specification.
    InvalidParameter,
    /// Periodic conversion matrix is singular at the requested offset frequency.
    Singular,
}

impl fmt::Display for PnoiseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidParameter => "invalid PNOISE or phase-noise parameters",
            Self::Singular => "periodic harmonic conversion matrix is singular",
        })
    }
}

impl Error for PnoiseError {}

/// One-port time-periodic linearized network and cyclostationary noise trajectory over one period
/// `t_n = (n / N) * T_0` (`n = 0..N`).
///
/// ```compile_fail
/// use electra_circuit::{Capacitance, ElectricConductance, Frequency};
/// use electra_circuit::nonlinear::PeriodicNoiseOrbit;
/// use aequitas::systems::si::quantities::CurrentNoisePsd;
/// // Swapping conductance and capacitance arrays fails at compile time.
/// let _ = PeriodicNoiseOrbit {
///     fundamental: Frequency::from_base(1e9),
///     conductance: vec![Capacitance::from_base(1e-12)],
///     capacitance: vec![ElectricConductance::from_base(1e-3)],
///     current_noise_psd: vec![CurrentNoisePsd::from_base(1e-24)],
/// };
/// ```
#[derive(Clone, Debug)]
pub struct PeriodicNoiseOrbit {
    /// Fundamental large-signal pumping frequency `f_0`.
    pub fundamental: Frequency,
    /// Sampled instantaneous small-signal conductance `G(t_n)` (`N >= 2H + 1`).
    pub conductance: Vec<ElectricConductance>,
    /// Sampled instantaneous small-signal capacitance `C(t_n)` (same length as `conductance`).
    pub capacitance: Vec<Capacitance>,
    /// Sampled instantaneous cyclostationary white current noise PSD `S_i(t_n)` (same length).
    pub current_noise_psd: Vec<CurrentNoisePsd>,
}

/// Folded cyclostationary PNOISE result at one offset frequency `Delta_f`.
#[derive(Clone, Copy, Debug)]
pub struct PnoisePoint {
    /// Offset frequency `Delta_f` relative to DC (baseband) or carrier sideband.
    pub offset_frequency: Frequency,
    /// Total folded output voltage noise PSD `S_v(Delta_f)` in `V^2/Hz` (including all sidebands `-H..=H`).
    pub folded_voltage_psd: VoltageNoisePsd,
    /// Stationary (time-averaged `G_0, C_0, S_{i,0}`) voltage noise PSD for comparison (`V^2/Hz`).
    pub stationary_voltage_psd: VoltageNoisePsd,
    /// Noise-folding enhancement factor `folded / stationary`.
    pub folding_factor: Dimensionless,
}

/// Compute the folded cyclostationary output voltage noise PSD of a periodic time-varying
/// one-port (`G(t) v(t) + d/dt [C(t) v(t)] = i_n(t)`) across sidebands `k in [-harmonics, +harmonics]`
/// at each offset frequency in `offsets`.
pub fn solve_pnoise_conversion_matrix(
    orbit: &PeriodicNoiseOrbit,
    harmonics: usize,
    offsets: &[Frequency],
) -> Result<Vec<PnoisePoint>, PnoiseError> {
    let f0 = orbit.fundamental.into_base();
    let n_pts = orbit.conductance.len();
    let m = 2 * harmonics + 1;
    if !(f0.is_finite() && f0 > 0.0)
        || n_pts < m
        || orbit.capacitance.len() != n_pts
        || orbit.current_noise_psd.len() != n_pts
    {
        return Err(PnoiseError::InvalidParameter);
    }
    let g_raw: Vec<f64> = orbit.conductance.iter().map(|q| q.into_base()).collect();
    let c_raw: Vec<f64> = orbit.capacitance.iter().map(|q| q.into_base()).collect();
    let s_raw: Vec<f64> = orbit
        .current_noise_psd
        .iter()
        .map(|q| q.into_base())
        .collect();
    if !g_raw.iter().chain(&c_raw).all(|x| x.is_finite())
        || !s_raw.iter().all(|x| x.is_finite() && *x >= 0.0)
    {
        return Err(PnoiseError::InvalidParameter);
    }

    // Precompute DFT coefficients for k in [-2H, +2H]:
    // X_k = (1/N) * sum_{n=0}^{N-1} x[n] * exp(-j 2 pi k n / N).
    let max_k = 2 * harmonics as i32;
    let dft = |vals: &[f64]| -> Vec<Complex64> {
        let mut out = vec![Complex64::new(0.0, 0.0); (2 * max_k + 1) as usize];
        let inv_n = 1.0 / n_pts as f64;
        for k in -max_k..=max_k {
            let mut sum = Complex64::new(0.0, 0.0);
            for (n, &v) in vals.iter().enumerate() {
                let ang = -TAU * (k as f64) * (n as f64) * inv_n;
                sum += Complex64::new(v * ang.cos(), v * ang.sin());
            }
            out[(k + max_k) as usize] = sum * inv_n;
        }
        out
    };

    let g_hat = dft(&g_raw);
    let c_hat = dft(&c_raw);
    let s_hat = dft(&s_raw);
    let coeff = |table: &[Complex64], k: i32| table[(k + max_k) as usize];

    let h_i32 = harmonics as i32;
    let mut results = Vec::with_capacity(offsets.len());

    for &df_qty in offsets {
        let df = df_qty.into_base();
        if !(df.is_finite() && df >= 0.0) {
            return Err(PnoiseError::InvalidParameter);
        }
        // Build (2H + 1) x (2H + 1) harmonic conversion admittance matrix Y_conv:
        // At row p (sideband frequency omega_p = 2 pi (df + p * f0)), col q:
        //   Y_conv[p, q] = G_{p - q} + j * omega_p * C_{p - q}.
        let mut y_mat = vec![Complex64::new(0.0, 0.0); m * m];
        for row in 0..m {
            let p = row as i32 - h_i32;
            let omega_p = TAU * (df + p as f64 * f0);
            for col in 0..m {
                let q = col as i32 - h_i32;
                let diff = p - q;
                let g_pq = coeff(&g_hat, diff);
                let c_pq = coeff(&c_hat, diff);
                y_mat[row * m + col] = g_pq + Complex64::new(0.0, omega_p) * c_pq;
            }
        }

        // Adjoint solve: row `h` (baseband k = 0) of H = Y_conv^{-1} satisfies Y_conv^T * h_vec = e_0!
        let mut yt = vec![Complex64::new(0.0, 0.0); m * m];
        for r in 0..m {
            for c in 0..m {
                yt[r * m + c] = y_mat[c * m + r];
            }
        }
        let mut rhs = vec![Complex64::new(0.0, 0.0); m];
        rhs[harmonics] = Complex64::new(1.0, 0.0);
        let h_row = solve_complex_dense(m, &mut yt, &mut rhs)?;

        // Folded PSD: S_v(df) = Re[ sum_{a,b} h_row[a] * S_{a - b} * conj(h_row[b]) ].
        let mut psd = 0.0;
        for a in 0..m {
            for b in 0..m {
                let s_ab = coeff(&s_hat, a as i32 - b as i32);
                psd += (h_row[a] * s_ab * h_row[b].conj()).re;
            }
        }
        let psd = psd.max(0.0);

        // Stationary (DC-averaged) reference PSD: S_{i,0} / |G_0 + j 2 pi df C_0|^2.
        let y_stat = Complex64::new(coeff(&g_hat, 0).re, TAU * df * coeff(&c_hat, 0).re);
        let stat_psd = if y_stat.norm_sqr() > 0.0 {
            (coeff(&s_hat, 0).re / y_stat.norm_sqr()).max(0.0)
        } else {
            0.0
        };
        let fold = if stat_psd > 0.0 { psd / stat_psd } else { 1.0 };

        results.push(PnoisePoint {
            offset_frequency: df_qty,
            folded_voltage_psd: VoltageNoisePsd::from_base(psd),
            stationary_voltage_psd: VoltageNoisePsd::from_base(stat_psd),
            folding_factor: Dimensionless::from_base(fold),
        });
    }

    Ok(results)
}

/// Hajimiri–Lee (1998) Impulse Sensitivity Function (ISF) oscillator phase-noise model.
#[derive(Clone, Copy, Debug)]
pub struct IsfPhaseNoiseSpec {
    /// Carrier oscillation frequency `f_0`.
    pub carrier_frequency: Frequency,
    /// Maximum charge swing on the tank capacitor `q_max = C_tank * V_peak`.
    pub max_charge_swing: ElectricCharge,
    /// RMS value of the dimensionless ISF `Gamma_rms` (`1 / sqrt(2)` for an ideal sinusoidal LC tank).
    pub isf_rms: Dimensionless,
    /// DC (mean) value of the dimensionless ISF `Gamma_dc` (`0` for a perfectly symmetric waveform;
    /// non-zero `Gamma_dc` upconverts device `1/f` flicker noise into `1/f^3` phase noise!).
    pub isf_dc: Dimensionless,
    /// One-sided white current noise PSD `i_n^2 / df` injected into the tank.
    pub white_current_noise: CurrentNoisePsd,
    /// Device `1/f` flicker noise corner frequency `f_{1/f}` (`0` to disable `1/f^3` upconversion).
    pub flicker_corner: Frequency,
    /// Additive output buffer white phase-noise floor `L_floor` in linear `rad^2/Hz` (`>= 0`).
    pub floor_rad2_hz: f64,
}

/// Single-sideband phase noise evaluated at one offset frequency `Delta_f`.
#[derive(Clone, Copy, Debug)]
pub struct PhaseNoisePoint {
    /// Offset frequency `Delta_f` from carrier `f_0`.
    pub offset_frequency: Frequency,
    /// Single-sideband phase noise `L(Delta_f)` in linear `rad^2/Hz` (`1/2 * S_phi(Delta_f)`).
    pub ssb_linear_per_hz: f64,
    /// Single-sideband phase noise `L(Delta_f)` in `dBc/Hz` (`10 log10(ssb_linear_per_hz)`).
    pub ssb_dbc_hz: f64,
}

/// Phase-noise spectrum and band-integrated RMS timing jitter.
#[derive(Clone, Debug)]
pub struct PhaseNoiseResult {
    /// Carrier frequency `f_0`.
    pub carrier_frequency: Frequency,
    /// Evaluated phase-noise points.
    pub points: Vec<PhaseNoisePoint>,
    /// Integrated RMS phase jitter `sigma_phi` across the swept offset band.
    pub rms_phase_jitter: Angle,
    /// Integrated RMS timing jitter `sigma_t = sigma_phi / (2 pi f_0)`.
    pub rms_timing_jitter: Time,
}

/// Evaluate Hajimiri–Lee ISF single-sideband phase noise `L(Delta_f)` and RMS timing jitter:
/// - `1/f^2` region: `L_2(df) = (Gamma_rms^2 * i_n^2 / df) / (2 * q_max^2 * (2 pi df)^2)`
/// - `1/f^3` region: `L_3(df) = (Gamma_dc^2 * i_n^2 / df * f_{1/f}) / (2 * q_max^2 * (2 pi)^2 * df^3)`.
pub fn isf_phase_noise(
    spec: &IsfPhaseNoiseSpec,
    offsets: &[Frequency],
) -> Result<PhaseNoiseResult, PnoiseError> {
    let f0 = spec.carrier_frequency.into_base();
    let qmax = spec.max_charge_swing.into_base();
    let g_rms = spec.isf_rms.into_base();
    let g_dc = spec.isf_dc.into_base();
    let i2 = spec.white_current_noise.into_base();
    let f_1f = spec.flicker_corner.into_base();
    if !(f0.is_finite()
        && f0 > 0.0
        && qmax.is_finite()
        && qmax > 0.0
        && g_rms.is_finite()
        && g_rms >= 0.0
        && g_dc.is_finite()
        && i2.is_finite()
        && i2 >= 0.0
        && f_1f.is_finite()
        && f_1f >= 0.0
        && spec.floor_rad2_hz.is_finite()
        && spec.floor_rad2_hz >= 0.0)
    {
        return Err(PnoiseError::InvalidParameter);
    }

    let mut points = Vec::with_capacity(offsets.len());
    for &df_qty in offsets {
        let df = df_qty.into_base();
        if !(df.is_finite() && df > 0.0) {
            return Err(PnoiseError::InvalidParameter);
        }
        let d_omega = TAU * df;
        let l2 = (g_rms * g_rms * i2) / (2.0 * qmax * qmax * d_omega * d_omega);
        let l3 = (g_dc * g_dc * i2 * f_1f) / (2.0 * qmax * qmax * TAU * TAU * df.powi(3));
        let l_tot = l2 + l3 + spec.floor_rad2_hz;
        let dbc = if l_tot > 0.0 {
            10.0 * l_tot.log10()
        } else {
            f64::NEG_INFINITY
        };
        points.push(PhaseNoisePoint {
            offset_frequency: df_qty,
            ssb_linear_per_hz: l_tot,
            ssb_dbc_hz: dbc,
        });
    }

    let (rms_phi, rms_t) = integrate_jitter(f0, &points);
    Ok(PhaseNoiseResult {
        carrier_frequency: spec.carrier_frequency,
        points,
        rms_phase_jitter: Angle::from_base(rms_phi),
        rms_timing_jitter: Time::from_base(rms_t),
    })
}

/// Evaluate Leeson's (1966) oscillator phase-noise equation:
/// `L(df) = (F k_B T / (2 P_sig)) * [1 + (f_0 / (2 Q_L df))^2] * (1 + f_{1/f} / df)`.
#[allow(clippy::too_many_arguments)]
pub fn leeson_phase_noise(
    carrier_frequency: Frequency,
    loaded_q: f64,
    noise_factor_linear: f64,
    temperature: ThermodynamicTemperature,
    signal_power: Power,
    flicker_corner: Frequency,
    offsets: &[Frequency],
) -> Result<PhaseNoiseResult, PnoiseError> {
    let f0 = carrier_frequency.into_base();
    let t = temperature.into_base();
    let p_sig = signal_power.into_base();
    let f_1f = flicker_corner.into_base();
    if !(f0.is_finite()
        && f0 > 0.0
        && loaded_q.is_finite()
        && loaded_q > 0.0
        && noise_factor_linear.is_finite()
        && noise_factor_linear >= 1.0
        && t.is_finite()
        && t > 0.0
        && p_sig.is_finite()
        && p_sig > 0.0
        && f_1f.is_finite()
        && f_1f >= 0.0)
    {
        return Err(PnoiseError::InvalidParameter);
    }

    let pref = (noise_factor_linear * K_B * t) / (2.0 * p_sig);
    let half_bw = f0 / (2.0 * loaded_q);
    let mut points = Vec::with_capacity(offsets.len());
    for &df_qty in offsets {
        let df = df_qty.into_base();
        if !(df.is_finite() && df > 0.0) {
            return Err(PnoiseError::InvalidParameter);
        }
        let l_tot = pref * (1.0 + (half_bw / df).powi(2)) * (1.0 + f_1f / df);
        points.push(PhaseNoisePoint {
            offset_frequency: df_qty,
            ssb_linear_per_hz: l_tot,
            ssb_dbc_hz: 10.0 * l_tot.log10(),
        });
    }
    let (rms_phi, rms_t) = integrate_jitter(f0, &points);
    Ok(PhaseNoiseResult {
        carrier_frequency,
        points,
        rms_phase_jitter: Angle::from_base(rms_phi),
        rms_timing_jitter: Time::from_base(rms_t),
    })
}

/// Integrate `sigma_phi = sqrt(2 * int L(f) df)` over frequency-sorted points using log-log
/// power-law segment integration (exact for `1/f^3`, `1/f^2`, and flat spectra!).
fn integrate_jitter(f0: f64, points: &[PhaseNoisePoint]) -> (f64, f64) {
    let mut idx: Vec<usize> = (0..points.len()).collect();
    idx.sort_by(|&a, &b| {
        points[a]
            .offset_frequency
            .into_base()
            .total_cmp(&points[b].offset_frequency.into_base())
    });
    let mut area = 0.0;
    for w in idx.windows(2) {
        let p0 = points[w[0]];
        let p1 = points[w[1]];
        let f_a = p0.offset_frequency.into_base();
        let f_b = p1.offset_frequency.into_base();
        if f_b <= f_a {
            continue;
        }
        let l_a = p0.ssb_linear_per_hz;
        let l_b = p1.ssb_linear_per_hz;
        if l_a > 0.0 && l_b > 0.0 {
            let slope = (l_b / l_a).ln() / (f_b / f_a).ln();
            let seg = if (slope + 1.0).abs() < 1e-6 {
                l_a * f_a * (f_b / f_a).ln()
            } else {
                (l_b * f_b - l_a * f_a) / (slope + 1.0)
            };
            area += seg.max(0.0);
        } else {
            area += 0.5 * (f_b - f_a) * (l_a + l_b);
        }
    }
    let rms_phi = (2.0 * area).sqrt();
    let rms_t = rms_phi / (TAU * f0);
    (rms_phi, rms_t)
}

/// Dense complex Gaussian elimination with partial pivoting (`n x n`).
fn solve_complex_dense(
    n: usize,
    a: &mut [Complex64],
    b: &mut [Complex64],
) -> Result<Vec<Complex64>, PnoiseError> {
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col * n + col].norm_sqr();
        for row in (col + 1)..n {
            let v = a[row * n + col].norm_sqr();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if !(best.is_finite() && best > 1e-60) {
            return Err(PnoiseError::Singular);
        }
        if piv != col {
            for k in col..n {
                a.swap(col * n + k, piv * n + k);
            }
            b.swap(col, piv);
        }
        let diag = a[col * n + col];
        for row in (col + 1)..n {
            let f = a[row * n + col] / diag;
            if f.norm_sqr() == 0.0 {
                continue;
            }
            for k in (col + 1)..n {
                let u = a[col * n + k];
                a[row * n + k] -= f * u;
            }
            let bc = b[col];
            b[row] -= f * bc;
        }
    }
    let mut x = vec![Complex64::new(0.0, 0.0); n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for k in (row + 1)..n {
            sum -= a[row * n + k] * x[k];
        }
        x[row] = sum / a[row * n + row];
    }
    Ok(x)
}
