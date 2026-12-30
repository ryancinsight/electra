//! Black-Box Quantization (BBQ) Hamiltonian, Kerr nonlinearity, and Purcell `T_1` extraction
//! built directly on top of [`crate::vector_fit`].
//!
//! Given the linear electromagnetic environment admittance `Y_env(s)` seen across a Josephson
//! junction of linear inductance `L_J = phi_0 / I_c` (either supplied as a [`RationalModel`] or
//! fitted from sampled `(Frequency, Y_env)` data via [`crate::vector_fit::fit_rational`]):
//! - Forms total linearized junction-port admittance `Y_tot(jw) = Y_env(jw) + 1 / (j w L_J)`.
//! - Locates every passive eigenmode `omega_m` where `Im(Y_tot(j omega_m)) = 0` with positive
//!   susceptance slope `Im(Y'_tot(j omega_m)) > 0` (Foster's reactance theorem).
//! - Extracts exact modal parameters (Nigg et al., PRL 2012; Minev et al., npj QI 2021):
//!   - Effective capacitance `C_eff,m = 0.5 * Im(Y'_tot(j omega_m))`
//!   - Effective inductance `L_eff,m = 1 / (omega_m^2 C_eff,m)`
//!   - Energy Participation Ratio (EPR) `p_m = L_eff,m / L_J`
//!   - Zero-point phase fluctuation `phi_zpf,m = (1 / phi_0) * sqrt(hbar / (2 omega_m C_eff,m))`
//!   - Self-Kerr anharmonicity `alpha_m / (2 pi) = -E_J * phi_zpf,m^4 / (2 h)` (reduces exactly
//!     to `-E_C / h` for a single lumped transmon!)
//!   - Cross-Kerr dispersive shift `chi_mn / (2 pi) = -E_J * phi_zpf,m^2 * phi_zpf,n^2 / h`
//!   - Purcell decay rate `kappa_m = Re(Y_tot(j omega_m)) / C_eff,m` and lifetime `T_1,m = 1 / kappa_m`.
//!
//! References:
//! - S. E. Nigg et al., *Phys. Rev. Lett.* 108:240502 (2012).
//! - Z. K. Minev et al., *npj Quantum Information* 7:131 (2021).
use crate::vector_fit::{RationalModel, VectorFitError, VectorFitOptions, fit_rational};
use crate::{Capacitance, Complex64, Dimensionless, Frequency, Inductance, Time};
use aequitas::systems::si::constants::{
    ELEMENTARY_CHARGE, PLANCK_CONSTANT, REDUCED_PLANCK_CONSTANT,
};
use aequitas::systems::si::quantities::DecayConstant;
use std::error::Error;
use std::f64::consts::TAU;
use std::fmt;

const H_PLANCK: f64 = *PLANCK_CONSTANT.as_base();
const HBAR: f64 = *REDUCED_PLANCK_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const PHI_0_BAR: f64 = HBAR / (2.0 * Q_E);

/// Failure during Black-Box Quantization extraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BbqError {
    /// Josephson inductance or frequency band is invalid.
    InvalidInput,
    /// Underlying rational vector fitting failed.
    VectorFit(VectorFitError),
    /// No passive eigenmodes (`Im(Y_tot) = 0, Im(Y'_tot) > 0`) were found in the band.
    NoModesFound,
}

impl From<VectorFitError> for BbqError {
    fn from(e: VectorFitError) -> Self {
        Self::VectorFit(e)
    }
}

impl fmt::Display for BbqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidInput => "BBQ requires positive finite L_J and a valid frequency band",
            Self::VectorFit(e) => return e.fmt(f),
            Self::NoModesFound => "no passive eigenmodes found in the specified frequency band",
        })
    }
}

impl Error for BbqError {}

/// Extracted single-mode parameters of the quantized Josephson-environment circuit.
#[derive(Clone, Copy, Debug)]
pub struct BbqMode {
    /// Eigenmode frequency `f_m = omega_m / (2 pi)`.
    pub frequency: Frequency,
    /// Effective parallel capacitance `C_eff,m = 0.5 * d(Im Y_tot)/d(omega)`.
    pub effective_capacitance: Capacitance,
    /// Effective parallel inductance `L_eff,m = 1 / (omega_m^2 C_eff,m)`.
    pub effective_inductance: Inductance,
    /// Energy Participation Ratio `p_m = L_eff,m / L_J` in `(0, 1]`.
    pub participation_ratio: Dimensionless,
    /// Dimensionless zero-point junction phase fluctuation `phi_zpf,m`.
    pub phi_zpf: Dimensionless,
    /// Self-Kerr anharmonicity `chi_mm / (2 pi)` (negative for cosine Josephson potential).
    pub self_kerr: Frequency,
    /// Purcell radiative/loss decay rate `kappa_m = Re(Y_tot(j omega_m)) / C_eff,m`.
    pub decay_rate: DecayConstant,
    /// Purcell relaxation lifetime `T_1,m = 1 / kappa_m` (`infinity` if lossless).
    pub purcell_t1: Time,
}

/// Complete Black-Box Quantized multi-mode Kerr Hamiltonian extracted at a Josephson junction.
#[derive(Clone, Debug)]
pub struct BbqHamiltonian {
    /// Underlying rational macromodel of the linear environment admittance `Y_env(s)`.
    pub environment_model: RationalModel,
    /// Linear Josephson inductance `L_J`.
    pub josephson_inductance: Inductance,
    /// Extracted quantized modes ordered by ascending frequency.
    pub modes: Vec<BbqMode>,
    /// Symmetric `M x M` Kerr matrix `chi_{mn} / (2 pi)` in Hz (diagonal = self-Kerr, off-diagonal = cross-Kerr).
    pub kerr_matrix_hz: Vec<f64>,
}

impl BbqHamiltonian {
    /// Read the `(m, n)` entry of the Kerr matrix in Hz (`m == n`: self-Kerr anharmonicity;
    /// `m != n`: cross-Kerr dispersive shift `chi_mn / (2 pi)`).
    #[must_use]
    pub fn kerr_hz(&self, m: usize, n: usize) -> f64 {
        self.kerr_matrix_hz[m * self.modes.len() + n]
    }

    /// Sum of Energy Participation Ratios `sum_m p_m` (equals `1.0` when all modes are captured).
    #[must_use]
    pub fn total_participation(&self) -> Dimensionless {
        Dimensionless::from_base(
            self.modes
                .iter()
                .map(|m| m.participation_ratio.into_base())
                .sum(),
        )
    }
}

/// Extract the BBQ Kerr Hamiltonian directly from a fitted [`RationalModel`] of the linear
/// environment admittance `Y_env(s)` over `[f_min, f_max]`.
pub fn extract_bbq_from_rational(
    y_env: &RationalModel,
    josephson_inductance: Inductance,
    f_min: Frequency,
    f_max: Frequency,
    scan_points: usize,
) -> Result<BbqHamiltonian, BbqError> {
    let lj = josephson_inductance.into_base();
    let f0 = f_min.into_base();
    let f1 = f_max.into_base();
    if !(lj.is_finite()
        && lj > 0.0
        && f0.is_finite()
        && f0 > 0.0
        && f1.is_finite()
        && f1 > f0
        && scan_points >= 32)
    {
        return Err(BbqError::InvalidInput);
    }

    let y_tot = |omega: f64| -> Complex64 {
        let s = Complex64::new(0.0, omega);
        y_env.eval(s) + Complex64::new(0.0, -1.0 / (omega * lj))
    };

    // Analytical derivative d(Y_tot(j omega))/d(omega) = j * Y'_env(j omega) + j / (omega^2 L_J)
    // where Y'_env(s) = e - sum c_n / (s - a_n)^2.
    let dy_tot_domega = |omega: f64| -> Complex64 {
        let s = Complex64::new(0.0, omega);
        let mut dy_ds = Complex64::new(y_env.proportional, 0.0);
        for (&p, &r) in y_env.poles.iter().zip(&y_env.residues) {
            let d = s - p;
            dy_ds -= r / (d * d);
        }
        Complex64::new(0.0, 1.0) * dy_ds + Complex64::new(0.0, 1.0 / (omega * omega * lj))
    };

    let w_min = TAU * f0;
    let w_max = TAU * f1;
    let log_ratio = (w_max / w_min).ln();

    // Build an adaptive frequency scan grid combining the uniform log-frequency mesh with
    // dense pole-clustered points around every finite pole of Y_env(s) so even high-Q
    // weakly-coupled cavity/resonator modes are never stepped over.
    let mut grid = Vec::with_capacity(scan_points + 1 + y_env.poles.len() * 32);
    for i in 0..=scan_points {
        let frac = i as f64 / scan_points as f64;
        grid.push(w_min * (frac * log_ratio).exp());
    }
    const REL_OFFSETS: [f64; 10] = [1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2];
    for &p in &y_env.poles {
        let wp = p.im.abs();
        if wp >= w_min && wp <= w_max {
            grid.push(wp);
            for &eps in &REL_OFFSETS {
                let w_lo = wp * (1.0 - eps);
                let w_hi = wp * (1.0 + eps);
                if w_lo >= w_min {
                    grid.push(w_lo);
                }
                if w_hi <= w_max {
                    grid.push(w_hi);
                }
            }
            let damp = p.re.abs();
            if damp > 0.0 && damp.is_finite() {
                for &mult in &[0.5, 1.0, 2.0, 5.0, 15.0] {
                    let w_lo = wp - mult * damp;
                    let w_hi = wp + mult * damp;
                    if w_lo >= w_min {
                        grid.push(w_lo);
                    }
                    if w_hi <= w_max {
                        grid.push(w_hi);
                    }
                }
            }
        }
    }
    grid.sort_by(f64::total_cmp);
    grid.dedup_by(|a, b| (*a - *b).abs() <= 1e-13 * b.max(1.0));

    let mut roots: Vec<f64> = Vec::new();
    let mut prev_w = grid[0];
    let mut prev_im = y_tot(prev_w).im;

    for &w in grid.iter().skip(1) {
        let im = y_tot(w).im;
        // Detect upward zero-crossing of Im(Y_tot): prev_im <= 0 and im > 0 (parallel resonance / Foster zero).
        if prev_im.is_finite() && im.is_finite() && prev_im <= 0.0 && im > 0.0 {
            let mut lo = prev_w;
            let mut hi = w;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if y_tot(mid).im <= 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let w_star = 0.5 * (lo + hi);
            let slope = dy_tot_domega(w_star).im;
            if slope.is_finite()
                && slope > 0.0
                && y_tot(w_star).im.abs() < 1e-6 * slope * w_star
                && roots
                    .last()
                    .is_none_or(|&prev| (w_star - prev).abs() > 1e-7 * w_star)
            {
                roots.push(w_star);
            }
        }
        prev_w = w;
        prev_im = im;
    }

    if roots.is_empty() {
        return Err(BbqError::NoModesFound);
    }

    let e_j = PHI_0_BAR * PHI_0_BAR / lj;
    let mut modes = Vec::with_capacity(roots.len());
    for &wm in &roots {
        let c_eff = 0.5 * dy_tot_domega(wm).im;
        let l_eff = 1.0 / (wm * wm * c_eff);
        let epr = l_eff / lj;
        let phi_zpf = (HBAR / (2.0 * wm * c_eff)).sqrt() / PHI_0_BAR;
        let self_kerr_hz = -(0.5 * e_j * phi_zpf.powi(4)) / H_PLANCK;
        let re_y = y_tot(wm).re.max(0.0);
        let kappa = re_y / c_eff;
        let t1 = if kappa > 0.0 {
            kappa.recip()
        } else {
            f64::INFINITY
        };
        modes.push(BbqMode {
            frequency: Frequency::from_base(wm / TAU),
            effective_capacitance: Capacitance::from_base(c_eff),
            effective_inductance: Inductance::from_base(l_eff),
            participation_ratio: Dimensionless::from_base(epr),
            phi_zpf: Dimensionless::from_base(phi_zpf),
            self_kerr: Frequency::from_base(self_kerr_hz),
            decay_rate: DecayConstant::from_base(kappa),
            purcell_t1: Time::from_base(t1),
        });
    }

    let m_cnt = modes.len();
    let mut kerr_matrix_hz = vec![0.0; m_cnt * m_cnt];
    for m in 0..m_cnt {
        kerr_matrix_hz[m * m_cnt + m] = modes[m].self_kerr.into_base();
        let pm2 = modes[m].phi_zpf.into_base().powi(2);
        for n in (m + 1)..m_cnt {
            let pn2 = modes[n].phi_zpf.into_base().powi(2);
            let chi_mn = -(e_j * pm2 * pn2) / H_PLANCK;
            kerr_matrix_hz[m * m_cnt + n] = chi_mn;
            kerr_matrix_hz[n * m_cnt + m] = chi_mn;
        }
    }

    Ok(BbqHamiltonian {
        environment_model: y_env.clone(),
        josephson_inductance,
        modes,
        kerr_matrix_hz,
    })
}

/// Fit sampled linear environment admittance `(Frequency, Y_env(j 2 pi f))` using
/// [`crate::vector_fit::fit_rational`] and extract the Black-Box Quantized Hamiltonian.
pub fn extract_bbq_from_admittance(
    frequencies: &[Frequency],
    y_env_samples: &[Complex64],
    josephson_inductance: Inductance,
    vf_options: VectorFitOptions,
    scan_points: usize,
) -> Result<BbqHamiltonian, BbqError> {
    if frequencies.len() < 2 || frequencies.len() != y_env_samples.len() {
        return Err(BbqError::InvalidInput);
    }
    let pairs: Vec<(Frequency, Complex64)> = frequencies
        .iter()
        .copied()
        .zip(y_env_samples.iter().copied())
        .collect();
    let model = fit_rational(&pairs, vf_options)?;
    let f_min = frequencies
        .iter()
        .map(|f| f.into_base())
        .filter(|&f| f > 0.0)
        .fold(f64::INFINITY, f64::min);
    let f_max = frequencies
        .iter()
        .map(|f| f.into_base())
        .fold(0.0_f64, f64::max);
    if !(f_min.is_finite() && f_max.is_finite() && f_min > 0.0 && f_min < f_max) {
        return Err(BbqError::InvalidInput);
    }
    extract_bbq_from_rational(
        &model,
        josephson_inductance,
        Frequency::from_base(f_min),
        Frequency::from_base(f_max),
        scan_points,
    )
}
