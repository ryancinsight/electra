//! Mattis–Bardeen (1958) superconducting complex conductivity, thin/thick-film surface
//! impedance, and Two-Level System (TLS) dielectric loss & dispersive frequency shift.
//!
//! - BCS superconducting gap `Delta(T)` via accurate interpolation (`Delta_0 = 1.764 k_B T_c`
//!   default or custom gap energy).
//! - Complex conductivity ratio `sigma(w, T) / sigma_n = (sigma_1 - j sigma_2) / sigma_n`
//!   evaluated via singularity-free Gauss–Legendre quadrature across both sub-gap (`h f < 2 Delta`)
//!   and pair-breaking (`h f >= 2 Delta`) regimes.
//! - Surface impedance `Z_s = R_s + j X_s = sqrt(j w mu_0 / sigma) * coth(t * sqrt(j w mu_0 sigma))`,
//!   reducing smoothly to thin-film sheet kinetic inductance `L_s = X_s / w` (`t << lambda_L`) and
//!   bulk London surface impedance (`t >> lambda_L`).
//! - Power- and temperature-dependent TLS dielectric loss tangent `tan delta_TLS(n_bar, T)` and
//!   dispersive frequency shift `df/f_0` via the complex digamma function (Phillips 1987; Gao 2008).
//!
//! References:
//! - D. C. Mattis & J. Bardeen, *Phys. Rev.* 111(2):412–417 (1958).
//! - J. Gao, *The Physics of Superconducting Microwave Resonators*, Caltech (2008).
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, PLANCK_CONSTANT, VACUUM_PERMEABILITY};
use aequitas::systems::si::quantities::{
    AngularFrequency, Dimensionless, ElectricalConductivity, ElectricalImpedance, Energy,
    Frequency, Inductance, Length, ThermodynamicTemperature,
};
use electra_ac::Complex64;
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

const KB: f64 = *BOLTZMANN_CONSTANT.as_base();
const H_PLANCK: f64 = *PLANCK_CONSTANT.as_base();
const MU0: f64 = *VACUUM_PERMEABILITY.as_base();

/// Invalid superconductor, TLS, temperature, or frequency parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SuperconductorError {
    /// Material parameter (`T_c`, `sigma_n`, thickness, or gap) is non-positive or non-finite.
    InvalidMaterial,
    /// Temperature or frequency is non-positive or non-finite.
    InvalidOperatingPoint,
    /// TLS loss parameter is invalid or out of physical bounds.
    InvalidTls,
}

impl fmt::Display for SuperconductorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidMaterial => "superconductor parameters must be finite and positive",
            Self::InvalidOperatingPoint => "temperature and frequency must be finite and positive",
            Self::InvalidTls => "TLS parameters must be finite and physically valid",
        })
    }
}

impl Error for SuperconductorError {}

/// Thin-film or bulk BCS superconductor material specification.
#[derive(Clone, Copy, Debug)]
pub struct SuperconductorSpec {
    /// Critical temperature `T_c`.
    pub critical_temperature: ThermodynamicTemperature,
    /// Normal-state electrical conductivity `sigma_n` just above `T_c` (`S/m`).
    pub normal_conductivity: ElectricalConductivity,
    /// Film thickness `t`.
    pub film_thickness: Length,
    /// Zero-temperature gap ratio `Delta_0 / (k_B T_c)` (weak-coupling BCS default `1.764`).
    pub gap_ratio: Dimensionless,
}

impl SuperconductorSpec {
    /// Typical thin-film Aluminum (`T_c = 1.2 K`, `rho_n = 1.5 uOhm·cm`, `t = 100 nm`).
    #[must_use]
    pub fn aluminum(film_thickness: Length) -> Self {
        Self {
            critical_temperature: ThermodynamicTemperature::from_base(1.2),
            normal_conductivity: ElectricalConductivity::from_base(1.0 / 1.5e-8),
            film_thickness,
            gap_ratio: Dimensionless::from_base(1.764),
        }
    }

    /// Typical thin-film Niobium (`T_c = 9.2 K`, `rho_n = 5.0 uOhm·cm`, `t = 150 nm`).
    #[must_use]
    pub fn niobium(film_thickness: Length) -> Self {
        Self {
            critical_temperature: ThermodynamicTemperature::from_base(9.2),
            normal_conductivity: ElectricalConductivity::from_base(1.0 / 5.0e-8),
            film_thickness,
            gap_ratio: Dimensionless::from_base(1.90),
        }
    }

    /// Typical high-kinetic-inductance NbTiN (`T_c = 14.0 K`, `rho_n = 120 uOhm·cm`).
    #[must_use]
    pub fn nbtin(film_thickness: Length) -> Self {
        Self {
            critical_temperature: ThermodynamicTemperature::from_base(14.0),
            normal_conductivity: ElectricalConductivity::from_base(1.0 / 1.2e-6),
            film_thickness,
            gap_ratio: Dimensionless::from_base(1.95),
        }
    }

    fn validate(&self) -> Result<(), SuperconductorError> {
        let vals = [
            self.critical_temperature.into_base(),
            self.normal_conductivity.into_base(),
            self.film_thickness.into_base(),
            self.gap_ratio.into_base(),
        ];
        if vals.iter().all(|v| v.is_finite() && *v > 0.0) {
            Ok(())
        } else {
            Err(SuperconductorError::InvalidMaterial)
        }
    }
}

/// Evaluated Mattis–Bardeen complex conductivity and surface impedance at `(f, T)`.
#[derive(Clone, Copy, Debug)]
pub struct MattisBardeenSurface {
    /// Superconducting energy gap `Delta(T)` (`J`).
    pub gap_energy: Energy,
    /// Normalized complex conductivity `(sigma_1 - j sigma_2) / sigma_n`.
    pub normalized_conductivity: Complex64,
    /// Film surface impedance `Z_s = R_s + j X_s` (`Ohm/sq`).
    pub surface_impedance: ElectricalImpedance<Complex64>,
    /// Effective sheet kinetic inductance `L_s = X_s / (2 pi f)` (`H/sq`).
    pub sheet_kinetic_inductance: Inductance,
    /// Effective London penetration depth `lambda_eff = 1 / sqrt(omega mu_0 sigma_2)` (`m`).
    pub penetration_depth: Length,
    /// Quasiparticle conductor internal quality factor `Q_qp = X_s / R_s` (`infinity` at `T -> 0`).
    pub quasiparticle_q: f64,
}

impl MattisBardeenSurface {
    /// BCS superconducting gap `Delta(T)` using the accurate Muhlschlegel interpolation
    /// `Delta(T) = Delta_0 * tanh(1.74 * sqrt(T_c / T - 1))` (`0` for `T >= T_c`).
    pub fn gap_at(
        spec: &SuperconductorSpec,
        temperature: ThermodynamicTemperature,
    ) -> Result<Energy, SuperconductorError> {
        spec.validate()?;
        let t = temperature.into_base();
        if !(t.is_finite() && t > 0.0) {
            return Err(SuperconductorError::InvalidOperatingPoint);
        }
        let tc = spec.critical_temperature.into_base();
        let delta0 = spec.gap_ratio.into_base() * KB * tc;
        if t >= tc {
            return Ok(Energy::from_base(0.0));
        }
        let ratio = (tc / t - 1.0).max(0.0).sqrt();
        let delta = delta0 * (1.74 * ratio).tanh();
        Ok(Energy::from_base(delta))
    }

    /// Evaluate Mattis–Bardeen conductivity and thin/thick-film surface impedance at `(freq, temp)`.
    pub fn evaluate(
        spec: &SuperconductorSpec,
        frequency: Frequency,
        temperature: ThermodynamicTemperature,
    ) -> Result<Self, SuperconductorError> {
        spec.validate()?;
        let f = frequency.into_base();
        let t = temperature.into_base();
        if !(f.is_finite() && f > 0.0 && t.is_finite() && t > 0.0) {
            return Err(SuperconductorError::InvalidOperatingPoint);
        }
        let delta = Self::gap_at(spec, temperature)?.into_base();
        let hw = H_PLANCK * f;
        let kt = KB * t;
        let omega = AngularFrequency::from_frequency(frequency).into_base();
        let sigma_n = spec.normal_conductivity.into_base();
        let thickness = spec.film_thickness.into_base();

        let (s1_n, s2_n) = if delta <= 0.0 {
            // Normal state above T_c
            (1.0, 0.0)
        } else {
            mattis_bardeen_ratios(hw, delta, kt)
        };

        // sigma = sigma_n * (s1_n - j * s2_n)
        let sigma = Complex64::new(sigma_n * s1_n, -sigma_n * s2_n);
        let j_w_mu = Complex64::new(0.0, omega * MU0);
        let gamma = (j_w_mu * sigma).sqrt();
        // Ensure Re(gamma) >= 0 for physical attenuation.
        let gamma = if gamma.re < 0.0 { -gamma } else { gamma };
        let z_bulk = (j_w_mu / sigma).sqrt();
        let z_bulk = if z_bulk.re < 0.0 { -z_bulk } else { z_bulk };

        // Thin-to-thick film transition: Z_s = Z_bulk * coth(gamma * t).
        // For |gamma * t| << 1: coth(z) ~ 1/z + z/3 => Z_s ~ 1 / (sigma * t) (sheet impedance).
        let gt = gamma * thickness;
        let z_s = if gt.re > 30.0 {
            z_bulk
        } else if gt.norm() < 1e-4 {
            // 1 / (sigma * t) * (1 + (gt)^2 / 3)
            let inv_st = Complex64::new(1.0, 0.0) / (sigma * thickness);
            inv_st * (Complex64::new(1.0, 0.0) + gt * gt / 3.0)
        } else {
            z_bulk * complex_coth(gt)
        };

        let l_s = (z_s.im / omega).max(0.0);
        let sigma2 = sigma_n * s2_n;
        let lambda = if sigma2 > 0.0 {
            (omega * MU0 * sigma2).sqrt().recip()
        } else {
            f64::INFINITY
        };
        let q_qp = if z_s.re > 0.0 {
            z_s.im / z_s.re
        } else {
            f64::INFINITY
        };

        Ok(Self {
            gap_energy: Energy::from_base(delta),
            normalized_conductivity: Complex64::new(s1_n, -s2_n),
            surface_impedance: ElectricalImpedance::from_base(z_s),
            sheet_kinetic_inductance: Inductance::from_base(l_s),
            penetration_depth: Length::from_base(lambda),
            quasiparticle_q: q_qp,
        })
    }
}

/// Two-Level System (TLS) amorphous dielectric loss model for superconducting resonators.
#[derive(Clone, Copy, Debug)]
pub struct TlsLossSpec {
    /// Product of geometric filling factor and intrinsic zero-temperature TLS loss tangent `F tan delta_0`.
    pub filling_loss_product: Dimensionless,
    /// Critical saturation photon number `n_c` (`> 0`).
    pub critical_photons: f64,
    /// Power-saturation exponent `beta` (typically `0.5`–`1.0`, ideal two-level system `1.0`).
    pub saturation_exponent: Dimensionless,
}

impl TlsLossSpec {
    fn validate(&self) -> Result<(), SuperconductorError> {
        let f_tan = self.filling_loss_product.into_base();
        let beta = self.saturation_exponent.into_base();
        if f_tan.is_finite()
            && f_tan >= 0.0
            && self.critical_photons.is_finite()
            && self.critical_photons > 0.0
            && beta.is_finite()
            && beta > 0.0
        {
            Ok(())
        } else {
            Err(SuperconductorError::InvalidTls)
        }
    }

    /// TLS loss tangent `1 / Q_TLS = F tan delta_0 * tanh(h f / (2 k_B T)) / sqrt(1 + (n_bar / n_c)^beta)`.
    pub fn loss_tangent(
        &self,
        frequency: Frequency,
        temperature: ThermodynamicTemperature,
        mean_photons: f64,
    ) -> Result<Dimensionless, SuperconductorError> {
        self.validate()?;
        let f = frequency.into_base();
        let t = temperature.into_base();
        if !(f.is_finite() && f > 0.0 && t.is_finite() && t > 0.0) {
            return Err(SuperconductorError::InvalidOperatingPoint);
        }
        if !(mean_photons.is_finite() && mean_photons >= 0.0) {
            return Err(SuperconductorError::InvalidTls);
        }
        let x = H_PLANCK * f / (2.0 * KB * t);
        let sat = (1.0
            + (mean_photons / self.critical_photons).powf(self.saturation_exponent.into_base()))
        .sqrt();
        let tan_d = self.filling_loss_product.into_base() * x.tanh() / sat;
        Ok(Dimensionless::from_base(tan_d))
    }

    /// TLS internal quality factor `Q_TLS = 1 / tan delta_TLS`.
    pub fn quality_factor(
        &self,
        frequency: Frequency,
        temperature: ThermodynamicTemperature,
        mean_photons: f64,
    ) -> Result<f64, SuperconductorError> {
        let tan_d = self
            .loss_tangent(frequency, temperature, mean_photons)?
            .into_base();
        Ok(if tan_d > 0.0 {
            tan_d.recip()
        } else {
            f64::INFINITY
        })
    }

    /// Temperature-dependent TLS fractional resonant frequency shift (Gao 2008):
    /// `df(T) / f_0 = (F tan delta_0 / pi) * [ Re(psi(1/2 + h f / (2 pi j k_B T))) - ln(h f / (2 pi k_B T)) ]`.
    pub fn fractional_frequency_shift(
        &self,
        frequency: Frequency,
        temperature: ThermodynamicTemperature,
    ) -> Result<Dimensionless, SuperconductorError> {
        self.validate()?;
        let f = frequency.into_base();
        let t = temperature.into_base();
        if !(f.is_finite() && f > 0.0 && t.is_finite() && t > 0.0) {
            return Err(SuperconductorError::InvalidOperatingPoint);
        }
        let y = H_PLANCK * f / (TAU * KB * t);
        // Re(psi(1/2 - j y)) = Re(psi(1/2 + j y)) by conjugate symmetry.
        let re_psi = complex_digamma_re(Complex64::new(0.5, y));
        let df_f = (self.filling_loss_product.into_base() / PI) * (re_psi - y.ln());
        Ok(Dimensionless::from_base(df_f))
    }
}

/// 16-point Gauss–Legendre nodes and weights on `[-1, 1]`.
const GL16_X: [f64; 16] = [
    -0.989_400_934_991_649_9,
    -0.944_575_023_073_232_6,
    -0.865_631_202_387_831_8,
    -0.755_404_408_355_003,
    -0.617_876_244_402_643_8,
    -0.458_016_777_657_227_4,
    -0.281_603_550_779_258_9,
    -0.095_012_509_837_637_44,
    0.095_012_509_837_637_44,
    0.281_603_550_779_258_9,
    0.458_016_777_657_227_4,
    0.617_876_244_402_643_8,
    0.755_404_408_355_003,
    0.865_631_202_387_831_8,
    0.944_575_023_073_232_6,
    0.989_400_934_991_649_9,
];
const GL16_W: [f64; 16] = [
    0.027_152_459_411_754_095,
    0.062_253_523_938_647_89,
    0.095_158_511_682_492_78,
    0.124_628_971_255_533_87,
    0.149_595_988_816_576_73,
    0.169_156_519_395_002_54,
    0.182_603_415_044_923_59,
    0.189_450_610_455_068_5,
    0.189_450_610_455_068_5,
    0.182_603_415_044_923_59,
    0.169_156_519_395_002_54,
    0.149_595_988_816_576_73,
    0.124_628_971_255_533_87,
    0.095_158_511_682_492_78,
    0.062_253_523_938_647_89,
    0.027_152_459_411_754_095,
];

fn fermi(e_over_kt: f64) -> f64 {
    if e_over_kt > 700.0 {
        0.0
    } else if e_over_kt < -700.0 {
        1.0
    } else {
        1.0 / (e_over_kt.exp() + 1.0)
    }
}

/// Evaluate `(sigma_1 / sigma_n, sigma_2 / sigma_n)` via singularity-free change of variables.
fn mattis_bardeen_ratios(hw: f64, delta: f64, kt: f64) -> (f64, f64) {
    // Dimensionless variables normalized by Delta: w = hw / Delta, beta = Delta / kT.
    let w = hw / delta;
    let beta = delta / kt;

    // 1. Quasiparticle scattering term for sigma_1:
    //    I_1a = (2 / w) * int_1^inf [f(beta x) - f(beta (x + w))] * (x(x+w) + 1) / (sqrt(x^2 - 1) sqrt((x+w)^2 - 1)) dx
    //    Substitute x = cosh(u), u in [0, u_max], dx / sqrt(x^2 - 1) = du -> completely smooth!
    let u_max = (40.0 / beta).max(1.0).acosh().max(6.0);
    let mut s1_a = 0.0;
    // Composite 5-panel GL16 on [0, u_max] with an adaptive near-threshold panel at
    // u_peak = sqrt(2 w) to resolve the logarithmic peak accurately down to MHz frequencies.
    let u_peak = (2.0 * w).sqrt().clamp(1e-4, 0.25);
    let u_mid = u_max.min(2.0);
    let panels = [
        0.0,
        u_peak,
        0.25 * u_mid,
        u_mid,
        0.5 * (u_mid + u_max),
        u_max,
    ];
    for p in 0..5 {
        let a = panels[p];
        let b = panels[p + 1];
        if b <= a {
            continue;
        }
        let half = 0.5 * (b - a);
        let mid = 0.5 * (a + b);
        for (&xi, &wi) in GL16_X.iter().zip(&GL16_W) {
            let u = mid + half * xi;
            let x = u.cosh();
            let xp = x + w;
            let df = fermi(beta * x) - fermi(beta * xp);
            if df == 0.0 {
                continue;
            }
            let num = x * xp + 1.0;
            let den = (xp * xp - 1.0).max(1e-300).sqrt();
            s1_a += wi * half * df * num / den;
        }
    }
    let mut s1 = (2.0 / w) * s1_a;

    // 2. Pair-breaking term for sigma_1 when hw > 2 Delta (w > 2):
    //    I_1b = (1 / w) * int_{1 - w}^{-1} [1 - 2 f(beta (x + w))] * (-(x(x+w) + 1)) / (sqrt(x^2 - 1) sqrt((x+w)^2 - 1)) dx
    //    Equivalently with y = x + w in [1, w - 1]:
    //    I_1b = (1 / w) * int_1^{w - 1} [1 - 2 f(beta y)] * (y(w - y) - 1) / (sqrt(y^2 - 1) sqrt((w - y)^2 - 1)) dy.
    //    Substitute y = 1 + (w - 2) * sin^2(theta), theta in [0, pi/2] removes BOTH square-root singularities!
    if w > 2.0 {
        let span = w - 2.0;
        let half = 0.25 * PI;
        let mid = 0.25 * PI;
        let mut s1_b = 0.0;
        for (&xi, &wi) in GL16_X.iter().zip(&GL16_W) {
            let th = mid + half * xi;
            let st = th.sin();
            let y = 1.0 + span * st * st;
            let wy = w - y;
            // dy = 2 span sin(th) cos(th) dth;
            // sqrt((y-1)(wy-1)) = sqrt(span st^2 * span ct^2) = span sin(th) cos(th) -> cancels exactly!
            let rest_den = ((y + 1.0) * (wy + 1.0)).sqrt();
            let num = (1.0 - 2.0 * fermi(beta * y)) * (y * wy - 1.0);
            s1_b += wi * half * 2.0 * num / rest_den;
        }
        s1 += s1_b / w;
    }

    // 3. Inductive (superfluid) part sigma_2:
    //    Lower limit is max(1 - w, -1); upper limit is 1.
    //    I_2 = (1 / w) * int_{lo}^1 [1 - 2 f(beta (x + w))] * (x(x+w) + 1) / (sqrt(1 - x^2) sqrt((x+w)^2 - 1)) dx.
    //    Let x_lo = max(1 - w, -1), x_hi = 1. Substitute x = x_lo + (x_hi - x_lo) * sin^2(th), th in [0, pi/2]:
    //    - At upper end x -> 1: sqrt(1 - x) = sqrt(span) cos(th) cancels cos(th) in dx!
    //    - At lower end x -> 1 - w (when w <= 2): sqrt(x + w - 1) = sqrt(span) sin(th) cancels sin(th) in dx!
    //    - At lower end x -> -1 (when w > 2): sqrt(1 + x) = sqrt(2) sin(th) cancels sin(th) in dx!
    let x_lo = (1.0 - w).max(-1.0);
    let span = 1.0 - x_lo;
    let mut s2_int = 0.0;
    let sub_panels = [0.0, 0.25 * PI, 0.5 * PI];
    for p in 0..2 {
        let a = sub_panels[p];
        let b = sub_panels[p + 1];
        let half = 0.5 * (b - a);
        let mid = 0.5 * (a + b);
        for (&xi, &wi) in GL16_X.iter().zip(&GL16_W) {
            let th = mid + half * xi;
            let st = th.sin();
            let x = x_lo + span * st * st;
            let xp = x + w;
            let num = (1.0 - 2.0 * fermi(beta * xp)) * (x * xp + 1.0);
            // dx = 2 span sin(th) cos(th) dth.
            // sqrt(1 - x^2) * sqrt(xp^2 - 1) = sqrt(1 - x) * sqrt(1 + x) * sqrt(xp - 1) * sqrt(xp + 1).
            // Here sqrt(1 - x) = sqrt(span) * cos(th).
            // If w <= 2 (x_lo = 1 - w): sqrt(xp - 1) = sqrt(span) * sin(th) => product = span * sin * cos.
            // If w > 2 (x_lo = -1, span = 2): sqrt(1 + x) = sqrt(2) * sin(th) => product = 2 * sin * cos.
            let integrand = if w <= 2.0 {
                2.0 * num / ((1.0 + x) * (xp + 1.0)).sqrt()
            } else {
                2.0 * num / ((xp - 1.0) * (xp + 1.0)).sqrt()
            };
            s2_int += wi * half * integrand;
        }
    }
    let s2 = s2_int / w;
    (s1.max(0.0), s2.max(0.0))
}

fn complex_coth(z: Complex64) -> Complex64 {
    let e2 = (-z * 2.0).exp();
    (Complex64::new(1.0, 0.0) + e2) / (Complex64::new(1.0, 0.0) - e2)
}

/// Real part of the complex digamma function `Re(psi(z))` for `Re(z) > 0` via recurrence +
/// Stirling asymptotic expansion (`Re(z) >= 8`).
fn complex_digamma_re(mut z: Complex64) -> f64 {
    let mut acc = 0.0;
    while z.re < 8.0 {
        acc -= (Complex64::new(1.0, 0.0) / z).re;
        z += Complex64::new(1.0, 0.0);
    }
    let inv = Complex64::new(1.0, 0.0) / z;
    let inv2 = inv * inv;
    // psi(z) ~ ln(z) - 1/(2z) - 1/(12 z^2) + 1/(120 z^4) - 1/(252 z^6) + 1/(240 z^8)
    let ln_z_re = z.re.hypot(z.im).ln();
    let tail = -inv * 0.5 - inv2 / 12.0 + inv2 * inv2 / 120.0 - inv2 * inv2 * inv2 / 252.0
        + inv2 * inv2 * inv2 * inv2 / 240.0;
    acc + ln_z_re + tail.re
}
