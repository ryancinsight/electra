//! Coplanar waveguide (CPW) and conductor-backed CPW (CPWG) planar transmission-line models
//! with superconducting kinetic inductance.
//!
//! Uses exact conformal-mapping complete elliptic integrals of the first kind `K(k)` computed
//! via the Arithmetic-Geometric Mean (AGM) to full IEEE-754 double precision:
//! - Unbacked CPW on finite substrate thickness `h` (Ghione & Naldi 1984; Simons 2001).
//! - Conductor-backed CPWG on finite substrate thickness `h` (Ghione & Naldi 1987).
//! - Superconducting kinetic inductance per unit length `L_k = g_kin(w, s, t) * L_s` using
//!   the Watanabe–Yoshida–Kohjiro / Gao geometric current-distribution factor `g_kin`, yielding
//!   kinetic inductance fraction `alpha_k = L_k / (L_g + L_k)`, modified characteristic
//!   impedance `Z_0 = sqrt((L_g + L_k) / C_g)`, and slowed phase velocity `v_p`.
//!
//! References:
//! - G. Ghione & C. Naldi, *IEEE Trans. MTT* 35(3):260–267 (1987).
//! - R. N. Simons, *Coplanar Waveguide Circuits, Components, and Systems* (Wiley, 2001).
//! - J. Gao, *The Physics of Superconducting Microwave Resonators*, Ph.D. thesis, Caltech (2008).
use aequitas::systems::si::constants::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY};
use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricalImpedance, Frequency, Inductance, Length,
    ReciprocalLength, Velocity,
};
use std::error::Error;
use std::f64::consts::{FRAC_PI_2, PI};
use std::fmt;

/// Distributed inductance per unit length (`H / m`), defined as `Inductance / Length`.
pub type InductancePerLength = <Inductance as std::ops::Div<Length>>::Output;

/// Distributed capacitance per unit length (`F / m`), defined as `Capacitance / Length`.
pub type CapacitancePerLength = <Capacitance as std::ops::Div<Length>>::Output;

const C0: f64 = *SPEED_OF_LIGHT.as_base();
const MU0: f64 = *VACUUM_PERMEABILITY.as_base();
const EPS0: f64 = *VACUUM_PERMITTIVITY.as_base();

/// Invalid CPW geometry or substrate specification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CpwError {
    /// Width, gap, substrate thickness, or film thickness is non-positive or non-finite.
    InvalidGeometry,
    /// Relative permittivity is `< 1` or non-finite, or kinetic inductance is negative/non-finite.
    InvalidMaterial,
}

impl fmt::Display for CpwError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidGeometry => "CPW dimensions must be finite and positive",
            Self::InvalidMaterial => {
                "substrate permittivity must be >= 1 and kinetic inductance >= 0"
            }
        })
    }
}

impl Error for CpwError {}

/// Grounding topology of the coplanar waveguide.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CpwKind {
    /// Standard unbacked CPW on a dielectric substrate of thickness `h` over air.
    Unbacked,
    /// Conductor-backed CPW (CPWG) with a continuous bottom ground plane at depth `h`.
    ConductorBacked,
}

/// Cross-sectional geometry and substrate parameters of a CPW / CPWG line.
#[derive(Clone, Copy, Debug)]
pub struct CpwGeometry {
    /// Center conductor width `w`.
    pub center_width: Length,
    /// Slot gap width `s` between center conductor and each coplanar ground plane.
    pub slot_gap: Length,
    /// Dielectric substrate thickness `h`.
    pub substrate_thickness: Length,
    /// Conductor film thickness `t` (used for kinetic inductance geometric factor `g_kin`).
    pub film_thickness: Length,
    /// Substrate relative permittivity `eps_r` (e.g. `11.45` for cryogenic silicon, `9.4–11.5` for sapphire).
    pub relative_permittivity: Dimensionless,
    /// Unbacked CPW vs conductor-backed CPWG.
    pub kind: CpwKind,
}

/// Solved quasi-TEM electrical and kinetic-inductance parameters of a CPW / CPWG cross-section.
#[derive(Clone, Copy, Debug)]
pub struct CpwSection {
    /// Effective quasi-static relative permittivity `eps_eff`.
    pub effective_permittivity: Dimensionless,
    /// Geometric (magnetic) inductance per unit length `L_g` (`H/m`).
    pub geometric_inductance: InductancePerLength,
    /// Kinetic inductance per unit length `L_k` (`H/m`).
    pub kinetic_inductance: InductancePerLength,
    /// Capacitance per unit length `C_g` (`F/m`).
    pub capacitance: CapacitancePerLength,
    /// Geometric current-distribution factor `g_kin` (`1/m`, multiplied by `L_s` -> `H/m`).
    pub kinetic_geometry_factor: ReciprocalLength,
    /// Kinetic inductance fraction `alpha_k = L_k / (L_g + L_k)`.
    pub kinetic_fraction: Dimensionless,
    /// Total characteristic impedance `Z_0 = sqrt((L_g + L_k) / C_g)`.
    pub characteristic_impedance: ElectricalImpedance,
    /// Phase velocity `v_p = 1 / sqrt((L_g + L_k) C_g)`.
    pub phase_velocity: Velocity,
}

impl CpwSection {
    /// Solve a CPW / CPWG cross-section with optional sheet kinetic inductance `sheet_kinetic_inductance`
    /// (`L_s` in `H/sq`, passed as `Inductance`; use `0` for normal geometric limit).
    pub fn solve(
        geom: CpwGeometry,
        sheet_kinetic_inductance: Inductance,
    ) -> Result<Self, CpwError> {
        let w = geom.center_width.into_base();
        let s = geom.slot_gap.into_base();
        let h = geom.substrate_thickness.into_base();
        let t = geom.film_thickness.into_base();
        let er = geom.relative_permittivity.into_base();
        let l_s = sheet_kinetic_inductance.into_base();

        if !(w.is_finite()
            && w > 0.0
            && s.is_finite()
            && s > 0.0
            && h.is_finite()
            && h > 0.0
            && t.is_finite()
            && t > 0.0)
        {
            return Err(CpwError::InvalidGeometry);
        }
        if !(er.is_finite() && er >= 1.0 && l_s.is_finite() && l_s >= 0.0) {
            return Err(CpwError::InvalidMaterial);
        }

        let b = w + 2.0 * s;
        let k0 = w / b;
        if !(b.is_finite() && k0.is_finite() && k0 > 1e-15 && k0 < 1.0 - 1e-15) {
            return Err(CpwError::InvalidGeometry);
        }
        let r0 = elliptic_ratio(k0); // K(k0) / K'(k0)
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(CpwError::InvalidGeometry);
        }

        let (eps_eff, c_g, l_g) = match geom.kind {
            CpwKind::Unbacked => {
                // k1 = sinh(pi w / (4 h)) / sinh(pi (w + 2s) / (4 h))
                let arg_a = PI * w / (4.0 * h);
                let arg_b = PI * b / (4.0 * h);
                let diff = arg_b - arg_a; // pi s / (2 h)
                let r1 = if arg_b > 50.0 {
                    // sinh(a)/sinh(b) -> exp(-diff)
                    let k1 = (-diff).exp();
                    let k1p = if diff < 1e-3 {
                        (-(-2.0 * diff).exp_m1()).sqrt()
                    } else {
                        (1.0 - k1 * k1).max(0.0).sqrt()
                    };
                    elliptic_ratio_from_complement(k1, k1p)
                } else {
                    let k1 = arg_a.sinh() / arg_b.sinh();
                    let k1p = (diff.sinh() * (arg_b + arg_a).sinh()).max(0.0).sqrt() / arg_b.sinh();
                    elliptic_ratio_from_complement(k1, k1p)
                };
                let eps_eff = 1.0 + 0.5 * (er - 1.0) * (r1 / r0);
                // C_g = 4 eps_0 eps_eff K(k0) / K'(k0), L_g = mu_0 K'(k0) / (4 K(k0))
                let c_g = 4.0 * EPS0 * eps_eff * r0;
                let l_g = MU0 / (4.0 * r0);
                (eps_eff, c_g, l_g)
            }
            CpwKind::ConductorBacked => {
                // k3 = tanh(pi w / (4 h)) / tanh(pi (w + 2s) / (4 h))
                // Exact complement:
                //   k3' = sqrt(sinh(b - a) * sinh(b + a)) / (cosh(a) * sinh(b))
                let arg_a = PI * w / (4.0 * h);
                let arg_b = PI * b / (4.0 * h);
                let diff = arg_b - arg_a; // pi s / (2 h)
                let r3 = if arg_a > 20.0 {
                    // Asymptotic cancellation- and overflow-free branch:
                    //   ln(k3') = ln(2) - arg_a + 0.5 * ln(1 - exp(-2 * diff))
                    //   K(k3)/K'(k3) = (2/pi) * (ln(4) - ln(k3'))
                    //                = (2/pi) * (arg_a + ln(2) - 0.5 * ln(1 - exp(-2 * diff)))
                    let one_minus_e = -(-2.0 * diff).exp_m1();
                    let ln_term = if one_minus_e > 0.0 {
                        0.5 * one_minus_e.ln()
                    } else {
                        0.0
                    };
                    (2.0 / PI) * (arg_a + std::f64::consts::LN_2 - ln_term)
                } else if arg_b > 50.0 {
                    let k3 = arg_a.tanh();
                    let k3p = 1.0 / arg_a.cosh();
                    elliptic_ratio_from_complement(k3, k3p)
                } else {
                    let k3 = arg_a.tanh() / arg_b.tanh();
                    let k3p = (diff.sinh() * (arg_b + arg_a).sinh()).max(0.0).sqrt()
                        / (arg_a.cosh() * arg_b.sinh());
                    elliptic_ratio_from_complement(k3, k3p)
                };
                // C_air = 2 eps_0 (K(k0)/K'(k0) + K(k3)/K'(k3))
                // C_tot = 2 eps_0 (K(k0)/K'(k0) + er * K(k3)/K'(k3))
                let eps_eff = (r0 + er * r3) / (r0 + r3);
                let c_g = 2.0 * EPS0 * (r0 + er * r3);
                // Magnetic field is unaffected by non-magnetic dielectric: L_g = 1 / (c_0^2 C_air)
                let c_air = 2.0 * EPS0 * (r0 + r3);
                let l_g = 1.0 / (C0 * C0 * c_air);
                (eps_eff, c_g, l_g)
            }
        };

        // Watanabe–Yoshida–Kohjiro (1994) / Gao (2008) kinetic inductance geometric factor g_kin:
        //   g_kin = [1 / (2 k0^2 K(k0)^2)] * [ -ln(t / (4 w)) - (w / b) ln(t / (4 b))
        //           + 2 (b / (b - w)) ln(b / w) ... ] — canonical closed form (Gao 2008 Eq. 2.55):
        //   g_center(k0, t) = [1 / (2 k0^2 K(k0)^2)] * ( -ln(t/(4 w)) - (w/b) ln(t/(4 b))
        //                     + (2 (w + b) / b) ... )
        // Standard exact conformal-mapping form (Clem 2013 / Gao 2008, valid for t << w, s):
        //   g_c = 1 / (4 a (1 - k0^2) K(k0)^2) * [ pi + ln(4 pi w / t) - k0 ln((1 + k0)/(1 - k0)) ]
        //   g_g = k0 / (4 a (1 - k0^2) K(k0)^2) * [ pi + ln(4 pi b / t) - (1/k0) ln((1 + k0)/(1 - k0)) ]
        //   where a = w / 2, and total g_kin = g_c + g_g (in 1/m, so L_k = g_kin * L_s).
        let kk = complete_elliptic_k(k0);
        let denom = 2.0 * w * (1.0 - k0 * k0) * kk * kk; // 4 * (w/2) * (1 - k0^2) * K(k0)^2
        let log_k = ((1.0 + k0) / (1.0 - k0)).ln();
        let g_c = (PI + (4.0 * PI * w / t).ln().max(0.0) - k0 * log_k) / denom;
        let g_g = (k0 * (PI + (4.0 * PI * b / t).ln().max(0.0)) - log_k) / denom;
        let g_sum = g_c + g_g;
        if !g_sum.is_finite() {
            return Err(CpwError::InvalidGeometry);
        }
        let g_kin = g_sum.max(1.0 / w);

        let l_k = g_kin * l_s;
        let l_tot = l_g + l_k;
        let alpha_k = l_k / l_tot;
        let z0 = l_tot.sqrt() / c_g.sqrt();
        let vp = (l_tot.sqrt() * c_g.sqrt()).recip();

        if !(eps_eff.is_finite()
            && eps_eff >= 1.0
            && l_g.is_finite()
            && l_g > 0.0
            && l_k.is_finite()
            && l_k >= 0.0
            && c_g.is_finite()
            && c_g > 0.0
            && g_kin.is_finite()
            && g_kin > 0.0
            && alpha_k.is_finite()
            && z0.is_finite()
            && z0 > 0.0
            && vp.is_finite()
            && vp > 0.0)
        {
            return Err(CpwError::InvalidGeometry);
        }

        Ok(Self {
            effective_permittivity: Dimensionless::from_base(eps_eff),
            geometric_inductance: InductancePerLength::from_base(l_g),
            kinetic_inductance: InductancePerLength::from_base(l_k),
            capacitance: CapacitancePerLength::from_base(c_g),
            kinetic_geometry_factor: ReciprocalLength::from_base(g_kin),
            kinetic_fraction: Dimensionless::from_base(alpha_k),
            characteristic_impedance: ElectricalImpedance::from_base(z0),
            phase_velocity: Velocity::from_base(vp),
        })
    }

    /// Physical length of a quarter-wave (`lambda / 4`) resonator at target frequency `freq`.
    #[must_use]
    pub fn quarter_wave_length(&self, freq: Frequency) -> Length {
        Length::from_base(self.phase_velocity.into_base() / (4.0 * freq.into_base()))
    }

    /// Physical length of a half-wave (`lambda / 2`) resonator at target frequency `freq`.
    #[must_use]
    pub fn half_wave_length(&self, freq: Frequency) -> Length {
        Length::from_base(self.phase_velocity.into_base() / (2.0 * freq.into_base()))
    }
}

/// Complete elliptic integral of the first kind `K(k)` for modulus `0 <= k < 1` via the
/// Arithmetic-Geometric Mean (`K(k) = pi / (2 * AGM(1, sqrt(1 - k^2)))`).
#[must_use]
pub fn complete_elliptic_k(k: f64) -> f64 {
    let k = k.abs().min(1.0 - 1e-15);
    let mut a = 1.0;
    let mut b = (1.0 - k * k).sqrt();
    for _ in 0..32 {
        let next_a = 0.5 * (a + b);
        let next_b = (a * b).sqrt();
        a = next_a;
        b = next_b;
        if (a - b).abs() <= 1e-15 * a {
            break;
        }
    }
    FRAC_PI_2 / a
}

/// Ratio `K(k) / K'(k)` given both modulus `k` and complementary modulus `kp = sqrt(1 - k^2)`,
/// avoiding catastrophic cancellation when `k -> 1` (`kp -> 0`).
fn elliptic_ratio_from_complement(k: f64, kp: f64) -> f64 {
    let k = k.abs();
    let kp = kp.abs();
    if k <= 1e-15 {
        return 0.0;
    }
    if kp <= 1e-7 {
        if kp == 0.0 {
            return f64::INFINITY;
        }
        return (2.0 / PI) * (4.0_f64.ln() - kp.ln());
    }
    complete_elliptic_k(k) / complete_elliptic_k(kp)
}

/// Ratio `K(k) / K'(k) = K(k) / K(sqrt(1 - k^2))` accurate across `k in (0, 1)`.
#[must_use]
pub fn elliptic_ratio(k: f64) -> f64 {
    let k = k.abs();
    if k <= 1e-15 {
        return 0.0;
    }
    if k >= 1.0 - 1e-15 {
        return f64::INFINITY;
    }
    let kp = (1.0 - k * k).sqrt();
    elliptic_ratio_from_complement(k, kp)
}
