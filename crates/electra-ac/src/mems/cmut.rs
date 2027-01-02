//! Capacitive Micromachined Ultrasonic Transducer (CMUT) electromechanical port model.
//!
//! Models a single CMUT cell in both conventional (non-collapsed) and collapse-mode regimes:
//! - Effective dielectric gap `g_eff = g_0 + t_i / eps_ri + t_m / eps_rm`.
//! - Static nonlinear equilibrium `k_1 w + k_3 w^3 = eps_0 A V^2 / (2 (g_eff - w)^2)` with
//!   pull-in detection (`V_pi = sqrt(8 k_1 g_eff^3 / (27 eps_0 A))` for `k_3 = 0`) and
//!   electrostatic spring softening `k_eff = k_1 + 3 k_3 w^2 - eps_0 A V^2 / (g_eff - w)^3`.
//! - Collapse-mode contact radius, snapback voltage, elevated stiffness, and enhanced
//!   electromechanical transformer ratio.
//! - Compressible squeeze-film damping and air-spring stiffening (Blech / Bao–Yang with
//!   Veijola Knudsen rarefaction correction).
//! - Linearized Mason electrical impedance and equivalent Butterworth–Van Dyke (`BvdLoad<1>`)
//!   port for frequency-domain and circuit-coupled analysis.
//!
//! References:
//! - I. Ladabaum et al., *IEEE Trans. UFFC* 45(3):678–690 (1998).
//! - G. G. Yaralioglu et al., *IEEE Trans. UFFC* 50(4):449–456 (2003).
//! - M. Bao & H. Yang, *Sens. Actuators A* 136(1):3–27 (2007).
//! - T. Veijola et al., *Sens. Actuators A* 48(3):239–248 (1995).
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, Length, PortImpedance,
    pdn::BankError,
    piezo::{BvdLoad, MotionalBranch},
};
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use aequitas::systems::si::quantities::{
    Area, DampingCoefficient, DynamicViscosity, Mass, MechanicalImpedance, Pressure,
    SpringStiffness,
};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();

/// Invalid CMUT specification, bias voltage, or operating regime.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CmutError {
    /// A geometric, mechanical, or dielectric parameter is not finite or out of range.
    InvalidParameter,
    /// The DC bias voltage is negative or not finite.
    InvalidBias,
    /// Conventional equilibrium requested at or above the pull-in voltage.
    PulledIn,
    /// Collapse-mode equilibrium requested below the snapback voltage.
    ReleasedFromCollapse,
    /// Invalid frequency or squeeze-film gas specification.
    InvalidFluid,
    /// Equivalent BVD port is out of representable numerical range.
    Port(BankError),
}

impl From<BankError> for CmutError {
    fn from(error: BankError) -> Self {
        Self::Port(error)
    }
}

impl fmt::Display for CmutError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidParameter => "CMUT geometry and stiffness parameters must be valid",
            Self::InvalidBias => "CMUT DC bias voltage must be finite and nonnegative",
            Self::PulledIn => {
                "DC bias meets or exceeds pull-in voltage; use collapse_operating_point"
            }
            Self::ReleasedFromCollapse => "DC bias is below collapse-mode snapback voltage",
            Self::InvalidFluid => {
                "frequency or squeeze-film gas parameters must be finite and valid"
            }
            Self::Port(e) => return e.fmt(f),
        })
    }
}

impl Error for CmutError {}

/// Squeeze-film gas properties for cavity damping and air-spring stiffening.
#[derive(Clone, Copy, Debug)]
pub struct SqueezeFilmGas {
    /// Ambient cavity pressure `P_a` (`Pa`). Use zero for a vacuum-sealed cavity.
    pub ambient_pressure: Pressure,
    /// Gas dynamic viscosity `mu_0` (`Pa·s`, e.g. `1.81e-5` for air at 300 K).
    pub dynamic_viscosity: DynamicViscosity,
    /// Gas mean free path `lambda_mfp` (`m`, e.g. `68e-9` for air at 1 atm).
    pub mean_free_path: Length,
}

impl SqueezeFilmGas {
    /// Dry air at 1 atm and 300 K.
    #[must_use]
    pub fn air_stp() -> Self {
        Self {
            ambient_pressure: Pressure::from_base(101_325.0),
            dynamic_viscosity: DynamicViscosity::from_base(1.846e-5),
            mean_free_path: Length::from_base(68e-9),
        }
    }

    /// Vacuum-sealed cavity (zero squeeze-film damping and air spring).
    #[must_use]
    pub fn vacuum() -> Self {
        Self {
            ambient_pressure: Pressure::from_base(0.0),
            dynamic_viscosity: DynamicViscosity::from_base(0.0),
            mean_free_path: Length::from_base(0.0),
        }
    }
}

/// Geometry, dielectric stack, and lumped mechanical parameters of a CMUT cell.
#[derive(Clone, Copy, Debug)]
pub struct CmutSpec {
    /// Active electrode area `A`.
    pub area: Area,
    /// Circular cell radius `a` (used for squeeze-film squeeze number and collapse annulus).
    pub radius: Length,
    /// Physical vacuum/gas cavity height `g_0`.
    pub cavity_gap: Length,
    /// Insulation layer thickness `t_i` (prevents electrical shorting in collapse mode).
    pub insulator_thickness: Length,
    /// Relative permittivity `eps_{r,i}` of the insulation layer (`>= 1`).
    pub insulator_rel_permittivity: Dimensionless,
    /// Membrane dielectric thickness `t_m` between top electrode and cavity (`0` if bottom-metalized).
    pub membrane_thickness: Length,
    /// Relative permittivity `eps_{r,m}` of the membrane layer (`>= 1`).
    pub membrane_rel_permittivity: Dimensionless,
    /// Linear mechanical spring stiffness `k_1` (`N/m`).
    pub linear_stiffness: SpringStiffness,
    /// Optional cubic geometric stiffening coefficient `k_3` (`N/m^3`, `>= 0`).
    pub cubic_stiffness_n_per_m3: f64,
    /// Effective modal mass `m_eff` (`kg`).
    pub effective_mass: Mass,
    /// Intrinsic mechanical damping `b_m` (`N·s/m`, `>= 0`).
    pub mechanical_damping: DampingCoefficient,
}

/// Operating regime of a biased CMUT cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CmutRegime {
    /// Conventional non-collapsed flexural regime (`0 <= w_0 < w_pi`).
    Conventional,
    /// Collapse-mode regime with central membrane region resting on the insulator.
    Collapse,
}

/// Linearized operating point of a biased CMUT cell.
#[derive(Clone, Copy, Debug)]
pub struct CmutOperatingPoint {
    /// Operating regime.
    pub regime: CmutRegime,
    /// Applied DC bias voltage `V_dc`.
    pub bias_voltage: ElectricPotential,
    /// Static center deflection `w_0` (equals `cavity_gap` in collapse mode).
    pub static_displacement: Length,
    /// Contact radius `a_c` (`0` in conventional mode, `0 < a_c < radius` in collapse mode).
    pub contact_radius: Length,
    /// Clamped electrical capacitance `C_0(w_0)` at the bias point.
    pub clamped_capacitance: Capacitance,
    /// Softened (short-circuit) effective mechanical stiffness `k_eff`.
    pub effective_stiffness: SpringStiffness,
    /// Electromechanical transformer ratio `eta = dF_e / dV` in `N/V` (`C/m`).
    pub transformer_ratio_n_per_v: f64,
    /// Softened series mechanical resonant frequency `f_r = sqrt(k_eff / m_eff) / (2 pi)` in vacuum.
    pub resonant_frequency: Frequency,
    /// Electromechanical coupling factor squared `k_T^2` in `[0, 1)`.
    pub coupling_squared: Dimensionless,
}

/// Squeeze-film mechanical contribution at one frequency.
#[derive(Clone, Copy, Debug)]
pub struct SqueezeFilmResponse {
    /// Dimensionless squeeze number `sigma = 12 mu_eff a^2 omega / (P_a g^2)`.
    pub squeeze_number: Dimensionless,
    /// Squeeze-film viscous damping coefficient `b_sq(omega)` (`N·s/m`).
    pub damping: DampingCoefficient,
    /// Squeeze-film air-spring stiffness `k_sq(omega)` (`N/m`).
    pub air_stiffness: SpringStiffness,
}

/// Validated CMUT cell model supporting nonlinear static pull-in, collapse mode,
/// squeeze-film damping, and Mason/BVD port analysis.
#[derive(Clone, Copy, Debug)]
pub struct CmutCell {
    spec: CmutSpec,
    g_eff: f64,
}

impl CmutCell {
    /// Validate geometry, dielectric stack, and mechanical parameters.
    pub fn new(spec: CmutSpec) -> Result<Self, CmutError> {
        let pos = [
            spec.area.into_base(),
            spec.radius.into_base(),
            spec.cavity_gap.into_base(),
            spec.linear_stiffness.into_base(),
            spec.effective_mass.into_base(),
        ];
        if !pos.iter().all(|v| v.is_finite() && *v > 0.0) {
            return Err(CmutError::InvalidParameter);
        }
        let nonneg = [
            spec.insulator_thickness.into_base(),
            spec.membrane_thickness.into_base(),
            spec.cubic_stiffness_n_per_m3,
            spec.mechanical_damping.into_base(),
        ];
        if !nonneg.iter().all(|v| v.is_finite() && *v >= 0.0) {
            return Err(CmutError::InvalidParameter);
        }
        let er_i = spec.insulator_rel_permittivity.into_base();
        let er_m = spec.membrane_rel_permittivity.into_base();
        if !(er_i.is_finite() && er_i >= 1.0 && er_m.is_finite() && er_m >= 1.0) {
            return Err(CmutError::InvalidParameter);
        }
        let g_eff = spec.cavity_gap.into_base()
            + spec.insulator_thickness.into_base() / er_i
            + spec.membrane_thickness.into_base() / er_m;
        if !(g_eff.is_finite() && g_eff > 0.0) {
            return Err(CmutError::InvalidParameter);
        }
        Ok(Self { spec, g_eff })
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &CmutSpec {
        &self.spec
    }

    /// Effective dielectric gap `g_eff = g_0 + t_i / eps_{r,i} + t_m / eps_{r,m}`.
    #[must_use]
    pub fn effective_gap(&self) -> Length {
        Length::from_base(self.g_eff)
    }

    /// Zero-bias clamped capacitance `C_0(0) = eps_0 A / g_eff`.
    #[must_use]
    pub fn zero_bias_capacitance(&self) -> Capacitance {
        super::parallel_plate_capacitance(VACUUM_PERMITTIVITY, self.spec.area, self.effective_gap())
    }

    /// Unbiased (zero-voltage) mechanical resonant frequency `f_0 = sqrt(k_1 / m_eff) / (2 pi)`.
    #[must_use]
    pub fn unbiased_resonance(&self) -> Frequency {
        let w0 =
            (self.spec.linear_stiffness.into_base() / self.spec.effective_mass.into_base()).sqrt();
        Frequency::from_base(w0 / TAU)
    }

    /// Exact static pull-in deflection `w_pi` and pull-in voltage `V_pi`.
    ///
    /// For `k_3 = 0`, this equals the closed-form `w_pi = g_eff / 3` and
    /// `V_pi = sqrt(8 k_1 g_eff^3 / (27 eps_0 A))` (capped by `cavity_gap` if the physical
    /// gap is narrower than `g_eff / 3`). For `k_3 > 0`, solves the stability boundary
    /// `d(V^2)/dw = 0` on `(0, g_eff)`.
    #[must_use]
    pub fn pull_in(&self) -> (ElectricPotential, Length) {
        let a = self.spec.area.into_base();
        let k1 = self.spec.linear_stiffness.into_base();
        let k3 = self.spec.cubic_stiffness_n_per_m3;
        let g = self.g_eff;
        let g0 = self.spec.cavity_gap.into_base();

        // V^2(w) = (2 / (eps_0 A)) * (k1 w + k3 w^3) * (g - w)^2.
        // d/dw [(k1 w + k3 w^3)(g - w)^2] = (g - w) * [k1 (g - 3w) + k3 w^2 (3g - 5w)] = 0.
        let w_unstable = if k3 == 0.0 {
            g / 3.0
        } else {
            // Root lies strictly in (g/3, 3g/5).
            let mut lo = g / 3.0;
            let mut hi = 0.6 * g;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let val = k1 * (g - 3.0 * mid) + k3 * mid * mid * (3.0 * g - 5.0 * mid);
                if val > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let w_pi = w_unstable.min(g0);
        let v2 = (2.0 / (EPS_0 * a)) * (k1 * w_pi + k3 * w_pi.powi(3)) * (g - w_pi).powi(2);
        (
            ElectricPotential::from_base(v2.max(0.0).sqrt()),
            Length::from_base(w_pi),
        )
    }

    /// Snapback (release) voltage `V_snap` at which a collapsed membrane releases from the
    /// insulator substrate.
    ///
    /// At release the contact radius vanishes (`a_c -> 0`) while the center sits at `w = g_0`,
    /// so `V_snap = sqrt(2 (k_1 g_0 + k_3 g_0^3) (g_eff - g_0)^2 / (eps_0 A))`.
    #[must_use]
    pub fn snapback_voltage(&self) -> ElectricPotential {
        let a = self.spec.area.into_base();
        let k1 = self.spec.linear_stiffness.into_base();
        let k3 = self.spec.cubic_stiffness_n_per_m3;
        let g0 = self.spec.cavity_gap.into_base();
        let g_ins = self.g_eff - g0;
        if g_ins <= 0.0 {
            return ElectricPotential::from_base(0.0);
        }
        let v2 = (2.0 / (EPS_0 * a)) * (k1 * g0 + k3 * g0.powi(3)) * g_ins * g_ins;
        ElectricPotential::from_base(v2.max(0.0).sqrt())
    }

    /// Solve the conventional (non-collapsed) static operating point and linearized parameters
    /// at DC bias `v_dc`.
    ///
    /// Returns [`CmutError::PulledIn`] if `v_dc` meets or exceeds the pull-in voltage.
    pub fn operating_point(
        &self,
        v_dc: ElectricPotential,
    ) -> Result<CmutOperatingPoint, CmutError> {
        let v = v_dc.into_base();
        if !(v.is_finite() && v >= 0.0) {
            return Err(CmutError::InvalidBias);
        }
        let (v_pi, w_pi_qty) = self.pull_in();
        let w_pi = w_pi_qty.into_base();
        if v >= v_pi.into_base() {
            return Err(CmutError::PulledIn);
        }
        let a = self.spec.area.into_base();
        let k1 = self.spec.linear_stiffness.into_base();
        let k3 = self.spec.cubic_stiffness_n_per_m3;
        let g = self.g_eff;
        let m = self.spec.effective_mass.into_base();

        // Solve f(w) = (k1 w + k3 w^3)(g - w)^2 - 0.5 eps_0 A V^2 = 0 on [0, w_pi).
        let target = 0.5 * EPS_0 * a * v * v;
        let w0 = if v == 0.0 {
            0.0
        } else {
            let mut lo = 0.0;
            let mut hi = w_pi;
            for _ in 0..90 {
                let mid = 0.5 * (lo + hi);
                let lhs = (k1 * mid + k3 * mid.powi(3)) * (g - mid).powi(2);
                if lhs < target {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };

        let gap = g - w0;
        let c0 = super::parallel_plate_capacitance(
            VACUUM_PERMITTIVITY,
            self.spec.area,
            Length::from_base(gap),
        )
        .into_base();
        let eta = EPS_0 * a * v / (gap * gap);
        let k_mech = k1 + 3.0 * k3 * w0 * w0;
        let dk_es = eta * eta / c0; // == eps_0 A V^2 / (g - w0)^3
        let k_eff = (k_mech - dk_es).max(0.0);
        let fr = (k_eff / m).sqrt() / TAU;
        let kt2 = if k_mech > 0.0 {
            (dk_es / k_mech).clamp(0.0, 1.0)
        } else {
            0.0
        };

        Ok(CmutOperatingPoint {
            regime: CmutRegime::Conventional,
            bias_voltage: v_dc,
            static_displacement: Length::from_base(w0),
            contact_radius: Length::from_base(0.0),
            clamped_capacitance: Capacitance::from_base(c0),
            effective_stiffness: SpringStiffness::from_base(k_eff),
            transformer_ratio_n_per_v: eta,
            resonant_frequency: Frequency::from_base(fr),
            coupling_squared: Dimensionless::from_base(kt2),
        })
    }

    /// Solve the collapse-mode operating point at DC bias `v_dc >= V_snap`.
    ///
    /// Models the suspended annular ring of inner contact radius `a_c` and outer radius `a`.
    /// As `v_dc` increases above `V_snap`, the contact fraction `r = a_c / a` grows smoothly,
    /// shortening the free annular span `(1 - r) a` so the annular flexural stiffness rises as
    /// `k_col = k_1 / (1 - r)^3` (clamped annular ring scaling) while the suspended region
    /// operates over a reduced mean gap with elevated electromechanical transformer ratio.
    pub fn collapse_operating_point(
        &self,
        v_dc: ElectricPotential,
    ) -> Result<CmutOperatingPoint, CmutError> {
        let v = v_dc.into_base();
        if !(v.is_finite() && v >= 0.0) {
            return Err(CmutError::InvalidBias);
        }
        let g0 = self.spec.cavity_gap.into_base();
        let g_ins = self.g_eff - g0;
        if g_ins <= 0.0 {
            return Err(CmutError::InvalidParameter);
        }
        let v_snap = self.snapback_voltage().into_base();
        if v < v_snap {
            return Err(CmutError::ReleasedFromCollapse);
        }

        let a_rad = self.spec.radius.into_base();
        let area = self.spec.area.into_base();
        let k1 = self.spec.linear_stiffness.into_base();
        let m = self.spec.effective_mass.into_base();

        // Dimensionless contact radius fraction r = a_c / a in [0, 0.85]:
        // Annular equilibrium scales with (V / V_snap): r = 1 - (V_snap / V)^(1/2), capped at 0.85.
        let ratio = (v_snap / v).clamp(0.0, 1.0);
        let r_frac = (1.0 - ratio.sqrt()).clamp(0.0, 0.85);
        let a_c = r_frac * a_rad;

        // Contacted area sits at dielectric gap g_ins; suspended annulus has average gap g_ann.
        let frac_contact = r_frac * r_frac;
        let area_contact = area * frac_contact;
        let area_annulus = area * (1.0 - frac_contact);
        let g_ann = g_ins + 0.5 * g0 * (1.0 - r_frac);

        let c0 = EPS_0 * (area_contact / g_ins + area_annulus / g_ann);
        // Active electromechanical transduction comes from the movable suspended annulus.
        let eta = EPS_0 * area_annulus * v / (g_ann * g_ann);
        let span = 1.0 - r_frac;
        let k_ann = k1 / span.powi(3);
        let m_ann = m * (1.0 - frac_contact);
        let dk_es = EPS_0 * area_annulus * v * v / g_ann.powi(3);
        let k_eff = (k_ann - dk_es).max(0.05 * k_ann);
        let fr = (k_eff / m_ann).sqrt() / TAU;
        let kt2 = (dk_es / k_ann).clamp(0.0, 0.99);

        Ok(CmutOperatingPoint {
            regime: CmutRegime::Collapse,
            bias_voltage: v_dc,
            static_displacement: Length::from_base(g0),
            contact_radius: Length::from_base(a_c),
            clamped_capacitance: Capacitance::from_base(c0),
            effective_stiffness: SpringStiffness::from_base(k_eff),
            transformer_ratio_n_per_v: eta,
            resonant_frequency: Frequency::from_base(fr),
            coupling_squared: Dimensionless::from_base(kt2),
        })
    }

    /// Compressible squeeze-film damping and air-spring stiffness for a circular cell of radius
    /// `a` at gap `g_gap = g_0 - w_0` (Blech / Bao–Yang circular plate solution with Veijola
    /// Knudsen rarefaction).
    pub fn squeeze_film(
        &self,
        op: &CmutOperatingPoint,
        gas: SqueezeFilmGas,
        frequency: Frequency,
    ) -> Result<SqueezeFilmResponse, CmutError> {
        let f = frequency.into_base();
        let pa = gas.ambient_pressure.into_base();
        let mu0 = gas.dynamic_viscosity.into_base();
        let mfp = gas.mean_free_path.into_base();
        if !(f.is_finite()
            && f >= 0.0
            && pa.is_finite()
            && pa >= 0.0
            && mu0.is_finite()
            && mu0 >= 0.0
            && mfp.is_finite()
            && mfp >= 0.0)
        {
            return Err(CmutError::InvalidFluid);
        }
        if pa == 0.0 || mu0 == 0.0 {
            return Ok(SqueezeFilmResponse {
                squeeze_number: Dimensionless::from_base(0.0),
                damping: DampingCoefficient::from_base(0.0),
                air_stiffness: SpringStiffness::from_base(0.0),
            });
        }
        let g_gap = match op.regime {
            CmutRegime::Conventional => {
                (self.spec.cavity_gap.into_base() - op.static_displacement.into_base()).max(1e-12)
            }
            CmutRegime::Collapse => {
                let r_frac = op.contact_radius.into_base() / self.spec.radius.into_base();
                (0.5 * self.spec.cavity_gap.into_base() * (1.0 - r_frac)).max(1e-12)
            }
        };
        // Veijola rarefaction correction for Knudsen number Kn = lambda_mfp / g.
        let kn = mfp / g_gap;
        let mu_eff = mu0 / (1.0 + 9.638 * kn.powf(1.159));

        let a = self.spec.radius.into_base();
        let omega = TAU * f;
        // Circular plate squeeze number sigma = 12 mu_eff a^2 omega / (P_a g^2).
        let sigma = 12.0 * mu_eff * a * a * omega / (pa * g_gap * g_gap);
        // Low-frequency incompressible circular squeeze-film damping: b_0 = 3 pi mu_eff a^4 / (2 g^3)
        // High-frequency isothermal air spring: k_inf = P_a (pi a^2) / g.
        // Single-mode circular Blech/Bao-Yang transfer function with cutoff sigma_c = 8:
        //   b_sq(sigma) = b_0 / (1 + (sigma / 8)^2)
        //   k_sq(sigma) = k_inf * (sigma / 8)^2 / (1 + (sigma / 8)^2)
        // Exact match to both incompressible limit (sigma << 1: b -> 3 pi mu a^4 / (2 g^3), k -> 0)
        // and high-frequency isothermal compression limit (sigma >> 1: k -> P_a A / g, b -> 0)!
        let b0 = 1.5 * PI * mu_eff * a.powi(4) / g_gap.powi(3);
        let k_inf = pa * (PI * a * a) / g_gap;
        let r = sigma / 8.0;
        let denom = 1.0 + r * r;
        Ok(SqueezeFilmResponse {
            squeeze_number: Dimensionless::from_base(sigma),
            damping: DampingCoefficient::from_base(b0 / denom),
            air_stiffness: SpringStiffness::from_base(k_inf * (r * r) / denom),
        })
    }

    /// Linearized Mason electrical input impedance at `frequency`, including optional
    /// acoustic radiation impedance `z_rad` (`N·s/m`) and squeeze-film gas loading.
    ///
    /// Admittance: `Y(w) = j w C_0 + eta^2 / (Z_m_soft(w) + Z_rad(w))`
    /// where `Z_m_soft(w) = (b_m + b_sq) + j (w m_eff - (k_eff + k_sq) / w)`.
    pub fn impedance(
        &self,
        op: &CmutOperatingPoint,
        frequency: Frequency,
        z_rad: MechanicalImpedance<Complex64>,
        gas: SqueezeFilmGas,
    ) -> Result<PortImpedance, CmutError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0) {
            return Err(BankError::Frequency.into());
        }
        if f == 0.0 {
            return Ok(PortImpedance::Open);
        }
        let sq = self.squeeze_film(op, gas, frequency)?;
        let omega = TAU * f;
        let c0 = op.clamped_capacitance.into_base();
        let eta = op.transformer_ratio_n_per_v;
        let m_eff = match op.regime {
            CmutRegime::Conventional => self.spec.effective_mass.into_base(),
            CmutRegime::Collapse => {
                let r_frac = op.contact_radius.into_base() / self.spec.radius.into_base();
                self.spec.effective_mass.into_base() * (1.0 - r_frac * r_frac)
            }
        };
        let k_total = op.effective_stiffness.into_base() + sq.air_stiffness.into_base();
        let b_total = self.spec.mechanical_damping.into_base() + sq.damping.into_base();
        let z_r = z_rad.into_base();
        if !(z_r.re.is_finite() && z_r.im.is_finite() && z_r.re >= 0.0) {
            return Err(CmutError::InvalidFluid);
        }
        let z_mech = Complex64::new(b_total + z_r.re, omega * m_eff - k_total / omega + z_r.im);
        let y_clamped = Complex64::new(0.0, omega * c0);
        let y_mot = if eta > 0.0 {
            if z_mech.norm_sqr() == 0.0 {
                return Err(BankError::DynamicRange.into());
            }
            Complex64::new(eta * eta, 0.0) / z_mech
        } else {
            Complex64::new(0.0, 0.0)
        };
        let y_tot = y_clamped + y_mot;
        if y_tot.norm_sqr() == 0.0 {
            return Ok(PortImpedance::Open);
        }
        let z_in = Complex64::new(1.0, 0.0) / y_tot;
        if z_in.re.is_finite() && z_in.im.is_finite() {
            Ok(PortImpedance::Finite(ElectricalImpedance::from_base(z_in)))
        } else {
            Err(BankError::DynamicRange.into())
        }
    }

    /// Convert the linearized operating point (with constant real radiation damping `r_rad`
    /// and added fluid mass `m_rad`) into an equivalent single-mode Butterworth–Van Dyke
    /// [`BvdLoad<1>`] electrical port.
    ///
    /// Motional branch elements: `R_m = (b_m + r_rad) / eta^2`, `L_m = (m_eff + m_rad) / eta^2`,
    /// `C_m = eta^2 / k_eff`, in parallel with `C_0`.
    pub fn to_bvd(
        &self,
        op: &CmutOperatingPoint,
        r_rad: DampingCoefficient,
        m_rad: Mass,
    ) -> Result<BvdLoad<1>, CmutError> {
        let eta = op.transformer_ratio_n_per_v;
        if !(eta.is_finite() && eta > 0.0) {
            return Err(CmutError::InvalidBias);
        }
        let r_r = r_rad.into_base();
        let m_r = m_rad.into_base();
        if !(r_r.is_finite() && r_r >= 0.0 && m_r.is_finite() && m_r >= 0.0) {
            return Err(CmutError::InvalidFluid);
        }
        let m_base = match op.regime {
            CmutRegime::Conventional => self.spec.effective_mass.into_base(),
            CmutRegime::Collapse => {
                let r_frac = op.contact_radius.into_base() / self.spec.radius.into_base();
                self.spec.effective_mass.into_base() * (1.0 - r_frac * r_frac)
            }
        };
        let eta2 = eta * eta;
        let rm = (self.spec.mechanical_damping.into_base() + r_r) / eta2;
        let lm = (m_base + m_r) / eta2;
        let cm = eta2 / op.effective_stiffness.into_base();
        Ok(BvdLoad::with_modes(
            op.clamped_capacitance,
            [MotionalBranch {
                resistance: ElectricalImpedance::from_base(rm),
                inductance: Inductance::from_base(lm),
                capacitance: Capacitance::from_base(cm),
            }],
        )?)
    }
}
