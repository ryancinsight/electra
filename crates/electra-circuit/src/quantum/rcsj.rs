//! Superconducting Josephson junction (RCSJ), DC SQUID flux quantization, and nonlinear
//! kinetic inductance `L(I)` models with MNA circuit stamps.
//!
//! All fundamental constants are derived from Aequitas SI defining constants:
//! - Flux quantum `Phi_0 = h / (2 e)` (`~2.067833848e-15 Wb`).
//! - Reduced flux quantum `phi_0 = hbar / (2 e) = Phi_0 / (2 pi)`.
//!
//! Circuit-coupled MNA stamps work across DC superconducting bias (`V = 0`, `I = I_c sin(phi)`),
//! small-signal AC (exact bias-dependent Josephson inductance `L_J(phi_0) = phi_0 / (I_c cos(phi_0))`
//! and differential kinetic inductance `L_diff(I_0) = L_0 (1 + I_0^2 / I_*^2)`), transient,
//! and harmonic balance (Kerr / 3rd-harmonic four-wave mixing).
//!
//! References:
//! - M. Tinkham, *Introduction to Superconductivity*, 2nd ed. (Dover, 2004), ch. 6.
//! - J. Clarke & A. I. Braginski, *The SQUID Handbook*, Vol. 1 (Wiley-VCH, 2004).
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricConductance, ElectricCurrent,
    ElectricPotential, ElectricalImpedance, Frequency, Inductance, Time,
};
use aequitas::systems::si::constants::{
    ELEMENTARY_CHARGE, PLANCK_CONSTANT, REDUCED_PLANCK_CONSTANT,
};
use aequitas::systems::si::quantities::{Energy, MagneticFlux};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

const H_PLANCK: f64 = *PLANCK_CONSTANT.as_base();
const HBAR: f64 = *REDUCED_PLANCK_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const PHI_0_WB: f64 = H_PLANCK / (2.0 * Q_E);
const PHI_0_BAR_WB: f64 = HBAR / (2.0 * Q_E);

/// Superconducting magnetic flux quantum `Phi_0 = h / (2 e)` from SI defining constants.
#[must_use]
pub const fn flux_quantum() -> MagneticFlux {
    MagneticFlux::from_base(PHI_0_WB)
}

/// Reduced superconducting magnetic flux quantum `phi_0 = hbar / (2 e) = Phi_0 / (2 pi)`.
#[must_use]
pub const fn reduced_flux_quantum() -> MagneticFlux {
    MagneticFlux::from_base(PHI_0_BAR_WB)
}

/// Invalid superconducting device or simulation parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuantumError {
    /// Device parameter (`I_c`, `C_J`, `R_N`, `L_loop`, `L_0`, `I_*`) is invalid.
    InvalidParameter,
    /// Invalid simulation time step, duration, or bias current.
    InvalidSimulation,
}

impl fmt::Display for QuantumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidParameter => "superconducting device parameters must be finite and valid",
            Self::InvalidSimulation => {
                "superconducting simulation parameters must be finite and positive"
            }
        })
    }
}

impl Error for QuantumError {}

/// Parameters of a Resistively and Capacitively Shunted Josephson Junction (RCSJ).
#[derive(Clone, Copy, Debug)]
pub struct JosephsonSpec {
    /// Critical current `I_c > 0`.
    pub critical_current: ElectricCurrent,
    /// Junction shunt capacitance `C_J >= 0`.
    pub capacitance: Capacitance,
    /// Normal / subgap shunt resistance `R_N > 0` (`f64::INFINITY` for lossless junction).
    pub shunt_resistance: ElectricalImpedance,
}

/// Validated Josephson junction (RCSJ) model.
#[derive(Clone, Copy, Debug)]
pub struct JosephsonJunction(JosephsonSpec);

/// Node handles returned when stamping a Josephson junction into [`NonlinearCircuit`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JosephsonNodes {
    /// Auxiliary node whose voltage equals the superconducting phase difference `phi` (radians).
    pub phase_node: String,
}

impl JosephsonJunction {
    /// Validate junction parameters.
    pub fn new(spec: JosephsonSpec) -> Result<Self, QuantumError> {
        let ic = spec.critical_current.into_base();
        let cj = spec.capacitance.into_base();
        let rn = spec.shunt_resistance.into_base();
        if !(ic.is_finite()
            && ic > 0.0
            && cj.is_finite()
            && cj >= 0.0
            && (rn.is_finite() || rn == f64::INFINITY)
            && rn > 0.0)
        {
            return Err(QuantumError::InvalidParameter);
        }
        Ok(Self(spec))
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &JosephsonSpec {
        &self.0
    }

    /// Zero-bias Josephson inductance `L_J = phi_0 / I_c`.
    #[must_use]
    pub fn josephson_inductance(&self) -> Inductance {
        Inductance::from_base(PHI_0_BAR_WB / self.0.critical_current.into_base())
    }

    /// Bias-dependent small-signal Josephson inductance `L_J(phi) = phi_0 / (I_c cos(phi))`.
    #[must_use]
    pub fn inductance_at_phase(&self, phase_rad: f64) -> Inductance {
        Inductance::from_base(
            PHI_0_BAR_WB / (self.0.critical_current.into_base() * phase_rad.cos()),
        )
    }

    /// Josephson energy `E_J = phi_0 I_c`.
    #[must_use]
    pub fn josephson_energy(&self) -> Energy {
        Energy::from_base(PHI_0_BAR_WB * self.0.critical_current.into_base())
    }

    /// Single-electron charging energy `E_C = e^2 / (2 C_J)` (returns `infinity` if `C_J == 0`).
    #[must_use]
    pub fn charging_energy(&self) -> Energy {
        let cj = self.0.capacitance.into_base();
        if cj == 0.0 {
            Energy::from_base(f64::INFINITY)
        } else {
            Energy::from_base(Q_E * Q_E / (2.0 * cj))
        }
    }

    /// Josephson plasma frequency `f_p = 1 / (2 pi sqrt(L_J C_J))`.
    #[must_use]
    pub fn plasma_frequency(&self) -> Frequency {
        let lj = self.josephson_inductance().into_base();
        let cj = self.0.capacitance.into_base();
        if cj == 0.0 {
            Frequency::from_base(f64::INFINITY)
        } else {
            Frequency::from_base(1.0 / (TAU * (lj * cj).sqrt()))
        }
    }

    /// Stewart–McCumber damping parameter `beta_C = (2 pi I_c R_N^2 C_J) / Phi_0 = R_N^2 C_J / L_J`.
    /// Overdamped when `beta_C << 1`, underdamped (hysteretic) when `beta_C > 1`.
    #[must_use]
    pub fn stewart_mccumber(&self) -> Dimensionless {
        let lj = self.josephson_inductance().into_base();
        let cj = self.0.capacitance.into_base();
        let rn = self.0.shunt_resistance.into_base();
        if rn == f64::INFINITY {
            Dimensionless::from_base(f64::INFINITY)
        } else {
            Dimensionless::from_base(rn * rn * cj / lj)
        }
    }

    /// Characteristic voltage `I_c R_N`.
    #[must_use]
    pub fn characteristic_voltage(&self) -> ElectricPotential {
        ElectricPotential::from_base(
            self.0.critical_current.into_base() * self.0.shunt_resistance.into_base(),
        )
    }

    /// Transmon approximation for the `0 -> 1` qubit transition frequency
    /// `f_01 ≈ (sqrt(8 E_J E_C) - E_C) / h` (valid for `E_J / E_C >> 1`).
    #[must_use]
    pub fn transmon_f01(&self) -> Frequency {
        let ej = self.josephson_energy().into_base();
        let ec = self.charging_energy().into_base();
        Frequency::from_base(((8.0 * ej * ec).sqrt() - ec).max(0.0) / H_PLANCK)
    }

    /// Transmon anharmonicity `alpha / (2 pi) ≈ -E_C / h` (Hz).
    #[must_use]
    pub fn transmon_anharmonicity_hz(&self) -> f64 {
        -self.charging_energy().into_base() / H_PLANCK
    }

    /// Stamp this RCSJ junction between `[pos, neg]` into a [`NonlinearCircuit`] with an
    /// explicit phase-state node `{name}_phi` (`V(phi) = phi` in radians).
    ///
    /// Equations enforced across DC, small-signal AC, transient, and harmonic balance:
    /// - `C_phi * d(phi)/dt = (C_phi / phi_0) * V(pos, neg)` => `d(phi)/dt = V(pos, neg) / phi_0`
    /// - `I(pos -> neg) = I_c sin(phi) + V(pos, neg) / R_N + C_J * dV(pos, neg)/dt`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<JosephsonNodes, NonlinearError> {
        let phi_node = format!("{name}_phi");
        // Scale phase-integrator capacitance to 1 pF so VCCS gain C_phi / phi_0 ~ 3038 S is
        // cleanly conditioned alongside GHz superconducting impedances.
        let c_phi = 1e-12;
        let g_phi = c_phi / PHI_0_BAR_WB;

        circuit.add_capacitor(
            &format!("{name}_Cphi"),
            [&phi_node, "0"],
            Capacitance::from_base(c_phi),
        )?;
        // Inject +g_phi * V(pos, neg) into `phi_node` (from ground -> phi_node).
        circuit.add_vccs(
            &format!("{name}_Gphi"),
            ["0", &phi_node],
            [pos, neg],
            ElectricConductance::from_base(g_phi),
        )?;

        let ic = self.0.critical_current.into_base();
        let expr_str = format!("{ic:.17e} * sin(V({phi_node}))");
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bj"), [pos, neg], expr)?;

        if self.0.shunt_resistance.into_base().is_finite() {
            circuit.add_resistor(&format!("{name}_Rn"), [pos, neg], self.0.shunt_resistance)?;
        }
        if self.0.capacitance.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cj"), [pos, neg], self.0.capacitance)?;
        }

        Ok(JosephsonNodes {
            phase_node: phi_node,
        })
    }
}

/// Time-averaged DC voltage point on an RCSJ I-V or Shapiro-step curve.
#[derive(Clone, Copy, Debug)]
pub struct RcsjIvPoint {
    /// Applied DC bias current `I_dc`.
    pub bias_current: ElectricCurrent,
    /// Time-averaged DC voltage `<V> = phi_0 <d(phi)/dt>`.
    pub average_voltage: ElectricPotential,
    /// Final phase `phi(t_end)` (radians).
    pub final_phase_rad: f64,
}

/// Simulate the time-averaged DC voltage of a current-biased RCSJ junction driven by
/// `I(t) = I_dc + I_rf * sin(2 pi f_rf t)` via 4th-order Runge–Kutta integration of the
/// dimensionless Stewart–McCumber ODE:
/// `beta_C * phi'' + phi' + sin(phi) = i_dc + i_rf * sin(omega_rf * tau)`.
///
/// Works for both overdamped (`beta_C = 0`, exact analytic `V = R_N sqrt(I^2 - I_c^2)`) and
/// underdamped (`beta_C > 0`) junctions, capturing Shapiro steps at `V_n = n * Phi_0 * f_rf`.
pub fn simulate_rcsj_dc_voltage(
    jj: &JosephsonJunction,
    i_dc: ElectricCurrent,
    i_rf: ElectricCurrent,
    f_rf: Frequency,
    duration: Time,
    dt: Time,
) -> Result<RcsjIvPoint, QuantumError> {
    let ic = jj.spec().critical_current.into_base();
    let rn = jj.spec().shunt_resistance.into_base();
    let cj = jj.spec().capacitance.into_base();
    let idc = i_dc.into_base();
    let irf = i_rf.into_base();
    let frf = f_rf.into_base();
    let t_end = duration.into_base();
    let h = dt.into_base();
    if !(rn.is_finite()
        && idc.is_finite()
        && irf.is_finite()
        && frf.is_finite()
        && frf >= 0.0
        && t_end.is_finite()
        && t_end > 0.0
        && h.is_finite()
        && h > 0.0
        && h < t_end)
    {
        return Err(QuantumError::InvalidSimulation);
    }

    let steps = (t_end / h).ceil() as usize;
    let h = t_end / steps as f64;
    let discard = steps / 3; // discard initial transient before averaging
    let w_rf = TAU * frf;

    let mut phi = 0.0_f64;
    let mut v = 0.0_f64; // V = phi_0 * d(phi)/dt
    let mut phi_start = 0.0_f64;

    if cj == 0.0 {
        // First-order overdamped RCSJ: phi_0 d(phi)/dt = R_N (I(t) - I_c sin(phi))
        let f_rhs = |t: f64, ph: f64| -> f64 {
            let i_t = idc + irf * (w_rf * t).sin();
            (rn / PHI_0_BAR_WB) * (i_t - ic * ph.sin())
        };
        for step in 0..steps {
            if step == discard {
                phi_start = phi;
            }
            let t = step as f64 * h;
            let k1 = f_rhs(t, phi);
            let k2 = f_rhs(t + 0.5 * h, phi + 0.5 * h * k1);
            let k3 = f_rhs(t + 0.5 * h, phi + 0.5 * h * k2);
            let k4 = f_rhs(t + h, phi + h * k3);
            phi += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
    } else {
        // Second-order RCSJ:
        // d(phi)/dt = v / phi_0
        // dv/dt = (I(t) - I_c sin(phi) - v / R_N) / C_J
        let deriv = |t: f64, ph: f64, volt: f64| -> (f64, f64) {
            let i_t = idc + irf * (w_rf * t).sin();
            (volt / PHI_0_BAR_WB, (i_t - ic * ph.sin() - volt / rn) / cj)
        };
        for step in 0..steps {
            if step == discard {
                phi_start = phi;
            }
            let t = step as f64 * h;
            let (kp1, kv1) = deriv(t, phi, v);
            let (kp2, kv2) = deriv(t + 0.5 * h, phi + 0.5 * h * kp1, v + 0.5 * h * kv1);
            let (kp3, kv3) = deriv(t + 0.5 * h, phi + 0.5 * h * kp2, v + 0.5 * h * kv2);
            let (kp4, kv4) = deriv(t + h, phi + h * kp3, v + h * kv3);
            phi += (h / 6.0) * (kp1 + 2.0 * kp2 + 2.0 * kp3 + kp4);
            v += (h / 6.0) * (kv1 + 2.0 * kv2 + 2.0 * kv3 + kv4);
        }
    }

    let avg_time = (steps - discard) as f64 * h;
    let avg_v = PHI_0_BAR_WB * (phi - phi_start) / avg_time;
    Ok(RcsjIvPoint {
        bias_current: i_dc,
        average_voltage: ElectricPotential::from_base(avg_v),
        final_phase_rad: phi,
    })
}

/// Parameters of a two-junction DC SQUID loop with external magnetic flux bias.
#[derive(Clone, Copy, Debug)]
pub struct SquidSpec {
    /// Left branch Josephson junction.
    pub junction_1: JosephsonJunction,
    /// Right branch Josephson junction.
    pub junction_2: JosephsonJunction,
    /// Total superconducting loop geometric inductance `L_loop >= 0` (split `L_loop / 2` per arm).
    pub loop_inductance: Inductance,
    /// External applied magnetic flux `Phi_ext` threading the SQUID loop.
    pub external_flux: MagneticFlux,
}

/// Validated DC SQUID with exact fluxoid quantization `phi_2 - phi_1 = 2 pi (Phi_ext + (L_loop / 2) (I_1 - I_2)) / Phi_0`.
#[derive(Clone, Copy, Debug)]
pub struct DcSquid(SquidSpec);

impl DcSquid {
    /// Validate SQUID specification.
    pub fn new(spec: SquidSpec) -> Result<Self, QuantumError> {
        let l = spec.loop_inductance.into_base();
        let phi_ext = spec.external_flux.into_base();
        if !(l.is_finite() && l >= 0.0 && phi_ext.is_finite()) {
            return Err(QuantumError::InvalidParameter);
        }
        Ok(Self(spec))
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &SquidSpec {
        &self.0
    }

    /// Normalized external flux `Phi_ext / Phi_0`.
    #[must_use]
    pub fn normalized_flux(&self) -> Dimensionless {
        Dimensionless::from_base(self.0.external_flux.into_base() / PHI_0_WB)
    }

    /// Inductive screening parameter `beta_L = L_loop * (I_{c1} + I_{c2}) / Phi_0`.
    #[must_use]
    pub fn screening_beta_l(&self) -> Dimensionless {
        let ic_sum = self.0.junction_1.spec().critical_current.into_base()
            + self.0.junction_2.spec().critical_current.into_base();
        Dimensionless::from_base(self.0.loop_inductance.into_base() * ic_sum / PHI_0_WB)
    }

    /// Effective critical current `I_c(Phi_ext)` under exact fluxoid quantization.
    ///
    /// For `L_loop = 0`, evaluates the exact closed form
    /// `I_c = sqrt((I_{c1} - I_{c2})^2 + 4 I_{c1} I_{c2} cos^2(pi Phi_ext / Phi_0))`.
    /// For `L_loop > 0`, maximizes `I_{c1} sin(phi_1) + I_{c2} sin(phi_2)` over `phi_1` subject to
    /// `phi_2 - phi_1 = 2 pi Phi_ext / Phi_0 + (pi L_loop / Phi_0) * (I_{c1} sin(phi_1) - I_{c2} sin(phi_2))`
    /// (consistent with Faraday's law `V_2 - V_1 = L_1 dI_1/dt - L_2 dI_2/dt` and diamagnetic screening).
    #[must_use]
    pub fn effective_critical_current(&self) -> ElectricCurrent {
        let ic1 = self.0.junction_1.spec().critical_current.into_base();
        let ic2 = self.0.junction_2.spec().critical_current.into_base();
        let l = self.0.loop_inductance.into_base();
        // Critical current is strictly Phi_0-periodic in external flux; reduce via exact IEEE-754
        // remainder modulo Phi_0 before trig/phase arithmetic so arbitrarily large |Phi_ext|
        // retains full precision.
        let f_ext = self.0.external_flux.into_base().rem_euclid(PHI_0_WB) / PHI_0_WB;

        if l == 0.0 {
            let c = (PI * f_ext).cos();
            let ic = ((ic1 - ic2).powi(2) + 4.0 * ic1 * ic2 * c * c).sqrt();
            return ElectricCurrent::from_base(ic);
        }

        // Exact closed-form fluxoid reduction via u = (phi_1 + phi_2)/2, v = (phi_2 - phi_1)/2:
        // Fluxoid quantization: 2 v = phi_e + c * (I_1 - I_2), c = pi L / Phi_0,
        // where I_1 - I_2 = (I_c1 - I_c2) cos(v) sin(u) - (I_c1 + I_c2) sin(v) cos(u).
        // For every feasible v, u solves A(v) sin(u) - B(v) cos(u) = (2 v - phi_e) / c in closed form!
        let phi_e = TAU * f_ext;
        let coeff = PI * l / PHI_0_WB;
        let i_max = ic1 + ic2;
        let v_lo = 0.5 * (phi_e - coeff * i_max);
        let v_hi = 0.5 * (phi_e + coeff * i_max);
        // The peak current occurs near sin(phi_1) = sin(phi_2) = 1 where I_1 - I_2 = ic1 - ic2,
        // i.e. v_center = 0.5 * (phi_e + coeff * (ic1 - ic2)). Since (I_1, I_2) is pi-periodic in
        // v, clamping the search window to +/- 2*pi around v_center captures the global maximum
        // while keeping fixed sample resolution at arbitrarily large beta_L.
        let v_center = 0.5 * (phi_e + coeff * (ic1 - ic2));
        let search_lo = v_lo.max(v_center - 2.0 * PI);
        let search_hi = v_hi.min(v_center + 2.0 * PI);

        let eval_v = |v: f64| -> Option<f64> {
            let a_v = (ic1 - ic2) * v.cos();
            let b_v = (ic1 + ic2) * v.sin();
            let m = a_v.hypot(b_v);
            let r = (2.0 * v - phi_e) / coeff;
            if m <= 1e-14 * i_max {
                return ((2.0 * v - phi_e).abs() <= 1e-12 * (1.0 + phi_e.abs())).then_some(i_max);
            }
            let ratio = r / m;
            if ratio.abs() > 1.0 + 1e-12 {
                return None;
            }
            let ratio = ratio.clamp(-1.0, 1.0);
            let alpha = b_v.atan2(a_v);
            let asin_r = ratio.asin();
            let u1 = alpha + asin_r;
            let u2 = alpha + PI - asin_r;
            let i_of = |u: f64| ic1 * (u - v).sin() + ic2 * (u + v).sin();
            Some(i_of(u1).max(i_of(u2)))
        };

        let samples = 2000;
        let mut best_v = 0.5 * (search_lo + search_hi);
        let mut best_i = 0.0_f64;
        for k in 0..=samples {
            let v = search_lo + (search_hi - search_lo) * (k as f64 / samples as f64);
            if let Some(cur) = eval_v(v)
                && cur > best_i
            {
                best_i = cur;
                best_v = v;
            }
        }
        // Golden-section refinement around best_v.
        let step = (search_hi - search_lo) / samples as f64;
        let mut a = (best_v - step).max(search_lo);
        let mut b = (best_v + step).min(search_hi);
        let gr = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..50 {
            let c1 = b - gr * (b - a);
            let c2 = a + gr * (b - a);
            let f1 = eval_v(c1).unwrap_or(f64::NEG_INFINITY);
            let f2 = eval_v(c2).unwrap_or(f64::NEG_INFINITY);
            if f1 < f2 {
                a = c1;
            } else {
                b = c2;
            }
        }
        let refined = eval_v(0.5 * (a + b)).unwrap_or(best_i);
        ElectricCurrent::from_base(best_i.max(refined).max(0.0))
    }

    /// Zero-bias tunable effective Josephson inductance `L_J,eff(Phi_ext) = phi_0 / I_c(Phi_ext)`
    /// (for zero loop inductance, or `L_loop / 4 + phi_0 / I_c(Phi_ext)` including parallel arm inductance).
    #[must_use]
    pub fn effective_inductance(&self) -> Inductance {
        let ic_eff = self.effective_critical_current().into_base();
        let l_arm_par = 0.25 * self.0.loop_inductance.into_base();
        if ic_eff <= 0.0 {
            Inductance::from_base(f64::INFINITY)
        } else {
            Inductance::from_base(l_arm_par + PHI_0_BAR_WB / ic_eff)
        }
    }

    /// Stamp a flux-biased DC SQUID between `[pos, neg]` in a [`NonlinearCircuit`].
    ///
    /// When `L_loop == 0`, stamps a single phase state `phi_1` with exact fluxoid-quantized
    /// second branch `I_2 = I_{c2} sin(phi_1 + 2 pi Phi_ext / Phi_0)` plus parallel shunts.
    /// When `L_loop > 0`, splits into two arms with arm inductors `L_loop / 2` and stamps both
    /// RCSJ junctions with the applied flux phase offset `2 pi Phi_ext / Phi_0`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<JosephsonNodes, NonlinearError> {
        // Reduce external flux modulo Phi_0 via exact IEEE-754 remainder so macroscopic
        // |Phi_ext| preserves full phase and Jacobian precision inside sin(phi + phi_ext).
        let f_ext = self.0.external_flux.into_base().rem_euclid(PHI_0_WB) / PHI_0_WB;
        let phi_ext_rad = TAU * f_ext;
        let l_loop = self.0.loop_inductance.into_base();

        if l_loop == 0.0 {
            let phi_node = format!("{name}_phi");
            let c_phi = 1e-12;
            let g_phi = c_phi / PHI_0_BAR_WB;
            circuit.add_capacitor(
                &format!("{name}_Cphi"),
                [&phi_node, "0"],
                Capacitance::from_base(c_phi),
            )?;
            circuit.add_vccs(
                &format!("{name}_Gphi"),
                ["0", &phi_node],
                [pos, neg],
                ElectricConductance::from_base(g_phi),
            )?;
            let ic1 = self.0.junction_1.spec().critical_current.into_base();
            let ic2 = self.0.junction_2.spec().critical_current.into_base();
            let expr_str = format!(
                "{ic1:.17e} * sin(V({phi_node})) + {ic2:.17e} * sin(V({phi_node}) + ({phi_ext_rad:.17e}))"
            );
            let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
            circuit.behavioral_current(&format!("{name}_Bsq"), [pos, neg], expr)?;

            let c_tot = self.0.junction_1.spec().capacitance.into_base()
                + self.0.junction_2.spec().capacitance.into_base();
            if c_tot > 0.0 {
                circuit.add_capacitor(
                    &format!("{name}_Cj"),
                    [pos, neg],
                    Capacitance::from_base(c_tot),
                )?;
            }
            let g_tot = self
                .0
                .junction_1
                .spec()
                .shunt_resistance
                .into_base()
                .recip()
                + self
                    .0
                    .junction_2
                    .spec()
                    .shunt_resistance
                    .into_base()
                    .recip();
            if g_tot > 0.0 && g_tot.is_finite() {
                circuit.add_resistor(
                    &format!("{name}_Rn"),
                    [pos, neg],
                    ElectricalImpedance::from_base(g_tot.recip()),
                )?;
            }
            Ok(JosephsonNodes {
                phase_node: phi_node,
            })
        } else {
            // Finite loop inductance: two arms each with a 0 V current-sense source and L_loop / 2
            // in series with J1 and J2. J1 owns the single loop phase state `phi_1`, while J2's
            // gauge-invariant phase is enforced algebraically via exact fluxoid quantization:
            //   phi_2 = phi_1 + phi_ext + (L_loop / (2 phi_0)) * (I_1 - I_2).
            // Because d(phi_2)/dt = d(phi_1)/dt + (L_1 dI_1/dt - L_2 dI_2/dt)/phi_0 = V(arm2, neg)/phi_0,
            // this is non-singular at DC and exact across DC, AC, transient, and harmonic balance!
            let s1_mid = format!("{name}_s1");
            let s2_mid = format!("{name}_s2");
            let arm1 = format!("{name}_arm1");
            let arm2 = format!("{name}_arm2");
            let i1_node = format!("{name}_i1");
            let i2_node = format!("{name}_i2");
            let half_l = Inductance::from_base(0.5 * l_loop);

            let sense_1 = circuit.add_voltage_source(
                &format!("{name}_Vs1"),
                [pos, &s1_mid],
                ElectricPotential::from_base(0.0),
            )?;
            let sense_2 = circuit.add_voltage_source(
                &format!("{name}_Vs2"),
                [pos, &s2_mid],
                ElectricPotential::from_base(0.0),
            )?;
            circuit.add_inductor(&format!("{name}_L1"), [&s1_mid, &arm1], half_l)?;
            circuit.add_inductor(&format!("{name}_L2"), [&s2_mid, &arm2], half_l)?;

            // Mirror I_1, I_2 onto noiseless 1 Ω `#load` nodes so V(i1_node) = I_1, V(i2_node) = I_2.
            circuit.add_cccs(
                &format!("{name}_Fi1"),
                ["0", &i1_node],
                sense_1,
                Dimensionless::from_base(1.0),
            )?;
            circuit.add_resistor(
                &format!("{name}_ri1#load"),
                [&i1_node, "0"],
                ElectricalImpedance::from_base(1.0),
            )?;
            circuit.add_cccs(
                &format!("{name}_Fi2"),
                ["0", &i2_node],
                sense_2,
                Dimensionless::from_base(1.0),
            )?;
            circuit.add_resistor(
                &format!("{name}_ri2#load"),
                [&i2_node, "0"],
                ElectricalImpedance::from_base(1.0),
            )?;

            let j1 = self
                .0
                .junction_1
                .stamp(circuit, &format!("{name}_J1"), [&arm1, neg])?;

            let ic2 = self.0.junction_2.spec().critical_current.into_base();
            let k_flux = (0.5 * l_loop) / PHI_0_BAR_WB;
            let expr_str = format!(
                "{ic2:.17e} * sin(V({phi1}) + ({phi_ext_rad:.17e}) + ({k_flux:.17e}) * (V({i1_node}) - V({i2_node})))",
                phi1 = j1.phase_node
            );
            let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
            circuit.behavioral_current(&format!("{name}_J2_Bj"), [&arm2, neg], expr)?;
            if self
                .0
                .junction_2
                .spec()
                .shunt_resistance
                .into_base()
                .is_finite()
            {
                circuit.add_resistor(
                    &format!("{name}_J2_Rn"),
                    [&arm2, neg],
                    self.0.junction_2.spec().shunt_resistance,
                )?;
            }
            if self.0.junction_2.spec().capacitance.into_base() > 0.0 {
                circuit.add_capacitor(
                    &format!("{name}_J2_Cj"),
                    [&arm2, neg],
                    self.0.junction_2.spec().capacitance,
                )?;
            }
            Ok(j1)
        }
    }
}

/// Nonlinear superconducting kinetic inductor with Ginzburg–Landau current dependence
/// `L_diff(I) = L_0 * (1 + (I / I_*)^2)` and magnetic flux `Phi(I) = L_0 * (I + I^3 / (3 I_*^2))`.
#[derive(Clone, Copy, Debug)]
pub struct KineticInductor {
    /// Zero-current inductance `L_0 > 0`.
    pub zero_current_inductance: Inductance,
    /// Characteristic nonlinear scale current `I_* > 0` (typically on the order of the depairing current).
    pub scale_current: ElectricCurrent,
}

impl KineticInductor {
    /// Validate kinetic inductor parameters.
    pub fn new(
        zero_current_inductance: Inductance,
        scale_current: ElectricCurrent,
    ) -> Result<Self, QuantumError> {
        let l0 = zero_current_inductance.into_base();
        let i_star = scale_current.into_base();
        if !(l0.is_finite() && l0 > 0.0 && i_star.is_finite() && i_star > 0.0) {
            return Err(QuantumError::InvalidParameter);
        }
        Ok(Self {
            zero_current_inductance,
            scale_current,
        })
    }

    /// Magnetic flux linkage `Phi(I) = L_0 * (I + I^3 / (3 I_*^2))`.
    #[must_use]
    pub fn flux(&self, current: ElectricCurrent) -> MagneticFlux {
        let l0 = self.zero_current_inductance.into_base();
        let i = current.into_base();
        let r = i / self.scale_current.into_base();
        MagneticFlux::from_base(l0 * i * (1.0 + r * r / 3.0))
    }

    /// Small-signal differential inductance `L_diff(I) = dPhi / dI = L_0 * (1 + (I / I_*)^2)`.
    #[must_use]
    pub fn differential_inductance(&self, current: ElectricCurrent) -> Inductance {
        let l0 = self.zero_current_inductance.into_base();
        let r = current.into_base() / self.scale_current.into_base();
        Inductance::from_base(l0 * (1.0 + r * r))
    }

    /// Stamp this nonlinear kinetic inductor between `[pos, neg]` in a [`NonlinearCircuit`].
    ///
    /// Uses an exact flux-differentiator branch enforcing `V(pos, neg) = d/dt [L_0 (I + I^3 / (3 I_*^2))]`
    /// with zero DC drop, exact small-signal AC inductance `L_diff(I_dc)`, and exact cubic 3rd-harmonic
    /// generation in transient and harmonic-balance analyses.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let mid = format!("{name}_mid");
        let i_node = format!("{name}_i");
        let phi_node = format!("{name}_phi");
        let phis_node = format!("{name}_phis");

        // 1. Sense branch current I(pos -> mid) via 0 V source.
        let sense_i = circuit.add_voltage_source(
            &format!("{name}_Vsi"),
            [pos, &mid],
            ElectricPotential::from_base(0.0),
        )?;
        // 2. Mirror I into `i_node` across a noiseless 1 Ω auxiliary resistor so V(i_node) = I.
        circuit.add_cccs(
            &format!("{name}_Fi"),
            ["0", &i_node],
            sense_i,
            Dimensionless::from_base(1.0),
        )?;
        circuit.add_resistor(
            &format!("{name}_ri#load"),
            [&i_node, "0"],
            ElectricalImpedance::from_base(1.0),
        )?;
        // 3. Normalized flux V(phi) = I + I^3 / (3 I_*^2).
        let inv_3is2 = 1.0 / (3.0 * self.scale_current.into_base().powi(2));
        let phi_expr_str =
            format!("V({i_node}) + {inv_3is2:.17e} * V({i_node}) * V({i_node}) * V({i_node})");
        let phi_expr = BehavioralExpr::parse(&phi_expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Bphi"), [&phi_node, "0"], phi_expr)?;
        // 4. Differentiate flux: C = L_0 from `phi_node` to `phis_node`, 0 V sense to ground ->
        //    I(Vs_phi) = L_0 * d(V_phi)/dt = dPhi(I)/dt.
        circuit.add_capacitor(
            &format!("{name}_Cl0"),
            [&phi_node, &phis_node],
            Capacitance::from_base(self.zero_current_inductance.into_base()),
        )?;
        let sense_phi = circuit.add_voltage_source(
            &format!("{name}_Vsphi"),
            [&phis_node, "0"],
            ElectricPotential::from_base(0.0),
        )?;
        // 5. Apply V(mid, neg) = 1 Ω * I(Vs_phi) = dPhi(I)/dt.
        circuit.add_ccvs(
            &format!("{name}_Hv"),
            [&mid, neg],
            sense_phi,
            ElectricalImpedance::from_base(1.0),
        )?;
        Ok(())
    }
}
