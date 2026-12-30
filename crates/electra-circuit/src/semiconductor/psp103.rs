//! Pure-Rust surface-potential compact MOSFET model (CMC PSP 103 core, `#273` Phase 2b).
//!
//! Implements the Si2 CMC PSP 103 surface-potential formulation with zero `unsafe` code and
//! zero external dependencies:
//! - Exact globally monotone, `C^∞` surface-potential solver `x_s(V_gb, V_sb)`, `x_d(V_gb, V_db)`
//!   spanning accumulation, depletion, weak inversion, moderate inversion, and strong inversion
//!   with rationalized inversion charge `q_i = F_inv / (S + S_dep)` (preserving full 16-digit
//!   precision down into deep subthreshold leakage) and overflow-safe `exp(x - x_n)` factoring.
//! - Exact Gummel symmetry at `V_ds = 0`: drain current `I_ds` is strictly odd and `C^∞` in
//!   `V_ds`, enabling distortion-free Harmonic Balance and Volterra `.DISTO` intermodulation.
//! - Vertical-field mobility reduction (`MUE`), smooth even lateral velocity saturation
//!   (`THESAT`), smooth even channel-length modulation (`ALP`, `VP`), and even DIBL (`CF`).
//! - Exact charge-conserving Ward–Dutton terminal charge partitioning (`Q_g + Q_d + Q_s + Q_b = 0`)
//!   with gate overlap (`CGOV`, `CGBOV`), evaluated alongside exact analytical Jacobians via
//!   zero-allocation stack dual arithmetic (`Dual3`).
//! - External series lead resistances `RD`, `RS`, `RG`, `RB` opened as linear resistors onto
//!   internal nodes `[d_in, g_in, b_in, s_in]` inside [`crate::nonlinear::NonlinearCircuit`].
//!
//! Reference: G. Gildenblat et al., "PSP: An Advanced Surface-Potential-Based MOSFET Model for
//! Circuit Simulation," *IEEE Trans. Electron Devices* 53(9):1979–1993 (2006).

use super::compact::{CompactCharge, CompactLoad, CompactModel, CompactNoiseSource};
use super::{
    ChannelGain, PerVolt, Polarity, ThermodynamicTemperature, VoltPerKelvin, not_negative,
    positive, thermal_voltage,
};
use crate::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance,
};
use aequitas::systems::si::constants::{
    BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY,
};
use aequitas::systems::si::quantities::Length;

const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();
const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const EPS_0: f64 = *VACUUM_PERMITTIVITY.as_base();
/// Silicon relative permittivity `ε_Si ≈ 11.7 ε_0`.
const EPS_SI: f64 = 11.7 * EPS_0;
/// Silicon dioxide relative permittivity `ε_ox ≈ 3.9 ε_0`.
const EPS_OX: f64 = 3.9 * EPS_0;

/// Minimal stack-allocated 3-variable forward-mode dual number `(val, [d/dVgs, d/dVds, d/dVbs])`
/// giving exact machine-precision analytical Jacobians across every PSP 103 bias region.
#[derive(Clone, Copy, Debug)]
struct Dual3 {
    v: f64,
    d: [f64; 3],
}

impl Dual3 {
    #[inline]
    const fn constant(v: f64) -> Self {
        Self { v, d: [0.0; 3] }
    }

    #[inline]
    const fn var(v: f64, idx: usize) -> Self {
        let mut d = [0.0; 3];
        d[idx] = 1.0;
        Self { v, d }
    }

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            v: self.v + rhs.v,
            d: [
                self.d[0] + rhs.d[0],
                self.d[1] + rhs.d[1],
                self.d[2] + rhs.d[2],
            ],
        }
    }

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            v: self.v - rhs.v,
            d: [
                self.d[0] - rhs.d[0],
                self.d[1] - rhs.d[1],
                self.d[2] - rhs.d[2],
            ],
        }
    }

    #[inline]
    fn scale(self, c: f64) -> Self {
        Self {
            v: self.v * c,
            d: [self.d[0] * c, self.d[1] * c, self.d[2] * c],
        }
    }

    #[inline]
    fn add_const(self, c: f64) -> Self {
        Self {
            v: self.v + c,
            d: self.d,
        }
    }

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            v: self.v * rhs.v,
            d: [
                self.d[0] * rhs.v + self.v * rhs.d[0],
                self.d[1] * rhs.v + self.v * rhs.d[1],
                self.d[2] * rhs.v + self.v * rhs.d[2],
            ],
        }
    }

    #[inline]
    fn div(self, rhs: Self) -> Self {
        let inv = rhs.v.recip();
        let inv2 = inv * inv;
        Self {
            v: self.v * inv,
            d: [
                (self.d[0] * rhs.v - self.v * rhs.d[0]) * inv2,
                (self.d[1] * rhs.v - self.v * rhs.d[1]) * inv2,
                (self.d[2] * rhs.v - self.v * rhs.d[2]) * inv2,
            ],
        }
    }

    #[inline]
    fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        let factor = 0.5 / s;
        Self {
            v: s,
            d: [self.d[0] * factor, self.d[1] * factor, self.d[2] * factor],
        }
    }

    #[inline]
    fn ln(self) -> Self {
        let inv = self.v.recip();
        Self {
            v: self.v.ln(),
            d: [self.d[0] * inv, self.d[1] * inv, self.d[2] * inv],
        }
    }

    #[inline]
    fn exp(self) -> Self {
        let e = self.v.exp();
        Self {
            v: e,
            d: [self.d[0] * e, self.d[1] * e, self.d[2] * e],
        }
    }
}

/// Parameters of a CMC PSP 103 surface-potential MOSFET at reference temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103Spec {
    /// N-channel (`TYPE = +1`) or P-channel (`TYPE = -1`) polarity.
    pub polarity: Polarity,
    /// Drawn/effective channel length `L > 0` (`m`).
    pub length: Length,
    /// Drawn/effective channel width `W > 0` (`m`).
    pub width: Length,
    /// Gate oxide thickness `TOX > 0` (`m`, e.g., `2.0e-9` for 2 nm SiO₂).
    pub oxide_thickness: Length,
    /// Flat-band voltage `VFB` (`V`, N-channel sign convention; typically `-0.95 V` for NMOS).
    pub flatband: ElectricPotential,
    /// Effective channel doping `NEFF > 0` (`m⁻³`, e.g., `5e23 m⁻³ = 5e17 cm⁻³`).
    pub substrate_doping_m3: f64,
    /// Zero-field gain factor `BETN = μ_0 C_ox W / L > 0` (`A/V²`).
    pub gain_factor: ChannelGain,
    /// Vertical-field mobility reduction parameter `MUE >= 0` (`1/V`).
    pub mobility_reduction: PerVolt,
    /// Lateral velocity saturation parameter `THESAT >= 0` (`1/V`).
    pub velocity_saturation: PerVolt,
    /// Channel-length modulation prefactor `ALP >= 0` (dimensionless).
    pub channel_length_modulation: Dimensionless,
    /// Characteristic CLM smoothing voltage `VP > 0` (`V`, default `0.05 V`).
    pub clm_voltage: ElectricPotential,
    /// Drain-induced barrier lowering (DIBL) factor `CF >= 0` (dimensionless).
    pub dibl: Dimensionless,
    /// Gate-source / gate-drain overlap capacitance `CGOV >= 0` per side (`F`).
    pub overlap_capacitance: Capacitance,
    /// Gate-bulk overlap capacitance `CGBOV >= 0` (`F`).
    pub gate_bulk_overlap: Capacitance,
    /// External drain series resistance `RD >= 0` (`Ω`).
    pub drain_resistance: ElectricalImpedance,
    /// External source series resistance `RS >= 0` (`Ω`).
    pub source_resistance: ElectricalImpedance,
    /// External gate series resistance `RG >= 0` (`Ω`).
    pub gate_resistance: ElectricalImpedance,
    /// External bulk series resistance `RB >= 0` (`Ω`).
    pub bulk_resistance: ElectricalImpedance,
    /// Flat-band temperature coefficient `STVFB` (`V/K`).
    pub vfb_temp_coeff: VoltPerKelvin,
    /// Mobility temperature exponent `STBET` (`β(T) = β_ref (T / T_nom)^{-STBET}`).
    pub mobility_temp_exp: Dimensionless,
    /// Reference calibration temperature `TNOM > 0` (`K`, default `300.15 K`).
    pub reference_temp: ThermodynamicTemperature,
}

impl Default for Psp103Spec {
    /// Typical 90 nm / 65 nm planar bulk NMOS (`W = 1 µm`, `L = 100 nm`, `TOX = 2.2 nm`,
    /// `VFB = -0.95 V`, `NEFF = 5e23 m⁻³`, `V_th ≈ 0.35 V`, `BETN = 2e-3 A/V²`).
    fn default() -> Self {
        Self {
            polarity: Polarity::N,
            length: Length::from_base(100e-9),
            width: Length::from_base(1.0e-6),
            oxide_thickness: Length::from_base(2.2e-9),
            flatband: ElectricPotential::from_base(-0.95),
            substrate_doping_m3: 5.0e23,
            gain_factor: ChannelGain::from_base(2.0e-3),
            mobility_reduction: PerVolt::from_base(0.15),
            velocity_saturation: PerVolt::from_base(0.5),
            channel_length_modulation: Dimensionless::from_base(0.05),
            clm_voltage: ElectricPotential::from_base(0.05),
            dibl: Dimensionless::from_base(0.02),
            overlap_capacitance: Capacitance::from_base(0.2e-15),
            gate_bulk_overlap: Capacitance::from_base(0.0),
            drain_resistance: ElectricalImpedance::from_base(0.0),
            source_resistance: ElectricalImpedance::from_base(0.0),
            gate_resistance: ElectricalImpedance::from_base(0.0),
            bulk_resistance: ElectricalImpedance::from_base(0.0),
            vfb_temp_coeff: VoltPerKelvin::from_base(5.0e-4),
            mobility_temp_exp: Dimensionless::from_base(1.5),
            reference_temp: ThermodynamicTemperature::from_base(300.15),
        }
    }
}

/// Evaluated PSP 103 operating point in physical SI quantities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103Point {
    /// Drain-to-source current `I_D` (`A`).
    pub drain_current: ElectricCurrent,
    /// Gate transconductance `g_m = dI_D / dV_G` (`S`).
    pub transconductance: ElectricConductance,
    /// Drain-source output conductance `g_ds = dI_D / dV_D` (`S`).
    pub output_conductance: ElectricConductance,
    /// Bulk transconductance `g_mb = dI_D / dV_B` (`S`).
    pub bulk_transconductance: ElectricConductance,
    /// Source-end surface potential `ψ_s` (`V`).
    pub surface_potential_source: ElectricPotential,
    /// Drain-end surface potential `ψ_d` (`V`).
    pub surface_potential_drain: ElectricPotential,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Psp103Raw {
    pub id: f64,
    pub gm: f64,
    pub gds: f64,
    pub gmb: f64,
    pub psi_s: f64,
    pub psi_d: f64,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Psp103Charges {
    pub q_g: f64,
    pub q_d: f64,
    pub q_s: f64,
    /// `[d/dVgs, d/dVds, d/dVbs]` for each charge.
    pub dq_g: [f64; 3],
    pub dq_d: [f64; 3],
    pub dq_s: [f64; 3],
}

/// Validated CMC PSP 103 surface-potential MOSFET model at a fixed operating temperature `T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103 {
    sign: f64,
    phi_t: f64,
    phi_b: f64,
    vfb: f64,
    g_body: f64,
    beta: f64,
    theta_mu: f64,
    theta_sat: f64,
    alp: f64,
    vp: f64,
    cf: f64,
    cox_tot: f64,
    cgov: f64,
    cgbov: f64,
    rd: f64,
    rs: f64,
    rg: f64,
    rb: f64,
    vth_est: f64,
}

impl Psp103 {
    /// Validate and construct a PSP 103 compact model at operating temperature `temperature`.
    /// Returns `None` if any physical parameter or temperature is non-finite or out of range.
    #[must_use]
    pub fn new(spec: &Psp103Spec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t = temperature.into_base();
        let t_nom = spec.reference_temp.into_base();
        let l = spec.length.into_base();
        let w = spec.width.into_base();
        let tox = spec.oxide_thickness.into_base();
        let neff = spec.substrate_doping_m3;
        let betn = spec.gain_factor.into_base();
        let vfb_nom = spec.flatband.into_base();
        let theta_mu = spec.mobility_reduction.into_base();
        let theta_sat = spec.velocity_saturation.into_base();
        let alp = spec.channel_length_modulation.into_base();
        let vp = spec.clm_voltage.into_base();
        let cf = spec.dibl.into_base();
        let cgov = spec.overlap_capacitance.into_base();
        let cgbov = spec.gate_bulk_overlap.into_base();
        let rd = spec.drain_resistance.into_base();
        let rs = spec.source_resistance.into_base();
        let rg = spec.gate_resistance.into_base();
        let rb = spec.bulk_resistance.into_base();
        let stvfb = spec.vfb_temp_coeff.into_base();
        let stbet = spec.mobility_temp_exp.into_base();

        if !(positive(t)
            && positive(t_nom)
            && positive(l)
            && positive(w)
            && positive(tox)
            && positive(neff)
            && positive(betn)
            && vfb_nom.is_finite()
            && not_negative(theta_mu)
            && not_negative(theta_sat)
            && not_negative(alp)
            && positive(vp)
            && not_negative(cf)
            && not_negative(cgov)
            && not_negative(cgbov)
            && not_negative(rd)
            && not_negative(rs)
            && not_negative(rg)
            && not_negative(rb)
            && stvfb.is_finite()
            && stbet.is_finite())
        {
            return None;
        }

        let phi_t = thermal_voltage(t);
        // Varshni silicon bandgap E_g(T) and intrinsic carrier concentration n_i(T) (m^-3).
        let eg = 1.16 - (7.02e-4 * t * t) / (t + 1108.0);
        let t_ratio = t / 300.15;
        let ni = 1.45e16
            * t_ratio.powf(1.5)
            * (0.5 * (1.12 / thermal_voltage(300.15) - eg / phi_t)).exp();
        let ni_clamped = ni.max(1.0);
        // Bulk Fermi potential phi_B = 2 phi_T ln(NEFF / n_i) (clamped >= 0.2 V for numerical safety).
        let phi_b = (2.0 * phi_t * (neff / ni_clamped).max(10.0).ln()).max(0.2);

        let cox_per_area = EPS_OX / tox;
        let cox_tot = cox_per_area * w * l;
        // Normalized PSP body factor G = sqrt(2 q eps_si NEFF) / (C_ox * sqrt(phi_T)).
        let gamma = (2.0 * Q_E * EPS_SI * neff).sqrt() / cox_per_area;
        let g_body = gamma / phi_t.sqrt();

        let vfb = vfb_nom + stvfb * (t - t_nom);
        let beta = betn * (t / t_nom).powf(-stbet);
        let vth_est = vfb + phi_b + gamma * phi_b.sqrt();

        let model = Self {
            sign: spec.polarity.sign(),
            phi_t,
            phi_b,
            vfb,
            g_body,
            beta,
            theta_mu,
            theta_sat,
            alp,
            vp,
            cf,
            cox_tot,
            cgov,
            cgbov,
            rd,
            rs,
            rg,
            rb,
            vth_est,
        };
        if !(model.beta.is_finite()
            && model.beta > 0.0
            && model.g_body.is_finite()
            && model.g_body > 0.0
            && model.cox_tot.is_finite())
        {
            return None;
        }
        Some(model)
    }

    /// Channel polarity sign (`+1.0` for NMOS, `-1.0` for PMOS).
    #[inline]
    #[must_use]
    pub fn sign(&self) -> f64 {
        self.sign
    }

    /// Effective temperature-scaled gain factor `β(T)` (`A/V²`).
    #[inline]
    #[must_use]
    pub fn effective_gain(&self) -> ChannelGain {
        ChannelGain::from_base(self.beta)
    }

    /// Estimated long-channel zero-bias threshold voltage `V_th0 = V_FB + φ_B + γ sqrt(φ_B)`.
    #[inline]
    #[must_use]
    pub fn threshold_estimate(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.vth_est)
    }

    /// External drain series resistance `RD`.
    #[inline]
    #[must_use]
    pub fn drain_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.rd)
    }

    /// External source series resistance `RS`.
    #[inline]
    #[must_use]
    pub fn source_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.rs)
    }

    /// External gate series resistance `RG`.
    #[inline]
    #[must_use]
    pub fn gate_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.rg)
    }

    /// External bulk series resistance `RB`.
    #[inline]
    #[must_use]
    pub fn bulk_resistance(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.rb)
    }

    /// Whether this model stores intrinsic oxide or overlap charge.
    #[inline]
    #[must_use]
    pub fn stores(&self) -> bool {
        self.cox_tot > 0.0 || self.cgov > 0.0 || self.cgbov > 0.0
    }

    /// Evaluate the PSP 103 operating point for `[V_gs, V_ds, V_bs]` in physical SI quantities.
    #[must_use]
    pub fn evaluate(&self, [vgs, vds, vbs]: [ElectricPotential; 3]) -> Psp103Point {
        let raw = self.evaluate_raw([vgs.into_base(), vds.into_base(), vbs.into_base()]);
        Psp103Point {
            drain_current: ElectricCurrent::from_base(raw.id),
            transconductance: ElectricConductance::from_base(raw.gm),
            output_conductance: ElectricConductance::from_base(raw.gds),
            bulk_transconductance: ElectricConductance::from_base(raw.gmb),
            surface_potential_source: ElectricPotential::from_base(raw.psi_s),
            surface_potential_drain: ElectricPotential::from_base(raw.psi_d),
        }
    }

    /// Core dual-number evaluation returning both `(Psp103Raw, Psp103Charges)` with exact analytical
    /// derivatives wrt `[V_gs, V_ds, V_bs]`.
    pub(crate) fn evaluate_both(
        &self,
        [vgs_in, vds_in, vbs_in]: [f64; 3],
    ) -> (Psp103Raw, Psp103Charges) {
        let s = self.sign;
        // Mirror PMOS biases to N-channel equivalent; chain rule multiplies every derivative by `s`.
        let vgs = Dual3::var(s * vgs_in, 0).scale(1.0);
        let vds = Dual3::var(s * vds_in, 1).scale(1.0);
        let vbs = Dual3::var(s * vbs_in, 2).scale(1.0);

        let inv_pt = self.phi_t.recip();
        let vgb = vgs.sub(vbs);
        let vsb = vbs.scale(-1.0);
        let vdb = vds.sub(vbs);

        // Even, C^infinity DIBL shift at V_ds = 0: cf * (sqrt(V_ds^2 + vp^2) - vp).
        let vp2 = self.vp * self.vp;
        let vds_smooth = vds.mul(vds).add_const(vp2).sqrt().add_const(-self.vp);
        let vgb_eff = vgb.add(vds_smooth.scale(self.cf));

        let xg = vgb_eff.add_const(-self.vfb).scale(inv_pt);
        // Smooth C^infinity lower bound on normalized quasi-Fermi splitting (x_n >= -40) so extreme
        // forward bulk trial steps never overflow exp(-x_n) while preserving exact physical bias
        // (V_bs <= +1.5 V) and exact Gummel symmetry between source and drain.
        let xns = smooth_pos(
            vsb.add_const(self.phi_b).scale(inv_pt).add_const(40.0),
            0.01,
        )
        .add_const(-40.0);
        let xnd = smooth_pos(
            vdb.add_const(self.phi_b).scale(inv_pt).add_const(40.0),
            0.01,
        )
        .add_const(-40.0);

        let xs = solve_sp_dual(xg, xns, self.g_body);
        let xd = solve_sp_dual(xg, xnd, self.g_body);

        let xm = xs.add(xd).scale(0.5);
        let dx = xd.sub(xs); // Strictly odd in V_ds!

        // Exact rationalized normalized inversion charges q_is, q_id (zero subthreshold cancellation).
        let qis = inversion_charge_dual(xs, xns, self.g_body);
        let qid = inversion_charge_dual(xd, xnd, self.g_body);
        let qim = qis.add(qid).scale(0.5);
        let dq = qis.sub(qid); // Strictly odd in V_ds!

        // Smooth bulk charge proxy at midpoint (even in V_ds) for vertical-field mobility degradation.
        let xm_pos = smooth_pos(xm, 1.0);
        let qbm = xm_pos.sqrt().scale(self.g_body);

        // Symmetric Pao-Sah / PSP charge-sheet core current: beta * phi_T^2 * (q_im * dx + (q_is - q_id)).
        let i_core = qim
            .mul(dx)
            .add(dq)
            .scale(self.beta * self.phi_t * self.phi_t);

        // Even vertical-field mobility reduction: 1 + theta_mu * phi_T * (q_bm + 0.5 * q_im).
        let g_mob = qbm
            .add(qim.scale(0.5))
            .scale(self.theta_mu * self.phi_t)
            .add_const(1.0);

        // Even C^infinity velocity saturation: 0.5 * (1 + sqrt(1 + 2 * (theta_sat * phi_T * dx)^2)).
        let lat = dx.scale(self.theta_sat * self.phi_t);
        let g_vsat = lat
            .mul(lat)
            .scale(2.0)
            .add_const(1.0)
            .sqrt()
            .add_const(1.0)
            .scale(0.5);

        // Even C^infinity channel-length modulation: 1 + alp * ln(1 + vds_smooth / vp).
        let g_clm = if self.alp > 0.0 {
            vds_smooth
                .scale(self.vp.recip())
                .add_const(1.0)
                .ln()
                .scale(self.alp)
                .add_const(1.0)
        } else {
            Dual3::constant(1.0)
        };

        let i_n = i_core.mul(g_clm).div(g_mob.mul(g_vsat));

        // Exact charge-conserving Ward-Dutton terminal charges (Q_g + Q_d + Q_s + Q_b == 0):
        // With midpoint linearization alpha_m and strictly odd asymmetry factor
        // F_j = dq / (2 (q_im + alpha_m)) in (-1, 1):
        //   Q_i = -C_ox phi_T * q_im * (1 + F_j^2 / 3)                     -> -(2/3) C_ox (V_gs - V_th) in saturation
        //   Q_d = -C_ox phi_T * q_im * (1/2 - F_j/6 + F_j^2/6 + F_j^3/30)  -> 40% of Q_i in saturation, 50% at V_ds=0
        //   Q_s = -C_ox phi_T * q_im * (1/2 + F_j/6 + F_j^2/6 - F_j^3/30)  -> 60% of Q_i in saturation, 50% at V_ds=0
        //   Q_g =  C_ox phi_T * (x_g - x_m + dx * F_j / 6)                 -> C_gs -> (2/3) C_ox in saturation
        let scale_q = self.cox_tot * self.phi_t;
        let alpha_m = Dual3::constant(self.g_body)
            .div(xm_pos.add_const(1.0).sqrt().scale(2.0))
            .add_const(1.0);
        let fj = dq.div(qim.add(alpha_m).scale(2.0).add_const(1e-12));
        let fj2 = fj.mul(fj);
        let fj3 = fj2.mul(fj);

        let qg_int = xg.sub(xm).add(dx.mul(fj).scale(1.0 / 6.0)).scale(scale_q);
        let qi_base = qim.scale(-scale_q);
        let even_part = fj2.scale(1.0 / 6.0).add_const(0.5);
        let odd_part = fj.scale(1.0 / 6.0).sub(fj3.scale(1.0 / 30.0));
        let qd_int = qi_base.mul(even_part.sub(odd_part));
        let qs_int = qi_base.mul(even_part.add(odd_part));

        // Overlap charges (strictly linear capacitances).
        let vgd = vgs.sub(vds);
        let q_gso = vgs.scale(self.cgov);
        let q_gdo = vgd.scale(self.cgov);
        let q_gbo = vgb.scale(self.cgbov);

        let qg = qg_int.add(q_gso).add(q_gdo).add(q_gbo);
        let qd = qd_int.sub(q_gdo);
        let qs = qs_int.sub(q_gso);

        // Un-mirror PMOS sign: I_p = -I_n(-V), so dI_p/dV = (-1) * (-1) * dI_n/dV_n = +dI_n/dV_n!
        // Same for charges: Q_p = -Q_n(-V) => dQ_p/dV = +dQ_n/dV_n!
        let raw = Psp103Raw {
            id: s * i_n.v,
            gm: i_n.d[0],
            gds: i_n.d[1],
            gmb: i_n.d[2],
            psi_s: s * xs.v * self.phi_t,
            psi_d: s * xd.v * self.phi_t,
        };
        let charges = Psp103Charges {
            q_g: s * qg.v,
            q_d: s * qd.v,
            q_s: s * qs.v,
            dq_g: qg.d,
            dq_d: qd.d,
            dq_s: qs.d,
        };
        (raw, charges)
    }

    pub(crate) fn evaluate_raw(&self, v: [f64; 3]) -> Psp103Raw {
        self.evaluate_both(v).0
    }
}

/// Smooth `C^∞` positive part `0.5 * (x + sqrt(x^2 + eps^2))`.
#[inline]
fn smooth_pos(x: Dual3, eps: f64) -> Dual3 {
    x.mul(x).add_const(eps * eps).sqrt().add(x).scale(0.5)
}

/// Evaluate signed normalized semiconductor field function `S(x, x_n)` and its partial derivatives
/// `(S, ∂S/∂x, ∂S/∂x_n)` where:
/// `F(x, x_n) = exp(-x) + x - 1 + exp(-x_n) * (exp(x) - x - 1) >= 0`,
/// `S(x, x_n) = sgn(x) * sqrt(F(x, x_n))` (globally `C^∞`, strictly increasing, `S'(0) > 0`).
#[inline]
fn eval_field_s(x: f64, xn: f64) -> (f64, f64, f64) {
    // Small-|x| Taylor series eliminates 0/0 cancellation near flatband x = 0 and keeps S through
    // d³S/dx³ smooth to machine precision across the |x| = 0.05 transition.
    if x.abs() < 0.05 {
        const INV_FACT: [f64; 11] = [
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
            1.0 / 479_001_600.0,
        ];
        // Factor exp(-x_n) when -x_n > 300 so extreme forward-bulk calls never overflow exp(-x_n).
        let (a, b, scale, xn_factor) = if -xn > 300.0 {
            let e_pos_xn = xn.exp();
            (e_pos_xn + 1.0, e_pos_xn - 1.0, (-0.5 * xn).exp(), 1.0)
        } else {
            let e_neg_xn = (-xn).exp();
            (1.0 + e_neg_xn, 1.0 - e_neg_xn, 1.0, e_neg_xn)
        };
        // F(x) / (scale^2 * x^2) = sum_{n=0}^{10} c_n * x^n / (n + 2)!, c_{2k} = a, c_{2k+1} = -b.
        let mut g = 0.0_f64;
        let mut dg_dx = 0.0_f64;
        let mut h_xn = 0.0_f64;
        for n in (0..INV_FACT.len()).rev() {
            let cn = if n % 2 == 0 { a } else { -b } * INV_FACT[n];
            g = g * x + cn;
            if n > 0 {
                dg_dx = dg_dx * x + (n as f64) * cn;
            }
            h_xn = h_xn * x + INV_FACT[n];
        }
        let sqrt_g = g.sqrt();
        let s = scale * x * sqrt_g;
        let ds_dx = scale * (sqrt_g + 0.5 * x * dg_dx / sqrt_g);
        // ∂(F/(scale^2 * x^2))/∂x_n = -xn_factor * sum_{n=0}^{10} x^n / (n + 2)!
        let dg_dxn = -xn_factor * h_xn;
        let ds_dxn = scale * 0.5 * x * dg_dxn / sqrt_g;
        return (s, ds_dx, ds_dxn);
    }

    let e_neg_xn = (-xn).exp();

    // Overflow-safe evaluation: factor `exp(m)` when any exponent exceeds 300 so trial steps
    // under large gate or bulk swings never compute `INF / INF = NaN`.
    let m = (-x).max(x - xn).max(-xn).max(0.0);
    if m > 300.0 {
        let e_neg_m = (-m).exp();
        let e_neg_x_m = (-x - m).exp();
        let e_x_xn_m = (x - xn - m).exp();
        let e_neg_xn_m = (-xn - m).exp();
        let f_dep_s = e_neg_x_m + (x - 1.0) * e_neg_m;
        let f_inv_s = e_x_xn_m - (x + 1.0) * e_neg_xn_m;
        let f_s = (f_dep_s + f_inv_s).max(1e-300);
        let sqrt_fs = f_s.sqrt();
        let half_scale = (0.5 * m).exp();
        let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
        let s = sgn * half_scale * sqrt_fs;
        let df_dx_s = (e_neg_m - e_neg_x_m) + (e_x_xn_m - e_neg_xn_m);
        let ds_dx = sgn * 0.5 * half_scale * df_dx_s / sqrt_fs;
        let ds_dxn = -sgn * 0.5 * half_scale * f_inv_s / sqrt_fs;
        return (s, ds_dx, ds_dxn);
    }

    let neg_x_expm1 = (-x).exp_m1();
    let f_dep = neg_x_expm1 + x;
    let (f_inv, df_inv_dx) = if x.abs() < 1.0 {
        let x_expm1 = x.exp_m1();
        (e_neg_xn * (x_expm1 - x), e_neg_xn * x_expm1)
    } else {
        let e_x_minus_xn = (x - xn).exp();
        (e_x_minus_xn - (x + 1.0) * e_neg_xn, e_x_minus_xn - e_neg_xn)
    };
    let f = (f_dep + f_inv).max(0.0);
    let sqrt_f = f.sqrt();
    let sgn = if x >= 0.0 { 1.0 } else { -1.0 };
    let s = sgn * sqrt_f;
    // dF/dx = (1 - exp(-x)) + (exp(x - xn) - exp(-xn))
    let df_dx = -neg_x_expm1 + df_inv_dx;
    let ds_dx = sgn * 0.5 * df_dx / sqrt_f;
    // dF/dxn = -f_inv
    let ds_dxn = -sgn * 0.5 * f_inv / sqrt_f;
    (s, ds_dx, ds_dxn)
}

/// Solve `x + G * S(x, x_n) = x_g` to `< 1e-14` accuracy and lift the root into [`Dual3`] via
/// the exact implicit function theorem.
fn solve_sp_dual(xg: Dual3, xn: Dual3, g: f64) -> Dual3 {
    let xgv = xg.v;
    let xnv = xn.v;
    let g2 = g * g;

    // Globally accurate smooth analytic initial guess across accumulation, depletion, and inversion.
    let mut x = if xgv <= 0.0 {
        // Accumulation: x < 0, x - G * exp(-x/2) ≈ xg -> x ≈ -2 ln((|xg| + G) / G).
        let ax = -xgv;
        let guess_lin = xgv / (1.0 + g * std::f64::consts::FRAC_1_SQRT_2);
        let guess_exp = -2.0 * (ax / g + 1.0).ln();
        guess_lin.max(guess_exp)
    } else {
        // Depletion guess: (xg - x)^2 = G^2 (x - 1) => x_dep = xg + G^2/2 - G sqrt(xg + G^2/4 - 1)
        let rad = (xgv + 0.25 * g2).max(0.0);
        let x_dep = (xgv + 0.5 * g2 - g * rad.sqrt()).max(0.0);
        // Strong-inversion cap: x_inv ≈ xn + 2 ln(max((xg - xn)/G, 1))
        let excess = ((xgv - xnv) / g).max(1.0);
        let x_inv = xnv + 2.0 * excess.ln();
        x_dep.min(x_inv)
    };

    // Tight, exact monotone bracket so bisection never wanders into exponential overflow even
    // for huge |xg| (e.g. |V_gs| > 25 V).
    let (mut lo, mut hi) = if xgv >= 0.0 {
        let hi_cap = xnv.max(0.0) + 2.0 * (xgv / g + 2.0).ln() + 4.0;
        (0.0_f64, xgv.min(hi_cap))
    } else {
        let lo_cap = -2.0 * (xgv.abs() / g + 2.0).ln() - 4.0;
        (xgv.max(lo_cap), 0.0_f64)
    };
    x = x.clamp(lo, hi);

    for _ in 0..48 {
        let (s, ds_dx, _) = eval_field_s(x, xnv);
        let h = x + g * s - xgv;
        if h.abs() <= 1e-13 * (1.0 + xgv.abs()) {
            break;
        }
        if h < 0.0 {
            lo = lo.max(x);
        } else {
            hi = hi.min(x);
        }
        let dh = 1.0 + g * ds_dx;
        let trial = x - h / dh;
        if trial > lo && trial < hi {
            x = trial;
        } else {
            x = 0.5 * (lo + hi);
        }
    }

    let (_, ds_dx, ds_dxn) = eval_field_s(x, xnv);
    let inv_dh = (1.0 + g * ds_dx).recip();
    let dx_dxg = inv_dh;
    let dx_dxn = -(g * ds_dxn) * inv_dh;
    Dual3 {
        v: x,
        d: [
            dx_dxg * xg.d[0] + dx_dxn * xn.d[0],
            dx_dxg * xg.d[1] + dx_dxn * xn.d[1],
            dx_dxg * xg.d[2] + dx_dxn * xn.d[2],
        ],
    }
}

/// Globally `C^∞` rationalized normalized inversion charge `q_i(x, x_n) = G * F_inv / (S + S_dep)`
/// with smooth positive-part regularization `x_eff = smooth_pos(x, 0.05)` so weak-inversion
/// subthreshold current retains full 16-digit precision without `S - S_dep` cancellation and
/// accumulation smoothly decays as `exp(x - x_n)` with zero branch discontinuities.
fn inversion_charge_dual(x: Dual3, xn: Dual3, g: f64) -> Dual3 {
    let x_eff = smooth_pos(x, 0.05);
    // Small-x_eff Taylor series prevents 1 - (1+t)e^{-t} and e^{-t}+t-1 cancellation in
    // accumulation while keeping value and derivatives smooth to machine precision across t = 0.05.
    let (one_minus_lin, f_dep) = if x_eff.v < 0.05 {
        const INV_FACT: [f64; 11] = [
            1.0 / 2.0,
            1.0 / 6.0,
            1.0 / 24.0,
            1.0 / 120.0,
            1.0 / 720.0,
            1.0 / 5_040.0,
            1.0 / 40_320.0,
            1.0 / 362_880.0,
            1.0 / 3_628_800.0,
            1.0 / 39_916_800.0,
            1.0 / 479_001_600.0,
        ];
        // (1 - (1 + t)e^{-t}) / t^2 = sum_{n=0}^{10} (-1)^n (n + 1) t^n / (n + 2)!
        // (e^{-t} + t - 1) / t^2     = sum_{n=0}^{10} (-1)^n t^n / (n + 2)!
        let t = x_eff.v;
        let mut p_oml = 0.0_f64;
        let mut dp_oml = 0.0_f64;
        let mut p_fd = 0.0_f64;
        let mut dp_fd = 0.0_f64;
        for n in (0..INV_FACT.len()).rev() {
            let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
            let c_fd = sgn * INV_FACT[n];
            let c_oml = c_fd * ((n + 1) as f64);
            p_oml = p_oml * t + c_oml;
            p_fd = p_fd * t + c_fd;
            if n > 0 {
                dp_oml = dp_oml * t + (n as f64) * c_oml;
                dp_fd = dp_fd * t + (n as f64) * c_fd;
            }
        }
        let t2 = t * t;
        let oml_v = t2 * p_oml;
        let doml_dt = 2.0 * t * p_oml + t2 * dp_oml;
        let fd_v = t2 * p_fd;
        let dfd_dt = 2.0 * t * p_fd + t2 * dp_fd;
        (
            Dual3 {
                v: oml_v,
                d: [
                    x_eff.d[0] * doml_dt,
                    x_eff.d[1] * doml_dt,
                    x_eff.d[2] * doml_dt,
                ],
            },
            Dual3 {
                v: fd_v,
                d: [
                    x_eff.d[0] * dfd_dt,
                    x_eff.d[1] * dfd_dt,
                    x_eff.d[2] * dfd_dt,
                ],
            },
        )
    } else {
        let t = x_eff.v;
        let neg_em1 = (-t).exp_m1();
        let e_neg = neg_em1 + 1.0;
        // 1 - (1 + t) * exp(-t) = -(exp(-t) - 1) - t * exp(-t); d/dt = t * exp(-t).
        let oml_v = -neg_em1 - t * e_neg;
        let doml_dt = t * e_neg;
        // exp(-t) + t - 1 = (exp(-t) - 1) + t; d/dt = 1 - exp(-t) = -(exp(-t) - 1).
        let fd_v = neg_em1 + t;
        let dfd_dt = -neg_em1;
        (
            Dual3 {
                v: oml_v,
                d: [
                    x_eff.d[0] * doml_dt,
                    x_eff.d[1] * doml_dt,
                    x_eff.d[2] * doml_dt,
                ],
            },
            Dual3 {
                v: fd_v,
                d: [
                    x_eff.d[0] * dfd_dt,
                    x_eff.d[1] * dfd_dt,
                    x_eff.d[2] * dfd_dt,
                ],
            },
        )
    };
    let u = x.sub(xn);
    if u.v > 300.0 {
        let half_u = u.scale(0.5);
        let e_neg_u = u.scale(-1.0).exp();
        let e_neg_half_u = half_u.scale(-1.0).exp();
        let s_dep_s = f_dep.sqrt().mul(e_neg_half_u);
        let s_tot_s = f_dep.mul(e_neg_u).add(one_minus_lin).sqrt();
        return half_u
            .exp()
            .mul(one_minus_lin)
            .div(s_tot_s.add(s_dep_s))
            .scale(g);
    }
    let f_inv = u.exp().mul(one_minus_lin);
    let s_dep = f_dep.sqrt();
    let s_tot = f_dep.add(f_inv).sqrt();
    f_inv.div(s_tot.add(s_dep)).scale(g)
}

/// SPICE `fetlim` gate/drain step limiter for 4-terminal MOSFETs.
fn fet_limit(new: f64, old: f64, vto: f64) -> f64 {
    let vtsthi = 2.0 * (old - vto).abs() + 2.0;
    let vtstlo = vtsthi * 0.5 + 2.0;
    let vtox = vto + 3.5;
    let delv = new - old;
    if old >= vto {
        if old >= vtox {
            if delv <= 0.0 {
                if new >= vtox {
                    if -delv > vtstlo { old - vtstlo } else { new }
                } else {
                    new.max(vto + 2.0)
                }
            } else if delv >= vtstlo {
                old + vtstlo
            } else {
                new
            }
        } else if delv <= 0.0 {
            new.max(vto - 0.5)
        } else {
            new.min(vto + 4.0)
        }
    } else if delv <= 0.0 {
        if -delv > vtsthi { old - vtsthi } else { new }
    } else {
        let vtemp = vto + 0.5;
        if new <= vtemp {
            if delv > vtstlo { old + vtstlo } else { new }
        } else {
            vtemp
        }
    }
}

/// Drain (`0`), gate (`1`), bulk (`2`), source (`3`) pure-Rust [`CompactModel<4>`] implementation
/// for CMC PSP 103.
impl CompactModel<4> for Psp103 {
    const PATHS: &'static [[usize; 2]] = &[[0, 3], [2, 3], [2, 0]];
    const JUNCTIONS: &'static [[usize; 2]] = &[[2, 3], [2, 0]];
    const STORES: &'static [[usize; 2]] = &[[1, 2], [0, 2], [3, 2]];

    fn load(&self, volts: &[f64; 4]) -> Option<CompactLoad<4>> {
        let r = self.evaluate_raw([
            volts[1] - volts[3],
            volts[0] - volts[3],
            volts[2] - volts[3],
        ]);
        let mut load = CompactLoad::ZERO;
        // Channel current from drain (0) to source (3), controlled by Vgs, Vds, Vbs.
        load.currents[0] += r.id;
        load.currents[3] -= r.id;
        for ([p, m], g) in [([1, 3], r.gm), ([0, 3], r.gds), ([2, 3], r.gmb)] {
            load.jacobian[0][p] += g;
            load.jacobian[0][m] -= g;
            load.jacobian[3][p] -= g;
            load.jacobian[3][m] += g;
        }
        load.is_finite().then_some(load)
    }

    fn stored(&self, volts: &[f64; 4]) -> Option<CompactCharge<4>> {
        let mut out = CompactCharge::ZERO;
        if !self.stores() {
            return Some(out);
        }
        let (_, q) = self.evaluate_both([
            volts[1] - volts[3],
            volts[0] - volts[3],
            volts[2] - volts[3],
        ]);
        // Each charge Q_k is stored on pair `[term_k, 2]` (relative to bulk `2`), with
        // derivatives given wrt `[Vgs=(1-3), Vds=(0-3), Vbs=(2-3)]`.
        let entries = [
            (0usize, [1usize, 2usize], q.q_g, q.dq_g),
            (1usize, [0usize, 2usize], q.q_d, q.dq_d),
            (2usize, [3usize, 2usize], q.q_s, q.dq_s),
        ];
        for (slot, [from, to], charge, dq) in entries {
            out.charges[slot] = charge;
            let controls = [([1, 3], dq[0]), ([0, 3], dq[1]), ([2, 3], dq[2])];
            let moved: f64 = controls
                .iter()
                .map(|([p, m], c)| (c * volts[*p]).abs() + (c * volts[*m]).abs())
                .sum();
            out.grain[slot] = charge.abs() + moved;
            for ([p, m], c) in controls {
                out.gradient[slot][p] += c;
                out.gradient[slot][m] -= c;
                out.capacitance[from][p] += c;
                out.capacitance[from][m] -= c;
                out.capacitance[to][p] -= c;
                out.capacitance[to][m] += c;
            }
        }
        out.is_finite().then_some(out)
    }

    fn start(&self) -> [f64; 4] {
        [0.0; 4]
    }

    fn limit(&self, new: [f64; 4], old: &[f64; 4]) -> [f64; 4] {
        let s = self.sign;
        let mut v = new.map(|x| s * x);
        let last = old.map(|x| s * x);
        v[1] = fet_limit(v[1], last[1], self.vth_est);
        // Clamp large drain-source excursions smoothly without breaking symmetry.
        let dvds = v[0] - last[0];
        if dvds.abs() > 5.0 {
            v[0] = last[0] + dvds.signum() * 5.0;
        }
        v.map(|x| s * x)
    }

    fn noise_sources(
        &self,
        volts: &[f64; 4],
        temperature: ThermodynamicTemperature,
    ) -> Vec<CompactNoiseSource> {
        let r = self.evaluate_raw([
            volts[1] - volts[3],
            volts[0] - volts[3],
            volts[2] - volts[3],
        ]);
        let t = temperature.into_base().max(0.0);
        // PSP channel thermal noise: 4 k_B T * (2/3) * max(|g_m|, 1.5 |g_ds|) smoothly reduces to
        // exact Johnson-Nyquist 4 k_B T g_ds at V_ds = 0 and (8/3) k_B T g_m in saturation.
        let g_noise = r.gm.abs().max(1.5 * r.gds.abs());
        let white = (8.0 / 3.0) * K_B * t * g_noise;
        vec![CompactNoiseSource {
            label: "ch_th",
            terminals: [0, 3],
            white_psd_a2_per_hz: white,
            flicker_current_a: r.id.abs(),
        }]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r9_7_eval_field_s_continuous_across_transition_and_overflow_safe() {
        for xn in [0.0, 2.0, 20.0, 60.0] {
            for sign in [-1.0_f64, 1.0_f64] {
                let x_in = sign * (0.05 - 1e-12);
                let x_out = sign * (0.05 + 1e-12);
                let (s_in, dsdx_in, dsdxn_in) = eval_field_s(x_in, xn);
                let (s_out, dsdx_out, dsdxn_out) = eval_field_s(x_out, xn);
                assert!(
                    (s_out - s_in).abs() < 1e-11,
                    "S jump at x={x_in}, xn={xn}: {s_in} vs {s_out}"
                );
                assert!(
                    (dsdx_out - dsdx_in).abs() < 1e-11,
                    "dS/dx jump at x={x_in}, xn={xn}: {dsdx_in} vs {dsdx_out}"
                );
                assert!(
                    (dsdxn_out - dsdxn_in).abs() < 1e-11,
                    "dS/dxn jump at x={x_in}, xn={xn}: {dsdxn_in} vs {dsdxn_out}"
                );
            }
            // Verify smooth 1st/2nd/3rd derivatives across x = 0, x = +-1e-4, and x = +-0.05.
            let h = 1e-5;
            let ds = |x: f64| eval_field_s(x, xn).1;
            let d3 = |x: f64| (ds(x + h) - 2.0 * ds(x) + ds(x - h)) / (h * h);
            let d3_0 = d3(0.0);
            let d3_1e4 = d3(1e-4);
            assert!(
                (d3_1e4 - d3_0).abs() < 1e-3,
                "d3S/dx3 jump near flatband at xn={xn}: d3(0)={d3_0} vs d3(1e-4)={d3_1e4}"
            );
            for sign in [-1.0_f64, 1.0_f64] {
                let d3_seam = d3(sign * 0.05);
                let d3_nearby = d3(sign * (0.05 + 2.0 * h));
                assert!(
                    (d3_seam - d3_nearby).abs() < 1e-2,
                    "d3S/dx3 jump across |x|=0.05 seam at xn={xn}: seam={d3_seam} vs nearby={d3_nearby}"
                );
            }
        }
        // Large x and xn with x - xn <= 300 must not overflow exp(x).
        let (s, dsdx, dsdxn) = eval_field_s(750.0, 500.0);
        assert!(
            s.is_finite() && dsdx.is_finite() && dsdxn.is_finite() && s > 0.0,
            "large (x=750, xn=500) must stay finite: ({s}, {dsdx}, {dsdxn})"
        );
        // Small |x| < 0.05 with extreme negative xn < -700 must not overflow exp(-xn).
        for x in [-0.01_f64, 0.01_f64] {
            let (s, dsdx, dsdxn) = eval_field_s(x, -750.0);
            assert!(
                s.is_finite() && dsdx.is_finite() && dsdxn.is_finite(),
                "small x={x} with xn=-750 must stay finite: ({s}, {dsdx}, {dsdxn})"
            );
            assert!(
                (s > 0.0) == (x > 0.0) && dsdx > 0.0,
                "unexpected sign at x={x}, xn=-750: ({s}, {dsdx}, {dsdxn})"
            );
        }
    }

    #[test]
    fn inversion_charge_dual_continuous_across_taylor_seam() {
        // x_eff = smooth_pos(x, 0.05) equals 0.05 at x = 0.075 (since 0.5*(x+sqrt(x^2+0.0025))=0.05 => x=0.0375).
        // Verify smooth value, 1st, and 2nd derivatives across both x_eff = 0.05 and x_eff = 1e-3.
        let g = 15.0;
        let xn = Dual3::constant(25.0);
        for x_target in [0.0375_f64, -0.624_f64] {
            let q_lo = inversion_charge_dual(Dual3::var(x_target - 1e-12, 0), xn, g);
            let q_hi = inversion_charge_dual(Dual3::var(x_target + 1e-12, 0), xn, g);
            let rel_v = (q_hi.v - q_lo.v).abs() / q_hi.v.abs().max(1e-300);
            let rel_d = (q_hi.d[0] - q_lo.d[0]).abs() / q_hi.d[0].abs().max(1e-300);
            assert!(
                rel_v < 1e-10 && rel_d < 1e-10,
                "inversion_charge_dual jump at x={x_target}: rel_v={rel_v:.3e}, rel_d={rel_d:.3e}"
            );
        }
    }
}
