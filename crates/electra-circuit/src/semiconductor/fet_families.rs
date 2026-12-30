//! Complete FET family taxonomy: JFET/SIT, GaAs/SiC MESFET, Angelov–Chalmers HEMT &
//! Cascode GaN, Hefner-style IGBT (PT/NPT/Field-Stop/RC), nanoscale & power MOSFET
//! architecture presets, FeFET/NCFET (Landau–Khalatnikov), TFET, TFT/OFET, GFET, SET,
//! Floating-Gate MOS, Dual-Gate MOS, and ISFET/BioFET.
//!
//! All MNA stamps use smooth `C^infinity` / `C^1` behavioral expressions with exact
//! forward-mode analytical derivatives so DC, AC, transient, and harmonic-balance solves
//! converge cleanly.
use super::{
    ChannelGain, CryoCmosParams, EkvMosfet, EkvSpec, PerVolt, Polarity, ThermodynamicTemperature,
    not_negative, positive,
};
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricConductance, ElectricCurrent,
    ElectricPotential, ElectricalImpedance,
};
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use std::f64::consts::{LN_10, TAU};

const Q_E: f64 = *ELEMENTARY_CHARGE.as_base();
const K_B: f64 = *BOLTZMANN_CONSTANT.as_base();
const K_OVER_Q: f64 = K_B / Q_E;

/// Helper formatting a differential node voltage `V(a, b)` for `BehavioralExpr`.
pub(crate) fn vdiff(a: &str, b: &str) -> String {
    let ag = a == "0" || a.eq_ignore_ascii_case("gnd");
    let bg = b == "0" || b.eq_ignore_ascii_case("gnd");
    match (ag, bg) {
        (true, true) => "0".to_owned(),
        (false, true) => format!("V({a})"),
        (true, false) => format!("(-V({b}))"),
        (false, false) => format!("V({a}, {b})"),
    }
}

/// Cancellation-free `0.5 * (x + sqrt(x^2 + eps^2))`.
#[inline]
pub(crate) fn smooth_pos(x: f64, eps: f64) -> (f64, f64) {
    let r = x.hypot(eps);
    if x >= 0.0 {
        (0.5 * (x + r), 0.5 * (1.0 + x / r))
    } else {
        let val = (0.5 * eps * eps) / (r - x);
        let d = (0.5 * eps * eps) / (r * (r - x));
        (val, d)
    }
}

/// Calibrated power, RF, logic/nanoscale, and wide-bandgap MOSFET architecture presets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosfetArchitecture {
    /// Classical planar bulk Si MOSFET.
    Planar,
    /// V-Groove vertical power MOSFET (VMOS).
    Vmos,
    /// U-Groove / Trench vertical power MOSFET (UMOS).
    UmosTrench,
    /// Lateral double-diffused RF/power MOSFET (LDMOS).
    Ldmos,
    /// Vertical double-diffused power MOSFET (VDMOS).
    Vdmos,
    /// Charge-balanced superjunction power MOSFET (e.g., CoolMOS).
    Superjunction,
    /// Silicon Carbide (4H-SiC) power MOSFET.
    SiCMosfet,
    /// Germanium high-hole-mobility channel MOSFET.
    GeMosfet,
    /// Tri-gate 3D FinFET.
    FinFet,
    /// Gate-All-Around (GAA) nanosheet/nanowire FET.
    GaaNanosheet,
    /// Multi-Bridge-Channel FET (MBCFET).
    MbcFet,
    /// Complementary stacked N/P FET (CFET).
    Cfet,
    /// Fully-Depleted Silicon-on-Insulator (FD-SOI).
    Fdsoi,
}

impl EkvSpec {
    /// Build a representative [`EkvSpec`] calibrated for a given [`MosfetArchitecture`].
    #[must_use]
    pub fn for_architecture(arch: MosfetArchitecture, polarity: Polarity) -> Self {
        match arch {
            MosfetArchitecture::Planar => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.65),
                gain: ChannelGain::from_base(2e-3),
                body_gamma_sqrt_v: 0.55,
                surface_potential: ElectricPotential::from_base(0.70),
                modulation: PerVolt::from_base(0.02),
                oxide_capacitance: Capacitance::from_base(50e-15),
                overlap_capacitance: Capacitance::from_base(5e-15),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Vmos => Self {
                polarity,
                threshold: ElectricPotential::from_base(2.5),
                gain: ChannelGain::from_base(1.5),
                body_gamma_sqrt_v: 0.35,
                surface_potential: ElectricPotential::from_base(0.75),
                modulation: PerVolt::from_base(0.008),
                oxide_capacitance: Capacitance::from_base(600e-12),
                overlap_capacitance: Capacitance::from_base(80e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::UmosTrench => Self {
                polarity,
                threshold: ElectricPotential::from_base(1.8),
                gain: ChannelGain::from_base(12.0),
                body_gamma_sqrt_v: 0.25,
                surface_potential: ElectricPotential::from_base(0.75),
                modulation: PerVolt::from_base(0.005),
                oxide_capacitance: Capacitance::from_base(1.2e-9),
                overlap_capacitance: Capacitance::from_base(120e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Ldmos => Self {
                polarity,
                threshold: ElectricPotential::from_base(2.0),
                gain: ChannelGain::from_base(4.0),
                body_gamma_sqrt_v: 0.3,
                surface_potential: ElectricPotential::from_base(0.75),
                modulation: PerVolt::from_base(0.004),
                oxide_capacitance: Capacitance::from_base(150e-12),
                overlap_capacitance: Capacitance::from_base(15e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Vdmos => Self {
                polarity,
                threshold: ElectricPotential::from_base(3.0),
                gain: ChannelGain::from_base(6.0),
                body_gamma_sqrt_v: 0.35,
                surface_potential: ElectricPotential::from_base(0.75),
                modulation: PerVolt::from_base(0.005),
                oxide_capacitance: Capacitance::from_base(900e-12),
                overlap_capacitance: Capacitance::from_base(60e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Superjunction => Self {
                polarity,
                threshold: ElectricPotential::from_base(3.2),
                gain: ChannelGain::from_base(18.0),
                body_gamma_sqrt_v: 0.2,
                surface_potential: ElectricPotential::from_base(0.75),
                modulation: PerVolt::from_base(0.002),
                oxide_capacitance: Capacitance::from_base(1.5e-9),
                overlap_capacitance: Capacitance::from_base(40e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::SiCMosfet => Self {
                polarity,
                threshold: ElectricPotential::from_base(3.5),
                gain: ChannelGain::from_base(8.0),
                body_gamma_sqrt_v: 0.45,
                surface_potential: ElectricPotential::from_base(2.8),
                modulation: PerVolt::from_base(0.003),
                oxide_capacitance: Capacitance::from_base(800e-12),
                overlap_capacitance: Capacitance::from_base(30e-12),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::GeMosfet => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.32),
                gain: ChannelGain::from_base(6e-3),
                body_gamma_sqrt_v: 0.25,
                surface_potential: ElectricPotential::from_base(0.35),
                modulation: PerVolt::from_base(0.03),
                oxide_capacitance: Capacitance::from_base(18e-15),
                overlap_capacitance: Capacitance::from_base(2e-15),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::FinFet => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.35),
                gain: ChannelGain::from_base(5e-3),
                body_gamma_sqrt_v: 0.08,
                surface_potential: ElectricPotential::from_base(0.85),
                modulation: PerVolt::from_base(0.04),
                oxide_capacitance: Capacitance::from_base(1.2e-15),
                overlap_capacitance: Capacitance::from_base(0.2e-15),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::GaaNanosheet | MosfetArchitecture::MbcFet => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.30),
                gain: ChannelGain::from_base(8e-3),
                body_gamma_sqrt_v: 0.04,
                surface_potential: ElectricPotential::from_base(0.88),
                modulation: PerVolt::from_base(0.03),
                oxide_capacitance: Capacitance::from_base(0.9e-15),
                overlap_capacitance: Capacitance::from_base(0.15e-15),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Cfet => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.28),
                gain: ChannelGain::from_base(10e-3),
                body_gamma_sqrt_v: 0.03,
                surface_potential: ElectricPotential::from_base(0.90),
                modulation: PerVolt::from_base(0.025),
                oxide_capacitance: Capacitance::from_base(0.7e-15),
                overlap_capacitance: Capacitance::from_base(0.12e-15),
                cryo: CryoCmosParams::default(),
            },
            MosfetArchitecture::Fdsoi => Self {
                polarity,
                threshold: ElectricPotential::from_base(0.42),
                gain: ChannelGain::from_base(4e-3),
                body_gamma_sqrt_v: 0.12,
                surface_potential: ElectricPotential::from_base(0.80),
                modulation: PerVolt::from_base(0.025),
                oxide_capacitance: Capacitance::from_base(4e-15),
                overlap_capacitance: Capacitance::from_base(0.5e-15),
                cryo: CryoCmosParams::bulk_si_cryo(),
            },
        }
    }
}

/// JFET / SIT / MESFET device variant.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JfetKind {
    /// Silicon PN-junction field-effect transistor (JFET).
    SiliconJfet,
    /// Static Induction Transistor (SIT, triode-like unsaturated characteristic).
    StaticInduction,
    /// GaAs Schottky-gate MESFET.
    GaAsMesfet,
    /// SiC high-power RF MESFET.
    SiCMesfet,
}

/// Parameters for a smooth Curtice–Ettenberg / Statz JFET, SIT, or MESFET.
#[derive(Clone, Copy, Debug)]
pub struct JfetSpec {
    /// Device family.
    pub kind: JfetKind,
    /// N-channel or P-channel polarity.
    pub polarity: Polarity,
    /// Transconductance parameter `beta` (`A/V^2`).
    pub beta: ChannelGain,
    /// Pinch-off voltage `V_p` (negative magnitude for N-channel depletion, e.g. `-2.0 V`).
    pub pinch_off: ElectricPotential,
    /// Hyperbolic tangent knee parameter `alpha` (`1/V`, `> 0`).
    pub alpha_per_v: f64,
    /// Channel-length modulation parameter `lambda` (`1/V`, `>= 0`).
    pub lambda: PerVolt,
    /// Gate-channel junction saturation current `I_s`.
    pub gate_is: ElectricCurrent,
    /// Gate-source zero-bias capacitance `C_gs`.
    pub c_gs: Capacitance,
    /// Gate-drain zero-bias capacitance `C_gd`.
    pub c_gd: Capacitance,
}

impl Default for JfetSpec {
    fn default() -> Self {
        Self {
            kind: JfetKind::SiliconJfet,
            polarity: Polarity::N,
            beta: ChannelGain::from_base(2e-3),
            pinch_off: ElectricPotential::from_base(-2.0),
            alpha_per_v: 1.5,
            lambda: PerVolt::from_base(0.02),
            gate_is: ElectricCurrent::from_base(1e-14),
            c_gs: Capacitance::from_base(3e-12),
            c_gd: Capacitance::from_base(1e-12),
        }
    }
}

/// Evaluated operating point for a JFET, MESFET, or HEMT.
#[derive(Clone, Copy, Debug)]
pub struct FetPoint {
    /// Drain current `I_D`.
    pub drain_current: ElectricCurrent,
    /// Gate transconductance `g_m = dI_D / dV_GS`.
    pub transconductance: ElectricConductance,
    /// Output conductance `g_ds = dI_D / dV_DS`.
    pub output_conductance: ElectricConductance,
}

/// Validated smooth Curtice–Ettenberg JFET / SIT / MESFET model.
#[derive(Clone, Copy, Debug)]
pub struct Jfet(JfetSpec);

impl Jfet {
    /// Validate specification.
    #[must_use]
    pub fn new(spec: JfetSpec) -> Option<Self> {
        let beta = spec.beta.into_base();
        let vp = spec.pinch_off.into_base();
        let alpha = spec.alpha_per_v;
        let lam = spec.lambda.into_base();
        let is = spec.gate_is.into_base();
        let cgs = spec.c_gs.into_base();
        let cgd = spec.c_gd.into_base();
        if positive(beta)
            && vp.is_finite()
            && positive(alpha)
            && not_negative(lam)
            && not_negative(is)
            && not_negative(cgs)
            && not_negative(cgd)
        {
            Some(Self(spec))
        } else {
            None
        }
    }

    /// Evaluate drain current and exact analytical conductances at `(vgs, vds)`.
    #[must_use]
    pub fn at(&self, vgs: ElectricPotential, vds: ElectricPotential) -> FetPoint {
        let s = self.0.polarity.sign();
        let vg = s * vgs.into_base();
        let vd = s * vds.into_base();
        let vp = self.0.pinch_off.into_base();
        let eps = 0.04;
        let (v_ov, dv_ov) = smooth_pos(vg - vp, eps);
        let beta = self.0.beta.into_base();
        let alpha = self.0.alpha_per_v;
        let lam = self.0.lambda.into_base();

        let th = (alpha * vd).tanh();
        let dth = alpha * (1.0 - th * th);
        // Smooth |vd| derivative:
        let delta = 1e-3;
        let r_d = vd.hypot(delta);
        let clm_s = 1.0 + lam * (r_d - delta);
        let dclm = lam * (vd / r_d);

        let i_n = beta * v_ov * v_ov * th * clm_s;
        let gm = 2.0 * beta * v_ov * dv_ov * th * clm_s;
        let gds = beta * v_ov * v_ov * (dth * clm_s + th * dclm);
        FetPoint {
            drain_current: ElectricCurrent::from_base(s * i_n),
            transconductance: ElectricConductance::from_base(gm),
            output_conductance: ElectricConductance::from_base(gds),
        }
    }

    /// Stamp this JFET/MESFET between `[drain, gate, source]` in a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let s = self.0.polarity.sign();
        let vgs_e = vdiff(gate, source);
        let vds_e = vdiff(drain, source);
        let vp = self.0.pinch_off.into_base();
        let beta = self.0.beta.into_base();
        let alpha = self.0.alpha_per_v;
        let lam = self.0.lambda.into_base();
        let eps = 0.04;
        let vg_ov = format!(
            "0.5 * (({s:.1} * ({vgs_e}) - ({vp:.17e})) + sqrt(({s:.1} * ({vgs_e}) - ({vp:.17e})) * ({s:.1} * ({vgs_e}) - ({vp:.17e})) + {eps2:.17e}))",
            eps2 = eps * eps
        );
        let vd_s = format!("({s:.1} * ({vds_e}))");
        let expr_str = format!(
            "{s:.1} * {beta:.17e} * ({vg_ov}) * ({vg_ov}) * tanh({alpha:.17e} * {vd_s}) * (1 + {lam:.17e} * (sqrt({vd_s} * {vd_s} + 1e-6) - 1e-3))"
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bch"), [drain, source], expr)?;
        if self.0.c_gs.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cgs"), [gate, source], self.0.c_gs)?;
        }
        if self.0.c_gd.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cgd"), [gate, drain], self.0.c_gd)?;
        }
        Ok(())
    }
}

/// High-Electron-Mobility Transistor (HEMT) material & gate technology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HemtTechnology {
    /// Depletion-mode GaN / AlGaN HEMT (negative `V_th`).
    DepletionGaN,
    /// Enhancement-mode p-GaN gate HEMT (eGaN, positive `V_th`, zero `Q_rr`).
    EnhancementPGaN,
    /// General AlGaN/GaN RF/power HEMT.
    AlGaNGaN,
    /// GaAs pseudomorphic HEMT (pHEMT).
    GaAsPhemt,
    /// InP metamorphic HEMT (mHEMT, mmWave/THz).
    InPMhemt,
}

/// Angelov–Chalmers smooth HEMT model specification.
#[derive(Clone, Copy, Debug)]
pub struct HemtSpec {
    /// Material & gate architecture.
    pub technology: HemtTechnology,
    /// Peak transconductance drain current parameter `I_pk > 0`.
    pub i_pk: ElectricCurrent,
    /// Gate voltage at peak transconductance `V_pk`.
    pub v_pk: ElectricPotential,
    /// Angelov polynomial coefficients `(P_1, P_2, P_3)`.
    pub p1: f64,
    /// Quadratic Angelov coefficient `P_2`.
    pub p2: f64,
    /// Cubic Angelov coefficient `P_3`.
    pub p3: f64,
    /// Drain saturation knee parameter `alpha > 0` (`1/V`).
    pub alpha_per_v: f64,
    /// Output conductance parameter `lambda >= 0` (`1/V`).
    pub lambda: PerVolt,
    /// On-state parasitic drain/source resistance `R_on_par`.
    pub r_on_parasitic: ElectricalImpedance,
    /// Dynamic `R_on` trapping factor (`>= 1.0`, `1.0` = no dispersion).
    pub dynamic_ron_factor: Dimensionless,
    /// Gate-source capacitance `C_gs`.
    pub c_gs: Capacitance,
    /// Gate-drain capacitance `C_gd`.
    pub c_gd: Capacitance,
    /// Drain-source output capacitance `C_ds`.
    pub c_ds: Capacitance,
}

impl HemtSpec {
    /// Representative preset for a given [`HemtTechnology`].
    #[must_use]
    pub fn preset(technology: HemtTechnology) -> Self {
        match technology {
            HemtTechnology::EnhancementPGaN => Self {
                technology,
                i_pk: ElectricCurrent::from_base(25.0),
                v_pk: ElectricPotential::from_base(3.2),
                p1: 1.2,
                p2: 0.0,
                p3: 0.05,
                alpha_per_v: 1.8,
                lambda: PerVolt::from_base(0.002),
                r_on_parasitic: ElectricalImpedance::from_base(0.02),
                dynamic_ron_factor: Dimensionless::from_base(1.15),
                c_gs: Capacitance::from_base(250e-12),
                c_gd: Capacitance::from_base(2e-12),
                c_ds: Capacitance::from_base(120e-12),
            },
            HemtTechnology::DepletionGaN | HemtTechnology::AlGaNGaN => Self {
                technology,
                i_pk: ElectricCurrent::from_base(18.0),
                v_pk: ElectricPotential::from_base(-1.2),
                p1: 1.0,
                p2: 0.0,
                p3: 0.04,
                alpha_per_v: 1.5,
                lambda: PerVolt::from_base(0.004),
                r_on_parasitic: ElectricalImpedance::from_base(0.03),
                dynamic_ron_factor: Dimensionless::from_base(1.1),
                c_gs: Capacitance::from_base(180e-12),
                c_gd: Capacitance::from_base(1.5e-12),
                c_ds: Capacitance::from_base(90e-12),
            },
            HemtTechnology::GaAsPhemt => Self {
                technology,
                i_pk: ElectricCurrent::from_base(0.045),
                v_pk: ElectricPotential::from_base(-0.25),
                p1: 2.2,
                p2: 0.0,
                p3: 0.25,
                alpha_per_v: 3.5,
                lambda: PerVolt::from_base(0.08),
                r_on_parasitic: ElectricalImpedance::from_base(1.5),
                dynamic_ron_factor: Dimensionless::from_base(1.0),
                c_gs: Capacitance::from_base(180e-15),
                c_gd: Capacitance::from_base(25e-15),
                c_ds: Capacitance::from_base(45e-15),
            },
            HemtTechnology::InPMhemt => Self {
                technology,
                i_pk: ElectricCurrent::from_base(0.025),
                v_pk: ElectricPotential::from_base(-0.1),
                p1: 3.0,
                p2: 0.0,
                p3: 0.35,
                alpha_per_v: 4.5,
                lambda: PerVolt::from_base(0.10),
                r_on_parasitic: ElectricalImpedance::from_base(1.0),
                dynamic_ron_factor: Dimensionless::from_base(1.0),
                c_gs: Capacitance::from_base(40e-15),
                c_gd: Capacitance::from_base(6e-15),
                c_ds: Capacitance::from_base(12e-15),
            },
        }
    }
}

/// Validated Angelov–Chalmers HEMT model.
#[derive(Clone, Copy, Debug)]
pub struct Hemt(HemtSpec);

impl Hemt {
    /// Validate HEMT parameters.
    #[must_use]
    pub fn new(spec: HemtSpec) -> Option<Self> {
        if positive(spec.i_pk.into_base())
            && spec.v_pk.into_base().is_finite()
            && positive(spec.p1)
            && spec.p2.is_finite()
            && spec.p3.is_finite()
            && positive(spec.alpha_per_v)
            && not_negative(spec.lambda.into_base())
            && spec.dynamic_ron_factor.into_base() >= 1.0
            && spec.dynamic_ron_factor.into_base().is_finite()
            && not_negative(spec.r_on_parasitic.into_base())
            && not_negative(spec.c_gs.into_base())
            && not_negative(spec.c_gd.into_base())
            && not_negative(spec.c_ds.into_base())
        {
            Some(Self(spec))
        } else {
            None
        }
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &HemtSpec {
        &self.0
    }

    /// Effective dynamic `R_on` scaling factor (trapping dispersion).
    #[must_use]
    pub fn dynamic_ron_factor(&self) -> Dimensionless {
        self.0.dynamic_ron_factor
    }

    /// Evaluate smooth Angelov–Chalmers drain current and exact analytical conductances at `(vgs, vds)`.
    #[must_use]
    pub fn at(&self, vgs: ElectricPotential, vds: ElectricPotential) -> FetPoint {
        let vg = vgs.into_base();
        let vd = vds.into_base();
        let dv = vg - self.0.v_pk.into_base();
        let psi = self.0.p1 * dv + self.0.p2 * dv * dv + self.0.p3 * dv * dv * dv;
        let dpsi_dvg = self.0.p1 + 2.0 * self.0.p2 * dv + 3.0 * self.0.p3 * dv * dv;
        let th_psi = psi.tanh();
        let dth_psi = 1.0 - th_psi * th_psi;

        let alpha = self.0.alpha_per_v;
        let th_vd = (alpha * vd).tanh();
        let dth_vd = alpha * (1.0 - th_vd * th_vd);

        let lam = self.0.lambda.into_base();
        let r_d = vd.hypot(1e-3);
        let clm = 1.0 + lam * (r_d - 1e-3);
        let dclm = lam * (vd / r_d);

        let ipk = self.0.i_pk.into_base() / self.0.dynamic_ron_factor.into_base();
        let id = ipk * (1.0 + th_psi) * clm * th_vd;
        let gm = ipk * dth_psi * dpsi_dvg * clm * th_vd;
        let gds = ipk * (1.0 + th_psi) * (dclm * th_vd + clm * dth_vd);
        FetPoint {
            drain_current: ElectricCurrent::from_base(id),
            transconductance: ElectricConductance::from_base(gm),
            output_conductance: ElectricConductance::from_base(gds),
        }
    }

    /// Stamp this HEMT between `[drain, gate, source]` in a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let r_par = self.0.r_on_parasitic.into_base() * self.0.dynamic_ron_factor.into_base();
        let d_int = if r_par > 0.0 {
            let inner = format!("{name}_dint");
            circuit.add_resistor(
                &format!("{name}_Ron"),
                [drain, &inner],
                ElectricalImpedance::from_base(r_par),
            )?;
            inner
        } else {
            drain.to_owned()
        };
        let vgs_e = vdiff(gate, source);
        let vds_e = vdiff(&d_int, source);
        let dv = format!("(({vgs_e}) - ({:.17e}))", self.0.v_pk.into_base());
        let psi = format!(
            "({:.17e} * {dv} + {:.17e} * {dv} * {dv} + {:.17e} * {dv} * {dv} * {dv})",
            self.0.p1, self.0.p2, self.0.p3
        );
        let ipk = self.0.i_pk.into_base() / self.0.dynamic_ron_factor.into_base();
        let expr_str = format!(
            "{ipk:.17e} * (1 + tanh({psi})) * (1 + {:.17e} * (sqrt(({vds_e}) * ({vds_e}) + 1e-6) - 1e-3)) * tanh({:.17e} * ({vds_e}))",
            self.0.lambda.into_base(),
            self.0.alpha_per_v
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bhemt"), [&d_int, source], expr)?;
        if self.0.c_gs.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cgs"), [gate, source], self.0.c_gs)?;
        }
        if self.0.c_gd.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cgd"), [gate, &d_int], self.0.c_gd)?;
        }
        if self.0.c_ds.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cds"), [&d_int, source], self.0.c_ds)?;
        }
        Ok(())
    }
}

/// Normally-off Cascode GaN switch (low-voltage Si MOSFET driving a depletion-mode GaN HEMT).
#[derive(Clone, Copy, Debug)]
pub struct CascodeGan<'a> {
    /// High-voltage depletion-mode GaN HEMT.
    pub gan_hemt: &'a Hemt,
    /// Low-voltage normally-off Si control MOSFET.
    pub si_mosfet: &'a EkvMosfet,
}

impl<'a> CascodeGan<'a> {
    /// Stamp the composite normally-off cascode GaN device between `[drain, gate, source]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'a>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let mid = format!("{name}_mid");
        circuit.ekv_mosfet(
            &format!("{name}_Si"),
            [&mid, gate, source, source],
            self.si_mosfet,
        )?;
        self.gan_hemt
            .stamp(circuit, &format!("{name}_GaN"), [drain, source, &mid])
    }
}

/// Insulated-Gate Bipolar Transistor (IGBT) structural architecture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IgbtArchitecture {
    /// Punch-Through (PT) epitaxial IGBT with shorter current tail.
    PunchThrough,
    /// Non-Punch-Through (NPT) float-zone IGBT with positive tempco.
    NonPunchThrough,
    /// Field-Stop / Trench-Gate IGBT (low `V_ce,sat`, balanced switching).
    FieldStopTrench,
    /// Reverse-Conducting IGBT (RC-IGBT) with monolithic anti-parallel diode.
    ReverseConducting,
}

/// Hefner-style analytical IGBT specification.
#[derive(Clone, Copy, Debug)]
pub struct IgbtSpec {
    /// IGBT structure.
    pub architecture: IgbtArchitecture,
    /// MOS channel threshold voltage `V_th`.
    pub threshold: ElectricPotential,
    /// MOS channel gain `beta_mos`.
    pub mos_gain: ChannelGain,
    /// Wide-base PNP common-base current gain `alpha_pnp` in `[0, 0.85]`.
    pub alpha_pnp: Dimensionless,
    /// Built-in collector-emitter junction knee voltage `V_bi` (`~0.7–1.1 V`).
    pub knee_voltage: ElectricPotential,
    /// Residual conductivity-modulated drift resistance `R_drift`.
    pub drift_resistance: ElectricalImpedance,
    /// High-level excess-carrier lifetime `tau_hl` (governs turn-off tail current).
    pub carrier_lifetime_s: f64,
}

impl IgbtSpec {
    /// Calibrated preset for `architecture`.
    #[must_use]
    pub fn preset(architecture: IgbtArchitecture) -> Self {
        let (alpha, vbi, tau) = match architecture {
            IgbtArchitecture::PunchThrough => (0.30, 0.85, 150e-9),
            IgbtArchitecture::NonPunchThrough => (0.28, 0.90, 400e-9),
            IgbtArchitecture::FieldStopTrench => (0.35, 0.78, 220e-9),
            IgbtArchitecture::ReverseConducting => (0.32, 0.82, 200e-9),
        };
        Self {
            architecture,
            threshold: ElectricPotential::from_base(5.5),
            mos_gain: ChannelGain::from_base(8.0),
            alpha_pnp: Dimensionless::from_base(alpha),
            knee_voltage: ElectricPotential::from_base(vbi),
            drift_resistance: ElectricalImpedance::from_base(0.03),
            carrier_lifetime_s: tau,
        }
    }
}

/// Validated Hefner-style IGBT model.
#[derive(Clone, Copy, Debug)]
pub struct Igbt(IgbtSpec);

impl Igbt {
    /// Validate IGBT specification.
    #[must_use]
    pub fn new(spec: IgbtSpec) -> Option<Self> {
        let a = spec.alpha_pnp.into_base();
        if positive(spec.mos_gain.into_base())
            && spec.threshold.into_base().is_finite()
            && (0.0..=0.85).contains(&a)
            && positive(spec.knee_voltage.into_base())
            && positive(spec.drift_resistance.into_base())
            && positive(spec.carrier_lifetime_s)
        {
            Some(Self(spec))
        } else {
            None
        }
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &IgbtSpec {
        &self.0
    }

    /// Evaluate steady-state collector current `I_C = I_mos / (1 - alpha_pnp)` with knee drop
    /// and conductivity-modulated drift resistance (plus anti-parallel diode for RC-IGBT).
    #[must_use]
    pub fn collector_current(
        &self,
        vge: ElectricPotential,
        vce: ElectricPotential,
    ) -> ElectricCurrent {
        let vg = vge.into_base();
        let vc = vce.into_base();
        let (v_ov, _) = smooth_pos(vg - self.0.threshold.into_base(), 0.15);
        let (vc_fwd, _) = smooth_pos(vc - self.0.knee_voltage.into_base(), 0.10);
        let g_mos = self.0.mos_gain.into_base() * v_ov;
        let i_mos = g_mos * (vc_fwd / (1.0 + self.0.drift_resistance.into_base() * g_mos));
        let mut ic = i_mos / (1.0 - self.0.alpha_pnp.into_base());
        if self.0.architecture == IgbtArchitecture::ReverseConducting {
            let (v_rev, _) = smooth_pos(-vc - 0.7, 0.08);
            ic -= v_rev / self.0.drift_resistance.into_base();
        }
        ElectricCurrent::from_base(ic)
    }

    /// Stamp this IGBT between `[collector, gate, emitter]` in a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [collector, gate, emitter]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let vge = vdiff(gate, emitter);
        let vce = vdiff(collector, emitter);
        let vth = self.0.threshold.into_base();
        let vbi = self.0.knee_voltage.into_base();
        let beta = self.0.mos_gain.into_base();
        let rd = self.0.drift_resistance.into_base();
        let gain_mult = 1.0 / (1.0 - self.0.alpha_pnp.into_base());
        let vov = format!(
            "0.5 * (({vge} - {vth:.17e}) + sqrt(({vge} - {vth:.17e}) * ({vge} - {vth:.17e}) + 0.0225))"
        );
        let vcf = format!(
            "0.5 * (({vce} - {vbi:.17e}) + sqrt(({vce} - {vbi:.17e}) * ({vce} - {vbi:.17e}) + 0.01))"
        );
        let mut expr_str = format!(
            "{gain_mult:.17e} * {beta:.17e} * ({vov}) * ({vcf}) / (1 + {rd:.17e} * {beta:.17e} * ({vov}))"
        );
        if self.0.architecture == IgbtArchitecture::ReverseConducting {
            let vrev = format!(
                "0.5 * ((-({vce}) - 0.7) + sqrt((-({vce}) - 0.7) * (-({vce}) - 0.7) + 0.0064))"
            );
            expr_str.push_str(&format!(" - ({vrev}) / {rd:.17e}"));
        }
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bigbt"), [collector, emitter], expr)?;
        Ok(())
    }
}

/// Landau–Khalatnikov Ferroelectric / Negative-Capacitance FET (`FeFET` / `NCFET`) model.
///
/// Free energy: `U(P) = alpha * P^2 + beta * P^4 + gamma * P^6`, yielding electric field
/// `E_fe(P) = 2 alpha P + 4 beta P^3 + 6 gamma P^5` (`alpha < 0` in the ferroelectric phase).
#[derive(Clone, Copy, Debug)]
pub struct Fefet {
    /// Quadratic Landau coefficient `alpha` (`m/F`, negative below Curie temperature).
    pub alpha: f64,
    /// Quartic Landau coefficient `beta` (`m^5/(F·C^2)`).
    pub beta: f64,
    /// Sextic Landau coefficient `gamma` (`m^9/(F·C^4)`, `>= 0`).
    pub gamma: f64,
    /// Ferroelectric layer thickness `t_fe` (`m`).
    pub thickness_m: f64,
    /// Gate oxide capacitance per unit area `C_ox` (`F/m^2`).
    pub c_ox_f_per_m2: f64,
    /// Baseline threshold voltage `V_t0` (`V`).
    pub v_t0: f64,
}

impl Fefet {
    /// Ferroelectric electric field `E_fe(P) = 2 alpha P + 4 beta P^3 + 6 gamma P^5`.
    #[must_use]
    pub fn e_field(&self, polarization_c_per_m2: f64) -> f64 {
        let p = polarization_c_per_m2;
        2.0 * self.alpha * p + 4.0 * self.beta * p.powi(3) + 6.0 * self.gamma * p.powi(5)
    }

    /// Remnant polarization `P_r` (`C/m^2`) where `E_fe(P_r) = 0` (`P_r > 0`).
    #[must_use]
    pub fn remnant_polarization(&self) -> f64 {
        if self.alpha >= 0.0 || self.beta <= 0.0 {
            return 0.0;
        }
        // Solve 2 alpha + 4 beta x + 6 gamma x^2 = 0 for x = P^2 > 0.
        if self.gamma == 0.0 {
            (-self.alpha / (2.0 * self.beta)).sqrt()
        } else {
            let disc = (16.0 * self.beta * self.beta - 48.0 * self.alpha * self.gamma).max(0.0);
            let x = (-4.0 * self.beta + disc.sqrt()) / (12.0 * self.gamma);
            x.max(0.0).sqrt()
        }
    }

    /// Coercive field `E_c` (`V/m`, peak of S-curve) and non-volatile memory window `Delta_V_th = 2 E_c t_fe`.
    #[must_use]
    pub fn memory_window(&self) -> ElectricPotential {
        if self.alpha >= 0.0 || self.beta <= 0.0 {
            return ElectricPotential::from_base(0.0);
        }
        // Derivative dE/dP = 2 alpha + 12 beta P^2 + 30 gamma P^4 = 0.
        let p2_c = if self.gamma == 0.0 {
            -self.alpha / (6.0 * self.beta)
        } else {
            let disc = (144.0 * self.beta * self.beta - 240.0 * self.alpha * self.gamma).max(0.0);
            ((-12.0 * self.beta + disc.sqrt()) / (60.0 * self.gamma)).max(0.0)
        };
        let e_c = self.e_field(p2_c.sqrt()).abs();
        ElectricPotential::from_base(2.0 * e_c * self.thickness_m)
    }

    /// Negative-capacitance subthreshold swing improvement factor `m_nc = 1 + C_ox / C_fe`
    /// evaluated at `P = 0` (`C_fe = 1 / (2 alpha t_fe) < 0` gives `m_nc < 1`, sub-60 mV/dec!).
    #[must_use]
    pub fn ncfet_body_factor(&self) -> Dimensionless {
        let c_fe_inv = 2.0 * self.alpha * self.thickness_m;
        Dimensionless::from_base(1.0 + self.c_ox_f_per_m2 * c_fe_inv)
    }

    /// Threshold voltage shifted by stored polarization state `P` (`+P_r` vs `-P_r`).
    #[must_use]
    pub fn threshold_at_polarization(&self, polarization_c_per_m2: f64) -> ElectricPotential {
        let v_fe = self.e_field(polarization_c_per_m2) * self.thickness_m;
        ElectricPotential::from_base(self.v_t0 - v_fe - polarization_c_per_m2 / self.c_ox_f_per_m2)
    }
}

/// Tunnel FET (TFET) Kane band-to-band tunneling model capable of sub-60 mV/dec subthreshold swing.
#[derive(Clone, Copy, Debug)]
pub struct Tfet {
    /// Kane prefactor `A_kane` (`A / V^2`).
    pub a_kane: f64,
    /// Kane exponential field constant `B_kane` (`V`).
    pub b_kane: f64,
    /// Effective tunneling turn-on voltage `V_off`.
    pub v_off: ElectricPotential,
    /// Drain saturation scale voltage `V_dsat`.
    pub v_dsat: ElectricPotential,
}

impl Tfet {
    /// Evaluate TFET drain current at `(vgs, vds)`.
    #[must_use]
    pub fn drain_current(&self, vgs: ElectricPotential, vds: ElectricPotential) -> ElectricCurrent {
        let vg = vgs.into_base();
        let vd = vds.into_base();
        let (v_eff, _) = smooth_pos(vg - self.v_off.into_base(), 0.015);
        let e_eff = v_eff + 0.05;
        let i_d = self.a_kane
            * v_eff
            * v_eff
            * (-self.b_kane / e_eff).exp()
            * (vd / self.v_dsat.into_base()).tanh();
        ElectricCurrent::from_base(i_d)
    }

    /// Steep subthreshold swing `S = (d log10(I_D) / dV_G)^{-1}` in V/decade at `vgs`.
    #[must_use]
    pub fn subthreshold_swing_v_per_dec(&self, vgs: ElectricPotential) -> f64 {
        let h = 1e-4;
        let v = vgs.into_base();
        let vd = ElectricPotential::from_base(1.0);
        let i_p = self
            .drain_current(ElectricPotential::from_base(v + h), vd)
            .into_base()
            .max(1e-30);
        let i_m = self
            .drain_current(ElectricPotential::from_base(v - h), vd)
            .into_base()
            .max(1e-30);
        let slope = (i_p.log10() - i_m.log10()) / (2.0 * h);
        if slope > 0.0 {
            slope.recip()
        } else {
            f64::INFINITY
        }
    }
}

/// Thin-film / organic / oxide semiconductor transistor (`a-Si`, `LTPS`, `IGZO`, `OFET`, `CNTFET`).
#[derive(Clone, Copy, Debug)]
pub struct ThinFilmFet {
    /// Base mobility-capacitance geometry gain `K_0`.
    pub k0: f64,
    /// Threshold voltage `V_t`.
    pub threshold: ElectricPotential,
    /// Power-law mobility exponent `gamma` (`0` = classical square-law, `0.3..1.0` = a-Si/IGZO/OFET).
    pub mobility_exponent: f64,
    /// Saturation knee `alpha` (`1/V`).
    pub alpha_per_v: f64,
}

impl ThinFilmFet {
    /// Evaluate drain current at `(vgs, vds)`.
    #[must_use]
    pub fn drain_current(&self, vgs: ElectricPotential, vds: ElectricPotential) -> ElectricCurrent {
        let (vov, _) = smooth_pos(vgs.into_base() - self.threshold.into_base(), 0.05);
        let exp = 2.0 + self.mobility_exponent;
        let id = self.k0 * vov.powf(exp) * (self.alpha_per_v * vds.into_base()).tanh();
        ElectricCurrent::from_base(id)
    }

    /// Stamp into a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let vgs = vdiff(gate, source);
        let vds = vdiff(drain, source);
        let vt = self.threshold.into_base();
        let exp = 2.0 + self.mobility_exponent;
        let vov = format!(
            "0.5 * (({vgs} - {vt:.17e}) + sqrt(({vgs} - {vt:.17e}) * ({vgs} - {vt:.17e}) + 0.0025))"
        );
        let expr_str = format!(
            "{:.17e} * pwr({vov}, {exp:.17e}) * tanh({:.17e} * ({vds}))",
            self.k0, self.alpha_per_v
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Btft"), [drain, source], expr)
    }
}

/// Ambipolar Graphene Field-Effect Transistor (GFET) with Dirac-point minimum conductivity.
#[derive(Clone, Copy, Debug)]
pub struct GrapheneFet {
    /// Dirac-point gate voltage `V_dirac`.
    pub v_dirac: ElectricPotential,
    /// Minimum drain-source conductance at the Dirac point `G_min`.
    pub g_min: ElectricConductance,
    /// Electron/hole ambipolar transconductance slope `k_amb` (`S/V`).
    pub k_amb_s_per_v: f64,
    /// Smooth Dirac rounding voltage `v_0` (`V`).
    pub v_round: f64,
}

impl GrapheneFet {
    /// Evaluate ambipolar V-shaped drain current at `(vgs, vds)`.
    #[must_use]
    pub fn drain_current(&self, vgs: ElectricPotential, vds: ElectricPotential) -> ElectricCurrent {
        let dv = vgs.into_base() - self.v_dirac.into_base();
        let g =
            self.g_min.into_base() + self.k_amb_s_per_v * (dv.hypot(self.v_round) - self.v_round);
        ElectricCurrent::from_base(g * vds.into_base())
    }

    /// Stamp into a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let vgs = vdiff(gate, source);
        let vds = vdiff(drain, source);
        let dv = format!("({vgs} - ({:.17e}))", self.v_dirac.into_base());
        let v0 = self.v_round;
        let expr_str = format!(
            "({:.17e} + {:.17e} * (sqrt({dv} * {dv} + {:.17e}) - {v0:.17e})) * ({vds})",
            self.g_min.into_base(),
            self.k_amb_s_per_v,
            v0 * v0
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bgfet"), [drain, source], expr)
    }
}

/// Cryogenic Single-Electron Transistor (SET) exhibiting Coulomb-blockade oscillations
/// periodic in gate charge `n_g = C_g V_g / e`.
#[derive(Clone, Copy, Debug)]
pub struct SingleElectronTransistor {
    /// Gate island capacitance `C_g`.
    pub gate_capacitance: Capacitance,
    /// Total island capacitance `C_sum > C_g`.
    pub total_capacitance: Capacitance,
    /// Tunnel junction conductance `G_t`.
    pub tunnel_conductance: ElectricConductance,
    /// Operating cryogenic temperature `T`.
    pub temperature: ThermodynamicTemperature,
}

impl SingleElectronTransistor {
    /// Single-electron charging energy `E_C = e^2 / (2 C_sum)`.
    #[must_use]
    pub fn charging_energy_j(&self) -> f64 {
        (Q_E * Q_E) / (2.0 * self.total_capacitance.into_base())
    }

    /// Coulomb-oscillation conductance `G(V_g)` in the thermally broadened Orthodox regime.
    #[must_use]
    pub fn conductance(&self, v_gate: ElectricPotential) -> ElectricConductance {
        let ng = self.gate_capacitance.into_base() * v_gate.into_base() / Q_E;
        let ec = self.charging_energy_j();
        let kt = K_B * self.temperature.into_base().max(1e-6);
        // Periodic distance to nearest half-integer degeneracy point n_g = k + 0.5.
        let delta = (ng - (ng.floor() + 0.5)).abs();
        let x = (ec * delta / kt).min(40.0);
        let shape = if x < 1e-4 {
            1.0 - x * x / 6.0
        } else {
            x / x.sinh()
        };
        ElectricConductance::from_base(0.5 * self.tunnel_conductance.into_base() * shape)
    }

    /// Stamp an approximate periodic Coulomb-oscillation SET between `[drain, gate, source]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [drain, gate, source]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let vgs = vdiff(gate, source);
        let vds = vdiff(drain, source);
        let period_v = Q_E / self.gate_capacitance.into_base();
        let ec_kt =
            (self.charging_energy_j() / (K_B * self.temperature.into_base().max(1e-6))).min(20.0);
        let g0 = 0.5 * self.tunnel_conductance.into_base();
        // Smooth periodic peak approximation matching peak conductance and exponential blockade valley.
        let arg = format!("{TAU:.17e} * ({vgs}) / {period_v:.17e}");
        let expr_str = format!(
            "{g0:.17e} * exp(-{:.17e} * (1 + cos({arg}))) * ({vds})",
            0.5 * ec_kt
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bset"), [drain, source], expr)
    }
}

/// Specialized gate/channel MOSFET variants: Floating-Gate (`FGMOS`/`CTF`), Dual-Gate, and `ISFET`/`BioFET`.
#[derive(Clone, Copy, Debug)]
pub struct IsfetBioFet {
    /// Base reference threshold voltage at `pH = ph_pzc`.
    pub base_threshold: ElectricPotential,
    /// Point of zero charge `pH_pzc` (e.g. `2.0` for SiO2, `6.0` for Si3N4).
    pub ph_pzc: f64,
    /// Nernst sensitivity factor `alpha_s in (0, 1]` (`~0.98` for Ta2O5/Al2O3 -> `~58 mV/pH`).
    pub sensitivity_factor: f64,
    /// Operating electrolyte temperature.
    pub temperature: ThermodynamicTemperature,
}

impl IsfetBioFet {
    /// Effective threshold voltage shifted by electrolyte `pH`:
    /// `V_th(pH) = V_th0 - ln(10) * (k_B T / q) * alpha_s * (pH - pH_pzc)`.
    #[must_use]
    pub fn threshold_at_ph(&self, ph: f64) -> ElectricPotential {
        let vt = K_OVER_Q * self.temperature.into_base();
        let shift = -LN_10 * vt * self.sensitivity_factor * (ph - self.ph_pzc);
        ElectricPotential::from_base(self.base_threshold.into_base() + shift)
    }
}

/// Floating-Gate MOSFET (`FGMOS` / Charge-Trap Flash) threshold-shift calculator.
#[derive(Clone, Copy, Debug)]
pub struct FloatingGateMosfet {
    /// Base unprogrammed threshold voltage.
    pub base_threshold: ElectricPotential,
    /// Control-gate to floating-gate coupling capacitance `C_cg`.
    pub control_capacitance: Capacitance,
    /// Total floating-gate capacitance `C_tot`.
    pub total_capacitance: Capacitance,
}

impl FloatingGateMosfet {
    /// Coupling ratio `alpha_cg = C_cg / C_tot`.
    #[must_use]
    pub fn coupling_ratio(&self) -> Dimensionless {
        Dimensionless::from_base(
            self.control_capacitance.into_base() / self.total_capacitance.into_base().max(1e-30),
        )
    }

    /// Programmed threshold voltage shift `dV_th = -Q_fg / C_cg` (stored electrons `Q_fg < 0` raise `V_th`).
    #[must_use]
    pub fn threshold_with_charge(&self, q_fg_coulombs: f64) -> ElectricPotential {
        ElectricPotential::from_base(
            self.base_threshold.into_base()
                - q_fg_coulombs / self.control_capacitance.into_base().max(1e-30),
        )
    }
}

/// Dual-gate MOSFET effective threshold voltage model.
#[derive(Clone, Copy, Debug)]
pub struct DualGateMosfet {
    /// Front-gate threshold voltage at zero back-gate bias.
    pub v_t1_0: ElectricPotential,
    /// Back-gate coupling factor `gamma_2 = C_back / C_front`.
    pub back_gate_coupling: Dimensionless,
}

impl DualGateMosfet {
    /// Effective front-gate threshold voltage for back-gate voltage `v_g2`.
    #[must_use]
    pub fn effective_threshold(&self, v_g2: ElectricPotential) -> ElectricPotential {
        ElectricPotential::from_base(
            self.v_t1_0.into_base() - self.back_gate_coupling.into_base() * v_g2.into_base(),
        )
    }
}
