//! Type-I, Type-II, and Type-III analog error-amplifier compensator synthesis, finite-GBW
//! fixed-point refinement, IEC 60063 E-series neighbor search, and multi-corner Bode
//! verification.
use super::OptimizeError;
use super::component_group::PreferredSeries;
use crate::components::OpAmpMacro;
use crate::nonlinear::{
    LoopGainPoint, LoopMarginLimits, NonlinearCircuit, NonlinearError, StabilityMargins,
    compute_stability_margins_with_unwrapped_phase,
};
use crate::{
    Capacitance, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency, Inductance, Time,
};
use electra_ac::{Complex64, Decibel, LogSweep};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const ZERO: Complex64 = Complex64::new(0.0, 0.0);
const ONE: Complex64 = Complex64::new(1.0, 0.0);

fn finite_pos(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

fn finite_nonneg(v: f64) -> bool {
    v.is_finite() && v >= 0.0
}

/// Small-signal control-to-output plant model `G_plant(s)` for compensator synthesis.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PlantModel {
    /// Continuous-conduction voltage-mode buck converter `G_vd(s) / V_ramp * e^{-s T_d}`.
    BuckVoltageMode {
        /// Input supply voltage `V_in`.
        v_in: ElectricPotential,
        /// PWM modulator ramp peak-to-peak voltage `V_ramp`.
        v_ramp: ElectricPotential,
        /// Output filter inductance `L`.
        inductance: Inductance,
        /// Output filter capacitance `C`.
        capacitance: Capacitance,
        /// Output capacitor equivalent series resistance `R_esr >= 0`.
        esr: ElectricalImpedance,
        /// Inductor winding DC resistance `R_L >= 0`.
        dcr: ElectricalImpedance,
        /// Equivalent load resistance `R_load > 0`.
        load_resistance: ElectricalImpedance,
        /// Switching frequency `f_sw`.
        switching_frequency: Frequency,
        /// Pure transport / modulator / digital delay `T_d >= 0`.
        delay: Time,
    },
    /// Continuous-conduction voltage-mode boost converter with exact CCM RHP zero
    /// `f_rhp = (R_load (1 - D)^2 - R_L) / (2 pi L)`.
    BoostVoltageMode {
        /// Input supply voltage `V_in`.
        v_in: ElectricPotential,
        /// Steady-state duty ratio `D in (0, 1)`.
        duty: Dimensionless,
        /// PWM modulator ramp peak-to-peak voltage `V_ramp`.
        v_ramp: ElectricPotential,
        /// Boost inductance `L`.
        inductance: Inductance,
        /// Output capacitance `C`.
        capacitance: Capacitance,
        /// Output capacitor ESR `R_esr >= 0`.
        esr: ElectricalImpedance,
        /// Inductor winding DCR `R_L >= 0`.
        dcr: ElectricalImpedance,
        /// Equivalent load resistance `R_load > 0`.
        load_resistance: ElectricalImpedance,
        /// Switching frequency `f_sw`.
        switching_frequency: Frequency,
        /// Pure transport / modulator / digital delay `T_d >= 0`.
        delay: Time,
    },
    /// Current-mode converter with Ridley sampling double-pole `1 / (1 + s/(w_n Q_p) + s^2/w_n^2)`
    /// at `w_n = pi f_sw` and optional RHP zero.
    CurrentMode {
        /// Current-loop transconductance gain `k_cs = dI_L / dV_c` (`A / V`, `> 0`).
        k_cs: f64,
        /// Equivalent load resistance `R_load > 0`.
        load_resistance: ElectricalImpedance,
        /// Output filter capacitance `C`.
        capacitance: Capacitance,
        /// Output capacitor ESR `R_esr >= 0`.
        esr: ElectricalImpedance,
        /// Switching frequency `f_sw`.
        switching_frequency: Frequency,
        /// Ridley sampling quality factor `Q_p > 0` (`1 / (pi (m_c D' - 0.5))`).
        q_p: f64,
        /// Optional right-half-plane zero frequency `f_rhp` (e.g. boost / flyback).
        rhp_zero: Option<Frequency>,
        /// Pure transport / sense / digital delay `T_d >= 0`.
        delay: Time,
    },
    /// Tabulated complex frequency response `(f_k, G_plant(j 2 pi f_k))`, log-frequency
    /// interpolated in log-magnitude and unwrapped phase.
    Tabulated {
        /// Strictly increasing frequency samples with complex plant gain.
        points: Vec<(Frequency, Complex64)>,
        /// Optional switching frequency for Nyquist ceiling checks.
        switching_frequency: Option<Frequency>,
        /// Optional RHP zero frequency for `f_c <= f_rhp / 4` ceiling checks.
        rhp_zero: Option<Frequency>,
    },
}

impl PlantModel {
    /// Validate physical parameter bounds for this plant model.
    pub fn validate(&self) -> Result<(), OptimizeError> {
        let bad = |msg: &str| Err(OptimizeError::InvalidSpec(msg.to_owned()));
        match self {
            Self::BuckVoltageMode {
                v_in,
                v_ramp,
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                switching_frequency,
                delay,
            } => {
                if !(finite_pos(v_in.into_base())
                    && finite_pos(v_ramp.into_base())
                    && finite_pos(inductance.into_base())
                    && finite_pos(capacitance.into_base())
                    && finite_nonneg(esr.into_base())
                    && finite_nonneg(dcr.into_base())
                    && finite_pos(load_resistance.into_base())
                    && finite_pos(switching_frequency.into_base())
                    && finite_nonneg(delay.into_base()))
                {
                    return bad("invalid BuckVoltageMode plant parameters");
                }
            }
            Self::BoostVoltageMode {
                v_in,
                duty,
                v_ramp,
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                switching_frequency,
                delay,
            } => {
                let d = duty.into_base();
                let dp = 1.0 - d;
                let r_load = load_resistance.into_base();
                let r_l = dcr.into_base();
                if !(finite_pos(v_in.into_base())
                    && d.is_finite()
                    && d > 0.0
                    && d < 1.0
                    && finite_pos(v_ramp.into_base())
                    && finite_pos(inductance.into_base())
                    && finite_pos(capacitance.into_base())
                    && finite_nonneg(esr.into_base())
                    && finite_nonneg(r_l)
                    && finite_pos(r_load)
                    && r_load * dp * dp > r_l
                    && finite_pos(switching_frequency.into_base())
                    && finite_nonneg(delay.into_base()))
                {
                    return bad(
                        "invalid BoostVoltageMode plant parameters (check D in (0,1) and R_load (1-D)^2 > R_L)",
                    );
                }
            }
            Self::CurrentMode {
                k_cs,
                load_resistance,
                capacitance,
                esr,
                switching_frequency,
                q_p,
                rhp_zero,
                delay,
            } => {
                if !(finite_pos(*k_cs)
                    && finite_pos(load_resistance.into_base())
                    && finite_pos(capacitance.into_base())
                    && finite_nonneg(esr.into_base())
                    && finite_pos(switching_frequency.into_base())
                    && finite_pos(*q_p)
                    && rhp_zero.is_none_or(|f| finite_pos(f.into_base()))
                    && finite_nonneg(delay.into_base()))
                {
                    return bad("invalid CurrentMode plant parameters");
                }
            }
            Self::Tabulated {
                points,
                switching_frequency,
                rhp_zero,
            } => {
                if points.len() < 2 {
                    return bad("Tabulated plant requires at least 2 frequency points");
                }
                for w in points.windows(2) {
                    if !(finite_pos(w[0].0.into_base())
                        && finite_pos(w[1].0.into_base())
                        && w[1].0 > w[0].0)
                    {
                        return bad(
                            "Tabulated plant frequencies must be finite and strictly increasing",
                        );
                    }
                }
                if !points.iter().all(|(_, g)| g.is_finite()) {
                    return bad("Tabulated plant gains must be finite");
                }
                if switching_frequency.is_some_and(|f| !finite_pos(f.into_base()))
                    || rhp_zero.is_some_and(|f| !finite_pos(f.into_base()))
                {
                    return bad("Tabulated plant switching_frequency / rhp_zero must be positive");
                }
            }
        }
        Ok(())
    }

    /// Exact CCM right-half-plane zero frequency `f_rhp`, if this plant has one.
    #[must_use]
    pub fn rhp_zero_frequency(&self) -> Option<Frequency> {
        match self {
            Self::BuckVoltageMode { .. } => None,
            Self::BoostVoltageMode {
                duty,
                inductance,
                dcr,
                load_resistance,
                ..
            } => {
                let dp = 1.0 - duty.into_base();
                let w_rhp = (load_resistance.into_base() * dp * dp - dcr.into_base())
                    / inductance.into_base();
                (w_rhp.is_finite() && w_rhp > 0.0).then(|| Frequency::from_base(w_rhp / TAU))
            }
            Self::CurrentMode { rhp_zero, .. } | Self::Tabulated { rhp_zero, .. } => *rhp_zero,
        }
    }

    /// Switching frequency `f_sw` of the plant, if known.
    #[must_use]
    pub fn switching_frequency(&self) -> Option<Frequency> {
        match self {
            Self::BuckVoltageMode {
                switching_frequency,
                ..
            }
            | Self::BoostVoltageMode {
                switching_frequency,
                ..
            }
            | Self::CurrentMode {
                switching_frequency,
                ..
            } => Some(*switching_frequency),
            Self::Tabulated {
                switching_frequency,
                ..
            } => *switching_frequency,
        }
    }

    /// Evaluate the small-signal plant transfer function `G_plant(j 2 pi f)`.
    #[must_use]
    pub fn eval(&self, freq: Frequency) -> Complex64 {
        let f = freq.into_base();
        let w = TAU * f;
        let s = Complex64::new(0.0, w);
        match self {
            Self::BuckVoltageMode {
                v_in,
                v_ramp,
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                delay,
                ..
            } => {
                let l = inductance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let r_l = dcr.into_base();
                let r_load = load_resistance.into_base();
                let z_l = Complex64::new(r_l, w * l);
                let z_c = Complex64::new(r_esr, 0.0) + ONE / (s * c);
                let z_o = (z_c * r_load) / (z_c + Complex64::new(r_load, 0.0));
                let g_mod = v_in.into_base() / v_ramp.into_base();
                let tf = (z_o / (z_l + z_o)) * g_mod;
                let phase = -w * delay.into_base();
                tf * Complex64::from_polar(1.0, phase)
            }
            Self::BoostVoltageMode {
                v_in,
                duty,
                v_ramp,
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                delay,
                ..
            } => {
                let dp = 1.0 - duty.into_base();
                let l = inductance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let r_l = dcr.into_base();
                let r_load = load_resistance.into_base();
                let v_o = v_in.into_base() * dp / (dp * dp + r_l / r_load);
                let z_l = Complex64::new(r_l, w * l);
                let z_c = Complex64::new(r_esr, 0.0) + ONE / (s * c);
                let z_o = (z_c * r_load) / (z_c + Complex64::new(r_load, 0.0));
                let num = ONE - z_l / (r_load * dp * dp);
                let den = ONE + z_l / (z_o * (dp * dp));
                let g_vd = (num / den) * (v_o / dp);
                let tf = g_vd / v_ramp.into_base();
                let phase = -w * delay.into_base();
                tf * Complex64::from_polar(1.0, phase)
            }
            Self::CurrentMode {
                k_cs,
                load_resistance,
                capacitance,
                esr,
                switching_frequency,
                q_p,
                rhp_zero,
                delay,
            } => {
                let r_load = load_resistance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let z_c = Complex64::new(r_esr, 0.0) + ONE / (s * c);
                let z_o = (z_c * r_load) / (z_c + Complex64::new(r_load, 0.0));
                // Ridley sampling double-pole at w_n = pi * f_sw.
                let w_n = PI * switching_frequency.into_base();
                let s_n = s / w_n;
                let h_e = ONE + s_n / *q_p + s_n * s_n;
                let mut tf = (z_o / h_e) * *k_cs;
                if let Some(f_rhp) = rhp_zero {
                    let w_rhp = TAU * f_rhp.into_base();
                    tf *= ONE - s / w_rhp;
                }
                let phase = -w * delay.into_base();
                tf * Complex64::from_polar(1.0, phase)
            }
            Self::Tabulated { points, .. } => {
                if f <= points[0].0.into_base() {
                    return points[0].1;
                }
                let last = points.len() - 1;
                if f >= points[last].0.into_base() {
                    return points[last].1;
                }
                let idx = points
                    .partition_point(|(pf, _)| pf.into_base() <= f)
                    .clamp(1, last);
                let (f0, g0) = points[idx - 1];
                let (f1, g1) = points[idx];
                let frac =
                    (f.ln() - f0.into_base().ln()) / (f1.into_base().ln() - f0.into_base().ln());
                let m0 = g0.norm();
                let m1 = g1.norm();
                if m0 > 0.0 && m1 > 0.0 {
                    let mag = (m0.ln() + frac * (m1.ln() - m0.ln())).exp();
                    let a0 = g0.arg();
                    let mut da = g1.arg() - a0;
                    while da <= -PI {
                        da += TAU;
                    }
                    while da > PI {
                        da -= TAU;
                    }
                    Complex64::from_polar(mag, a0 + frac * da)
                } else {
                    g0 * (1.0 - frac) + g1 * frac
                }
            }
        }
    }

    /// Unwrapped plant phase in degrees at `target_freq`.
    ///
    /// For analytic converter models, computes the exact unwrapped phase of each rational factor
    /// and adds `-2 pi f T_d` analytically so high-Q LC resonances and large transport delays
    /// never alias by `±360 deg`. For [`Self::Tabulated`], unwraps along the tabulated knots with
    /// second-quadrant initial unwrapping (`arg > +90 deg` mapped to `(-270 deg, -180 deg]`).
    fn unwrapped_phase_deg(&self, target_freq: Frequency) -> f64 {
        let f = target_freq.into_base();
        let w = TAU * f;
        match self {
            Self::BuckVoltageMode {
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                delay,
                ..
            } => {
                let l = inductance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let r_l = dcr.into_base();
                let r_load = load_resistance.into_base();
                let phi_esr = (w * r_esr * c).atan2(1.0);
                let re_d = (r_load + r_l) - w * w * l * c * (r_load + r_esr);
                let im_d = w * (l + c * (r_load * r_esr + r_l * (r_load + r_esr)));
                let phi_den = im_d.atan2(re_d);
                (phi_esr - phi_den - w * delay.into_base()).to_degrees()
            }
            Self::BoostVoltageMode {
                duty,
                inductance,
                capacitance,
                esr,
                dcr,
                load_resistance,
                delay,
                ..
            } => {
                let dp = 1.0 - duty.into_base();
                let l = inductance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let r_l = dcr.into_base();
                let r_load = load_resistance.into_base();
                let phi_rhp = (-w * l).atan2(r_load * dp * dp - r_l);
                let phi_esr = (w * r_esr * c).atan2(1.0);
                let re_d = (r_load * dp * dp + r_l) - w * w * l * c * (r_load + r_esr);
                let im_d = w * (l + c * (r_load * dp * dp * r_esr + r_l * (r_load + r_esr)));
                let phi_den = im_d.atan2(re_d);
                (phi_rhp + phi_esr - phi_den - w * delay.into_base()).to_degrees()
            }
            Self::CurrentMode {
                load_resistance,
                capacitance,
                esr,
                switching_frequency,
                q_p,
                rhp_zero,
                delay,
                ..
            } => {
                let r_load = load_resistance.into_base();
                let c = capacitance.into_base();
                let r_esr = esr.into_base();
                let w_n = PI * switching_frequency.into_base();
                let wn_ratio = w / w_n;
                let mut phi = (w * r_esr * c).atan2(1.0)
                    - (w * (r_load + r_esr) * c).atan2(1.0)
                    - (wn_ratio / *q_p).atan2(1.0 - wn_ratio * wn_ratio);
                if let Some(f_rhp) = rhp_zero {
                    phi += (-w).atan2(TAU * f_rhp.into_base());
                }
                phi -= w * delay.into_base();
                phi.to_degrees()
            }
            Self::Tabulated { points, .. } => {
                let wrap_pi = |mut d: f64| {
                    while d <= -PI {
                        d += TAU;
                    }
                    while d > PI {
                        d -= TAU;
                    }
                    d
                };
                let mut prev = points[0].1.arg();
                let mut acc = if prev > FRAC_PI_2 { prev - TAU } else { prev };
                if f <= points[0].0.into_base() {
                    return acc.to_degrees();
                }
                for idx in 1..points.len() {
                    let (f0, g0) = points[idx - 1];
                    let (f1, g1) = points[idx];
                    let a1 = g1.arg();
                    let d = wrap_pi(a1 - prev);
                    let f1_hz = f1.into_base();
                    if f <= f1_hz {
                        let f0_hz = f0.into_base();
                        let frac =
                            ((f.ln() - f0_hz.ln()) / (f1_hz.ln() - f0_hz.ln())).clamp(0.0, 1.0);
                        if g0.norm() > 0.0 && g1.norm() > 0.0 {
                            return (acc + frac * d).to_degrees();
                        }
                        let g_interp = g0 * (1.0 - frac) + g1 * frac;
                        return (acc + wrap_pi(g_interp.arg() - prev)).to_degrees();
                    }
                    acc += d;
                    prev = a1;
                }
                acc.to_degrees()
            }
        }
    }
}

/// Analog error-amplifier compensator topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CompensatorKind {
    /// Pure integrator (`R1`, `C1`): `0 deg` phase boost, `-20 dB/dec` slope.
    TypeI,
    /// Single-zero, single-pole integrator (`R1`, `R2`, `C1`, `C2`): up to `90 deg` phase boost.
    TypeII,
    /// Double-zero, double-pole integrator (`R1`, `R2`, `C1`, `C2`, `R3`, `C3`): up to `180 deg`
    /// phase boost for underdamped LC voltage-mode converters.
    TypeIII,
}

/// Passive component values of a Type-I, Type-II, or Type-III inverting op-amp compensator.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct CompensatorComponents {
    /// Topology kind.
    pub kind: CompensatorKind,
    /// Input series resistor `R1` (`in -> fb`).
    pub r1: ElectricalImpedance,
    /// Main feedback integrator capacitor `C1`.
    pub c1: Capacitance,
    /// Feedback zero resistor `R2` (in series with `C1` for Type-II / Type-III).
    pub r2: Option<ElectricalImpedance>,
    /// High-frequency feedback pole capacitor `C2` (`fb -> out` for Type-II / Type-III).
    pub c2: Option<Capacitance>,
    /// Input lead-network resistor `R3` (in series with `C3` parallel to `R1` for Type-III).
    pub r3: Option<ElectricalImpedance>,
    /// Input lead-network capacitor `C3` (Type-III only).
    pub c3: Option<Capacitance>,
}

impl CompensatorComponents {
    /// Construct a validated Type-I integrator compensator (`R1`, `C1`).
    pub fn type_i(r1: ElectricalImpedance, c1: Capacitance) -> Result<Self, OptimizeError> {
        let comp = Self {
            kind: CompensatorKind::TypeI,
            r1,
            c1,
            r2: None,
            c2: None,
            r3: None,
            c3: None,
        };
        comp.validate()?;
        Ok(comp)
    }

    /// Construct a validated Type-II compensator (`R1`, `R2`, `C1`, `C2`).
    pub fn type_ii(
        r1: ElectricalImpedance,
        r2: ElectricalImpedance,
        c1: Capacitance,
        c2: Capacitance,
    ) -> Result<Self, OptimizeError> {
        let comp = Self {
            kind: CompensatorKind::TypeII,
            r1,
            c1,
            r2: Some(r2),
            c2: Some(c2),
            r3: None,
            c3: None,
        };
        comp.validate()?;
        Ok(comp)
    }

    /// Construct a validated Type-III compensator (`R1`, `R2`, `C1`, `C2`, `R3`, `C3`).
    pub fn type_iii(
        r1: ElectricalImpedance,
        r2: ElectricalImpedance,
        c1: Capacitance,
        c2: Capacitance,
        r3: ElectricalImpedance,
        c3: Capacitance,
    ) -> Result<Self, OptimizeError> {
        let comp = Self {
            kind: CompensatorKind::TypeIII,
            r1,
            c1,
            r2: Some(r2),
            c2: Some(c2),
            r3: Some(r3),
            c3: Some(c3),
        };
        comp.validate()?;
        Ok(comp)
    }

    /// Validate that all required component values for `self.kind` are present, finite, and positive.
    pub fn validate(&self) -> Result<(), OptimizeError> {
        let bad = |msg: &str| Err(OptimizeError::InvalidSpec(msg.to_owned()));
        if !(finite_pos(self.r1.into_base()) && finite_pos(self.c1.into_base())) {
            return bad("compensator R1 and C1 must be finite and positive");
        }
        match self.kind {
            CompensatorKind::TypeI => Ok(()),
            CompensatorKind::TypeII => {
                if self.r2.is_some_and(|r| finite_pos(r.into_base()))
                    && self.c2.is_some_and(|c| finite_pos(c.into_base()))
                {
                    Ok(())
                } else {
                    bad("Type-II compensator requires positive R2 and C2")
                }
            }
            CompensatorKind::TypeIII => {
                if self.r2.is_some_and(|r| finite_pos(r.into_base()))
                    && self.c2.is_some_and(|c| finite_pos(c.into_base()))
                    && self.r3.is_some_and(|r| finite_pos(r.into_base()))
                    && self.c3.is_some_and(|c| finite_pos(c.into_base()))
                {
                    Ok(())
                } else {
                    bad("Type-III compensator requires positive R2, C2, R3, and C3")
                }
            }
        }
    }

    /// Input and feedback branch admittances `(Y_in(s), Y_fb(s))` at `s = j 2 pi f`.
    fn admittances(&self, freq: Frequency) -> (Complex64, Complex64) {
        let s = Complex64::new(0.0, TAU * freq.into_base());
        let r1 = self.r1.into_base();
        let c1 = self.c1.into_base();

        let y_in = match self.kind {
            CompensatorKind::TypeI | CompensatorKind::TypeII => Complex64::new(r1.recip(), 0.0),
            CompensatorKind::TypeIII => {
                let r3 = self.r3.unwrap().into_base();
                let c3 = self.c3.unwrap().into_base();
                let z_lead = Complex64::new(r3, 0.0) + ONE / (s * c3);
                Complex64::new(r1.recip(), 0.0) + ONE / z_lead
            }
        };

        let y_fb = match self.kind {
            CompensatorKind::TypeI => s * c1,
            CompensatorKind::TypeII | CompensatorKind::TypeIII => {
                let r2 = self.r2.unwrap().into_base();
                let c2 = self.c2.unwrap().into_base();
                let z_rc = Complex64::new(r2, 0.0) + ONE / (s * c1);
                s * c2 + ONE / z_rc
            }
        };

        (y_in, y_fb)
    }

    /// Exact inverting small-signal transfer function `V_out(j omega) / V_in(j omega)`.
    ///
    /// When `opamp` is `Some`, uses the exact finite-`R_in`, finite-`R_out`, single-pole
    /// `A(s) = A_0 / (1 + s / w_p1)` nodal equations matching [`OpAmpMacro::stamp`] around the
    /// linear region (`tanh'(0) = 1`). When `opamp` is `None`, returns the ideal `-Z_fb / Z_in`.
    #[must_use]
    pub fn eval_inverting_transfer(
        &self,
        freq: Frequency,
        opamp: Option<&OpAmpMacro>,
    ) -> Complex64 {
        let (y1, yf) = self.admittances(freq);
        let Some(oa) = opamp else {
            return -(y1 / yf);
        };
        let w = TAU * freq.into_base();
        let w_p1 = TAU * oa.dominant_pole().into_base();
        let a_s = Complex64::new(oa.dc_gain, 0.0) / Complex64::new(1.0, w / w_p1);
        let y_in_op = Complex64::new(oa.r_in.into_base().recip(), 0.0);
        let r_out = Complex64::new(oa.r_out.into_base(), 0.0);
        let r_out_yf = r_out * yf;
        let num = y1 * (r_out_yf - a_s);
        let den = (y1 + yf + y_in_op) * (r_out_yf + ONE) - yf * (r_out_yf - a_s);
        if den == ZERO { ZERO } else { num / den }
    }

    /// Non-inverting loop-gain factor `G_c(j omega) = -V_out(j omega) / V_in(j omega)` that
    /// multiplies `G_plant(j omega)` to form the open-loop return ratio `T(j omega)` (positive
    /// real at DC / `-90 deg` at low frequency for negative feedback).
    #[must_use]
    pub fn eval_loop_factor(&self, freq: Frequency, opamp: Option<&OpAmpMacro>) -> Complex64 {
        -self.eval_inverting_transfer(freq, opamp)
    }

    /// Stamp the passive compensator network and [`OpAmpMacro`] into a [`NonlinearCircuit`]
    /// between `[input, reference, output]` for closed-loop MNA verification via
    /// [`SmallSignal::loop_gain`](crate::nonlinear::SmallSignal::loop_gain).
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [input, reference, output]: [&str; 3],
        opamp: &OpAmpMacro,
    ) -> Result<(), NonlinearError> {
        let fb = format!("{name}_fb");
        circuit.add_resistor(&format!("{name}_R1"), [input, &fb], self.r1)?;
        match self.kind {
            CompensatorKind::TypeI => {
                circuit.add_capacitor(&format!("{name}_C1"), [&fb, output], self.c1)?;
            }
            CompensatorKind::TypeII => {
                let r2 = self.r2.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing R2 for Type-II compensator"))
                })?;
                let c2 = self.c2.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing C2 for Type-II compensator"))
                })?;
                let mid = format!("{name}_r2c1");
                circuit.add_resistor(&format!("{name}_R2"), [&fb, &mid], r2)?;
                circuit.add_capacitor(&format!("{name}_C1"), [&mid, output], self.c1)?;
                circuit.add_capacitor(&format!("{name}_C2"), [&fb, output], c2)?;
            }
            CompensatorKind::TypeIII => {
                let r2 = self.r2.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing R2 for Type-III compensator"))
                })?;
                let c2 = self.c2.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing C2 for Type-III compensator"))
                })?;
                let r3 = self.r3.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing R3 for Type-III compensator"))
                })?;
                let c3 = self.c3.ok_or_else(|| {
                    NonlinearError::Source(format!("{name}: missing C3 for Type-III compensator"))
                })?;
                let mid_fb = format!("{name}_r2c1");
                circuit.add_resistor(&format!("{name}_R2"), [&fb, &mid_fb], r2)?;
                circuit.add_capacitor(&format!("{name}_C1"), [&mid_fb, output], self.c1)?;
                circuit.add_capacitor(&format!("{name}_C2"), [&fb, output], c2)?;
                let mid_in = format!("{name}_r3c3");
                circuit.add_resistor(&format!("{name}_R3"), [input, &mid_in], r3)?;
                circuit.add_capacitor(&format!("{name}_C3"), [&mid_in, &fb], c3)?;
            }
        }
        opamp.stamp(circuit, &format!("{name}_U"), [reference, &fb, output])
    }

    /// Generate nominal plus all independent per-component tolerance corners (`2^k` sign
    /// combinations for `k` active resistors/capacitors: 5 for Type-I, 17 for Type-II, 65 for
    /// Type-III when both tolerances are positive).
    fn independent_corners(&self, r_tol: f64, c_tol: f64) -> Vec<Self> {
        let r_signs: &[f64] = if r_tol > 0.0 {
            &[1.0 - r_tol, 1.0 + r_tol]
        } else {
            &[1.0]
        };
        let c_signs: &[f64] = if c_tol > 0.0 {
            &[1.0 - c_tol, 1.0 + c_tol]
        } else {
            &[1.0]
        };
        let mut out = vec![*self];
        if r_tol == 0.0 && c_tol == 0.0 {
            return out;
        }
        let r1_b = self.r1.into_base();
        let c1_b = self.c1.into_base();
        match self.kind {
            CompensatorKind::TypeI => {
                for &sr1 in r_signs {
                    for &sc1 in c_signs {
                        out.push(Self {
                            kind: self.kind,
                            r1: ElectricalImpedance::from_base(r1_b * sr1),
                            c1: Capacitance::from_base(c1_b * sc1),
                            r2: None,
                            c2: None,
                            r3: None,
                            c3: None,
                        });
                    }
                }
            }
            CompensatorKind::TypeII => {
                let r2_b = self.r2.unwrap().into_base();
                let c2_b = self.c2.unwrap().into_base();
                for &sr1 in r_signs {
                    for &sr2 in r_signs {
                        for &sc1 in c_signs {
                            for &sc2 in c_signs {
                                out.push(Self {
                                    kind: self.kind,
                                    r1: ElectricalImpedance::from_base(r1_b * sr1),
                                    c1: Capacitance::from_base(c1_b * sc1),
                                    r2: Some(ElectricalImpedance::from_base(r2_b * sr2)),
                                    c2: Some(Capacitance::from_base(c2_b * sc2)),
                                    r3: None,
                                    c3: None,
                                });
                            }
                        }
                    }
                }
            }
            CompensatorKind::TypeIII => {
                let r2_b = self.r2.unwrap().into_base();
                let c2_b = self.c2.unwrap().into_base();
                let r3_b = self.r3.unwrap().into_base();
                let c3_b = self.c3.unwrap().into_base();
                for &sr1 in r_signs {
                    for &sr2 in r_signs {
                        for &sr3 in r_signs {
                            for &sc1 in c_signs {
                                for &sc2 in c_signs {
                                    for &sc3 in c_signs {
                                        out.push(Self {
                                            kind: self.kind,
                                            r1: ElectricalImpedance::from_base(r1_b * sr1),
                                            c1: Capacitance::from_base(c1_b * sc1),
                                            r2: Some(ElectricalImpedance::from_base(r2_b * sr2)),
                                            c2: Some(Capacitance::from_base(c2_b * sc2)),
                                            r3: Some(ElectricalImpedance::from_base(r3_b * sr3)),
                                            c3: Some(Capacitance::from_base(c3_b * sc3)),
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }
}

/// Synthesis target and passive-tolerance constraints for [`synthesize_compensator`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct CompensatorTarget {
    /// Compensator topology (`TypeI`, `TypeII`, or `TypeIII`).
    pub kind: CompensatorKind,
    /// Target open-loop unity-gain crossover frequency `f_c`.
    pub crossover_frequency: Frequency,
    /// Target phase margin at `f_c` in degrees (e.g. `60.0 deg`).
    pub target_phase_margin_deg: f64,
    /// Chosen input series resistor `R1` (sets impedance level of the passive network).
    pub r1: ElectricalImpedance,
    /// IEC 60063 preferred series used for E-series snapping (`E24`, `E96`, etc.).
    pub series: PreferredSeries,
    /// Relative resistor tolerance for corner verification (e.g. `0.01` for ±1%).
    pub resistor_tolerance: f64,
    /// Relative capacitor tolerance for corner verification (e.g. `0.05` for ±5%).
    pub capacitor_tolerance: f64,
    /// Optional finite-GBW / finite-`R_out` op-amp macromodel for fixed-point refinement and
    /// closed-loop verification.
    pub opamp: Option<OpAmpMacro>,
    /// Minimum acceptable stability-margin limits checked across all corners.
    pub margin_limits: LoopMarginLimits,
    /// Sweep density in points per decade (default `48`).
    pub points_per_decade: u32,
}

impl CompensatorTarget {
    /// Construct a compensator target with sensible defaults (`E96`, ±1% R, ±5% C, `48 pts/dec`).
    #[must_use]
    pub fn new(
        kind: CompensatorKind,
        crossover_frequency: Frequency,
        target_phase_margin_deg: f64,
        r1: ElectricalImpedance,
    ) -> Self {
        Self {
            kind,
            crossover_frequency,
            target_phase_margin_deg,
            r1,
            series: PreferredSeries::E96,
            resistor_tolerance: 0.01,
            capacitor_tolerance: 0.05,
            opamp: None,
            margin_limits: LoopMarginLimits::default(),
            points_per_decade: 48,
        }
    }

    /// Select the IEC 60063 E-series and passive tolerances.
    #[must_use]
    pub const fn with_series_and_tolerance(
        mut self,
        series: PreferredSeries,
        resistor_tolerance: f64,
        capacitor_tolerance: f64,
    ) -> Self {
        self.series = series;
        self.resistor_tolerance = resistor_tolerance;
        self.capacitor_tolerance = capacitor_tolerance;
        self
    }

    /// Attach a finite-GBW / finite-`R_out` [`OpAmpMacro`] for fixed-point refinement.
    #[must_use]
    pub const fn with_opamp(mut self, opamp: OpAmpMacro) -> Self {
        self.opamp = Some(opamp);
        self
    }

    /// Override stability-margin acceptance limits.
    #[must_use]
    pub const fn with_margin_limits(mut self, limits: LoopMarginLimits) -> Self {
        self.margin_limits = limits;
        self
    }
}

/// Completed compensator synthesis result with exact continuous values, E-series snapped values,
/// nominal margins, and worst-case multi-corner margins.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CompensatorDesign {
    /// Continuous (unsnapped) component values after Venable + finite-GBW refinement.
    pub continuous: CompensatorComponents,
    /// Best IEC 60063 E-series snapped component values selected from `[lo, hi]` neighbor search.
    pub snapped: CompensatorComponents,
    /// Number of finite-GBW fixed-point refinement iterations executed (`0` for ideal op-amp).
    pub gbw_iterations: usize,
    /// Nominal closed-loop Bode stability margins with `snapped` components on the nominal plant.
    pub nominal_margins: StabilityMargins,
    /// Worst-case stability margins across all passive tolerance corners × `plant_corners`.
    pub worst_corner_margins: StabilityMargins,
    /// Total number of `(passive_corner, plant_corner)` combinations verified.
    pub corners_checked: usize,
    /// True when nominal and every evaluated corner satisfy `target.margin_limits`.
    pub all_corners_pass: bool,
}

fn venable_synthesize(
    kind: CompensatorKind,
    f_c: f64,
    r1_ohm: f64,
    gain_need: f64,
    boost_deg: f64,
) -> Result<CompensatorComponents, OptimizeError> {
    if !(finite_pos(f_c) && finite_pos(r1_ohm) && finite_pos(gain_need)) {
        return Err(OptimizeError::InvalidSpec(
            "invalid crossover, R1, or required gain for Venable synthesis".into(),
        ));
    }
    let wc = TAU * f_c;
    match kind {
        CompensatorKind::TypeI => {
            let c1 = 1.0 / (wc * r1_ohm * gain_need);
            CompensatorComponents::type_i(
                ElectricalImpedance::from_base(r1_ohm),
                Capacitance::from_base(c1),
            )
        }
        CompensatorKind::TypeII => {
            let boost = boost_deg.clamp(1.0, 85.0).to_radians();
            let k = (0.25 * PI + 0.5 * boost).tan();
            let c2 = 1.0 / (wc * gain_need * k * r1_ohm);
            let c1 = c2 * (k * k - 1.0);
            let r2 = k / (wc * c1);
            CompensatorComponents::type_ii(
                ElectricalImpedance::from_base(r1_ohm),
                ElectricalImpedance::from_base(r2),
                Capacitance::from_base(c1),
                Capacitance::from_base(c2),
            )
        }
        CompensatorKind::TypeIII => {
            let boost = boost_deg.clamp(2.0, 165.0).to_radians();
            let sqrt_k = (0.25 * PI + 0.25 * boost).tan();
            let k = sqrt_k * sqrt_k;
            let c2 = 1.0 / (wc * gain_need * r1_ohm);
            let c1 = c2 * (k - 1.0);
            let r2 = sqrt_k / (wc * c1);
            let r3 = r1_ohm / (k - 1.0);
            let c3 = 1.0 / (wc * r3 * sqrt_k);
            CompensatorComponents::type_iii(
                ElectricalImpedance::from_base(r1_ohm),
                ElectricalImpedance::from_base(r2),
                Capacitance::from_base(c1),
                Capacitance::from_base(c2),
                ElectricalImpedance::from_base(r3),
                Capacitance::from_base(c3),
            )
        }
    }
}

fn build_sweep(
    plant: &PlantModel,
    f_c: f64,
    pts_per_decade: u32,
) -> Result<Vec<Frequency>, OptimizeError> {
    let f_min = (f_c * 1e-3).max(1e-6);
    let f_max_default = f_c * 1e3;
    let f_max = match plant.switching_frequency() {
        Some(f_sw) => f_max_default.max(f_sw.into_base() * 2.0),
        None => f_max_default,
    };
    let decades = (f_max / f_min).log10().max(1.0);
    let count = ((decades * f64::from(pts_per_decade.max(12))).ceil() as u32).max(24);
    let sweep = LogSweep::new(
        Frequency::from_base(f_min),
        Frequency::from_base(f_max),
        count,
    )
    .map_err(|e| OptimizeError::InvalidSpec(format!("invalid Bode sweep: {e}")))?;
    sweep
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| OptimizeError::InvalidSpec(format!("invalid Bode sweep sample: {e}")))
}

fn wrap_pi(mut d: f64) -> f64 {
    while d <= -PI {
        d += TAU;
    }
    while d > PI {
        d -= TAU;
    }
    d
}

fn evaluate_loop_margins(
    plant: &PlantModel,
    comp: &CompensatorComponents,
    opamp: Option<&OpAmpMacro>,
    freqs: &[Frequency],
) -> StabilityMargins {
    let mut points = Vec::with_capacity(freqs.len());
    let mut unwrapped_rad = Vec::with_capacity(freqs.len());

    // Track exact unwrapped compensator phase so Q2-initial tabulated plants combined with an
    // integrator and extreme high-Q / large-delay analytic plants never alias by ±360 deg.
    let mut prev_gc_arg = 0.0_f64;
    let mut acc_gc_arg = 0.0_f64;
    if let (Some(oa), Some(&first_f)) = (opamp, freqs.first()) {
        let f0 = first_f.into_base();
        let f_anchor = f0.min(oa.dominant_pole().into_base() * 0.05).max(1e-6);
        prev_gc_arg = comp
            .eval_loop_factor(Frequency::from_base(f_anchor), opamp)
            .arg();
        acc_gc_arg = if prev_gc_arg > FRAC_PI_2 {
            prev_gc_arg - TAU
        } else {
            prev_gc_arg
        };
        if f0 > f_anchor * 1.01 {
            let steps = 16u32;
            let ratio = f0 / f_anchor;
            for k in 1..steps {
                let fk =
                    Frequency::from_base(f_anchor * ratio.powf(f64::from(k) / f64::from(steps)));
                let a = comp.eval_loop_factor(fk, opamp).arg();
                acc_gc_arg += wrap_pi(a - prev_gc_arg);
                prev_gc_arg = a;
            }
        }
    }

    for &f in freqs {
        let gp = plant.eval(f);
        let gc = comp.eval_loop_factor(f, opamp);
        let phi_p = plant.unwrapped_phase_deg(f).to_radians();
        let phi_c = if opamp.is_some() {
            let a = gc.arg();
            acc_gc_arg += wrap_pi(a - prev_gc_arg);
            prev_gc_arg = a;
            acc_gc_arg
        } else {
            // Ideal Type-I/II/III compensator loop factor phase always lies in [-pi/2, +pi/2).
            gc.arg()
        };
        points.push(LoopGainPoint::from_complex(f, gp * gc));
        unwrapped_rad.push(phi_p + phi_c);
    }
    compute_stability_margins_with_unwrapped_phase(&points, &unwrapped_rad)
}

/// Synthesize a Type-I, Type-II, or Type-III compensator for `plant` meeting `target`, with
/// finite-GBW/`R_out` refinement, E-series `[lo, hi]` neighbor search, and multi-corner
/// verification across passive tolerances and `plant_corners`.
pub fn synthesize_compensator(
    plant: &PlantModel,
    target: &CompensatorTarget,
    plant_corners: &[PlantModel],
) -> Result<CompensatorDesign, OptimizeError> {
    plant.validate()?;
    for corner in plant_corners {
        corner.validate()?;
    }

    let f_c = target.crossover_frequency.into_base();
    let r1 = target.r1.into_base();
    if !(finite_pos(f_c)
        && finite_pos(r1)
        && target.target_phase_margin_deg.is_finite()
        && target.target_phase_margin_deg > 0.0
        && target.target_phase_margin_deg < 180.0
        && finite_nonneg(target.resistor_tolerance)
        && target.resistor_tolerance < 0.5
        && finite_nonneg(target.capacitor_tolerance)
        && target.capacitor_tolerance < 0.5)
    {
        return Err(OptimizeError::InvalidSpec(
            "invalid compensator target parameters or passive tolerances".into(),
        ));
    }

    if let Some(oa) = target.opamp.as_ref()
        && !(finite_pos(oa.dc_gain)
            && finite_pos(oa.gbw.into_base())
            && finite_pos(oa.r_in.into_base())
            && finite_nonneg(oa.r_out.into_base()))
    {
        return Err(OptimizeError::InvalidSpec(
            "invalid compensator op-amp parameters (require finite dc_gain > 0, gbw > 0, r_in > 0, r_out >= 0)".into(),
        ));
    }

    // Check RHP-zero (f_c <= f_rhp / 4) and Nyquist (f_c < f_sw / 2) ceilings across nominal + corners.
    for p in std::iter::once(plant).chain(plant_corners.iter()) {
        if let Some(f_rhp) = p.rhp_zero_frequency() {
            let ceil = f_rhp.into_base() * 0.25;
            if f_c > ceil {
                return Err(OptimizeError::InvalidSpec(format!(
                    "target crossover {f_c:.2} Hz exceeds RHP-zero ceiling f_rhp/4 = {ceil:.2} Hz"
                )));
            }
        }
        if let Some(f_sw) = p.switching_frequency() {
            let nyq = f_sw.into_base() * 0.5;
            if f_c >= nyq {
                return Err(OptimizeError::InvalidSpec(format!(
                    "target crossover {f_c:.2} Hz meets or exceeds Nyquist frequency f_sw/2 = {nyq:.2} Hz"
                )));
            }
        }
    }

    let g_p = plant.eval(target.crossover_frequency);
    let g_p_mag = g_p.norm();
    if !(g_p_mag.is_finite() && g_p_mag > 0.0) {
        return Err(OptimizeError::InvalidSpec(
            "plant gain at target crossover frequency is zero or non-finite".into(),
        ));
    }
    let gain_need = g_p_mag.recip();
    let phi_p_deg = plant.unwrapped_phase_deg(target.crossover_frequency);
    let boost_target = target.target_phase_margin_deg - phi_p_deg - 90.0;

    let mut continuous = venable_synthesize(target.kind, f_c, r1, gain_need, boost_target)?;

    // Up to 8-step fixed-point refinement for finite-GBW / finite-R_out OpAmpMacro.
    let mut gbw_iterations = 0usize;
    if let Some(oa) = target.opamp.as_ref() {
        let mut gain_req = gain_need;
        let mut boost_req = boost_target;
        for iter in 0..8 {
            let gc_actual = continuous.eval_loop_factor(target.crossover_frequency, Some(oa));
            let mag = gc_actual.norm();
            if !(mag.is_finite() && mag > 0.0) {
                break;
            }
            let mag_ratio = gain_need / mag;
            // Compensator loop factor has true phase <= +90 deg; principal angle > +90 deg
            // means finite-GBW pole lag has wrapped past -180 deg.
            let mut arg_deg = gc_actual.arg().to_degrees();
            if arg_deg > 90.0 {
                arg_deg -= 360.0;
            }
            let actual_boost = arg_deg + 90.0;
            let phase_err = boost_target - actual_boost;
            gbw_iterations = iter + 1;
            if (mag_ratio - 1.0).abs() < 1e-4 && phase_err.abs() < 0.05 {
                break;
            }
            gain_req *= mag_ratio.clamp(0.25, 4.0);
            match target.kind {
                CompensatorKind::TypeI => {}
                CompensatorKind::TypeII => {
                    boost_req = (boost_req + 0.7 * phase_err).clamp(1.0, 85.0);
                }
                CompensatorKind::TypeIII => {
                    boost_req = (boost_req + 0.7 * phase_err).clamp(2.0, 165.0);
                }
            }
            if let Ok(next) = venable_synthesize(target.kind, f_c, r1, gain_req, boost_req) {
                continuous = next;
            } else {
                break;
            }
        }
    }

    // Build Bode sweep for E-series neighbor search and multi-corner verification.
    let freqs = build_sweep(plant, f_c, target.points_per_decade)?;
    let r1_snapped = target.series.snap_nearest(continuous.r1.into_base());
    let c1_pair = target.series.snap_neighbors(continuous.c1.into_base());

    let mut candidates = Vec::new();
    match target.kind {
        CompensatorKind::TypeI => {
            for c1 in c1_pair {
                if let Ok(c) = CompensatorComponents::type_i(
                    ElectricalImpedance::from_base(r1_snapped),
                    Capacitance::from_base(c1),
                ) {
                    candidates.push(c);
                }
            }
        }
        CompensatorKind::TypeII => {
            let r2_pair = target
                .series
                .snap_neighbors(continuous.r2.unwrap().into_base());
            let c2_pair = target
                .series
                .snap_neighbors(continuous.c2.unwrap().into_base());
            for &r2 in &r2_pair {
                for &c1 in &c1_pair {
                    for &c2 in &c2_pair {
                        if let Ok(c) = CompensatorComponents::type_ii(
                            ElectricalImpedance::from_base(r1_snapped),
                            ElectricalImpedance::from_base(r2),
                            Capacitance::from_base(c1),
                            Capacitance::from_base(c2),
                        ) {
                            candidates.push(c);
                        }
                    }
                }
            }
        }
        CompensatorKind::TypeIII => {
            let r2_pair = target
                .series
                .snap_neighbors(continuous.r2.unwrap().into_base());
            let c2_pair = target
                .series
                .snap_neighbors(continuous.c2.unwrap().into_base());
            let r3_pair = target
                .series
                .snap_neighbors(continuous.r3.unwrap().into_base());
            let c3_pair = target
                .series
                .snap_neighbors(continuous.c3.unwrap().into_base());
            for &r2 in &r2_pair {
                for &c1 in &c1_pair {
                    for &c2 in &c2_pair {
                        for &r3 in &r3_pair {
                            for &c3 in &c3_pair {
                                if let Ok(c) = CompensatorComponents::type_iii(
                                    ElectricalImpedance::from_base(r1_snapped),
                                    ElectricalImpedance::from_base(r2),
                                    Capacitance::from_base(c1),
                                    Capacitance::from_base(c2),
                                    ElectricalImpedance::from_base(r3),
                                    Capacitance::from_base(c3),
                                ) {
                                    candidates.push(c);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let opamp_ref = target.opamp.as_ref();
    let score = |m: &StabilityMargins| -> (bool, f64) {
        let passes = target.margin_limits.satisfied_by(m);
        let fc_err = m
            .crossover_frequency
            .map_or(100.0, |fc| (fc.into_base() / f_c).ln().abs());
        let pm_err = m.phase_margin_deg.map_or(180.0, |pm| {
            (pm - target.target_phase_margin_deg).abs() / 45.0
        });
        let ms_pen = if m.peak_sensitivity.is_nan() {
            f64::NAN
        } else {
            (m.peak_sensitivity - target.margin_limits.max_sensitivity_peak).max(0.0)
        };
        (passes, fc_err + 0.5 * pm_err + 2.0 * ms_pen)
    };

    let mut best_comp = continuous;
    let mut best_margins = evaluate_loop_margins(plant, &continuous, opamp_ref, &freqs);
    let mut best_score = score(&best_margins);
    let mut first = true;
    for cand in candidates {
        let m = evaluate_loop_margins(plant, &cand, opamp_ref, &freqs);
        let sc = score(&m);
        let better = first
            || (sc.0 && !best_score.0)
            || (sc.0 == best_score.0
                && (sc.1 < best_score.1 || (!sc.1.is_nan() && best_score.1.is_nan())));
        if better {
            best_comp = cand;
            best_margins = m;
            best_score = sc;
            first = false;
        }
    }

    // Full independent per-component passive tolerance corners × plant_corners verification.
    let passive_corners =
        best_comp.independent_corners(target.resistor_tolerance, target.capacitor_tolerance);

    let mut worst = best_margins.clone();
    let mut corners_checked = 0usize;
    let mut all_corners_pass = true;
    for p in std::iter::once(plant).chain(plant_corners.iter()) {
        for c_corner in &passive_corners {
            let m = evaluate_loop_margins(p, c_corner, opamp_ref, &freqs);
            corners_checked += 1;
            if !target.margin_limits.satisfied_by(&m) {
                all_corners_pass = false;
            }
            if is_worse_lower_margin(worst.phase_margin_deg, m.phase_margin_deg) {
                worst.phase_margin_deg = m.phase_margin_deg;
                worst.crossover_frequency = m.crossover_frequency;
            }
            if let Some(gm) = m.gain_margin {
                let gm_db = gm.square_law_power().in_unit::<Decibel>();
                let take = match worst.gain_margin {
                    None => true,
                    Some(w) => {
                        let w_db = w.square_law_power().in_unit::<Decibel>();
                        gm_db.is_nan() || (!w_db.is_nan() && gm_db < w_db)
                    }
                };
                if take {
                    worst.gain_margin = Some(gm);
                    worst.phase_crossover_frequency = m.phase_crossover_frequency;
                }
            }
            if is_worse_lower_margin(
                worst.delay_margin.map(Time::into_base),
                m.delay_margin.map(Time::into_base),
            ) {
                worst.delay_margin = m.delay_margin;
            }
            if m.peak_sensitivity.is_nan()
                || (!worst.peak_sensitivity.is_nan() && m.peak_sensitivity > worst.peak_sensitivity)
            {
                worst.peak_sensitivity = m.peak_sensitivity;
                worst.peak_sensitivity_frequency = m.peak_sensitivity_frequency;
            }
            if m.peak_complementary_sensitivity.is_nan()
                || (!worst.peak_complementary_sensitivity.is_nan()
                    && m.peak_complementary_sensitivity > worst.peak_complementary_sensitivity)
            {
                worst.peak_complementary_sensitivity = m.peak_complementary_sensitivity;
                worst.peak_complementary_sensitivity_frequency =
                    m.peak_complementary_sensitivity_frequency;
            }
        }
    }

    Ok(CompensatorDesign {
        continuous,
        snapped: best_comp,
        gbw_iterations,
        nominal_margins: best_margins,
        worst_corner_margins: worst,
        corners_checked,
        all_corners_pass,
    })
}

/// Return `true` when `cand` is strictly worse than `worst` for a lower-is-worse stability
/// margin (`phase_margin_deg` or `delay_margin`).
///
/// Severity ranking (worst first):
/// 1. `Some(x)` with `x.is_nan()` (corrupted sweep -> `Level::Error`)
/// 2. `Some(x)` with `!x.is_finite() || x <= 0.0` (unstable -> `Level::Error`; smaller is worse)
/// 3. `None` (missing `0 dB` crossover -> fails `satisfied_by`, `Level::Warning / Open`)
/// 4. `Some(x)` with `x.is_finite() && x > 0.0` (positive finite margin; smaller is worse)
fn is_worse_lower_margin(worst: Option<f64>, cand: Option<f64>) -> bool {
    let rank = |v: Option<f64>| -> u8 {
        match v {
            Some(x) if x.is_nan() => 0,
            Some(x) if !x.is_finite() || x <= 0.0 => 1,
            None => 2,
            Some(_) => 3,
        }
    };
    let rw = rank(worst);
    let rc = rank(cand);
    if rc != rw {
        return rc < rw;
    }
    match (worst, cand) {
        (Some(w), Some(c)) if !w.is_nan() && !c.is_nan() => c < w,
        _ => false,
    }
}
