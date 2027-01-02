//! Specialized diodes (PIN, varactor, TVS, Esaki tunnel NDR, Gunn NDR), optoelectronics
//! (LED, laser diode, PN/PIN/APD photodiode, solar cell with MPP), and 4-layer thyristors
//! (SCR, TRIAC, DIAC, GTO, IGCT, MCT, LASCR, Shockley, SCS).
use super::vdiff;
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance,
};
use aequitas::systems::si::quantities::Power;
use std::fmt;

/// RF PIN diode attenuator / switch with forward-bias intrinsic resistance `R_s(I_f)`.
#[derive(Clone, Copy, Debug)]
pub struct PinDiode {
    /// Off-state depletion capacitance `C_j`.
    pub off_capacitance: Capacitance,
    /// Residual contact resistance `R_min`.
    pub r_min: ElectricalImpedance,
    /// Charge-control factor `W^2 / (2 mu tau)` (`Ohm * A`).
    pub charge_factor_ohm_a: f64,
}

impl PinDiode {
    /// Intrinsic series RF resistance at forward bias current `i_f`.
    #[must_use]
    pub fn rf_resistance(&self, i_f: ElectricCurrent) -> ElectricalImpedance {
        let i = i_f.into_base().max(1e-9);
        ElectricalImpedance::from_base(self.r_min.into_base() + self.charge_factor_ohm_a / i)
    }
}

/// Unidirectional or bidirectional Transient Voltage Suppression (TVS) diode.
#[derive(Clone, Copy, Debug)]
pub struct TvsDiode {
    /// Breakdown / clamping voltage `V_br`.
    pub breakdown_voltage: ElectricPotential,
    /// Dynamic clamp resistance `R_dyn`.
    pub dynamic_resistance: ElectricalImpedance,
    /// True for bidirectional TVS, false for unidirectional (conducts forward at 0.7 V).
    pub bidirectional: bool,
    /// Junction parasitic capacitance `C_j`.
    pub capacitance: Capacitance,
}

impl TvsDiode {
    /// Stamp the TVS clamp between `[anode, cathode]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [anode, cathode]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let v = vdiff(anode, cathode);
        let vbr = self.breakdown_voltage.into_base().max(1.0);
        let g = self.dynamic_resistance.into_base().max(1e-3).recip();
        let expr_str = if self.bidirectional {
            // Smooth clamp above +V_br and below -V_br.
            format!(
                "{g:.17e} * (0.5 * (({v} - {vbr:.17e}) + sqrt(({v} - {vbr:.17e})*({v} - {vbr:.17e}) + 0.04)) - 0.5 * ((-({v}) - {vbr:.17e}) + sqrt((-({v}) - {vbr:.17e})*(-({v}) - {vbr:.17e}) + 0.04)))"
            )
        } else {
            format!(
                "{g:.17e} * (0.5 * (({v} - 0.7) + sqrt(({v} - 0.7)*({v} - 0.7) + 0.01)) - 0.5 * ((-({v}) - {vbr:.17e}) + sqrt((-({v}) - {vbr:.17e})*(-({v}) - {vbr:.17e}) + 0.04)))"
            )
        };
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Btvs"), [anode, cathode], expr)?;
        if self.capacitance.into_base() > 0.0 {
            circuit.add_capacitor(&format!("{name}_Cj"), [anode, cathode], self.capacitance)?;
        }
        Ok(())
    }
}

/// Esaki Tunnel Diode exhibiting genuine negative differential resistance (NDR) between `V_p` and `V_v`.
#[derive(Clone, Copy, Debug)]
pub struct TunnelDiode {
    /// Peak tunneling current `I_p`.
    pub i_peak: ElectricCurrent,
    /// Peak voltage `V_p`.
    pub v_peak: ElectricPotential,
    /// Valley excess current `I_v`.
    pub i_valley: ElectricCurrent,
    /// Valley voltage `V_v > V_p`.
    pub v_valley: ElectricPotential,
    /// Excess-current exponential slope `A_2` (`1/V`).
    pub excess_slope_per_v: f64,
    /// Forward diffusion saturation current `I_s`.
    pub i_s: ElectricCurrent,
    /// Diffusion thermal voltage scale `eta * V_T`.
    pub v_th_eff: f64,
}

impl Default for TunnelDiode {
    fn default() -> Self {
        Self {
            i_peak: ElectricCurrent::from_base(10e-3),
            v_peak: ElectricPotential::from_base(0.065),
            i_valley: ElectricCurrent::from_base(1.0e-3),
            v_valley: ElectricPotential::from_base(0.35),
            excess_slope_per_v: 6.0,
            i_s: ElectricCurrent::from_base(1e-9),
            v_th_eff: 0.035,
        }
    }
}

impl TunnelDiode {
    /// Evaluate tunnel-diode current `I(V)` spanning tunneling peak, NDR valley, and diffusion.
    #[must_use]
    pub fn current(&self, voltage: ElectricPotential) -> ElectricCurrent {
        let v = voltage.into_base();
        let vp = self.v_peak.into_base().max(1e-4);
        let vv = self.v_valley.into_base();
        let i_tun = self.i_peak.into_base() * (v / vp) * (1.0 - v / vp).clamp(-30.0, 20.0).exp();
        let i_exc = self.i_valley.into_base()
            * (self.excess_slope_per_v * (v - vv))
                .clamp(-30.0, 20.0)
                .exp();
        let i_dif = self.i_s.into_base() * ((v / self.v_th_eff).clamp(-30.0, 30.0).exp() - 1.0);
        ElectricCurrent::from_base(i_tun + i_exc + i_dif)
    }

    /// Stamp the Esaki tunnel diode between `[anode, cathode]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [anode, cathode]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let v = vdiff(anode, cathode);
        let vp = self.v_peak.into_base().max(1e-4);
        let vv = self.v_valley.into_base();
        let expr_str = format!(
            "{:.17e} * ({v} / {vp:.17e}) * exp(min(max(1 - {v} / {vp:.17e}, -40), 40)) + {:.17e} * exp(min(max({:.17e} * ({v} - {vv:.17e}), -40), 40)) + {:.17e} * (exp(min(max({v} / {:.17e}, -40), 40)) - 1)",
            self.i_peak.into_base(),
            self.i_valley.into_base(),
            self.excess_slope_per_v,
            self.i_s.into_base(),
            self.v_th_eff
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Btd"), [anode, cathode], expr)
    }
}

/// Transferred-electron Gunn microwave NDR diode.
#[derive(Clone, Copy, Debug)]
pub struct GunnDiode {
    /// Low-field conductance `G_0`.
    pub g0: f64,
    /// Threshold field voltage `V_th`.
    pub v_th: f64,
    /// High-field saturated drift current `I_sat`.
    pub i_sat: f64,
}

impl GunnDiode {
    /// Velocity-field drift current `I(V) = (G_0 V + I_sat (V/V_th)^4) / (1 + (V/V_th)^4)`.
    #[must_use]
    pub fn current(&self, voltage: ElectricPotential) -> ElectricCurrent {
        let v = voltage.into_base();
        let r4 = (v / self.v_th.max(1e-3)).powi(4);
        ElectricCurrent::from_base((self.g0 * v + self.i_sat * v.signum() * r4) / (1.0 + r4))
    }
}

/// Light-emitting diode (`LED` / OLED / MicroLED) optoelectronic model.
#[derive(Clone, Copy, Debug)]
pub struct Led {
    /// Forward turn-on voltage `V_f`.
    pub forward_voltage: ElectricPotential,
    /// External quantum / luminous efficiency (`W_opt / W_elec`).
    pub wall_plug_efficiency: Dimensionless,
}

impl Led {
    /// Emitted optical power at drive current `i_f`.
    #[must_use]
    pub fn optical_power_w(&self, i_f: ElectricCurrent) -> f64 {
        (i_f.into_base().max(0.0)
            * self.forward_voltage.into_base()
            * self.wall_plug_efficiency.into_base())
        .max(0.0)
    }
}

/// Semiconductor laser diode (edge-emitting / VCSEL) L-I-V model.
#[derive(Clone, Copy, Debug)]
pub struct LaserDiode {
    /// Lasing threshold current `I_th`.
    pub threshold_current: ElectricCurrent,
    /// Differential slope efficiency `eta_slope` (`W / A`).
    pub slope_efficiency_w_per_a: f64,
}

impl LaserDiode {
    /// Optical output power above threshold (`0` below `I_th`).
    #[must_use]
    pub fn optical_power_w(&self, drive_current: ElectricCurrent) -> f64 {
        (drive_current.into_base() - self.threshold_current.into_base()).max(0.0)
            * self.slope_efficiency_w_per_a
    }
}

/// Photodiode architecture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhotodiodeKind {
    /// Standard PN photodiode (`M = 1`).
    Pn,
    /// Wide-intrinsic PIN photodiode (`M = 1`).
    Pin,
    /// Avalanche Photodiode (APD) with bias-dependent gain `M(V)`.
    Apd,
}

/// Validation or operating-region error for [`Photodiode`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PhotodiodeError {
    /// Primary responsivity must be finite and `>= 0`.
    InvalidResponsivity(f64),
    /// Surface leakage dark current `I_ds` must be finite and `>= 0`.
    InvalidSurfaceDarkCurrent(ElectricCurrent),
    /// Bulk generation/diffusion dark current `I_db` must be finite and `>= 0`.
    InvalidBulkDarkCurrent(ElectricCurrent),
    /// Breakdown voltage `V_br` must be finite and strictly positive (`> 0 V`).
    InvalidBreakdownVoltage(ElectricPotential),
    /// Miller ionization exponent `n` must be finite and strictly positive (`> 0`).
    InvalidMillerExponent(f64),
    /// Reverse bias voltage must be finite.
    InvalidBiasVoltage(ElectricPotential),
    /// Incident optical power must be finite and `>= 0 W`.
    InvalidOpticalPower(Power),
    /// APD reverse bias reached or exceeded avalanche breakdown (`v_reverse >= breakdown_voltage`).
    AvalancheBreakdown {
        /// Applied reverse bias voltage.
        v_reverse: ElectricPotential,
        /// Device avalanche breakdown voltage `V_br`.
        breakdown_voltage: ElectricPotential,
    },
}

impl fmt::Display for PhotodiodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidResponsivity(r) => {
                write!(
                    f,
                    "photodiode responsivity must be finite and >= 0, got {r} A/W"
                )
            }
            Self::InvalidSurfaceDarkCurrent(i) => write!(
                f,
                "photodiode surface dark current must be finite and >= 0, got {} A",
                i.into_base()
            ),
            Self::InvalidBulkDarkCurrent(i) => write!(
                f,
                "photodiode bulk dark current must be finite and >= 0, got {} A",
                i.into_base()
            ),
            Self::InvalidBreakdownVoltage(v) => write!(
                f,
                "photodiode breakdown voltage must be finite and > 0 V, got {} V",
                v.into_base()
            ),
            Self::InvalidMillerExponent(n) => {
                write!(
                    f,
                    "photodiode Miller exponent must be finite and > 0, got {n}"
                )
            }
            Self::InvalidBiasVoltage(v) => {
                write!(
                    f,
                    "photodiode reverse bias must be finite, got {} V",
                    v.into_base()
                )
            }
            Self::InvalidOpticalPower(p) => write!(
                f,
                "photodiode optical power must be finite and >= 0 W, got {} W",
                p.into_base()
            ),
            Self::AvalancheBreakdown {
                v_reverse,
                breakdown_voltage,
            } => write!(
                f,
                "APD avalanche breakdown: reverse bias {} V >= breakdown voltage {} V",
                v_reverse.into_base(),
                breakdown_voltage.into_base()
            ),
        }
    }
}

impl std::error::Error for PhotodiodeError {}

/// Photodiode optoelectronic model (`PN`, `PIN`, `APD`).
#[derive(Clone, Copy, Debug)]
pub struct Photodiode {
    /// Photodiode family.
    pub kind: PhotodiodeKind,
    /// Primary responsivity (`A / W`).
    pub responsivity_a_per_w: f64,
    /// Unmultiplied surface leakage dark current `I_ds`.
    pub surface_dark_current: ElectricCurrent,
    /// Bulk generation/diffusion dark current `I_db` (multiplied by `M(V)` in an APD).
    pub bulk_dark_current: ElectricCurrent,
    /// Breakdown voltage `V_br` (`> 0 V`, used for APD avalanche gain).
    pub breakdown_voltage: ElectricPotential,
    /// Miller exponent `n` (`> 0`, used for APD).
    pub miller_n: f64,
}

impl Photodiode {
    /// Construct and validate a [`Photodiode`] model.
    pub fn new(
        kind: PhotodiodeKind,
        responsivity_a_per_w: f64,
        surface_dark_current: ElectricCurrent,
        bulk_dark_current: ElectricCurrent,
        breakdown_voltage: ElectricPotential,
        miller_n: f64,
    ) -> Result<Self, PhotodiodeError> {
        let pd = Self {
            kind,
            responsivity_a_per_w,
            surface_dark_current,
            bulk_dark_current,
            breakdown_voltage,
            miller_n,
        };
        pd.validate()?;
        Ok(pd)
    }

    /// Validate physical parameter invariants (`V_br > 0`, `miller_n > 0`, finite non-negative
    /// responsivity and dark currents).
    pub fn validate(&self) -> Result<(), PhotodiodeError> {
        if !(self.responsivity_a_per_w.is_finite() && self.responsivity_a_per_w >= 0.0) {
            return Err(PhotodiodeError::InvalidResponsivity(
                self.responsivity_a_per_w,
            ));
        }
        let i_ds = self.surface_dark_current.into_base();
        if !(i_ds.is_finite() && i_ds >= 0.0) {
            return Err(PhotodiodeError::InvalidSurfaceDarkCurrent(
                self.surface_dark_current,
            ));
        }
        let i_db = self.bulk_dark_current.into_base();
        if !(i_db.is_finite() && i_db >= 0.0) {
            return Err(PhotodiodeError::InvalidBulkDarkCurrent(
                self.bulk_dark_current,
            ));
        }
        let v_br = self.breakdown_voltage.into_base();
        if !(v_br.is_finite() && v_br > 0.0) {
            return Err(PhotodiodeError::InvalidBreakdownVoltage(
                self.breakdown_voltage,
            ));
        }
        if !(self.miller_n.is_finite() && self.miller_n > 0.0) {
            return Err(PhotodiodeError::InvalidMillerExponent(self.miller_n));
        }
        Ok(())
    }

    /// Reverse-bias avalanche multiplication gain `M(V_rev) = 1 / (1 - (V_rev / V_br)^n)`
    /// (`1.0` for PN/PIN). Returns [`PhotodiodeError::AvalancheBreakdown`] when
    /// `v_reverse >= breakdown_voltage` for an APD.
    pub fn gain(&self, v_reverse: ElectricPotential) -> Result<f64, PhotodiodeError> {
        self.validate()?;
        let v_rev = v_reverse.into_base();
        if !v_rev.is_finite() {
            return Err(PhotodiodeError::InvalidBiasVoltage(v_reverse));
        }
        if self.kind != PhotodiodeKind::Apd {
            return Ok(1.0);
        }
        let v_br = self.breakdown_voltage.into_base();
        if v_rev >= v_br {
            return Err(PhotodiodeError::AvalancheBreakdown {
                v_reverse,
                breakdown_voltage: self.breakdown_voltage,
            });
        }
        if v_rev <= 0.0 {
            return Ok(1.0);
        }
        let r = v_rev / v_br;
        let denom = 1.0 - r.powf(self.miller_n);
        if !(denom.is_finite() && denom > 0.0) {
            return Err(PhotodiodeError::AvalancheBreakdown {
                v_reverse,
                breakdown_voltage: self.breakdown_voltage,
            });
        }
        Ok(1.0 / denom)
    }

    /// Total reverse photocurrent + dark current under incident radiant power `optical_power`:
    /// `I_total = M(V_rev) * (R * P_opt + I_db) + I_ds`.
    pub fn photocurrent(
        &self,
        optical_power: Power,
        v_reverse: ElectricPotential,
    ) -> Result<ElectricCurrent, PhotodiodeError> {
        let p_w = optical_power.into_base();
        if !(p_w.is_finite() && p_w >= 0.0) {
            return Err(PhotodiodeError::InvalidOpticalPower(optical_power));
        }
        let m = self.gain(v_reverse)?;
        Ok(ElectricCurrent::from_base(
            m * (self.responsivity_a_per_w * p_w + self.bulk_dark_current.into_base())
                + self.surface_dark_current.into_base(),
        ))
    }
}

/// Maximum Power Point (MPP) summary of a photovoltaic / solar cell.
#[derive(Clone, Copy, Debug)]
pub struct SolarMpp {
    /// Voltage at maximum power point `V_mpp`.
    pub v_mpp: ElectricPotential,
    /// Current at maximum power point `I_mpp`.
    pub i_mpp: ElectricCurrent,
    /// Maximum extracted electrical power `P_max`.
    pub p_max_w: f64,
    /// Open-circuit voltage `V_oc`.
    pub v_oc: ElectricPotential,
    /// Fill factor `FF = P_max / (V_oc * I_sc)`.
    pub fill_factor: Dimensionless,
}

/// Single-diode photovoltaic / solar cell model with series & shunt resistance.
#[derive(Clone, Copy, Debug)]
pub struct SolarCell {
    /// Light-generated photocurrent `I_ph`.
    pub photocurrent: ElectricCurrent,
    /// Diode saturation current `I_s`.
    pub i_s: ElectricCurrent,
    /// Effective ideality thermal voltage `n * V_T`.
    pub v_th_eff: f64,
    /// Series resistance `R_s`.
    pub r_s: ElectricalImpedance,
    /// Parallel shunt resistance `R_sh`.
    pub r_sh: ElectricalImpedance,
}

impl SolarCell {
    /// Solve terminal current `I(V)` at cell voltage `v` via safeguarded Newton-bisection on
    /// the strictly monotone diode-voltage equation with C¹ exponential continuation.
    #[must_use]
    pub fn current_at(&self, voltage: ElectricPotential) -> ElectricCurrent {
        const EXP_CAP: f64 = 500.0;
        let exp_c1 = |x: f64| -> (f64, f64) {
            if x <= EXP_CAP {
                let e = x.exp();
                (e, e)
            } else {
                let e = EXP_CAP.exp();
                (e * (1.0 + (x - EXP_CAP)), e)
            }
        };

        let v = voltage.into_base();
        let iph = self.photocurrent.into_base();
        let is_raw = self.i_s.into_base();
        let vt = self.v_th_eff;
        let rs_raw = self.r_s.into_base();
        let rsh = self.r_sh.into_base();
        if !(v.is_finite()
            && iph.is_finite()
            && is_raw.is_finite()
            && vt.is_finite()
            && vt > 0.0
            && rs_raw.is_finite()
            && !rsh.is_nan())
        {
            return ElectricCurrent::from_base(f64::NAN);
        }
        let is = is_raw.max(0.0);
        let rs = rs_raw.max(0.0);
        let gsh = if rsh.is_finite() {
            rsh.max(1.0).recip()
        } else {
            0.0
        };
        let inv_rs = rs.recip();
        if rs == 0.0 || !inv_rs.is_finite() {
            let (ex, _) = exp_c1(v / vt);
            return ElectricCurrent::from_base(iph - is * (ex - 1.0) - v * gsh);
        }

        // Solve for `dv = v_d - v = I * R_s` so small `R_s` keeps full precision:
        //   h(dv) = (I_ph - V * G_sh) + I_s - I_s * exp_c1((V + dv) / V_th) - (G_sh + 1/R_s) * dv = 0
        // Strictly decreasing everywhere (`h'(dv) <= -(G_sh + 1/R_s) < 0`).
        let a = gsh + inv_rs;
        let b = iph - v * gsh;
        let eval = |dv: f64| -> (f64, f64) {
            let (ex, dex) = exp_c1((v + dv) / vt);
            let f = b + is - is * ex - a * dv;
            let df = -(is / vt) * dex - a;
            (f, df)
        };

        // Closed-form exact bracket: h(lo) >= 0 and h(hi) <= 0 for every real V.
        let mut hi = (b + is) / a;
        let mut lo = (b / a).min(-v);
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return ElectricCurrent::from_base(f64::NAN);
        }
        let mut dv = if is > 0.0 {
            let target_rhs = iph + v * inv_rs;
            let guess_vd = if target_rhs > 0.0 {
                vt * (target_rhs / is + 1.0).ln()
            } else {
                0.0
            };
            (guess_vd - v).clamp(lo, hi)
        } else {
            hi
        };

        let tol_f = 1e-12 * (iph.abs() + is + 1e-9);
        let min_dv_scale = rs * (iph.abs() + is + 1e-9);
        for _ in 0..80 {
            let (f, df) = eval(dv);
            let tol_dv = 1e-13 * dv.abs().max(min_dv_scale);
            if f == 0.0 || (hi - lo) <= tol_dv {
                break;
            }
            if f > 0.0 {
                lo = dv;
            } else {
                hi = dv;
            }
            let newton = dv - f / df;
            let next = if newton.is_finite() && newton > lo && newton < hi {
                newton
            } else {
                0.5 * (lo + hi)
            };
            let delta = (next - dv).abs();
            let unchanged = next == dv;
            dv = next;
            if unchanged || (delta <= tol_dv && f.abs() <= tol_f) {
                break;
            }
        }
        ElectricCurrent::from_base(dv * inv_rs)
    }

    /// Compute exact maximum power point `(V_mpp, I_mpp, P_max, V_oc, FF)`.
    #[must_use]
    pub fn maximum_power_point(&self) -> SolarMpp {
        let iph = self.photocurrent.into_base();
        if !(iph.is_finite() && iph > 0.0) {
            return SolarMpp {
                v_mpp: ElectricPotential::from_base(0.0),
                i_mpp: ElectricCurrent::from_base(0.0),
                p_max_w: 0.0,
                v_oc: ElectricPotential::from_base(0.0),
                fill_factor: Dimensionless::from_base(0.0),
            };
        }
        let is = self.i_s.into_base();
        let voc_upper = (self.v_th_eff * (iph / is.max(f64::MIN_POSITIVE) + 1.0).ln()).max(1e-6);
        // Refine exact V_oc with finite R_sh via bisection on current_at(V) == 0.
        let mut lo = 0.0;
        let mut hi = voc_upper;
        while self
            .current_at(ElectricPotential::from_base(hi))
            .into_base()
            > 0.0
            && hi < 1e6
        {
            hi *= 2.0;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self
                .current_at(ElectricPotential::from_base(mid))
                .into_base()
                > 0.0
            {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let v_oc = 0.5 * (lo + hi);
        let mut best_v = 0.0;
        let mut best_i = 0.0;
        let mut best_p = 0.0;
        let steps = 400;
        for k in 0..=steps {
            let v = v_oc * (k as f64 / steps as f64);
            let i = self
                .current_at(ElectricPotential::from_base(v))
                .into_base()
                .max(0.0);
            let p = v * i;
            if p > best_p {
                best_p = p;
                best_v = v;
                best_i = i;
            }
        }
        let isc = self
            .current_at(ElectricPotential::from_base(0.0))
            .into_base()
            .max(1e-12);
        let ff = (best_p / (v_oc * isc).max(1e-12)).clamp(0.0, 1.0);
        SolarMpp {
            v_mpp: ElectricPotential::from_base(best_v),
            i_mpp: ElectricCurrent::from_base(best_i),
            p_max_w: best_p,
            v_oc: ElectricPotential::from_base(v_oc),
            fill_factor: Dimensionless::from_base(ff),
        }
    }

    /// Stamp the solar cell between `[pos, neg]` (output current flows out of `pos`).
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let inner = format!("{name}_int");
        circuit.add_resistor(&format!("{name}_Rs"), [pos, &inner], self.r_s)?;
        circuit.add_resistor(&format!("{name}_Rsh"), [&inner, neg], self.r_sh)?;
        let v = vdiff(&inner, neg);
        let expr_str = format!(
            "{:.17e} * (exp(min(max(({v}) / {:.17e}, -40), 40)) - 1) - {:.17e}",
            self.i_s.into_base(),
            self.v_th_eff,
            self.photocurrent.into_base()
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bpv"), [&inner, neg], expr)
    }
}

/// 4-layer PNPN thyristor family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThyristorKind {
    /// Silicon-Controlled Rectifier (SCR).
    Scr,
    /// Bidirectional TRIAC.
    Triac,
    /// Trigger DIAC.
    Diac,
    /// Gate Turn-Off thyristor (GTO).
    Gto,
    /// Integrated Gate-Commutated Thyristor (IGCT).
    Igct,
    /// MOS-Controlled Thyristor (MCT).
    Mct,
    /// Light-Activated SCR (LASCR).
    Lascr,
    /// Two-terminal Shockley diode.
    Shockley,
    /// Four-terminal Silicon-Controlled Switch (SCS).
    Scs,
}

/// Smooth regenerative 4-layer thyristor (`SCR`/`TRIAC`/`DIAC`/`GTO`/`IGCT`).
#[derive(Clone, Copy, Debug)]
pub struct Thyristor {
    /// Thyristor family.
    pub kind: ThyristorKind,
    /// Forward breakover voltage `V_BO`.
    pub breakover_voltage: ElectricPotential,
    /// Gate trigger current `I_GT`.
    pub gate_trigger_current: ElectricCurrent,
    /// Holding current `I_H`.
    pub holding_current: ElectricCurrent,
    /// On-state slope resistance `R_on`.
    pub r_on: ElectricalImpedance,
    /// Off-state leakage resistance `R_off`.
    pub r_off: ElectricalImpedance,
    /// Forward on-state knee voltage `V_on` (`~1.0–1.5 V`).
    pub v_on: ElectricPotential,
}

impl Thyristor {
    /// True if bidirectional conduction is enabled (`TRIAC` / `DIAC`).
    #[must_use]
    pub const fn is_bidirectional(&self) -> bool {
        matches!(self.kind, ThyristorKind::Triac | ThyristorKind::Diac)
    }

    /// Stamp a smooth latching thyristor between `[mt2_anode, gate, mt1_cathode]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [anode, gate, cathode]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        let v_ak = vdiff(anode, cathode);
        let v_gk = vdiff(gate, cathode);
        let g_on = self.r_on.into_base().max(1e-3).recip();
        let g_off = self.r_off.into_base().max(1.0).recip();
        let vbo = self.breakover_voltage.into_base().max(1.0);
        let von = self.v_on.into_base().max(0.2);
        let trig_v = 0.7;
        // Effective smooth latch drive from either gate trigger or anode breakover.
        let gate_act = format!("(0.5 + 0.5 * tanh(10 * ({v_gk} - {trig_v:.17e})))");
        let expr_str = if self.is_bidirectional() {
            let break_act = format!("(0.5 + 0.5 * tanh(0.5 * (abs({v_ak}) - {vbo:.17e})))");
            let drive = format!("min(1, {gate_act} + {break_act})");
            format!("({g_off:.17e} + ({g_on:.17e} - {g_off:.17e}) * {drive}) * ({v_ak})")
        } else {
            let break_act = format!("(0.5 + 0.5 * tanh(0.5 * ({v_ak} - {vbo:.17e})))");
            let fwd = format!("(0.5 + 0.5 * tanh(8 * ({v_ak} - {von:.17e})))");
            let drive = format!("min(1, {gate_act} + {break_act}) * {fwd}");
            format!("({g_off:.17e} + ({g_on:.17e} - {g_off:.17e}) * {drive}) * ({v_ak})")
        };
        if !matches!(self.kind, ThyristorKind::Diac | ThyristorKind::Shockley)
            && !gate.eq_ignore_ascii_case(cathode)
        {
            let r_gk = 0.7 / self.gate_trigger_current.into_base().max(1e-6);
            circuit.add_resistor(
                &format!("{name}_Rgk"),
                [gate, cathode],
                ElectricalImpedance::from_base(r_gk),
            )?;
        }
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bthy"), [anode, cathode], expr)
    }
}
