//! Native pure-Rust CMC BSIM-CMG multi-gate FinFET / GAAFET compact model (`LEVEL=72`, `#433`).
//!
//! Implements the unified multi-gate surface-potential / normalized-charge compact model
//! directly on [`CompactModelPlugin`] with zero `unsafe` code and zero external dependencies:
//! - Four multi-gate geometries via [`BsimCmgGeomod`]: double-gate (`0`), triple-gate FinFET (`1`),
//!   quadruple-gate (`2`), and cylindrical gate-all-around (`3`).
//! - Globally convergent Halley solver in `u = ln(q)` paired with exact Implicit Function Theorem
//!   (IFT) differentiation in [`Dual<5>`] for machine-precision resistive and reactive Jacobians.
//! - Quantum mechanical confinement (`QMFACTOR`), polarity-consistent flatband voltage (`PHIG`,
//!   `KT1`), explicit `NSD`/`NBODY` built-in potential short-channel shift (`DVT0`, `DVT1`),
//!   symmetric DIBL (`ETA0`, `DROUT`), vertical-field mobility degradation (`U0`, `UA`, `EU`,
//!   `UD`, `UTE`), symmetric velocity saturation (`VSAT`, `MEXP`, `PTWG`, `AT`), and smooth
//!   channel-length modulation (`PCLM`).
//! - Charge-conserving closed-form Ward–Dutton terminal charges (`sum Q == 0`) with overlap and
//!   junction capacitances.
//! - Optional 4-terminal internal or 5-terminal (`[D, G, S, B, T]`) electrothermal self-heating
//!   (`SHMOD=1`, `RTH0 > 0`, `CTH0`), with temperature-dependent internal extrinsic resistances
//!   (`RD`, `RS`, `RG`) vs isothermal `lead_resistances()` when self-heating is inactive.
//! - Exact Nyquist-preserving channel thermal noise, `M`-scaled `1/f^EF` flicker noise, and
//!   self-heated internal extrinsic resistor Johnson noise.

mod physics;
mod plugin;

use super::compact::DynCompactCharge;
use super::{Polarity, ThermodynamicTemperature, not_negative, positive};
use crate::ElectricalImpedance;
use std::f64::consts::PI;

pub(super) const K_B: f64 = 1.380_649e-23;
pub(super) const Q_E: f64 = 1.602_176_634e-19;
pub(super) const HBAR: f64 = 1.054_571_817e-34;
pub(super) const M_0: f64 = 9.109_383_701_5e-31;
pub(super) const EPS_0: f64 = 8.854_187_812_8e-12;
pub(super) const EPS_SI: f64 = 11.7 * EPS_0;
pub(super) const EPS_OX: f64 = 3.9 * EPS_0;
pub(super) const T_REF_NI: f64 = 300.15;
pub(super) const CHI_SI: f64 = 4.05;

/// Multi-gate channel cross-section geometry selector (`GEOMOD`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BsimCmgGeomod {
    /// `GEOMOD = 0`: Double-gate (`W_fin = 2 * HFIN`).
    DoubleGate = 0,
    /// `GEOMOD = 1`: Triple-gate FinFET (`W_fin = 2 * HFIN + TFIN`).
    #[default]
    FinFet = 1,
    /// `GEOMOD = 2`: Quadruple-gate (`W_fin = 2 * HFIN + 2 * TFIN`).
    QuadGate = 2,
    /// `GEOMOD = 3`: Cylindrical Gate-All-Around nanowire (`W_fin = pi * TFIN`).
    CylindricalGaa = 3,
}

impl BsimCmgGeomod {
    /// Decode integer `GEOMOD` card value (`0..=3`).
    #[must_use]
    pub fn from_code(code: i32) -> Option<Self> {
        match code {
            0 => Some(Self::DoubleGate),
            1 => Some(Self::FinFet),
            2 => Some(Self::QuadGate),
            3 => Some(Self::CylindricalGaa),
            _ => None,
        }
    }
}

/// Parameters of a CMC BSIM-CMG multi-gate FinFET / GAAFET (`LEVEL=72`) at reference
/// temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BsimCmgSpec {
    /// N-channel (`NMOS`) or P-channel (`PMOS`) polarity.
    pub polarity: Polarity,
    /// Multi-gate channel geometry (`GEOMOD`, default `FinFet`).
    pub geomod: BsimCmgGeomod,
    /// Number of caller-visible external terminals: `4` (`[D, G, S, B]`) or `5` (`[D, G, S, B, T]`).
    pub external_terminals: usize,
    /// Drawn gate length `L` (`m`, default `30e-9`).
    pub length: f64,
    /// Channel-length offset `LINT` (`m`, default `0.0`; `L_eff = L - 2 * LINT`).
    pub lint: f64,
    /// Number of parallel fins per instance `NFIN` (`> 0`, default `10.0`).
    pub nfin: f64,
    /// Fin thickness / cylindrical diameter `TFIN` (`m`, default `10e-9`).
    pub tfin: f64,
    /// Fin height `HFIN` (`m`, default `30e-9`).
    pub hfin: f64,
    /// Equivalent gate oxide thickness `EOT` (`m`, default `1.0e-9`).
    pub eot: f64,
    /// Parallel device multiplier `M` (`> 0`, default `1.0`).
    pub multiplier: f64,
    /// Gate workfunction `PHIG` (`eV`, default `4.35` NMOS / `4.80` PMOS).
    pub phig: f64,
    /// Channel body doping concentration `NBODY` (`m^-3`, default `1e22`).
    pub nbody: f64,
    /// Source/drain doping concentration `NSD` (`m^-3`, default `2e26`).
    pub nsd: f64,
    /// Quantum confinement prefactor `QMFACTOR` (`>= 0`, default `0.0`).
    pub qmfactor: f64,
    /// Short-channel threshold-shift coefficient `DVT0` (`>= 0`, default `0.5`).
    pub dvt0: f64,
    /// Short-channel decay exponent `DVT1` (`> 0`, default `0.6`).
    pub dvt1: f64,
    /// Drain-induced barrier lowering (DIBL) coefficient `ETA0` (`>= 0`, default `0.08`).
    pub eta0: f64,
    /// DIBL decay exponent `DROUT` (`> 0`, default `1.06`).
    pub drout: f64,
    /// Low-field carrier mobility `U0` (`m^2/(V·s)`, default `0.03` NMOS / `0.025` PMOS).
    pub u0: f64,
    /// Phonon/surface-roughness vertical-field mobility coefficient `UA` (`>= 0`, default `0.3`).
    pub ua: f64,
    /// Vertical-field mobility exponent `EU` (`> 0`, default `2.5`).
    pub eu: f64,
    /// Coulomb scattering mobility degradation coefficient `UD` (`>= 0`, default `0.0`).
    pub ud: f64,
    /// Carrier saturation velocity `VSAT` (`m/s`, default `1.0e5`).
    pub vsat: f64,
    /// Velocity-saturation smoothing exponent `MEXP` (`>= 2`, default `4.0`).
    pub mexp: f64,
    /// Gate-bias saturation velocity modulation `PTWG` (`V^-1`, default `0.0`).
    pub ptwg: f64,
    /// Channel-length modulation coefficient `PCLM` (`>= 0`, default `0.013`).
    pub pclm: f64,
    /// Extrinsic drain resistance `RD` per unit multiplier (`Ω`, default `0.0`).
    pub rd: f64,
    /// Extrinsic source resistance `RS` per unit multiplier (`Ω`, default `0.0`).
    pub rs: f64,
    /// Extrinsic gate resistance `RG` per unit multiplier (`Ω`, default `0.0`).
    pub rg: f64,
    /// Gate-source overlap/fringe capacitance per unit width `CGSO` (`F/m`, default `0.0`).
    pub cgso: f64,
    /// Gate-drain overlap/fringe capacitance per unit width `CGDO` (`F/m`, default `0.0`).
    pub cgdo: f64,
    /// Gate-body overlap capacitance per unit length `CGBO` (`F/m`, default `0.0`).
    pub cgbo: f64,
    /// Source/drain-to-body junction saturation current `JS` (`A`, default `1e-14`).
    pub js: f64,
    /// Junction ideality factor `NJ` (`> 0`, default `1.0`).
    pub nj: f64,
    /// Zero-bias source-body junction capacitance `CJS` (`F`, default `0.0`).
    pub cjs: f64,
    /// Zero-bias drain-body junction capacitance `CJD` (`F`, default `0.0`).
    pub cjd: f64,
    /// Junction built-in potential `PB` (`V`, default `0.8`).
    pub pb: f64,
    /// Junction grading coefficient `MJ` (`0 < MJ < 0.95`, default `0.5`).
    pub mj: f64,
    /// Reference parameter extraction temperature `TNOM` (`K`, default `300.15`).
    pub tnom: ThermodynamicTemperature,
    /// Threshold / flatband temperature coefficient `KT1` (`V`, default `-0.11`).
    pub kt1: f64,
    /// Mobility temperature exponent `UTE` (default `-1.5`).
    pub ute: f64,
    /// Saturation velocity temperature coefficient `AT` (default `-1.5e-3`).
    pub at: f64,
    /// Self-heating selector `SHMOD` (`0` = off, `1` = on when `RTH0 > 0`).
    pub shmod: u8,
    /// Thermal resistance `RTH0` (`K/W`, default `0.0`; active when `shmod == 1 && rth0 > 0`).
    pub rth0: f64,
    /// Thermal capacitance `CTH0` (`J/K`, default `1e-5`).
    pub cth0: f64,
    /// Flicker noise coefficient `KF` (`>= 0`, default `0.0`).
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
    /// Flicker noise frequency exponent `EF` (`> 0`, default `1.0`).
    pub ef: f64,
}

impl BsimCmgSpec {
    /// Standard BSIM-CMG defaults for an N-channel or P-channel FinFET (`GEOMOD=1`, 4 terminals).
    #[must_use]
    pub fn default_for(polarity: Polarity) -> Self {
        let is_p = matches!(polarity, Polarity::P);
        Self {
            polarity,
            geomod: BsimCmgGeomod::FinFet,
            external_terminals: 4,
            length: 30e-9,
            lint: 0.0,
            nfin: 10.0,
            tfin: 10e-9,
            hfin: 30e-9,
            eot: 1.0e-9,
            multiplier: 1.0,
            phig: if is_p { 4.80 } else { 4.35 },
            nbody: 1.0e22,
            nsd: 2.0e26,
            qmfactor: 0.0,
            dvt0: 0.5,
            dvt1: 0.6,
            eta0: 0.08,
            drout: 1.06,
            u0: if is_p { 0.025 } else { 0.03 },
            ua: 0.3,
            eu: 2.5,
            ud: 0.0,
            vsat: 1.0e5,
            mexp: 4.0,
            ptwg: 0.0,
            pclm: 0.013,
            rd: 0.0,
            rs: 0.0,
            rg: 0.0,
            cgso: 0.0,
            cgdo: 0.0,
            cgbo: 0.0,
            js: 1.0e-14,
            nj: 1.0,
            cjs: 0.0,
            cjd: 0.0,
            pb: 0.8,
            mj: 0.5,
            tnom: ThermodynamicTemperature::from_base(300.15),
            kt1: -0.11,
            ute: -1.5,
            at: -1.5e-3,
            shmod: 0,
            rth0: 0.0,
            cth0: 1.0e-5,
            kf: 0.0,
            af: 1.0,
            ef: 1.0,
        }
    }
}

impl Default for BsimCmgSpec {
    fn default() -> Self {
        Self::default_for(Polarity::N)
    }
}

/// Silicon bandgap `E_g(T)` in eV (Varshni equation, `E_g(300.15 K) = 1.1150877 eV`).
#[inline]
pub(super) fn silicon_eg(t_k: f64) -> f64 {
    1.16 - 7.02e-4 * t_k * t_k / (t_k + 1108.0)
}

/// Intrinsic carrier concentration `n_i(T)` in `m^-3` (`n_i(300.15 K) = 1.45e16 m^-3`).
#[inline]
pub(super) fn silicon_ni(t_k: f64) -> f64 {
    let eg_ref = silicon_eg(T_REF_NI);
    let eg_t = silicon_eg(t_k);
    let vt_ref = K_B * T_REF_NI / Q_E;
    let vt_t = K_B * t_k / Q_E;
    1.45e16 * (t_k / T_REF_NI).powf(1.5) * (0.5 * (eg_ref / vt_ref - eg_t / vt_t)).exp()
}

/// Compiled native pure-Rust CMC BSIM-CMG compact model ready for all Electra analyses via
/// [`CompactModelPlugin`](super::CompactModelPlugin).
#[derive(Clone, Debug)]
pub struct BsimCmg {
    pub(super) spec: BsimCmgSpec,
    pub(super) sign: f64,
    pub(super) t_amb: f64,
    pub(super) t_nom: f64,
    pub(super) l_eff: f64,
    pub(super) w_fin: f64,
    pub(super) w_tot: f64,
    pub(super) cox: f64,
    pub(super) q0: f64,
    pub(super) lambda: f64,
    pub(super) theta_sce: f64,
    pub(super) theta_dibl: f64,
    pub(super) dv_qm: f64,
    pub(super) self_heating: bool,
    pub(super) use_gnd: bool,
    pub(super) idx_di: usize,
    pub(super) idx_gi: usize,
    pub(super) idx_si: usize,
    pub(super) idx_b: usize,
    pub(super) idx_t: Option<usize>,
    pub(super) idx_gnd: Option<usize>,
    pub(super) total: usize,
    pub(super) internal_names: Vec<&'static str>,
    pub(super) leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    pub(super) paths: Vec<[usize; 2]>,
    pub(super) junctions: Vec<[usize; 2]>,
    pub(super) stores: Vec<[usize; 2]>,
}

impl BsimCmg {
    /// Compile and validate a [`BsimCmgSpec`] at ambient operating `temperature`.
    ///
    /// Returns `None` if any required geometry, physical, thermal, or noise parameter is
    /// non-finite or out of its valid domain.
    #[must_use]
    pub fn new(spec: &BsimCmgSpec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t_amb = temperature.into_base();
        let t_nom = spec.tnom.into_base();
        if !(positive(t_amb) && positive(t_nom)) {
            return None;
        }
        if !matches!(spec.external_terminals, 4 | 5) {
            return None;
        }
        let l_eff = spec.length - 2.0 * spec.lint;
        if !(positive(spec.length)
            && spec.lint.is_finite()
            && positive(l_eff)
            && positive(spec.nfin)
            && positive(spec.tfin)
            && positive(spec.hfin)
            && positive(spec.eot)
            && positive(spec.multiplier)
            && spec.phig.is_finite()
            && positive(spec.nbody)
            && positive(spec.nsd)
            && not_negative(spec.qmfactor)
            && not_negative(spec.dvt0)
            && positive(spec.dvt1)
            && not_negative(spec.eta0)
            && positive(spec.drout)
            && positive(spec.u0)
            && not_negative(spec.ua)
            && positive(spec.eu)
            && not_negative(spec.ud)
            && positive(spec.vsat)
            && spec.mexp.is_finite()
            && spec.mexp >= 2.0
            && spec.ptwg.is_finite()
            && not_negative(spec.pclm)
            && not_negative(spec.rd)
            && not_negative(spec.rs)
            && not_negative(spec.rg)
            && not_negative(spec.cgso)
            && not_negative(spec.cgdo)
            && not_negative(spec.cgbo)
            && not_negative(spec.js)
            && positive(spec.nj)
            && not_negative(spec.cjs)
            && not_negative(spec.cjd)
            && positive(spec.pb)
            && spec.mj.is_finite()
            && spec.mj > 0.0
            && spec.mj < 0.95
            && spec.kt1.is_finite()
            && spec.ute.is_finite()
            && spec.at.is_finite()
            && not_negative(spec.rth0)
            && not_negative(spec.cth0)
            && not_negative(spec.kf)
            && spec.af.is_finite()
            && positive(spec.ef))
        {
            return None;
        }
        if spec.shmod > 1 {
            return None;
        }

        let (w_fin, a_ch, lambda) = geometry_factors(spec.geomod, spec.tfin, spec.hfin, spec.eot);
        let w_tot = spec.multiplier * spec.nfin * w_fin;
        let t_eff = (2.0 * a_ch / w_fin).max(1e-12);
        let cox = EPS_OX / spec.eot;
        let q0 = (4.0 * EPS_SI / (cox * t_eff)).max(1e-6);

        let theta_sce = sce_theta(spec.dvt1 * l_eff / lambda);
        let theta_dibl = sce_theta(spec.drout * l_eff / lambda);

        let m_quant = match spec.polarity {
            Polarity::N => 0.19 * M_0,
            Polarity::P => 0.29 * M_0,
        };
        let dv_qm =
            spec.qmfactor * (HBAR * HBAR * PI * PI) / (2.0 * Q_E * m_quant * spec.tfin * spec.tfin);

        let self_heating = spec.shmod == 1 && spec.rth0 > 0.0;
        let use_gnd = (spec.external_terminals == 5) || self_heating;

        let mut internal_names: Vec<&'static str> = Vec::new();
        let mut leads: Vec<(usize, &'static str, ElectricalImpedance)> = Vec::new();
        let mut next_idx = spec.external_terminals;

        let (idx_di, idx_gi, idx_si) = if self_heating {
            let di = if spec.rd > 0.0 {
                internal_names.push("di");
                let i = next_idx;
                next_idx += 1;
                i
            } else {
                0
            };
            let gi = if spec.rg > 0.0 {
                internal_names.push("gi");
                let i = next_idx;
                next_idx += 1;
                i
            } else {
                1
            };
            let si = if spec.rs > 0.0 {
                internal_names.push("si");
                let i = next_idx;
                next_idx += 1;
                i
            } else {
                2
            };
            (di, gi, si)
        } else {
            if spec.rd > 0.0 {
                leads.push((
                    0,
                    "drain",
                    ElectricalImpedance::from_base(spec.rd / spec.multiplier),
                ));
            }
            if spec.rg > 0.0 {
                leads.push((
                    1,
                    "gate",
                    ElectricalImpedance::from_base(spec.rg / spec.multiplier),
                ));
            }
            if spec.rs > 0.0 {
                leads.push((
                    2,
                    "source",
                    ElectricalImpedance::from_base(spec.rs / spec.multiplier),
                ));
            }
            (0, 1, 2)
        };

        let idx_b = 3;
        let idx_t = if spec.external_terminals == 5 {
            Some(4)
        } else if self_heating {
            internal_names.push("t");
            let i = next_idx;
            next_idx += 1;
            Some(i)
        } else {
            None
        };

        let idx_gnd = if use_gnd {
            let i = next_idx;
            next_idx += 1;
            Some(i)
        } else {
            None
        };
        let total = next_idx;

        let mut paths = vec![[idx_di, idx_si], [idx_di, idx_b], [idx_si, idx_b]];
        if idx_di != 0 {
            paths.push([0, idx_di]);
        }
        if idx_gi != 1 {
            paths.push([1, idx_gi]);
        }
        if idx_si != 2 {
            paths.push([2, idx_si]);
        }
        if let (Some(t), Some(gnd)) = (idx_t, idx_gnd) {
            // Unconditionally include `[t, gnd]` whenever `t` exists (C3).
            paths.push([t, gnd]);
        }

        let mut junctions = vec![[idx_di, idx_b], [idx_si, idx_b]];
        if spec.external_terminals == 5
            && !self_heating
            && let (Some(t), Some(gnd)) = (idx_t, idx_gnd)
        {
            junctions.push([t, gnd]);
        }

        let stores = DynCompactCharge::star_stores(total);

        Some(Self {
            spec: *spec,
            sign: spec.polarity.sign(),
            t_amb,
            t_nom,
            l_eff,
            w_fin,
            w_tot,
            cox,
            q0,
            lambda,
            theta_sce,
            theta_dibl,
            dv_qm,
            self_heating,
            use_gnd,
            idx_di,
            idx_gi,
            idx_si,
            idx_b,
            idx_t,
            idx_gnd,
            total,
            internal_names,
            leads,
            paths,
            junctions,
            stores,
        })
    }

    /// Return the underlying [`BsimCmgSpec`].
    #[must_use]
    pub const fn spec(&self) -> &BsimCmgSpec {
        &self.spec
    }

    /// Effective single-fin channel width `W_fin` (`m`).
    #[must_use]
    pub const fn w_fin(&self) -> f64 {
        self.w_fin
    }

    /// Total effective channel width `W_tot = M * NFIN * W_fin` (`m`).
    #[must_use]
    pub const fn w_tot(&self) -> f64 {
        self.w_tot
    }

    /// Electrostatic natural scale length `lambda` (`m`).
    #[must_use]
    pub const fn natural_length(&self) -> f64 {
        self.lambda
    }

    /// True if electrothermal self-heating is active (`SHMOD == 1 && RTH0 > 0`).
    #[must_use]
    pub const fn is_self_heating(&self) -> bool {
        self.self_heating
    }
}

fn geometry_factors(geomod: BsimCmgGeomod, tfin: f64, hfin: f64, eot: f64) -> (f64, f64, f64) {
    let lambda_dg = |t: f64| {
        ((EPS_SI / (2.0 * EPS_OX)) * t * eot * (1.0 + EPS_OX * t / (4.0 * EPS_SI * eot))).sqrt()
    };
    match geomod {
        BsimCmgGeomod::DoubleGate => {
            let w_fin = 2.0 * hfin;
            let a_ch = hfin * tfin;
            (w_fin, a_ch, lambda_dg(tfin))
        }
        BsimCmgGeomod::FinFet => {
            let w_fin = 2.0 * hfin + tfin;
            let a_ch = hfin * tfin;
            let l_side = lambda_dg(tfin);
            let l_top =
                ((EPS_SI / EPS_OX) * hfin * eot * (1.0 + EPS_OX * hfin / (2.0 * EPS_SI * eot)))
                    .sqrt();
            let lam = (l_side.powi(-2) + l_top.powi(-2)).powf(-0.5);
            (w_fin, a_ch, lam)
        }
        BsimCmgGeomod::QuadGate => {
            let w_fin = 2.0 * (hfin + tfin);
            let a_ch = hfin * tfin;
            let l_x = lambda_dg(tfin);
            let l_y = lambda_dg(hfin);
            let lam = (l_x.powi(-2) + l_y.powi(-2)).powf(-0.5);
            (w_fin, a_ch, lam)
        }
        BsimCmgGeomod::CylindricalGaa => {
            let w_fin = PI * tfin;
            let a_ch = 0.25 * PI * tfin * tfin;
            let lam = ((EPS_SI * tfin * tfin * (1.0 + 2.0 * eot / tfin).ln()) / (8.0 * EPS_OX)
                + tfin * tfin / 16.0)
                .sqrt();
            (w_fin, a_ch, lam)
        }
    }
}

#[inline]
fn sce_theta(arg: f64) -> f64 {
    if arg > 100.0 {
        0.0
    } else if arg < 1e-6 {
        1.0 / (arg * arg).max(1e-12)
    } else {
        0.5 / (arg.cosh() - 1.0)
    }
}
