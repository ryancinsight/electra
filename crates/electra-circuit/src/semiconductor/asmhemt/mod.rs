//! Native pure-Rust CMC ASM-HEMT AlGaN/GaN HEMT compact model (`LEVEL=101`, `#433`).
//!
//! Implements the Advanced SPICE Model for High Electron Mobility Transistors directly on
//! [`CompactModelPlugin`] with zero `unsafe` code and zero external dependencies:
//! - Closed-form 2-subband 2DEG Fermi-Dirac charge-control Newton solver in `u = ln(xi)` paired
//!   with exact Implicit Function Theorem (IFT) differentiation in [`Dual<10>`].
//! - Deep-subthreshold `phi_eff` `0/0` guard (`C6`) guaranteeing finite, `NaN`-free currents,
//!   charges, Jacobians, and quantum-capacitance Nyquist noise down to `-40 V` and below.
//! - Nonlinear velocity-saturating source and drain access regions (`RSC`, `RDC`, `NS0ACCS`,
//!   `NS0ACCD`, `MEXPACCS`, `MEXPACCD`, `UTER`).
//! - Dynamic two-trap current-collapse subcircuits (`TRAPMOD = 0, 1, 2`) with `TRAPMOD`-gated
//!   `RDTRk`/`VOFFTRk` (`C5`), exact-zero `C^1` positive part `pos0(x, eps) = x^2 / hypot(x, eps)`,
//!   and strictly-monotone capture/emission trapping dynamics (`C4`: exact `I_tr(0) == 0` and
//!   sub-0.1% slow detrapping accuracy).
//! - Optional Schottky + Poole-Frenkel gate leakage (`IGMOD = 1`), with `[gi, si]`/`[gi, di]`
//!   paths & junctions gated strictly on `IGMOD == 1` (`C3`).
//! - Charge-conserving closed-form 2DEG Ward–Dutton charges (`sum Q == 0`).
//! - Optional 3/4/5-terminal (`[D, G, S]`, `[D, G, S, B]`, `[D, G, S, B, DT]`) electrothermal
//!   self-heating (`SHMOD = 1`, `RTH0 > 0`, `CTH0`).
//! - Exact quantum-capacitance Nyquist thermal noise, `M`-scaled `1/f^EF` flicker noise,
//!   access-region Johnson noise, and self-heated `R_g` Johnson noise (`C7`).

mod physics;
mod plugin;

use super::compact::DynCompactCharge;
use super::{ThermodynamicTemperature, not_negative, positive};
use crate::ElectricalImpedance;

pub(super) const K_B: f64 = 1.380_649e-23;
pub(super) const Q_E: f64 = 1.602_176_634e-19;
pub(super) const EPS_0: f64 = 8.854_187_812_8e-12;
/// 2DEG effective density of states `D = 4*pi*m_eff / h^2` in GaN (`m^-2 V^-1`, `m_eff ≈ 0.22 m_0`).
pub(super) const DOS_2DEG: f64 = 3.24e17;

/// Parameters of a CMC ASM-HEMT AlGaN/GaN HEMT (`LEVEL=101`) at reference temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AsmHemtSpec {
    /// Number of caller-visible external terminals: `3` (`[D,G,S]`), `4` (`[D,G,S,B]`), or
    /// `5` (`[D,G,S,B,DT]`).
    pub external_terminals: usize,
    /// Gate length `L` (`m`, default `0.25e-6`).
    pub length: f64,
    /// Single-finger gate width `W` (`m`, default `100e-6`).
    pub width: f64,
    /// Number of parallel gate fingers `NF` (`> 0`, default `1.0`).
    pub nf: f64,
    /// Parallel device multiplier `M` (`> 0`, default `1.0`).
    pub multiplier: f64,
    /// AlGaN barrier thickness `TBAR` (`m`, default `20e-9`).
    pub tbar: f64,
    /// AlGaN barrier permittivity `EPSILON` (`F/m`, default `10.66 * eps_0`).
    pub epsilon: f64,
    /// Cutoff / pinch-off voltage `VOFF` (`V`, default `-3.0`).
    pub voff: f64,
    /// First 2DEG subband coefficient `GAMMA0I` (`V·m^(4/3)`, default `2.12e-12`).
    pub gamma0i: f64,
    /// Second 2DEG subband coefficient `GAMMA1I` (`V·m^(4/3)`, default `3.73e-12`).
    pub gamma1i: f64,
    /// Subthreshold ideality factor `NFACTOR` (`>= 0`, default `0.0`; effective `n = 1 + NFACTOR`).
    pub nfactor: f64,
    /// Drain-induced barrier lowering `ETA0` (`>= 0`, default `0.01`).
    pub eta0: f64,
    /// Low-field 2DEG electron mobility `U0` (`m^2/(V·s)`, default `0.15`).
    pub u0: f64,
    /// First-order vertical-field mobility degradation `UA` (`m/V`, default `1.0e-9`).
    pub ua: f64,
    /// Second-order vertical-field mobility degradation `UB` (`(m/V)^2`, default `0.0`).
    pub ub: f64,
    /// Electron saturation velocity `VSAT` (`m/s`, default `1.5e5`).
    pub vsat: f64,
    /// Velocity-saturation smoothing exponent `THETA` / `MEXP` (`>= 2`, default `2.0`).
    pub mexp: f64,
    /// Channel-length modulation parameter `LAMBDA` (`V^-1`, default `0.01`).
    pub lambda: f64,
    /// Source contact resistance `RSC` (`Ω`, default `1.0`).
    pub rsc: f64,
    /// Drain contact resistance `RDC` (`Ω`, default `1.0`).
    pub rdc: f64,
    /// Source access region length `LSG` (`m`, default `1.0e-6`).
    pub lsg: f64,
    /// Drain access region length `LDG` (`m`, default `2.0e-6`).
    pub ldg: f64,
    /// Source access region 2DEG sheet density `NS0ACCS` (`m^-2`, default `1.0e17`; `0` disables).
    pub ns0accs: f64,
    /// Drain access region 2DEG sheet density `NS0ACCD` (`m^-2`, default `1.0e17`; `0` disables).
    pub ns0accd: f64,
    /// Source access velocity-saturation exponent `MEXPACCS` (`>= 1`, default `2.0`).
    pub mexpaccs: f64,
    /// Drain access velocity-saturation exponent `MEXPACCD` (`>= 1`, default `2.0`).
    pub mexpaccd: f64,
    /// Access region mobility `U0ACCS` (`m^2/(V·s)`, default `0.15`).
    pub u0accs: f64,
    /// Access region saturation velocity `VSATACCS` (`m/s`, default `1.5e5`).
    pub vsataccs: f64,
    /// Access resistance temperature exponent `UTER` (default `1.5`).
    pub uter: f64,
    /// Gate series resistance `RG` (`Ω`, default `0.0`).
    pub rg: f64,
    /// Gate leakage selector `IGMOD` (`0` = off, `1` = Schottky + Poole-Frenkel on).
    pub igmod: u8,
    /// Schottky gate saturation current density `IGSDIO` (`A/m`, default `1.0e-6`).
    pub igsdio: f64,
    /// Gate Schottky ideality factor `NJGS` (`> 0`, default `2.0`).
    pub njgs: f64,
    /// Reverse Poole-Frenkel gate leakage coefficient `IGPF` (`A/(V·m)`, default `1.0e-9`).
    pub igpf: f64,
    /// Poole-Frenkel field barrier factor `VPF` (`V^(1/2)`, default `2.0`).
    pub vpf: f64,
    /// Substrate leakage conductance `GSUB` (`S`, default `1.0e-12`, used when `external_terminals >= 4`).
    pub gsub: f64,
    /// Gate-source overlap/fringe capacitance per unit width `CGSO` (`F/m`, default `1.0e-10`).
    pub cgso: f64,
    /// Gate-drain overlap/fringe capacitance per unit width `CGDO` (`F/m`, default `1.0e-10`).
    pub cgdo: f64,
    /// Drain-source parasitic capacitance per unit width `CDSO` (`F/m`, default `5.0e-11`).
    pub cdso: f64,
    /// Reference parameter extraction temperature `TNOM` (`K`, default `300.15`).
    pub tnom: ThermodynamicTemperature,
    /// Mobility temperature exponent `UTE` (default `-1.5`).
    pub ute: f64,
    /// Cutoff voltage temperature coefficient `KT1` (`V`, default `0.0`).
    pub kt1: f64,
    /// Saturation velocity temperature coefficient `AT` (default `-1.0e-3`).
    pub at: f64,
    /// Self-heating selector `SHMOD` (`0` = off, `1` = on when `RTH0 > 0`).
    pub shmod: u8,
    /// Thermal resistance `RTH0` (`K/W`, default `0.0`; active when `shmod == 1 && rth0 > 0`).
    pub rth0: f64,
    /// Thermal capacitance `CTH0` (`J/K`, default `1.0e-6`).
    pub cth0: f64,
    /// Dynamic trapping model selector `TRAPMOD` (`0` = off, `1` = 1 trap, `2` = 2 traps).
    pub trapmod: u8,
    /// Trap 1 capture time constant `TAUCAP1` (`s`, default `10.0e-9`).
    pub taucap1: f64,
    /// Trap 1 emission / detrapping time constant `TAUEM1` (`s`, default `1.0e-3`).
    pub tauem1: f64,
    /// Trap 1 capacitance `CTRAP1` (`F`, default `1.0e-9`).
    pub ctrap1: f64,
    /// Trap 1 stress coupling gain `ATRAP1` (`V/V`, default `0.05`).
    pub atrap1: f64,
    /// Trap 1 threshold stress voltage `VTRAPTH1` (`V`, default `0.0`).
    pub vtrapth1: f64,
    /// Trap 1 threshold shift sensitivity `VOFFTR1` (`V/V`, default `0.5`).
    pub vofftr1: f64,
    /// Trap 1 drain access resistance sensitivity `RDTR1` (`Ω/V`, default `2.0`).
    pub rdtr1: f64,
    /// Trap 2 capture time constant `TAUCAP2` (`s`, default `100.0e-9`).
    pub taucap2: f64,
    /// Trap 2 emission / detrapping time constant `TAUEM2` (`s`, default `10.0e-3`).
    pub tauem2: f64,
    /// Trap 2 capacitance `CTRAP2` (`F`, default `1.0e-9`).
    pub ctrap2: f64,
    /// Trap 2 stress coupling gain `ATRAP2` (`V/V`, default `0.04`).
    pub atrap2: f64,
    /// Trap 2 threshold stress voltage `VTRAPTH2` (`V`, default `0.0`).
    pub vtrapth2: f64,
    /// Trap 2 threshold shift sensitivity `VOFFTR2` (`V/V`, default `0.4`).
    pub vofftr2: f64,
    /// Trap 2 drain access resistance sensitivity `RDTR2` (`Ω/V`, default `1.5`).
    pub rdtr2: f64,
    /// Flicker noise coefficient `KF` (`>= 0`, default `0.0`).
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
    /// Flicker noise frequency exponent `EF` (`> 0`, default `1.0`).
    pub ef: f64,
}

impl Default for AsmHemtSpec {
    fn default() -> Self {
        Self {
            external_terminals: 3,
            length: 0.25e-6,
            width: 100.0e-6,
            nf: 1.0,
            multiplier: 1.0,
            tbar: 20.0e-9,
            epsilon: 10.66 * EPS_0,
            voff: -3.0,
            gamma0i: 2.12e-12,
            gamma1i: 3.73e-12,
            nfactor: 0.0,
            eta0: 0.01,
            u0: 0.15,
            ua: 1.0e-9,
            ub: 0.0,
            vsat: 1.5e5,
            mexp: 2.0,
            lambda: 0.01,
            rsc: 1.0,
            rdc: 1.0,
            lsg: 1.0e-6,
            ldg: 2.0e-6,
            ns0accs: 1.0e17,
            ns0accd: 1.0e17,
            mexpaccs: 2.0,
            mexpaccd: 2.0,
            u0accs: 0.15,
            vsataccs: 1.5e5,
            uter: 1.5,
            rg: 0.0,
            igmod: 0,
            igsdio: 1.0e-6,
            njgs: 2.0,
            igpf: 1.0e-9,
            vpf: 2.0,
            gsub: 1.0e-12,
            cgso: 1.0e-10,
            cgdo: 1.0e-10,
            cdso: 5.0e-11,
            tnom: ThermodynamicTemperature::from_base(300.15),
            ute: -1.5,
            kt1: 0.0,
            at: -1.0e-3,
            shmod: 0,
            rth0: 0.0,
            cth0: 1.0e-6,
            trapmod: 0,
            taucap1: 10.0e-9,
            tauem1: 1.0e-3,
            ctrap1: 1.0e-9,
            atrap1: 0.05,
            vtrapth1: 0.0,
            vofftr1: 0.5,
            rdtr1: 2.0,
            taucap2: 100.0e-9,
            tauem2: 10.0e-3,
            ctrap2: 1.0e-9,
            atrap2: 0.04,
            vtrapth2: 0.0,
            vofftr2: 0.4,
            rdtr2: 1.5,
            kf: 0.0,
            af: 1.0,
            ef: 1.0,
        }
    }
}

/// Compiled native pure-Rust CMC ASM-HEMT AlGaN/GaN HEMT compact model ready for all Electra
/// analyses via [`CompactModelPlugin`](super::CompactModelPlugin).
#[derive(Clone, Debug)]
pub struct AsmHemt {
    pub(super) spec: AsmHemtSpec,
    pub(super) t_amb: f64,
    pub(super) t_nom: f64,
    pub(super) w_tot: f64,
    pub(super) cg: f64,
    pub(super) self_heating: bool,
    pub(super) use_gnd: bool,
    pub(super) has_drain_access: bool,
    pub(super) has_source_access: bool,
    pub(super) idx_di: usize,
    pub(super) idx_gi: usize,
    pub(super) idx_si: usize,
    pub(super) idx_b: Option<usize>,
    pub(super) idx_dt: Option<usize>,
    pub(super) idx_tr1: Option<usize>,
    pub(super) idx_tr2: Option<usize>,
    pub(super) idx_gnd: Option<usize>,
    pub(super) total: usize,
    pub(super) internal_names: Vec<&'static str>,
    pub(super) leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    pub(super) paths: Vec<[usize; 2]>,
    pub(super) junctions: Vec<[usize; 2]>,
    pub(super) stores: Vec<[usize; 2]>,
}

impl AsmHemt {
    /// Compile and validate an [`AsmHemtSpec`] at ambient operating `temperature`.
    ///
    /// Returns `None` if any parameter is non-finite or outside its valid physical domain.
    #[must_use]
    pub fn new(spec: &AsmHemtSpec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t_amb = temperature.into_base();
        let t_nom = spec.tnom.into_base();
        if !(positive(t_amb) && positive(t_nom)) {
            return None;
        }
        if !matches!(spec.external_terminals, 3..=5) {
            return None;
        }
        if spec.igmod > 1 || spec.shmod > 1 || spec.trapmod > 2 {
            return None;
        }
        if !(positive(spec.length)
            && positive(spec.width)
            && positive(spec.nf)
            && positive(spec.multiplier)
            && positive(spec.tbar)
            && positive(spec.epsilon)
            && spec.voff.is_finite()
            && not_negative(spec.gamma0i)
            && not_negative(spec.gamma1i)
            && not_negative(spec.nfactor)
            && not_negative(spec.eta0)
            && positive(spec.u0)
            && not_negative(spec.ua)
            && not_negative(spec.ub)
            && positive(spec.vsat)
            && spec.mexp.is_finite()
            && spec.mexp >= 2.0
            && not_negative(spec.lambda)
            && not_negative(spec.rsc)
            && not_negative(spec.rdc)
            && not_negative(spec.lsg)
            && not_negative(spec.ldg)
            && not_negative(spec.ns0accs)
            && not_negative(spec.ns0accd)
            && spec.mexpaccs.is_finite()
            && spec.mexpaccs >= 1.0
            && spec.mexpaccd.is_finite()
            && spec.mexpaccd >= 1.0
            && positive(spec.u0accs)
            && positive(spec.vsataccs)
            && spec.uter.is_finite()
            && not_negative(spec.rg)
            && not_negative(spec.igsdio)
            && positive(spec.njgs)
            && not_negative(spec.igpf)
            && positive(spec.vpf)
            && not_negative(spec.gsub)
            && not_negative(spec.cgso)
            && not_negative(spec.cgdo)
            && not_negative(spec.cdso)
            && spec.ute.is_finite()
            && spec.kt1.is_finite()
            && spec.at.is_finite()
            && not_negative(spec.rth0)
            && not_negative(spec.cth0)
            && positive(spec.taucap1)
            && positive(spec.tauem1)
            && positive(spec.ctrap1)
            && not_negative(spec.atrap1)
            && spec.vtrapth1.is_finite()
            && spec.vofftr1.is_finite()
            && not_negative(spec.rdtr1)
            && positive(spec.taucap2)
            && positive(spec.tauem2)
            && positive(spec.ctrap2)
            && not_negative(spec.atrap2)
            && spec.vtrapth2.is_finite()
            && spec.vofftr2.is_finite()
            && not_negative(spec.rdtr2)
            && not_negative(spec.kf)
            && spec.af.is_finite()
            && positive(spec.ef))
        {
            return None;
        }

        let w_tot = spec.multiplier * spec.nf * spec.width;
        let cg = spec.epsilon / spec.tbar;
        let self_heating = spec.shmod == 1 && spec.rth0 > 0.0;
        let use_gnd = (spec.external_terminals == 5) || self_heating || (spec.trapmod >= 1);

        let has_drain_access = spec.rdc > 0.0
            || (spec.ldg > 0.0 && spec.ns0accd > 0.0)
            || (spec.trapmod >= 1 && spec.rdtr1 > 0.0)
            || (spec.trapmod >= 2 && spec.rdtr2 > 0.0);
        let has_source_access = spec.rsc > 0.0 || (spec.lsg > 0.0 && spec.ns0accs > 0.0);

        let mut internal_names: Vec<&'static str> = Vec::new();
        let mut leads: Vec<(usize, &'static str, ElectricalImpedance)> = Vec::new();
        let mut next_idx = spec.external_terminals;

        let idx_di = if has_drain_access {
            internal_names.push("di");
            let i = next_idx;
            next_idx += 1;
            i
        } else {
            0
        };

        let idx_si = if has_source_access {
            internal_names.push("si");
            let i = next_idx;
            next_idx += 1;
            i
        } else {
            2
        };

        // Gate resistance: internal `"gi"` only when `RG > 0 && self_heating`, else `lead_resistances()`.
        let idx_gi = if spec.rg > 0.0 && self_heating {
            internal_names.push("gi");
            let i = next_idx;
            next_idx += 1;
            i
        } else {
            if spec.rg > 0.0 {
                leads.push((
                    1,
                    "gate",
                    ElectricalImpedance::from_base(spec.rg / spec.multiplier),
                ));
            }
            1
        };

        let idx_b = if spec.external_terminals >= 4 {
            Some(3)
        } else {
            None
        };

        let idx_dt = if spec.external_terminals == 5 {
            Some(4)
        } else if self_heating {
            internal_names.push("dt");
            let i = next_idx;
            next_idx += 1;
            Some(i)
        } else {
            None
        };

        let idx_tr1 = if spec.trapmod >= 1 {
            internal_names.push("tr1");
            let i = next_idx;
            next_idx += 1;
            Some(i)
        } else {
            None
        };

        let idx_tr2 = if spec.trapmod >= 2 {
            internal_names.push("tr2");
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

        // C3: exact topology paths & junctions.
        let mut paths = vec![[idx_di, idx_si]];
        let mut junctions = Vec::new();

        if idx_di != 0 {
            paths.push([0, idx_di]);
        }
        if idx_si != 2 {
            paths.push([2, idx_si]);
        }
        if idx_gi != 1 {
            paths.push([1, idx_gi]);
        }
        // `[gi, si]` & `[gi, di]` in `paths()` & `junctions()` ONLY when `IGMOD == 1` (C3).
        if spec.igmod == 1 {
            paths.push([idx_gi, idx_si]);
            paths.push([idx_gi, idx_di]);
            junctions.push([idx_gi, idx_si]);
            junctions.push([idx_gi, idx_di]);
        }
        // `[b, si]` & `[b, di]` in `paths()` & `junctions()` when `external_terminals >= 4` (C3).
        if let Some(b) = idx_b {
            paths.push([b, idx_si]);
            paths.push([b, idx_di]);
            junctions.push([b, idx_si]);
            junctions.push([b, idx_di]);
        }
        // `[dt, gnd]` in `paths()` unconditionally whenever `dt` exists; in `junctions()` when
        // 5-pin `!self_heating` (C3).
        if let (Some(dt), Some(gnd)) = (idx_dt, idx_gnd) {
            paths.push([dt, gnd]);
            if spec.external_terminals == 5 && !self_heating {
                junctions.push([dt, gnd]);
            }
        }
        // `[tr1, gnd]` / `[tr2, gnd]` in `paths()` when active (C3).
        if let (Some(tr1), Some(gnd)) = (idx_tr1, idx_gnd) {
            paths.push([tr1, gnd]);
        }
        if let (Some(tr2), Some(gnd)) = (idx_tr2, idx_gnd) {
            paths.push([tr2, gnd]);
        }

        let stores = DynCompactCharge::star_stores(total);

        Some(Self {
            spec: *spec,
            t_amb,
            t_nom,
            w_tot,
            cg,
            self_heating,
            use_gnd,
            has_drain_access,
            has_source_access,
            idx_di,
            idx_gi,
            idx_si,
            idx_b,
            idx_dt,
            idx_tr1,
            idx_tr2,
            idx_gnd,
            total,
            internal_names,
            leads,
            paths,
            junctions,
            stores,
        })
    }

    /// Return the underlying [`AsmHemtSpec`].
    #[must_use]
    pub const fn spec(&self) -> &AsmHemtSpec {
        &self.spec
    }

    /// Total effective gate width `W_tot = M * NF * W` (`m`).
    #[must_use]
    pub const fn w_tot(&self) -> f64 {
        self.w_tot
    }

    /// Barrier capacitance per unit area `C_g = epsilon / TBAR` (`F/m^2`).
    #[must_use]
    pub const fn barrier_capacitance(&self) -> f64 {
        self.cg
    }

    /// True if self-heating is active (`SHMOD == 1 && RTH0 > 0`).
    #[must_use]
    pub const fn is_self_heating(&self) -> bool {
        self.self_heating
    }
}
