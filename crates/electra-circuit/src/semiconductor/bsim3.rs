//! Pure-Rust Berkeley BSIM3v3.3.0 compact MOSFET model (`LEVEL=8` / `LEVEL=49`, `#273`).
//!
//! Implements the Berkeley BSIM3v3.3.0 equations (`b3set.c`, `b3temp.c`, `b3ld.c`) with zero
//! `unsafe` code and zero external dependencies:
//! - Exact `k1Given` / `npeakGiven` parameter derivation and temperature scaling (`TNOM`, `KT1`,
//!   `KT1L`, `KT2`, `UTE`, `UA1`, `UB1`, `UC1`, `AT`, `PRT`).
//! - Smooth lower and upper `Vbseff` clamping (`1 / (1 + ...)` upper clamp preserving strict
//!   `Phis = phi - Vbseff > 0` and `C^1` continuity).
//! - Exact short-channel / narrow-width / DIBL threshold voltage `Vth`, bulk-charge factor
//!   `Abulk` (with `B0/(Weff'+B1)` and cubic `AGS` ratio, no `K3` term), mobility modes
//!   `MOBMOD=1/2/3`, internal bias-dependent series resistance `Rds` (`RDSW`, `PRWG`, `PRWB`,
//!   `WR`), `Vdsat`, `Vdseff`, `Vasat`, `VACLM`, `VADIBL`, and `VASCBE`.
//! - Full reverse-mode (`Vds < 0`) source/drain exchange and PMOS polarity mirroring.
//! - Bulk-source and bulk-drain junction diodes and depletion capacitances.
//! - Charge-conserving Ward-Dutton / Yang-Chatterjee terminal charges (`CAPMOD=2/3`, `XPART`)
//!   with exact analytical resistive and reactive Jacobians via [`Dual<3>`].
//! - Joins all Electra nonlinear analyses via [`CompactModelPlugin`] in SPICE `[D, G, S, B]`
//!   terminal order.

use super::compact::{CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource};
use super::dual::Dual;
use super::{Polarity, ThermodynamicTemperature, not_negative, positive};
use crate::ElectricalImpedance;

type Dual3 = Dual<3>;

const K_B: f64 = 1.380_622_6e-23;
const Q_E: f64 = 1.602_191_8e-19;
const EPS_OX: f64 = 3.453_133e-11;
const EPS_SI: f64 = 1.035_94e-10;
const EXP_THRESHOLD: f64 = 34.0;
const MAX_EXP: f64 = 5.834_617_425e14;
const MIN_EXP: f64 = 1.713_908_431e-15;

/// BSIM3v3.3.0 mobility model selector (`MOBMOD`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Bsim3MobMod {
    /// `MOBMOD = 1`: universal vertical-field denominator with `(Vgsteff + 2 Vth) / Tox`.
    #[default]
    Mod1,
    /// `MOBMOD = 2`: SOI/simplified denominator with `Vgsteff / Tox`.
    Mod2,
    /// `MOBMOD = 3`: multiplicative body-bias factor `(1 + Uc * Vbseff)`.
    Mod3,
}

/// Parameters of a Berkeley BSIM3v3.3.0 MOSFET (`LEVEL=8` / `LEVEL=49`) at reference
/// temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3Spec {
    /// N-channel (`NMOS`) or P-channel (`PMOS`) polarity.
    pub polarity: Polarity,
    /// Drawn channel width `W` (`m`).
    pub width: f64,
    /// Drawn channel length `L` (`m`).
    pub length: f64,
    /// Parallel device multiplier `M` (`> 0`).
    pub multiplier: f64,
    /// Gate oxide thickness `TOX` (`m`, default `15e-9`).
    pub tox: f64,
    /// Channel doping concentration `NCH` / `NPEAK` (`cm^-3`, default `1.7e17`).
    pub nch: f64,
    /// Whether `NCH` / `NPEAK` was explicitly provided on the card.
    pub nch_given: bool,
    /// Substrate doping concentration `NSUB` (`cm^-3`, default `6e16`).
    pub nsub: f64,
    /// Whether `NSUB` was explicitly provided on the card.
    pub nsub_given: bool,
    /// Source/drain junction depth `XJ` (`m`, default `1.5e-7`).
    pub xj: f64,
    /// Doping depth `XT` (`m`, default `1.55e-7`).
    pub xt: f64,
    /// Optional explicit zero-bias threshold voltage `VTH0` (`V`).
    pub vth0: Option<f64>,
    /// Flatband voltage `VFB` (`V`, default `-1.0`, used when `VTH0` is absent).
    pub vfb: f64,
    /// First-order body-effect coefficient `K1` (`V^(1/2)`).
    pub k1: Option<f64>,
    /// Second-order body-effect coefficient `K2`.
    pub k2: Option<f64>,
    /// Optional explicit `GAMMA1` (`V^(1/2)`).
    pub gamma1: Option<f64>,
    /// Optional explicit `GAMMA2` (`V^(1/2)`).
    pub gamma2: Option<f64>,
    /// Optional explicit `VBX` (`V`).
    pub vbx: Option<f64>,
    /// Maximum body bias `VBM` (`V`, default `-3.0`).
    pub vbm: f64,
    /// Narrow-width threshold coefficient `K3` (default `80.0`).
    pub k3: f64,
    /// Body-effect coefficient of `K3` (`K3B`, `V^-1`, default `0.0`).
    pub k3b: f64,
    /// Narrow-width parameter `W0` (`m`, default `2.5e-6`).
    pub w0: f64,
    /// Lateral non-uniform doping parameter `NLX` (`m`, default `1.74e-7`).
    pub nlx: f64,
    /// Short-channel threshold shift `DVT0` (default `2.2`).
    pub dvt0: f64,
    /// Short-channel exponent `DVT1` (default `0.53`).
    pub dvt1: f64,
    /// Body-bias coefficient of short-channel effect `DVT2` (`V^-1`, default `-0.032`).
    pub dvt2: f64,
    /// Narrow-width threshold shift `DVT0W` (default `0.0`).
    pub dvt0w: f64,
    /// Narrow-width exponent `DVT1W` (`m^-1`, default `5.3e6`).
    pub dvt1w: f64,
    /// Body-bias coefficient of narrow-width effect `DVT2W` (`V^-1`, default `-0.032`).
    pub dvt2w: f64,
    /// Low-field mobility `U0` (`cm^2/(V·s)` if `> 1`, else `m^2/(V·s)`; default `670` NMOS / `250` PMOS).
    pub u0: f64,
    /// First-order mobility degradation `UA` (`m/V`, default `2.25e-9`).
    pub ua: f64,
    /// Second-order mobility degradation `UB` (`(m/V)^2`, default `5.87e-19`).
    pub ub: f64,
    /// Body-bias mobility degradation `UC` (default `-4.65e-11` for `MOBMOD=1/2`, `-0.046` for `MOBMOD=3`).
    pub uc: Option<f64>,
    /// Mobility model selector (`MOBMOD`, default `Mod1`).
    pub mobmod: Bsim3MobMod,
    /// Saturation velocity `VSAT` (`m/s`, default `8e4`).
    pub vsat: f64,
    /// Bulk-charge effect coefficient `A0` (default `1.0`).
    pub a0: f64,
    /// Gate-bias coefficient of `Abulk` (`AGS`, `V^-1`, default `0.0`).
    pub ags: f64,
    /// Bulk-charge width offset `B0` (`m`, default `0.0`).
    pub b0: f64,
    /// Bulk-charge width denominator offset `B1` (`m`, default `0.0`).
    pub b1: f64,
    /// Body-bias coefficient of bulk-charge effect `KETA` (`V^-1`, default `-0.047`).
    pub keta: f64,
    /// First non-saturation effect parameter `A1` (`V^-1`, default `0.0`).
    pub a1: f64,
    /// Second non-saturation effect parameter `A2` (default `1.0`).
    pub a2: f64,
    /// Parasitic source/drain resistance per unit width `RDSW` (`Ω·μm^WR`, default `0.0`).
    pub rdsw: f64,
    /// Gate-bias coefficient of `Rds` (`PRWG`, `V^-1`, default `0.0`).
    pub prwg: f64,
    /// Body-bias coefficient of `Rds` (`PRWB`, `V^(-1/2)`, default `0.0`).
    pub prwb: f64,
    /// Width exponent of `Rds` (`WR`, default `1.0`).
    pub wr: f64,
    /// Width offset `WINT` (`m`, default `0.0`).
    pub wint: f64,
    /// Length offset `LINT` (`m`, default `0.0`).
    pub lint: f64,
    /// Mask/etch length bias `XL` (`m`, default `0.0`).
    pub xl: f64,
    /// Mask/etch width bias `XW` (`m`, default `0.0`).
    pub xw: f64,
    /// Geometry-dependent `dL` coefficients (`LL`, `LLN`, `LW`, `LWN`, `LWL`).
    pub ll: f64,
    /// Exponent `LLN` (default `1.0`).
    pub lln: f64,
    /// Coefficient `LW` (default `0.0`).
    pub lw: f64,
    /// Exponent `LWN` (default `1.0`).
    pub lwn: f64,
    /// Cross-term `LWL` (default `0.0`).
    pub lwl: f64,
    /// Geometry-dependent `dW` coefficients (`WL`, `WLN`, `WW`, `WWN`, `WWL`).
    pub wl: f64,
    /// Exponent `WLN` (default `1.0`).
    pub wln: f64,
    /// Coefficient `WW` (default `0.0`).
    pub ww: f64,
    /// Exponent `WWN` (default `1.0`).
    pub wwn: f64,
    /// Cross-term `WWL` (default `0.0`).
    pub wwl: f64,
    /// Gate-bias width reduction `DWG` (`m/V`, default `0.0`).
    pub dwg: f64,
    /// Substrate-bias width reduction `DWB` (`m/V^(1/2)`, default `0.0`).
    pub dwb: f64,
    /// Subthreshold offset voltage `VOFF` (`V`, default `-0.08`).
    pub voff: f64,
    /// Subthreshold swing factor `NFACTOR` (default `1.0`).
    pub nfactor: f64,
    /// Interface trap capacitance `CIT` (`F/m^2`, default `0.0`).
    pub cit: f64,
    /// Drain/source-to-channel coupling capacitance `CDSC` (`F/m^2`, default `2.4e-4`).
    pub cdsc: f64,
    /// Body-bias sensitivity of `CDSC` (`CDSCB`, `F/(m^2·V)`, default `0.0`).
    pub cdscb: f64,
    /// Drain-bias sensitivity of `CDSC` (`CDSCD`, `F/(m^2·V)`, default `0.0`).
    pub cdscd: f64,
    /// DIBL coefficient in subthreshold `ETA0` (default `0.08`).
    pub eta0: f64,
    /// Body-bias coefficient for DIBL `ETAB` (`V^-1`, default `-0.07`).
    pub etab: f64,
    /// DIBL exponent `DSUB` (defaults to `DROUT = 0.56`).
    pub dsub: Option<f64>,
    /// Channel-length modulation `PCLM` (default `1.3`).
    pub pclm: f64,
    /// First DIBL output-resistance parameter `PDIBLC1` (default `0.39`).
    pub pdiblc1: f64,
    /// Second DIBL output-resistance parameter `PDIBLC2` (default `0.0086`).
    pub pdiblc2: f64,
    /// Body-effect coefficient of DIBL output resistance `PDIBLCB` (`V^-1`, default `0.0`).
    pub pdiblcb: f64,
    /// `L`-dependence of DIBL output resistance `DROUT` (default `0.56`).
    pub drout: f64,
    /// Substrate-current-induced body effect `PSCBE1` (`V/m`, default `4.24e8`).
    pub pscbe1: f64,
    /// Substrate-current-induced body effect `PSCBE2` (`m/V`, default `1e-5`).
    pub pscbe2: f64,
    /// Gate dependence of Early voltage `PVAG` (default `0.0`).
    pub pvag: f64,
    /// Effective `Vds` smoothing parameter `DELTA` (`V`, default `0.01`).
    pub delta: f64,
    /// Reference temperature `TNOM` (`K`, default `300.15`).
    pub tnom: ThermodynamicTemperature,
    /// Mobility temperature exponent `UTE` (default `-1.5`).
    pub ute: f64,
    /// Threshold voltage temperature coefficient `KT1` (`V`, default `-0.11`).
    pub kt1: f64,
    /// Channel-length dependence of `KT1` (`KT1L`, `V·m`, default `0.0`).
    pub kt1l: f64,
    /// Body-bias coefficient of threshold temperature effect `KT2` (default `0.022`).
    pub kt2: f64,
    /// Temperature coefficient for `UA` (`UA1`, `m/V`, default `4.31e-9`).
    pub ua1: f64,
    /// Temperature coefficient for `UB` (`UB1`, `(m/V)^2`, default `-7.61e-18`).
    pub ub1: f64,
    /// Temperature coefficient for `UC` (`UC1`, default `-5.6e-11` for `MOBMOD=1/2`, `-0.056` for `MOBMOD=3`).
    pub uc1: Option<f64>,
    /// Saturation velocity temperature coefficient `AT` (`m/s`, default `3.3e4`).
    pub at: f64,
    /// Temperature coefficient for `RDSW` (`PRT`, `Ω·μm^WR`, default `0.0`).
    pub prt: f64,
    /// Capacitance model selector `CAPMOD` (`2` or `3`, default `3`).
    pub capmod: u8,
    /// Channel charge partitioning `XPART` (`0.0` = 40/60, `0.5` = 50/50, `1.0` = 0/100).
    pub xpart: f64,
    /// CV length offset `DLC` (`m`, defaults to `LINT`).
    pub dlc: Option<f64>,
    /// CV width offset `DWC` (`m`, defaults to `WINT`).
    pub dwc: Option<f64>,
    /// Gate-source overlap capacitance per width `CGSO` (`F/m`, default `0.0`).
    pub cgso: f64,
    /// Gate-drain overlap capacitance per width `CGDO` (`F/m`, default `0.0`).
    pub cgdo: f64,
    /// Gate-bulk overlap capacitance per length `CGBO` (`F/m`, default `0.0`).
    pub cgbo: f64,
    /// Fringing field capacitance `CF` (`F/m`, default `0.0`).
    pub cf: f64,
    /// Bulk junction saturation current density `JS` (`A/m^2`, default `1e-4`).
    pub js: f64,
    /// Sidewall junction saturation current density `JSSW` (`A/m`, default `0.0`).
    pub jssw: f64,
    /// Junction emission coefficient `NJ` (default `1.0`).
    pub nj: f64,
    /// Bottom junction capacitance per area `CJ` (`F/m^2`, default `5e-4`).
    pub cj: f64,
    /// Bottom junction grading coefficient `MJ` (default `0.5`).
    pub mj: f64,
    /// Bottom junction built-in potential `PB` (`V`, default `1.0`).
    pub pb: f64,
    /// Sidewall junction capacitance per perimeter `CJSW` (`F/m`, default `5e-10`).
    pub cjsw: f64,
    /// Sidewall junction grading coefficient `MJSW` (default `0.33`).
    pub mjsw: f64,
    /// Sidewall junction built-in potential `PBSW` (`V`, default `1.0`).
    pub pbsw: f64,
    /// Source diffusion area `AS` (`m^2`, default `0.0`).
    pub as_area: f64,
    /// Drain diffusion area `AD` (`m^2`, default `0.0`).
    pub ad_area: f64,
    /// Source diffusion perimeter `PS` (`m`, default `0.0`).
    pub ps: f64,
    /// Drain diffusion perimeter `PD` (`m`, default `0.0`).
    pub pd: f64,
    /// Constant external drain lead resistance `RD` (`Ω`, default `0.0`).
    pub rd: f64,
    /// Constant external source lead resistance `RS` (`Ω`, default `0.0`).
    pub rs: f64,
    /// Constant external gate lead resistance `RG` (`Ω`, default `0.0`).
    pub rg: f64,
    /// Constant external bulk lead resistance `RB` (`Ω`, default `0.0`).
    pub rb: f64,
    /// Flicker noise coefficient `KF` (default `0.0`).
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
    /// Flicker noise frequency exponent `EF` (default `1.0`).
    pub ef: f64,
}

impl Bsim3Spec {
    /// Berkeley BSIM3v3.3.0 defaults for the specified polarity (`NMOS` or `PMOS`).
    #[must_use]
    pub fn default_for(polarity: Polarity) -> Self {
        let is_n = polarity == Polarity::N;
        Self {
            polarity,
            width: 5.0e-6,
            length: 5.0e-6,
            multiplier: 1.0,
            tox: 1.5e-8,
            nch: 1.7e17,
            nch_given: false,
            nsub: 6.0e16,
            nsub_given: false,
            xj: 1.5e-7,
            xt: 1.55e-7,
            vth0: None,
            vfb: -1.0,
            k1: None,
            k2: None,
            gamma1: None,
            gamma2: None,
            vbx: None,
            vbm: -3.0,
            k3: 80.0,
            k3b: 0.0,
            w0: 2.5e-6,
            nlx: 1.74e-7,
            dvt0: 2.2,
            dvt1: 0.53,
            dvt2: -0.032,
            dvt0w: 0.0,
            dvt1w: 5.3e6,
            dvt2w: -0.032,
            u0: if is_n { 670.0 } else { 250.0 },
            ua: 2.25e-9,
            ub: 5.87e-19,
            uc: None,
            mobmod: Bsim3MobMod::Mod1,
            vsat: 8.0e4,
            a0: 1.0,
            ags: 0.0,
            b0: 0.0,
            b1: 0.0,
            keta: -0.047,
            a1: 0.0,
            a2: 1.0,
            rdsw: 0.0,
            prwg: 0.0,
            prwb: 0.0,
            wr: 1.0,
            wint: 0.0,
            lint: 0.0,
            xl: 0.0,
            xw: 0.0,
            ll: 0.0,
            lln: 1.0,
            lw: 0.0,
            lwn: 1.0,
            lwl: 0.0,
            wl: 0.0,
            wln: 1.0,
            ww: 0.0,
            wwn: 1.0,
            wwl: 0.0,
            dwg: 0.0,
            dwb: 0.0,
            voff: -0.08,
            nfactor: 1.0,
            cit: 0.0,
            cdsc: 2.4e-4,
            cdscb: 0.0,
            cdscd: 0.0,
            eta0: 0.08,
            etab: -0.07,
            dsub: None,
            pclm: 1.3,
            pdiblc1: 0.39,
            pdiblc2: 0.0086,
            pdiblcb: 0.0,
            drout: 0.56,
            pscbe1: 4.24e8,
            pscbe2: 1.0e-5,
            pvag: 0.0,
            delta: 0.01,
            tnom: ThermodynamicTemperature::from_base(300.15),
            ute: -1.5,
            kt1: -0.11,
            kt1l: 0.0,
            kt2: 0.022,
            ua1: 4.31e-9,
            ub1: -7.61e-18,
            uc1: None,
            at: 3.3e4,
            prt: 0.0,
            capmod: 3,
            xpart: 0.0,
            dlc: None,
            dwc: None,
            cgso: 0.0,
            cgdo: 0.0,
            cgbo: 0.0,
            cf: 0.0,
            js: 1.0e-4,
            jssw: 0.0,
            nj: 1.0,
            cj: 5.0e-4,
            mj: 0.5,
            pb: 1.0,
            cjsw: 5.0e-10,
            mjsw: 0.33,
            pbsw: 1.0,
            as_area: 0.0,
            ad_area: 0.0,
            ps: 0.0,
            pd: 0.0,
            rd: 0.0,
            rs: 0.0,
            rg: 0.0,
            rb: 0.0,
            kf: 0.0,
            af: 1.0,
            ef: 1.0,
        }
    }
}

impl Default for Bsim3Spec {
    fn default() -> Self {
        Self::default_for(Polarity::N)
    }
}

/// Prepared pure-Rust Berkeley BSIM3v3.3.0 MOSFET instance at one operating temperature.
///
/// Implements [`CompactModelPlugin`] in SPICE `[D, G, S, B]` terminal order (`0=D, 1=G, 2=S, 3=B`).
#[derive(Clone, Debug)]
pub struct Bsim3 {
    sign: f64,
    mult: f64,
    // Geometry & oxide
    leff: f64,
    weff_prime: f64,
    leff_cv: f64,
    weff_cv: f64,
    tox: f64,
    cox: f64,
    // Temperature-scaled device parameters
    vtm: f64,
    phi: f64,
    sqrt_phi: f64,
    xdep0: f64,
    litl: f64,
    vbi: f64,
    cdep0: f64,
    factor1: f64,
    vbc: f64,
    vth0_int: f64,
    k1: f64,
    k2: f64,
    k3: f64,
    k3b: f64,
    w0: f64,
    nlx: f64,
    dvt0: f64,
    dvt1: f64,
    dvt2: f64,
    dvt0w: f64,
    dvt1w: f64,
    dvt2w: f64,
    kt1_term: f64,
    kt2_term: f64,
    // Mobility & saturation
    mobmod: Bsim3MobMod,
    u0_t: f64,
    ua_t: f64,
    ub_t: f64,
    uc_t: f64,
    vsat_t: f64,
    a0: f64,
    ags: f64,
    b0: f64,
    b1: f64,
    keta: f64,
    a1: f64,
    a2: f64,
    rds0: f64,
    prwg: f64,
    prwb: f64,
    dwg: f64,
    dwb: f64,
    // Subthreshold & Early voltage
    voff: f64,
    nfactor: f64,
    cit: f64,
    cdsc: f64,
    cdscb: f64,
    cdscd: f64,
    eta0: f64,
    etab: f64,
    theta0_dsub: f64,
    theta_rout: f64,
    pclm: f64,
    pdiblcb: f64,
    pscbe1: f64,
    pscbe2: f64,
    pvag: f64,
    delta: f64,
    xj: f64,
    // Charge / overlap / junction
    capmod: u8,
    xpart: f64,
    vfb_zb: f64,
    ldeb: f64,
    acde: f64,
    cgso_eff: f64,
    cgdo_eff: f64,
    cgbo_eff: f64,
    is_bs: f64,
    is_bd: f64,
    nvj: f64,
    cj_s: f64,
    cj_d: f64,
    mj: f64,
    pb: f64,
    cjsw_s: f64,
    cjsw_d: f64,
    mjsw: f64,
    pbsw: f64,
    // Lead resistances & noise
    rd: f64,
    rs: f64,
    rg: f64,
    rb: f64,
    kf: f64,
    af: f64,
    ef: f64,
    // Topology tables
    stores: Vec<[usize; 2]>,
}

const BSIM3_PATHS: [[usize; 2]; 3] = [[0, 2], [3, 2], [3, 0]];
const BSIM3_JUNCTIONS: [[usize; 2]; 2] = [[3, 2], [3, 0]];

impl Bsim3 {
    /// Construct a BSIM3v3.3.0 instance at `temperature`. Returns `None` if any physical
    /// parameter or effective dimension is invalid or non-positive.
    #[must_use]
    pub fn new(spec: &Bsim3Spec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t = temperature.into_base();
        let tnom = spec.tnom.into_base();
        if !(positive(t)
            && positive(tnom)
            && positive(spec.width)
            && positive(spec.length)
            && positive(spec.multiplier)
            && positive(spec.tox)
            && positive(spec.nch)
            && positive(spec.nsub)
            && positive(spec.xj)
            && positive(spec.xt)
            && positive(spec.u0)
            && positive(spec.vsat)
            && positive(spec.delta)
            && positive(spec.nj)
            && positive(spec.pb)
            && positive(spec.pbsw)
            && not_negative(spec.rd)
            && not_negative(spec.rs)
            && not_negative(spec.rg)
            && not_negative(spec.rb)
            && not_negative(spec.rdsw)
            && not_negative(spec.kf)
            && not_negative(spec.af)
            && positive(spec.ef)
            && not_negative(spec.js)
            && not_negative(spec.jssw)
            && not_negative(spec.cj)
            && not_negative(spec.cjsw)
            && not_negative(spec.as_area)
            && not_negative(spec.ad_area)
            && not_negative(spec.ps)
            && not_negative(spec.pd)
            && not_negative(spec.mj)
            && spec.mj < 0.99
            && not_negative(spec.mjsw)
            && spec.mjsw < 0.99
            && spec.vfb.is_finite()
            && spec.vbm.is_finite()
            && spec.vth0.is_none_or(f64::is_finite)
            && spec.k1.is_none_or(f64::is_finite)
            && spec.k2.is_none_or(f64::is_finite))
        {
            return None;
        }

        let sign = spec.polarity.sign();
        let l_drawn = spec.length + spec.xl;
        let w_drawn = spec.width + spec.xw;
        if !(positive(l_drawn) && positive(w_drawn)) {
            return None;
        }

        let dl = spec.lint
            + spec.ll / l_drawn.powf(spec.lln)
            + spec.lw / w_drawn.powf(spec.lwn)
            + spec.lwl / (l_drawn.powf(spec.lln) * w_drawn.powf(spec.lwn));
        let dw = spec.wint
            + spec.wl / l_drawn.powf(spec.wln)
            + spec.ww / w_drawn.powf(spec.wwn)
            + spec.wwl / (l_drawn.powf(spec.wln) * w_drawn.powf(spec.wwn));
        let leff = l_drawn - 2.0 * dl;
        let weff_prime = w_drawn - 2.0 * dw;
        let dlc = spec.dlc.unwrap_or(spec.lint);
        let dwc = spec.dwc.unwrap_or(spec.wint);
        let leff_cv = l_drawn - 2.0 * (dlc + (dl - spec.lint));
        let weff_cv = w_drawn - 2.0 * (dwc + (dw - spec.wint));
        if !(positive(leff) && positive(weff_prime) && positive(leff_cv) && positive(weff_cv)) {
            return None;
        }

        let cox = EPS_OX / spec.tox;
        let tratio = t / tnom;
        let vtm = K_B * t / Q_E;
        let vtm0 = K_B * tnom / Q_E;
        let eg0 = 1.16 - 7.02e-4 * tnom * tnom / (tnom + 1108.0);
        let ni = 1.45e10
            * (tnom / 300.15)
            * (tnom / 300.15).sqrt()
            * (21.556_598_1 - eg0 / (2.0 * vtm0)).exp();

        // Exact `b3temp.c` k1Given / nchGiven branching.
        let mut nch = spec.nch;
        if !spec.nch_given
            && let Some(g1) = spec.gamma1
            && g1 > 0.0
        {
            nch = (g1 * cox / 5.753e-12).powi(2);
        }
        let phi = if nch > ni {
            (2.0 * vtm0 * (nch / ni).ln()).max(0.4)
        } else {
            0.4
        };
        let sqrt_phi = phi.sqrt();
        let xdep0 = (2.0 * EPS_SI / (Q_E * nch * 1.0e6)).sqrt() * sqrt_phi;
        let litl = (3.0 * spec.xj * spec.tox).sqrt();
        let vbi = vtm0 * (1.0e20 * nch / (ni * ni)).ln();
        let cdep0 = (Q_E * EPS_SI * nch * 1.0e6 / (2.0 * phi)).sqrt();
        let factor1 = (EPS_SI / EPS_OX * spec.tox).sqrt();

        let gamma1 = spec.gamma1.unwrap_or_else(|| 5.753e-12 * nch.sqrt() / cox);
        let gamma2 = spec
            .gamma2
            .unwrap_or_else(|| 5.753e-12 * spec.nsub.sqrt() / cox);
        let vbx = spec
            .vbx
            .unwrap_or(phi - 7.734_8e-4 * nch * spec.xt * spec.xt);
        let vbm = spec.vbm.min(-0.1);

        // Exact Berkeley `b3temp.c` k1/k2 derivation: whenever both `K1` and `K2` are omitted,
        // derive them unconditionally from `gamma1`, `gamma2`, `vbx`, and `vbm`.
        let (k1, k2) = match (spec.k1, spec.k2) {
            (Some(k1_val), Some(k2_val)) => (k1_val, k2_val),
            (Some(k1_val), None) => (k1_val, 0.0),
            (None, Some(k2_val)) => (0.53, k2_val),
            (None, None) => {
                let t1 = (phi - vbx).max(0.01).sqrt() - sqrt_phi;
                let t0 = (phi * (phi - vbm).max(0.01)).sqrt() - phi;
                let denom = 2.0 * t0 + vbm;
                if denom.abs() > 1e-12 {
                    let k2_d = (gamma1 - gamma2) * t1 / denom;
                    let k1_d = gamma2 - 2.0 * k2_d * (phi - vbm).max(0.01).sqrt();
                    (k1_d.max(0.0), k2_d)
                } else {
                    (gamma1.max(0.0), 0.0)
                }
            }
        };

        let vth0_int = match spec.vth0 {
            Some(v) => sign * v,
            None => spec.vfb + phi + k1 * sqrt_phi,
        };

        let vbc = if k2 < 0.0 {
            let ratio = k1 / (2.0 * k2);
            let raw = 0.9 * (phi - ratio * ratio);
            raw.clamp(-30.0, -3.0)
        } else {
            -30.0
        };

        // Temperature-scaled mobility, saturation velocity, series resistance.
        let u0_si = if spec.u0 > 1.0 {
            spec.u0 * 1.0e-4
        } else {
            spec.u0
        };
        let u0_t = u0_si * tratio.powf(spec.ute);
        let ua_t = spec.ua + spec.ua1 * (tratio - 1.0);
        let ub_t = spec.ub + spec.ub1 * (tratio - 1.0);
        let uc_default = match spec.mobmod {
            Bsim3MobMod::Mod3 => -0.046,
            Bsim3MobMod::Mod1 | Bsim3MobMod::Mod2 => -4.65e-11,
        };
        let uc1_default = match spec.mobmod {
            Bsim3MobMod::Mod3 => -0.056,
            Bsim3MobMod::Mod1 | Bsim3MobMod::Mod2 => -5.6e-11,
        };
        let uc_t = spec.uc.unwrap_or(uc_default) + spec.uc1.unwrap_or(uc1_default) * (tratio - 1.0);
        let vsat_t = (spec.vsat - spec.at * (tratio - 1.0)).max(1.0e3);
        let rdsw_t = (spec.rdsw + spec.prt * (tratio - 1.0)).max(0.0);
        let rds0 = if rdsw_t > 0.0 {
            rdsw_t / (weff_prime * 1.0e6).powf(spec.wr)
        } else {
            0.0
        };

        // Precompute geometry-only DIBL exponential factors and zero-bias flatband voltage Vfbzb.
        let lt0 = factor1 * xdep0.sqrt();
        let dsub = spec.dsub.unwrap_or(spec.drout);
        let theta0_dsub = exp_theta(-0.5 * dsub * leff / lt0);
        let theta_drout = exp_theta(-0.5 * spec.drout * leff / lt0);
        let theta_rout = spec.pdiblc1 * theta_drout + spec.pdiblc2;
        let theta0_zb = exp_theta(-0.5 * spec.dvt1 * leff / lt0);
        let theta_w_zb = exp_theta(-0.5 * spec.dvt1w * weff_prime * leff / lt0);
        let nlx_zb = k1 * ((1.0 + spec.nlx / leff).sqrt() - 1.0) * sqrt_phi;
        let k3_zb = spec.k3 * spec.tox * phi / (weff_prime + spec.w0);
        let kt1_term = (spec.kt1 + spec.kt1l / leff) * (tratio - 1.0);
        let vth_zb = vth0_int + kt1_term + nlx_zb + k3_zb
            - theta0_zb * (spec.dvt0 * (vbi - phi))
            - theta_w_zb * (spec.dvt0w * (vbi - phi));
        let vfb_zb = vth_zb - phi - k1 * sqrt_phi;
        let ldeb = (EPS_SI * vtm0 / (Q_E * nch * 1.0e6)).sqrt() / 3.0;
        let acde = (nch / 2.0e16).powf(-0.25).clamp(0.4, 1.6);

        // Overlap capacitances per device (multiplied by M during evaluation).
        let cgso_eff = (spec.cgso + spec.cf).max(0.0) * weff_cv;
        let cgdo_eff = (spec.cgdo + spec.cf).max(0.0) * weff_cv;
        let cgbo_eff = spec.cgbo.max(0.0) * leff_cv;

        // Junction saturation currents and capacitances.
        let is_bs = (spec.js * spec.as_area + spec.jssw * spec.ps).max(0.0);
        let is_bd = (spec.js * spec.ad_area + spec.jssw * spec.pd).max(0.0);
        let cj_s = (spec.cj * spec.as_area).max(0.0);
        let cj_d = (spec.cj * spec.ad_area).max(0.0);
        let cjsw_s = (spec.cjsw * spec.ps).max(0.0);
        let cjsw_d = (spec.cjsw * spec.pd).max(0.0);

        let mult = spec.multiplier;
        let out = Self {
            sign,
            mult,
            leff,
            weff_prime,
            leff_cv,
            weff_cv,
            tox: spec.tox,
            cox,
            vtm,
            phi,
            sqrt_phi,
            xdep0,
            litl,
            vbi,
            cdep0,
            factor1,
            vbc,
            vth0_int,
            k1,
            k2,
            k3: spec.k3,
            k3b: spec.k3b,
            w0: spec.w0,
            nlx: spec.nlx,
            dvt0: spec.dvt0,
            dvt1: spec.dvt1,
            dvt2: spec.dvt2,
            dvt0w: spec.dvt0w,
            dvt1w: spec.dvt1w,
            dvt2w: spec.dvt2w,
            kt1_term,
            kt2_term: spec.kt2 * (tratio - 1.0),
            mobmod: spec.mobmod,
            u0_t,
            ua_t,
            ub_t,
            uc_t,
            vsat_t,
            a0: spec.a0,
            ags: spec.ags,
            b0: spec.b0,
            b1: spec.b1,
            keta: spec.keta,
            a1: spec.a1,
            a2: spec.a2,
            rds0,
            prwg: spec.prwg,
            prwb: spec.prwb,
            dwg: spec.dwg,
            dwb: spec.dwb,
            voff: spec.voff,
            nfactor: spec.nfactor,
            cit: spec.cit,
            cdsc: spec.cdsc,
            cdscb: spec.cdscb,
            cdscd: spec.cdscd,
            eta0: spec.eta0,
            etab: spec.etab,
            theta0_dsub,
            theta_rout,
            pclm: spec.pclm,
            pdiblcb: spec.pdiblcb,
            pscbe1: spec.pscbe1,
            pscbe2: spec.pscbe2,
            pvag: spec.pvag,
            delta: spec.delta,
            xj: spec.xj,
            capmod: spec.capmod,
            xpart: spec.xpart.clamp(0.0, 1.0),
            vfb_zb,
            ldeb,
            acde,
            cgso_eff,
            cgdo_eff,
            cgbo_eff,
            is_bs,
            is_bd,
            nvj: spec.nj * vtm,
            cj_s,
            cj_d,
            mj: spec.mj,
            pb: spec.pb,
            cjsw_s,
            cjsw_d,
            mjsw: spec.mjsw,
            pbsw: spec.pbsw,
            rd: spec.rd / mult,
            rs: spec.rs / mult,
            rg: spec.rg / mult,
            rb: spec.rb / mult,
            kf: spec.kf,
            af: spec.af,
            ef: spec.ef,
            stores: DynCompactCharge::star_stores(4),
        };
        if !out.u0_t.is_finite() || !out.cox.is_finite() || !out.vth0_int.is_finite() {
            return None;
        }
        Some(out)
    }

    /// Effective small-signal transconductance gain parameter `u0 * Cox * Weff / Leff` (`A/V²`).
    #[must_use]
    pub fn effective_gain(&self) -> f64 {
        self.mult * self.u0_t * self.cox * (self.weff_prime / self.leff)
    }

    /// Core forward-mode evaluation (`vds >= 0`) returning `(ids, q_g, q_d, q_s)` in `Dual3`
    /// with independent variables `[Vgs, Vds, Vbs]`.
    fn eval_intrinsic(&self, vgs_v: f64, vds_v: f64, vbs_v: f64) -> (Dual3, Dual3, Dual3, Dual3) {
        let vgs = Dual3::var(vgs_v, 0);
        let vds = Dual3::var(vds_v, 1);
        let vbs = Dual3::var(vbs_v, 2);

        // 1. Smooth Vbseff (lower clamp at vbc + exact b3ld.c 1/(1+...) upper clamp at 0.95*phi).
        let t0 = vbs - self.vbc - 0.001;
        let t1 = (t0 * t0 - 0.004 * self.vbc).sqrt();
        let mut vbseff = Dual3::constant(self.vbc) + (t0 + t1) * 0.5;
        let vbs_hi = 0.95 * self.phi;
        if vbseff.v > vbs_hi {
            let delta_hi = 0.05 * self.phi;
            let denom = Dual3::constant(1.0) + (vbseff - vbs_hi) / delta_hi;
            vbseff = Dual3::constant(self.phi) - Dual3::constant(delta_hi) / denom;
        }
        let phis = Dual3::constant(self.phi) - vbseff;
        let sqrt_phis = phis.sqrt();
        let xdep = sqrt_phis * (self.xdep0 / self.sqrt_phi);
        let sqrt_xdep = xdep.sqrt();

        // 2. Threshold voltage Vth (short-channel, narrow-width, NLX, DIBL, temperature).
        let dvt2_arg = vbseff * self.dvt2;
        let dvt2_fac = bsim3_clamp_neg_half(dvt2_arg);
        let lt1 = sqrt_xdep * self.factor1 * dvt2_fac;
        let theta0 = exp_theta_dual(Dual3::constant(-0.5 * self.dvt1 * self.leff) / lt1);

        let dvt2w_arg = vbseff * self.dvt2w;
        let dvt2w_fac = bsim3_clamp_neg_half(dvt2w_arg);
        let ltw = sqrt_xdep * self.factor1 * dvt2w_fac;
        let theta_w =
            exp_theta_dual(Dual3::constant(-0.5 * self.dvt1w * self.weff_prime * self.leff) / ltw);

        let eta_raw = Dual3::constant(self.eta0) + vbseff * self.etab;
        let eta_eff = if eta_raw.v < 1.0e-4 {
            (Dual3::constant(2.0e-4) - eta_raw) / (Dual3::constant(3.0) - eta_raw * 2.0e4)
        } else {
            eta_raw
        };
        let dvth_dibl = eta_eff * (self.theta0_dsub) * vds;

        let nlx_term = self.k1 * ((1.0 + self.nlx / self.leff).sqrt() - 1.0) * self.sqrt_phi;
        let k3_scale = self.tox * self.phi / (self.weff_prime + self.w0);
        let vth = Dual3::constant(self.vth0_int + nlx_term + self.kt1_term)
            + (sqrt_phis - self.sqrt_phi) * self.k1
            - vbseff * self.k2
            + (Dual3::constant(self.k3) + vbseff * self.k3b) * k3_scale
            - theta0 * (self.dvt0 * (self.vbi - self.phi))
            - theta_w * (self.dvt0w * (self.vbi - self.phi))
            - dvth_dibl
            + vbseff * self.kt2_term;

        // 3. Subthreshold swing n and smooth Vgsteff.
        let cdep = Dual3::constant(EPS_SI) / xdep;
        let cdsc_term =
            (Dual3::constant(self.cdsc) + vds * self.cdscd + vbseff * self.cdscb) * theta0;
        let n_minus_1 = (cdep * self.nfactor + cdsc_term + self.cit) / self.cox;
        let n = bsim3_clamp_neg_half(n_minus_1);

        let vgst = vgs - vth;
        let t10 = n * (2.0 * self.vtm);
        let vgst_nvt = vgst / t10;
        let exp_arg = (Dual3::constant(2.0 * self.voff) - vgst) / t10;
        let vgsteff = if vgst_nvt.v > EXP_THRESHOLD {
            vgst
        } else if exp_arg.v > EXP_THRESHOLD {
            let arg = (vgst - self.voff) / (n * self.vtm);
            arg.exp_clamped(EXP_THRESHOLD) * (self.vtm * self.cdep0 / self.cox)
        } else {
            let num = t10 * vgst_nvt.exp().ln_1p();
            let den = Dual3::constant(1.0) + n * (2.0 * self.cox / self.cdep0) * exp_arg.exp();
            num / den
        };

        // 4. Effective channel width Weff(Vgsteff, Vbseff).
        let weff_raw = Dual3::constant(self.weff_prime)
            - (vgsteff * self.dwg + (sqrt_phis - self.sqrt_phi) * self.dwb) * 2.0;
        let weff = if weff_raw.v < 2.0e-8 {
            let t0 = Dual3::constant(4.0e-8) - weff_raw;
            let t1 = Dual3::constant(3.0) - weff_raw * 1.0e8;
            t0 / t1
        } else {
            weff_raw
        };

        // 5. Exact Abulk (no K3 term; B0/(Weff'+B1) added; cubic AGS ratio).
        let t0_b = Dual3::constant(0.5 * self.k1) / sqrt_phis;
        let t2_b = Dual3::constant(self.leff)
            / (Dual3::constant(self.leff) + (xdep * self.xj).sqrt() * 2.0);
        let t1_b = t2_b * self.a0;
        let t3_b = t1_b * (Dual3::constant(1.0) - vgsteff * self.ags * t2_b * t2_b);
        let t4_b = self.b0 / (self.weff_prime + self.b1);
        let keta_fac = Dual3::constant(1.0) / bsim3_clamp_neg_09(vbseff * self.keta);
        let abulk0_raw = (Dual3::constant(1.0) + t0_b * (t1_b + t4_b)) * keta_fac;
        let abulk_raw = (Dual3::constant(1.0) + t0_b * (t3_b + t4_b)) * keta_fac;
        let abulk0 = bsim3_clamp_min_01(abulk0_raw);
        let abulk = bsim3_clamp_min_01(abulk_raw);

        // 6. Mobility MOBMOD = 1 / 2 / 3.
        let t5_mob = match self.mobmod {
            Bsim3MobMod::Mod1 => {
                let e_eff = (vgsteff + vth * 2.0) / self.tox;
                e_eff * (Dual3::constant(self.ua_t) + vbseff * self.uc_t)
                    + e_eff * e_eff * self.ub_t
            }
            Bsim3MobMod::Mod2 => {
                let e_eff = vgsteff / self.tox;
                e_eff * (Dual3::constant(self.ua_t) + vbseff * self.uc_t)
                    + e_eff * e_eff * self.ub_t
            }
            Bsim3MobMod::Mod3 => {
                let e_eff = (vgsteff + vth * 2.0) / self.tox;
                (e_eff * self.ua_t + e_eff * e_eff * self.ub_t)
                    * (Dual3::constant(1.0) + vbseff * self.uc_t)
            }
        };
        let denomi = if t5_mob.v >= -0.8 {
            t5_mob + 1.0
        } else {
            (t5_mob + 0.6) / (Dual3::constant(7.0) + t5_mob * 10.0)
        };
        let ueff = Dual3::constant(self.u0_t) / denomi;

        // 7. Bias-dependent parasitic resistance Rds, Esat, Vdsat, Vdseff.
        let rds = if self.rds0 > 0.0 {
            let fac = Dual3::constant(1.0)
                + vgsteff * self.prwg
                + (sqrt_phis - self.sqrt_phi) * self.prwb;
            let fac_clamped = if fac.v < 0.01 {
                Dual3::constant(0.01) / (Dual3::constant(2.0) - fac * 100.0)
            } else {
                fac
            };
            fac_clamped * self.rds0
        } else {
            Dual3::constant(0.0)
        };

        let esat = Dual3::constant(2.0 * self.vsat_t) / ueff;
        let esat_l = esat * self.leff;
        let lambda = if self.a1 == 0.0 {
            Dual3::constant(self.a2)
        } else {
            let raw = Dual3::constant(self.a2) + vgsteff * self.a1;
            if raw.v > 1.0 {
                Dual3::constant(1.0)
            } else if raw.v < 0.02 {
                Dual3::constant(0.02)
            } else {
                raw
            }
        };

        let vgsteff_2vtm = vgsteff + 2.0 * self.vtm;
        let wvcox = weff * (self.vsat_t * self.cox);
        let wvcox_rds = wvcox * rds;
        let inv_lam = lambda.recip();
        let vdsat = if self.rds0 == 0.0 && (lambda.v - 1.0).abs() < 1e-12 {
            esat_l * vgsteff_2vtm / (abulk * esat_l + vgsteff_2vtm)
        } else {
            let qa = abulk * abulk * wvcox_rds + (inv_lam - 1.0) * abulk;
            let qb = -(vgsteff_2vtm * (inv_lam * 2.0 - 1.0)
                + abulk * esat_l
                + abulk * vgsteff_2vtm * wvcox_rds * 3.0);
            let qc = vgsteff_2vtm * esat_l + vgsteff_2vtm * vgsteff_2vtm * wvcox_rds * 2.0;
            if qa.v.abs() < 1e-30 {
                -qc / qb
            } else {
                (-qb - (qb * qb - qa * qc * 4.0).sqrt()) / (qa * 2.0)
            }
        };

        let t1_vds = vdsat - vds - self.delta;
        let vdseff = vdsat - (t1_vds + (t1_vds * t1_vds + vdsat * (4.0 * self.delta)).sqrt()) * 0.5;
        let diff_vds = (vds - vdseff).smooth_pos(1.0e-12);

        // 8. Channel current Ids0, Rds attenuation, Early voltages Vasat/VACLM/VADIBL/VASCBE.
        let beta_eff = ueff * weff * (self.cox / self.leff);
        let g_ch =
            beta_eff * vgsteff * (Dual3::constant(1.0) - abulk * vdseff / (vgsteff_2vtm * 2.0))
                / (Dual3::constant(1.0) + vdseff / esat_l);
        let idsa = g_ch * vdseff / (Dual3::constant(1.0) + rds * g_ch);

        let vasat_num = esat_l
            + vdsat
            + wvcox_rds
                * vgsteff
                * (Dual3::constant(1.0) - abulk * vdsat / (vgsteff_2vtm * 2.0))
                * 2.0;
        let vasat_den = inv_lam * 2.0 - 1.0 + wvcox_rds * abulk;
        let vasat = vasat_num / vasat_den;

        let pvag_fac = Dual3::constant(1.0) + vgsteff * self.pvag / esat_l;
        let va_clm = if self.pclm > 0.0 {
            let cclm = (abulk * esat_l + vgsteff) / (abulk * esat * (self.pclm * self.litl));
            Some(cclm * diff_vds)
        } else {
            None
        };
        let va_dibl = if self.theta_rout > 0.0 {
            let dibl_b = bsim3_clamp_neg_09(vbseff * self.pdiblcb);
            let ab_vdsat = abulk * vdsat;
            let num = vgsteff_2vtm * (Dual3::constant(1.0) - ab_vdsat / (ab_vdsat + vgsteff_2vtm));
            let val = num / (dibl_b * self.theta_rout);
            Some(val)
        } else {
            None
        };
        let va_extra = match (va_clm, va_dibl) {
            (Some(vc), Some(vd)) => (vc * vd) / (vc + vd),
            (Some(vc), None) => vc,
            (None, Some(vd)) => vd,
            (None, None) => Dual3::constant(1.0e30),
        };
        let va = vasat + pvag_fac * va_extra;

        let scbe_fac =
            if self.pscbe2 > 0.0 && diff_vds.v > (self.pscbe1 * self.litl / EXP_THRESHOLD) {
                let inv_vascbe = (Dual3::constant(-self.pscbe1 * self.litl) / diff_vds).exp()
                    * (self.pscbe2 / self.leff);
                Dual3::constant(1.0) + diff_vds * inv_vascbe
            } else {
                Dual3::constant(1.0)
            };

        let ids = idsa * (Dual3::constant(1.0) + diff_vds / va) * scbe_fac;

        // 9. Intrinsic channel charges (CAPMOD=2/3 single-piece smooth Yang-Chatterjee / Ward-Dutton).
        let cox_wl = self.cox * self.weff_cv * self.leff_cv;
        let vfb_zb = self.vfb_zb;
        let vgb = vgs - vbs;
        let nvt_cv = n * self.vtm;
        let vgst_cv_arg = vgst / nvt_cv;
        let vgsteff_cv = if vgst_cv_arg.v > EXP_THRESHOLD {
            vgst
        } else if vgst_cv_arg.v < -EXP_THRESHOLD {
            nvt_cv * MIN_EXP
        } else {
            nvt_cv * vgst_cv_arg.exp().ln_1p()
        };

        let t3_fb = Dual3::constant(vfb_zb) - vgb - 0.02;
        let vfbeff = Dual3::constant(vfb_zb)
            - (t3_fb + (t3_fb * t3_fb + 0.08 * vfb_zb.abs().max(0.2)).sqrt()) * 0.5;
        let v_dep_arg = (vgb - vfbeff - vgsteff_cv).smooth_pos(1.0e-6);

        let abulk_cv = abulk0 * (1.0 + (1.0e-7 / self.leff_cv).powf(0.6));
        let (q_acc, q_sub0, cox_wl_inv, vgst_eff_inv) = if self.capmod == 3 {
            // BSIM3v3.3 CAPMOD=3 charge-thickness model (`b3ld.c`):
            // accumulation/depletion Debye centroid (`Vfbeff - Vfbzb <= 0`), inversion
            // quantum-mechanical centroid (using zero-bias `Vth_zb - Vfbzb - phi = k1 * sqrt(phi)`),
            // and `moin=15` `DeltaPhi`.
            let v_acc = vfbeff - vfb_zb;
            let t0_acc = (v_acc * (self.acde / (1.0e8 * self.tox))).exp_clamped(EXP_THRESHOLD);
            let xdc_acc = t0_acc * self.ldeb;
            let cox_acc = Dual3::constant(self.cox * EPS_SI) / (xdc_acc * self.cox + EPS_SI);
            let cox_wl_acc = cox_acc * (self.weff_cv * self.leff_cv);
            let q_acc = v_acc * cox_wl_acc * (-1.0);

            let t0_inv_raw = (vgsteff_cv + 4.0 * self.k1 * self.sqrt_phi) / (2.0e8 * self.tox);
            let t0_inv = t0_inv_raw.smooth_pos(1.0e-3);
            let xdc_inv = Dual3::constant(1.9e-9) / (Dual3::constant(1.0) + t0_inv.powf(0.7));
            let cox_eff = Dual3::constant(self.cox * EPS_SI) / (xdc_inv * self.cox + EPS_SI);
            let cox_wl_eff = cox_eff * (self.weff_cv * self.leff_cv);

            let k1_sq = (self.k1 * self.k1).max(1e-4);
            let s_dep = (Dual3::constant(1.0) + v_dep_arg * (4.0 / k1_sq)).sqrt() - 1.0;
            let q_sub0 = s_dep * cox_wl_acc * (-0.5 * k1_sq);

            let moin = 15.0;
            let dp_arg = vgsteff_cv * (vgsteff_cv + 2.0 * self.k1 * self.sqrt_phi)
                / (moin * k1_sq * self.vtm);
            let delta_phi = dp_arg.ln_1p() * self.vtm;
            let v_inv = (vgsteff_cv - delta_phi).smooth_pos(1.0e-6);
            (q_acc, q_sub0, cox_wl_eff, v_inv)
        } else {
            // CAPMOD=2 single-piece model (`b3ld.c`).
            let q_acc = (vfbeff - vfb_zb) * (-cox_wl);
            let k1_sq = (self.k1 * self.k1).max(1e-4);
            let s_dep = (Dual3::constant(1.0) + v_dep_arg * (4.0 / k1_sq)).sqrt() - 1.0;
            let q_sub0 = s_dep * (-0.5 * cox_wl * k1_sq);
            (q_acc, q_sub0, Dual3::constant(cox_wl), vgsteff_cv)
        };

        let vdsat_cv = (vgst_eff_inv + 1.0e-6) / abulk_cv;
        let delta_cv = 0.02;
        let t1_cv = vdsat_cv - vds - delta_cv;
        let vdseff_cv =
            vdsat_cv - (t1_cv + (t1_cv * t1_cv + vdsat_cv * (4.0 * delta_cv)).sqrt()) * 0.5;

        let ab_vds = abulk_cv * vdseff_cv;
        let denom_cv = vgst_eff_inv - ab_vds * 0.5 + 1.0e-6;
        let q_inv =
            (vgst_eff_inv - ab_vds * 0.5 + ab_vds * ab_vds / (denom_cv * 12.0)) * (-cox_wl_inv);
        let delta_q_sub = (Dual3::constant(1.0) - abulk_cv)
            * (vdseff_cv * 0.5 - ab_vds * vdseff_cv / (denom_cv * 12.0))
            * cox_wl_inv;

        let (q_d_int, q_s_int) = if (self.xpart - 0.5).abs() < 1e-6 {
            // 50/50 symmetric partition (`XPART = 0.5`).
            let half = q_inv * 0.5;
            (half, half)
        } else if self.xpart > 0.5 {
            // 0/100 partition (`XPART > 0.5`: all inversion charge on source in saturation).
            let qd = (vgst_eff_inv * 0.5 - ab_vds * 0.75 + ab_vds * ab_vds / (denom_cv * 8.0))
                * (-cox_wl_inv);
            (qd, q_inv - qd)
        } else {
            // Exact Ward-Dutton 40/60 partition (`XPART < 0.5`, BSIM3v3.3 `b3ld.c`):
            // At A = V (saturation, D = V/2): 1/2 - 1/3 + 1/12 + 1/60 = 4/15 = 0.40 * (2/3).
            let d2 = denom_cv * denom_cv;
            let qd = (vgst_eff_inv * 0.5 - ab_vds / 3.0
                + ab_vds * ab_vds / (denom_cv * 24.0)
                + ab_vds * ab_vds * ab_vds / (d2 * 240.0))
                * (-cox_wl_inv);
            (qd, q_inv - qd)
        };
        let q_b_int = q_acc + q_sub0 + delta_q_sub;
        let q_g_int = -(q_inv + q_b_int);

        // Overlap charges (CGSO, CGDO, CGBO).
        let vgd = vgs - vds;
        let q_ov_gs = vgs * self.cgso_eff;
        let q_ov_gd = vgd * self.cgdo_eff;
        let q_ov_gb = vgb * self.cgbo_eff;

        let q_g = q_g_int + q_ov_gs + q_ov_gd + q_ov_gb;
        let q_d = q_d_int - q_ov_gd;
        let q_s = q_s_int - q_ov_gs;

        (ids, q_g, q_d, q_s)
    }

    /// Evaluate junction diode current `(I, dI/dV)` for forward/reverse bulk junction voltage `v_j`.
    #[inline]
    fn diode_iv(&self, isat: f64, v_j: f64) -> (f64, f64) {
        if isat <= 0.0 {
            return (0.0, 0.0);
        }
        let arg = v_j / self.nvj;
        if arg <= EXP_THRESHOLD {
            let e = arg.exp();
            (isat * arg.exp_m1(), isat * e / self.nvj)
        } else {
            let e = EXP_THRESHOLD.exp();
            let i = isat * (e * (1.0 + (arg - EXP_THRESHOLD)) - 1.0);
            let g = isat * e / self.nvj;
            (i, g)
        }
    }

    /// Evaluate junction depletion charge `(Q, dQ/dV)` (bottom + sidewall) at junction bias `v_j`.
    #[inline]
    fn junction_q(&self, cj: f64, cjsw: f64, v_j: f64) -> (f64, f64) {
        let mut q = 0.0;
        let mut c = 0.0;
        for (c0, m, pb) in [(cj, self.mj, self.pb), (cjsw, self.mjsw, self.pbsw)] {
            if c0 <= 0.0 {
                continue;
            }
            let fc = 0.5;
            let fcp = fc * pb;
            if v_j <= fcp {
                let s = 1.0 - v_j / pb;
                let cap = c0 * s.powf(-m);
                let qj = if (1.0 - m).abs() > 1e-9 {
                    c0 * pb * (1.0 - s.powf(1.0 - m)) / (1.0 - m)
                } else {
                    -c0 * pb * s.ln()
                };
                q += qj;
                c += cap;
            } else {
                let s0 = 1.0 - fc;
                let f1 = s0.powf(-m);
                let f2 = m * s0.powf(-m - 1.0) / pb;
                let q0 = if (1.0 - m).abs() > 1e-9 {
                    c0 * pb * (1.0 - s0.powf(1.0 - m)) / (1.0 - m)
                } else {
                    -c0 * pb * s0.ln()
                };
                let dv = v_j - fcp;
                q += q0 + c0 * (f1 * dv + 0.5 * f2 * dv * dv);
                c += c0 * (f1 + f2 * dv);
            }
        }
        (q, c)
    }

    /// Evaluate `[D, G, S, B]` currents and Jacobian in caller order (`0=D, 1=G, 2=S, 3=B`).
    fn eval_load(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        out.reset(4);
        let s = self.sign;
        let vd = volts[0];
        let vg = volts[1];
        let vs = volts[2];
        let vb = volts[3];

        let vds_raw = s * (vd - vs);
        let rev = vds_raw < 0.0;
        let (vgs_in, vds_in, vbs_in) = if rev {
            (s * (vg - vd), -vds_raw, s * (vb - vd))
        } else {
            (s * (vg - vs), vds_raw, s * (vb - vs))
        };

        let (ids_d, _, _, _) = self.eval_intrinsic(vgs_in, vds_in, vbs_in);
        // Channel current from intrinsic drain to intrinsic source (multiplied by `mult` and `sign`).
        let i_ch = self.mult * s * ids_d.v;
        let gm = self.mult * ids_d.d[0];
        let gds = self.mult * ids_d.d[1];
        let gmb = self.mult * ids_d.d[2];

        // Map forward/reverse terminals: (d_eff, s_eff).
        let (d_idx, s_idx) = if rev {
            (2usize, 0usize)
        } else {
            (0usize, 2usize)
        };
        let g_idx = 1usize;
        let b_idx = 3usize;
        // Current enters d_idx and leaves s_idx:
        out.currents[d_idx] += i_ch;
        out.currents[s_idx] -= i_ch;
        // Derivatives wrt vgs = s*(V[g] - V[s_eff]), vds = s*(V[d_eff] - V[s_eff]), vbs = s*(V[b] - V[s_eff]).
        // Since i_ch = mult * s * ids and d(v_in)/dV = s * (+/-1), s*s = +1!
        for ([p, m], g) in [
            ([g_idx, s_idx], gm),
            ([d_idx, s_idx], gds),
            ([b_idx, s_idx], gmb),
        ] {
            out.jacobian[d_idx * 4 + p] += g;
            out.jacobian[d_idx * 4 + m] -= g;
            out.jacobian[s_idx * 4 + p] -= g;
            out.jacobian[s_idx * 4 + m] += g;
        }

        // Bulk-source & bulk-drain junction diodes: forward when s*(Vb - Vs) > 0.
        let (ibs, gbs) = self.diode_iv(self.mult * self.is_bs, s * (vb - vs));
        let (ibd, gbd) = self.diode_iv(self.mult * self.is_bd, s * (vb - vd));
        out.currents[3] += s * (ibs + ibd);
        out.currents[2] -= s * ibs;
        out.currents[0] -= s * ibd;
        // BS conductance
        out.jacobian[3 * 4 + 3] += gbs;
        out.jacobian[3 * 4 + 2] -= gbs;
        out.jacobian[2 * 4 + 3] -= gbs;
        out.jacobian[2 * 4 + 2] += gbs;
        // BD conductance
        out.jacobian[3 * 4 + 3] += gbd;
        out.jacobian[3 * 4] -= gbd;
        out.jacobian[3] -= gbd;
        out.jacobian[0] += gbd;

        out.is_finite().then_some(())
    }

    /// Evaluate `[D, G, S, B]` charges and capacitance matrix via star decomposition onto `B (3)`.
    fn eval_stored(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        let s = self.sign;
        let vd = volts[0];
        let vg = volts[1];
        let vs = volts[2];
        let vb = volts[3];

        let vds_raw = s * (vd - vs);
        let rev = vds_raw < 0.0;
        let (vgs_in, vds_in, vbs_in) = if rev {
            (s * (vg - vd), -vds_raw, s * (vb - vd))
        } else {
            (s * (vg - vs), vds_raw, s * (vb - vs))
        };

        let (_, qg_d, qd_d, qs_d) = self.eval_intrinsic(vgs_in, vds_in, vbs_in);

        // Map charges and derivatives to caller [0=D, 1=G, 2=S] (reference node 3 = B).
        let (d_idx, s_idx) = if rev {
            (2usize, 0usize)
        } else {
            (0usize, 2usize)
        };
        let g_idx = 1usize;
        let b_idx = 3usize;

        let mut q = [0.0_f64; 3]; // [Q_D, Q_G, Q_S]
        let mut dq = [0.0_f64; 3 * 4];

        let mut add_term = |term: usize, qd: Dual3| {
            q[term] += self.mult * s * qd.v;
            // d(q_term)/dV_k = mult * s * (d[0]*s*(g - s_eff) + d[1]*s*(d_eff - s_eff) + d[2]*s*(b - s_eff))
            let row = term * 4;
            let cg = self.mult * qd.d[0];
            let cd = self.mult * qd.d[1];
            let cb = self.mult * qd.d[2];
            dq[row + g_idx] += cg;
            dq[row + s_idx] -= cg;
            dq[row + d_idx] += cd;
            dq[row + s_idx] -= cd;
            dq[row + b_idx] += cb;
            dq[row + s_idx] -= cb;
        };
        add_term(g_idx, qg_d);
        add_term(d_idx, qd_d);
        add_term(s_idx, qs_d);

        // Bulk-source and bulk-drain depletion charges: Q_jbs on B -> -Q_jbs on S.
        let (q_jbs, c_jbs) = self.junction_q(
            self.mult * self.cj_s,
            self.mult * self.cjsw_s,
            s * (vb - vs),
        );
        let (q_jbd, c_jbd) = self.junction_q(
            self.mult * self.cj_d,
            self.mult * self.cjsw_d,
            s * (vb - vd),
        );
        // Q_S -= s * q_jbs; dQ_S/dVb = -c_jbs, dQ_S/dVs = +c_jbs
        q[2] -= s * q_jbs;
        dq[2 * 4 + 3] -= c_jbs;
        dq[2 * 4 + 2] += c_jbs;
        // Q_D -= s * q_jbd; dQ_D/dVb = -c_jbd, dQ_D/dVd = +c_jbd
        q[0] -= s * q_jbd;
        dq[3] -= c_jbd;
        dq[0] += c_jbd;

        out.fill_from_terminal_charges(4, volts, &q, &dq);
        out.is_finite().then_some(())
    }
}

impl CompactModelPlugin for Bsim3 {
    fn model_name(&self) -> &'static str {
        "bsim3v3.3"
    }

    fn num_terminals(&self) -> usize {
        4
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        let mut leads = Vec::new();
        for (idx, tag, r) in [
            (0, "drain", self.rd),
            (1, "gate", self.rg),
            (2, "source", self.rs),
            (3, "bulk", self.rb),
        ] {
            if r > 0.0 {
                leads.push((idx, tag, ElectricalImpedance::from_base(r)));
            }
        }
        leads
    }

    fn paths(&self) -> &[[usize; 2]] {
        &BSIM3_PATHS
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &BSIM3_JUNCTIONS
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(4);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        self.eval_load(volts, out)
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        self.eval_stored(volts, out)
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        out.copy_from_slice(new);
        if new.len() != 4 || old.len() != 4 || out.len() != 4 {
            return;
        }
        let s = self.sign;
        let vgs_new = s * (new[1] - new[2]);
        let vgs_old = s * (old[1] - old[2]);
        let vgs_lim = bsim3_fet_limit(vgs_new, vgs_old, self.vth0_int);
        // Only overwrite `out` when limiting actually fired; recomputing `vs + (vx - vs)`
        // unconditionally can differ from `new` by 1 ULP when `vs != 0`, preventing Newton's
        // exact-step check (`target == present`) from terminating.
        if vgs_lim != vgs_new {
            out[1] = new[2] + s * vgs_lim;
        }

        let vds_new = s * (new[0] - new[2]);
        let vds_old = s * (old[0] - old[2]);
        let dvds = vds_new - vds_old;
        if dvds.abs() > 5.0 {
            let vds_lim = vds_old + dvds.signum() * 5.0;
            out[0] = new[2] + s * vds_lim;
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let mut load = DynCompactLoad::zeros(4);
        if self.eval_load(volts, &mut load).is_none() {
            return Vec::new();
        }
        let t = temperature.into_base().max(0.0);
        let gm = load.jacobian[1].abs();
        let gds = load.jacobian[0].abs();
        let g_noise = gm.max(1.5 * gds);
        let white = (8.0 / 3.0) * K_B * t * g_noise;
        let id_abs = load.currents[0].abs();
        let flicker_psd_1hz = if self.kf > 0.0 && id_abs > 0.0 {
            self.mult * self.kf * (id_abs / self.mult).powf(self.af)
                / (self.cox * self.leff * self.leff)
        } else {
            0.0
        };
        vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [0, 2],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
            flicker_psd_1hz,
            flicker_exp: self.ef,
        }]
    }

    fn dc_beta_term(&self, volts: &[f64]) -> Option<(usize, usize, f64, f64)> {
        if volts.len() != 4 {
            return None;
        }
        let s = self.sign;
        let (vd, vg, vs, vb) = (volts[0], volts[1], volts[2], volts[3]);
        let vds_raw = s * (vd - vs);
        let rev = vds_raw < 0.0;
        let (vgs_in, vds_in, vbs_in) = if rev {
            (s * (vg - vd), -vds_raw, s * (vb - vd))
        } else {
            (s * (vg - vs), vds_raw, s * (vb - vs))
        };
        let (ids_d, _, _, _) = self.eval_intrinsic(vgs_in, vds_in, vbs_in);
        let i_ch = if rev {
            -self.mult * s * ids_d.v
        } else {
            self.mult * s * ids_d.v
        };
        Some((0, 2, i_ch, self.effective_gain()))
    }
}

/// Scalar `exp(x) * (1 + 2 * exp(x))` clamped for `x <= -34`.
#[inline]
fn exp_theta(x: f64) -> f64 {
    if x < -EXP_THRESHOLD {
        MIN_EXP * (1.0 + 2.0 * MIN_EXP)
    } else if x > EXP_THRESHOLD {
        MAX_EXP * (1.0 + 2.0 * MAX_EXP)
    } else {
        let e = x.exp();
        e * (1.0 + 2.0 * e)
    }
}

/// Dual `exp(x) * (1 + 2 * exp(x))` clamped cleanly outside `[-34, 34]`.
#[inline]
fn exp_theta_dual(x: Dual3) -> Dual3 {
    if x.v < -EXP_THRESHOLD {
        Dual3::constant(MIN_EXP * (1.0 + 2.0 * MIN_EXP))
    } else if x.v > EXP_THRESHOLD {
        Dual3::constant(MAX_EXP * (1.0 + 2.0 * MAX_EXP))
    } else {
        let e = x.exp();
        e * (e * 2.0 + 1.0)
    }
}

/// Exact `b3ld.c` smooth rational floor for `1 + x` when `x < -0.5`.
#[inline]
fn bsim3_clamp_neg_half(x: Dual3) -> Dual3 {
    if x.v >= -0.5 {
        x + 1.0
    } else {
        (x * 3.0 + 1.0) / (x * 8.0 + 3.0)
    }
}

/// Exact `b3ld.c` smooth rational floor for `1 + x` when `x < -0.9` (`C^1`, strictly `> 0.05`).
#[inline]
fn bsim3_clamp_neg_09(x: Dual3) -> Dual3 {
    if x.v >= -0.9 {
        x + 1.0
    } else {
        (x + 0.8) / (x * 20.0 + 17.0)
    }
}

/// Exact `b3ld.c` smooth rational floor for `Abulk >= 0.1`.
#[inline]
fn bsim3_clamp_min_01(x: Dual3) -> Dual3 {
    if x.v >= 0.1 {
        x
    } else {
        (Dual3::constant(0.2) - x) / (Dual3::constant(3.0) - x * 20.0)
    }
}

/// SPICE `DEVfetlim` gate-source voltage limiter.
fn bsim3_fet_limit(new: f64, old: f64, vto: f64) -> f64 {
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
            } else if delv >= vtsthi {
                old + vtsthi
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
