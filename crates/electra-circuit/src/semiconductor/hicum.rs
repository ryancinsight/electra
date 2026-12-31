//! Pure-Rust HICUM/L2 v2.40 compact bipolar transistor model (`LEVEL=8`, `#273`).
//!
//! Implements the HICUM/L2 v2.40 (High-Current Model) physics with zero `unsafe` code and zero
//! external dependencies:
//! - Collapsible internal nodes `ci, bp, bi, ei, si` (keeping temperature-modulated extrinsic
//!   resistances `RCX`/`RBX`/`RE`/`RSU` internal when self-heating `RTH > 0` is active, and
//!   opening constant isothermal leads when `RTH == 0`).
//! - 3-terminal `[C, B, E]` (implicit substrate grounded), 4-terminal `[C, B, E, S]`, and
//!   5-terminal electro-thermal `[C, B, E, S, T]` configurations (with `GMIN` shunting on `[T, 0]`
//!   when `RTH == 0`).
//! - Generalized Integral Charge Control Relation (GICCR) transfer current `I_T = i_Tf - i_Tr`
//!   distinguishing GICCR-weighted hole charge `Q_pT` (`HJEI`, `HJCI`, `HF0`, `HFE`) from
//!   unweighted hole charge `Q_p` (modulating internal base resistance `R_bi`).
//! - Smooth Kirk critical current `I_ck(V_cei)` (`RCI0`, `VLIM`, `VCES`, `VPT`, `AHC`, `THCS`)
//!   with exact self-consistent scalar Newton solve for `i_Tf` and exact Implicit Function Theorem
//!   differentiation in [`Dual<6>`].
//! - Internal and perimeter B-E and B-C diodes (`IBEIS`/`IREIS`, `IBEPS`/`IREPS`, `IBCIS`,
//!   `IBCXS`), weak avalanche (`FAVL`, `QAVL`), parasitic substrate transistor (`ITSF`, `MSF`),
//!   collector-substrate diode (`ISCS`, `MSC`), smooth `C^∞` depletion + diffusion + overlap
//!   charges, and electro-thermal self-heating (`RTH`, `CTH`).
//!
//! Reference: M. Schröter and A. Chakravorty, *Compact Hierarchical Bipolar Transistor Modeling
//! with HICUM*, World Scientific (2010); HICUM/L2 v2.40 Documentation.

use super::compact::{CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource};
use super::dual::Dual;
use super::{Polarity, ThermodynamicTemperature, not_negative, positive};
use crate::ElectricalImpedance;

type Dual6 = Dual<6>;

const K_B: f64 = 1.380_649e-23;
const Q_E: f64 = 1.602_176_634e-19;
const EXP_MAX: f64 = 40.0;

/// Parameters of a HICUM/L2 v2.40 bipolar transistor (`LEVEL=8`) at reference temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HicumL2Spec {
    /// NPN (`Polarity::N`) or PNP (`Polarity::P`).
    pub polarity: Polarity,
    /// Number of external caller terminals (`3`, `4`, or `5` for `[C, B, E, [S, [T]]]`).
    pub external_terminals: usize,
    /// Device area/parallel scale factor (`AREA * M > 0`).
    pub scale: f64,
    /// Reference temperature `TNOM` (`K`, default `300.15`).
    pub tnom: ThermodynamicTemperature,
    /// GICCR constant `C10` (`A·C`, default `2.0e-30`).
    pub c10: f64,
    /// Zero-bias hole charge `QP0` (`C`, default `2.0e-14`).
    pub qp0: f64,
    /// Forward transfer ideality factor `MCF` (default `1.0`).
    pub mcf: f64,
    /// B-E depletion charge GICCR weight `HJEI` (default `1.0`).
    pub hjei: f64,
    /// B-C depletion charge GICCR weight `HJCI` (default `1.0`).
    pub hjci: f64,
    /// Low-current minority charge GICCR weight `HF0` (default `1.0`).
    pub hf0: f64,
    /// High-current emitter minority charge GICCR weight `HFE` (default `1.0`).
    pub hfe: f64,
    /// High-current collector minority charge GICCR weight `HFC` (default `1.0`).
    pub hfc: f64,
    /// Low-current forward transit time `T0` (`s`, default `0.0`).
    pub t0: f64,
    /// High-current storage transit time `THCS` (`s`, default `0.0`).
    pub thcs: f64,
    /// Smoothing factor for Kirk width `AHC` (default `0.1`).
    pub ahc: f64,
    /// Reverse transit time `TR` (`s`, default `0.0`).
    pub tr: f64,
    /// Quasi-static excess-phase partition factor `ALIT` (default `0.333`).
    pub alit: f64,
    /// Internal collector resistance at low field `RCI0` (`Ω`, default `150.0`).
    pub rci0: f64,
    /// Collector velocity saturation voltage `VLIM` (`V`, default `0.5`).
    pub vlim: f64,
    /// Internal collector-emitter saturation voltage `VCES` (`V`, default `0.1`).
    pub vces: f64,
    /// Collector punch-through voltage `VPT` (`V`, `0.0` = disabled).
    pub vpt: f64,
    /// Internal B-E saturation current `IBEIS` (`A`, default `1.0e-18`).
    pub ibeis: f64,
    /// Internal B-E ideality factor `MBEI` (default `1.0`).
    pub mbei: f64,
    /// Internal B-E recombination current `IREIS` (`A`, default `0.0`).
    pub ireis: f64,
    /// Internal B-E recombination ideality `MREI` (default `2.0`).
    pub mrei: f64,
    /// Perimeter B-E saturation current `IBEPS` (`A`, default `0.0`).
    pub ibeps: f64,
    /// Perimeter B-E ideality factor `MBEP` (default `1.0`).
    pub mbep: f64,
    /// Perimeter B-E recombination current `IREPS` (`A`, default `0.0`).
    pub ireps: f64,
    /// Perimeter B-E recombination ideality `MREP` (default `2.0`).
    pub mrep: f64,
    /// Internal B-C saturation current `IBCIS` (`A`, default `1.0e-16`).
    pub ibcis: f64,
    /// Internal B-C ideality factor `MBCI` (default `1.0`).
    pub mbci: f64,
    /// External B-C saturation current `IBCXS` (`A`, default `0.0`).
    pub ibcxs: f64,
    /// External B-C ideality factor `MBCX` (default `1.0`).
    pub mbcx: f64,
    /// Weak avalanche prefactor `FAVL` (`V^-1`, default `0.0`).
    pub favl: f64,
    /// Weak avalanche charge parameter `QAVL` (`C`, default `0.0`).
    pub qavl: f64,
    /// Parasitic substrate transistor transfer current `ITSF` (`A`, default `0.0`).
    pub itsf: f64,
    /// Parasitic substrate transistor ideality `MSF` (default `1.0`).
    pub msf: f64,
    /// Collector-substrate diode saturation current `ISCS` (`A`, default `0.0`).
    pub iscs: f64,
    /// Collector-substrate diode ideality `MSC` (default `1.0`).
    pub msc: f64,
    /// Zero-bias internal base resistance `RBI0` (`Ω`, default `0.0`).
    pub rbi0: f64,
    /// External base resistance `RBX` (`Ω`, default `0.0`).
    pub rbx: f64,
    /// External collector resistance `RCX` (`Ω`, default `0.0`).
    pub rcx: f64,
    /// Emitter series resistance `RE` (`Ω`, default `0.0`).
    pub re: f64,
    /// Substrate series resistance `RSU` (`Ω`, default `0.0`).
    pub rsu: f64,
    /// Zero-bias internal B-E depletion capacitance `CJEI0` (`F`, default `1.0e-20`).
    pub cjei0: f64,
    /// Internal B-E built-in voltage `VDEI` (`V`, default `0.9`).
    pub vdei: f64,
    /// Internal B-E grading coefficient `ZEI` (default `0.5`).
    pub zei: f64,
    /// Internal B-E max capacitance ratio `AJEI` (default `2.5`).
    pub ajei: f64,
    /// Zero-bias perimeter B-E depletion capacitance `CJEP0` (`F`, default `0.0`).
    pub cjep0: f64,
    /// Perimeter B-E built-in voltage `VDEP` (`V`, default `0.9`).
    pub vdep: f64,
    /// Perimeter B-E grading coefficient `ZEP` (default `0.5`).
    pub zep: f64,
    /// Perimeter B-E max capacitance ratio `AJEP` (default `2.5`).
    pub ajep: f64,
    /// Zero-bias internal B-C depletion capacitance `CJCI0` (`F`, default `1.0e-20`).
    pub cjci0: f64,
    /// Internal B-C built-in voltage `VDCI` (`V`, default `0.7`).
    pub vdci: f64,
    /// Internal B-C grading coefficient `ZCI` (default `0.4`).
    pub zci: f64,
    /// Internal B-C punch-through voltage `VPTCI` (`V`, default `100.0`).
    pub vptci: f64,
    /// Zero-bias external B-C depletion capacitance `CJCX0` (`F`, default `0.0`).
    pub cjcx0: f64,
    /// External B-C built-in voltage `VDCX` (`V`, default `0.7`).
    pub vdcx: f64,
    /// External B-C grading coefficient `ZCX` (default `0.4`).
    pub zcx: f64,
    /// External B-C punch-through voltage `VPTCX` (`V`, default `100.0`).
    pub vptcx: f64,
    /// Zero-bias collector-substrate depletion capacitance `CJS0` (`F`, default `0.0`).
    pub cjs0: f64,
    /// Collector-substrate built-in voltage `VDS` (`V`, default `0.6`).
    pub vds: f64,
    /// Collector-substrate grading coefficient `ZS` (default `0.5`).
    pub zs: f64,
    /// Collector-substrate punch-through voltage `VPTS` (`V`, default `100.0`).
    pub vpts: f64,
    /// Parasitic B-E capacitance `CBEPAR` (`F`, default `0.0`).
    pub cbepar: f64,
    /// Parasitic B-C capacitance `CBCPAR` (`F`, default `0.0`).
    pub cbcpar: f64,
    /// Self-heating mode `FLSH` (`0` = disabled, `1` = core transfer+avalanche power,
    /// `2` = full branch and series-resistor power; default `1`).
    pub flsh: u8,
    /// Thermal resistance `RTH` (`K/W`, `0.0` = isothermal).
    pub rth: f64,
    /// Thermal capacitance `CTH` (`J/K`, default `0.0`).
    pub cth: f64,
    /// Bandgap voltage `VGB` (`V`, default `1.17`).
    pub vgb: f64,
    /// Transfer current temperature exponent `ZETACT` (default `3.0`).
    pub zetact: f64,
    /// Base diode temperature exponent `ZETABET` (default `3.5`).
    ///
    /// Matches `ngspice-47` HICUM/L2 v2.4.0 `FLCOMP` semantics: under the default `FLCOMP = 0`
    /// (`FLCOMP < 2.3`, used by [`HicumL2::new`]), all base, collector, and substrate diodes use
    /// `mg = 3.0` and ignore `zetabet`. Under `FLCOMP >= 2.3` (enabled via [`HicumL2::with_flcomp`]
    /// or SPICE `.model ... FLCOMP=2.4`), `zetabet` scales only `IBEIS` and `IBEPS` while
    /// `IREIS`, `IREPS`, `IBCIS`, `IBCXS`, and `ISCS` remain on `mg = 3.0`.
    pub zetabet: f64,
    /// Epilayer resistance temperature exponent `ZETACI` (default `0.0`).
    pub zetaci: f64,
    /// Base resistance temperature exponent `ZETARBI` (default `0.0`).
    pub zetarbi: f64,
    /// Extrinsic base resistance temperature exponent `ZETARBX` (default `0.0`).
    pub zetarbx: f64,
    /// Extrinsic collector resistance temperature exponent `ZETARCX` (default `0.0`).
    pub zetarcx: f64,
    /// Emitter resistance temperature exponent `ZETARE` (default `0.0`).
    pub zetare: f64,
    /// Flicker noise coefficient `KF` (default `0.0`).
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `2.0`).
    pub af: f64,
}

impl HicumL2Spec {
    /// Default HICUM/L2 v2.40 parameters for the given polarity and terminal count (`3..=5`).
    #[must_use]
    pub fn default_for(polarity: Polarity, external_terminals: usize) -> Self {
        Self {
            polarity,
            external_terminals,
            scale: 1.0,
            tnom: ThermodynamicTemperature::from_base(300.15),
            c10: 2.0e-30,
            qp0: 2.0e-14,
            mcf: 1.0,
            hjei: 1.0,
            hjci: 1.0,
            hf0: 1.0,
            hfe: 1.0,
            hfc: 1.0,
            t0: 0.0,
            thcs: 0.0,
            ahc: 0.1,
            tr: 0.0,
            alit: 0.333,
            rci0: 150.0,
            vlim: 0.5,
            vces: 0.1,
            vpt: 0.0,
            ibeis: 1.0e-18,
            mbei: 1.0,
            ireis: 0.0,
            mrei: 2.0,
            ibeps: 0.0,
            mbep: 1.0,
            ireps: 0.0,
            mrep: 2.0,
            ibcis: 1.0e-16,
            mbci: 1.0,
            ibcxs: 0.0,
            mbcx: 1.0,
            favl: 0.0,
            qavl: 0.0,
            itsf: 0.0,
            msf: 1.0,
            iscs: 0.0,
            msc: 1.0,
            rbi0: 0.0,
            rbx: 0.0,
            rcx: 0.0,
            re: 0.0,
            rsu: 0.0,
            cjei0: 1.0e-20,
            vdei: 0.9,
            zei: 0.5,
            ajei: 2.5,
            cjep0: 0.0,
            vdep: 0.9,
            zep: 0.5,
            ajep: 2.5,
            cjci0: 1.0e-20,
            vdci: 0.7,
            zci: 0.4,
            vptci: 100.0,
            cjcx0: 0.0,
            vdcx: 0.7,
            zcx: 0.4,
            vptcx: 100.0,
            cjs0: 0.0,
            vds: 0.6,
            zs: 0.5,
            vpts: 100.0,
            cbepar: 0.0,
            cbcpar: 0.0,
            flsh: 1,
            rth: 0.0,
            cth: 0.0,
            vgb: 1.17,
            zetact: 3.0,
            zetabet: 3.5,
            zetaci: 0.0,
            zetarbi: 0.0,
            zetarbx: 0.0,
            zetarcx: 0.0,
            zetare: 0.0,
            kf: 0.0,
            af: 2.0,
        }
    }
}

impl Default for HicumL2Spec {
    fn default() -> Self {
        Self::default_for(Polarity::N, 4)
    }
}

/// Prepared pure-Rust HICUM/L2 v2.40 bipolar transistor implementing [`CompactModelPlugin`].
#[derive(Clone, Debug)]
pub struct HicumL2 {
    spec: HicumL2Spec,
    t_amb: f64,
    t_nom: f64,
    sign: f64,
    use_zetabet: bool,
    self_heating: bool,
    use_gnd: bool,
    total: usize,
    internal_names: Vec<&'static str>,
    idx_c: usize,
    idx_b: usize,
    idx_e: usize,
    idx_s: usize,
    idx_ci: usize,
    idx_bp: usize,
    idx_bi: usize,
    idx_ei: usize,
    idx_si: usize,
    idx_dt: Option<usize>,
    idx_gnd: Option<usize>,
    leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    paths: Vec<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    stores: Vec<[usize; 2]>,
}

impl HicumL2 {
    /// Construct a HICUM/L2 v2.40 instance at ambient `temperature`. Returns `None` if any
    /// parameter is invalid or out of physical range.
    #[must_use]
    pub fn new(spec: &HicumL2Spec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t_amb = temperature.into_base();
        let t_nom = spec.tnom.into_base();
        if !((3..=5).contains(&spec.external_terminals)
            && spec.flsh <= 2
            && positive(t_amb)
            && positive(t_nom)
            && positive(spec.scale)
            && positive(spec.c10)
            && positive(spec.qp0)
            && positive(spec.mcf)
            && positive(spec.rci0)
            && positive(spec.vlim)
            && positive(spec.ahc)
            && positive(spec.mbei)
            && positive(spec.mrei)
            && positive(spec.mbep)
            && positive(spec.mrep)
            && positive(spec.mbci)
            && positive(spec.mbcx)
            && positive(spec.msf)
            && positive(spec.msc)
            && positive(spec.vdei)
            && positive(spec.vdep)
            && positive(spec.vdci)
            && positive(spec.vdcx)
            && positive(spec.vds)
            && not_negative(spec.zei)
            && spec.zei < 0.99
            && not_negative(spec.zep)
            && spec.zep < 0.99
            && not_negative(spec.zci)
            && spec.zci < 0.99
            && not_negative(spec.zcx)
            && spec.zcx < 0.99
            && not_negative(spec.zs)
            && spec.zs < 0.99
            && spec.ajei > 1.0
            && spec.ajep > 1.0
            && not_negative(spec.hjei)
            && not_negative(spec.hjci)
            && not_negative(spec.hf0)
            && not_negative(spec.hfe)
            && not_negative(spec.hfc)
            && not_negative(spec.t0)
            && not_negative(spec.thcs)
            && not_negative(spec.tr)
            && not_negative(spec.alit)
            && not_negative(spec.vpt)
            && not_negative(spec.vptci)
            && not_negative(spec.vptcx)
            && not_negative(spec.vpts)
            && not_negative(spec.ibeis)
            && not_negative(spec.ireis)
            && not_negative(spec.ibeps)
            && not_negative(spec.ireps)
            && not_negative(spec.ibcis)
            && not_negative(spec.ibcxs)
            && not_negative(spec.favl)
            && not_negative(spec.qavl)
            && not_negative(spec.itsf)
            && not_negative(spec.iscs)
            && not_negative(spec.rbi0)
            && not_negative(spec.rbx)
            && not_negative(spec.rcx)
            && not_negative(spec.re)
            && not_negative(spec.rsu)
            && not_negative(spec.cjei0)
            && not_negative(spec.cjep0)
            && not_negative(spec.cjci0)
            && not_negative(spec.cjcx0)
            && not_negative(spec.cjs0)
            && not_negative(spec.cbepar)
            && not_negative(spec.cbcpar)
            && not_negative(spec.rth)
            && not_negative(spec.cth)
            && not_negative(spec.kf)
            && not_negative(spec.af)
            && spec.vces.is_finite()
            && spec.vgb.is_finite()
            && spec.zetact.is_finite()
            && spec.zetabet.is_finite()
            && spec.zetaci.is_finite()
            && spec.zetarbi.is_finite()
            && spec.zetarbx.is_finite()
            && spec.zetarcx.is_finite()
            && spec.zetare.is_finite())
        {
            return None;
        }

        let self_heating = spec.flsh > 0 && spec.rth > 0.0;
        let has_ext_s = spec.external_terminals >= 4;
        let has_ext_t = spec.external_terminals == 5;
        let use_gnd = !has_ext_s || has_ext_t || self_heating;

        let mut internal_names: Vec<&'static str> = Vec::new();
        let mut next_node = spec.external_terminals;
        let mut alloc_internal = |name: &'static str| -> usize {
            internal_names.push(name);
            let idx = next_node;
            next_node += 1;
            idx
        };

        let idx_c = 0usize;
        let idx_b = 1usize;
        let idx_e = 2usize;

        let r_ratio = |exp: f64| (t_amb / t_nom).powf(exp);
        let mut leads = Vec::new();

        let idx_ci = if spec.rcx > 0.0 {
            if self_heating {
                alloc_internal("ci")
            } else {
                leads.push((
                    idx_c,
                    "rcx",
                    ElectricalImpedance::from_base(spec.rcx * r_ratio(spec.zetarcx) / spec.scale),
                ));
                idx_c
            }
        } else {
            idx_c
        };
        let idx_bp = if spec.rbx > 0.0 {
            if self_heating {
                alloc_internal("bp")
            } else {
                leads.push((
                    idx_b,
                    "rbx",
                    ElectricalImpedance::from_base(spec.rbx * r_ratio(spec.zetarbx) / spec.scale),
                ));
                idx_b
            }
        } else {
            idx_b
        };
        let idx_bi = if spec.rbi0 > 0.0 {
            alloc_internal("bi")
        } else {
            idx_bp
        };
        let idx_ei = if spec.re > 0.0 {
            if self_heating {
                alloc_internal("ei")
            } else {
                leads.push((
                    idx_e,
                    "re",
                    ElectricalImpedance::from_base(spec.re * r_ratio(spec.zetare) / spec.scale),
                ));
                idx_e
            }
        } else {
            idx_e
        };
        let idx_si_internal = if has_ext_s && spec.rsu > 0.0 && self_heating {
            Some(alloc_internal("si"))
        } else {
            None
        };
        let idx_dt_internal = if self_heating && !has_ext_t {
            Some(alloc_internal("dt"))
        } else {
            None
        };

        let idx_gnd = if use_gnd {
            let g = next_node;
            next_node += 1;
            Some(g)
        } else {
            None
        };
        let total = next_node;

        let idx_s = if has_ext_s { 3usize } else { idx_gnd.unwrap() };
        let idx_si = if has_ext_s && spec.rsu > 0.0 {
            if let Some(si) = idx_si_internal {
                si
            } else {
                leads.push((
                    idx_s,
                    "rsu",
                    ElectricalImpedance::from_base(spec.rsu / spec.scale),
                ));
                idx_s
            }
        } else {
            idx_s
        };
        let idx_dt = if has_ext_t {
            Some(4usize)
        } else {
            idx_dt_internal
        };

        let mut paths = Vec::new();
        let push_pair = |vec: &mut Vec<[usize; 2]>, a: usize, b: usize| {
            if a != b && !vec.contains(&[a, b]) && !vec.contains(&[b, a]) {
                vec.push([a, b]);
            }
        };
        push_pair(&mut paths, idx_c, idx_ci);
        push_pair(&mut paths, idx_b, idx_bp);
        push_pair(&mut paths, idx_bp, idx_bi);
        push_pair(&mut paths, idx_e, idx_ei);
        push_pair(&mut paths, idx_s, idx_si);
        push_pair(&mut paths, idx_ci, idx_ei);
        push_pair(&mut paths, idx_bi, idx_ei);
        push_pair(&mut paths, idx_bp, idx_ei);
        push_pair(&mut paths, idx_bi, idx_ci);
        push_pair(&mut paths, idx_bp, idx_ci);
        push_pair(&mut paths, idx_bp, idx_si);
        push_pair(&mut paths, idx_si, idx_ci);

        let mut junctions = Vec::new();
        push_pair(&mut junctions, idx_bi, idx_ei);
        push_pair(&mut junctions, idx_bi, idx_ci);
        push_pair(&mut junctions, idx_si, idx_ci);

        if let (Some(dt), Some(gnd)) = (idx_dt, idx_gnd) {
            push_pair(&mut paths, dt, gnd);
            if !self_heating {
                push_pair(&mut junctions, dt, gnd);
            }
        }

        let stores = DynCompactCharge::star_stores(total);

        Some(Self {
            spec: *spec,
            t_amb,
            t_nom,
            sign: spec.polarity.sign(),
            use_zetabet: false,
            self_heating,
            use_gnd,
            total,
            internal_names,
            idx_c,
            idx_b,
            idx_e,
            idx_s,
            idx_ci,
            idx_bp,
            idx_bi,
            idx_ei,
            idx_si,
            idx_dt,
            idx_gnd,
            leads,
            paths,
            junctions,
            stores,
        })
    }

    /// Select the HICUM/L2 compatibility flag `FLCOMP` (default `0.0`).
    ///
    /// Under `ngspice-47` (`FLCOMP < 2.3`), all diodes use `mg = 3.0` and ignore `ZETABET`.
    /// Under HICUM/L2 v2.3+/v2.4 (`FLCOMP >= 2.3`), `ZETABET` scales only `IBEIS` and `IBEPS`
    /// while `IREIS`, `IREPS`, `IBCIS`, `IBCXS`, and `ISCS` remain on `mg = 3.0`.
    /// Returns `None` if `flcomp` is negative or non-finite.
    #[must_use]
    pub fn with_flcomp(mut self, flcomp: f64) -> Option<Self> {
        if !not_negative(flcomp) {
            return None;
        }
        self.use_zetabet = flcomp >= 2.3;
        Some(self)
    }

    /// Evaluate HICUM/L2 core in `Dual<6>` over `[0=ci, 1=bp, 2=bi, 3=ei, 4=si, 5=dt]`.
    fn eval_core(
        &self,
        volts: &[f64],
        load_out: Option<&mut DynCompactLoad>,
        charge_out: Option<&mut DynCompactCharge>,
    ) -> Option<()> {
        let m = self.total;
        if volts.len() != m {
            return None;
        }
        let core_nodes = [
            self.idx_ci,
            self.idx_bp,
            self.idx_bi,
            self.idx_ei,
            self.idx_si,
            self.idx_dt.unwrap_or(0),
        ];

        let s = self.sign;
        let v_ci = Dual6::var(s * volts[self.idx_ci], 0);
        let v_bp = Dual6::var(s * volts[self.idx_bp], 1);
        let v_bi = Dual6::var(s * volts[self.idx_bi], 2);
        let v_ei = Dual6::var(s * volts[self.idx_ei], 3);
        let v_si = Dual6::var(s * volts[self.idx_si], 4);

        let dt = if self.self_heating {
            let raw_dt = Dual6::var(volts[self.idx_dt.unwrap()], 5);
            let min_dt = 50.0 - self.t_amb;
            let max_dt = 1000.0 - self.t_amb;
            if raw_dt.v < min_dt {
                Dual6::constant(min_dt)
            } else if raw_dt.v > max_dt {
                Dual6::constant(max_dt)
            } else {
                raw_dt
            }
        } else {
            Dual6::constant(0.0)
        };

        let t_k = dt + self.t_amb;
        let rt = t_k / self.t_nom;
        let vt = t_k * (K_B / Q_E);
        let vt_nom = self.t_nom * (K_B / Q_E);
        let sp = &self.spec;
        let area = sp.scale;

        let temp_exp = |vgap: f64, zeta: f64| -> Dual6 {
            let arg = (Dual6::constant(1.0) - rt.recip()) * (vgap / vt_nom);
            rt.powf(zeta) * arg.exp_clamped(EXP_MAX)
        };

        let c10_t = temp_exp(sp.vgb, sp.zetact) * (sp.c10 * area * area);
        let qp0_t = Dual6::constant(sp.qp0 * area);
        let rci0_t = rt.powf(sp.zetaci) * (sp.rci0 / area);
        let rbi0_t = rt.powf(sp.zetarbi) * (sp.rbi0 / area);

        // Under ngspice-47 default `FLCOMP = 0` (`FLCOMP < 2.3`), all diodes use `mg = 3.0`
        // (`(T/Tnom)^3 * exp(VGB / Vt_nom * (1 - Tnom/T))`) and ignore `ZETABET`.
        // Under HICUM/L2 v2.3+/v2.4 (`FLCOMP >= 2.3`), `ZETABET` scales ONLY `IBEIS` and `IBEPS`,
        // while `IREIS`, `IREPS`, `IBCIS`, `IBCXS`, and `ISCS` continue to use `mg = 3.0`.
        const MG_DIODE: f64 = 3.0;
        let zeta_be = if self.use_zetabet {
            sp.zetabet
        } else {
            MG_DIODE
        };
        let ibeis_t = temp_exp(sp.vgb, zeta_be) * (sp.ibeis * area);
        let ireis_t = temp_exp(0.5 * sp.vgb, 0.5 * MG_DIODE) * (sp.ireis * area);
        let ibeps_t = temp_exp(sp.vgb, zeta_be) * (sp.ibeps * area);
        let ireps_t = temp_exp(0.5 * sp.vgb, 0.5 * MG_DIODE) * (sp.ireps * area);
        let ibcis_t = temp_exp(sp.vgb, MG_DIODE) * (sp.ibcis * area);
        let ibcxs_t = temp_exp(sp.vgb, MG_DIODE) * (sp.ibcxs * area);
        let itsf_t = temp_exp(sp.vgb, sp.zetact) * (sp.itsf * area);
        let iscs_t = temp_exp(sp.vgb, MG_DIODE) * (sp.iscs * area);

        // Internal junction voltages.
        let vbiei = v_bi - v_ei;
        let vbpei = v_bp - v_ei;
        let vbici = v_bi - v_ci;
        let vbpci = v_bp - v_ci;
        let vcei = v_ci - v_ei;
        let vsici = v_si - v_ci;

        // HICUM/L2 v2.4.0 temperature scaling of junction built-in potentials `V_d(T)` and
        // zero-bias depletion capacitances `C_j0(T) = C_j0 * (V_d / V_d(T))^z`.
        let ln_rt = rt.ln();
        let one_minus_rt = Dual6::constant(1.0) - rt;
        let vd_cj_temp = |vd0: f64, cj0: f64, z: f64| -> (Dual6, Dual6) {
            if cj0 <= 0.0 {
                return (Dual6::constant(vd0), Dual6::constant(0.0));
            }
            let vd_raw = rt * vd0 - vt * ln_rt * 3.0 + one_minus_rt * sp.vgb;
            let vd_t = (vd_raw - 0.05).smooth_pos(0.01) + 0.05;
            let cj_t = (Dual6::constant(vd0) / vd_t).powf(z) * (cj0 * area);
            (vd_t, cj_t)
        };
        let (vdei_t, cjei0_t) = vd_cj_temp(sp.vdei, sp.cjei0, sp.zei);
        let (vdep_t, cjep0_t) = vd_cj_temp(sp.vdep, sp.cjep0, sp.zep);
        let (vdci_t, cjci0_t) = vd_cj_temp(sp.vdci, sp.cjci0, sp.zci);
        let (vdcx_t, cjcx0_t) = vd_cj_temp(sp.vdcx, sp.cjcx0, sp.zcx);
        let (vds_t, cjs0_t) = vd_cj_temp(sp.vds, sp.cjs0, sp.zs);

        // HICUM/L2 v2.4.0 scales the B-E forward depletion cap ratios `AJEI`/`AJEP` proportionally
        // to `V_d(T) / V_d(Tnom)` (keeping `ajc = 2.4` fixed for B-C and C-S junctions).
        let ajei_t = vdei_t * (sp.ajei / sp.vdei);
        let ajep_t = vdep_t * (sp.ajep / sp.vdep);

        // Smooth C^∞ HICUM depletion charges (HICUM/L2 v2.40 QJMODF/QJMOD smoothing).
        let qjei = hicum_depletion(vbiei, cjei0_t, vdei_t, sp.zei, ajei_t, 0.0, vt);
        let qjep = hicum_depletion(vbpei, cjep0_t, vdep_t, sp.zep, ajep_t, 0.0, vt);
        let qjci = hicum_depletion(
            vbici,
            cjci0_t,
            vdci_t,
            sp.zci,
            Dual6::constant(2.4),
            sp.vptci,
            vt,
        );
        let qjcx = hicum_depletion(
            vbpci,
            cjcx0_t,
            vdcx_t,
            sp.zcx,
            Dual6::constant(2.4),
            sp.vptcx,
            vt,
        );
        let qjs = hicum_depletion(
            vsici,
            cjs0_t,
            vds_t,
            sp.zs,
            Dual6::constant(2.4),
            sp.vpts,
            vt,
        );

        // Kirk critical current I_ck(Vcei).
        let x_vce = (vcei - sp.vces) / vt - 1.0;
        let vceff = vt * ((x_vce + (x_vce * x_vce + 1.921_812).sqrt()) * 0.5 + 1.0);
        let mut ick = (vceff / rci0_t)
            / (Dual6::constant(1.0) + (vceff / sp.vlim) * (vceff / sp.vlim)).sqrt();
        if sp.vpt > 0.0 {
            let pt_fac =
                Dual6::constant(1.0) + (vceff + (vceff * vceff + sp.ahc).sqrt()) / (2.0 * sp.vpt);
            ick = ick * pt_fac;
        }

        // Low-current unweighted Q_p and GICCR-weighted Q_pT (HICUM/L2 v2.40 smooth floor:
        // qp_floor = 0.05 * Q_p0, smoothing radius sqrt(1.921812) * qp_floor).
        let qp_floor = sp.qp0 * area * 0.05;
        let qp_eps = 1.921_812_f64.sqrt() * qp_floor;
        let qp_low = (qp0_t + qjei + qjci - qp_floor).smooth_pos(qp_eps) + qp_floor;
        let qpt_low =
            (qp0_t + qjei * sp.hjei + qjci * sp.hjci - qp_floor).smooth_pos(qp_eps) + qp_floor;

        // Forward/reverse exponential drives for coupled GICCR:
        //   i_Tf = rhs_f / Q_pT, i_Tr = rhs_r / Q_pT, Q_r = TR * i_Tr,
        //   Q_pT = Q_pT_low + Q_fT(i_Tf, I_ck) + Q_r.
        let rhs_f = c10_t * (vbiei / (vt * sp.mcf)).exp_clamped(EXP_MAX);
        let rhs_r = c10_t * (vbici / (vt * sp.mcf)).exp_clamped(EXP_MAX);

        // Helper for Kirk normalized injection width w(i_tf, ick) and weighted/unweighted minority charges.
        // Collector high-current storage charge qf_hc = THCS * i_Tf * w^2 is weighted by HFC.
        let ahc = sp.ahc;
        let denom_w = 1.0 + (1.0 + ahc).sqrt();
        let eval_qf_scalar = |itf: f64, ick_v: f64| -> (f64, f64, f64, f64) {
            let qf_low = sp.t0 * itf;
            let dqf_low = sp.t0;
            if sp.thcs > 0.0 {
                let x = (itf - ick_v) / ick_v;
                let r = (x * x + ahc).sqrt();
                let w = (x + r) / denom_w;
                let dw_di = (1.0 + x / r) / (denom_w * ick_v);
                let qf_hc = sp.thcs * itf * w * w;
                let dqf_hc = sp.thcs * (w * w + 2.0 * itf * w * dw_di);
                (
                    qf_low + qf_hc,
                    dqf_low + dqf_hc,
                    sp.hf0 * qf_low + sp.hfc * qf_hc,
                    sp.hf0 * dqf_low + sp.hfc * dqf_hc,
                )
            } else {
                (qf_low, dqf_low, sp.hf0 * qf_low, sp.hf0 * dqf_low)
            }
        };

        // Strictly monotone 1D Newton solve for Q_pT >= Q_pT_low satisfying:
        //   G(Q_pT) = Q_pT - Q_pT_low - Q_fT(rhs_f / Q_pT, I_ck) - TR * rhs_r / Q_pT = 0.
        // Since dG/dQ_pT >= 1 everywhere on (0, +inf), Newton converges globally in all regimes
        // (active, Kirk high-current, heavy saturation with TR > 0, and reverse active).
        let b_lin = sp.hf0 * sp.t0 * rhs_f.v + sp.tr * rhs_r.v;
        let mut qpt_v = 0.5 * (qpt_low.v + (qpt_low.v * qpt_low.v + 4.0 * b_lin).sqrt());
        if sp.thcs > 0.0 && sp.hfc > 0.0 {
            for _ in 0..20 {
                let itf_cur = rhs_f.v / qpt_v;
                let (_, _, qft_v, dqft_di) = eval_qf_scalar(itf_cur, ick.v);
                let g_val = qpt_v - qpt_low.v - qft_v - sp.tr * rhs_r.v / qpt_v;
                let dg_dq = 1.0 + (itf_cur * dqft_di + sp.tr * rhs_r.v / qpt_v) / qpt_v;
                let step = g_val / dg_dq;
                qpt_v = (qpt_v - step).max(qpt_low.v);
                if step.abs() <= 1.0e-14 * qpt_v {
                    break;
                }
            }
        }
        // Exact Implicit Function Theorem lift of Q_pT to Dual<6>.
        let itf_v = rhs_f.v / qpt_v;
        let (_, _, _, dqft_di_final) = eval_qf_scalar(itf_v, ick.v);
        let itf_fixed = rhs_f / qpt_v;
        let qft_fixed = {
            let qf_low = itf_fixed * sp.t0;
            if sp.thcs > 0.0 {
                let x = (itf_fixed - ick) / ick;
                let w = (x + (x * x + ahc).sqrt()) / denom_w;
                let qf_hc = itf_fixed * w * w * sp.thcs;
                qf_low * sp.hf0 + qf_hc * sp.hfc
            } else {
                qf_low * sp.hf0
            }
        };
        let g_dual = Dual6::constant(qpt_v) - qpt_low - qft_fixed - rhs_r * (sp.tr / qpt_v);
        let dg_dq = 1.0 + (itf_v * dqft_di_final + sp.tr * rhs_r.v / qpt_v) / qpt_v;
        let qpt = Dual6 {
            v: qpt_v,
            d: g_dual.d.map(|x| -x / dg_dq),
        };

        // Self-consistent dual i_Tf, i_Tr, Q_f, Q_r, Q_p, I_T.
        let itf = rhs_f / qpt;
        let itr = rhs_r / qpt;
        let qf_low_d = itf * sp.t0;
        let qf_hc_d = if sp.thcs > 0.0 {
            let x = (itf - ick) / ick;
            let w = (x + (x * x + ahc).sqrt()) / denom_w;
            itf * w * w * sp.thcs
        } else {
            Dual6::constant(0.0)
        };
        let qf = qf_low_d + qf_hc_d;
        let qr = itr * sp.tr;
        let qp = qp_low + qf + qr;
        let i_t = itf - itr;

        // Internal & perimeter B-E and B-C diodes.
        let i_bei = ibeis_t * (vbiei / (vt * sp.mbei)).exp_m1_clamped(EXP_MAX)
            + ireis_t * (vbiei / (vt * sp.mrei)).exp_m1_clamped(EXP_MAX);
        let i_bep = ibeps_t * (vbpei / (vt * sp.mbep)).exp_m1_clamped(EXP_MAX)
            + ireps_t * (vbpei / (vt * sp.mrep)).exp_m1_clamped(EXP_MAX);
        let i_bci = ibcis_t * (vbici / (vt * sp.mbci)).exp_m1_clamped(EXP_MAX);
        let i_bcx = ibcxs_t * (vbpci / (vt * sp.mbcx)).exp_m1_clamped(EXP_MAX);

        // Weak avalanche I_avl (flows ci -> bi when FAVL > 0, QAVL > 0, Vbici < VDCI).
        // Both QAVL (C) and CJCI0 (F) scale with area, so QAVL / CJCI0 (V) is area-invariant.
        let i_avl =
            if sp.favl > 0.0 && sp.qavl > 0.0 && sp.cjci0 > 0.0 && vbici.v < sp.vdci - 1.0e-6 {
                let v_avl = Dual6::constant(sp.vdci) - vbici;
                let q_avl_arg = Dual6::constant(-sp.qavl / sp.cjci0) / v_avl;
                let k_avl = v_avl * q_avl_arg.exp_clamped(EXP_MAX) * sp.favl;
                itf * k_avl
            } else {
                Dual6::constant(0.0)
            };

        // Substrate transistor (bp -> si) and collector-substrate diode (si -> ci).
        let i_ts = itsf_t
            * ((vbpci / (vt * sp.msf)).exp_m1_clamped(EXP_MAX)
                - (vsici / (vt * sp.msf)).exp_m1_clamped(EXP_MAX));
        let i_sc = iscs_t * (vsici / (vt * sp.msc)).exp_m1_clamped(EXP_MAX);

        // Internal base resistance R_bi modulated by unweighted hole charge Q_p.
        let i_rbi = if sp.rbi0 > 0.0 {
            let rbi = rbi0_t * (qp0_t / qp);
            (v_bp - v_bi) / rbi
        } else {
            Dual6::constant(0.0)
        };

        if let Some(out) = load_out {
            out.reset(m);
            let mut stamp_branch = |na: usize, nb: usize, cur: Dual6| {
                if na == nb {
                    return;
                }
                let i_signed = s * cur.v;
                out.currents[na] += i_signed;
                out.currents[nb] -= i_signed;
                for (k, &col) in core_nodes.iter().enumerate() {
                    let g = cur.d[k];
                    if g != 0.0 {
                        let jac = if k == 5 { s * g } else { g };
                        out.jacobian[na * m + col] += jac;
                        out.jacobian[nb * m + col] -= jac;
                    }
                }
            };

            stamp_branch(self.idx_ci, self.idx_ei, i_t);
            stamp_branch(self.idx_bi, self.idx_ei, i_bei);
            stamp_branch(self.idx_bp, self.idx_ei, i_bep);
            stamp_branch(self.idx_bi, self.idx_ci, i_bci - i_avl);
            stamp_branch(self.idx_bp, self.idx_ci, i_bcx);
            stamp_branch(self.idx_bp, self.idx_si, i_ts);
            stamp_branch(self.idx_si, self.idx_ci, i_sc);
            stamp_branch(self.idx_bp, self.idx_bi, i_rbi);

            // Extrinsic temperature-modulated resistors + self-heating power when RTH > 0.
            let mut p_ext_val = 0.0;
            let mut p_ext_d = [0.0_f64; 6];
            let mut p_ext_outer = [(0usize, 0.0_f64); 4];
            let mut p_ext_len = 0usize;
            if self.self_heating {
                for (outer, inner, inner_k, r0, exp) in [
                    (self.idx_c, self.idx_ci, 0usize, sp.rcx, sp.zetarcx),
                    (self.idx_b, self.idx_bp, 1usize, sp.rbx, sp.zetarbx),
                    (self.idx_e, self.idx_ei, 3usize, sp.re, sp.zetare),
                    (self.idx_s, self.idx_si, 4usize, sp.rsu, 0.0),
                ] {
                    if r0 > 0.0 && outer != inner {
                        let g_d = rt.powf(-exp) * (area / r0);
                        let dv = volts[outer] - volts[inner];
                        let i_r = g_d.v * dv;
                        let di_ddt = g_d.d[5] * dv;
                        out.currents[outer] += i_r;
                        out.currents[inner] -= i_r;
                        out.jacobian[outer * m + outer] += g_d.v;
                        out.jacobian[outer * m + inner] -= g_d.v;
                        out.jacobian[inner * m + outer] -= g_d.v;
                        out.jacobian[inner * m + inner] += g_d.v;
                        let dt_node = self.idx_dt.unwrap();
                        out.jacobian[outer * m + dt_node] += di_ddt;
                        out.jacobian[inner * m + dt_node] -= di_ddt;

                        p_ext_val += g_d.v * dv * dv;
                        let dp_dout = 2.0 * g_d.v * dv;
                        p_ext_outer[p_ext_len] = (outer, dp_dout);
                        p_ext_len += 1;
                        p_ext_d[inner_k] -= s * dp_dout;
                        p_ext_d[5] += g_d.d[5] * dv * dv;
                    }
                }

                let p_core = if sp.flsh == 1 {
                    i_t * vcei + i_avl * (v_ci - v_bi)
                } else {
                    i_t * vcei
                        + i_bei * vbiei
                        + i_bep * vbpei
                        + i_bci * vbici
                        + i_avl * (v_ci - v_bi)
                        + i_bcx * vbpci
                        + i_ts * (v_bp - v_si)
                        + i_sc * vsici
                        + i_rbi * (v_bp - v_bi)
                };
                let p_ext_total = if sp.flsh == 1 { 0.0 } else { p_ext_val };
                let gth = area / sp.rth;
                let dt_node = self.idx_dt.unwrap();
                let gnd = self.idx_gnd.unwrap();
                let i_th = gth * volts[dt_node] - (p_core.v + p_ext_total);
                out.currents[dt_node] += i_th;
                out.currents[gnd] -= i_th;
                out.jacobian[dt_node * m + dt_node] += gth;
                out.jacobian[gnd * m + dt_node] -= gth;
                for (k, &col) in core_nodes.iter().enumerate() {
                    let dp = p_core.d[k] + if sp.flsh == 1 { 0.0 } else { p_ext_d[k] };
                    if dp != 0.0 {
                        let dpdv = if k == 5 { dp } else { s * dp };
                        out.jacobian[dt_node * m + col] -= dpdv;
                        out.jacobian[gnd * m + col] += dpdv;
                    }
                }
                if sp.flsh != 1 {
                    for &(outer, dp_dout) in &p_ext_outer[..p_ext_len] {
                        out.jacobian[dt_node * m + outer] -= dp_dout;
                        out.jacobian[gnd * m + outer] += dp_dout;
                    }
                }
            }
            if !out.is_finite() {
                return None;
            }
        }

        if let Some(out) = charge_out {
            const MAX_NODES: usize = 16;
            debug_assert!(m <= MAX_NODES);
            let stores = m - 1;
            let mut q_buf = [0.0_f64; MAX_NODES];
            let mut dq_buf = [0.0_f64; MAX_NODES * MAX_NODES];
            let q = &mut q_buf[..stores];
            let dq = &mut dq_buf[..stores * m];
            let mut stamp_q = |na: usize, nb: usize, qd: Dual6| {
                if na == nb {
                    return;
                }
                let q_signed = s * qd.v;
                if na < stores {
                    q[na] += q_signed;
                }
                if nb < stores {
                    q[nb] -= q_signed;
                }
                for (k, &col) in core_nodes.iter().enumerate() {
                    let c = qd.d[k];
                    if c != 0.0 {
                        let cap = if k == 5 { s * c } else { c };
                        if na < stores {
                            dq[na * m + col] += cap;
                        }
                        if nb < stores {
                            dq[nb * m + col] -= cap;
                        }
                    }
                }
            };

            stamp_q(self.idx_bi, self.idx_ei, qjei + qf);
            if sp.alit > 0.0 {
                stamp_q(self.idx_ci, self.idx_ei, qf * (-sp.alit));
            }
            stamp_q(self.idx_bp, self.idx_ei, qjep);
            stamp_q(self.idx_bi, self.idx_ci, qjci + qr);
            stamp_q(self.idx_bp, self.idx_ci, qjcx);
            stamp_q(self.idx_si, self.idx_ci, qjs);

            // Parasitic overlap capacitances CBEPAR (b-e) and CBCPAR (b-c).
            for (na, nb, c0) in [
                (self.idx_b, self.idx_e, sp.cbepar * area),
                (self.idx_b, self.idx_c, sp.cbcpar * area),
            ] {
                if c0 > 0.0 && na != nb {
                    let q_ov = c0 * (volts[na] - volts[nb]);
                    if na < stores {
                        q[na] += q_ov;
                        dq[na * m + na] += c0;
                        dq[na * m + nb] -= c0;
                    }
                    if nb < stores {
                        q[nb] -= q_ov;
                        dq[nb * m + na] -= c0;
                        dq[nb * m + nb] += c0;
                    }
                }
            }

            if self.self_heating && sp.cth > 0.0 {
                let cth = sp.cth * area;
                let dt_node = self.idx_dt.unwrap();
                let gnd = self.idx_gnd.unwrap();
                let q_th = cth * (volts[dt_node] - volts[gnd]);
                if dt_node < stores {
                    q[dt_node] += q_th;
                    dq[dt_node * m + dt_node] += cth;
                    dq[dt_node * m + gnd] -= cth;
                }
            }

            out.fill_from_terminal_charges(m, volts, q, dq);
            if !out.is_finite() {
                return None;
            }
        }
        Some(())
    }
}

impl CompactModelPlugin for HicumL2 {
    fn model_name(&self) -> &'static str {
        "hicum_l2"
    }

    fn num_terminals(&self) -> usize {
        self.spec.external_terminals
    }

    fn internal_nodes(&self) -> &[&'static str] {
        &self.internal_names
    }

    fn uses_ground_reference(&self) -> bool {
        self.use_gnd
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        self.leads.clone()
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(self.total);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        self.eval_core(volts, Some(out), None)
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        self.eval_core(volts, None, Some(out))
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        out.copy_from_slice(new);
        if new.len() != self.total || old.len() != self.total {
            return;
        }
        let s = self.sign;
        let vt = K_B * self.t_amb / Q_E;
        let is_est = (self.spec.c10 / self.spec.qp0) * self.spec.scale;
        let vcrit = vt * (vt / (std::f64::consts::SQRT_2 * is_est.max(1e-30))).ln();
        let vbe_new = s * (new[self.idx_bi] - new[self.idx_ei]);
        let vbe_old = s * (old[self.idx_bi] - old[self.idx_ei]);
        let vbe_lim = hicum_pnjlim(vbe_new, vbe_old, vt * self.spec.mcf, vcrit);
        if (vbe_lim - vbe_new).abs() > 0.0 {
            out[self.idx_bi] = out[self.idx_ei] + s * vbe_lim;
        }
        let vbc_new = s * (out[self.idx_bi] - out[self.idx_ci]);
        let vbc_old = s * (old[self.idx_bi] - old[self.idx_ci]);
        let vbc_lim = hicum_pnjlim(vbc_new, vbc_old, vt * self.spec.mcf, vcrit);
        if (vbc_lim - vbc_new).abs() > 0.0 {
            out[self.idx_ci] = out[self.idx_bi] - s * vbc_lim;
        }
        if let Some(dt) = self.idx_dt
            && self.self_heating
        {
            let d = out[dt] - old[dt];
            if d.abs() > 25.0 {
                out[dt] = old[dt] + d.signum() * 25.0;
            }
        }
        // Preserve the non-ground-referenced invariant `out[total - 1] == 0.0` even when
        // `idx_bi` or `idx_ci` is the final internal node.
        if !self.use_gnd {
            let v_ref = out[self.total - 1];
            if v_ref != 0.0 {
                for v in out.iter_mut() {
                    *v -= v_ref;
                }
            }
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let mut load = DynCompactLoad::zeros(self.total);
        if self.eval_core(volts, Some(&mut load), None).is_none() {
            return Vec::new();
        }
        let t = temperature.into_base().max(0.0);
        let four_kt = 4.0 * K_B * t;
        let two_q = 2.0 * Q_E;
        let ic = load.currents[self.idx_c].abs();
        let ib = load.currents[self.idx_b].abs();
        let mut out = vec![
            PluginNoiseSource::white("ic_shot", [self.idx_ci, self.idx_ei], two_q * ic, 0.0),
            PluginNoiseSource {
                label: "ib_shot",
                terminals: [self.idx_bi, self.idx_ei],
                white_psd_a2_per_hz: two_q * ib,
                flicker_current_a: ib,
                flicker_psd_1hz: if self.spec.kf > 0.0 && ib > 0.0 {
                    self.spec.kf * ib.powf(self.spec.af)
                } else {
                    0.0
                },
                flicker_exp: 1.0,
            },
        ];
        let area = self.spec.scale;
        if self.spec.rbi0 > 0.0 && self.idx_bp != self.idx_bi {
            out.push(PluginNoiseSource::white(
                "rbi_th",
                [self.idx_bp, self.idx_bi],
                four_kt * area / self.spec.rbi0,
                0.0,
            ));
        }
        if self.self_heating {
            for (label, a, b, r0) in [
                ("rcx_th", self.idx_c, self.idx_ci, self.spec.rcx),
                ("rbx_th", self.idx_b, self.idx_bp, self.spec.rbx),
                ("re_th", self.idx_e, self.idx_ei, self.spec.re),
                ("rsu_th", self.idx_s, self.idx_si, self.spec.rsu),
            ] {
                if r0 > 0.0 && a != b {
                    out.push(PluginNoiseSource::white(
                        label,
                        [a, b],
                        four_kt * area / r0,
                        0.0,
                    ));
                }
            }
        }
        out
    }
}

/// Smooth `C^∞` HICUM/L2 depletion charge with high-forward ratio cap `a_j` and optional
/// collector/substrate punch-through clamp `v_pt`.
///
/// Applies the lower punch-through clamp BEFORE the forward upper clamp (with `v_f <= (1 - 1e-6) * v_d`
/// smoothly enforced) so `1 - v_j / v_d > 1e-6` holds for all real `v`, guaranteeing finiteness and
/// `C^∞` derivatives across all biases and temperatures.
fn hicum_depletion(
    v: Dual6,
    cj0: Dual6,
    vd: Dual6,
    z: f64,
    aj: Dual6,
    vpt: f64,
    vt: Dual6,
) -> Dual6 {
    if cj0.v <= 0.0 {
        return Dual6::constant(0.0);
    }
    if z == 0.0 {
        return v * cj0;
    }
    let inv_aj_pow = (aj.ln() * (-1.0 / z)).exp_clamped(20.0);
    let vf_margin = Dual6::constant(1.0e-6) + (inv_aj_pow - 1.0e-6).smooth_pos(1.0e-7);
    let vf = vd * (Dual6::constant(1.0) - vf_margin);

    // 1. Optional punch-through lower clamp FIRST: v_lo >= -vpt.
    let (v_lo, q_pt) = if vpt > 0.0 && vpt < 1.0e5 {
        let vp = -vpt;
        let eps_pt = 0.05 * vpt.min(5.0);
        let v_clamped = Dual6::constant(vp) + (v - vp).smooth_pos(eps_pt);
        let c_pt = cj0 * (Dual6::constant(1.0) + Dual6::constant(vpt) / vd).powf(-z);
        (v_clamped, (v - v_clamped) * c_pt)
    } else {
        (v, Dual6::constant(0.0))
    };

    // 2. Smooth forward upper clamp SECOND (HICUM/L2 QJMODF): v_j < vf <= (1 - 1e-6) * vd ALWAYS.
    let dx = (vf - v_lo) / vt;
    let vj = vf - vt * dx.smooth_pos(1.921_812_f64.sqrt());
    let one_z = 1.0 - z;
    let s = Dual6::constant(1.0) - vj / vd;
    let q_dep = if one_z.abs() > 1e-9 {
        (Dual6::constant(1.0) - s.powf(one_z)) * (cj0 * vd * (1.0 / one_z))
    } else {
        -s.ln() * (cj0 * vd)
    };
    let q_fwd = (v_lo - vj) * (cj0 * aj);

    q_dep + q_fwd + q_pt
}

/// SPICE `DEVpnjlim` p-n junction Newton step limiter.
fn hicum_pnjlim(vnew: f64, vold: f64, vt: f64, vcrit: f64) -> f64 {
    if vnew > vcrit && (vnew - vold).abs() > 2.0 * vt {
        if vold > 0.0 {
            let arg = 1.0 + (vnew - vold) / vt;
            if arg > 0.0 {
                vold + vt * arg.ln()
            } else {
                vcrit
            }
        } else {
            vt * (vnew / vt).ln()
        }
    } else if vnew < 0.0 && (vnew - vold).abs() > 5.0 {
        vold + (vnew - vold).signum() * 5.0
    } else {
        vnew
    }
}
