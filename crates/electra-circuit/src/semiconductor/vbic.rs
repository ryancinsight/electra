//! Pure-Rust VBIC (Vertical Bipolar Inter-Company) compact BJT model (`LEVEL=4`, `#273`).
//!
//! Implements the VBIC 1.1.5/1.2 equations with zero `unsafe` code and zero external dependencies:
//! - Collapsible internal nodes `cx, ci, bx, bi, ei, si, bp` (keeping temperature-modulated
//!   `RCX`/`RBX`/`RE`/`RS` internal whenever self-heating `RTH > 0` is active, and opening
//!   constant isothermal leads when `RTH == 0`).
//! - 3-terminal `[C, B, E]` (implicit substrate grounded), 4-terminal `[C, B, E, S]`, and
//!   5-terminal electro-thermal `[C, B, E, S, T]` configurations (with `GMIN` shunting on `[T, 0]`
//!   when `RTH == 0`).
//! - Smooth positive floor (`1e-4`) on Early factor `q_1`, general high-level injection exponent
//!   `NKF` with both VBIC (`QBM=0`) and SGP (`QBM=1`) base-charge formulations.
//! - Both `AJ <= 0` (default `-0.5`, SPICE piecewise `FC`) and `AJ > 0` (McAndrew `C^∞`)
//!   depletion-charge branches.
//! - Kull epilayer quasi-saturation (`RCI`, `GAMM`, `VO`, `HRCF`, `QCO`), weak avalanche
//!   (`AVC1`, `AVC2`), parasitic substrate PNP (`ISP`, `WSP`, `NFP`, `IKP`, `RBP`, `IBCIP`,
//!   `IBCNP`), transit/depletion/overlap charges, and electro-thermal self-heating (`RTH`, `CTH`).
//! - Exact machine-precision analytical resistive, reactive, and electro-thermal Jacobians via
//!   [`Dual<8>`] and charge-conserving [`DynCompactCharge::from_terminal_charges`].

use super::compact::{CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource};
use super::dual::Dual;
use super::{Polarity, ThermodynamicTemperature, not_negative, positive};
use crate::ElectricalImpedance;

type Dual8 = Dual<8>;

const K_B: f64 = 1.380_649e-23;
const Q_E: f64 = 1.602_176_634e-19;
const EXP_MAX: f64 = 40.0;

/// Parameters of a VBIC 1.1.5/1.2 bipolar transistor (`LEVEL=4`) at reference temperature `TNOM`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VbicSpec {
    /// NPN (`Polarity::N`) or PNP (`Polarity::P`).
    pub polarity: Polarity,
    /// Number of external caller terminals (`3`, `4`, or `5` for `[C, B, E, [S, [T]]]`).
    pub external_terminals: usize,
    /// Device area/parallel scale factor (`AREA * M > 0`).
    pub scale: f64,
    /// Reference temperature `TNOM` (`K`, default `300.15`).
    pub tnom: ThermodynamicTemperature,
    /// Forward/reverse transport saturation current `IS` (`A`, default `1e-16`).
    pub is: f64,
    /// Forward emission coefficient `NF` (default `1.0`).
    pub nf: f64,
    /// Reverse emission coefficient `NR` (default `1.0`).
    pub nr: f64,
    /// Forward Early voltage `VEF` (`V`, `0.0` = disabled).
    pub vef: f64,
    /// Reverse Early voltage `VER` (`V`, `0.0` = disabled).
    pub ver: f64,
    /// Forward knee current `IKF` (`A`, `0.0` = disabled).
    pub ikf: f64,
    /// Reverse knee current `IKR` (`A`, `0.0` = disabled).
    pub ikr: f64,
    /// High-level injection roll-off exponent `NKF` (default `0.5`).
    pub nkf: f64,
    /// Base charge formulation selector `QBM` (`0` = VBIC, `1` = SGP, default `0`).
    pub qbm: u8,
    /// Ideal B-E saturation current `IBEI` (`A`, default `1e-18`).
    pub ibei: f64,
    /// Ideal B-E emission coefficient `NEI` (default `1.0`).
    pub nei: f64,
    /// Non-ideal B-E saturation current `IBEN` (`A`, default `0.0`).
    pub iben: f64,
    /// Non-ideal B-E emission coefficient `NEN` (default `2.0`).
    pub nen: f64,
    /// Portion of B-E current/charge tied to intrinsic base `WBE` (`[0, 1]`, default `1.0`).
    pub wbe: f64,
    /// Ideal B-C saturation current `IBCI` (`A`, default `1e-16`).
    pub ibci: f64,
    /// Ideal B-C emission coefficient `NCI` (default `1.0`).
    pub nci: f64,
    /// Non-ideal B-C saturation current `IBCN` (`A`, default `0.0`).
    pub ibcn: f64,
    /// Non-ideal B-C emission coefficient `NCN` (default `2.0`).
    pub ncn: f64,
    /// Weak avalanche prefactor `AVC1` (`V^-1`, default `0.0`).
    pub avc1: f64,
    /// Weak avalanche exponent factor `AVC2` (`V^(MC-1)`, default `0.0`).
    pub avc2: f64,
    /// Parasitic PNP saturation current `ISP` (`A`, default `0.0`).
    pub isp: f64,
    /// Parasitic PNP forward partition `WSP` (`[0, 1]`, default `1.0`).
    pub wsp: f64,
    /// Parasitic PNP emission coefficient `NFP` (default `1.0`).
    pub nfp: f64,
    /// Parasitic PNP knee current `IKP` (`A`, `0.0` = disabled).
    pub ikp: f64,
    /// Ideal substrate-collector saturation current `IBCIP` (`A`, default `0.0`).
    pub ibcip: f64,
    /// Ideal substrate-collector emission coefficient `NCIP` (default `1.0`).
    pub ncip: f64,
    /// Non-ideal substrate-collector saturation current `IBCNP` (`A`, default `0.0`).
    pub ibcnp: f64,
    /// Non-ideal substrate-collector emission coefficient `NCNP` (default `2.0`).
    pub ncnp: f64,
    /// Extrinsic collector resistance `RCX` (`Ω`, default `0.0`).
    pub rcx: f64,
    /// Intrinsic epilayer collector resistance `RCI` (`Ω`, default `0.0`).
    pub rci: f64,
    /// Epilayer doping parameter `GAMM` (default `0.0`).
    pub gamm: f64,
    /// Epilayer velocity saturation voltage `VO` (`V`, `0.0` = ohmic).
    pub vo: f64,
    /// High-current epilayer resistance factor `HRCF` (default `0.0`).
    pub hrcf: f64,
    /// Epilayer charge parameter `QCO` (`C`, default `0.0`).
    pub qco: f64,
    /// Extrinsic base resistance `RBX` (`Ω`, default `0.0`).
    pub rbx: f64,
    /// Intrinsic base resistance `RBI` (`Ω`, default `0.0`).
    pub rbi: f64,
    /// Emitter resistance `RE` (`Ω`, default `0.0`).
    pub re: f64,
    /// Substrate resistance `RS` (`Ω`, default `0.0`).
    pub rs: f64,
    /// Parasitic base resistance `RBP` (`Ω`, default `0.0`).
    pub rbp: f64,
    /// Zero-bias B-E depletion capacitance `CJE` (`F`, default `0.0`).
    pub cje: f64,
    /// B-E built-in potential `PE` (`V`, default `0.75`).
    pub pe: f64,
    /// B-E grading exponent `ME` (default `0.33`).
    pub me: f64,
    /// B-E smoothing parameter `AJE` (`<= 0` SPICE piecewise, `> 0` McAndrew `C^∞`, default `-0.5`).
    pub aje: f64,
    /// Zero-bias B-C depletion capacitance `CJC` (`F`, default `0.0`).
    pub cjc: f64,
    /// Extrinsic B-C depletion capacitance `CJEP` (`F`, default `0.0`).
    pub cjep: f64,
    /// B-C built-in potential `PC` (`V`, default `0.75`).
    pub pc: f64,
    /// B-C grading exponent `MC` (default `0.33`).
    pub mc: f64,
    /// B-C smoothing parameter `AJC` (`<= 0` SPICE piecewise, `> 0` McAndrew `C^∞`, default `-0.5`).
    pub ajc: f64,
    /// Zero-bias substrate-collector depletion capacitance `CJCP` (`F`, default `0.0`).
    pub cjcp: f64,
    /// Substrate-collector built-in potential `PS` (`V`, default `0.75`).
    pub ps: f64,
    /// Substrate-collector grading exponent `MS` (default `0.33`).
    pub ms: f64,
    /// Substrate-collector smoothing parameter `AJS` (default `-0.5`).
    pub ajs: f64,
    /// Forward depletion transition factor `FC` (default `0.9`).
    pub fc: f64,
    /// Extrinsic B-E overlap capacitance `CBEO` (`F`, default `0.0`).
    pub cbeo: f64,
    /// Extrinsic B-C overlap capacitance `CBCO` (`F`, default `0.0`).
    pub cbco: f64,
    /// Ideal forward transit time `TF` (`s`, default `0.0`).
    pub tf: f64,
    /// Forward transit time Early modulation `QTF` (default `0.0`).
    pub qtf: f64,
    /// High-current transit time factor `XTF` (default `0.0`).
    pub xtf: f64,
    /// Transit time B-C bias voltage `VTF` (`V`, `0.0` = disabled).
    pub vtf: f64,
    /// Transit time high-current knee `ITF` (`A`, `0.0` = disabled).
    pub itf: f64,
    /// Reverse transit time `TR` (`s`, default `0.0`).
    pub tr: f64,
    /// Thermal resistance `RTH` (`K/W`, `0.0` = isothermal).
    pub rth: f64,
    /// Thermal capacitance `CTH` (`J/K`, default `0.0`).
    pub cth: f64,
    /// Self-heating enable switch `SELFT` (`true` by default when `RTH > 0`).
    pub selft: bool,
    /// Transport saturation current temperature exponent `XIS` (default `3.0`).
    pub xis: f64,
    /// Intrinsic/extrinsic resistance temperature exponents (`XRC`, `XRB`, `XRE`, `XRS`, `XVO`).
    pub xrc: f64,
    /// Base resistance temperature exponent `XRB` (default `0.0`).
    pub xrb: f64,
    /// Emitter resistance temperature exponent `XRE` (default `0.0`).
    pub xre: f64,
    /// Substrate resistance temperature exponent `XRS` (default `0.0`).
    pub xrs: f64,
    /// Velocity saturation temperature exponent `XVO` (default `0.0`).
    pub xvo: f64,
    /// Activation energies (`EA`, `EAIE`, `EAIC`, `EAIS`, `EANE`, `EANC`, `EANS`, `eV`).
    pub ea: f64,
    /// Ideal B-E activation energy `EAIE` (`eV`, default `1.12`).
    pub eaie: f64,
    /// Ideal B-C activation energy `EAIC` (`eV`, default `1.12`).
    pub eaic: f64,
    /// Ideal substrate activation energy `EAIS` (`eV`, default `1.12`).
    pub eais: f64,
    /// Non-ideal B-E activation energy `EANE` (`eV`, default `1.12`).
    pub eane: f64,
    /// Non-ideal B-C activation energy `EANC` (`eV`, default `1.12`).
    pub eanc: f64,
    /// Non-ideal substrate activation energy `EANS` (`eV`, default `1.12`).
    pub eans: f64,
    /// Flicker noise coefficient `KF` (default `0.0`).
    pub kf: f64,
    /// Flicker noise current exponent `AF` (default `1.0`).
    pub af: f64,
}

impl VbicSpec {
    /// Default VBIC 1.1.5/1.2 parameters for the given polarity and terminal count (`3..=5`).
    #[must_use]
    pub fn default_for(polarity: Polarity, external_terminals: usize) -> Self {
        Self {
            polarity,
            external_terminals,
            scale: 1.0,
            tnom: ThermodynamicTemperature::from_base(300.15),
            is: 1.0e-16,
            nf: 1.0,
            nr: 1.0,
            vef: 0.0,
            ver: 0.0,
            ikf: 0.0,
            ikr: 0.0,
            nkf: 0.5,
            qbm: 0,
            ibei: 1.0e-18,
            nei: 1.0,
            iben: 0.0,
            nen: 2.0,
            wbe: 1.0,
            ibci: 1.0e-16,
            nci: 1.0,
            ibcn: 0.0,
            ncn: 2.0,
            avc1: 0.0,
            avc2: 0.0,
            isp: 0.0,
            wsp: 1.0,
            nfp: 1.0,
            ikp: 0.0,
            ibcip: 0.0,
            ncip: 1.0,
            ibcnp: 0.0,
            ncnp: 2.0,
            rcx: 0.0,
            rci: 0.0,
            gamm: 0.0,
            vo: 0.0,
            hrcf: 0.0,
            qco: 0.0,
            rbx: 0.0,
            rbi: 0.0,
            re: 0.0,
            rs: 0.0,
            rbp: 0.0,
            cje: 0.0,
            pe: 0.75,
            me: 0.33,
            aje: -0.5,
            cjc: 0.0,
            cjep: 0.0,
            pc: 0.75,
            mc: 0.33,
            ajc: -0.5,
            cjcp: 0.0,
            ps: 0.75,
            ms: 0.33,
            ajs: -0.5,
            fc: 0.9,
            cbeo: 0.0,
            cbco: 0.0,
            tf: 0.0,
            qtf: 0.0,
            xtf: 0.0,
            vtf: 0.0,
            itf: 0.0,
            tr: 0.0,
            rth: 0.0,
            cth: 0.0,
            selft: true,
            xis: 3.0,
            xrc: 0.0,
            xrb: 0.0,
            xre: 0.0,
            xrs: 0.0,
            xvo: 0.0,
            ea: 1.12,
            eaie: 1.12,
            eaic: 1.12,
            eais: 1.12,
            eane: 1.12,
            eanc: 1.12,
            eans: 1.12,
            kf: 0.0,
            af: 1.0,
        }
    }
}

impl Default for VbicSpec {
    fn default() -> Self {
        Self::default_for(Polarity::N, 4)
    }
}

/// Prepared pure-Rust VBIC bipolar transistor implementing [`CompactModelPlugin`].
#[derive(Clone, Debug)]
pub struct Vbic {
    spec: VbicSpec,
    t_amb: f64,
    t_nom: f64,
    sign: f64,
    self_heating: bool,
    use_gnd: bool,
    total: usize,
    internal_names: Vec<&'static str>,
    // Model node indices for each role
    idx_c: usize,
    idx_b: usize,
    idx_e: usize,
    idx_s: usize,
    idx_cx: usize,
    idx_ci: usize,
    idx_bx: usize,
    idx_bi: usize,
    idx_ei: usize,
    idx_si: usize,
    idx_bp: usize,
    idx_dt: Option<usize>,
    idx_gnd: Option<usize>,
    // Isothermal lead resistances (only populated when !self_heating)
    leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    paths: Vec<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    stores: Vec<[usize; 2]>,
}

impl Vbic {
    /// Construct a VBIC instance at ambient `temperature`. Returns `None` if any parameter is
    /// invalid or out of physical range.
    #[must_use]
    pub fn new(spec: &VbicSpec, temperature: ThermodynamicTemperature) -> Option<Self> {
        let t_amb = temperature.into_base();
        let t_nom = spec.tnom.into_base();
        if !((3..=5).contains(&spec.external_terminals)
            && positive(t_amb)
            && positive(t_nom)
            && positive(spec.scale)
            && positive(spec.is)
            && positive(spec.nf)
            && positive(spec.nr)
            && positive(spec.nkf)
            && positive(spec.nei)
            && positive(spec.nen)
            && positive(spec.nci)
            && positive(spec.ncn)
            && positive(spec.nfp)
            && positive(spec.ncip)
            && positive(spec.ncnp)
            && spec.qbm <= 1
            && positive(spec.pe)
            && positive(spec.pc)
            && positive(spec.ps)
            && not_negative(spec.me)
            && spec.me < 0.99
            && not_negative(spec.mc)
            && spec.mc < 0.99
            && not_negative(spec.ms)
            && spec.ms < 0.99
            && spec.fc > 0.0
            && spec.fc < 0.99
            && (0.0..=1.0).contains(&spec.wbe)
            && (0.0..=1.0).contains(&spec.wsp)
            && not_negative(spec.vef)
            && not_negative(spec.ver)
            && not_negative(spec.ikf)
            && not_negative(spec.ikr)
            && not_negative(spec.ikp)
            && not_negative(spec.ibei)
            && not_negative(spec.iben)
            && not_negative(spec.ibci)
            && not_negative(spec.ibcn)
            && not_negative(spec.isp)
            && not_negative(spec.ibcip)
            && not_negative(spec.ibcnp)
            && not_negative(spec.avc1)
            && spec.avc2.is_finite()
            && not_negative(spec.rcx)
            && not_negative(spec.rci)
            && not_negative(spec.gamm)
            && not_negative(spec.vo)
            && not_negative(spec.hrcf)
            && not_negative(spec.qco)
            && not_negative(spec.rbx)
            && not_negative(spec.rbi)
            && not_negative(spec.re)
            && not_negative(spec.rs)
            && not_negative(spec.rbp)
            && not_negative(spec.cje)
            && not_negative(spec.cjc)
            && not_negative(spec.cjep)
            && not_negative(spec.cjcp)
            && not_negative(spec.cbeo)
            && not_negative(spec.cbco)
            && not_negative(spec.tf)
            && not_negative(spec.tr)
            && not_negative(spec.rth)
            && not_negative(spec.cth)
            && not_negative(spec.kf)
            && not_negative(spec.af)
            && spec.aje.is_finite()
            && spec.ajc.is_finite()
            && spec.ajs.is_finite()
            && spec.qtf.is_finite()
            && spec.xtf.is_finite()
            && spec.vtf.is_finite()
            && spec.itf.is_finite()
            && spec.xis.is_finite()
            && spec.xrc.is_finite()
            && spec.xrb.is_finite()
            && spec.xre.is_finite()
            && spec.xrs.is_finite()
            && spec.xvo.is_finite()
            && spec.ea.is_finite()
            && spec.eaie.is_finite()
            && spec.eaic.is_finite()
            && spec.eais.is_finite()
            && spec.eane.is_finite()
            && spec.eanc.is_finite()
            && spec.eans.is_finite())
        {
            return None;
        }

        let self_heating = spec.selft && spec.rth > 0.0;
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

        // Allocate isothermal leads vs internal temperature-dependent resistors.
        let r_ratio = |exp: f64| (t_amb / t_nom).powf(exp);
        let mut leads = Vec::new();
        let idx_cx = if spec.rcx > 0.0 {
            if self_heating {
                alloc_internal("cx")
            } else {
                leads.push((
                    idx_c,
                    "rcx",
                    ElectricalImpedance::from_base(spec.rcx * r_ratio(spec.xrc) / spec.scale),
                ));
                idx_c
            }
        } else {
            idx_c
        };
        let idx_ci = if spec.rci > 0.0 {
            alloc_internal("ci")
        } else {
            idx_cx
        };
        let idx_bx = if spec.rbx > 0.0 {
            if self_heating {
                alloc_internal("bx")
            } else {
                leads.push((
                    idx_b,
                    "rbx",
                    ElectricalImpedance::from_base(spec.rbx * r_ratio(spec.xrb) / spec.scale),
                ));
                idx_b
            }
        } else {
            idx_b
        };
        let idx_bi = if spec.rbi > 0.0 {
            alloc_internal("bi")
        } else {
            idx_bx
        };
        let idx_ei = if spec.re > 0.0 {
            if self_heating {
                alloc_internal("ei")
            } else {
                leads.push((
                    idx_e,
                    "re",
                    ElectricalImpedance::from_base(spec.re * r_ratio(spec.xre) / spec.scale),
                ));
                idx_e
            }
        } else {
            idx_e
        };
        let idx_bp = if spec.rbp > 0.0 {
            alloc_internal("bp")
        } else {
            idx_bx
        };
        let idx_dt_internal = if self_heating && !has_ext_t {
            Some(alloc_internal("dt"))
        } else {
            None
        };

        // Ground reference is always the final node when `use_gnd == true`.
        let idx_si_temp = if has_ext_s && spec.rs > 0.0 && self_heating {
            Some(alloc_internal("si"))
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
        let idx_si = if has_ext_s && spec.rs > 0.0 {
            if let Some(si) = idx_si_temp {
                si
            } else {
                leads.push((
                    idx_s,
                    "rs",
                    ElectricalImpedance::from_base(spec.rs * r_ratio(spec.xrs) / spec.scale),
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

        // Build DC conduction paths and blocking junction pairs.
        let mut paths = Vec::new();
        let push_pair = |vec: &mut Vec<[usize; 2]>, a: usize, b: usize| {
            if a != b && !vec.contains(&[a, b]) && !vec.contains(&[b, a]) {
                vec.push([a, b]);
            }
        };
        push_pair(&mut paths, idx_c, idx_cx);
        push_pair(&mut paths, idx_cx, idx_ci);
        push_pair(&mut paths, idx_b, idx_bx);
        push_pair(&mut paths, idx_bx, idx_bi);
        push_pair(&mut paths, idx_bx, idx_bp);
        push_pair(&mut paths, idx_e, idx_ei);
        push_pair(&mut paths, idx_s, idx_si);
        push_pair(&mut paths, idx_ci, idx_ei);
        push_pair(&mut paths, idx_bi, idx_ei);
        push_pair(&mut paths, idx_bi, idx_ci);
        push_pair(&mut paths, idx_bx, idx_ei);
        push_pair(&mut paths, idx_bp, idx_cx);
        push_pair(&mut paths, idx_si, idx_cx);
        push_pair(&mut paths, idx_bp, idx_si);

        let mut junctions = Vec::new();
        push_pair(&mut junctions, idx_bi, idx_ei);
        push_pair(&mut junctions, idx_bi, idx_ci);
        push_pair(&mut junctions, idx_si, idx_cx);

        if let (Some(dt), Some(gnd)) = (idx_dt, idx_gnd) {
            push_pair(&mut paths, dt, gnd);
            if !self_heating {
                // 5-terminal electro-thermal device with RTH == 0: GMIN shunts floating dt cleanly.
                push_pair(&mut junctions, dt, gnd);
            }
        }

        let stores = DynCompactCharge::star_stores(total);

        Some(Self {
            spec: *spec,
            t_amb,
            t_nom,
            sign: spec.polarity.sign(),
            self_heating,
            use_gnd,
            total,
            internal_names,
            idx_c,
            idx_b,
            idx_e,
            idx_s,
            idx_cx,
            idx_ci,
            idx_bx,
            idx_bi,
            idx_ei,
            idx_si,
            idx_bp,
            idx_dt,
            idx_gnd,
            leads,
            paths,
            junctions,
            stores,
        })
    }

    /// Evaluate temperature-scaled VBIC core in `Dual<8>` over
    /// `[0=cx, 1=ci, 2=bx, 3=bi, 4=ei, 5=si, 6=bp, 7=dt]`.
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
            self.idx_cx,
            self.idx_ci,
            self.idx_bx,
            self.idx_bi,
            self.idx_ei,
            self.idx_si,
            self.idx_bp,
            self.idx_dt.unwrap_or(0),
        ];

        let s = self.sign;
        let v_cx = Dual8::var(s * volts[self.idx_cx], 0);
        let v_ci = Dual8::var(s * volts[self.idx_ci], 1);
        let v_bx = Dual8::var(s * volts[self.idx_bx], 2);
        let v_bi = Dual8::var(s * volts[self.idx_bi], 3);
        let v_ei = Dual8::var(s * volts[self.idx_ei], 4);
        let v_si = Dual8::var(s * volts[self.idx_si], 5);
        let v_bp = Dual8::var(s * volts[self.idx_bp], 6);

        let dt = if self.self_heating {
            let raw_dt = Dual8::var(volts[self.idx_dt.unwrap()], 7);
            // Smooth temperature rise safety clamp keeping T > 50 K and < 1000 K.
            let min_dt = 50.0 - self.t_amb;
            let max_dt = 1000.0 - self.t_amb;
            if raw_dt.v < min_dt {
                Dual8::constant(min_dt)
            } else if raw_dt.v > max_dt {
                Dual8::constant(max_dt)
            } else {
                raw_dt
            }
        } else {
            Dual8::constant(0.0)
        };

        let t_k = dt + self.t_amb;
        let rt = t_k / self.t_nom;
        let vtv = t_k * (K_B / Q_E);
        let vtv_nom = self.t_nom * (K_B / Q_E);
        let sp = &self.spec;
        let area = sp.scale;

        let scale_isat = |i0: f64, ea: f64, n: f64| -> Dual8 {
            if i0 <= 0.0 {
                return Dual8::constant(0.0);
            }
            let arg = (Dual8::constant(1.0) - rt.recip()) * (ea / (n * vtv_nom));
            rt.powf(sp.xis / n) * arg.exp_clamped(EXP_MAX) * (i0 * area)
        };
        let is_t = scale_isat(sp.is, sp.ea, sp.nf);
        let ibei_t = scale_isat(sp.ibei, sp.eaie, sp.nei);
        let iben_t = scale_isat(sp.iben, sp.eane, sp.nen);
        let ibci_t = scale_isat(sp.ibci, sp.eaic, sp.nci);
        let ibcn_t = scale_isat(sp.ibcn, sp.eanc, sp.ncn);
        let isp_t = scale_isat(sp.isp, sp.eais, sp.nfp);
        let ibcip_t = scale_isat(sp.ibcip, sp.eais, sp.ncip);
        let ibcnp_t = scale_isat(sp.ibcnp, sp.eans, sp.ncnp);

        let rci_t = if sp.rci > 0.0 {
            rt.powf(sp.xrc) * (sp.rci / area)
        } else {
            Dual8::constant(0.0)
        };
        let rbi_t = if sp.rbi > 0.0 {
            rt.powf(sp.xrb) * (sp.rbi / area)
        } else {
            Dual8::constant(0.0)
        };
        let rbp_t = if sp.rbp > 0.0 {
            rt.powf(sp.xrb) * (sp.rbp / area)
        } else {
            Dual8::constant(0.0)
        };
        let vo_t = if sp.vo > 0.0 {
            rt.powf(sp.xvo) * sp.vo
        } else {
            Dual8::constant(0.0)
        };
        let gamm_t = if sp.gamm > 0.0 {
            let arg = (Dual8::constant(1.0) - rt.recip()) * (sp.ea / vtv_nom);
            rt.powf(sp.xis) * arg.exp_clamped(EXP_MAX) * sp.gamm
        } else {
            Dual8::constant(0.0)
        };

        // Branch voltages (signed for NPN/PNP polarity).
        let vbei = v_bi - v_ei;
        let vbex = v_bx - v_ei;
        let vbci = v_bi - v_ci;
        let vbcx = v_bi - v_cx;
        let vrci = v_cx - v_ci;
        let vbep = v_bp - v_cx;
        let vbcp = v_si - v_cx;

        // Normalized depletion charges q_je, q_jc (both AJ <= 0 SPICE & AJ > 0 McAndrew C^∞).
        let qje_norm = vbic_depletion_norm(vbei, sp.pe, sp.me, sp.aje, sp.fc);
        let qjc_norm = vbic_depletion_norm(vbci, sp.pc, sp.mc, sp.ajc, sp.fc);
        let qjex_norm = vbic_depletion_norm(vbex, sp.pe, sp.me, sp.aje, sp.fc);
        let qjep_norm = vbic_depletion_norm(vbep, sp.pc, sp.mc, sp.ajc, sp.fc);
        let qjcp_norm = vbic_depletion_norm(vbcp, sp.ps, sp.ms, sp.ajs, sp.fc);

        // Early factor q_1 with smooth positive floor 1e-4.
        let mut q1_raw = Dual8::constant(1.0);
        if sp.ver > 0.0 {
            q1_raw = q1_raw + qje_norm / sp.ver;
        }
        if sp.vef > 0.0 {
            q1_raw = q1_raw + qjc_norm / sp.vef;
        }
        let q1 = (q1_raw - 1.0e-4).smooth_pos(1.0e-4) + 1.0e-4;

        // Forward and reverse transport currents & base charge q_b (general NKF, QBM=0/1).
        let ifi = is_t * (vbei / (vtv * sp.nf)).exp_m1_clamped(EXP_MAX);
        let iri = is_t * (vbci / (vtv * sp.nr)).exp_m1_clamped(EXP_MAX);

        let mut q2 = Dual8::constant(0.0);
        if sp.ikf > 0.0 {
            q2 = q2 + ifi.smooth_pos(1.0e-30) / (sp.ikf * area);
        }
        if sp.ikr > 0.0 {
            q2 = q2 + iri.smooth_pos(1.0e-30) / (sp.ikr * area);
        }
        let qb = if sp.qbm == 1 {
            // SGP formulation with general NKF.
            q1 * ((Dual8::constant(1.0) + q2 * 4.0).powf(sp.nkf) + 1.0) * 0.5
        } else {
            // VBIC standard formulation with general NKF.
            let inv_nkf = 1.0 / sp.nkf;
            (q1 + (q1.powf(inv_nkf) + q2 * 4.0).powf(sp.nkf)) * 0.5
        };

        let itzf = ifi / qb;
        let itzr = iri / qb;
        let i_t = itzf - itzr;

        // Base junction currents (intrinsic + extrinsic).
        let i_be_raw = ibei_t * (vbei / (vtv * sp.nei)).exp_m1_clamped(EXP_MAX)
            + iben_t * (vbei / (vtv * sp.nen)).exp_m1_clamped(EXP_MAX);
        let i_bex_raw = ibei_t * (vbex / (vtv * sp.nei)).exp_m1_clamped(EXP_MAX)
            + iben_t * (vbex / (vtv * sp.nen)).exp_m1_clamped(EXP_MAX);
        let i_be = i_be_raw * sp.wbe;
        let i_bex = i_bex_raw * (1.0 - sp.wbe);

        let i_bcj = ibci_t * (vbci / (vtv * sp.nci)).exp_m1_clamped(EXP_MAX)
            + ibcn_t * (vbci / (vtv * sp.ncn)).exp_m1_clamped(EXP_MAX);

        // Weak avalanche I_gc (flows ci -> bi when AVC1 > 0 and Vbci < PC).
        let i_gc = if sp.avc1 > 0.0 && vbci.v < sp.pc - 1.0e-6 {
            let v_avl = Dual8::constant(sp.pc) - vbci;
            let avl_exp = (v_avl.powf(sp.mc - 1.0) * (-sp.avc2)).exp_clamped(EXP_MAX);
            let m_fac = v_avl * avl_exp * sp.avc1;
            (i_t - i_bcj).smooth_pos(1.0e-24) * m_fac
        } else {
            Dual8::constant(0.0)
        };
        let i_bc = i_bcj - i_gc;

        // Kull quasi-saturation epilayer current I_epi (cx -> ci) when RCI > 0.
        let (i_epi, kbci, kbcx) = if sp.rci > 0.0 {
            let kbci = (Dual8::constant(1.0) + gamm_t * (vbci / vtv).exp_clamped(EXP_MAX)).sqrt();
            let kbcx = (Dual8::constant(1.0) + gamm_t * (vbcx / vtv).exp_clamped(EXP_MAX)).sqrt();
            let rkp1 = (kbci + 1.0) / (kbcx + 1.0);
            let iepi0 = (vrci + vtv * (kbci - kbcx - rkp1.ln())) / rci_t;
            let iepi = if sp.vo > 0.0 {
                // Exact VBIC 1.1.5 / 1.2 (`vbicload.c`) epilayer velocity saturation:
                // `V_o_eff = V_o * (1 + 0.5 * sqrt(vrci^2 + 0.01) / (V_o * HRCF))` when `HRCF > 0`.
                let vo_eff = if sp.hrcf > 0.0 {
                    vo_t + (vrci * vrci + 0.01).sqrt() * (0.5 / sp.hrcf)
                } else {
                    vo_t
                };
                let x_ihc = iepi0 * rci_t / vo_eff;
                iepi0 / (Dual8::constant(1.0) + x_ihc * x_ihc).sqrt()
            } else {
                iepi0
            };
            (iepi, kbci, kbcx)
        } else {
            (
                Dual8::constant(0.0),
                Dual8::constant(1.0),
                Dual8::constant(1.0),
            )
        };

        // Parasitic PNP (emitter = bp, base = cx, collector = si) + substrate diode.
        let ifp = isp_t
            * ((vbep / (vtv * sp.nfp)).exp_m1_clamped(EXP_MAX) * sp.wsp
                + (vbci / (vtv * sp.nfp)).exp_m1_clamped(EXP_MAX) * (1.0 - sp.wsp));
        let irp = isp_t * (vbcp / (vtv * sp.nfp)).exp_m1_clamped(EXP_MAX);
        let qbp = if sp.ikp > 0.0 {
            ((Dual8::constant(1.0) + ifp.smooth_pos(1.0e-30) * (4.0 / (sp.ikp * area))).sqrt()
                + 1.0)
                * 0.5
        } else {
            Dual8::constant(1.0)
        };
        let i_ccp = (ifp - irp) / qbp;
        let i_bcp = ibcip_t * (vbcp / (vtv * sp.ncip)).exp_m1_clamped(EXP_MAX)
            + ibcnp_t * (vbcp / (vtv * sp.ncnp)).exp_m1_clamped(EXP_MAX);

        // Modulated base resistors RBI (bx -> bi) and RBP (bx -> bp).
        let i_rbi = if sp.rbi > 0.0 {
            (v_bx - v_bi) * qb / rbi_t
        } else {
            Dual8::constant(0.0)
        };
        let i_rbp = if sp.rbp > 0.0 {
            (v_bx - v_bp) * qbp / rbp_t
        } else {
            Dual8::constant(0.0)
        };

        if let Some(out) = load_out {
            out.reset(m);
            let mut stamp_branch = |na: usize, nb: usize, cur: Dual8| {
                if na == nb {
                    return;
                }
                let i_signed = s * cur.v;
                out.currents[na] += i_signed;
                out.currents[nb] -= i_signed;
                for (k, &col) in core_nodes.iter().enumerate() {
                    let g = cur.d[k];
                    if g != 0.0 {
                        // For voltage vars k < 7: dv_k/dV_col = s, so s * g * s = g.
                        // For thermal var k == 7: d(dt)/dV_dt = +1, so d(s*I)/dV_dt = s * g.
                        let jac = if k == 7 { s * g } else { g };
                        out.jacobian[na * m + col] += jac;
                        out.jacobian[nb * m + col] -= jac;
                    }
                }
            };

            stamp_branch(self.idx_ci, self.idx_ei, i_t);
            stamp_branch(self.idx_bi, self.idx_ei, i_be);
            stamp_branch(self.idx_bx, self.idx_ei, i_bex);
            stamp_branch(self.idx_bi, self.idx_ci, i_bc);
            stamp_branch(self.idx_cx, self.idx_ci, i_epi);
            stamp_branch(self.idx_bp, self.idx_si, i_ccp);
            stamp_branch(self.idx_si, self.idx_cx, i_bcp);
            stamp_branch(self.idx_bx, self.idx_bi, i_rbi);
            stamp_branch(self.idx_bx, self.idx_bp, i_rbp);

            // Extrinsic temperature-modulated resistors when self-heating is active.
            let mut p_ext_val = 0.0;
            let mut p_ext_d = [0.0_f64; 8]; // derivatives wrt core_nodes[0..8]
            let mut p_ext_outer = [(0usize, 0.0_f64); 4];
            let mut p_ext_len = 0usize;
            if self.self_heating {
                for (outer, inner, inner_k, r0, exp) in [
                    (self.idx_c, self.idx_cx, 0usize, sp.rcx, sp.xrc),
                    (self.idx_b, self.idx_bx, 2usize, sp.rbx, sp.xrb),
                    (self.idx_e, self.idx_ei, 4usize, sp.re, sp.xre),
                    (self.idx_s, self.idx_si, 5usize, sp.rs, sp.xrs),
                ] {
                    if r0 > 0.0 && outer != inner {
                        let g_d = (rt.powf(-exp)) * (area / r0);
                        let dv = volts[outer] - volts[inner];
                        let i_r = g_d.v * dv;
                        let di_ddt = g_d.d[7] * dv;
                        out.currents[outer] += i_r;
                        out.currents[inner] -= i_r;
                        out.jacobian[outer * m + outer] += g_d.v;
                        out.jacobian[outer * m + inner] -= g_d.v;
                        out.jacobian[inner * m + outer] -= g_d.v;
                        out.jacobian[inner * m + inner] += g_d.v;
                        let dt_node = self.idx_dt.unwrap();
                        out.jacobian[outer * m + dt_node] += di_ddt;
                        out.jacobian[inner * m + dt_node] -= di_ddt;

                        // Thermal power P_r = g(T) * dv^2
                        p_ext_val += g_d.v * dv * dv;
                        let dp_dout = 2.0 * g_d.v * dv;
                        p_ext_outer[p_ext_len] = (outer, dp_dout);
                        p_ext_len += 1;
                        p_ext_d[inner_k] -= s * dp_dout; // scaled by s so multiplication below undoes s
                        p_ext_d[7] += g_d.d[7] * dv * dv;
                    }
                }

                // Self-heating power dissipation P_diss = sum(I_branch * V_branch) + P_ext.
                let p_core = i_t * (v_ci - v_ei)
                    + i_be * vbei
                    + i_bex * vbex
                    + i_bcj * vbci
                    + i_gc * (v_ci - v_bi)
                    + i_epi * vrci
                    + i_ccp * (v_bp - v_si)
                    + i_bcp * vbcp
                    + i_rbi * (v_bx - v_bi)
                    + i_rbp * (v_bx - v_bp);
                let gth = area / sp.rth;
                let dt_node = self.idx_dt.unwrap();
                let gnd = self.idx_gnd.unwrap();
                let i_th = gth * volts[dt_node] - (p_core.v + p_ext_val);
                out.currents[dt_node] += i_th;
                out.currents[gnd] -= i_th;
                out.jacobian[dt_node * m + dt_node] += gth;
                out.jacobian[gnd * m + dt_node] -= gth;
                for (k, &col) in core_nodes.iter().enumerate() {
                    let dp = p_core.d[k] + p_ext_d[k];
                    if dp != 0.0 {
                        let dpdv = if k == 7 { dp } else { s * dp };
                        out.jacobian[dt_node * m + col] -= dpdv;
                        out.jacobian[gnd * m + col] += dpdv;
                    }
                }
                for &(outer, dp_dout) in &p_ext_outer[..p_ext_len] {
                    out.jacobian[dt_node * m + outer] -= dp_dout;
                    out.jacobian[gnd * m + outer] += dp_dout;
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
            let mut stamp_q = |na: usize, nb: usize, qd: Dual8| {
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
                        let cap = if k == 7 { s * c } else { c };
                        if na < stores {
                            dq[na * m + col] += cap;
                        }
                        if nb < stores {
                            dq[nb * m + col] -= cap;
                        }
                    }
                }
            };

            // Forward transit charge Q_tf = TF_eff * itzf, reverse Q_tr = TR * itzr.
            let q_tf = if sp.tf > 0.0 {
                let mut tf_eff = Dual8::constant(sp.tf) * (Dual8::constant(1.0) + q1 * sp.qtf);
                if sp.xtf > 0.0 {
                    let ifi_pos = ifi.smooth_pos(1.0e-30);
                    let ratio = if sp.itf > 0.0 {
                        ifi_pos / (ifi_pos + sp.itf * area)
                    } else {
                        Dual8::constant(1.0)
                    };
                    let vtf_fac = if sp.vtf > 0.0 {
                        (vbci / (1.44 * sp.vtf)).exp_clamped(EXP_MAX)
                    } else {
                        Dual8::constant(1.0)
                    };
                    tf_eff = tf_eff * (Dual8::constant(1.0) + ratio * ratio * vtf_fac * sp.xtf);
                }
                tf_eff * itzf
            } else {
                Dual8::constant(0.0)
            };
            let q_tr = itzr * sp.tr;

            let q_be = qje_norm * (sp.wbe * sp.cje * area) + q_tf;
            let q_bex = qjex_norm * ((1.0 - sp.wbe) * sp.cje * area);
            let q_bc = qjc_norm * (sp.cjc * area) + q_tr;
            let q_bep = qjep_norm * (sp.cjep * area);
            let q_bcp = qjcp_norm * (sp.cjcp * area);
            let q_co_bi = (kbci - 1.0) * (sp.qco * area);
            let q_co_bx = (kbcx - 1.0) * (sp.qco * area);

            stamp_q(self.idx_bi, self.idx_ei, q_be);
            stamp_q(self.idx_bx, self.idx_ei, q_bex);
            stamp_q(self.idx_bi, self.idx_ci, q_bc);
            stamp_q(self.idx_bp, self.idx_cx, q_bep);
            stamp_q(self.idx_si, self.idx_cx, q_bcp);
            if sp.qco > 0.0 {
                stamp_q(self.idx_bi, self.idx_ci, q_co_bi);
                stamp_q(self.idx_bi, self.idx_cx, q_co_bx);
            }

            // Linear overlap capacitances CBEO (b-e) and CBCO (b-c).
            for (na, nb, c0) in [
                (self.idx_b, self.idx_e, sp.cbeo * area),
                (self.idx_b, self.idx_c, sp.cbco * area),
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

            // Thermal capacitance CTH * dT between dt and gnd.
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

impl CompactModelPlugin for Vbic {
    fn model_name(&self) -> &'static str {
        "vbic"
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
        let vcrit = vt * (vt / (std::f64::consts::SQRT_2 * self.spec.is * self.spec.scale)).ln();
        // Limit intrinsic B-E and B-C junctions via SPICE pnjlim.
        let vbe_new = s * (new[self.idx_bi] - new[self.idx_ei]);
        let vbe_old = s * (old[self.idx_bi] - old[self.idx_ei]);
        let vbe_lim = pnjlim(vbe_new, vbe_old, vt * self.spec.nf, vcrit);
        if (vbe_lim - vbe_new).abs() > 0.0 {
            out[self.idx_bi] = out[self.idx_ei] + s * vbe_lim;
        }
        let vbc_new = s * (out[self.idx_bi] - out[self.idx_ci]);
        let vbc_old = s * (old[self.idx_bi] - old[self.idx_ci]);
        let vbc_lim = pnjlim(vbc_new, vbc_old, vt * self.spec.nr, vcrit);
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
        let dt_k = if self.self_heating {
            let raw = volts[self.idx_dt.unwrap()];
            raw.clamp(50.0 - self.t_amb, 1000.0 - self.t_amb)
        } else {
            0.0
        };
        let t = (temperature.into_base() + dt_k).max(1.0);
        let rt = t / self.t_nom;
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
        if self.spec.rbi > 0.0 && self.idx_bx != self.idx_bi {
            out.push(PluginNoiseSource::white(
                "rbi_th",
                [self.idx_bx, self.idx_bi],
                four_kt * area / (self.spec.rbi * rt.powf(self.spec.xrb)),
                0.0,
            ));
        }
        if self.spec.rbp > 0.0 && self.idx_bx != self.idx_bp {
            out.push(PluginNoiseSource::white(
                "rbp_th",
                [self.idx_bx, self.idx_bp],
                four_kt * area / (self.spec.rbp * rt.powf(self.spec.xrb)),
                0.0,
            ));
        }
        if self.spec.rci > 0.0 && self.idx_cx != self.idx_ci {
            out.push(PluginNoiseSource::white(
                "rci_th",
                [self.idx_cx, self.idx_ci],
                four_kt * area / (self.spec.rci * rt.powf(self.spec.xrc)),
                0.0,
            ));
        }
        if self.self_heating {
            for (label, a, b, r0, exp) in [
                (
                    "rcx_th",
                    self.idx_c,
                    self.idx_cx,
                    self.spec.rcx,
                    self.spec.xrc,
                ),
                (
                    "rbx_th",
                    self.idx_b,
                    self.idx_bx,
                    self.spec.rbx,
                    self.spec.xrb,
                ),
                (
                    "re_th",
                    self.idx_e,
                    self.idx_ei,
                    self.spec.re,
                    self.spec.xre,
                ),
                (
                    "rs_th",
                    self.idx_s,
                    self.idx_si,
                    self.spec.rs,
                    self.spec.xrs,
                ),
            ] {
                if r0 > 0.0 && a != b {
                    out.push(PluginNoiseSource::white(
                        label,
                        [a, b],
                        four_kt * area / (r0 * rt.powf(exp)),
                        0.0,
                    ));
                }
            }
        }
        out
    }
}

/// Normalized VBIC depletion charge `q_j(v) / C_j0` supporting BOTH:
/// - `aj <= 0.0`: SPICE piecewise depletion with `fc` (`C^1` continuous)
/// - `aj > 0.0`: McAndrew `C^∞` smooth depletion (`q_j(0) == 0`, `C(0) == C_j0`)
fn vbic_depletion_norm(v: Dual8, p: f64, m: f64, aj: f64, fc: f64) -> Dual8 {
    let one_m = 1.0 - m;
    if aj <= 0.0 {
        let fcp = fc * p;
        if v.v <= fcp {
            let s = Dual8::constant(1.0) - v / p;
            if one_m.abs() > 1e-9 {
                (Dual8::constant(1.0) - s.powf(one_m)) * (p / one_m)
            } else {
                -s.ln() * p
            }
        } else {
            let s0 = 1.0 - fc;
            let f1 = s0.powf(-m);
            let f2 = m * s0.powf(-m - 1.0) / p;
            let q0 = if one_m.abs() > 1e-9 {
                p * (1.0 - s0.powf(one_m)) / one_m
            } else {
                -p * s0.ln()
            };
            let dv = v - fcp;
            Dual8::constant(q0) + dv * f1 + dv * dv * (0.5 * f2)
        }
    } else {
        // McAndrew C^∞ smooth depletion branch (AJ > 0).
        let dv0 = -p * fc;
        let mv0 = (dv0 * dv0 + aj).sqrt();
        let vl0 = -0.5 * (dv0 + mv0);
        let s0 = (1.0 - vl0 / p).max(1.0e-12);
        let c_hi = (1.0 - fc).powf(-m);
        let q0_lo = if one_m.abs() > 1e-9 {
            p * (1.0 - s0.powf(one_m)) / one_m
        } else {
            -p * s0.ln()
        };
        let q0 = q0_lo - c_hi * vl0;

        let dv = v + dv0;
        let mv = (dv * dv + aj).sqrt();
        let vl = (dv - mv) * 0.5 - dv0;
        let sv = Dual8::constant(1.0) - vl / p;
        let q_lo = if one_m.abs() > 1e-9 {
            (Dual8::constant(1.0) - sv.powf(one_m)) * (p / one_m)
        } else {
            -sv.ln() * p
        };
        q_lo + (v - vl) * c_hi - q0
    }
}

/// SPICE `DEVpnjlim` p-n junction Newton step limiter.
fn pnjlim(vnew: f64, vold: f64, vt: f64, vcrit: f64) -> f64 {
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
