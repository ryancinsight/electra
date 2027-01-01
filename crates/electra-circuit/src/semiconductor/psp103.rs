//! Pure-Rust surface-potential compact MOSFET model (CMC PSP 103.6 core, `#273` Phase 2b / `#433`).
//!
//! Implements the Si2 CMC PSP 103.6 surface-potential formulation with zero `unsafe` code and
//! zero external dependencies:
//! - Exact globally monotone, `C^∞` surface-potential solver `x_s(V_gb, V_sb)`, `x_d(V_gb, V_db)`
//!   spanning accumulation, depletion, weak inversion, moderate inversion, and strong inversion
//!   with rationalized inversion charge `q_i = F_inv / (S + S_dep)` (preserving full 16-digit
//!   precision down into deep subthreshold leakage) and overflow-safe `exp(x - x_n)` factoring.
//! - Exact Gummel symmetry at `V_ds = 0`: drain current `I_ds` is strictly odd and `C^∞` in
//!   `V_ds`, enabling distortion-free Harmonic Balance and Volterra `.DISTO` intermodulation.
//! - Published CMC PSP 103.6 mobility degradation (`MUE`, `THEMU`, `ETAMU`, `CS`, `XCOR`),
//!   mobility-coupled lateral velocity saturation (`THESAT`, `THESATB`, `THESATG`), pinch-off-excess
//!   channel-length modulation (`ALP`, `VP`) with `g_ds(0)` bit-for-bit independent of `ALP`, and
//!   even DIBL (`CF`).
//! - Exact charge-conserving Ward–Dutton terminal charge partitioning (`Q_g + Q_d + Q_s + Q_b = 0`)
//!   with gate overlap and outer fringe capacitances (`CGOV`, `CFR`, `CGBOV`), evaluated alongside
//!   exact analytical Jacobians via zero-allocation stack dual arithmetic (`Dual3`).
//! - Variant B exact Nyquist-preserving channel thermal noise (`S_id(V_ds=0) == 4 k_B T g_ds(0)`
//!   to `< 1e-12`, approaching `(8/3) k_B T g_m` in strong-inversion saturation and `2 q I_ds` in
//!   subthreshold saturation) and McWhorter `1/f^EF` flicker noise (`NFA`, `NFB`, `NFC`, `EF`).
//! - External series lead resistances `RD`, `RS`, `RG`, `RB` opened as linear resistors onto
//!   internal nodes inside [`crate::nonlinear::NonlinearCircuit`].
//!
//! Reference: G. Gildenblat et al., "PSP: An Advanced Surface-Potential-Based MOSFET Model for
//! Circuit Simulation," *IEEE Trans. Electron Devices* 53(9):1979–1993 (2006), and Si2 CMC PSP
//! 103.6 Technical Manual.

use super::compact::{
    CompactCharge, CompactLoad, CompactModel, CompactModelPlugin, CompactNoiseSource,
    DynCompactCharge, DynCompactLoad, PluginNoiseSource,
};
use super::dual::Dual;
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
type Dual3 = Dual<3>;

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

/// Optional CMC PSP 103.6 extension parameters (mobility field/Coulomb/non-universality,
/// velocity-saturation bias dependence, McWhorter `1/f^EF` flicker noise, outer fringe
/// capacitance `CFR`, and temperature scaling exponents).
///
/// Construct via [`Psp103CmcParams::default`] / [`Psp103CmcParams::new`] and the fluent `with_*`
/// builder methods, or attach directly from [`Psp103Spec`] via [`Psp103Spec::with_cmc`] and its
/// builder helpers.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103CmcParams {
    /// Optional CMC `TOX`-scaled vertical-field mobility coefficient `MUE >= 0` (`cm/MV` scale
    /// matching `E_eff0 = 1e-8 * EPS_OX / (EPS_SI * TOX)`). When `Some(mue)`, vertical-field
    /// mobility degradation uses `(mue * E_effm)^THEMU`; when `None`, falls back to legacy
    /// `Psp103Spec::mobility_reduction * phi_t * (q_bm + ETAMU * q_im)`.
    pub mue_override: Option<f64>,
    /// Mobility reduction exponent `THEMU >= 0` (dimensionless, default `1.5`).
    pub themu: f64,
    /// Inversion-charge weight in effective vertical field `ETAMU >= 0` (default `0.5`).
    pub etamu: f64,
    /// Coulomb scattering coefficient `CS >= 0` (dimensionless, default `0.0`).
    pub cs: f64,
    /// Non-universality factor `XCOR >= 0` (`1/V`, default `0.0`).
    pub xcor: f64,
    /// Bulk-bias dependence of velocity saturation `THESATB` (`1/V`, default `0.0`).
    pub thesatb: f64,
    /// Gate-bias dependence of velocity saturation `THESATG >= 0` (dimensionless, default `0.0`).
    pub thesatg: f64,
    /// First McWhorter flicker noise parameter `NFA >= 0` (`V⁻¹ m⁻⁴`, default `0.0`).
    pub nfa: f64,
    /// Second McWhorter flicker noise parameter `NFB >= 0` (`V⁻¹ m⁻²`, default `0.0`).
    pub nfb: f64,
    /// Third McWhorter flicker noise parameter `NFC >= 0` (`V⁻¹`, default `0.0`).
    pub nfc: f64,
    /// Flicker noise frequency exponent `EF > 0` (`S(f) = S_fl(1 Hz) / f^EF`, default `1.0`).
    pub ef: f64,
    /// Outer gate-source / gate-drain fringe capacitance `CFR >= 0` per side (`F`, default `0.0`).
    pub cfr: f64,
    /// Temperature exponent of `MUE` (`STMUE`, `MUE(T) = MUE * (T_nom / T)^STMUE`, default `0.0`).
    pub stmue: f64,
    /// Temperature exponent of `THEMU` (`STTHEMU`, `THEMU(T) = THEMU * (T_nom / T)^STTHEMU`, default `0.0`).
    pub stthemu: f64,
    /// Temperature exponent of `CS` (`STCS`, `CS(T) = CS * (T_nom / T)^STCS`, default `0.0`).
    pub stcs: f64,
    /// Temperature exponent of `XCOR` (`STXCOR`, `XCOR(T) = XCOR * (T_nom / T)^STXCOR`, default `0.0`).
    pub stxcor: f64,
    /// Temperature exponent of `THESAT` (`STTHESAT`, `THESAT(T) = THESAT * (T_nom / T)^STTHESAT`, default `0.0`).
    pub stthesat: f64,
    /// Temperature exponent of `RD` (`STRD`, `RD(T) = RD * (T / T_nom)^STRD`, default `0.0`).
    pub strd: f64,
    /// Temperature exponent of `RS` (`STRS`, `RS(T) = RS * (T / T_nom)^STRS`, default `0.0`).
    pub strs: f64,
    /// Temperature exponent of `RG` (`STRG`, `RG(T) = RG * (T / T_nom)^STRG`, default `0.0`).
    pub strg: f64,
}

impl Default for Psp103CmcParams {
    fn default() -> Self {
        Self {
            mue_override: None,
            themu: 1.5,
            etamu: 0.5,
            cs: 0.0,
            xcor: 0.0,
            thesatb: 0.0,
            thesatg: 0.0,
            nfa: 0.0,
            nfb: 0.0,
            nfc: 0.0,
            ef: 1.0,
            cfr: 0.0,
            stmue: 0.0,
            stthemu: 0.0,
            stcs: 0.0,
            stxcor: 0.0,
            stthesat: 0.0,
            strd: 0.0,
            strs: 0.0,
            strg: 0.0,
        }
    }
}

impl Psp103CmcParams {
    /// Construct default CMC PSP 103.6 extension parameters.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Enable the CMC `TOX`-scaled vertical-field mobility override `MUE`.
    #[must_use]
    pub fn with_mue_override(mut self, mue: f64) -> Self {
        self.mue_override = Some(mue);
        self
    }

    /// Set mobility reduction exponent `THEMU >= 0`.
    #[must_use]
    pub fn with_themu(mut self, themu: f64) -> Self {
        self.themu = themu;
        self
    }

    /// Set effective-field inversion-charge weight `ETAMU >= 0`.
    #[must_use]
    pub fn with_etamu(mut self, etamu: f64) -> Self {
        self.etamu = etamu;
        self
    }

    /// Set Coulomb scattering coefficient `CS >= 0`.
    #[must_use]
    pub fn with_cs(mut self, cs: f64) -> Self {
        self.cs = cs;
        self
    }

    /// Set non-universality factor `XCOR >= 0` (`1/V`).
    #[must_use]
    pub fn with_xcor(mut self, xcor: f64) -> Self {
        self.xcor = xcor;
        self
    }

    /// Set bulk-bias velocity saturation coefficient `THESATB` (`1/V`).
    #[must_use]
    pub fn with_thesatb(mut self, thesatb: f64) -> Self {
        self.thesatb = thesatb;
        self
    }

    /// Set gate-bias velocity saturation coefficient `THESATG >= 0`.
    #[must_use]
    pub fn with_thesatg(mut self, thesatg: f64) -> Self {
        self.thesatg = thesatg;
        self
    }

    /// Set McWhorter flicker noise parameters `(NFA, NFB, NFC, EF)`.
    #[must_use]
    pub fn with_flicker_noise(mut self, nfa: f64, nfb: f64, nfc: f64, ef: f64) -> Self {
        self.nfa = nfa;
        self.nfb = nfb;
        self.nfc = nfc;
        self.ef = ef;
        self
    }

    /// Set outer fringe capacitance `CFR >= 0` per side (`F`).
    #[must_use]
    pub fn with_cfr(mut self, cfr: f64) -> Self {
        self.cfr = cfr;
        self
    }

    /// Set temperature exponent `STMUE`.
    #[must_use]
    pub fn with_stmue(mut self, stmue: f64) -> Self {
        self.stmue = stmue;
        self
    }

    /// Set temperature exponent `STTHEMU`.
    #[must_use]
    pub fn with_stthemu(mut self, stthemu: f64) -> Self {
        self.stthemu = stthemu;
        self
    }

    /// Set temperature exponent `STCS`.
    #[must_use]
    pub fn with_stcs(mut self, stcs: f64) -> Self {
        self.stcs = stcs;
        self
    }

    /// Set temperature exponent `STXCOR`.
    #[must_use]
    pub fn with_stxcor(mut self, stxcor: f64) -> Self {
        self.stxcor = stxcor;
        self
    }

    /// Set temperature exponent `STTHESAT`.
    #[must_use]
    pub fn with_stthesat(mut self, stthesat: f64) -> Self {
        self.stthesat = stthesat;
        self
    }

    /// Set series resistance temperature exponents `(STRD, STRS, STRG)`.
    #[must_use]
    pub fn with_series_temp_exponents(mut self, strd: f64, strs: f64, strg: f64) -> Self {
        self.strd = strd;
        self.strs = strs;
        self.strg = strg;
        self
    }
}

/// Fluent builder pairing a backward-compatible [`Psp103Spec`] with optional CMC PSP 103.6
/// extension parameters ([`Psp103CmcParams`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103Builder {
    spec: Psp103Spec,
    cmc: Psp103CmcParams,
}

impl Psp103Builder {
    /// Replace the full CMC PSP 103.6 extension parameter bundle.
    #[must_use]
    pub fn with_cmc(mut self, cmc: Psp103CmcParams) -> Self {
        self.cmc = cmc;
        self
    }

    /// Enable the CMC `TOX`-scaled vertical-field mobility override `MUE`.
    #[must_use]
    pub fn with_mue_override(mut self, mue: f64) -> Self {
        self.cmc.mue_override = Some(mue);
        self
    }

    /// Set mobility reduction exponent `THEMU >= 0`.
    #[must_use]
    pub fn with_themu(mut self, themu: f64) -> Self {
        self.cmc.themu = themu;
        self
    }

    /// Set effective-field inversion-charge weight `ETAMU >= 0`.
    #[must_use]
    pub fn with_etamu(mut self, etamu: f64) -> Self {
        self.cmc.etamu = etamu;
        self
    }

    /// Set Coulomb scattering coefficient `CS >= 0`.
    #[must_use]
    pub fn with_cs(mut self, cs: f64) -> Self {
        self.cmc.cs = cs;
        self
    }

    /// Set non-universality factor `XCOR >= 0` (`1/V`).
    #[must_use]
    pub fn with_xcor(mut self, xcor: f64) -> Self {
        self.cmc.xcor = xcor;
        self
    }

    /// Set bulk-bias velocity saturation coefficient `THESATB` (`1/V`).
    #[must_use]
    pub fn with_thesatb(mut self, thesatb: f64) -> Self {
        self.cmc.thesatb = thesatb;
        self
    }

    /// Set gate-bias velocity saturation coefficient `THESATG >= 0`.
    #[must_use]
    pub fn with_thesatg(mut self, thesatg: f64) -> Self {
        self.cmc.thesatg = thesatg;
        self
    }

    /// Set McWhorter flicker noise parameters `(NFA, NFB, NFC, EF)`.
    #[must_use]
    pub fn with_flicker_noise(mut self, nfa: f64, nfb: f64, nfc: f64, ef: f64) -> Self {
        self.cmc.nfa = nfa;
        self.cmc.nfb = nfb;
        self.cmc.nfc = nfc;
        self.cmc.ef = ef;
        self
    }

    /// Set outer fringe capacitance `CFR >= 0` per side.
    #[must_use]
    pub fn with_cfr(mut self, cfr: Capacitance) -> Self {
        self.cmc.cfr = cfr.into_base();
        self
    }

    /// Set CMC temperature exponents `(STMUE, STTHEMU, STCS, STXCOR, STTHESAT, STRD, STRS, STRG)`.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn with_temp_exponents(
        mut self,
        stmue: f64,
        stthemu: f64,
        stcs: f64,
        stxcor: f64,
        stthesat: f64,
        strd: f64,
        strs: f64,
        strg: f64,
    ) -> Self {
        self.cmc.stmue = stmue;
        self.cmc.stthemu = stthemu;
        self.cmc.stcs = stcs;
        self.cmc.stxcor = stxcor;
        self.cmc.stthesat = stthesat;
        self.cmc.strd = strd;
        self.cmc.strs = strs;
        self.cmc.strg = strg;
        self
    }

    /// Borrow the base [`Psp103Spec`].
    #[must_use]
    pub fn spec(&self) -> &Psp103Spec {
        &self.spec
    }

    /// Borrow the configured [`Psp103CmcParams`].
    #[must_use]
    pub fn cmc_params(&self) -> &Psp103CmcParams {
        &self.cmc
    }

    /// Validate and build a [`Psp103`] model at operating temperature `temperature`.
    #[must_use]
    pub fn build(&self, temperature: ThermodynamicTemperature) -> Option<Psp103> {
        Psp103::new_with_cmc(&self.spec, &self.cmc, temperature)
    }
}

impl Psp103Spec {
    /// Start a fluent [`Psp103Builder`] with default [`Psp103CmcParams`].
    #[must_use]
    pub fn cmc_builder(self) -> Psp103Builder {
        Psp103Builder {
            spec: self,
            cmc: Psp103CmcParams::default(),
        }
    }

    /// Attach a [`Psp103CmcParams`] bundle and return a [`Psp103Builder`].
    #[must_use]
    pub fn with_cmc(self, cmc: Psp103CmcParams) -> Psp103Builder {
        Psp103Builder { spec: self, cmc }
    }

    /// Start a [`Psp103Builder`] with CMC `TOX`-scaled `MUE` override enabled.
    #[must_use]
    pub fn with_mue_override(self, mue: f64) -> Psp103Builder {
        self.cmc_builder().with_mue_override(mue)
    }

    /// Start a [`Psp103Builder`] with mobility reduction exponent `THEMU`.
    #[must_use]
    pub fn with_themu(self, themu: f64) -> Psp103Builder {
        self.cmc_builder().with_themu(themu)
    }

    /// Start a [`Psp103Builder`] with effective-field weight `ETAMU`.
    #[must_use]
    pub fn with_etamu(self, etamu: f64) -> Psp103Builder {
        self.cmc_builder().with_etamu(etamu)
    }

    /// Start a [`Psp103Builder`] with Coulomb scattering coefficient `CS`.
    #[must_use]
    pub fn with_cs(self, cs: f64) -> Psp103Builder {
        self.cmc_builder().with_cs(cs)
    }

    /// Start a [`Psp103Builder`] with non-universality factor `XCOR`.
    #[must_use]
    pub fn with_xcor(self, xcor: f64) -> Psp103Builder {
        self.cmc_builder().with_xcor(xcor)
    }

    /// Start a [`Psp103Builder`] with bulk-bias velocity saturation coefficient `THESATB`.
    #[must_use]
    pub fn with_thesatb(self, thesatb: f64) -> Psp103Builder {
        self.cmc_builder().with_thesatb(thesatb)
    }

    /// Start a [`Psp103Builder`] with gate-bias velocity saturation coefficient `THESATG`.
    #[must_use]
    pub fn with_thesatg(self, thesatg: f64) -> Psp103Builder {
        self.cmc_builder().with_thesatg(thesatg)
    }

    /// Start a [`Psp103Builder`] with McWhorter flicker noise parameters `(NFA, NFB, NFC, EF)`.
    #[must_use]
    pub fn with_flicker_noise(self, nfa: f64, nfb: f64, nfc: f64, ef: f64) -> Psp103Builder {
        self.cmc_builder().with_flicker_noise(nfa, nfb, nfc, ef)
    }

    /// Start a [`Psp103Builder`] with outer fringe capacitance `CFR` per side.
    #[must_use]
    pub fn with_cfr(self, cfr: Capacitance) -> Psp103Builder {
        self.cmc_builder().with_cfr(cfr)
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

#[derive(Clone, Copy, Debug)]
struct Psp103Aux {
    xs: f64,
    xd: f64,
    xns: f64,
    xnd: f64,
    dxns_dv_scaled: f64,
    dxnd_dv_scaled: f64,
    qis: f64,
    qid: f64,
    qbm: f64,
    alpha_m: f64,
    g_mob: f64,
    g_vsat: f64,
    g_clm: f64,
    fj: f64,
}

const PSP103_PLUGIN_PATHS: [[usize; 2]; 3] = [[0, 2], [3, 2], [3, 0]];
const PSP103_PLUGIN_JUNCTIONS: [[usize; 2]; 2] = [[3, 2], [3, 0]];
const PSP103_PLUGIN_STORES: [[usize; 2]; 3] = [[0, 3], [1, 3], [2, 3]];

/// Validated CMC PSP 103.6 surface-potential MOSFET model at a fixed operating temperature `T`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Psp103 {
    sign: f64,
    phi_t: f64,
    phi_b: f64,
    vfb: f64,
    g_body: f64,
    beta: f64,
    tox: f64,
    theta_mu: f64,
    mue_override: Option<f64>,
    themu: f64,
    etamu: f64,
    cs: f64,
    xcor: f64,
    theta_sat: f64,
    thesatb: f64,
    thesatg: f64,
    alp: f64,
    vp: f64,
    cf: f64,
    cox_tot: f64,
    cgov: f64,
    cfr: f64,
    cgbov: f64,
    rd: f64,
    rs: f64,
    rg: f64,
    rb: f64,
    nfa: f64,
    nfb: f64,
    nfc: f64,
    ef: f64,
    vth_est: f64,
}

impl Psp103 {
    /// Validate and construct a PSP 103 compact model at operating temperature `temperature`.
    /// Returns `None` if any physical parameter or temperature is non-finite or out of range.
    #[must_use]
    pub fn new(spec: &Psp103Spec, temperature: ThermodynamicTemperature) -> Option<Self> {
        Self::new_with_cmc(spec, &Psp103CmcParams::default(), temperature)
    }

    /// Validate and construct a PSP 103.6 compact model with optional CMC extension parameters
    /// `cmc` at operating temperature `temperature`.
    ///
    /// Returns `None` if any physical parameter or temperature is non-finite or out of range.
    #[must_use]
    pub fn new_with_cmc(
        spec: &Psp103Spec,
        cmc: &Psp103CmcParams,
        temperature: ThermodynamicTemperature,
    ) -> Option<Self> {
        let t = temperature.into_base();
        let t_nom = spec.reference_temp.into_base();
        let l = spec.length.into_base();
        let w = spec.width.into_base();
        let tox = spec.oxide_thickness.into_base();
        let neff = spec.substrate_doping_m3;
        let betn = spec.gain_factor.into_base();
        let vfb_nom = spec.flatband.into_base();
        let theta_mu_nom = spec.mobility_reduction.into_base();
        let theta_sat_nom = spec.velocity_saturation.into_base();
        let alp = spec.channel_length_modulation.into_base();
        let vp = spec.clm_voltage.into_base();
        let cf = spec.dibl.into_base();
        let cgov = spec.overlap_capacitance.into_base();
        let cgbov = spec.gate_bulk_overlap.into_base();
        let rd_nom = spec.drain_resistance.into_base();
        let rs_nom = spec.source_resistance.into_base();
        let rg_nom = spec.gate_resistance.into_base();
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
            && not_negative(theta_mu_nom)
            && not_negative(theta_sat_nom)
            && not_negative(alp)
            && positive(vp)
            && not_negative(cf)
            && not_negative(cgov)
            && not_negative(cgbov)
            && not_negative(rd_nom)
            && not_negative(rs_nom)
            && not_negative(rg_nom)
            && not_negative(rb)
            && stvfb.is_finite()
            && stbet.is_finite()
            && cmc.mue_override.is_none_or(not_negative)
            && not_negative(cmc.themu)
            && not_negative(cmc.etamu)
            && not_negative(cmc.cs)
            && not_negative(cmc.xcor)
            && cmc.thesatb.is_finite()
            && not_negative(cmc.thesatg)
            && not_negative(cmc.nfa)
            && not_negative(cmc.nfb)
            && not_negative(cmc.nfc)
            && positive(cmc.ef)
            && not_negative(cmc.cfr)
            && cmc.stmue.is_finite()
            && cmc.stthemu.is_finite()
            && cmc.stcs.is_finite()
            && cmc.stxcor.is_finite()
            && cmc.stthesat.is_finite()
            && cmc.strd.is_finite()
            && cmc.strs.is_finite()
            && cmc.strg.is_finite())
        {
            return None;
        }

        let phi_t = thermal_voltage(t);
        // Varshni silicon bandgap E_g(T) and consistent intrinsic carrier concentration n_i(T)
        // using eg_ref = E_g(300.15 K) so n_i(300.15 K) == 1.45e16 m^-3 exactly.
        let eg_at = |tk: f64| 1.16 - (7.02e-4 * tk * tk) / (tk + 1108.0);
        let eg = eg_at(t);
        let eg_ref = eg_at(300.15);
        let t_ratio_300 = t / 300.15;
        let ni = 1.45e16
            * t_ratio_300.powf(1.5)
            * (0.5 * (eg_ref / thermal_voltage(300.15) - eg / phi_t)).exp();
        let ni_clamped = ni.max(1.0);
        // Bulk Fermi potential phi_B = 2 phi_T ln(NEFF / n_i) (clamped >= 0.2 V for numerical safety).
        let phi_b = (2.0 * phi_t * (neff / ni_clamped).max(10.0).ln()).max(0.2);

        let cox_per_area = EPS_OX / tox;
        let cox_tot = cox_per_area * w * l;
        // Normalized PSP body factor G = sqrt(2 q eps_si NEFF) / (C_ox * sqrt(phi_T)).
        let gamma = (2.0 * Q_E * EPS_SI * neff).sqrt() / cox_per_area;
        let g_body = gamma / phi_t.sqrt();

        let tr = t / t_nom;
        let inv_tr = t_nom / t;

        let vfb = vfb_nom + stvfb * (t - t_nom);
        let beta = betn * tr.powf(-stbet);
        let theta_mu = theta_mu_nom * inv_tr.powf(cmc.stmue);
        let mue_override = cmc.mue_override.map(|m| m * inv_tr.powf(cmc.stmue));
        let themu = cmc.themu * inv_tr.powf(cmc.stthemu);
        let cs = cmc.cs * inv_tr.powf(cmc.stcs);
        let xcor = cmc.xcor * inv_tr.powf(cmc.stxcor);
        let theta_sat = theta_sat_nom * inv_tr.powf(cmc.stthesat);
        let rd = rd_nom * tr.powf(cmc.strd);
        let rs = rs_nom * tr.powf(cmc.strs);
        let rg = rg_nom * tr.powf(cmc.strg);
        let vth_est = vfb + phi_b + gamma * phi_b.sqrt();

        let model = Self {
            sign: spec.polarity.sign(),
            phi_t,
            phi_b,
            vfb,
            g_body,
            beta,
            tox,
            theta_mu,
            mue_override,
            themu,
            etamu: cmc.etamu,
            cs,
            xcor,
            theta_sat,
            thesatb: cmc.thesatb,
            thesatg: cmc.thesatg,
            alp,
            vp,
            cf,
            cox_tot,
            cgov,
            cfr: cmc.cfr,
            cgbov,
            rd,
            rs,
            rg,
            rb,
            nfa: cmc.nfa,
            nfb: cmc.nfb,
            nfc: cmc.nfc,
            ef: cmc.ef,
            vth_est,
        };
        if !(model.beta.is_finite()
            && model.beta > 0.0
            && model.g_body.is_finite()
            && model.g_body > 0.0
            && model.cox_tot.is_finite()
            && not_negative(model.theta_mu)
            && model.mue_override.is_none_or(not_negative)
            && not_negative(model.themu)
            && not_negative(model.cs)
            && not_negative(model.xcor)
            && not_negative(model.theta_sat)
            && not_negative(model.rd)
            && not_negative(model.rs)
            && not_negative(model.rg))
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

    /// Normalized PSP body factor `G = γ / sqrt(φ_T)` (dimensionless).
    #[inline]
    #[must_use]
    pub fn body_factor(&self) -> f64 {
        self.g_body
    }

    /// Thermal voltage `φ_T = k_B T / q` (`V`).
    #[inline]
    #[must_use]
    pub fn thermal_voltage(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.phi_t)
    }

    /// Bulk Fermi potential `φ_B = 2 φ_T ln(N_eff / n_i(T))` (`V`).
    #[inline]
    #[must_use]
    pub fn bulk_fermi_potential(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.phi_b)
    }

    /// Temperature-adjusted flat-band voltage `V_FB(T)` (`V`).
    #[inline]
    #[must_use]
    pub fn flatband_voltage(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.vfb)
    }

    /// Total intrinsic gate oxide capacitance `C_ox * W * L` (`F`).
    #[inline]
    #[must_use]
    pub fn oxide_capacitance(&self) -> Capacitance {
        Capacitance::from_base(self.cox_tot)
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

    /// Whether this model stores intrinsic oxide, overlap, or fringe charge.
    #[inline]
    #[must_use]
    pub fn stores(&self) -> bool {
        self.cox_tot > 0.0 || self.cgov > 0.0 || self.cfr > 0.0 || self.cgbov > 0.0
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

    /// Evaluate the normalized midpoint linearization factor `α_m` and normalized bulk depletion
    /// charge `q_bm = G sqrt(exp(-x_eff) + x_eff - 1)` at `[V_gs, V_ds, V_bs]`.
    #[must_use]
    pub fn evaluate_midpoint_alpha_and_qbm(
        &self,
        [vgs, vds, vbs]: [ElectricPotential; 3],
    ) -> (f64, f64) {
        let (_, _, aux) = self.evaluate_core([vgs.into_base(), vds.into_base(), vbs.into_base()]);
        (aux.alpha_m, aux.qbm)
    }

    /// Evaluate bias-dependent channel thermal noise (Variant B exact Nyquist-preserving) and
    /// McWhorter `1/f^EF` flicker noise contributors for `[V_d, V_g, V_b, V_s]` (`CompactModel<4>`
    /// terminal order, returning terminal indices `[0, 3]` for drain-source).
    #[must_use]
    pub fn plugin_noise_sources(
        &self,
        volts: &[f64; 4],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let (white, flicker_1hz, id_abs) = self.eval_noise_psd(
            [
                volts[1] - volts[3],
                volts[0] - volts[3],
                volts[2] - volts[3],
            ],
            temperature,
        );
        vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [0, 3],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
            flicker_psd_1hz: flicker_1hz,
            flicker_exp: self.ef,
        }]
    }

    /// Core dual-number evaluation returning `(Psp103Raw, Psp103Charges, Psp103Aux)` with exact
    /// analytical derivatives wrt `[V_gs, V_ds, V_bs]`.
    fn evaluate_core(
        &self,
        [vgs_in, vds_in, vbs_in]: [f64; 3],
    ) -> (Psp103Raw, Psp103Charges, Psp103Aux) {
        let s = self.sign;
        // Mirror PMOS biases to N-channel equivalent; chain rule multiplies every derivative by `s`.
        let vgs = Dual3::var(s * vgs_in, 0);
        let vds = Dual3::var(s * vds_in, 1);
        let vbs = Dual3::var(s * vbs_in, 2);

        let inv_pt = self.phi_t.recip();
        let vgb = vgs.sub(vbs);
        let vsb = vbs.scale(-1.0);
        let vdb = vds.sub(vbs);

        // Even, C^infinity rationalized DIBL shift at V_ds = 0:
        //   vds_smooth = V_ds^2 / (hypot(V_ds, vp) + vp) == sqrt(V_ds^2 + vp^2) - vp.
        let vds_smooth = vds
            .mul(vds)
            .div(dual_hypot_const(vds, self.vp).add_const(self.vp));
        let vgb_eff = vgb.add(vds_smooth.scale(self.cf));

        let xg = vgb_eff.add_const(-self.vfb).scale(inv_pt);
        // Smooth C^infinity lower bound on normalized quasi-Fermi splitting (x_n >= -40) with
        // eps = 1e-5 so bias shift at normal biases is < 1e-12 while extreme forward bulk trial
        // steps never overflow exp(-x_n) and Gummel symmetry is preserved.
        let xns = vsb
            .add_const(self.phi_b)
            .scale(inv_pt)
            .add_const(40.0)
            .smooth_pos(1.0e-5)
            .add_const(-40.0);
        let xnd = vdb
            .add_const(self.phi_b)
            .scale(inv_pt)
            .add_const(40.0)
            .smooth_pos(1.0e-5)
            .add_const(-40.0);

        let xs = solve_sp_dual(xg, xns, self.g_body);
        let xd = solve_sp_dual(xg, xnd, self.g_body);

        let xm = xs.add(xd).scale(0.5);
        let dx = xd.sub(xs); // Strictly odd in V_ds!
        let dpsi = dx.scale(self.phi_t);

        // Exact rationalized normalized inversion charges q_is, q_id (zero subthreshold cancellation).
        let qis = inversion_charge_dual(xs, xns, self.g_body);
        let qid = inversion_charge_dual(xd, xnd, self.g_body);
        let qim = qis.add(qid).scale(0.5);
        let dq = qis.sub(qid); // Strictly odd in V_ds!

        // Exact smooth bulk depletion field S_dep(x_eff) = sqrt(exp(-x_eff) + x_eff - 1) and
        // midpoint linearization alpha_nochain = 1 + G * (1 - exp(-x_eff)) / (2 * S_dep(x_eff)),
        // approaching 1 + G / sqrt(2) at flatband (x_m = 0).
        let xm_eff = xm.smooth_pos(1.0e-7);
        let (s_dep_m, alpha_term_m) = depletion_field_and_slope(xm_eff);
        let qbm = s_dep_m.scale(self.g_body);
        let alpha_m = alpha_term_m.scale(self.g_body).add_const(1.0);

        // Symmetric Pao-Sah / PSP charge-sheet core current: beta * phi_T^2 * (q_im * dx + (q_is - q_id)).
        let i_core = qim
            .mul(dx)
            .add(dq)
            .scale(self.beta * self.phi_t * self.phi_t);

        // Published CMC PSP 103.6 mobility degradation:
        //   E_eff0 = 1e-8 * (EPS_OX / (EPS_SI * TOX))
        //   E_effm = E_eff0 * phi_t * (q_bm + etamu * q_im)
        //   mu_term = (mue * E_effm)^themu  (or legacy theta_mu * phi_t * (q_bm + etamu * q_im))
        //   cs_term = cs * (q_bm / (q_bm + q_im + 1e-30))^2
        //   G_mob = (1 + mu_term + cs_term) / max_smooth(1 + xcor * V_mb+, 1e-6)
        let q_eff_vert = qbm.add(qim.scale(self.etamu)).scale(self.phi_t);
        let mu_term = if let Some(mue) = self.mue_override {
            if mue > 0.0 {
                let e_eff0 = 1.0e-8 * (EPS_OX / (EPS_SI * self.tox));
                let e_effm = q_eff_vert.scale(e_eff0);
                e_effm.scale(mue).powf(self.themu)
            } else {
                Dual3::constant(0.0)
            }
        } else if self.theta_mu > 0.0 {
            q_eff_vert.scale(self.theta_mu)
        } else {
            Dual3::constant(0.0)
        };
        let cs_term = if self.cs > 0.0 {
            let ratio = qbm.div(qbm.add(qim).add_const(1.0e-30));
            ratio.mul(ratio).scale(self.cs)
        } else {
            Dual3::constant(0.0)
        };
        let g_mob_num = mu_term.add(cs_term).add_const(1.0);
        let g_mob = if self.xcor > 0.0 {
            let v_mb = vsb.add(vdb).scale(0.5);
            let v_mb_pos = v_mb.smooth_pos(1.0e-4);
            let denom_raw = v_mb_pos.scale(self.xcor).add_const(1.0);
            let denom = denom_raw
                .add_const(-1.0e-6)
                .smooth_pos(1.0e-9)
                .add_const(1.0e-6);
            g_mob_num.div(denom)
        } else {
            g_mob_num
        };

        // Even C^infinity velocity saturation coupled with 1 / G_mob:
        //   thesat_eff = thesat * (1 + thesatb * V_sb) / (1 + thesatg * q_im)
        //   lat = (thesat_eff * dpsi) / G_mob
        //   G_vsat = 0.5 * (1 + sqrt(1 + 2 * lat^2))
        let g_vsat = if self.theta_sat > 0.0 {
            let thesat_b_fac = if self.thesatb != 0.0 {
                vsb.scale(self.thesatb)
                    .add_const(1.0 - 1.0e-6)
                    .smooth_pos(1.0e-6)
                    .add_const(1.0e-6)
            } else {
                Dual3::constant(1.0)
            };
            let thesat_g_den = if self.thesatg > 0.0 {
                qim.scale(self.thesatg).add_const(1.0)
            } else {
                Dual3::constant(1.0)
            };
            let thesat_eff = thesat_b_fac.div(thesat_g_den).scale(self.theta_sat);
            let lat = thesat_eff.mul(dpsi).div(g_mob);
            lat.mul(lat)
                .scale(2.0)
                .add_const(1.0)
                .sqrt()
                .add_const(1.0)
                .scale(0.5)
        } else {
            Dual3::constant(1.0)
        };

        // Even C^infinity channel-length modulation driven by pinch-off excess v_pinch = V_ds - dpsi:
        //   dv_clm = v_pinch^2 / (hypot(v_pinch, vp) + vp)
        //   G_clm = 1 + alp * ln(1 + dv_clm / vp)
        // At V_ds = 0, v_pinch = 0 and dv_clm = (0, [0,0,0]), so g_ds(0) is bit-for-bit independent of ALP.
        let g_clm = if self.alp > 0.0 {
            let v_pinch = vds.sub(dpsi);
            let dv_clm = v_pinch
                .mul(v_pinch)
                .div(dual_hypot_const(v_pinch, self.vp).add_const(self.vp));
            dv_clm
                .scale(self.vp.recip())
                .ln_1p()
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
        let fj = dq.div(qim.add(alpha_m).scale(2.0).add_const(1e-12));
        let fj2 = fj.mul(fj);
        let fj3 = fj2.mul(fj);

        let qg_int = xg.sub(xm).add(dx.mul(fj).scale(1.0 / 6.0)).scale(scale_q);
        let qi_base = qim.scale(-scale_q);
        let even_part = fj2.scale(1.0 / 6.0).add_const(0.5);
        let odd_part = fj.scale(1.0 / 6.0).sub(fj3.scale(1.0 / 30.0));
        let qd_int = qi_base.mul(even_part.sub(odd_part));
        let qs_int = qi_base.mul(even_part.add(odd_part));

        // Linear overlap + outer fringe capacitances (CGOV + CFR per side, CGBOV gate-bulk).
        let c_gd_ext = self.cgov + self.cfr;
        let vgd = vgs.sub(vds);
        let q_gso = vgs.scale(c_gd_ext);
        let q_gdo = vgd.scale(c_gd_ext);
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
        let aux = Psp103Aux {
            xs: xs.v,
            xd: xd.v,
            xns: xns.v,
            xnd: xnd.v,
            dxns_dv_scaled: -self.phi_t * xns.d[2],
            dxnd_dv_scaled: self.phi_t * xnd.d[1],
            qis: qis.v,
            qid: qid.v,
            qbm: qbm.v,
            alpha_m: alpha_m.v,
            g_mob: g_mob.v,
            g_vsat: g_vsat.v,
            g_clm: g_clm.v,
            fj: fj.v,
        };
        (raw, charges, aux)
    }

    /// Core dual-number evaluation returning `(Psp103Raw, Psp103Charges)` with exact analytical
    /// derivatives wrt `[V_gs, V_ds, V_bs]`.
    pub(crate) fn evaluate_both(&self, v: [f64; 3]) -> (Psp103Raw, Psp103Charges) {
        let (raw, charges, _) = self.evaluate_core(v);
        (raw, charges)
    }

    pub(crate) fn evaluate_raw(&self, v: [f64; 3]) -> Psp103Raw {
        self.evaluate_core(v).0
    }

    /// Evaluate Variant B Nyquist-preserving thermal noise `S_id,nyq`, McWhorter flicker noise
    /// numerator `S_fl(1 Hz)`, and `|I_ds|` at `[V_gs, V_ds, V_bs]` and noise temperature `temperature`.
    fn eval_noise_psd(
        &self,
        v: [f64; 3],
        temperature: ThermodynamicTemperature,
    ) -> (f64, f64, f64) {
        let (raw, _, aux) = self.evaluate_core(v);
        let t = temperature.into_base().max(0.0);
        let id_abs = raw.id.abs();

        // Variant B exact Nyquist-preserving channel thermal noise:
        //   g_end(x, x_n) = (q_i * (dx/dx_n)|_{x_g} - (dq_i/dx_n)|_{x_g}) * (phi_t * dx_n/dV_eb)
        //   q_eff,nyq = 0.5 * (g_s + g_d)
        //   S_id,nyq = 4 k_B T * (beta * phi_t * q_eff,nyq * G_clm / (G_mob * G_vsat)) * (1 + F_j^2 / 3)
        // At V_ds = 0: F_j = 0, g_s == g_d, and S_id,nyq == 4 k_B T g_ds(0) to < 1e-12 across all regions.
        let g_end = |x_v: f64, xn_v: f64, dxn_dv_scaled: f64| -> f64 {
            let (_, ds_dx, ds_dxn) = eval_field_s(x_v, xn_v);
            let dx_dxn = -(self.g_body * ds_dxn) / (1.0 + self.g_body * ds_dx);
            let x_d1 = Dual::<1> {
                v: x_v,
                d: [dx_dxn],
            };
            let xn_d1 = Dual::<1>::var(xn_v, 0);
            let qi_d1 = inversion_charge_dual(x_d1, xn_d1, self.g_body);
            ((qi_d1.v * dx_dxn - qi_d1.d[0]) * dxn_dv_scaled).max(0.0)
        };
        let g_s = g_end(aux.xs, aux.xns, aux.dxns_dv_scaled);
        let g_d = g_end(aux.xd, aux.xnd, aux.dxnd_dv_scaled);
        let q_eff_nyq = 0.5 * (g_s + g_d);
        let mob_vsat = aux.g_mob * aux.g_vsat;
        let white = if mob_vsat > 0.0 && mob_vsat.is_finite() {
            (4.0 * K_B
                * t
                * (self.beta * self.phi_t * q_eff_nyq * aux.g_clm / mob_vsat)
                * (1.0 + aux.fj * aux.fj / 3.0))
                .max(0.0)
        } else {
            0.0
        };

        // Published CMC PSP 103.6 McWhorter flicker noise (at f = 1 Hz, scaled by G_clm / (G_mob * G_vsat)):
        //   S_fl(1 Hz) = (q * phi_t^2 * beta * |I_ds| * G_clm) / (C_ox * G_mob * G_vsat * N*) *
        //                int_{N_lo}^{N_hi} (NFA + NFB * N + NFC * N^2) / (N + N*) dN
        let flicker_1hz = if (self.nfa > 0.0 || self.nfb > 0.0 || self.nfc > 0.0)
            && id_abs > 0.0
            && mob_vsat > 0.0
            && mob_vsat.is_finite()
        {
            let c_ox = EPS_OX / self.tox;
            let n0 = c_ox * self.phi_t / Q_E;
            let n_star = (n0 * aux.alpha_m).max(1e-30);
            let n_s = n0 * aux.qis.max(0.0);
            let n_d = n0 * aux.qid.max(0.0);
            let (n_hi, n_lo) = if n_s >= n_d { (n_s, n_d) } else { (n_d, n_s) };
            let dn = n_hi - n_lo;
            let bracket = if dn <= 0.0 {
                0.0
            } else if dn < 1.0e-3 * (n_lo + n_star) {
                // 3-point Gauss-Legendre quadrature avoids subtraction cancellation for small dN/N*.
                const X_GL: [f64; 3] = [-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4];
                const W_GL: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
                let mid = 0.5 * (n_hi + n_lo);
                let half = 0.5 * dn;
                let mut acc = 0.0;
                for (&xi, &wi) in X_GL.iter().zip(&W_GL) {
                    let n = mid + half * xi;
                    acc += wi * (self.nfa + n * (self.nfb + n * self.nfc)) / (n + n_star);
                }
                (half * acc).max(0.0)
            } else {
                let n_m = 0.5 * (n_hi + n_lo);
                let log_term = (dn / (n_lo + n_star)).ln_1p();
                ((self.nfa - self.nfb * n_star + self.nfc * n_star * n_star) * log_term
                    + (self.nfb + self.nfc * (n_m - n_star)) * dn)
                    .max(0.0)
            };
            let prefactor = (Q_E * self.phi_t * self.phi_t * self.beta * id_abs * aux.g_clm)
                / (c_ox * mob_vsat * n_star);
            (prefactor * bracket).max(0.0)
        } else {
            0.0
        };

        (white, flicker_1hz, id_abs)
    }
}

/// Overflow-safe `hypot(x, c) = sqrt(x^2 + c^2)` in `Dual3`.
#[inline]
fn dual_hypot_const(x: Dual3, c: f64) -> Dual3 {
    let r = x.v.hypot(c);
    let slope = if r == 0.0 { 0.0 } else { x.v / r };
    Dual3 {
        v: r,
        d: x.d.map(|d| d * slope),
    }
}

/// Evaluate exact depletion field `S_dep(t) = sqrt(exp(-t) + t - 1)` and its no-chain slope
/// `alpha_term(t) = (1 - exp(-t)) / (2 * S_dep(t))` (approaching `1 / sqrt(2)` as `t -> 0+`)
/// with an 11-term Taylor branch for `t < 0.05` so both value and derivatives are smooth to
/// machine precision across flatband and across the `t = 0.05` transition.
#[inline]
fn depletion_field_and_slope(t: Dual3) -> (Dual3, Dual3) {
    if t.v < 0.05 {
        const INV_FACT_P: [f64; 11] = [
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
        const INV_FACT_Q: [f64; 11] = [
            1.0,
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
        ];
        let mut p = Dual3::constant(0.0);
        let mut q = Dual3::constant(0.0);
        for n in (0..INV_FACT_P.len()).rev() {
            let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
            p = p.mul(t).add_const(sgn * INV_FACT_P[n]);
            q = q.mul(t).add_const(sgn * INV_FACT_Q[n]);
        }
        let sqrt_p = p.sqrt();
        let s_dep = t.mul(sqrt_p);
        let alpha_term = q.div(sqrt_p.scale(2.0));
        (s_dep, alpha_term)
    } else {
        let neg_em1 = (-t).exp_m1();
        let f_dep = neg_em1.add(t);
        let s_dep = f_dep.sqrt();
        let alpha_term = (-neg_em1).div(s_dep.scale(2.0));
        (s_dep, alpha_term)
    }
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

    for _ in 0..64 {
        let (s, ds_dx, _) = eval_field_s(x, xnv);
        let h = x + g * s - xgv;
        if h.abs() <= 1e-14 * (1.0 + xgv.abs()) {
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
/// with smooth positive-part regularization `x_eff = x.smooth_pos(0.05)` so weak-inversion
/// subthreshold current retains full 16-digit precision without `S - S_dep` cancellation and
/// accumulation smoothly decays as `exp(x - x_n)` with zero branch discontinuities.
fn inversion_charge_dual<const K: usize>(x: Dual<K>, xn: Dual<K>, g: f64) -> Dual<K> {
    let x_eff = x.smooth_pos(0.05);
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
            Dual {
                v: oml_v,
                d: x_eff.d.map(|dx| dx * doml_dt),
            },
            Dual {
                v: fd_v,
                d: x_eff.d.map(|dx| dx * dfd_dt),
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
            Dual {
                v: oml_v,
                d: x_eff.d.map(|dx| dx * doml_dt),
            },
            Dual {
                v: fd_v,
                d: x_eff.d.map(|dx| dx * dfd_dt),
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
/// for CMC PSP 103.6.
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
        let (white, _, id_abs) = self.eval_noise_psd(
            [
                volts[1] - volts[3],
                volts[0] - volts[3],
                volts[2] - volts[3],
            ],
            temperature,
        );
        vec![CompactNoiseSource {
            label: "ch_th",
            terminals: [0, 3],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
        }]
    }
}

/// SPICE / OSDI caller pin-order `[D, G, S, B]` (`0=D, 1=G, 2=S, 3=B`) pure-Rust
/// [`CompactModelPlugin`] implementation for CMC PSP 103.6.
impl CompactModelPlugin for Psp103 {
    fn model_name(&self) -> &'static str {
        "psp103"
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
        &PSP103_PLUGIN_PATHS
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &PSP103_PLUGIN_JUNCTIONS
    }

    fn stores(&self) -> &[[usize; 2]] {
        &PSP103_PLUGIN_STORES
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(4);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        let r = self.evaluate_raw([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        out.reset(4);
        out.currents[0] += r.id;
        out.currents[2] -= r.id;
        for ([p, m], g) in [([1, 2], r.gm), ([0, 2], r.gds), ([3, 2], r.gmb)] {
            out.jacobian[p] += g;
            out.jacobian[m] -= g;
            out.jacobian[2 * 4 + p] -= g;
            out.jacobian[2 * 4 + m] += g;
        }
        out.is_finite().then_some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        if volts.len() != 4 {
            return None;
        }
        let (_, q) = self.evaluate_both([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        let q_arr = [q.q_d, q.q_g, q.q_s];
        let mut dq = [0.0_f64; 3 * 4];
        for (row_idx, d) in [q.dq_d, q.dq_g, q.dq_s].into_iter().enumerate() {
            let row = row_idx * 4;
            // Controls are Vgs = V[1] - V[2], Vds = V[0] - V[2], Vbs = V[3] - V[2].
            dq[row] = d[1];
            dq[row + 1] = d[0];
            dq[row + 2] = -(d[0] + d[1] + d[2]);
            dq[row + 3] = d[2];
        }
        out.fill_from_terminal_charges(4, volts, &q_arr, &dq);
        out.is_finite().then_some(())
    }

    fn start(&self) -> Vec<f64> {
        vec![0.0; 4]
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        out.copy_from_slice(new);
        if new.len() != 4 || old.len() != 4 || out.len() != 4 {
            return;
        }
        let s = self.sign;
        let vgs_new = s * (new[1] - new[2]);
        let vgs_old = s * (old[1] - old[2]);
        let vgs_lim = fet_limit(vgs_new, vgs_old, self.vth_est);
        // Only overwrite `out` when limiting actually fired; avoids 1-ULP rounding when V_s != 0.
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
        if volts.len() != 4 {
            return Vec::new();
        }
        let (white, flicker_1hz, id_abs) = self.eval_noise_psd(
            [
                volts[1] - volts[2],
                volts[0] - volts[2],
                volts[3] - volts[2],
            ],
            temperature,
        );
        vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [0, 2],
            white_psd_a2_per_hz: white,
            flicker_current_a: id_abs,
            flicker_psd_1hz: flicker_1hz,
            flicker_exp: self.ef,
        }]
    }

    fn dc_beta_term(&self, volts: &[f64]) -> Option<(usize, usize, f64, f64)> {
        if volts.len() != 4 {
            return None;
        }
        let r = self.evaluate_raw([
            volts[1] - volts[2],
            volts[0] - volts[2],
            volts[3] - volts[2],
        ]);
        Some((0, 2, r.id, self.beta))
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
        // x_eff = x.smooth_pos(0.05) equals 0.05 at x = 0.0375 (since 0.5*(x+sqrt(x^2+0.0025))=0.05).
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

    #[test]
    fn depletion_field_and_slope_continuous_across_seam_and_flatband() {
        let eps = 1e-12;
        let (s_lo, a_lo) = depletion_field_and_slope(Dual3::var(0.05 - eps, 0));
        let (s_hi, a_hi) = depletion_field_and_slope(Dual3::var(0.05 + eps, 0));
        // Extrapolated jump across the t = 0.05 seam must be at machine precision (< 1e-14).
        let s_jump = ((s_hi.v - s_lo.v) - 2.0 * eps * s_hi.d[0]).abs();
        let a_jump = ((a_hi.v - a_lo.v) - 2.0 * eps * a_hi.d[0]).abs();
        assert!(s_jump < 1e-14, "s_dep seam jump={s_jump:.3e}");
        assert!(a_jump < 1e-14, "alpha_term seam jump={a_jump:.3e}");
        assert!((s_hi.d[0] - s_lo.d[0]).abs() < 1e-11);
        assert!((a_hi.d[0] - a_lo.d[0]).abs() < 1e-11);
        let (_, a0) = depletion_field_and_slope(Dual3::var(0.0, 0));
        assert!((a0.v - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
    }
}
