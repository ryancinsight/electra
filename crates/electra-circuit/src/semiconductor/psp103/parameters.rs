use super::*;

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
    /// Zero-field gain factor `β = μ_0 C_ox W / L > 0` (`A/V²`).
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
    /// Build rejects a temperature-scaled factor for which 1 + XCOR·Vsbx
    /// can cross zero under forward body bias.
    pub xcor: f64,
    /// Bulk-bias dependence of velocity saturation `-0.5 <= THESATB <= 1` (`1/V`, default `0.0`).
    pub thesatb: f64,
    /// Gate-bias dependence of velocity saturation `THESATG >= -0.5` (1/V, default `0.0`).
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
    /// Default field weight for a given channel (PSP 103.6, FETA = 1).
    /// A caller-supplied parameter bundle always keeps its explicit ETAMU.
    #[must_use]
    pub fn for_polarity(polarity: Polarity) -> Self {
        Self {
            etamu: match polarity {
                Polarity::N => 0.5,
                Polarity::P => 1. / 3.,
            },
            ..Self::default()
        }
    }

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

    /// Set bulk-bias velocity saturation coefficient `-0.5 <= THESATB <= 1` (`1/V`).
    #[must_use]
    pub fn with_thesatb(mut self, thesatb: f64) -> Self {
        self.thesatb = thesatb;
        self
    }

    /// Set gate-bias velocity saturation coefficient `THESATG >= -0.5`.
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
