use super::*;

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

    /// Set bulk-bias velocity saturation coefficient `-0.5 <= THESATB <= 1` (`1/V`).
    #[must_use]
    pub fn with_thesatb(mut self, thesatb: f64) -> Self {
        self.cmc.thesatb = thesatb;
        self
    }

    /// Set gate-bias velocity saturation coefficient `THESATG >= -0.5`.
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
    /// Start a fluent [`Psp103Builder`] with [`Psp103CmcParams::for_polarity`].
    #[must_use]
    pub fn cmc_builder(self) -> Psp103Builder {
        Psp103Builder {
            spec: self,
            cmc: Psp103CmcParams::for_polarity(self.polarity),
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
