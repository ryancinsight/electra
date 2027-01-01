use super::*;

impl Psp103 {
    /// Validate and construct a PSP 103 compact model at operating temperature `temperature`.
    /// Returns `None` if any physical parameter or temperature is non-finite or out of range.
    #[must_use]
    pub fn new(spec: &Psp103Spec, temperature: ThermodynamicTemperature) -> Option<Self> {
        Self::new_with_cmc(
            spec,
            &Psp103CmcParams::for_polarity(spec.polarity),
            temperature,
        )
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
            && (-0.5..=1.0).contains(&cmc.thesatb)
            && cmc.thesatg.is_finite()
            && cmc.thesatg >= -0.5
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
        // PSP 103.6, Eqs. 4.9–12. Substitute the intrinsic density into
        // 2 Vt ln(Neff/ni) before evaluation to avoid exp(-Eg/(2 Vt)) underflow.
        let eg = 1.179 - t * (9.025e-5 + 3.05e-7 * t);
        let mass = (1.045 + 4.5e-4 * t) * (0.523 + t * (1.4e-3 - 1.48e-6 * t));
        let factor = (mass * (t / 300.).powi(2)).max(1e-3);
        let classical = eg + 2. * phi_t * ((neff * 4.0e-26).ln() - 0.75 * factor.ln());
        if !classical.is_finite() {
            return None;
        }
        let phi_b = classical.max(0.05);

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
        // With δ=.05φ and c(y)=(y−hypot(y,δ))/2 < y, the conditioned
        // body voltage exceeds −.95φ + c(.925φ) +
        // [hypot(Vds,δ)−hypot(Vds,.1)+.1]/2. The bracket is bounded
        // below by min(δ,.1) by the reverse triangle inequality.
        // Reject cards whose temperature-scaled mobility or active body
        // law can reach a pole or change sign during a Newton trial.
        let delta = 0.05 * phi_b;
        let origin = 0.95 * phi_b - 0.5 * delta;
        let limit = 0.95 * phi_b + 0.5 * (origin.hypot(delta) - origin - delta.min(0.1));
        if xcor * limit >= 1.
            || (theta_sat_nom > 0. && cmc.thesatg != 0. && cmc.thesatb.abs() * limit >= 1.)
        {
            return None;
        }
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
        if !(positive(model.phi_t)
            && model.phi_b.is_finite()
            && model.beta.is_finite()
            && model.beta > 0.0
            && model.g_body.is_finite()
            && model.g_body > 0.0
            && positive(model.cox_tot)
            && model.vfb.is_finite()
            && model.vth_est.is_finite()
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
        let (_, _, aux) =
            self.evaluate_core::<true>([vgs.into_base(), vds.into_base(), vbs.into_base()]);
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
}
