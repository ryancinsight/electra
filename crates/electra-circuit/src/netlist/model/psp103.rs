//! Local PSP103 card. Electra BETN denotes beta in A/V². Multiply a CMC
//! mobility-times-aspect-ratio by oxide capacitance per area before import.
use super::*;
impl Card {
    pub(super) fn mosfet_psp103(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        let defaults = Psp103Spec::default();
        let length = args
            .fields
            .find(&["l"])?
            .or(find(&["l"])?)
            .unwrap_or(defaults.length.into_base());
        let width = args
            .fields
            .find(&["w"])?
            .or(find(&["w"])?)
            .unwrap_or(defaults.width.into_base());
        for name in ["ad", "as", "pd", "ps", "nrd", "nrs"] {
            let _ = args.fields.find(&[name])?;
        }
        args.fields.finish()?;
        if !(length.is_finite() && length > 0.0 && width.is_finite() && width > 0.0) {
            return Err("PSP103 W and L must be positive".into());
        }

        let polarity = match find(&["type"])? {
            Some(-1.0) => Polarity::P,
            Some(1.0) => Polarity::N,
            Some(_) => return Err("PSP103 TYPE must be +1 (NMOS) or -1 (PMOS)".into()),
            None => polarity,
        };
        let tox = get(&["tox", "toxo"], defaults.oxide_thickness.into_base())?;
        let neff = get(&["neff"], defaults.substrate_doping_m3)?;
        let vfb = get(&["vfb"], defaults.flatband.into_base())?;
        let cox_per_area = OXIDE * VACUUM_PERMITTIVITY.into_base() / tox;
        let betn = match find(&["betn"])? {
            Some(b) => b * instance.scale,
            None => {
                // Allow SPICE UO (cm^2/V-s) or KP (A/V^2) fallback when BETN is omitted.
                let kp = match find(&["kp"])? {
                    Some(k) => k,
                    None => get(&["uo", "u0"], 400.0)? * 1e-4 * cox_per_area,
                };
                kp * (width / length) * instance.scale
            }
        };
        let mue_opt = find(&["mue"])?;
        let mue = mue_opt.unwrap_or(defaults.mobility_reduction.into_base());
        let themu_opt = find(&["themu"])?;
        let params = Psp103CmcParams::for_polarity(polarity);
        let etamu = get(&["etamu"], params.etamu)?;
        let cs = get(&["cs"], 0.0)?;
        let xcor = get(&["xcor"], 0.0)?;
        let thesat = get(&["thesat"], defaults.velocity_saturation.into_base())?;
        let thesatb = get(&["thesatb"], 0.0)?;
        let thesatg = get(&["thesatg"], 0.0)?;
        let alp = get(&["alp"], defaults.channel_length_modulation.into_base())?;
        let vp = get(&["vp"], defaults.clm_voltage.into_base())?;
        let cf = get(&["cf"], defaults.dibl.into_base())?;
        let cgov = get(&["cgov"], defaults.overlap_capacitance.into_base())? * instance.scale;
        let cfr = get(&["cfr"], 0.0)? * instance.scale;
        let cgbov = get(&["cgbov"], defaults.gate_bulk_overlap.into_base())? * instance.scale;
        let rd = get(&["rd"], 0.0)? / instance.scale;
        let rs = get(&["rs"], 0.0)? / instance.scale;
        let rg = get(&["rg"], 0.0)? / instance.scale;
        let rb = get(&["rb"], 0.0)? / instance.scale;
        let nfa = get(&["nfa"], 0.0)? / instance.scale;
        let nfb = get(&["nfb"], 0.0)? / instance.scale;
        let nfc = get(&["nfc"], 0.0)? / instance.scale;
        let ef = get(&["ef"], 1.0)?;
        let stvfb = get(&["stvfb"], defaults.vfb_temp_coeff.into_base())?;
        let stbet = get(&["stbet"], defaults.mobility_temp_exp.into_base())?;
        let stmue = get(&["stmue"], 0.0)?;
        let stthemu = get(&["stthemu"], 0.0)?;
        let stcs = get(&["stcs"], 0.0)?;
        let stxcor = get(&["stxcor"], 0.0)?;
        let stthesat = get(&["stthesat"], 0.0)?;
        let strd = get(&["strd"], 0.0)?;
        let strs = get(&["strs"], 0.0)?;
        let strg = get(&["strg"], 0.0)?;
        let tnom = self.reference(setting)?;

        let spec = Psp103Spec {
            polarity,
            length: Length::from_base(length),
            width: Length::from_base(width * instance.scale),
            oxide_thickness: Length::from_base(tox),
            flatband: ElectricPotential::from_base(vfb),
            substrate_doping_m3: neff,
            gain_factor: ChannelGain::from_base(betn),
            mobility_reduction: PerVolt::from_base(mue),
            velocity_saturation: PerVolt::from_base(thesat),
            channel_length_modulation: Dimensionless::from_base(alp),
            clm_voltage: ElectricPotential::from_base(vp),
            dibl: Dimensionless::from_base(cf),
            overlap_capacitance: Capacitance::from_base(cgov),
            gate_bulk_overlap: Capacitance::from_base(cgbov),
            drain_resistance: ElectricalImpedance::from_base(rd),
            source_resistance: ElectricalImpedance::from_base(rs),
            gate_resistance: ElectricalImpedance::from_base(rg),
            bulk_resistance: ElectricalImpedance::from_base(rb),
            vfb_temp_coeff: VoltPerKelvin::from_base(stvfb),
            mobility_temp_exp: Dimensionless::from_base(stbet),
            reference_temp: tnom,
        };
        let mut cmc = params
            .with_etamu(etamu)
            .with_cs(cs)
            .with_xcor(xcor)
            .with_thesatb(thesatb)
            .with_thesatg(thesatg)
            .with_flicker_noise(nfa, nfb, nfc, ef)
            .with_cfr(cfr)
            .with_stmue(stmue)
            .with_stthemu(stthemu)
            .with_stcs(stcs)
            .with_stxcor(stxcor)
            .with_stthesat(stthesat)
            .with_series_temp_exponents(strd, strs, strg);
        if mue_opt.is_some() || themu_opt.is_some() {
            cmc = cmc.with_mue_override(mue);
        }
        if let Some(themu) = themu_opt {
            cmc = cmc.with_themu(themu);
        }
        self.finish()?;
        let model = Psp103::new_with_cmc(&spec, &cmc, instance.temperature)
            .ok_or("a LEVEL=103 PSP103 parameter is out of range")?;
        // RD/RS/RG/RB are stamped internally by `NonlinearCircuit::psp103_mosfet` via `net.lead`,
        // so return `[0.0, 0.0]` for deck-level series resistors to avoid double-counting.
        Ok((
            MosfetParts {
                model: MosfetModel::Psp103(model),
                series: [0.0, 0.0],
            },
            None,
        ))
    }
}
