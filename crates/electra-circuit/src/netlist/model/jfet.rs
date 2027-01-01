//! `NJF` and `PJF` cards, the JFET of SPICE after Shichman and Hodges.
//!
//! [`Jfet`](crate::semiconductor::Jfet) has a smooth law for other uses and no gate junctions.
use super::{Arguments, Card, Setting};
use crate::semiconductor::{
    ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, Mosfet, MosfetSpec, PerVolt,
    Polarity, SaturationLaw,
};
use crate::{Capacitance, Dimensionless, ElectricCurrent, ElectricPotential};

/// Parts of a JFET between its inner drain and source.
pub(in crate::netlist) struct JfetParts {
    /// The channel, which has the equations of a level 1 MOSFET with its bulk at the source.
    pub channel: Mosfet,
    /// Junctions from the gate to the source and to the drain.
    pub junctions: [DiodeModel; 2],
    /// Drain and source resistance in ohm.
    pub series: [f64; 2],
}

impl Card {
    /// The current is `BETA v² (1 + LAMBDA vds)` with `v = vgs - VTO` in saturation and
    /// `BETA vds (2 v - vds) (1 + LAMBDA vds)` below. Both types have a negative VTO.
    ///
    /// Defaults and laws of the temperature are those of ngspice: VTOTC stands before TCV and
    /// BETATCE before BEX, and the saturation current has no power of the temperature without XTI.
    pub(in crate::netlist) fn jfet(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<JfetParts, String> {
        self.level()?;
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let find = |name: &str| self.fields.find(&[name]);
        let get = |names: &[&str], default: f64| {
            let value = self.fields.find(names);
            value.map(|value| value.unwrap_or(default))
        };
        if get(&["b"], 1.)? != 1. {
            return Err("B other than 1 (a tail of the doping) is not supported".into());
        }
        // All of these have the noise of this channel.
        if !matches!(get(&["nlev"], 2.)?, 0. | 1. | 2.) {
            return Err("NLEV above 2 is not supported".into());
        }
        // Zero stands for the absence of a recombination and an ionization current, whose other
        // parameters then have no effect.
        for (size, shape) in [("isr", "nr"), ("alpha", "vk")] {
            if find(size)?.is_some_and(|size| size != 0.) {
                return Err(format!("{} is not supported", size.to_ascii_uppercase()));
            }
            find(shape)?;
        }
        let (temperature, reference) = (instance.temperature, self.reference(setting)?);
        let warmer = temperature.into_base() - reference.into_base();
        let ratio = temperature.into_base() / reference.into_base();
        let (rise, fall) = (find("vtotc")?, find("tcv")?.unwrap_or(0.));
        let threshold = get(&["vto", "vt0"], -2.)? + rise.unwrap_or(-fall) * warmer;
        let (growth, power) = (find("betatce")?, find("bex")?.unwrap_or(0.));
        let warm = match growth {
            Some(growth) => 1.01_f64.powf(growth * warmer),
            None => ratio.powf(power),
        };
        let spec = MosfetSpec {
            polarity,
            threshold: ElectricPotential::from_base(threshold),
            // The gain factor of a MOSFET is twice BETA.
            gain: ChannelGain::from_base(2. * get(&["beta"], 1e-4)? * warm * instance.scale),
            modulation: PerVolt::from_base(get(&["lambda"], 0.)?),
            body: ElectricPotential::from_base(0.),
            surface: ElectricPotential::from_base(0.6),
            transition: ElectricPotential::from_base(0.),
            junctions: [ElectricCurrent::from_base(0.); 2],
            // The laws above are those of a JFET, and the one of a MOSFET must not act.
            reference: temperature,
        };
        let channel = Mosfet::new(&spec, temperature);
        let channel = channel.ok_or("VTO, BETA, LAMBDA or the temperature is out of range")?;

        let emission = get(&["n"], 1.)?;
        let law = SaturationLaw {
            reference,
            gap: ElectricPotential::from_base(get(&["eg"], 1.11)?),
            // That of a diode is over N, and that of a JFET is not.
            exponent: Dimensionless::from_base(get(&["xti"], 0.)? * emission),
        };
        let junction = JunctionDiode::at_temperature(
            ElectricCurrent::from_base(get(&["is"], 1e-14)? * instance.scale),
            Dimensionless::from_base(emission),
            temperature,
            &law,
        )
        .ok_or("IS, N, EG, XTI or the temperature is out of range")?;
        let diode = |name: &str| {
            let layer = DepletionSpec {
                zero_bias: Capacitance::from_base(get(&[name], 0.)? * instance.scale),
                built_in: ElectricPotential::from_base(get(&["pb"], 1.)?),
                grading: Dimensionless::from_base(get(&["m"], 0.5)?),
                forward: Dimensionless::from_base(get(&["fc"], 0.5)?),
            };
            let layer = Depletion::at_temperature(&layer, temperature, reference);
            let layer = layer.ok_or("CGS, CGD, PB, M or FC is out of range")?;
            Ok::<_, String>(DiodeModel::new(junction.clone()).with_depletion(layer))
        };
        let junctions = [diode("cgs")?, diode("cgd")?];
        let series = [get(&["rd"], 0.)?, get(&["rs"], 0.)?].map(|ohms| ohms / instance.scale);
        if !series.iter().all(|ohms| ohms.is_finite() && *ohms >= 0.) {
            return Err("RD or RS is out of range".into());
        }
        self.finish()?;
        Ok(JfetParts {
            channel: channel.of_jfet(),
            junctions,
            series,
        })
    }
}
