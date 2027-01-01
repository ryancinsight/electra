//! `NJF` and `PJF` cards, the JFET of SPICE after Shichman and Hodges.
use super::{Arguments, Card, Kind, Setting};
use crate::ElectricCurrent;
use crate::ElectricPotential;
use crate::netlist::expr::Params;
use crate::semiconductor::{ChannelGain, DiodeModel, Mosfet, MosfetSpec, PerVolt, Polarity};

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
    pub(in crate::netlist) fn jfet(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<JfetParts, String> {
        self.level()?;
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let get = |name: &str, default: f64| {
            let value = self.fields.find(&[name]);
            value.map(|value| value.unwrap_or(default))
        };
        if get("b", 1.)? != 1. {
            return Err(
                "B other than 1 (the doping tail of Parker and Skellern) is not supported".into(),
            );
        }
        let reference = self.reference(setting)?;
        let warmer = instance.temperature.into_base() - reference.into_base();
        let ratio = instance.temperature.into_base() / reference.into_base();
        let threshold = get("vto", -2.)? + get("vtotc", 0.)? * warmer - get("tcv", 0.)? * warmer;
        let warm = 1.01_f64.powf(get("betatce", 0.)? * warmer) * ratio.powf(get("bex", 0.)?);
        let spec = MosfetSpec {
            polarity,
            threshold: ElectricPotential::from_base(threshold),
            // The gain factor of a MOSFET is twice BETA.
            gain: ChannelGain::from_base(2. * get("beta", 1e-4)? * warm * instance.scale),
            modulation: PerVolt::from_base(get("lambda", 0.)?),
            body: ElectricPotential::from_base(0.),
            surface: ElectricPotential::from_base(0.6),
            transition: ElectricPotential::from_base(0.),
            junctions: [ElectricCurrent::from_base(0.); 2],
            // The laws above are those of a JFET, and the one of a MOSFET must not act.
            reference: instance.temperature,
        };
        let channel = Mosfet::new(&spec, instance.temperature);
        let channel = channel.ok_or("VTO, BETA, LAMBDA or the temperature is out of range")?;
        let common = format!(
            "junction D(IS={:e} N={:e} XTI={:e} EG={:e} VJ={:e} M=0.5 FC={:e} TNOM={:e}",
            get("is", 1e-14)?,
            get("n", 1.)?,
            get("xti", 3.)?,
            get("eg", 1.11)?,
            get("pb", 1.)?,
            get("fc", 0.5)?,
            reference.into_base() - super::CELSIUS_OFFSET,
        );
        let params = Params::default();
        let junction = |farads: f64| {
            let card = format!("{common} CJO={farads:e})");
            let (_, card) = Card::read(&card, &params, String::new())?;
            let celsius = instance.temperature.into_base() - super::CELSIUS_OFFSET;
            let size = [format!("{:e}", instance.scale), format!("TEMP={celsius:e}")];
            let size = Arguments::read(&[&size[0], &size[1]], Kind::Diode, &params)?;
            card.diode(&size, setting)
        };
        let junctions = [junction(get("cgs", 0.)?)?, junction(get("cgd", 0.)?)?];
        let series = [get("rd", 0.)?, get("rs", 0.)?].map(|ohms| ohms / instance.scale);
        if !series.iter().all(|ohms| ohms.is_finite() && *ohms >= 0.) {
            return Err("RD or RS is out of range".into());
        }
        self.finish()?;
        Ok(JfetParts {
            channel,
            junctions,
            series,
        })
    }
}
