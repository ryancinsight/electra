//! `.model` cards of diodes, bipolar and level 1 MOS transistors.
//!
//! A parameter is either used, or known to have no part in any analysis here, or refused by
//! name. A parameter that only stores charge is refused by the analyses that need it.
use super::expr::Params;
use crate::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, Mosfet,
    MosfetSpec, PerVolt, Polarity, SaturationLaw, ThermodynamicTemperature,
};
use crate::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time,
};
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use std::cell::RefCell;

const CELSIUS_OFFSET: f64 = 273.15;
/// Relative permittivity of the gate oxide.
const OXIDE: f64 = 3.9;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Diode,
    Bipolar(Polarity),
    Mosfet(Polarity),
}

/// Parameters of the noise model and the ratings and names that vendors add.
const INERT: [&str; 13] = [
    "kf", "af", "mfg", "type", "iave", "vpk", "vrev", "irms", "vceo", "icrating", "vds", "ron",
    "qg",
];

/// Assignments `name=value` of a card. Each must be read before [`Fields::finish`].
pub(super) struct Fields {
    entries: Vec<(String, f64)>,
    read: RefCell<Vec<bool>>,
}

impl Fields {
    pub fn new<'w>(
        words: impl Iterator<Item = &'w str>,
        params: &Params<'_>,
    ) -> Result<Self, String> {
        let mut entries: Vec<(String, f64)> = Vec::new();
        for word in words {
            let (name, value) = word
                .split_once('=')
                .filter(|(name, value)| !name.is_empty() && !value.is_empty())
                .ok_or_else(|| format!("expected name=value, got '{word}'"))?;
            let name = name.to_ascii_lowercase();
            if entries.iter().any(|(known, _)| *known == name) {
                return Err(format!("duplicate parameter '{name}'"));
            }
            let value = params.eval_token(value);
            let value = value.map_err(|e| format!("{name}: {e}"))?;
            entries.push((name, value));
        }
        let read = RefCell::new(vec![false; entries.len()]);
        Ok(Self { entries, read })
    }

    /// Value under any of its names, of which a card may give one.
    fn find(&self, names: &[&str]) -> Result<Option<f64>, String> {
        let mut found = None;
        for (at, (name, value)) in self.entries.iter().enumerate() {
            if names.contains(&name.as_str()) {
                self.read.borrow_mut()[at] = true;
                if found.replace(*value).is_some() {
                    return Err(format!("'{name}' is given under two names"));
                }
            }
        }
        Ok(found)
    }

    /// Refuse what no one has read, because its effect would be missing from the result.
    fn finish(&self) -> Result<(), String> {
        let read = self.read.borrow();
        let left = self
            .entries
            .iter()
            .zip(read.iter())
            .find(|(_, read)| !**read);
        left.map_or(Ok(()), |((name, _), _)| {
            Err(format!("parameter '{name}' is not supported"))
        })
    }
}

/// Words of a device card after its model.
pub(super) struct Arguments {
    /// An area that stands without a name.
    area: Option<f64>,
    fields: Fields,
}

impl Arguments {
    /// Read the words with the parameters of the scope of the device.
    pub fn read(words: &[&str], kind: Kind, params: &Params<'_>) -> Result<Self, String> {
        // `off` only guides the first guess of a solver, which finds the same operating point
        // without it.
        let mut words = words.iter().copied();
        let mut words = words
            .by_ref()
            .filter(|w| !w.eq_ignore_ascii_case("off"))
            .peekable();
        let bare = !matches!(kind, Kind::Mosfet(_));
        let area = words.next_if(|word| bare && !word.contains('='));
        Ok(Self {
            area: area.map(|token| params.eval_token(token)).transpose()?,
            fields: Fields::new(words, params)?,
        })
    }
}

/// An unread `.model` card.
pub(super) struct Card {
    pub kind: Kind,
    /// Line of the deck or of an included file.
    place: String,
    fields: Fields,
}

/// Conditions that an instance card and the deck give to a model.
pub(super) struct Setting {
    /// Temperature of the deck and the reference of models that state none, in kelvin.
    pub kelvin: [f64; 2],
}

/// Temperature, area and number of parts in parallel of an instance.
struct Instance {
    temperature: ThermodynamicTemperature,
    /// Area times the number of parts.
    scale: f64,
    parallel: f64,
}

impl Setting {
    /// Read the common fields of an instance.
    fn instance(&self, Arguments { area, fields }: &Arguments) -> Result<Instance, String> {
        let get = |names: &[&str]| fields.find(names);
        let bare = *area;
        let named = get(&["area"])?;
        if bare.is_some() && named.is_some() {
            return Err("the area is given twice".into());
        }
        let parallel = get(&["m"])?.unwrap_or(1.);
        let scale = bare.or(named).unwrap_or(1.) * parallel;
        if !(scale.is_finite() && scale > 0. && parallel > 0.) {
            return Err("area and M must be positive".into());
        }
        let kelvin = match (get(&["temp"])?, get(&["dtemp"])?) {
            (Some(_), Some(_)) => return Err("give TEMP or DTEMP".into()),
            (Some(celsius), None) => celsius + CELSIUS_OFFSET,
            (None, rise) => self.kelvin[0] + rise.unwrap_or(0.),
        };
        Ok(Instance {
            temperature: ThermodynamicTemperature::from_base(kelvin),
            scale,
            parallel,
        })
    }
}

/// Transistor of a level 1 card with the resistances that lie outside its model.
pub(super) struct MosfetParts {
    pub model: Mosfet,
    /// Drain and source resistance in ohm.
    pub series: [f64; 2],
}

/// Name of a parameter whose charge the model leaves out, so that only DC results hold.
pub(super) type Uncharged = Option<&'static str>;

impl Card {
    /// Read `name kind(field=value ...)`, with or without parentheses and commas.
    pub fn read(rest: &str, params: &Params<'_>, place: String) -> Result<(String, Self), String> {
        let text = rest.replace(['(', ')', ','], " ");
        let mut words = text.split_whitespace();
        let name = words.next().ok_or("expected a model name")?;
        let kind = words.next().ok_or("expected a model type")?;
        let kind = match kind.to_ascii_lowercase().as_str() {
            "d" => Kind::Diode,
            "npn" => Kind::Bipolar(Polarity::N),
            "pnp" => Kind::Bipolar(Polarity::P),
            "nmos" => Kind::Mosfet(Polarity::N),
            "pmos" => Kind::Mosfet(Polarity::P),
            _ => return Err(format!("model type '{kind}' is not supported")),
        };
        let fields = Fields::new(words, params)?;
        let card = Self {
            kind,
            place,
            fields,
        };
        Ok((name.to_ascii_lowercase(), card))
    }

    fn finish(&self) -> Result<(), String> {
        let left = self.fields.finish();
        left.map_err(|e| format!("model at {}: {e}", self.place))
    }

    /// Mark the parameters without an effect as read, and refuse another model level.
    fn level(&self) -> Result<(), String> {
        for (at, (name, _)) in self.fields.entries.iter().enumerate() {
            if INERT.contains(&name.as_str()) {
                self.fields.read.borrow_mut()[at] = true;
            }
        }
        match self.fields.find(&["level"])? {
            Some(level) if level != 1. => Err(format!("LEVEL={level} is not supported")),
            _ => Ok(()),
        }
    }

    /// First of the parameters that is not zero.
    fn charge(&self, names: &[&'static str]) -> Result<Uncharged, String> {
        let mut first = None;
        for name in names {
            if self.fields.find(&[name])?.is_some_and(|v| v != 0.) {
                first = first.or(Some(*name));
            }
        }
        Ok(first)
    }

    fn reference(&self, setting: &Setting) -> Result<ThermodynamicTemperature, String> {
        let celsius = self.fields.find(&["tnom", "tref"])?;
        let kelvin = celsius.map_or(setting.kelvin[1], |celsius| celsius + CELSIUS_OFFSET);
        Ok(ThermodynamicTemperature::from_base(kelvin))
    }

    /// Optional flicker (`1/f`) noise parameters `(KF, AF)` when `KF > 0`.
    pub fn flicker(&self) -> Result<Option<(f64, f64)>, String> {
        let kf = self.fields.find(&["kf"])?;
        let af = self.fields.find(&["af"])?.unwrap_or(1.);
        if let Some(k) = kf {
            if !(k.is_finite() && k >= 0. && af.is_finite()) {
                return Err("invalid flicker noise parameters KF/AF".into());
            }
            Ok((k > 0.).then_some((k, af)))
        } else {
            Ok(None)
        }
    }

    pub fn diode(&self, args: &Arguments, setting: &Setting) -> Result<DiodeModel, String> {
        self.level()?;
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let (scale, temperature) = (instance.scale, instance.temperature);
        let get = |names: &[&str], default: f64| {
            let value = self.fields.find(names);
            value.map(|value| value.unwrap_or(default))
        };
        let reference = self.reference(setting)?;
        let law = SaturationLaw {
            reference,
            gap: ElectricPotential::from_base(get(&["eg"], 1.11)?),
            exponent: Dimensionless::from_base(get(&["xti"], 3.)?),
        };
        let emission = get(&["n"], 1.)?;
        let mut junction = JunctionDiode::at_temperature(
            ElectricCurrent::from_base(get(&["is", "js"], 1e-14)? * scale),
            Dimensionless::from_base(emission),
            temperature,
            &law,
        )
        .ok_or("IS, N, EG, XTI or the temperature is out of range")?;
        let (current, slope) = (get(&["ibv"], 1e-3)?, get(&["nbv"], emission)?);
        // SPICE reads zero as the absence of these effects of the diode. Others are refused.
        for name in ["ikf", "ik", "ikr", "isr"] {
            if self
                .fields
                .entries
                .iter()
                .any(|(known, value)| known == name && *value == 0.)
            {
                self.fields.find(&[name])?;
            }
        }
        if let Some(voltage) = self.fields.find(&["bv"])? {
            // As in ngspice, IBV belongs to a part of any area, and holds the leakage of the
            // junction multiplied by BV over the thermal voltage. What is left at BV is the
            // current of the breakdown, which is at least the saturation current.
            let leakage = junction.saturation().into_base();
            let thermal = junction.thermal_voltage().into_base();
            let ratio = (current * instance.parallel / leakage).max(voltage / thermal);
            let mut share = 1. + ratio;
            for _ in 0..25 {
                share = 1. + ratio - (voltage - slope * thermal * share.ln()) / thermal;
            }
            if ratio * thermal <= voltage {
                share = 1.;
            }
            junction = junction
                .with_breakdown(
                    ElectricPotential::from_base(voltage),
                    ElectricCurrent::from_base(leakage * share),
                    Dimensionless::from_base(slope),
                )
                .ok_or("BV, IBV or NBV is out of range")?;
        }
        let layer = Depletion::at_temperature(
            &DepletionSpec {
                zero_bias: Capacitance::from_base(get(&["cjo", "cj0", "cj"], 0.)? * scale),
                built_in: ElectricPotential::from_base(get(&["vj", "pb"], 1.)?),
                grading: Dimensionless::from_base(get(&["m", "mj"], 0.5)?),
                forward: Dimensionless::from_base(get(&["fc"], 0.5)?),
            },
            temperature,
            reference,
        )
        .ok_or("CJO, VJ, M or FC is out of range")?;
        let model = DiodeModel::new(junction)
            .with_series(ElectricalImpedance::from_base(get(&["rs"], 0.)? / scale))
            .ok_or("RS is out of range")?
            .with_depletion(layer)
            .with_transit(Time::from_base(get(&["tt"], 0.)?))
            .ok_or("TT is out of range")?;
        self.finish()?;
        Ok(model)
    }

    pub fn bipolar(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(Bipolar, Uncharged), String> {
        self.level()?;
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let scale = instance.scale;
        let get = |names: &[&str], default: f64| {
            let value = self.fields.find(names);
            value.map(|value| value.unwrap_or(default))
        };
        // SPICE reads zero as the absence of these effects.
        let limit = |names: &[&str]| {
            get(names, 0.).map(|value| if value == 0. { f64::INFINITY } else { value })
        };
        let num = Dimensionless::from_base;
        let amp = |value: f64| ElectricCurrent::from_base(value * scale);
        let volt = ElectricPotential::from_base;
        let ohm = |value: f64| ElectricalImpedance::from_base(value / scale);
        let farad = |value: f64| Capacitance::from_base(value * scale);
        let forward = num(get(&["fc"], 0.5)?);
        let base = get(&["rb"], 0.)?;
        let spec = BipolarSpec {
            polarity,
            saturation: amp(get(&["is"], 1e-16)?),
            gain: [num(get(&["bf"], 100.)?), num(get(&["br"], 1.)?)],
            emission: [num(get(&["nf"], 1.)?), num(get(&["nr"], 1.)?)],
            early: [volt(limit(&["vaf", "va"])?), volt(limit(&["var", "vb"])?)],
            knee: [amp(limit(&["ikf", "ik"])?), amp(limit(&["ikr"])?)],
            roll_off: num(get(&["nkf", "nk"], 0.5)?),
            leakage: [amp(get(&["ise"], 0.)?), amp(get(&["isc"], 0.)?)],
            leakage_emission: [num(get(&["ne"], 1.5)?), num(get(&["nc"], 2.)?)],
            base_resistance: [ohm(base), ohm(get(&["rbm"], base)?)],
            crowding: amp(limit(&["irb"])?),
            emitter_resistance: ohm(get(&["re"], 0.)?),
            collector_resistance: ohm(get(&["rc"], 0.)?),
            depletion: [
                DepletionSpec {
                    zero_bias: farad(get(&["cje"], 0.)?),
                    built_in: volt(get(&["vje", "pe"], 0.75)?),
                    grading: num(get(&["mje", "me"], 0.33)?),
                    forward,
                },
                DepletionSpec {
                    zero_bias: farad(get(&["cjc"], 0.)?),
                    built_in: volt(get(&["vjc", "pc"], 0.75)?),
                    grading: num(get(&["mjc", "mc"], 0.33)?),
                    forward,
                },
            ],
            inner_collector: num(get(&["xcjc"], 1.)?),
            transit: [
                Time::from_base(get(&["tf"], 0.)?),
                Time::from_base(get(&["tr"], 0.)?),
            ],
            transit_growth: num(get(&["xtf"], 0.)?),
            transit_voltage: volt(limit(&["vtf"])?),
            transit_current: amp(get(&["itf"], 0.)?),
            gain_exponent: num(get(&["xtb"], 0.)?),
            law: SaturationLaw {
                reference: self.reference(setting)?,
                gap: volt(get(&["eg"], 1.11)?),
                exponent: num(get(&["xti"], 3.)?),
            },
        };
        let uncharged = self.charge(&["cjs", "ccs", "ptf"])?;
        // The shape of a substrate capacitance has no effect of its own.
        for names in [["vjs", "ps"], ["mjs", "ms"]] {
            self.fields.find(&names)?;
        }
        self.finish()?;
        let model =
            Bipolar::new(&spec, instance.temperature).ok_or("a parameter is out of range")?;
        Ok((model, uncharged))
    }

    pub fn mosfet(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
        self.level()?;
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        let fields = &args.fields;
        let size = |name: &str| {
            let model = get(&[name], 1e-4)?;
            let value = fields.find(&[name])?.unwrap_or(model);
            Ok::<_, String>(value)
        };
        let (width, length) = (size("w")?, size("l")? - 2. * get(&["ld"], 0.)?);
        if !(width.is_finite() && width > 0. && length.is_finite() && length > 0.) {
            return Err("W and the effective L must be positive".into());
        }
        let own = |name: &str, default: f64| fields.find(&[name]).map(|v| v.unwrap_or(default));
        let areas = [own("as", 0.)?, own("ad", 0.)?];
        // As in ngspice, a part without a statement has one square at each end.
        let squares = [own("nrd", 1.)?, own("nrs", 1.)?];
        // The perimeters scale only a sidewall capacitance, which is refused below.
        for name in ["pd", "ps"] {
            own(name, 0.)?;
        }
        fields.finish()?;

        let oxide = get(&["tox"], 0.)?;
        let mobility = get(&["uo", "u0"], 600.)?;
        let gain = match find(&["kp"])? {
            Some(gain) => gain,
            // The mobility is in cm²/(V s).
            None if oxide > 0. => mobility * 1e-4 * OXIDE * VACUUM_PERMITTIVITY.into_base() / oxide,
            None => 2e-5,
        };
        let (threshold, body, surface) =
            (find(&["vto", "vt0"])?, find(&["gamma"])?, find(&["phi"])?);
        let doping = find(&["nsub"])?;
        for name in ["nss", "tpg"] {
            find(&[name])?;
        }
        if doping.is_some() && oxide > 0. && [threshold, body, surface].contains(&None) {
            return Err("NSUB with TOX needs VTO, GAMMA and PHI, which are not derived".into());
        }
        let threshold = threshold.unwrap_or(0.);
        let body = body.unwrap_or(0.);
        if body < 0. {
            return Err("GAMMA is negative".into());
        }
        let current = get(&["is"], 1e-14)?;
        let density = get(&["js"], 0.)?;
        // SPICE takes the density only if it and both areas are given.
        let junctions = if density != 0. && areas.iter().all(|area| *area != 0.) {
            areas.map(|area| density * area)
        } else {
            [current; 2]
        };
        let sheet = get(&["rsh"], 0.)?;
        let mut series = [find(&["rd"])?, find(&["rs"])?];
        for (resistance, squares) in series.iter_mut().zip(squares) {
            // A stated resistance has precedence over the sheet resistance.
            *resistance = Some(resistance.unwrap_or(sheet * squares) / instance.scale);
        }
        let series = series.map(Option::unwrap_or_default);
        if !series.iter().all(|r| r.is_finite() && *r >= 0.) {
            return Err("RD, RS or RSH is out of range".into());
        }
        let spec = MosfetSpec {
            polarity,
            // The specification takes the mirror image of a P-channel part.
            threshold: ElectricPotential::from_base(match polarity {
                Polarity::N => threshold,
                Polarity::P => -threshold,
            }),
            gain: ChannelGain::from_base(gain * width / length * instance.scale),
            modulation: PerVolt::from_base(get(&["lambda"], 0.)?),
            body: ElectricPotential::from_base(body * body),
            surface: ElectricPotential::from_base(surface.unwrap_or(0.6)),
            transition: ElectricPotential::from_base(0.),
            junctions: junctions.map(|i| ElectricCurrent::from_base(i * instance.scale)),
            reference: self.reference(setting)?,
        };
        let charges = ["tox", "cgso", "cgdo", "cgbo", "cbd", "cbs", "cj", "cjsw"];
        let uncharged = self.charge(&charges)?;
        for name in ["pb", "mj", "mjsw", "fc"] {
            find(&[name])?;
        }
        self.finish()?;
        let model =
            Mosfet::new(&spec, instance.temperature).ok_or("a parameter is out of range")?;
        Ok((MosfetParts { model, series }, uncharged))
    }
}
