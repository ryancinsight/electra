//! `.model` cards of diodes, bipolar, level 1 MOS, and level 55 EKV 2.6 (+ Cryo-CMOS) MOS transistors.
//!
//! A parameter is either used, or known to have no part in any analysis here, or refused by
//! name. A parameter that only stores charge is refused by the analyses that need it.
use super::expr::Params;
use crate::analysis::mna::nonlinear::{
    CapacitancePerLength, ConductancePerLength, InductancePerLength, LossyLineSpec,
    ResistancePerLength,
};
use crate::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, CryoCmosParams, Depletion, DepletionSpec, DiodeModel,
    EkvMosfet, EkvSpec, JunctionDiode, Mosfet, MosfetSpec, PerVolt, Polarity, PowerMosfet,
    PowerMosfetSpec, Psp103, Psp103Spec, SaturationLaw, ThermodynamicTemperature, VoltPerKelvin,
};
use crate::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time,
};
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use aequitas::systems::si::quantities::Length;
use std::cell::RefCell;

const CELSIUS_OFFSET: f64 = 273.15;
/// Relative permittivity of the gate oxide.
const OXIDE: f64 = 3.9;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Diode,
    Bipolar(Polarity),
    Mosfet(Polarity),
    Vdmos(Polarity),
    Ltra,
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
    pub(super) fn find(&self, names: &[&str]) -> Result<Option<f64>, String> {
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
    pub(super) fn finish(&self) -> Result<(), String> {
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
        let bare = !matches!(kind, Kind::Mosfet(_) | Kind::Vdmos(_) | Kind::Ltra);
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
    /// Optional model version string (e.g., `VERSION=3.3.0`, `VERSION=2.40`).
    #[allow(dead_code)]
    pub version: Option<String>,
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

/// Built compact model for a MOSFET `.model` card (Level 1, Level 55 EKV, or Level 103 PSP 103).
pub(super) enum MosfetModel {
    Level1(Mosfet),
    Ekv(EkvMosfet),
    Psp103(Psp103),
}

/// Transistor of a MOSFET card with the resistances that lie outside its model.
pub(super) struct MosfetParts {
    pub model: MosfetModel,
    /// Drain and source resistance in ohm.
    pub series: [f64; 2],
}

/// Power MOSFET (`VDMOS`) with optional external gate series resistance `RG`.
pub(super) struct VdmosParts {
    pub model: PowerMosfet,
    /// Gate series resistance in ohm (`0.0` when absent).
    pub gate_resistance: f64,
}

/// Name of a parameter whose charge the model leaves out, so that only DC results hold.
pub(super) type Uncharged = Option<&'static str>;

impl Card {
    /// Read `name kind(field=value ...)`, with or without parentheses and commas.
    pub fn read(rest: &str, params: &Params<'_>, place: String) -> Result<(String, Self), String> {
        let text = rest.replace(['(', ')', ','], " ");
        let mut words = text.split_whitespace();
        let name = words.next().ok_or("expected a model name")?;
        let kind_str = words.next().ok_or("expected a model type")?;
        let raw_kind_psp = kind_str.eq_ignore_ascii_case("psp103");
        let mut kind = match kind_str.to_ascii_lowercase().as_str() {
            "d" => Kind::Diode,
            "npn" => Kind::Bipolar(Polarity::N),
            "pnp" => Kind::Bipolar(Polarity::P),
            "nmos" => Kind::Mosfet(Polarity::N),
            "pmos" => Kind::Mosfet(Polarity::P),
            "psp103" => Kind::Mosfet(Polarity::N),
            "vdmos" => Kind::Vdmos(Polarity::N),
            "ltra" => Kind::Ltra,
            _ => return Err(format!("model type '{kind_str}' is not supported")),
        };
        let mut version: Option<String> = None;
        let mut seen_mfg = false;
        let mut param_words = Vec::new();
        for w in words {
            if matches!(kind, Kind::Vdmos(_)) {
                if w.eq_ignore_ascii_case("pchan") {
                    kind = Kind::Vdmos(Polarity::P);
                    continue;
                }
                if w.eq_ignore_ascii_case("nchan") {
                    kind = Kind::Vdmos(Polarity::N);
                    continue;
                }
            }
            if let Some((key, val)) = w.split_once('=') {
                if key.eq_ignore_ascii_case("version") {
                    if val.is_empty() {
                        return Err(format!("expected name=value, got '{w}'"));
                    }
                    if version.replace(val.to_owned()).is_some() {
                        return Err("duplicate parameter 'version'".into());
                    }
                    continue;
                }
                if key.eq_ignore_ascii_case("mfg") {
                    if val.is_empty() {
                        return Err(format!("expected name=value, got '{w}'"));
                    }
                    if seen_mfg {
                        return Err("duplicate parameter 'mfg'".into());
                    }
                    seen_mfg = true;
                    continue;
                }
            }
            param_words.push(w);
        }
        let mut fields = Fields::new(param_words.into_iter(), params)?;
        if raw_kind_psp {
            if let Some(t) = fields.find(&["type"])?
                && t < 0.0
            {
                kind = Kind::Mosfet(Polarity::P);
            }
            // Tag bare `PSP103(...)` cards with `level = 103` when `level` is not explicitly given.
            if !fields.entries.iter().any(|(k, _)| k == "level") {
                fields.entries.push(("level".into(), 103.0));
                fields.read.borrow_mut().push(false);
            }
        }
        if matches!(kind, Kind::Vdmos(_)) {
            if let Some(p) = fields.find(&["pchan"])?
                && p != 0.0
            {
                kind = Kind::Vdmos(Polarity::P);
            }
            if let Some(n) = fields.find(&["nchan"])?
                && n != 0.0
            {
                kind = Kind::Vdmos(Polarity::N);
            }
        }
        let card = Self {
            kind,
            version,
            place,
            fields,
        };
        Ok((name.to_ascii_lowercase(), card))
    }

    fn finish(&self) -> Result<(), String> {
        let left = self.fields.finish();
        left.map_err(|e| format!("model at {}: {e}", self.place))
    }

    /// Mark the parameters without an effect as read.
    fn mark_inert(&self) {
        for (at, (name, _)) in self.fields.entries.iter().enumerate() {
            if INERT.contains(&name.as_str()) {
                self.fields.read.borrow_mut()[at] = true;
            }
        }
    }

    /// Mark the parameters without an effect as read, and refuse another model level.
    fn level(&self) -> Result<(), String> {
        self.mark_inert();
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
        self.mark_inert();
        match self.fields.find(&["level"])? {
            None | Some(1.) => self.mosfet_level1(polarity, args, setting),
            Some(55.) => self.mosfet_ekv(polarity, args, setting),
            Some(103.) => self.mosfet_psp103(polarity, args, setting),
            Some(level) => Err(format!("LEVEL={level} is not supported")),
        }
    }

    fn mosfet_level1(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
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
        Ok((
            MosfetParts {
                model: MosfetModel::Level1(model),
                series,
            },
            uncharged,
        ))
    }

    /// Build a SPICE `LEVEL=55` EKV 2.6 (+ optional Cryo-CMOS) MOSFET with exact Ward–Dutton
    /// intrinsic and overlap charges (`uncharged = None`).
    fn mosfet_ekv(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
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
        let squares = [own("nrd", 1.)?, own("nrs", 1.)?];
        for name in ["as", "ad", "pd", "ps"] {
            own(name, 0.)?;
        }
        fields.finish()?;

        let oxide = get(&["tox"], 0.)?;
        if !(oxide.is_finite() && oxide >= 0.) {
            return Err("TOX must be non-negative".into());
        }
        let cox_override = get(&["cox"], 0.)?;
        if !(cox_override.is_finite() && cox_override >= 0.) {
            return Err("COX must be non-negative".into());
        }
        let c_ox_per_area = if oxide > 0. {
            OXIDE * VACUUM_PERMITTIVITY.into_base() / oxide
        } else {
            cox_override
        };
        let mobility = get(&["uo", "u0"], 600.)?;
        if !(mobility.is_finite() && mobility > 0.) {
            return Err("UO must be positive".into());
        }
        let gain_per_sq = match find(&["kp"])? {
            Some(kp) => kp,
            // Mobility in SPICE is in cm^2 / (V s).
            None if c_ox_per_area > 0. => mobility * 1e-4 * c_ox_per_area,
            None => 2e-5,
        };
        let default_vto = match polarity {
            Polarity::N => 0.5,
            Polarity::P => -0.5,
        };
        let vto_raw = get(&["vto", "vt0"], default_vto)?;
        let threshold_mag = match polarity {
            Polarity::N => vto_raw,
            Polarity::P => -vto_raw,
        };
        let gamma = get(&["gamma"], 0.5)?;
        if !(gamma.is_finite() && gamma >= 0.) {
            return Err("GAMMA must be non-negative".into());
        }
        let phi = get(&["phi"], 0.7)?;
        let lambda = get(&["lambda"], 0.)?;
        let cgso = get(&["cgso"], 0.)?;
        let cgdo = get(&["cgdo"], 0.)?;
        if !(cgso.is_finite() && cgso >= 0. && cgdo.is_finite() && cgdo >= 0.) {
            return Err("CGSO and CGDO must be non-negative".into());
        }

        let sheet = get(&["rsh"], 0.)?;
        let mut series = [find(&["rd"])?, find(&["rs"])?];
        for (resistance, squares) in series.iter_mut().zip(squares) {
            *resistance = Some(resistance.unwrap_or(sheet * squares) / instance.scale);
        }
        let series = series.map(Option::unwrap_or_default);
        if !series.iter().all(|r| r.is_finite() && *r >= 0.) {
            return Err("RD, RS or RSH is out of range".into());
        }

        let cryo = CryoCmosParams {
            t_ref: self.reference(setting)?,
            subthreshold_floor_temp: ThermodynamicTemperature::from_base(get(&["t0"], 0.)?),
            threshold_shift_0k: ElectricPotential::from_base(get(&["dvtcryo"], 0.)?),
            mobility_exponent: Dimensionless::from_base(get(&["amu"], 0.)?),
            coulomb_crossover_temp: ThermodynamicTemperature::from_base(get(&["tcoul"], 0.)?),
        };

        let c_ox_tot = c_ox_per_area * width * length * instance.scale;
        let c_gso = cgso * width * instance.scale;
        let c_gdo = cgdo * width * instance.scale;

        let spec = EkvSpec {
            polarity,
            threshold: ElectricPotential::from_base(threshold_mag),
            gain: ChannelGain::from_base(gain_per_sq * width / length * instance.scale),
            body_gamma_sqrt_v: gamma,
            surface_potential: ElectricPotential::from_base(phi),
            modulation: PerVolt::from_base(lambda),
            oxide_capacitance: Capacitance::from_base(c_ox_tot),
            overlap_capacitance: Capacitance::from_base(0.0),
            cryo,
        };
        self.finish()?;
        let model = EkvMosfet::new(&spec, instance.temperature)
            .and_then(|m| m.with_overlap_capacitances(c_gso, c_gdo))
            .ok_or("a LEVEL=55 EKV parameter is out of range")?;
        Ok((
            MosfetParts {
                model: MosfetModel::Ekv(model),
                series,
            },
            None,
        ))
    }

    fn mosfet_psp103(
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
            Some(t) if t < 0.0 => Polarity::P,
            Some(t) if t > 0.0 => Polarity::N,
            Some(_) => return Err("PSP103 TYPE must be +1 (NMOS) or -1 (PMOS)".into()),
            None => polarity,
        };
        let tox = get(&["tox", "toxo"], defaults.oxide_thickness.into_base())?;
        let neff = get(&["neff"], defaults.substrate_doping_m3)?;
        let vfb = get(&["vfb"], defaults.flatband.into_base())?;
        let cox_per_area = 3.9 * 8.854_187_812_8e-12 / tox;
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
        let mue = get(&["mue"], defaults.mobility_reduction.into_base())?;
        let thesat = get(&["thesat"], defaults.velocity_saturation.into_base())?;
        let alp = get(&["alp"], defaults.channel_length_modulation.into_base())?;
        let vp = get(&["vp"], defaults.clm_voltage.into_base())?;
        let cf = get(&["cf"], defaults.dibl.into_base())?;
        let cgov = get(&["cgov"], defaults.overlap_capacitance.into_base())? * instance.scale;
        let cgbov = get(&["cgbov"], defaults.gate_bulk_overlap.into_base())? * instance.scale;
        let rd = get(&["rd"], 0.0)? / instance.scale;
        let rs = get(&["rs"], 0.0)? / instance.scale;
        let rg = get(&["rg"], 0.0)? / instance.scale;
        let rb = get(&["rb"], 0.0)? / instance.scale;
        let stvfb = get(&["stvfb"], defaults.vfb_temp_coeff.into_base())?;
        let stbet = get(&["stbet"], defaults.mobility_temp_exp.into_base())?;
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
        self.finish()?;
        let model = Psp103::new(&spec, instance.temperature)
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

    /// Build a vertical power MOSFET (`VDMOS`) model and optional external gate resistance `RG`.
    pub fn vdmos(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<VdmosParts, String> {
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
            exponent: Dimensionless::from_base(get(&["xti"], 3.0)?),
        };
        let emission = get(&["n"], 1.0)?;
        let mut junction = JunctionDiode::at_temperature(
            ElectricCurrent::from_base(get(&["is", "js"], 1e-14)? * scale),
            Dimensionless::from_base(emission),
            temperature,
            &law,
        )
        .ok_or("VDMOS body diode IS, N, EG, XTI or temperature is out of range")?;

        let (current, slope) = (get(&["ibv"], 1e-3)?, get(&["nbv"], emission)?);
        if let Some(voltage) = self.fields.find(&["bv"])? {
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
                .ok_or("VDMOS body diode BV, IBV or NBV is out of range")?;
        }
        let layer = Depletion::at_temperature(
            &DepletionSpec {
                zero_bias: Capacitance::from_base(get(&["cjo", "cj0", "cj"], 0.0)? * scale),
                built_in: ElectricPotential::from_base(get(&["vj", "pb"], 0.8)?),
                grading: Dimensionless::from_base(get(&["m", "mj"], 0.5)?),
                forward: Dimensionless::from_base(get(&["fc"], 0.5)?),
            },
            temperature,
            reference,
        )
        .ok_or("VDMOS body diode CJO, VJ, M or FC is out of range")?;
        let body = DiodeModel::new(junction)
            .with_series(ElectricalImpedance::from_base(get(&["rb"], 0.0)? / scale))
            .ok_or("VDMOS RB is out of range")?
            .with_depletion(layer)
            .with_transit(Time::from_base(get(&["tt"], 0.0)?))
            .ok_or("VDMOS TT is out of range")?;

        let vto = get(&["vto", "vt0"], 0.0)?;
        let gate_resistance = get(&["rg"], 0.0)? / scale;
        if !(gate_resistance.is_finite() && gate_resistance >= 0.0) {
            return Err("VDMOS RG must be finite and non-negative".into());
        }
        let threshold = match polarity {
            Polarity::N => vto,
            Polarity::P => -vto,
        };
        let spec = PowerMosfetSpec {
            polarity,
            threshold: ElectricPotential::from_base(threshold),
            gain: ChannelGain::from_base(get(&["kp"], 1.0)? * scale),
            modulation: PerVolt::from_base(get(&["lambda"], 0.0)?),
            mobility: PerVolt::from_base(get(&["theta"], 0.0)?),
            triode: Dimensionless::from_base(get(&["mtriode"], 1.0)?),
            transition: ElectricPotential::from_base(get(&["ksubthres"], 0.0)?),
            drain_resistance: ElectricalImpedance::from_base(get(&["rd"], 0.0)? / scale),
            source_resistance: ElectricalImpedance::from_base(get(&["rs"], 0.0)? / scale),
            gate_source: Capacitance::from_base(get(&["cgs"], 0.0)? * scale),
            gate_drain: [
                Capacitance::from_base(get(&["cgdmin"], 0.0)? * scale),
                Capacitance::from_base(get(&["cgdmax"], 0.0)? * scale),
            ],
            gate_drain_slope: PerVolt::from_base(get(&["a"], 1.0)?),
            threshold_drift: VoltPerKelvin::from_base(get(&["tcvth"], 0.0)?),
            gain_exponent: Dimensionless::from_base(get(&["mu"], -1.5)?),
            drain_exponent: Dimensionless::from_base(get(&["texp0"], 1.5)?),
            reference,
        };
        self.finish()?;
        let model = PowerMosfet::new(&spec, body, temperature)
            .ok_or("a VDMOS parameter is out of range")?;
        Ok(VdmosParts {
            model,
            gate_resistance,
        })
    }

    /// Build a lossy uniform RLGC transmission-line specification from an `LTRA` `.model` card.
    pub fn ltra(&self, args: &Arguments) -> Result<LossyLineSpec, String> {
        let inst_len = args.fields.find(&["len"])?;
        args.fields.finish()?;
        let r = self.fields.find(&["r"])?.unwrap_or(0.0);
        let l = self
            .fields
            .find(&["l"])?
            .ok_or("LTRA model requires L (inductance per unit length)")?;
        let g = self.fields.find(&["g"])?.unwrap_or(0.0);
        let c = self
            .fields
            .find(&["c"])?
            .ok_or("LTRA model requires C (capacitance per unit length)")?;
        let model_len = self.fields.find(&["len"])?;
        let len = inst_len.or(model_len).unwrap_or(1.0);
        self.finish()?;
        LossyLineSpec::new(
            ResistancePerLength::from_base(r),
            InductancePerLength::from_base(l),
            ConductancePerLength::from_base(g),
            CapacitancePerLength::from_base(c),
            Length::from_base(len),
        )
        .map_err(|e| e.to_string())
    }
}
