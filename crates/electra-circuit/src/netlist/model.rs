//! `.model` cards of diodes, bipolar transistors, JFETs, level 1 MOS, and level 55 EKV 2.6 (+ Cryo-CMOS) MOS transistors.
//!
//! A parameter is either used, or known to have no part in any analysis here, or refused by
//! name. A parameter that only stores charge is refused by the analyses that need it.
use super::expr::Params;
use crate::analysis::mna::nonlinear::{
    CapacitancePerLength, ConductancePerLength, InductancePerLength, LossyLineSpec,
    ResistancePerLength,
};
use crate::semiconductor::{
    AsmHemt, AsmHemtSpec, Bipolar, BipolarSpec, Bsim3, Bsim3MobMod, Bsim3Spec, BsimCmg,
    BsimCmgGeomod, BsimCmgSpec, ChannelGain, CryoCmosParams, Depletion, DepletionSpec, DiodeModel,
    EkvMosfet, EkvSpec, HicumL2, HicumL2Spec, JunctionDiode, Mosfet, MosfetSpec, PerVolt, Polarity,
    PowerMosfet, PowerMosfetSpec, Psp103, Psp103CmcParams, Psp103Spec, SaturationLaw,
    ThermodynamicTemperature, Vbic, VbicSpec, VoltPerKelvin,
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
    Jfet(Polarity),
    Hemt,
    Ltra,
    Switch(Control),
}

/// What closes a switch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Control {
    Voltage,
    Current,
}

/// Conductance of a switch, on a smooth course of its logarithm between two controls.
pub(super) struct SwitchLaw {
    /// Controls in volt or ampere at which the switch is open and closed.
    pub controls: [f64; 2],
    /// Resistances in ohm when it is open and closed.
    pub ohms: [f64; 2],
}

impl SwitchLaw {
    /// Expression of the current from `a` to `b` for the expression of the control.
    ///
    /// With `x` from -1 to 1 between the controls, the logarithm of the conductance follows
    /// `(3 x - x^3) / 2`, which starts and ends without a corner, as in PSpice.
    pub fn current(&self, control: &str) -> String {
        let [open, closed] = self.controls;
        let [high, low] = self.ohms.map(f64::ln);
        let (middle, half) = (0.5 * (open + closed), 0.5 * (closed - open));
        let x = format!(
            "max(min(({control}-({middle:e}))*({:e}),1),-1)",
            half.recip()
        );
        let (mean, swing) = (-0.5 * (high + low), 0.25 * (high - low));
        format!("V(a,b)*exp(({mean:e})+({swing:e})*{x}*(3-{x}**2))")
    }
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
        let bare = !matches!(
            kind,
            Kind::Mosfet(_) | Kind::Vdmos(_) | Kind::Hemt | Kind::Ltra | Kind::Switch(_)
        );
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
    /// Whether the type of a switch is one of PSpice, with its defaults.
    pspice: bool,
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

/// Built compact model for a MOSFET `.model` card (Level 1, Level 8/49 BSIM3v3.3,
/// Level 55 EKV, Level 72 BSIM-CMG, or Level 103 PSP 103).
pub(super) enum MosfetModel {
    Level1(Mosfet),
    Ekv(EkvMosfet),
    Psp103(Psp103),
    Bsim3(Box<Bsim3>),
    BsimCmg(Box<BsimCmg>),
}

/// Built compact model for a BJT `.model` card (Level 1 SGP, Level 4 VBIC, or Level 8 HICUM/L2).
pub(super) enum BipolarModel {
    Level1(Box<Bipolar>),
    Vbic(Box<Vbic>),
    HicumL2(Box<HicumL2>),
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

mod jfet;
mod psp103;

impl Card {
    /// Read `name kind(field=value ...)`, with or without parentheses and commas.
    pub fn read(rest: &str, params: &Params<'_>, place: String) -> Result<(String, Self), String> {
        let text = rest.replace(['(', ')', ','], " ");
        let mut words = text.split_whitespace();
        let name = words.next().ok_or("expected a model name")?;
        let kind_str = words.next().ok_or("expected a model type")?;
        let raw_kind_psp = kind_str.eq_ignore_ascii_case("psp103");
        let raw_kind_bsimcmg = kind_str.eq_ignore_ascii_case("bsimcmg");
        let raw_kind_hemt = matches!(
            kind_str.to_ascii_lowercase().as_str(),
            "asmhemt" | "hemt" | "ganhemt"
        );
        let mut kind = match kind_str.to_ascii_lowercase().as_str() {
            "d" => Kind::Diode,
            "npn" => Kind::Bipolar(Polarity::N),
            "pnp" => Kind::Bipolar(Polarity::P),
            "njf" => Kind::Jfet(Polarity::N),
            "pjf" => Kind::Jfet(Polarity::P),
            "nmos" => Kind::Mosfet(Polarity::N),
            "pmos" => Kind::Mosfet(Polarity::P),
            "psp103" | "bsimcmg" => Kind::Mosfet(Polarity::N),
            "asmhemt" | "hemt" | "ganhemt" => Kind::Hemt,
            "vdmos" => Kind::Vdmos(Polarity::N),
            "ltra" => Kind::Ltra,
            "sw" | "vswitch" => Kind::Switch(Control::Voltage),
            "csw" | "iswitch" => Kind::Switch(Control::Current),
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
        if raw_kind_psp || raw_kind_bsimcmg {
            if let Some(t) = fields.find(&["type"])?
                && t < 0.0
            {
                kind = Kind::Mosfet(Polarity::P);
            }
            let expected = if raw_kind_psp { 103.0 } else { 72.0 };
            match fields.find(&["level"])? {
                Some(level) if level != expected => {
                    return Err(format!("{kind_str} requires LEVEL={expected}, got {level}"));
                }
                Some(_) => {}
                None => {
                    fields.entries.push(("level".into(), expected));
                    fields.read.borrow_mut().push(false);
                }
            }
        }
        if raw_kind_hemt {
            match fields.find(&["level"])? {
                Some(level) if level != 101.0 => {
                    return Err(format!("{kind_str} requires LEVEL=101, got {level}"));
                }
                Some(_) => {}
                None => {
                    fields.entries.push(("level".into(), 101.0));
                    fields.read.borrow_mut().push(false);
                }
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
            pspice: matches!(
                kind_str.to_ascii_lowercase().as_str(),
                "vswitch" | "iswitch"
            ),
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
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(BipolarModel, Uncharged), String> {
        self.mark_inert();
        match self.fields.find(&["level"])? {
            None | Some(1.) => self
                .bipolar_level1(polarity, args, setting)
                .map(|(m, u)| (BipolarModel::Level1(Box::new(m)), u)),
            Some(4.) => self
                .bipolar_vbic(polarity, external_terminals, args, setting)
                .map(|m| (BipolarModel::Vbic(Box::new(m)), None)),
            Some(8.) => self
                .bipolar_hicum(polarity, external_terminals, args, setting)
                .map(|m| (BipolarModel::HicumL2(Box::new(m)), None)),
            Some(level) => Err(format!("LEVEL={level} is not supported")),
        }
    }

    fn bipolar_level1(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(Bipolar, Uncharged), String> {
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
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
        self.mark_inert();
        match self.fields.find(&["level"])? {
            Some(72.) => self.mosfet_bsimcmg(polarity, external_terminals, args, setting),
            other => {
                if external_terminals != 4 {
                    return Err("MOSFET expects 4 terminals (drain gate source bulk)".into());
                }
                match other {
                    None | Some(1.) => self.mosfet_level1(polarity, args, setting),
                    Some(8.) | Some(49.) => self.mosfet_bsim3(polarity, args, setting),
                    Some(55.) => self.mosfet_ekv(polarity, args, setting),
                    Some(103.) => self.mosfet_psp103(polarity, args, setting),
                    Some(level) => Err(format!("LEVEL={level} is not supported")),
                }
            }
        }
    }

    fn mosfet_bsimcmg(
        &self,
        polarity: Polarity,
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        let inst = &args.fields;

        if !matches!(external_terminals, 4 | 5) {
            return Err("BSIM-CMG expects 4 terminals (d g s b) or 5 terminals (d g s b t)".into());
        }

        // Allow optional `TYPE` on `NMOS`/`PMOS` cards as well as bare `BSIMCMG`.
        let polarity = match find(&["type"])? {
            Some(t) if t < 0.0 => Polarity::P,
            Some(t) if t > 0.0 => Polarity::N,
            _ => polarity,
        };
        let defaults = BsimCmgSpec::default_for(polarity);

        let geomod_raw = get(&["geomod"], defaults.geomod as i32 as f64)?;
        if geomod_raw.fract() != 0.0 {
            return Err(format!("invalid BSIM-CMG GEOMOD={geomod_raw}"));
        }
        let geomod = BsimCmgGeomod::from_code(geomod_raw as i32)
            .ok_or_else(|| format!("unsupported BSIM-CMG GEOMOD={geomod_raw} (expected 0..=3)"))?;

        let shmod_raw = get(&["shmod"], f64::from(defaults.shmod))?;
        if shmod_raw.fract() != 0.0 || !(0.0..=1.0).contains(&shmod_raw) {
            return Err(format!(
                "unsupported BSIM-CMG SHMOD={shmod_raw} (expected 0 or 1)"
            ));
        }
        let shmod = shmod_raw as u8;

        let length = inst.find(&["l"])?.unwrap_or(get(&["l"], defaults.length)?);
        let nfin = inst
            .find(&["nfin"])?
            .unwrap_or(get(&["nfin"], defaults.nfin)?);
        let tfin = inst
            .find(&["tfin"])?
            .unwrap_or(get(&["tfin"], defaults.tfin)?);
        let hfin = inst
            .find(&["hfin"])?
            .unwrap_or(get(&["hfin"], defaults.hfin)?);
        inst.finish()?;

        let spec = BsimCmgSpec {
            polarity,
            geomod,
            external_terminals,
            length,
            lint: get(&["lint"], defaults.lint)?,
            nfin,
            tfin,
            hfin,
            eot: get(&["eot"], defaults.eot)?,
            multiplier: instance.scale,
            phig: get(&["phig"], defaults.phig)?,
            nbody: get(&["nbody"], defaults.nbody)?,
            nsd: get(&["nsd"], defaults.nsd)?,
            qmfactor: get(&["qmfactor"], defaults.qmfactor)?,
            dvt0: get(&["dvt0"], defaults.dvt0)?,
            dvt1: get(&["dvt1"], defaults.dvt1)?,
            eta0: get(&["eta0"], defaults.eta0)?,
            drout: get(&["drout"], defaults.drout)?,
            u0: get(&["u0"], defaults.u0)?,
            ua: get(&["ua"], defaults.ua)?,
            eu: get(&["eu"], defaults.eu)?,
            ud: get(&["ud"], defaults.ud)?,
            vsat: get(&["vsat"], defaults.vsat)?,
            mexp: get(&["mexp"], defaults.mexp)?,
            ptwg: get(&["ptwg"], defaults.ptwg)?,
            pclm: get(&["pclm"], defaults.pclm)?,
            rd: get(&["rd"], defaults.rd)?,
            rs: get(&["rs"], defaults.rs)?,
            rg: get(&["rg"], defaults.rg)?,
            cgso: get(&["cgso"], defaults.cgso)?,
            cgdo: get(&["cgdo"], defaults.cgdo)?,
            cgbo: get(&["cgbo"], defaults.cgbo)?,
            js: get(&["js"], defaults.js)?,
            nj: get(&["nj"], defaults.nj)?,
            cjs: get(&["cjs"], defaults.cjs)?,
            cjd: get(&["cjd"], defaults.cjd)?,
            pb: get(&["pb"], defaults.pb)?,
            mj: get(&["mj"], defaults.mj)?,
            tnom: self.reference(setting)?,
            kt1: get(&["kt1"], defaults.kt1)?,
            ute: get(&["ute"], defaults.ute)?,
            at: get(&["at"], defaults.at)?,
            shmod,
            rth0: get(&["rth0"], defaults.rth0)?,
            cth0: get(&["cth0"], defaults.cth0)?,
            kf: get(&["kf"], defaults.kf)?,
            af: get(&["af"], defaults.af)?,
            ef: get(&["ef"], defaults.ef)?,
        };
        self.finish()?;
        let model = BsimCmg::new(&spec, instance.temperature)
            .ok_or("a LEVEL=72 BSIM-CMG parameter is out of range")?;
        Ok((
            MosfetParts {
                model: MosfetModel::BsimCmg(Box::new(model)),
                series: [0.0, 0.0],
            },
            None,
        ))
    }

    /// Build a CMC ASM-HEMT compact model (`LEVEL=101`) from an `asmhemt`/`hemt`/`ganhemt` card.
    pub fn hemt(
        &self,
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<AsmHemt, String> {
        self.mark_inert();
        match self.fields.find(&["level"])? {
            None | Some(101.) => {}
            Some(level) => {
                return Err(format!(
                    "HEMT LEVEL={level} is not supported (expected 101)"
                ));
            }
        }
        if !matches!(external_terminals, 3..=5) {
            return Err(
                "ASM-HEMT expects 3 (d g s), 4 (d g s b), or 5 (d g s b dt) terminals".into(),
            );
        }
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        let inst = &args.fields;
        let defaults = AsmHemtSpec::default();

        let length = inst.find(&["l"])?.unwrap_or(get(&["l"], defaults.length)?);
        let width = inst.find(&["w"])?.unwrap_or(get(&["w"], defaults.width)?);
        let nf = inst.find(&["nf"])?.unwrap_or(get(&["nf"], defaults.nf)?);
        inst.finish()?;

        let parse_u8 = |name: &str, raw: f64, max_v: u8| -> Result<u8, String> {
            if raw.fract() != 0.0 || !(0.0..=f64::from(max_v)).contains(&raw) {
                return Err(format!(
                    "unsupported ASM-HEMT {name}={raw} (expected 0..={max_v})"
                ));
            }
            Ok(raw as u8)
        };
        let igmod = parse_u8("IGMOD", get(&["igmod"], f64::from(defaults.igmod))?, 1)?;
        let shmod = parse_u8("SHMOD", get(&["shmod"], f64::from(defaults.shmod))?, 1)?;
        let trapmod = parse_u8(
            "TRAPMOD",
            get(&["trapmod"], f64::from(defaults.trapmod))?,
            2,
        )?;

        let spec = AsmHemtSpec {
            external_terminals,
            length,
            width,
            nf,
            // The common instance parser has already applied M to the area.
            multiplier: instance.scale,
            tbar: get(&["tbar"], defaults.tbar)?,
            epsilon: get(&["epsilon"], defaults.epsilon)?,
            voff: get(&["voff"], defaults.voff)?,
            gamma0i: get(&["gamma0i"], defaults.gamma0i)?,
            gamma1i: get(&["gamma1i"], defaults.gamma1i)?,
            nfactor: get(&["nfactor"], defaults.nfactor)?,
            eta0: get(&["eta0"], defaults.eta0)?,
            u0: get(&["u0"], defaults.u0)?,
            ua: get(&["ua"], defaults.ua)?,
            ub: get(&["ub"], defaults.ub)?,
            vsat: get(&["vsat"], defaults.vsat)?,
            mexp: get(&["mexp", "theta"], defaults.mexp)?,
            lambda: get(&["lambda"], defaults.lambda)?,
            rsc: get(&["rsc"], defaults.rsc)?,
            rdc: get(&["rdc"], defaults.rdc)?,
            lsg: get(&["lsg"], defaults.lsg)?,
            ldg: get(&["ldg"], defaults.ldg)?,
            ns0accs: get(&["ns0accs"], defaults.ns0accs)?,
            ns0accd: get(&["ns0accd"], defaults.ns0accd)?,
            mexpaccs: get(&["mexpaccs"], defaults.mexpaccs)?,
            mexpaccd: get(&["mexpaccd"], defaults.mexpaccd)?,
            u0accs: get(&["u0accs"], defaults.u0accs)?,
            vsataccs: get(&["vsataccs"], defaults.vsataccs)?,
            uter: get(&["uter"], defaults.uter)?,
            rg: get(&["rg"], defaults.rg)?,
            igmod,
            igsdio: get(&["igsdio"], defaults.igsdio)?,
            njgs: get(&["njgs"], defaults.njgs)?,
            igpf: get(&["igpf"], defaults.igpf)?,
            vpf: get(&["vpf"], defaults.vpf)?,
            gsub: get(&["gsub"], defaults.gsub)?,
            cgso: get(&["cgso"], defaults.cgso)?,
            cgdo: get(&["cgdo"], defaults.cgdo)?,
            cdso: get(&["cdso"], defaults.cdso)?,
            tnom: self.reference(setting)?,
            ute: get(&["ute"], defaults.ute)?,
            kt1: get(&["kt1"], defaults.kt1)?,
            at: get(&["at"], defaults.at)?,
            shmod,
            rth0: get(&["rth0"], defaults.rth0)?,
            cth0: get(&["cth0"], defaults.cth0)?,
            trapmod,
            taucap1: get(&["taucap1"], defaults.taucap1)?,
            tauem1: get(&["tauem1"], defaults.tauem1)?,
            ctrap1: get(&["ctrap1"], defaults.ctrap1)?,
            atrap1: get(&["atrap1"], defaults.atrap1)?,
            vtrapth1: get(&["vtrapth1"], defaults.vtrapth1)?,
            vofftr1: get(&["vofftr1"], defaults.vofftr1)?,
            rdtr1: get(&["rdtr1"], defaults.rdtr1)?,
            taucap2: get(&["taucap2"], defaults.taucap2)?,
            tauem2: get(&["tauem2"], defaults.tauem2)?,
            ctrap2: get(&["ctrap2"], defaults.ctrap2)?,
            atrap2: get(&["atrap2"], defaults.atrap2)?,
            vtrapth2: get(&["vtrapth2"], defaults.vtrapth2)?,
            vofftr2: get(&["vofftr2"], defaults.vofftr2)?,
            rdtr2: get(&["rdtr2"], defaults.rdtr2)?,
            kf: get(&["kf"], defaults.kf)?,
            af: get(&["af"], defaults.af)?,
            ef: get(&["ef"], defaults.ef)?,
        };
        self.finish()?;
        AsmHemt::new(&spec, instance.temperature)
            .ok_or_else(|| "a LEVEL=101 ASM-HEMT parameter is out of range".into())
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

    fn mosfet_bsim3(
        &self,
        polarity: Polarity,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<(MosfetParts, Uncharged), String> {
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        let defaults = Bsim3Spec::default_for(polarity);

        let length = args
            .fields
            .find(&["l"])?
            .or(find(&["l"])?)
            .unwrap_or(defaults.length);
        let width = args
            .fields
            .find(&["w"])?
            .or(find(&["w"])?)
            .unwrap_or(defaults.width);
        let as_area = args.fields.find(&["as"])?.unwrap_or(defaults.as_area);
        let ad_area = args.fields.find(&["ad"])?.unwrap_or(defaults.ad_area);
        let ps = args.fields.find(&["ps"])?.unwrap_or(defaults.ps);
        let pd = args.fields.find(&["pd"])?.unwrap_or(defaults.pd);
        let nrd = args.fields.find(&["nrd"])?.unwrap_or(0.0);
        let nrs = args.fields.find(&["nrs"])?.unwrap_or(0.0);
        args.fields.finish()?;

        let mobmod = match get(&["mobmod"], 1.0)?.round() as i64 {
            1 => Bsim3MobMod::Mod1,
            2 => Bsim3MobMod::Mod2,
            3 => Bsim3MobMod::Mod3,
            other => {
                return Err(format!(
                    "BSIM3 MOBMOD={other} is not supported (use 1, 2, or 3)"
                ));
            }
        };
        let nch_opt = find(&["nch", "npeak"])?;
        let nsub_opt = find(&["nsub"])?;
        let rsh = get(&["rsh"], 0.0)?;
        let rd = find(&["rd"])?.unwrap_or(rsh * nrd);
        let rs = find(&["rs"])?.unwrap_or(rsh * nrs);
        let capmod_i = get(&["capmod"], 3.0)?.round() as i64;
        if !(0..=3).contains(&capmod_i) {
            return Err(format!("BSIM3 CAPMOD={capmod_i} is not supported"));
        }
        let capmod = capmod_i as u8;

        // Consume standard auxiliary/selector BSIM3 card parameters so real PDK decks parse cleanly.
        for aux in [
            "paramchk",
            "binunit",
            "noimod",
            "nqsmod",
            "elm",
            "clc",
            "cle",
            "noff",
            "voffcv",
            "acde",
            "moin",
            "cjswg",
            "mjswg",
            "pbswg",
            "hdif",
            "ldif",
            "tpg",
            "tox_m",
            "xti",
            "ijth",
            "jsw",
            "vbm_given",
            "em",
            "noia",
            "noib",
            "noic",
            "lintnoi",
        ] {
            let _ = find(&[aux])?;
        }

        let tox = get(&["tox"], defaults.tox)?;
        let xj = get(&["xj"], defaults.xj)?;
        let dlc = find(&["dlc"])?;
        let cox_est = if tox > 0.0 { 3.453_133e-11 / tox } else { 0.0 };
        let default_cf = if tox > 0.0 {
            2.0 * 3.453_133e-11 / std::f64::consts::PI * (1.0 + 4.0e-7 / tox).ln()
        } else {
            0.0
        };
        let default_cgo = if let Some(d) = dlc
            && d > 0.0
        {
            d * cox_est
        } else {
            0.6 * xj * cox_est
        };

        let spec = Bsim3Spec {
            polarity,
            width,
            length,
            multiplier: instance.scale,
            tox,
            nch: nch_opt.unwrap_or(defaults.nch),
            nch_given: nch_opt.is_some(),
            nsub: nsub_opt.unwrap_or(defaults.nsub),
            nsub_given: nsub_opt.is_some(),
            xj,
            xt: get(&["xt"], defaults.xt)?,
            vth0: find(&["vth0", "vtho", "vto", "vt0"])?,
            vfb: get(&["vfb"], defaults.vfb)?,
            k1: find(&["k1"])?,
            k2: find(&["k2"])?,
            gamma1: find(&["gamma1"])?,
            gamma2: find(&["gamma2"])?,
            vbx: find(&["vbx"])?,
            vbm: get(&["vbm"], defaults.vbm)?,
            k3: get(&["k3"], defaults.k3)?,
            k3b: get(&["k3b"], defaults.k3b)?,
            w0: get(&["w0", "wo"], defaults.w0)?,
            nlx: get(&["nlx"], defaults.nlx)?,
            dvt0: get(&["dvt0"], defaults.dvt0)?,
            dvt1: get(&["dvt1"], defaults.dvt1)?,
            dvt2: get(&["dvt2"], defaults.dvt2)?,
            dvt0w: get(&["dvt0w"], defaults.dvt0w)?,
            dvt1w: get(&["dvt1w"], defaults.dvt1w)?,
            dvt2w: get(&["dvt2w"], defaults.dvt2w)?,
            u0: get(&["u0", "uo"], defaults.u0)?,
            ua: get(&["ua"], defaults.ua)?,
            ub: get(&["ub"], defaults.ub)?,
            uc: find(&["uc"])?,
            mobmod,
            vsat: get(&["vsat"], defaults.vsat)?,
            a0: get(&["a0"], defaults.a0)?,
            ags: get(&["ags"], defaults.ags)?,
            b0: get(&["b0"], defaults.b0)?,
            b1: get(&["b1"], defaults.b1)?,
            keta: get(&["keta"], defaults.keta)?,
            a1: get(&["a1"], defaults.a1)?,
            a2: get(&["a2"], defaults.a2)?,
            rdsw: get(&["rdsw"], defaults.rdsw)?,
            prwg: get(&["prwg"], defaults.prwg)?,
            prwb: get(&["prwb"], defaults.prwb)?,
            wr: get(&["wr"], defaults.wr)?,
            wint: get(&["wint"], defaults.wint)?,
            lint: get(&["lint"], defaults.lint)?,
            xl: get(&["xl"], defaults.xl)?,
            xw: get(&["xw"], defaults.xw)?,
            ll: get(&["ll"], defaults.ll)?,
            lln: get(&["lln"], defaults.lln)?,
            lw: get(&["lw"], defaults.lw)?,
            lwn: get(&["lwn"], defaults.lwn)?,
            lwl: get(&["lwl"], defaults.lwl)?,
            wl: get(&["wl"], defaults.wl)?,
            wln: get(&["wln"], defaults.wln)?,
            ww: get(&["ww"], defaults.ww)?,
            wwn: get(&["wwn"], defaults.wwn)?,
            wwl: get(&["wwl"], defaults.wwl)?,
            dwg: get(&["dwg"], defaults.dwg)?,
            dwb: get(&["dwb"], defaults.dwb)?,
            voff: get(&["voff"], defaults.voff)?,
            nfactor: get(&["nfactor"], defaults.nfactor)?,
            cit: get(&["cit"], defaults.cit)?,
            cdsc: get(&["cdsc"], defaults.cdsc)?,
            cdscb: get(&["cdscb"], defaults.cdscb)?,
            cdscd: get(&["cdscd"], defaults.cdscd)?,
            eta0: get(&["eta0"], defaults.eta0)?,
            etab: get(&["etab"], defaults.etab)?,
            dsub: find(&["dsub"])?,
            pclm: get(&["pclm"], defaults.pclm)?,
            pdiblc1: get(&["pdiblc1"], defaults.pdiblc1)?,
            pdiblc2: get(&["pdiblc2"], defaults.pdiblc2)?,
            pdiblcb: get(&["pdiblcb"], defaults.pdiblcb)?,
            drout: get(&["drout"], defaults.drout)?,
            pscbe1: get(&["pscbe1"], defaults.pscbe1)?,
            pscbe2: get(&["pscbe2"], defaults.pscbe2)?,
            pvag: get(&["pvag"], defaults.pvag)?,
            delta: get(&["delta"], defaults.delta)?,
            tnom: self.reference(setting)?,
            ute: get(&["ute"], defaults.ute)?,
            kt1: get(&["kt1"], defaults.kt1)?,
            kt1l: get(&["kt1l"], defaults.kt1l)?,
            kt2: get(&["kt2"], defaults.kt2)?,
            ua1: get(&["ua1"], defaults.ua1)?,
            ub1: get(&["ub1"], defaults.ub1)?,
            uc1: find(&["uc1"])?,
            at: get(&["at"], defaults.at)?,
            prt: get(&["prt"], defaults.prt)?,
            capmod,
            xpart: get(&["xpart"], defaults.xpart)?,
            dlc,
            dwc: find(&["dwc"])?,
            cgso: get(&["cgso"], default_cgo)?,
            cgdo: get(&["cgdo"], default_cgo)?,
            cgbo: get(&["cgbo"], defaults.cgbo)?,
            cf: get(&["cf"], default_cf)?,
            js: get(&["js"], defaults.js)?,
            jssw: get(&["jssw"], defaults.jssw)?,
            nj: get(&["nj"], defaults.nj)?,
            cj: get(&["cj"], defaults.cj)?,
            mj: get(&["mj"], defaults.mj)?,
            pb: get(&["pb"], defaults.pb)?,
            cjsw: get(&["cjsw"], defaults.cjsw)?,
            mjsw: get(&["mjsw"], defaults.mjsw)?,
            pbsw: get(&["pbsw"], defaults.pbsw)?,
            as_area,
            ad_area,
            ps,
            pd,
            rd,
            rs,
            rg: get(&["rg"], defaults.rg)?,
            rb: get(&["rb"], defaults.rb)?,
            kf: get(&["kf"], defaults.kf)?,
            af: get(&["af"], defaults.af)?,
            ef: get(&["ef"], defaults.ef)?,
        };
        self.finish()?;
        let model = Bsim3::new(&spec, instance.temperature)
            .ok_or("a LEVEL=8/49 BSIM3 parameter is out of range")?;
        Ok((
            MosfetParts {
                model: MosfetModel::Bsim3(Box::new(model)),
                series: [0.0, 0.0],
            },
            None,
        ))
    }

    fn bipolar_vbic(
        &self,
        polarity: Polarity,
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<Vbic, String> {
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let d = VbicSpec::default_for(polarity, external_terminals);

        for aux in ["tnf", "td"] {
            let _ = find(&[aux])?;
        }
        let qbm_i = get(&["qbm"], f64::from(d.qbm))?.round() as i64;
        if !(0..=1).contains(&qbm_i) {
            return Err(format!(
                "VBIC QBM={qbm_i} is not supported (expected 0 or 1)"
            ));
        }

        let spec = VbicSpec {
            polarity,
            external_terminals,
            scale: instance.scale,
            tnom: self.reference(setting)?,
            is: get(&["is"], d.is)?,
            nf: get(&["nf"], d.nf)?,
            nr: get(&["nr"], d.nr)?,
            vef: get(&["vef"], d.vef)?,
            ver: get(&["ver"], d.ver)?,
            ikf: get(&["ikf"], d.ikf)?,
            ikr: get(&["ikr"], d.ikr)?,
            nkf: get(&["nkf"], d.nkf)?,
            qbm: qbm_i as u8,
            ibei: get(&["ibei"], d.ibei)?,
            nei: get(&["nei"], d.nei)?,
            iben: get(&["iben"], d.iben)?,
            nen: get(&["nen"], d.nen)?,
            wbe: get(&["wbe"], d.wbe)?,
            ibci: get(&["ibci"], d.ibci)?,
            nci: get(&["nci"], d.nci)?,
            ibcn: get(&["ibcn"], d.ibcn)?,
            ncn: get(&["ncn"], d.ncn)?,
            avc1: get(&["avc1"], d.avc1)?,
            avc2: get(&["avc2"], d.avc2)?,
            isp: get(&["isp"], d.isp)?,
            wsp: get(&["wsp"], d.wsp)?,
            nfp: get(&["nfp"], d.nfp)?,
            ikp: get(&["ikp"], d.ikp)?,
            ibcip: get(&["ibcip"], d.ibcip)?,
            ncip: get(&["ncip"], d.ncip)?,
            ibcnp: get(&["ibcnp"], d.ibcnp)?,
            ncnp: get(&["ncnp"], d.ncnp)?,
            rcx: get(&["rcx"], d.rcx)?,
            rci: get(&["rci"], d.rci)?,
            gamm: get(&["gamm"], d.gamm)?,
            vo: get(&["vo"], d.vo)?,
            hrcf: get(&["hrcf"], d.hrcf)?,
            qco: get(&["qco"], d.qco)?,
            rbx: get(&["rbx"], d.rbx)?,
            rbi: get(&["rbi"], d.rbi)?,
            re: get(&["re"], d.re)?,
            rs: get(&["rs"], d.rs)?,
            rbp: get(&["rbp"], d.rbp)?,
            cje: get(&["cje"], d.cje)?,
            pe: get(&["pe"], d.pe)?,
            me: get(&["me"], d.me)?,
            aje: get(&["aje"], d.aje)?,
            cjc: get(&["cjc"], d.cjc)?,
            cjep: get(&["cjep"], d.cjep)?,
            pc: get(&["pc"], d.pc)?,
            mc: get(&["mc"], d.mc)?,
            ajc: get(&["ajc"], d.ajc)?,
            cjcp: get(&["cjcp"], d.cjcp)?,
            ps: get(&["ps"], d.ps)?,
            ms: get(&["ms"], d.ms)?,
            ajs: get(&["ajs"], d.ajs)?,
            fc: get(&["fc"], d.fc)?,
            cbeo: get(&["cbeo"], d.cbeo)?,
            cbco: get(&["cbco"], d.cbco)?,
            tf: get(&["tf"], d.tf)?,
            qtf: get(&["qtf"], d.qtf)?,
            xtf: get(&["xtf"], d.xtf)?,
            vtf: get(&["vtf"], d.vtf)?,
            itf: get(&["itf"], d.itf)?,
            tr: get(&["tr"], d.tr)?,
            rth: get(&["rth"], d.rth)?,
            cth: get(&["cth"], d.cth)?,
            selft: get(&["selft"], 1.0)? != 0.0,
            xis: get(&["xis"], d.xis)?,
            xrc: get(&["xrc"], d.xrc)?,
            xrb: get(&["xrb"], d.xrb)?,
            xre: get(&["xre"], d.xre)?,
            xrs: get(&["xrs"], d.xrs)?,
            xvo: get(&["xvo"], d.xvo)?,
            ea: get(&["ea"], d.ea)?,
            eaie: get(&["eaie"], d.eaie)?,
            eaic: get(&["eaic"], d.eaic)?,
            eais: get(&["eais"], d.eais)?,
            eane: get(&["eane"], d.eane)?,
            eanc: get(&["eanc"], d.eanc)?,
            eans: get(&["eans"], d.eans)?,
            kf: get(&["kf"], d.kf)?,
            af: get(&["af"], d.af)?,
        };
        self.finish()?;
        Vbic::new(&spec, instance.temperature)
            .ok_or_else(|| "a LEVEL=4 VBIC parameter is out of range".into())
    }

    fn bipolar_hicum(
        &self,
        polarity: Polarity,
        external_terminals: usize,
        args: &Arguments,
        setting: &Setting,
    ) -> Result<HicumL2, String> {
        let find = |names: &[&str]| self.fields.find(names);
        let get = |names: &[&str], default: f64| find(names).map(|v| v.unwrap_or(default));
        let instance = setting.instance(args)?;
        args.fields.finish()?;
        let d = HicumL2Spec::default_for(polarity, external_terminals);

        let flsh = get(&["flsh"], 1.0)?.round() as i64;
        if !(0..=2).contains(&flsh) {
            return Err(format!(
                "HICUM/L2 FLSH={flsh} is not supported (expected 0, 1, or 2)"
            ));
        }
        let flcomp = get(&["flcomp"], 0.0)?;
        if !(flcomp.is_finite() && flcomp >= 0.0) {
            return Err(format!(
                "HICUM/L2 FLCOMP={flcomp} is not supported (expected non-negative finite value)"
            ));
        }
        for aux in ["flnqs", "fgeo", "fbcpar", "fbepar", "tunode", "alqf"] {
            let _ = find(&[aux])?;
        }
        let rth_raw = get(&["rth"], d.rth)?;
        let rth = if flsh == 0 { 0.0 } else { rth_raw };

        let spec = HicumL2Spec {
            polarity,
            external_terminals,
            scale: instance.scale,
            tnom: self.reference(setting)?,
            c10: get(&["c10"], d.c10)?,
            qp0: get(&["qp0"], d.qp0)?,
            mcf: get(&["mcf"], d.mcf)?,
            hjei: get(&["hjei"], d.hjei)?,
            hjci: get(&["hjci"], d.hjci)?,
            hf0: get(&["hf0"], d.hf0)?,
            hfe: get(&["hfe"], d.hfe)?,
            hfc: get(&["hfc"], d.hfc)?,
            t0: get(&["t0"], d.t0)?,
            thcs: get(&["thcs"], d.thcs)?,
            ahc: get(&["ahc"], d.ahc)?,
            tr: get(&["tr"], d.tr)?,
            alit: get(&["alit"], d.alit)?,
            rci0: get(&["rci0"], d.rci0)?,
            vlim: get(&["vlim"], d.vlim)?,
            vces: get(&["vces"], d.vces)?,
            vpt: get(&["vpt"], d.vpt)?,
            ibeis: get(&["ibeis"], d.ibeis)?,
            mbei: get(&["mbei"], d.mbei)?,
            ireis: get(&["ireis"], d.ireis)?,
            mrei: get(&["mrei"], d.mrei)?,
            ibeps: get(&["ibeps"], d.ibeps)?,
            mbep: get(&["mbep"], d.mbep)?,
            ireps: get(&["ireps"], d.ireps)?,
            mrep: get(&["mrep"], d.mrep)?,
            ibcis: get(&["ibcis"], d.ibcis)?,
            mbci: get(&["mbci"], d.mbci)?,
            ibcxs: get(&["ibcxs"], d.ibcxs)?,
            mbcx: get(&["mbcx"], d.mbcx)?,
            favl: get(&["favl"], d.favl)?,
            qavl: get(&["qavl"], d.qavl)?,
            itsf: get(&["itsf"], d.itsf)?,
            msf: get(&["msf"], d.msf)?,
            iscs: get(&["iscs"], d.iscs)?,
            msc: get(&["msc"], d.msc)?,
            rbi0: get(&["rbi0"], d.rbi0)?,
            rbx: get(&["rbx"], d.rbx)?,
            rcx: get(&["rcx"], d.rcx)?,
            re: get(&["re"], d.re)?,
            rsu: get(&["rsu"], d.rsu)?,
            cjei0: get(&["cjei0"], d.cjei0)?,
            vdei: get(&["vdei"], d.vdei)?,
            zei: get(&["zei"], d.zei)?,
            ajei: get(&["ajei"], d.ajei)?,
            cjep0: get(&["cjep0"], d.cjep0)?,
            vdep: get(&["vdep"], d.vdep)?,
            zep: get(&["zep"], d.zep)?,
            ajep: get(&["ajep"], d.ajep)?,
            cjci0: get(&["cjci0"], d.cjci0)?,
            vdci: get(&["vdci"], d.vdci)?,
            zci: get(&["zci"], d.zci)?,
            vptci: get(&["vptci"], d.vptci)?,
            cjcx0: get(&["cjcx0"], d.cjcx0)?,
            vdcx: get(&["vdcx"], d.vdcx)?,
            zcx: get(&["zcx"], d.zcx)?,
            vptcx: get(&["vptcx"], d.vptcx)?,
            cjs0: get(&["cjs0"], d.cjs0)?,
            vds: get(&["vds"], d.vds)?,
            zs: get(&["zs"], d.zs)?,
            vpts: get(&["vpts"], d.vpts)?,
            cbepar: get(&["cbepar"], d.cbepar)?,
            cbcpar: get(&["cbcpar"], d.cbcpar)?,
            flsh: flsh as u8,
            rth,
            cth: get(&["cth"], d.cth)?,
            vgb: get(&["vgb"], d.vgb)?,
            zetact: get(&["zetact"], d.zetact)?,
            zetabet: get(&["zetabet"], d.zetabet)?,
            zetaci: get(&["zetaci"], d.zetaci)?,
            zetarbi: get(&["zetarbi"], d.zetarbi)?,
            zetarbx: get(&["zetarbx"], d.zetarbx)?,
            zetarcx: get(&["zetarcx"], d.zetarcx)?,
            zetare: get(&["zetare"], d.zetare)?,
            kf: get(&["kf"], d.kf)?,
            af: get(&["af"], d.af)?,
        };
        self.finish()?;
        HicumL2::new(&spec, instance.temperature)
            .and_then(|m| m.with_flcomp(flcomp))
            .ok_or_else(|| "a LEVEL=8 HICUM/L2 parameter is out of range".into())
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

    /// Law of a switch, from the cards of LTspice (`SW` and `CSW` with a negative hysteresis)
    /// or of PSpice (`VSWITCH` and `ISWITCH`, or their parameters on the other names).
    pub fn switch(&self, control: Control, args: &Arguments) -> Result<SwitchLaw, String> {
        args.fields.finish()?;
        let get = |name: &str| self.fields.find(&[name]);
        let [at, width, on, off] = match control {
            Control::Voltage => ["vt", "vh", "von", "voff"],
            Control::Current => ["it", "ih", "ion", "ioff"],
        };
        let ends = [get(off)?, get(on)?];
        let (controls, open) = if ends.iter().any(Option::is_some) || self.pspice {
            let closed = match control {
                Control::Voltage => 1.,
                Control::Current => 1e-3,
            };
            ([ends[0].unwrap_or(0.), ends[1].unwrap_or(closed)], 1e6)
        } else {
            let (at, half) = (get(at)?.unwrap_or(0.), get(width)?.unwrap_or(0.));
            if half >= 0. {
                let name = width.to_uppercase();
                return Err(format!(
                    "a switch needs a smooth transition: give {name} below zero for one from \
                     {name} below to {name} above the threshold"
                ));
            }
            ([at + half, at - half], 1e12)
        };
        let ohms = [get("roff")?.unwrap_or(open), get("ron")?.unwrap_or(1.)];
        self.finish()?;
        if !(ohms.iter().all(|r| r.is_finite() && *r > 0.)
            && controls.iter().all(|c| c.is_finite())
            && controls[0] != controls[1])
        {
            return Err("a switch needs positive resistances and two different controls".into());
        }
        Ok(SwitchLaw { controls, ohms })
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
