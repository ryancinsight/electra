//! IBIS v5/v6 `.ibs` behavioral I/O buffer model parser and piecewise-linear evaluator.
//!
//! Voltages are at the pin of the buffer, and currents are positive into the pin, as in the
//! tables. The tables of the pullup and of the power clamp hold the voltage from the pin up to
//! their rail, which the evaluation takes into account.
use crate::{Capacitance, ElectricCurrent, ElectricPotential, ElectricalImpedance, Time};
use std::error::Error;
use std::fmt;
use std::ops::Div;

/// Voltage slew rate (`dV/dt`, in `V/s`).
pub type SlewRate<T = f64> = <ElectricPotential<T> as Div<Time<T>>>::Output;

/// Process/voltage/temperature corner selector in IBIS data tables.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IbisCorner {
    /// Typical corner.
    #[default]
    Typ,
    /// Minimum (slow/weak) corner.
    Min,
    /// Maximum (fast/strong) corner.
    Max,
}

/// Standard IBIS `(typ, min, max)` value triple parameterized by physical quantity `Q`.
///
/// ```compile_fail
/// use electra_ac::{Capacitance, ElectricPotential, ibis::IbisTriple};
/// let c: IbisTriple<Capacitance> = IbisTriple::default();
/// let _v: IbisTriple<ElectricPotential> = c;
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IbisTriple<Q> {
    /// Typical value.
    pub typ: Option<Q>,
    /// Minimum value.
    pub min: Option<Q>,
    /// Maximum value.
    pub max: Option<Q>,
}

impl<Q> Default for IbisTriple<Q> {
    fn default() -> Self {
        Self {
            typ: None,
            min: None,
            max: None,
        }
    }
}

impl<Q: Copy> IbisTriple<Q> {
    /// Value of the corner itself.
    fn own(self, corner: IbisCorner) -> Option<Q> {
        match corner {
            IbisCorner::Typ => self.typ,
            IbisCorner::Min => self.min,
            IbisCorner::Max => self.max,
        }
    }

    /// Retrieve the selected corner value, falling back to `typ` if `min`/`max` is `NA`.
    #[must_use]
    pub fn get(self, corner: IbisCorner) -> Option<Q> {
        match corner {
            IbisCorner::Typ => self.typ,
            IbisCorner::Min => self.min.or(self.typ),
            IbisCorner::Max => self.max.or(self.typ),
        }
    }
}

/// Piecewise-linear IBIS I-V table keyed by voltage.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisTable {
    /// Sorted `(voltage, current_triple)` rows.
    pub entries: Vec<(ElectricPotential, IbisTriple<ElectricCurrent>)>,
}

impl IbisTable {
    /// Whether `corner` has values of its own at two voltages or more.
    fn covers(&self, corner: IbisCorner) -> bool {
        let rows = self.entries.iter();
        let mut volts = rows
            .filter(|(_, t)| t.own(corner).is_some())
            .map(|(v, _)| v.into_base());
        volts
            .next()
            .is_some_and(|first| volts.any(|volts| volts != first))
    }

    /// Evaluate current at the table's own `voltage` using linear interpolation and endpoint
    /// extrapolation.
    ///
    /// Rows with `NA` for `corner` are passed over. A corner without numbers at two
    /// voltages has the values of [`IbisCorner::Typ`].
    #[must_use]
    pub fn eval(&self, corner: IbisCorner, voltage: ElectricPotential) -> Option<ElectricCurrent> {
        let corner = if self.covers(corner) {
            corner
        } else {
            IbisCorner::Typ
        };
        let point = |(v, t): &(ElectricPotential, IbisTriple<ElectricCurrent>)| {
            t.own(corner)
                .map(|current| (v.into_base(), current.into_base()))
        };
        let x = voltage.into_base();
        if !x.is_finite() {
            return None;
        }
        // The two nearest points, one on each side of the voltage except at the ends.
        let place = self.entries.partition_point(|&(v, _)| v.into_base() < x);
        let (below, above) = self.entries.split_at(place);
        let mut below = below.iter().rev().filter_map(point);
        let mut above = above.iter().filter_map(point);
        let (p0, p1) = match (below.next(), above.next()) {
            (Some(low), Some(high)) => (low, high),
            (Some(last), None) => (below.find(|p| p.0 < last.0).unwrap_or(last), last),
            (None, Some(first)) => (first, above.find(|p| p.0 > first.0).unwrap_or(first)),
            (None, None) => return None,
        };
        let dv = p1.0 - p0.0;
        if dv == 0. {
            return p0.1.is_finite().then_some(ElectricCurrent::from_base(p0.1));
        }
        let i = p0.1 + (p1.1 - p0.1) * ((x - p0.0) / dv);
        i.is_finite().then_some(ElectricCurrent::from_base(i))
    }
}

/// Rising and falling `[Ramp]` slew-rate triples (`dV/dt`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IbisRamp {
    /// Rising edge `dV/dt_r`.
    pub dv_dt_r: IbisTriple<SlewRate>,
    /// Falling edge `dV/dt_f`.
    pub dv_dt_f: IbisTriple<SlewRate>,
    /// Load `R_load` of the edges, 50 Ω unless the file has another.
    pub load: ElectricalImpedance,
}

impl Default for IbisRamp {
    fn default() -> Self {
        Self {
            dv_dt_r: IbisTriple::default(),
            dv_dt_f: IbisTriple::default(),
            load: ElectricalImpedance::from_base(50.),
        }
    }
}

/// One parsed `[Model]` section inside an IBIS `.ibs` file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisModel {
    /// Model name.
    pub name: String,
    /// Model type (`Output`, `Input`, `I/O`, `3-state`, etc.).
    pub model_type: String,
    /// Die parasitic capacitance `C_comp`.
    pub c_comp: IbisTriple<Capacitance>,
    /// Reference supply `[Voltage Range]`.
    pub voltage_range: IbisTriple<ElectricPotential>,
    /// Rail of the pullup, `[Pullup Reference]`, if it is not the `[Voltage Range]`.
    pub pullup_reference: Option<IbisTriple<ElectricPotential>>,
    /// Rail of the pulldown, `[Pulldown Reference]`, if it is not ground.
    pub pulldown_reference: Option<IbisTriple<ElectricPotential>>,
    /// Rail of the power clamp, `[POWER Clamp Reference]`, if it is not the `[Voltage Range]`.
    pub power_clamp_reference: Option<IbisTriple<ElectricPotential>>,
    /// Rail of the ground clamp, `[GND Clamp Reference]`, if it is not ground.
    pub gnd_clamp_reference: Option<IbisTriple<ElectricPotential>>,
    /// `[Pulldown]` I-V table, by the voltage of the pin above its rail, or below the supply for
    /// the `_ECL` types.
    pub pulldown: IbisTable,
    /// `[Pullup]` I-V table, by the voltage of the pin below its rail.
    pub pullup: IbisTable,
    /// `[GND Clamp]` I-V table, by the voltage of the pin above its rail.
    pub gnd_clamp: IbisTable,
    /// `[POWER Clamp]` I-V table, by the voltage of the pin below its rail.
    pub power_clamp: IbisTable,
    /// Optional `[Ramp]` slew-rate data.
    pub ramp: Option<IbisRamp>,
    /// Keywords and parameters of the model that were passed over, in lower case.
    pub ignored: Vec<String>,
}

impl IbisModel {
    /// Current of `table` with the pin above a rail at ground or at `reference`.
    fn above_ground(
        table: &IbisTable,
        reference: Option<IbisTriple<ElectricPotential>>,
        corner: IbisCorner,
        pin: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        let rail = reference.map_or(Some(ElectricPotential::from_base(0.)), |rail| {
            rail.get(corner)
        })?;
        table.eval(corner, pin - rail)
    }

    /// Current of `table` with the pin below a rail at the supply or at `reference`.
    fn below_supply(
        &self,
        table: &IbisTable,
        reference: Option<IbisTriple<ElectricPotential>>,
        corner: IbisCorner,
        pin: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        let rail = reference.unwrap_or(self.voltage_range).get(corner)?;
        table.eval(corner, rail - pin)
    }

    /// Current into the pin at `voltage` with the pulldown on, without the clamps.
    #[must_use]
    pub fn pulldown_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        // The low state of emitter coupled logic comes from the same rail as the high one.
        let kind = self.model_type.to_ascii_lowercase();
        if kind.split('_').any(|part| part == "ecl") {
            self.below_supply(&self.pulldown, self.pullup_reference, corner, voltage)
        } else {
            Self::above_ground(&self.pulldown, self.pulldown_reference, corner, voltage)
        }
    }

    /// Current into the pin at `voltage` with the pullup on, without the clamps.
    ///
    /// None without a table or without a supply for it.
    #[must_use]
    pub fn pullup_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        self.below_supply(&self.pullup, self.pullup_reference, corner, voltage)
    }

    /// Current of both clamps into the pin at `voltage`.
    ///
    /// None without any table or without a supply for the power clamp.
    #[must_use]
    pub fn clamp_current(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricCurrent> {
        let ground = Self::above_ground(&self.gnd_clamp, self.gnd_clamp_reference, corner, voltage);
        let power = || {
            self.below_supply(
                &self.power_clamp,
                self.power_clamp_reference,
                corner,
                voltage,
            )
        };
        if self.power_clamp.entries.is_empty() {
            ground
        } else if self.gnd_clamp.entries.is_empty() {
            power()
        } else {
            Some(ground? + power()?)
        }
    }

    /// Estimate small-signal pulldown output impedance `dV/dI` around `voltage` at the pin.
    #[must_use]
    pub fn output_impedance(
        &self,
        corner: IbisCorner,
        voltage: ElectricPotential,
    ) -> Option<ElectricalImpedance> {
        let dv = 1e-3;
        let v = voltage.into_base();
        let i_hi = self
            .pulldown_current(corner, ElectricPotential::from_base(v + dv))?
            .into_base();
        let i_lo = self
            .pulldown_current(corner, ElectricPotential::from_base(v - dv))?
            .into_base();
        let di = i_hi - i_lo;
        (di.abs() > 1e-18).then(|| ElectricalImpedance::from_base((2. * dv / di).abs()))
    }
}

/// Parsed IBIS v5/v6 `.ibs` file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct IbisFile {
    /// IBIS specification version string (e.g. `"5.1"`, `"6.1"`).
    pub version: String,
    /// `[Component]` names.
    pub components: Vec<String>,
    /// Parsed `[Model]` entries.
    pub models: Vec<IbisModel>,
}

/// Failure while parsing an IBIS `.ibs` file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IbisError {
    /// Human-readable error message.
    pub message: String,
}

impl fmt::Display for IbisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl Error for IbisError {}

/// Read a number with an optional scale and unit, or `NA` as none.
///
/// The first letter after the number is its scale if it is one of `TGMkmunpf`, and otherwise
/// starts a unit.
fn parse_scaled(token: &str) -> Result<Option<f64>, String> {
    if token.eq_ignore_ascii_case("NA") {
        return Ok(None);
    }
    let bad = || format!("'{token}' is not a number");
    // The longest start that is a number: an exponent needs digits.
    let digits = |from: usize| {
        let rest = token[from..].bytes();
        from + rest.take_while(u8::is_ascii_digit).count()
    };
    let mut end = digits(usize::from(token.starts_with(['+', '-'])));
    if token[end..].starts_with('.') {
        end = digits(end + 1);
    }
    if token[end..].starts_with(['e', 'E']) {
        let sign = usize::from(token[end + 1..].starts_with(['+', '-']));
        let exponent = digits(end + 1 + sign);
        if exponent > end + 1 + sign {
            end = exponent;
        }
    }
    let (number, unit) = token.split_at(end);
    if !unit.chars().all(|c| c.is_ascii_alphabetic()) {
        return Err(bad());
    }
    let scale = match unit.chars().next() {
        Some('T') => 1e12,
        Some('G') => 1e9,
        Some('M') => 1e6,
        Some('k') => 1e3,
        Some('m') => 1e-3,
        Some('u') => 1e-6,
        Some('n') => 1e-9,
        Some('p') => 1e-12,
        Some('f') => 1e-15,
        // Small letters are the scales, so it is not clear what these mean.
        Some('K' | 'U' | 'N' | 'P') => {
            return Err(format!("the scale of '{token}' must be a small letter"));
        }
        _ => 1.,
    };
    let value = number.parse::<f64>().map_err(|_| bad())? * scale;
    if value.is_finite() {
        Ok(Some(value))
    } else {
        Err(bad())
    }
}

/// Read one to three values as the corners. Missing ones count as `NA`.
fn parse_triple<Q>(
    text: &str,
    value: impl Fn(&str) -> Result<Option<f64>, String>,
    wrap: impl Fn(f64) -> Q,
) -> Result<IbisTriple<Q>, String> {
    let mut corners = [const { None }; 3];
    let tokens: Vec<&str> = text.split_ascii_whitespace().collect();
    if tokens.is_empty() || tokens.len() > 3 {
        return Err(format!("expected typ, min and max instead of '{text}'"));
    }
    for (corner, token) in corners.iter_mut().zip(tokens) {
        *corner = value(token)?.map(&wrap);
    }
    let [typ, min, max] = corners;
    Ok(IbisTriple { typ, min, max })
}

/// Read values that a model can have once.
fn set_once<Q: PartialEq>(
    to: &mut IbisTriple<Q>,
    text: &str,
    name: &str,
    wrap: impl Fn(f64) -> Q,
) -> Result<(), String> {
    if *to != IbisTriple::default() {
        return Err(format!("{name} is there twice"));
    }
    *to = parse_triple(text, parse_scaled, wrap)?;
    Ok(())
}

/// Read a slew rate `dV/dt`.
fn parse_ratio(token: &str) -> Result<Option<f64>, String> {
    if token.eq_ignore_ascii_case("NA") {
        return Ok(None);
    }
    let bad = || format!("'{token}' is not a ratio of voltage and time");
    let (rise, time) = token.split_once('/').ok_or_else(bad)?;
    let (rise, time) = (parse_scaled(rise)?, parse_scaled(time)?);
    if rise.is_none() && time.is_none() {
        return Ok(None);
    }
    let ratio = rise
        .zip(time)
        .filter(|&(_, time)| time > 0.)
        .map(|(rise, time)| rise / time)
        .filter(|rate| rate.is_finite());
    ratio.map(Some).ok_or_else(bad)
}

/// The rows that follow a keyword of a model.
#[derive(Clone, Copy)]
enum Section {
    /// Parameters right after `[Model]`.
    Parameters,
    Table(fn(&mut IbisModel) -> &mut IbisTable),
    Ramp,
    /// A keyword that is not read.
    Other,
}

/// Keywords that end a model.
const TOP_LEVEL: [&str; 14] = [
    "component",
    "model selector",
    "submodel",
    "define package model",
    "end package model",
    "external circuit",
    "test data",
    "test load",
    "interconnect model set",
    "interconnect model set selector",
    "begin emi component",
    "end emi component",
    "repeater pin",
    "manufacturer",
];

impl IbisFile {
    /// Parse an IBIS v5/v6 `.ibs` ASCII document.
    ///
    /// # Errors
    /// Values, rows and keywords that cannot be read, repeated tables or models, and a file
    /// without `[IBIS Ver]` or that stops before `[End]`. The message has the line.
    pub fn parse(source: &str) -> Result<Self, IbisError> {
        let mut out = Self::default();
        let mut current: Option<IbisModel> = None;
        let mut section = Section::Other;
        let mut comment = '|';
        let mut ended = false;
        for (number, raw) in source.lines().enumerate() {
            let result = out.line(raw, &mut comment, &mut current, &mut section);
            ended = result.map_err(|message| IbisError {
                message: format!("line {}: {message}", number + 1),
            })?;
            if ended {
                break;
            }
        }
        if !ended || out.version.is_empty() {
            let missing = if ended { "[IBIS Ver]" } else { "[End]" };
            return Err(IbisError {
                message: format!("the file has no {missing}"),
            });
        }
        Ok(out)
    }

    /// Take the model that ended.
    fn finish(&mut self, model: Option<IbisModel>) -> Result<(), String> {
        let Some(mut model) = model else {
            return Ok(());
        };
        if self.models.iter().any(|other| other.name == model.name) {
            return Err(format!("the model '{}' is there twice", model.name));
        }
        for table in [
            &mut model.pulldown,
            &mut model.pullup,
            &mut model.gnd_clamp,
            &mut model.power_clamp,
        ] {
            table
                .entries
                .sort_by(|a, b| a.0.into_base().total_cmp(&b.0.into_base()));
            if !table.entries.is_empty() && !table.covers(IbisCorner::Typ) {
                return Err(format!(
                    "a table of '{}' needs typical values at two voltages or more",
                    model.name
                ));
            }
        }
        self.models.push(model);
        Ok(())
    }

    /// Read one line. True at the end of the file.
    fn line(
        &mut self,
        raw: &str,
        comment: &mut char,
        current: &mut Option<IbisModel>,
        section: &mut Section,
    ) -> Result<bool, String> {
        let line = raw.split(*comment).next().unwrap_or("").trim();
        if let Some(keyword) = line.strip_prefix('[') {
            let (key, value) = keyword
                .split_once(']')
                .ok_or_else(|| format!("the keyword '{line}' has no end"))?;
            // Spaces and underscores are the same in keywords.
            let key = key.replace('_', " ").to_ascii_lowercase();
            let words: Vec<&str> = key.split_ascii_whitespace().collect();
            let key = words.join(" ");
            return self.keyword(&key, value.trim(), raw, comment, current, section);
        }
        let Some(model) = current.as_mut().filter(|_| !line.is_empty()) else {
            return Ok(false);
        };
        let (first, rest) = line
            .split_once(|c: char| c.is_ascii_whitespace())
            .unwrap_or((line, ""));
        let rest = rest.trim();
        match *section {
            Section::Table(table) => {
                let volts = ElectricPotential::from_base(
                    parse_scaled(first)?.ok_or("a row needs a voltage")?,
                );
                let currents = parse_triple(rest, parse_scaled, ElectricCurrent::from_base)?;
                table(model).entries.push((volts, currents));
            }
            Section::Ramp => {
                let ramp = model.ramp.get_or_insert_default();
                match first.to_ascii_lowercase().as_str() {
                    "dv/dt_r" => {
                        ramp.dv_dt_r = parse_triple(rest, parse_ratio, SlewRate::from_base)?
                    }
                    "dv/dt_f" => {
                        ramp.dv_dt_f = parse_triple(rest, parse_ratio, SlewRate::from_base)?
                    }
                    _ => {
                        let (name, value) = line.split_once('=').unwrap_or((line, ""));
                        if !name.trim().eq_ignore_ascii_case("R_load") {
                            return Err(format!("'{line}' is no part of a ramp"));
                        }
                        let load = parse_scaled(value.trim())?.filter(|&ohms| ohms > 0.);
                        ramp.load = ElectricalImpedance::from_base(
                            load.ok_or("R_load needs a resistance")?,
                        );
                    }
                }
            }
            Section::Parameters => {
                let name = first.split('=').next().unwrap_or(first);
                let name = name.to_ascii_lowercase();
                let known = ["model_type", "c_comp"].contains(&name.as_str());
                if known && (first.contains('=') || rest.is_empty()) {
                    return Err(format!("'{line}' needs a value after a space"));
                }
                match name.as_str() {
                    "model_type" if !model.model_type.is_empty() => {
                        return Err("Model_type is there twice".into());
                    }
                    "model_type" => rest.clone_into(&mut model.model_type),
                    "c_comp" => {
                        set_once(&mut model.c_comp, rest, "C_comp", Capacitance::from_base)?
                    }
                    _ => model.ignored.push(name),
                }
            }
            Section::Other => {}
        }
        Ok(false)
    }

    /// Read a line with a keyword. True at the end of the file.
    fn keyword(
        &mut self,
        key: &str,
        value: &str,
        raw: &str,
        comment: &mut char,
        current: &mut Option<IbisModel>,
        section: &mut Section,
    ) -> Result<bool, String> {
        if let (Section::Table(table), Some(model)) = (*section, current.as_mut())
            && table(model).entries.is_empty()
            && key != "comment char"
        {
            return Err(format!("[{key}] follows a table without rows"));
        }
        match key {
            "ibis ver" => value.clone_into(&mut self.version),
            "comment char" => {
                // The character may be the one that now starts a comment.
                let value = raw.split_once(']').map_or("", |(_, value)| value).trim();
                let mut value = value.chars();
                *comment = value.next().ok_or("[Comment Char] needs a character")?;
                if !value.as_str().starts_with("_char") {
                    return Err("[Comment Char] needs a character and '_char'".into());
                }
                return Ok(false);
            }
            "end" => {
                self.finish(current.take())?;
                return Ok(true);
            }
            "model" => {
                self.finish(current.take())?;
                if value.is_empty() {
                    return Err("[Model] needs a name".into());
                }
                *current = Some(IbisModel {
                    name: value.to_owned(),
                    ..Default::default()
                });
                *section = Section::Parameters;
                return Ok(false);
            }
            _ if TOP_LEVEL.contains(&key) => {
                self.finish(current.take())?;
                if key == "component" {
                    self.components.push(value.to_owned());
                }
            }
            _ => {}
        }
        *section = Section::Other;
        let Some(model) = current else {
            return Ok(false);
        };
        let table: fn(&mut IbisModel) -> &mut IbisTable = match key {
            "pulldown" => |model| &mut model.pulldown,
            "pullup" => |model| &mut model.pullup,
            "gnd clamp" => |model| &mut model.gnd_clamp,
            "power clamp" => |model| &mut model.power_clamp,
            _ => {
                let reference = |rail: &mut Option<IbisTriple<ElectricPotential>>| {
                    let mut own = rail.unwrap_or_default();
                    set_once(&mut own, value, key, ElectricPotential::from_base)?;
                    *rail = Some(own);
                    Ok::<_, String>(())
                };
                match key {
                    "voltage range" => set_once(
                        &mut model.voltage_range,
                        value,
                        key,
                        ElectricPotential::from_base,
                    )?,
                    "pullup reference" => reference(&mut model.pullup_reference)?,
                    "pulldown reference" => reference(&mut model.pulldown_reference)?,
                    "power clamp reference" => reference(&mut model.power_clamp_reference)?,
                    "gnd clamp reference" => reference(&mut model.gnd_clamp_reference)?,
                    "ramp" if model.ramp.is_some() => {
                        return Err(format!("[Ramp] is there twice in '{}'", model.name));
                    }
                    "ramp" => *section = Section::Ramp,
                    other => model.ignored.push(other.to_owned()),
                }
                return Ok(false);
            }
        };
        if !value.is_empty() {
            return Err(format!("the rows of [{key}] start on the next line"));
        }
        if !table(model).entries.is_empty() {
            return Err(format!("[{key}] is there twice in '{}'", model.name));
        }
        *section = Section::Table(table);
        Ok(false)
    }
}
