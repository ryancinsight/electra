//! SPICE decks with devices: `.model`, `D`, `Q`, `M`, `B`, `.subckt`, `X`, `.include`,
//! `.param`, `{expr}`, `.temp`, `.ac`, `.options` and the analyses of a `.control` block.
//!
//! What a deck states is either used, or known to have no effect on a result, or refused
//! with its line. Nothing is left out in silence.
use super::conditions;
use super::{
    Cards, FileError, ParseError,
    behavioral::{BehavioralExpr, BehavioralSource},
    device::{PortAttr, Source, strip_port_tokens},
    expr::{self, Params},
    flat,
    model::{
        Arguments, BipolarModel, Card, Control, Fields, Kind, MosfetModel, MosfetParts, Setting,
        VdmosParts,
    },
    title,
    value::{Unit, Value},
};
use crate::analysis::ac_spec::AcSpec;
use crate::analysis::mna::nonlinear::{
    AcExcitation, AddedNoise, DistoPoint, DistoSpec, FlickerNoise, HarmonicBalancePoint,
    HarmonicBalanceSpec, InitialConditions, LosslessLineSpec, NewtonOptions, NoiseSpec,
    NoiseSummary, NonlinearCircuit, NonlinearError, NonlinearPoint, PoleZeroResult, PoleZeroSpec,
    RfPort, SParameterResult, SensitivityResult, SensitivitySpec, ShootingResult, ShootingSpec,
    SmallSignal, SmallSignalOutput, SmallSignalPoint, TouchstoneDcPolicy, TouchstoneNPortSpec,
    TransferFunctionResult, TransferFunctionSpec, TransientAccuracy, TransmissionLine,
    TwoToneHbPoint, TwoToneHbSpec,
};
use crate::names::Folded;
use crate::semiconductor::{
    Bipolar, CompactModelPlugin, DiodeModel, EkvMosfet, Mosfet, PowerMosfet, Psp103,
    ThermodynamicTemperature,
};
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Frequency, Time, TranMeasure, TranSpec, Transient,
};
use electra_ac::Complex64;
use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::fs;
use std::panic::AssertUnwindSafe;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::Arc;

const ROOM_K: f64 = 300.15;
const CELSIUS_OFFSET: f64 = 273.15;
/// Deepest nesting of files and of subcircuits.
const MAX_DEPTH: usize = 32;
/// Most parts and instances of a flat deck.
const MAX_PARTS: usize = 500_000;

/// A device with its nodes and its place in the list of models of its kind.
enum DeviceSpec {
    Diode {
        name: String,
        nodes: [String; 2],
        model: usize,
    },
    Bipolar {
        name: String,
        nodes: [String; 3],
        model: usize,
    },
    Mosfet {
        name: String,
        nodes: [String; 4],
        model: usize,
    },
    EkvMosfet {
        name: String,
        nodes: [String; 4],
        model: usize,
    },
    Psp103Mosfet {
        name: String,
        nodes: [String; 4],
        model: usize,
    },
    PowerMosfet {
        name: String,
        nodes: [String; 3],
        model: usize,
    },
    Plugin {
        name: String,
        nodes: Vec<String>,
        model: usize,
    },
    Behavioral {
        name: String,
        nodes: [String; 2],
        source: BehavioralSource,
    },
    TransmissionLine {
        name: String,
        nodes: [String; 4],
        line: TransmissionLine,
    },
    TouchstoneNPort {
        name: String,
        ports: Vec<[String; 2]>,
        spec: TouchstoneNPortSpec,
    },
}

/// Parsed SPICE deck with semiconductor models, `.param` expressions, `.temp`, `.ac`, `.tran`,
/// `.options`, and pre-extracted small-signal AC source phasors.
pub struct NonlinearDeck {
    title: Option<Box<str>>,
    linear_deck: String,
    temperature: ThermodynamicTemperature,
    ac: Option<AcSpec>,
    sp: Option<AcSpec>,
    tran: Option<TranSpec>,
    measures: Vec<TranMeasure>,
    noise: Option<(NoiseSpec, AcSpec)>,
    pz: Option<PoleZeroSpec>,
    tf: Option<TransferFunctionSpec>,
    sens: Option<SensitivitySpec>,
    disto: Option<DistoSpec>,
    ic: InitialConditions,
    /// The same with the values of `IC=`, for a transient with `uic`.
    from_zero: InitialConditions,
    /// A part with `IC=`.
    charged_part: Option<String>,
    /// Whether the transient of the deck has `uic`.
    uic: bool,
    flicker: Vec<FlickerNoise>,
    options: NewtonOptions,
    ac_sources: Vec<(Box<str>, AcExcitation)>,
    distof1_sources: Vec<(Box<str>, AcExcitation)>,
    distof2_sources: Vec<(Box<str>, AcExcitation)>,
    ports: Vec<RfPort>,
    diodes: Vec<DiodeModel>,
    bipolars: Vec<Bipolar>,
    mosfets: Vec<Mosfet>,
    ekv_mosfets: Vec<EkvMosfet>,
    psp103_mosfets: Vec<Psp103>,
    power_mosfets: Vec<PowerMosfet>,
    plugins: Vec<AssertUnwindSafe<Arc<dyn CompactModelPlugin>>>,
    devices: Vec<DeviceSpec>,
    /// A device and the parameter whose charge its model leaves out.
    uncharged: Option<(String, &'static str)>,
    /// Value over the written one of parts with `M`, `SCALE` or `TC`, by lower-case name.
    factors: Vec<(String, f64)>,
    /// Values of the parameters outside subcircuits.
    parameters: Params<'static>,
}

/// Values that replace those of a deck.
#[derive(Clone, Copy, Default)]
pub(crate) struct Overrides<'a> {
    /// Values for `.param` definitions outside subcircuits, and through them for all that
    /// depends on them.
    pub parameters: &'a [(String, f64)],
    /// Temperature of the circuit in °C.
    pub celsius: Option<f64>,
    /// Reference model temperature (`tnom`) in °C.
    pub tnom_celsius: Option<f64>,
}

impl Overrides<'_> {
    /// Read the deck with these values. Each parameter must be one of the deck.
    pub fn read(self, text: &str) -> Result<NonlinearDeck, ParseError> {
        NonlinearDeck::read(text, None, self)
    }

    fn given(self) -> Result<HashMap<String, f64>, ParseError> {
        let mut given = HashMap::new();
        for (name, value) in self.parameters {
            if !value.is_finite() {
                let message = format!("the value for parameter '{name}' is not finite");
                return Err(ParseError::new(1, message));
            }
            if given.insert(name.to_ascii_lowercase(), *value).is_some() {
                let message = format!("two values for parameter '{name}'");
                return Err(ParseError::new(1, message));
            }
        }
        Ok(given)
    }
}

/// Parse a SPICE nonlinear deck from text.
pub fn parse_nonlinear(text: &str) -> Result<NonlinearDeck, ParseError> {
    NonlinearDeck::read(text, None, Overrides::default())
}

/// Parse a SPICE nonlinear deck from a file path, which `.include` paths are relative to.
pub fn parse_nonlinear_file(path: impl AsRef<Path>) -> Result<NonlinearDeck, FileError> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|err| FileError {
        path: path.to_path_buf(),
        error: ParseError::new(1, err.to_string()),
    })?;
    NonlinearDeck::read(&text, Some(path), Overrides::default()).map_err(|error| FileError {
        path: path.to_path_buf(),
        error,
    })
}

fn nonlinear_title(text: &str) -> Option<&str> {
    if let Some(t) = title::title(text) {
        return Some(t);
    }
    let line = text.lines().next()?.trim();
    let words: Vec<&str> = line.split_whitespace().collect();
    let first = *words.first()?;
    if first.starts_with(['*', '.', '+']) || line.contains(['{', '=']) {
        return None;
    }
    let has_waveform_or_ac_dc = words.iter().any(|w| {
        w.eq_ignore_ascii_case("ac") || w.eq_ignore_ascii_case("dc") || super::waveform::opens(w)
    });
    if !has_waveform_or_ac_dc && words.len() > 5 && !first.contains(|c: char| c.is_ascii_digit()) {
        return Some(line);
    }
    None
}

/// Whether a card holds arithmetic or a parameter without a unit, neither of which the typed
/// `.param` values of the linear reader have.
fn computes(card: &str) -> bool {
    let operator = |text: &str| {
        // The sign of a number or of its exponent is no operator.
        let mut before = 'e';
        text.trim().chars().any(|c| {
            let sign = matches!(c, '+' | '-') && !matches!(before, 'e' | 'E');
            before = c;
            sign || matches!(c, '*' | '/' | '^' | '(' | '{')
        })
    };
    let mut braced = card.split('{').skip(1).filter_map(|s| s.split('}').next());
    let bare = |body: &str| {
        let words = body.split_whitespace();
        words.clone().count() == 0
            || words
                .map(|word| word.split_once('='))
                .any(|pair| pair.is_none_or(|(_, value)| Value::literal_dim(value).is_err()))
    };
    braced.any(operator) || strip_directive(card, ".param").is_some_and(bare)
}

/// Whether only [`parse_nonlinear`] reads a deck: one with `.model`, `D`, `Q`, `M`, `B`,
/// `.options`, `.temp`, `.ac`, `.func`, `.global`, arithmetic, parameters without a unit, fields
/// such as `M` and `TC` of R, C and L, or `VALUE`, `TABLE` and `POLY`.
pub fn looks_nonlinear(text: &str) -> bool {
    let titled = nonlinear_title(text).is_some();
    cards_look_nonlinear(text.lines().skip(usize::from(titled)).map(super::code))
}

/// Whether only [`parse_nonlinear_file`] reads a deck with the files that it includes, see
/// [`looks_nonlinear`].
pub fn file_looks_nonlinear(path: impl AsRef<Path>) -> std::io::Result<bool> {
    let path = path.as_ref();
    let text = fs::read_to_string(path)?;
    let mut lines = Vec::new();
    let mut open: Vec<PathBuf> = fs::canonicalize(path).into_iter().collect();
    let titled = nonlinear_title(&text).is_some();
    // Both readers report a file that is missing or includes itself.
    let whole = gather(&text, titled, Some(path), None, &mut open, &mut lines);
    Ok(looks_nonlinear(&text)
        || whole.is_ok() && cards_look_nonlinear(lines.iter().map(|line| &*line.text)))
}

fn cards_look_nonlinear<'c>(cards: impl Iterator<Item = &'c str>) -> bool {
    let mut in_control = false;
    let mut found = false;
    for card in cards {
        let Some(head) = card.split_whitespace().next() else {
            continue;
        };
        let is = |names: &[&str]| names.iter().any(|name| head.eq_ignore_ascii_case(name));
        let last = || card.split_whitespace().next_back().unwrap_or("");
        found |= is(&[".tran", "tran"]) && last().eq_ignore_ascii_case("uic");
        if head.starts_with('*') {
            continue;
        }
        if is(&[".control", ".endc"]) {
            in_control = is(&[".control"]);
        } else if in_control {
            found |= is(&[
                "ac", "sp", "noise", "pz", "tf", "sens", "disto", "option", "options",
            ]);
        } else {
            let has_portnum = head.starts_with(['V', 'v'])
                && card.split_whitespace().skip(3).any(|w| {
                    w.eq_ignore_ascii_case("portnum")
                        || w.split_once('=')
                            .is_some_and(|(k, _)| k.eq_ignore_ascii_case("portnum"))
                });
            found |= is(&[
                ".model", ".options", ".option", ".temp", ".ac", ".sp", ".noise", ".pz", ".tf",
                ".sens", ".disto", ".ic", ".func", ".global",
            ]) || conditions::belongs(card.trim_start())
                || super::controlled::form(card).is_some()
                || super::passive::has_fields(card)
                || head.starts_with([
                    'D', 'd', 'Q', 'q', 'J', 'j', 'M', 'm', 'Z', 'z', 'B', 'b', 'T', 't', 'O', 'o',
                    'S', 's', 'W', 'w',
                ])
                || has_portnum
                || computes(card);
        }
    }
    found
}

/// Commands of a `.control` block that show or store results, or start the analyses that
/// the block or the deck states.
const COMMANDS: [&str; 20] = [
    "op",
    "set",
    "unset",
    "wrdata",
    "write",
    "save",
    "let",
    "plot",
    "print",
    "run",
    "quit",
    "echo",
    "end",
    "linearize",
    "setplot",
    "setscale",
    "destroy",
    "display",
    "listing",
    "version",
];

/// Directives that show or store results.
const SHOWS: [&str; 5] = [".print", ".plot", ".save", ".probe", ".width"];

/// Options of the numerical methods of SPICE, which have no counterpart in these solvers.
const METHOD_OPTIONS: [&str; 26] = [
    "chgtol",
    "trtol",
    "itl3",
    "itl4",
    "itl5",
    "itl6",
    "method",
    "maxord",
    "xmu",
    "pivtol",
    "pivrel",
    "gminsteps",
    "srcsteps",
    "numdgt",
    "noacct",
    "acct",
    "list",
    "node",
    "nomod",
    "nopage",
    "opts",
    "post",
    "interp",
    "savecurrents",
    "noopiter",
    "klu",
];

/// Evaluated updates produced by a single `.control` `option` / `options` command.
#[derive(Clone, Copy, Default)]
pub(super) struct OptionUpdates {
    pub current_absolute: Option<ElectricCurrent>,
    pub voltage_absolute: Option<ElectricPotential>,
    pub relative: Option<Dimensionless>,
    pub leakage: Option<ElectricConductance>,
    pub max_iterations: Option<usize>,
    pub temp_celsius: Option<f64>,
    pub tnom_celsius: Option<f64>,
}

/// Temperatures and tolerances that `.options` and `.temp` set.
struct Settings {
    solver: NewtonOptions,
    /// Temperature of the circuit and reference of the models in °C.
    celsius: [Option<f64>; 2],
}

impl Settings {
    fn temperature(&mut self, at: usize, celsius: f64) -> Result<(), String> {
        if !(celsius.is_finite() && celsius > -CELSIUS_OFFSET) {
            return Err("a temperature must be above -273.15 C".into());
        }
        if self.celsius[at].replace(celsius).is_some() {
            return Err("the temperature is given twice".into());
        }
        Ok(())
    }

    fn read(&mut self, rest: &str, params: &Params<'_>) -> Result<(), String> {
        let updates = Self::parse_updates(rest, params)?;
        if let Some(c) = updates.temp_celsius {
            self.temperature(0, c)?;
        }
        if let Some(c) = updates.tnom_celsius {
            self.temperature(1, c)?;
        }
        if let Some(v) = updates.leakage {
            self.solver.leakage = v;
        }
        if let Some(v) = updates.relative {
            self.solver.relative = v;
        }
        if let Some(v) = updates.current_absolute {
            self.solver.current_absolute = v;
        }
        if let Some(v) = updates.voltage_absolute {
            self.solver.voltage_absolute = v;
        }
        if let Some(v) = updates.max_iterations {
            self.solver.max_iterations = v;
        }
        Ok(())
    }

    fn parse_updates(rest: &str, params: &Params<'_>) -> Result<OptionUpdates, String> {
        let expanded = expand(rest, params)?;
        let mut out = OptionUpdates::default();
        for word in expanded.split_whitespace() {
            let (name, value) = word
                .split_once('=')
                .map_or((word, None), |(name, value)| (name, Some(value)));
            let name = name.to_ascii_lowercase();
            if METHOD_OPTIONS.contains(&name.as_str()) {
                continue;
            }
            let value = value.ok_or_else(|| format!("option '{name}' is not supported"))?;
            let value = params.eval_token(value)?;
            if name != "temp" && name != "tnom" && !(value.is_finite() && value > 0.) {
                return Err(format!("option '{name}' must be positive"));
            }
            match name.as_str() {
                "temp" => {
                    if !(value.is_finite() && value > -CELSIUS_OFFSET) {
                        return Err("a temperature must be above -273.15 C".into());
                    }
                    if out.temp_celsius.replace(value).is_some() {
                        return Err("the temperature is given twice".into());
                    }
                }
                "tnom" => {
                    if !(value.is_finite() && value > -CELSIUS_OFFSET) {
                        return Err("a temperature must be above -273.15 C".into());
                    }
                    if out.tnom_celsius.replace(value).is_some() {
                        return Err("the temperature is given twice".into());
                    }
                }
                "gmin" => out.leakage = Some(ElectricConductance::from_base(value)),
                "reltol" => out.relative = Some(Dimensionless::from_base(value)),
                "abstol" => out.current_absolute = Some(ElectricCurrent::from_base(value)),
                "vntol" => out.voltage_absolute = Some(ElectricPotential::from_base(value)),
                "itl1" | "itl2" => {
                    if value < 1.0 || value.fract() != 0.0 || value > usize::MAX as f64 {
                        return Err(format!("option '{name}' must be a positive integer"));
                    }
                    out.max_iterations = Some(value as usize);
                }
                _ => return Err(format!("option '{name}' is not supported")),
            }
        }
        Ok(out)
    }
}

/// Requests for one kind of analysis: that of a directive, and that of a `.control` block,
/// which has precedence.
#[derive(Default)]
struct Request([Option<Line>; 2]);

impl Request {
    fn put(&mut self, control: bool, origin: &Origin, rest: &str) -> Result<(), String> {
        let line = Line {
            origin: origin.clone(),
            text: rest.into(),
        };
        if self.0[usize::from(control)].replace(line).is_some() {
            return Err("one deck can hold one analysis of a kind".into());
        }
        Ok(())
    }

    fn take(self) -> Option<Line> {
        let [directive, control] = self.0;
        control.or(directive)
    }
}

/// Where a card comes from: a line of the root file, and the place inside an included file.
#[derive(Clone, Debug)]
pub(super) struct Origin {
    pub(super) line: usize,
    pub(super) file: String,
}

impl Origin {
    /// Name of the line for a message about another one.
    fn place(&self) -> String {
        match self.file.trim_end_matches([':', ' ']) {
            "" => format!("line {}", self.line),
            inside => inside.into(),
        }
    }

    pub(super) fn error(&self, message: impl std::fmt::Display) -> ParseError {
        ParseError::new(self.line, format!("{}{message}", self.file))
    }
}

/// A card without its comment, joined with its continuation lines.
#[derive(Clone, Debug)]
pub(super) struct Line {
    pub(super) origin: Origin,
    pub(super) text: String,
}

/// Gather a deck and all `.include`d files into logical cards preserving original source origins.
pub(super) fn gather_deck(
    text: &str,
    path: Option<&Path>,
) -> Result<(Option<String>, Vec<Line>), ParseError> {
    let deck_title = nonlinear_title(text).map(str::to_owned);
    let mut lines = Vec::new();
    let mut open: Vec<PathBuf> = path
        .and_then(|p| fs::canonicalize(p).ok())
        .into_iter()
        .collect();
    gather(
        text,
        deck_title.is_some(),
        path,
        None,
        &mut open,
        &mut lines,
    )?;
    Ok((deck_title, lines))
}

/// Read the cards of a file and of the files that it includes.
fn gather(
    text: &str,
    titled: bool,
    path: Option<&Path>,
    parent: Option<&Origin>,
    open: &mut Vec<PathBuf>,
    out: &mut Vec<Line>,
) -> Result<(), ParseError> {
    let shown = path.map(|p| p.display().to_string()).unwrap_or_default();
    // An error inside an included file names the line that includes it, and its own.
    let origin = |line: usize| match parent {
        None => Origin {
            line,
            file: String::new(),
        },
        Some(root) => Origin {
            line: root.line,
            file: format!("{shown}:{line}: "),
        },
    };
    let cards = Cards::read(text, titled).map_err(|e| origin(e.line).error(e.message))?;
    for (line, card) in cards.iter() {
        let origin = origin(line);
        let Some(name) = strip_directive(card, ".include") else {
            out.push(Line {
                origin,
                text: card.into(),
            });
            continue;
        };
        let name = name.trim_matches(['"', '\'']);
        if name.is_empty() {
            return Err(origin.error(".include expects a file"));
        }
        let folder = path.and_then(Path::parent);
        let target = folder.map_or_else(|| PathBuf::from(name), |folder| folder.join(name));
        let read =
            fs::canonicalize(&target).and_then(|full| Ok((fs::read_to_string(&full)?, full)));
        let (text, full) = read.map_err(|e| origin.error(format!(".include '{name}': {e}")))?;
        if open.contains(&full) || open.len() >= MAX_DEPTH {
            return Err(origin.error(format!(".include '{name}' includes itself")));
        }
        open.push(full);
        gather(&text, false, Some(&target), Some(&origin), open, out)?;
        open.pop();
    }
    Ok(())
}

/// Definition of a subcircuit, with those inside it.
#[derive(Debug)]
struct Subcircuit {
    origin: Origin,
    ports: Vec<String>,
    /// Defaults of its parameters.
    defaults: expr::Definitions,
    body: Vec<Line>,
    /// Whether some cards of the body depend on a condition.
    conditional: bool,
    inner: Definitions,
}

type Definitions = HashMap<String, Subcircuit>;

/// Separate the subcircuits of a scope from its other cards.
fn define(lines: Vec<Line>) -> Result<(Vec<Line>, Definitions), ParseError> {
    let (mut rest, mut found) = (Vec::new(), Definitions::new());
    let mut lines = lines.into_iter();
    let mut conditionals = 0_usize;
    while let Some(line) = lines.next() {
        conditionals += usize::from(conditions::starts(&line.text));
        conditionals -= usize::from(conditionals > 0 && conditions::ends(&line.text));
        let Some(header) = strip_directive(&line.text, ".subckt") else {
            rest.push(line);
            continue;
        };
        if conditionals > 0 {
            let message = "a .subckt within another one cannot be in a branch of .if";
            return Err(line.origin.error(message));
        }
        let header = header.trim_start();
        let name_end = header.find(char::is_whitespace).unwrap_or(header.len());
        let name = &header[..name_end];
        if name.is_empty() {
            return Err(line.origin.error(".subckt expects a name"));
        }
        let name = name.to_ascii_lowercase();
        let (raw_ports, defaults_str) = split_positional_and_params(&header[name_end..]);
        let ports: Vec<String> = raw_ports.into_iter().map(str::to_ascii_lowercase).collect();
        let defaults = if defaults_str.is_empty() {
            Vec::new()
        } else {
            expr::definitions(defaults_str).map_err(|e| line.origin.error(e))?
        };
        let distinct: HashSet<&String> = ports.iter().collect();
        if distinct.len() != ports.len() {
            return Err(line.origin.error("the ports must be distinct"));
        }
        let (origin, mut body, mut depth) = (line.origin, Vec::new(), 1);
        for inner in lines.by_ref() {
            if strip_directive(&inner.text, ".subckt").is_some() {
                depth += 1;
            } else if strip_directive(&inner.text, ".ends").is_some() {
                depth -= 1;
            }
            if depth == 0 {
                break;
            }
            body.push(inner);
        }
        if depth != 0 {
            return Err(origin.error(format!("unterminated .subckt '{name}'")));
        }
        let (body, inner) = define(body)?;
        let definition = Subcircuit {
            origin: origin.clone(),
            ports,
            defaults,
            conditional: body.iter().any(|line| conditions::belongs(&line.text)),
            body,
            inner,
        };
        if found.insert(name.clone(), definition).is_some() {
            return Err(origin.error(format!("duplicate subcircuit '{name}'")));
        }
    }
    Ok((rest, found))
}

fn ground(node: &str) -> bool {
    node == "0" || node.eq_ignore_ascii_case("gnd")
}

/// What one level of nested definitions declares.
#[derive(Clone)]
struct Level<'d> {
    definitions: &'d Definitions,
    /// Full name of every model.
    models: Rc<HashMap<String, String>>,
}

/// Names that are valid in the deck or in one instance of a subcircuit.
///
/// Subcircuits and models come from the place of the definition, but values of parameters
/// from the instance, as in ngspice.
struct Scope<'d, 'o> {
    /// Path of the instance, empty for the deck.
    path: String,
    /// Unique identifier for this scope instance (`0` for the top-level deck).
    scope_id: usize,
    ports: HashMap<String, String>,
    params: Params<'o>,
    /// From the outermost level to the innermost.
    levels: Vec<Level<'d>>,
    /// Borrow the local names from the scope lines only when branch resolution needs them.
    lines: &'d [Line],
    local_parts: OnceCell<HashSet<Folded<'d>>>,
}

impl Scope<'_, '_> {
    /// Whether a line of this scope itself is a part with this name.
    fn has_part(&self, name: &str) -> bool {
        let parts = self
            .local_parts
            .get_or_init(|| collect_local_parts(self.lines));
        parts.contains(&Folded(name))
    }

    /// Check local references before either forwarding a top-level card or
    /// qualifying the windings of an instance. The last operand is the factor.
    fn check_windings<'a>(
        &self,
        mut operands: impl DoubleEndedIterator<Item = &'a str>,
    ) -> Result<(), String> {
        let (Some(_factor), Some(a), Some(b)) =
            (operands.next_back(), operands.next(), operands.next())
        else {
            return Err("expected Kname L1 L2 [L3 ...] factor".into());
        };
        for word in [a, b].into_iter().chain(operands) {
            if !word.starts_with(['L', 'l']) || !self.has_part(word) {
                return Err(format!("no inductor {word} to couple"));
            }
        }
        Ok(())
    }

    /// Full name of a part. Its first letter must stay the first, because it tells its kind.
    ///
    /// Preserves `/` path separators, appends a unique `/<scope_id>` disambiguator before any
    /// `#...` tag (such as `#load`), and avoids introducing `#` into normal part names so `.NOISE`
    /// and `.SENS` conventions remain intact while sibling/nested subcircuits (`X1/X2` vs `X1_X2`)
    /// and top-level parts cannot collide across scopes.
    fn part(&self, name: &str) -> String {
        if self.path.is_empty() {
            return name.into();
        }
        match name.split_at_checked(1) {
            Some((kind, rest)) => {
                let (base, tag) = match rest.find('#') {
                    Some(i) => (&rest[..i], &rest[i..]),
                    None => (rest, ""),
                };
                format!("{kind}_{}_{base}/{}{tag}", self.path, self.scope_id)
            }
            None => name.into(),
        }
    }

    fn model(&self, name: &str) -> Option<&String> {
        let name = name.to_ascii_lowercase();
        self.levels
            .iter()
            .rev()
            .find_map(|level| level.models.get(&name))
    }
}

/// Collect case-insensitive local part names without copying the names or their text.
fn collect_local_parts(lines: &[Line]) -> HashSet<Folded<'_>> {
    let mut out = HashSet::new();
    let mut in_control = false;
    for Line { text, .. } in lines {
        let trimmed = text.trim();
        if trimmed.is_empty() {
            continue;
        }
        let first = trimmed.split_whitespace().next().unwrap_or("");
        if in_control {
            if first.eq_ignore_ascii_case(".endc") {
                in_control = false;
            }
            continue;
        }
        if first.eq_ignore_ascii_case(".control") {
            in_control = true;
            continue;
        }
        if first.eq_ignore_ascii_case(".end") {
            break;
        }
        if !first.starts_with('.') && !first.starts_with(['X', 'x']) {
            out.insert(Folded(first));
        }
    }
    out
}

/// Read `I=expression` or `V=expression`.
fn behavioral(text: &str, params: &Params<'_>) -> Result<(char, BehavioralExpr), String> {
    let (kind, expression) = text
        .split_once('=')
        .ok_or("a B source expects I=expression or V=expression")?;
    let kind = match kind.trim() {
        "I" | "i" => 'I',
        "V" | "v" => 'V',
        other => return Err(format!("a B source has no '{other}'")),
    };
    Ok((kind, BehavioralExpr::parse_with_params(expression, params)?))
}

/// Put the values of `{expr}` in place, and remove the space around `=`.
fn expand(card: &str, params: &Params<'_>) -> Result<String, String> {
    if !card.contains('{') {
        return Ok(tighten(card));
    }
    let mut out = String::with_capacity(card.len());
    let mut rest = card;
    while let Some(open) = rest.find('{') {
        out.push_str(&rest[..open]);
        let mut depth = 0_usize;
        let close = rest[open..].char_indices().find(|&(_, c)| {
            match c {
                '{' => depth += 1,
                '}' => depth -= 1,
                _ => {}
            }
            depth == 0
        });
        let close = open + close.ok_or("unterminated '{'")?.0;
        let value = params.eval(&rest[open + 1..close])?;
        write!(out, "{value:e}").map_err(|e| e.to_string())?;
        rest = &rest[close + 1..];
    }
    out.push_str(rest);
    Ok(tighten(&out))
}

/// Split leading positional tokens (ports/nodes/model) from trailing `name=value` assignments,
/// stopping at an optional `params:` keyword or at the first `name=value` (including `name = value`).
fn split_positional_and_params(text: &str) -> (Vec<&str>, &str) {
    let mut positional = Vec::new();
    let mut rest = text.trim_start();
    while !rest.is_empty() {
        let tok_end = rest.find(char::is_whitespace).unwrap_or(rest.len());
        let tok = &rest[..tok_end];
        let after = rest[tok_end..].trim_start();
        if tok
            .get(..7)
            .is_some_and(|head| head.eq_ignore_ascii_case("params:"))
        {
            let params_tail = if tok.len() == 7 { after } else { &rest[7..] };
            return (positional, params_tail);
        }
        if tok.contains('=') || after.starts_with('=') {
            return (positional, rest);
        }
        positional.push(tok);
        rest = after;
    }
    (positional, "")
}

/// Remove the space around `=`.
fn tighten(card: &str) -> String {
    let mut parts = card.split('=').map(str::trim);
    let mut out = String::with_capacity(card.len());
    out.extend(parts.next());
    for part in parts {
        out.push('=');
        out.push_str(part);
    }
    out
}

/// Split whitespace-separated tokens while preserving single- or double-quoted spans
/// (for Touchstone `file="path with spaces.s2p"` arguments) and `{expr}` brace spans,
/// coalescing whitespace around top-level `=` key-value separators without mutating
/// spaces inside quotes or braces.
fn split_quoted_tokens(text: &str) -> Result<Vec<String>, String> {
    let mut raw = Vec::new();
    let mut current = String::new();
    let mut quote: Option<char> = None;
    let mut brace_depth = 0usize;
    for c in text.chars() {
        match quote {
            Some(q) => {
                current.push(c);
                if c == q {
                    quote = None;
                }
            }
            None if c == '"' || c == '\'' => {
                quote = Some(c);
                current.push(c);
            }
            None if c == '{' => {
                brace_depth += 1;
                current.push(c);
            }
            None if c == '}' => {
                brace_depth = brace_depth
                    .checked_sub(1)
                    .ok_or_else(|| "unmatched '}' in card expression".to_owned())?;
                current.push(c);
            }
            None if c.is_whitespace() && brace_depth == 0 => {
                if !current.is_empty() {
                    raw.push(std::mem::take(&mut current));
                }
            }
            None => current.push(c),
        }
    }
    if quote.is_some() {
        return Err("unterminated quoted string".into());
    }
    if brace_depth != 0 {
        return Err("unterminated '{' expression".into());
    }
    if !current.is_empty() {
        raw.push(current);
    }

    let mut tokens: Vec<String> = Vec::with_capacity(raw.len());
    for tok in raw {
        if tok == "=" {
            if let Some(prev) = tokens.last_mut()
                && !prev.contains('=')
            {
                prev.push('=');
                continue;
            }
            tokens.push(tok);
        } else if tok.starts_with('=') {
            if let Some(prev) = tokens.last_mut()
                && !prev.contains('=')
            {
                prev.push_str(&tok);
                continue;
            }
            tokens.push(tok);
        } else if let Some(prev) = tokens.last_mut()
            && prev.ends_with('=')
            && prev.find('=') == Some(prev.len() - 1)
        {
            prev.push_str(&tok);
        } else {
            tokens.push(tok);
        }
    }
    Ok(tokens)
}

/// Excitations (`AC`, `DISTOF1`, `DISTOF2`) and optional RF port attributes of a V or I card.
struct SourceExcitations {
    ac: Option<AcExcitation>,
    distof1: Option<AcExcitation>,
    distof2: Option<AcExcitation>,
    port: Option<PortAttr>,
}

fn to_excitation(kind: u8, (size, degrees): (f64, f64)) -> AcExcitation {
    let (sin, cos) = degrees.to_radians().sin_cos();
    let phasor = Complex64::new(size * cos, size * sin);
    if kind == b'V' {
        AcExcitation::Voltage(ElectricPotential::from_base(phasor))
    } else {
        AcExcitation::Current(ElectricCurrent::from_base(phasor))
    }
}

/// Extract `AC`, `DISTOF1`, `DISTOF2` excitations and RF port attributes of a V or I card.
fn excitations(kind: u8, words: &str, params: &Params<'_>) -> Result<SourceExcitations, String> {
    let unit = if kind == b'V' {
        Unit::Volt
    } else {
        Unit::Ampere
    };
    // The nodes come before the values. The linear reader reports missing ones.
    let mut fields = Vec::new();
    super::split_brace_fields_into(words, &mut fields)?;
    if fields.len() < 3 {
        return Ok(SourceExcitations {
            ac: None,
            distof1: None,
            distof2: None,
            port: None,
        });
    }
    let parsed = Source::read_with_ohm(&fields[2..], unit, |tok| {
        Unit::Ohm.number(tok).or_else(|_| params.eval_token(tok))
    })?;
    Ok(SourceExcitations {
        ac: parsed.phasor.map(|p| to_excitation(kind, p)),
        distof1: parsed.distof1.map(|p| to_excitation(kind, p)),
        distof2: parsed.distof2.map(|p| to_excitation(kind, p)),
        port: parsed.port,
    })
}

/// A device card whose model waits for the temperatures of the whole deck.
struct Device {
    origin: Origin,
    name: String,
    nodes: Vec<String>,
    model: String,
    arguments: Arguments,
}

/// Definitions of subcircuits within each other. Each level takes a part of the stack.
const NESTED: usize = 256;

/// Parts of the flat deck.
#[derive(Default)]
struct Parts {
    base_dir: Option<PathBuf>,
    /// Nodes of `.global`, by lower-case name.
    global: HashSet<String>,
    models: HashMap<String, Card>,
    devices: Vec<Device>,
    behavioral: Vec<DeviceSpec>,
    linear: Vec<Line>,
    sources: Vec<(Box<str>, AcExcitation)>,
    distof1_sources: Vec<(Box<str>, AcExcitation)>,
    distof2_sources: Vec<(Box<str>, AcExcitation)>,
    ports: Vec<(Origin, RfPort)>,
    names: HashSet<String>,
    instances: usize,
    next_scope_id: usize,
    /// Nodes of the deck that could have the name of an inner node, and the inner nodes.
    written: HashMap<String, Origin>,
    inner: HashSet<String>,
    /// Top-level parts that could collide with mangled subcircuit part names, and inner parts.
    written_parts: HashMap<String, Origin>,
    inner_parts: HashSet<String>,
}

/// Move `node` behind a resistance of `ohms` if that is not zero. Gives its card.
fn lead(
    inner: &mut HashSet<String>,
    name: &str,
    end: &str,
    ohms: f64,
    node: &mut String,
) -> Option<String> {
    (ohms > 0.).then(|| {
        let behind = format!("{name}#{end}");
        let card = format!("R{behind} {node} {behind} {ohms:e}");
        inner.insert(behind.to_ascii_lowercase());
        *node = behind;
        card
    })
}

impl Parts {
    /// Parameters of a scope, each of which can stand after its use. The body of a subcircuit
    /// has precedence over the defaults of its header, which can use the names of the body.
    fn params<'o>(
        outer: Option<&'o Params<'o>>,
        given: HashMap<String, f64>,
        dimensions: Option<expr::Dimensions>,
        header: Option<&Subcircuit>,
        lines: &[Line],
    ) -> Result<Params<'o>, ParseError> {
        let (mut entries, mut origins) = (Vec::new(), Vec::new());
        if let Some(header) = header {
            entries.extend(header.defaults.iter().cloned());
            origins.resize(entries.len(), &header.origin);
        }
        for Line { origin, text } in lines {
            if let Some(rest) = strip_directive(text, ".param") {
                entries.extend(expr::definitions(rest).map_err(|e| origin.error(e))?);
                origins.resize(entries.len(), origin);
            }
        }
        Params::bind(outer, given, &entries, dimensions)
            .map_err(|(at, e)| origins[at].error(format!("parameter '{}': {e}", entries[at].0)))
    }

    /// Read the models of a scope. Gives their full names.
    fn declare(
        &mut self,
        path: &str,
        params: &Params<'_>,
        lines: &[Line],
    ) -> Result<Rc<HashMap<String, String>>, ParseError> {
        let mut own = HashMap::new();
        for Line { origin, text } in lines {
            let Some(rest) = strip_directive(text, ".model") else {
                continue;
            };
            let read = expand(rest, params).and_then(|r| Card::read(&r, params, origin.place()));
            let (name, card) = read.map_err(|e| origin.error(format!(".model: {e}")))?;
            let full = if path.is_empty() {
                name.clone()
            } else {
                format!("{path}/{name}").to_ascii_lowercase()
            };
            if self.models.insert(full.clone(), card).is_some() {
                return Err(origin.error(format!("duplicate model '{full}'")));
            }
            own.insert(name, full);
        }
        Ok(Rc::new(own))
    }

    /// Full name of a node.
    fn node(&mut self, scope: &Scope<'_, '_>, origin: &Origin, name: &str) -> String {
        if scope.path.is_empty() {
            if name.contains(['/', '#']) {
                let entry = self.written.entry(name.to_ascii_lowercase());
                entry.or_insert_with(|| origin.clone());
            }
            return name.into();
        }
        if ground(name) {
            return "0".into();
        }
        let lower = name.to_ascii_lowercase();
        if let Some(outer) = scope.ports.get(&lower) {
            return outer.clone();
        }
        if self.global.contains(&lower) {
            return lower;
        }
        let full = format!("{}/{name}", scope.path);
        self.inner.insert(full.to_ascii_lowercase());
        full
    }

    /// Refuse a node or part of the deck with the name of one inside a subcircuit or a transistor,
    /// because the two would be joined.
    fn separate(&self) -> Result<(), ParseError> {
        if let Some((node, origin)) = self
            .written
            .iter()
            .find(|(node, _)| self.inner.contains(*node))
        {
            return Err(origin.error(format!(
                "node '{node}' has the name of a node inside a part"
            )));
        }
        if let Some((part, origin)) = self
            .written_parts
            .iter()
            .find(|(part, _)| self.inner_parts.contains(*part))
        {
            return Err(origin.error(format!(
                "part '{part}' has the name of a part inside a subcircuit"
            )));
        }
        Ok(())
    }

    fn record_part_name(&mut self, scope: &Scope<'_, '_>, origin: &Origin, name: &str) {
        if scope.path.is_empty() {
            if name.contains(['/', '#']) {
                self.written_parts
                    .entry(name.to_ascii_lowercase())
                    .or_insert_with(|| origin.clone());
            }
        } else {
            self.inner_parts.insert(name.to_ascii_lowercase());
        }
    }

    /// Place a part, or all parts of a subcircuit.
    fn place(
        &mut self,
        scope: &Scope<'_, '_>,
        origin: &Origin,
        text: &str,
        depth: usize,
    ) -> Result<(), ParseError> {
        let err = |message: String| origin.error(message);
        self.instances += 1;
        if self.instances > MAX_PARTS {
            return Err(err(format!("the deck has more than {MAX_PARTS} parts")));
        }
        let trimmed = text.trim();
        let first_end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
        let first = &trimmed[..first_end];
        if first.starts_with(['X', 'x']) {
            return self.instance(scope, origin, first, &trimmed[first_end..], depth);
        }
        let measured = first.starts_with(['S', 's']) && {
            let model = trimmed.split_whitespace().nth(5);
            !model.is_some_and(|word| {
                let model = scope.model(word);
                model.is_some_and(|m| matches!(self.models[m].kind, Kind::Switch(_)))
            })
        };
        if measured {
            let name = scope.part(first);
            self.record_part_name(scope, origin, &name);
            if !self.names.insert(name.to_ascii_lowercase()) {
                return Err(err(format!("duplicate element name '{name}'")));
            }
            return self
                .touchstone_card(scope, origin, &name, &trimmed[first_end..])
                .map_err(|e| err(format!("{name}: {e}")));
        }
        // The braces of a B source belong to its expression.
        let form = super::controlled::form(trimmed);
        let card = if super::device::is_coupling(first) {
            // Scope the winding names in part() exactly as for a literal K card.
            // The scalar SPICE expander would silently discard labelled units.
            scope
                .params
                .coupling_card(trimmed)
                .map_err(|e| format!("{first}: {e}"))
        } else if let Some((form, text)) = form {
            let kind = first.as_bytes()[0].to_ascii_uppercase();
            let source = if matches!(kind, b'E' | b'H') {
                'V'
            } else {
                'I'
            };
            let mut words = trimmed.split_whitespace();
            let place: Vec<&str> = words.by_ref().take(3).collect();
            super::controlled::expression(kind, form, text, |text| expand(text, &scope.params))
                .map(|text| format!("{} {source}={text}", place.join(" ")))
                .map_err(|e| format!("{first}: {e}"))
        } else if trimmed.starts_with(['B', 'b']) {
            Ok(tighten(trimmed))
        } else {
            expand(trimmed, &scope.params)
        };
        let card = card.map_err(err)?;
        let mut words = card.split_whitespace();
        let label = words.next().ok_or_else(|| err("expected a part".into()))?;
        if label.starts_with('.') {
            return Err(err(format!("unsupported directive '{label}'")));
        }
        // Top-level R/L/C and K cards already have their final spelling after
        // expression expansion. Keep the owned card instead of constructing
        // strings per terminal and rebuilding it. Names with internal separators
        // still need collision tracking through node() on the general path.
        let kind = label.as_bytes()[0].to_ascii_uppercase();
        let flat = scope.path.is_empty()
            && matches!(kind, b'R' | b'L' | b'C' | b'K')
            && !card.contains(['/', '#']);
        let scoped;
        let name = if flat {
            label
        } else {
            scoped = scope.part(label);
            self.record_part_name(scope, origin, &scoped);
            &scoped
        };
        if !self.names.insert(name.to_ascii_lowercase()) {
            return Err(err(format!("duplicate element name '{name}'")));
        }
        if flat {
            if kind == b'K' {
                scope
                    .check_windings(words)
                    .map_err(|e| err(format!("{name}: {e}")))?;
            }
            self.linear.push(Line {
                origin: origin.clone(),
                text: card,
            });
            return Ok(());
        }
        let operands: Vec<&str> = words.collect();
        self.part(scope, origin, name, &operands, form.is_some())
            .map_err(|e| err(format!("{name}: {e}")))
    }

    fn part(
        &mut self,
        scope: &Scope<'_, '_>,
        origin: &Origin,
        name: &str,
        words: &[&str],
        expressed: bool,
    ) -> Result<(), String> {
        // A controlled source with an expression is a B source of another name.
        let kind = match expressed {
            true => b'B',
            false => name.as_bytes()[0].to_ascii_uppercase(),
        };
        let count = match kind {
            b'K' => 0,
            b'Q' | b'J' | b'Z' => 3,
            b'M' => {
                if words
                    .get(3)
                    .and_then(|word| scope.model(word))
                    .is_some_and(|m| matches!(self.models[m].kind, Kind::Vdmos(_) | Kind::Hemt))
                {
                    3
                } else {
                    4
                }
            }
            b'E' | b'G' | b'T' | b'O' | b'S' => 4,
            _ => 2,
        };
        let (nodes, rest) = words.split_at(count.min(words.len()));
        let mut nodes: Vec<String> = nodes
            .iter()
            .map(|node| self.node(scope, origin, node))
            .collect();
        match kind {
            b'B' => {
                let nodes = nodes
                    .try_into()
                    .map_err(|_| "expected Bname n+ n- I=expression or V=expression")?;
                let (kind, mut expression) = behavioral(&rest.join(" "), &scope.params)?;
                expression.rewrite_nodes(|node| self.node(scope, origin, node));
                expression.rewrite_currents(|part| scope.part(part));
                self.behavioral.push(DeviceSpec::Behavioral {
                    name: name.into(),
                    nodes,
                    source: if kind == 'I' {
                        BehavioralSource::Current(expression)
                    } else {
                        BehavioralSource::Voltage(expression)
                    },
                });
                return Ok(());
            }
            b'S' | b'W' => {
                if nodes.len() != count || rest.len() < if kind == b'S' { 1 } else { 2 } {
                    return Err(
                        "expected Sname n+ n- control+ control- model or Wname n+ n- Vname model"
                            .into(),
                    );
                }
                let (sensed, rest) = if kind == b'S' {
                    (None, rest)
                } else {
                    let (source, rest) = rest
                        .split_first()
                        .ok_or("expected Wname n+ n- Vname model")?;
                    (Some(*source), rest)
                };
                let (word, rest) = rest.split_first().ok_or("expected the model of a switch")?;
                let model = scope
                    .model(word)
                    .ok_or_else(|| format!("unknown model '{word}'"))?;
                let found = self.models[model].kind;
                let wanted = match sensed {
                    None => Control::Voltage,
                    Some(_) => Control::Current,
                };
                if found != Kind::Switch(wanted) {
                    return Err(format!("model '{word}' is of another kind"));
                }
                let arguments = Arguments::read(rest, found, &scope.params)?;
                let law = self.models[model].switch(wanted, &arguments)?;
                let current = law.current(match sensed {
                    None => "V(c,d)",
                    Some(_) => "I(s)",
                });
                let (_, mut expression) = behavioral(&format!("I={current}"), &scope.params)?;
                expression.rewrite_nodes(|node| {
                    let place = usize::from(node.as_bytes()[0] - b'a');
                    nodes[place].clone()
                });
                if let Some(source) = sensed {
                    expression.rewrite_currents(|_| scope.part(source));
                }
                nodes.truncate(2);
                let nodes = nodes.try_into().expect("two nodes of a switch");
                self.behavioral.push(DeviceSpec::Behavioral {
                    name: name.into(),
                    nodes,
                    source: BehavioralSource::Current(expression),
                });
                return Ok(());
            }
            b'T' => {
                let nodes: [String; 4] = nodes
                    .try_into()
                    .map_err(|_| "expected Tname n1+ n1- n2+ n2- Z0=value TD=value")?;
                let fields = Fields::new(rest.iter().copied(), &scope.params)?;
                let z0 = fields
                    .find(&["z0", "zo"])?
                    .ok_or("T card requires Z0 (characteristic impedance)")?;
                let td = fields.find(&["td"])?;
                let freq = fields.find(&["f"])?;
                let nl = fields.find(&["nl"])?;
                fields.finish()?;
                let spec = match (td, freq, nl) {
                    (Some(delay), None, None) => LosslessLineSpec::new(
                        ElectricalImpedance::from_base(z0),
                        Time::from_base(delay),
                    )
                    .map_err(|e| e.to_string())?,
                    (None, Some(f), nl_opt) => {
                        let norm_len = nl_opt.unwrap_or(0.25);
                        LosslessLineSpec::from_frequency(
                            ElectricalImpedance::from_base(z0),
                            Frequency::from_base(f),
                            norm_len,
                        )
                        .map_err(|e| e.to_string())?
                    }
                    (Some(_), Some(_), _) => {
                        return Err("specify either TD or F/NL, not both".into());
                    }
                    (Some(_), None, Some(_)) => {
                        return Err("NL requires F and cannot be combined with TD".into());
                    }
                    (None, None, _) => return Err("T card requires TD or F".into()),
                };
                self.behavioral.push(DeviceSpec::TransmissionLine {
                    name: name.into(),
                    nodes,
                    line: TransmissionLine::Lossless(spec),
                });
                return Ok(());
            }
            b'D' | b'Q' | b'M' | b'J' | b'Z' | b'O' => {
                let known = |at: usize| rest.get(at).and_then(|word| scope.model(word));
                // Bipolar cards take 3, 4, or 5 terminals: `Q c b e [substrate [thermal]] model [area]`.
                // HEMT `Z` cards take 3, 4, or 5 terminals: `Z d g s [b [dt]] model [...]`.
                // MOSFET/HEMT `M` cards take 3 (VDMOS/HEMT), 4, or 5 terminals: `M d g s [b [t]] model [...]`.
                let at = if kind == b'Q' {
                    let known_bipolar = |idx: usize| {
                        known(idx).filter(|m| matches!(self.models[*m].kind, Kind::Bipolar(_)))
                    };
                    (0..=2)
                        .rev()
                        .find(|&idx| {
                            known_bipolar(idx).is_some_and(|m| {
                                Arguments::read(
                                    &rest[idx + 1..],
                                    self.models[m].kind,
                                    &scope.params,
                                )
                                .is_ok()
                            })
                        })
                        .or_else(|| (0..=2).rev().find(|&idx| known_bipolar(idx).is_some()))
                        .unwrap_or(0)
                } else if kind == b'Z' {
                    let known_hemt = |idx: usize| {
                        known(idx).filter(|m| matches!(self.models[*m].kind, Kind::Hemt))
                    };
                    (0..=2)
                        .rev()
                        .find(|&idx| {
                            known_hemt(idx).is_some_and(|m| {
                                Arguments::read(
                                    &rest[idx + 1..],
                                    self.models[m].kind,
                                    &scope.params,
                                )
                                .is_ok()
                            })
                        })
                        .or_else(|| (0..=2).rev().find(|&idx| known_hemt(idx).is_some()))
                        .unwrap_or_else(|| {
                            if known(0).is_some() {
                                0
                            } else if rest.len() > 1 && known(1).is_some() {
                                1
                            } else if rest.len() > 2 && known(2).is_some() {
                                2
                            } else {
                                0
                            }
                        })
                } else if kind == b'M' && count == 4 {
                    let known_mos = |idx: usize| {
                        known(idx).filter(|m| {
                            matches!(
                                self.models[*m].kind,
                                Kind::Mosfet(_) | Kind::Vdmos(_) | Kind::Hemt
                            )
                        })
                    };
                    // Prefer an existing four-pin card with valid arguments.
                    // OFF can be both a legacy flag and a model identifier.
                    (0..=1)
                        .find(|&idx| {
                            known_mos(idx).is_some_and(|m| {
                                Arguments::read(
                                    &rest[idx + 1..],
                                    self.models[m].kind,
                                    &scope.params,
                                )
                                .is_ok()
                            })
                        })
                        .or_else(|| (0..=1).rev().find(|&idx| known_mos(idx).is_some()))
                        .unwrap_or_else(|| {
                            if known(0).is_some() {
                                0
                            } else if rest.len() > 1 && known(1).is_some() {
                                1
                            } else {
                                0
                            }
                        })
                } else {
                    0
                };
                let Some(word) = rest.get(at) else {
                    return Err(match kind {
                        b'D' => "expected Dname anode cathode model [area]",
                        b'Q' => "expected Qname c b e [substrate [thermal]] model [area]",
                        b'J' => "expected Jname d g s model [area]",
                        b'Z' => "expected Zname d g s [b [dt]] model [W=...] [L=...]",
                        b'O' => "expected Oname n1+ n1- n2+ n2- model [LEN=...]",
                        _ => "expected Mname d g s b [t] model [W=...] [L=...]",
                    }
                    .into());
                };
                if (kind == b'Q' || kind == b'M' || kind == b'Z') && at > 0 {
                    for &extra in &rest[..at] {
                        nodes.push(self.node(scope, origin, extra));
                    }
                }
                let model = known(at).ok_or_else(|| format!("unknown model '{word}'"))?;
                let found = self.models[model].kind;
                let fits = match found {
                    Kind::Diode => kind == b'D',
                    Kind::Bipolar(_) => kind == b'Q',
                    Kind::Mosfet(_) | Kind::Vdmos(_) => kind == b'M',
                    Kind::Jfet(_) => kind == b'J',
                    Kind::Hemt => kind == b'M' || kind == b'Z',
                    Kind::Ltra => kind == b'O',
                    Kind::Switch(_) => false,
                };
                if !fits {
                    return Err(format!("model '{word}' is of another kind"));
                }
                self.devices.push(Device {
                    origin: origin.clone(),
                    name: name.into(),
                    nodes,
                    model: model.clone(),
                    arguments: Arguments::read(&rest[at + 1..], found, &scope.params)?,
                });
                return Ok(());
            }
            _ => {}
        }
        // The branches that F, H and K name are parts of the same scope.
        let branches = match kind {
            b'F' | b'H' => 1,
            b'K' => rest.len().saturating_sub(1),
            _ => 0,
        };
        if kind == b'K' {
            scope.check_windings(rest.iter().copied())?;
        } else if matches!(kind, b'F' | b'H')
            && let Some(&word) = rest.first()
        {
            let local = word
                .as_bytes()
                .first()
                .is_some_and(|b| matches!(b.to_ascii_uppercase(), b'V' | b'E' | b'H' | b'L'))
                && scope.has_part(word);
            if !local {
                return Err(format!(
                    "controlling branch {word} must name a voltage source (V, E or H) or an inductor"
                ));
            }
        }
        nodes.extend(rest.iter().enumerate().map(|(at, word)| {
            if at < branches {
                scope.part(word)
            } else {
                (*word).into()
            }
        }));
        let rest = nodes.join(" ");
        if matches!(kind, b'V' | b'I') {
            let found = excitations(kind, &rest, &scope.params)?;
            self.sources.extend(found.ac.map(|e| (name.into(), e)));
            self.distof1_sources
                .extend(found.distof1.map(|e| (name.into(), e)));
            self.distof2_sources
                .extend(found.distof2.map(|e| (name.into(), e)));
            if let Some(port) = found.port {
                let mut fields = Vec::new();
                super::split_brace_fields_into(&rest, &mut fields)?;
                let pos = fields[0];
                let neg = fields[1];
                let kept = strip_port_tokens(&fields[2..]);
                let tail = if kept.is_empty() {
                    "0".to_owned()
                } else {
                    kept.join(" ")
                };
                let inner = format!("{name}#port");
                self.inner.insert(inner.to_ascii_lowercase());
                self.linear.push(Line {
                    origin: origin.clone(),
                    text: format!("{name} {inner} {neg} {tail}"),
                });
                self.linear.push(Line {
                    origin: origin.clone(),
                    text: format!("R{name}#z0 {inner} {pos} {:e}", port.z0),
                });
                self.ports.push((
                    origin.clone(),
                    RfPort {
                        name: name.into(),
                        port_number: port.number,
                        positive: pos.into(),
                        negative: neg.into(),
                        reference: ElectricalImpedance::from_base(port.z0),
                    },
                ));
                return Ok(());
            }
        }
        // The reader of the linear part reports what is missing.
        self.linear.push(Line {
            origin: origin.clone(),
            text: format!("{name} {rest}"),
        });
        Ok(())
    }

    /// Parse a measured Touchstone N-port card:
    /// `Sname p1+ p1- [p2+ p2- ... pN+ pN-] file="path.sNp" [z0=50] [dc=strict|fit] [order=N]`.
    fn touchstone_card(
        &mut self,
        scope: &Scope<'_, '_>,
        origin: &Origin,
        name: &str,
        tail: &str,
    ) -> Result<(), String> {
        let tokens = split_quoted_tokens(tail)?;
        let mut raw_nodes = Vec::new();
        let mut kv_start = tokens.len();
        for (idx, tok) in tokens.iter().enumerate() {
            if tok.contains('=') {
                kv_start = idx;
                break;
            }
            raw_nodes.push(tok.as_str());
        }
        // Without an assignment this is the card of a switch whose model is not known.
        if let [_, _, _, _, model] = raw_nodes[..]
            && tokens.len() == 5
        {
            return Err(format!("unknown model {model}"));
        }
        if raw_nodes.len() < 2 || raw_nodes.len() % 2 != 0 {
            return Err(
                "expected Sname p1+ p1- [p2+ p2- ...] file=\"path.sNp\" [z0=50] [dc=strict|fit] [order=N]"
                    .into(),
            );
        }
        let ports: Vec<[String; 2]> = raw_nodes
            .chunks_exact(2)
            .map(|pair| {
                [
                    self.node(scope, origin, pair[0]),
                    self.node(scope, origin, pair[1]),
                ]
            })
            .collect();
        let mut file_path: Option<String> = None;
        let mut z0: Option<ElectricalImpedance> = None;
        let mut dc_policy: Option<TouchstoneDcPolicy> = None;
        let mut order: Option<usize> = None;
        for tok in &tokens[kv_start..] {
            let (k, v) = tok
                .split_once('=')
                .filter(|(k, v)| !k.is_empty() && !v.is_empty())
                .ok_or_else(|| format!("expected key=value, got '{tok}'"))?;
            match k.to_ascii_lowercase().as_str() {
                "file" => {
                    if file_path.is_some() {
                        return Err("duplicate parameter 'file'".into());
                    }
                    let stripped = v
                        .strip_prefix('"')
                        .and_then(|s| s.strip_suffix('"'))
                        .or_else(|| v.strip_prefix('\'').and_then(|s| s.strip_suffix('\'')))
                        .unwrap_or(v);
                    if stripped.is_empty() {
                        return Err("file path must not be empty".into());
                    }
                    file_path = Some(stripped.to_owned());
                }
                "z0" | "zo" | "r0" => {
                    if z0.is_some() {
                        return Err("duplicate parameter 'z0'".into());
                    }
                    let val = scope.params.eval_token(v)?;
                    if !(val.is_finite() && val > 0.0) {
                        return Err("z0 must be finite and positive".into());
                    }
                    z0 = Some(ElectricalImpedance::from_base(val));
                }
                "dc" => {
                    if dc_policy.is_some() {
                        return Err("duplicate parameter 'dc'".into());
                    }
                    dc_policy = Some(match v.to_ascii_lowercase().as_str() {
                        "strict" => TouchstoneDcPolicy::RequireDcPoint,
                        "fit" => TouchstoneDcPolicy::FromRationalFit,
                        other => {
                            return Err(format!(
                                "unsupported dc policy '{other}' (expected 'strict' or 'fit')"
                            ));
                        }
                    });
                }
                "order" => {
                    if order.is_some() {
                        return Err("duplicate parameter 'order'".into());
                    }
                    let val = scope.params.eval_token(v)?;
                    if !(val.is_finite() && val >= 1.0 && (val - val.round()).abs() < 1e-9) {
                        return Err("order must be a positive integer".into());
                    }
                    order = Some(val.round() as usize);
                }
                other => return Err(format!("parameter '{other}' is not supported on S card")),
            }
        }
        let raw_file = file_path.ok_or("S card requires file=\"path.sNp\"")?;
        let candidate = PathBuf::from(&raw_file);
        let resolved = if candidate.is_relative()
            && let Some(dir) = &self.base_dir
        {
            dir.join(candidate)
        } else {
            candidate
        };
        let mut spec = TouchstoneNPortSpec::parse_file(&resolved, ports.len(), z0)
            .map_err(|e| e.to_string())?;
        if let Some(policy) = dc_policy {
            spec = spec.with_dc_policy(policy);
        }
        if let Some(ord) = order {
            spec = spec.with_fit_order(ord).map_err(|e| e.to_string())?;
        }
        self.behavioral.push(DeviceSpec::TouchstoneNPort {
            name: name.into(),
            ports,
            spec,
        });
        Ok(())
    }

    /// Place an instance `Xname node ... subcircuit [name=value ...]`.
    fn instance(
        &mut self,
        scope: &Scope<'_, '_>,
        origin: &Origin,
        name: &str,
        tail: &str,
        depth: usize,
    ) -> Result<(), ParseError> {
        let err = |message: String| origin.error(format!("{name}: {message}"));
        if depth >= MAX_DEPTH {
            return Err(err("the subcircuits are nested too deeply".into()));
        }
        let (mut nodes, override_str) = split_positional_and_params(tail);
        let mut values = HashMap::new();
        let mut dimensions = scope.params.child_dimensions();
        if !override_str.is_empty() {
            let pairs = expr::definitions(override_str).map_err(err)?;
            for (param_name, raw_value) in pairs {
                let value = scope.params.eval_token(&raw_value).map_err(err)?;
                if let Some(bindings) = &mut dimensions {
                    bindings.insert(param_name.clone(), scope.params.quantity(&raw_value));
                }
                if values.insert(param_name.clone(), value).is_some() {
                    return Err(err(format!("'{param_name}' is given twice")));
                }
            }
        }
        let kind = nodes
            .pop()
            .ok_or_else(|| err("expected a subcircuit".into()))?;
        let key = kind.to_ascii_lowercase();
        let known = scope.levels.iter().enumerate().rev();
        let found = known
            .filter_map(|(at, level)| Some((at, level.definitions.get(&key)?)))
            .next();
        let (at, definition) = found.ok_or_else(|| err(format!("unknown subcircuit '{kind}'")))?;
        if nodes.len() != definition.ports.len() {
            let (want, got) = (definition.ports.len(), nodes.len());
            return Err(err(format!(
                "'{kind}' has {want} ports, but {got} nodes are given"
            )));
        }
        let mut ports = HashMap::new();
        for (port, node) in definition.ports.iter().zip(&nodes) {
            let outer = self.node(scope, origin, node);
            if ground(port) && !ground(&outer) {
                return Err(err(format!(
                    "port '{port}' is ground, but not node '{node}'"
                )));
            }
            ports.insert(port.clone(), outer);
        }
        let declared = |name: &String| definition.defaults.iter().any(|(known, _)| known == name);
        if let Some(name) = values.keys().find(|name| !declared(name)) {
            return Err(err(format!("'{kind}' has no parameter '{name}'")));
        }
        let chosen;
        let body: &[Line] = if definition.conditional {
            let known = conditions::Known {
                outer: Some(&scope.params),
                given: &values,
                defaults: &definition.defaults,
            };
            chosen = conditions::choose(&definition.body, &known)?;
            &chosen
        } else {
            &definition.body
        };
        let params = Self::params(
            Some(&scope.params),
            values,
            dimensions,
            Some(definition),
            body,
        )?;
        let path = if scope.path.is_empty() {
            name.to_owned()
        } else {
            format!("{}/{name}", scope.path)
        };
        let mut levels = scope.levels[..=at].to_vec();
        levels.push(Level {
            definitions: &definition.inner,
            models: self.declare(&path, &params, body)?,
        });
        self.next_scope_id += 1;
        let inside = Scope {
            path,
            scope_id: self.next_scope_id,
            ports,
            params,
            levels,
            lines: body,
            local_parts: OnceCell::new(),
        };
        for Line { origin, text } in body {
            let declares = |name| strip_directive(text, name).is_some();
            if !declares(".param") && !declares(".model") {
                self.place(&inside, origin, text, depth + 1)?;
            }
        }
        Ok(())
    }
}

impl NonlinearDeck {
    /// Parse a SPICE deck containing linear cards, `.model`/`D`/`Q`/`M`/`B` cards,
    /// `.subckt`/`X`, `.include`, `.param`/`{expr}`, `.temp`, `.ac`, `.tran`, `.dc`,
    /// `.options`, and `.control` blocks.
    pub fn parse(text: &str) -> Result<Self, ParseError> {
        Self::read(text, None, Overrides::default())
    }

    pub(super) fn read_gathered_with_overrides(
        deck_title: Option<&str>,
        lines: Vec<Line>,
        path: Option<&Path>,
        overrides: Overrides<'_>,
        dimensions: Option<&expr::Dimensions>,
    ) -> Result<Self, ParseError> {
        Self::read_gathered(deck_title, lines, path, overrides, dimensions)
    }

    pub(super) fn control_quantity(&self, text: &str) -> Result<super::value::DimValue, String> {
        self.parameters.quantity(text)
    }

    /// What the fields of a part make of its written value.
    pub(super) fn factor(&self, name: &str) -> f64 {
        let mut found = self.factors.iter();
        let found = found.find(|(known, _)| known.eq_ignore_ascii_case(name));
        found.map_or(1., |(_, factor)| *factor)
    }

    pub(super) fn linear_deck_mut(&mut self) -> &mut String {
        &mut self.linear_deck
    }

    pub(super) fn ac_sources_mut(&mut self) -> &mut Vec<(Box<str>, AcExcitation)> {
        &mut self.ac_sources
    }

    pub(super) fn parse_option_updates(&self, rest: &str) -> Result<OptionUpdates, String> {
        Settings::parse_updates(rest, &self.parameters)
    }

    pub(super) fn run_dc_card(
        &self,
        dc_card: &str,
        options: NewtonOptions,
    ) -> Result<(String, Vec<super::script::DcControlPoint>), NonlinearError> {
        let mut deck_text = String::with_capacity(self.linear_deck.len() + dc_card.len() + 2);
        for line in self.linear_deck.lines() {
            let head = line.split_whitespace().next().unwrap_or("");
            if head.eq_ignore_ascii_case(".dc") {
                continue;
            }
            deck_text.push_str(line);
            deck_text.push('\n');
        }
        deck_text.push_str(dc_card);
        deck_text.push('\n');
        let mut base = flat::parse(&deck_text).map_err(|e| NonlinearError::Source(e.message))?;
        base.measures = self.measures.clone();
        let mut net = NonlinearCircuit::new(base);
        self.attach_devices(&mut net)?;
        let mut sweep = net.dc_sweep(options)?;
        let name = sweep.source_name().to_owned();
        let mut out = Vec::new();
        while let Some(sample) = sweep.next_point()? {
            out.push(super::script::DcControlPoint {
                excitation: sample.excitation,
                point: OwnedNonlinearPoint::from_point(sample.result),
            });
        }
        Ok((name, out))
    }

    #[allow(clippy::type_complexity)]
    pub(super) fn ac_sweep_spec(
        &self,
        spec: AcSpec,
        options: NewtonOptions,
    ) -> Result<(Vec<OwnedAcPoint>, Vec<Vec<(Box<str>, Complex64)>>), NonlinearError> {
        if self.ac_sources.is_empty() {
            return Err(NonlinearError::Source("no source has an AC part".into()));
        }
        let net = self.build()?;
        let ac = self.configure_small_signal(&net, options)?;
        let freqs = spec.frequencies();
        let points = ac.sweep(freqs)?;
        let node_names: Vec<String> = net.linear().names.iter().map(str::to_owned).collect();
        let part_names: Vec<String> = net.linear().part_names.iter().map(str::to_owned).collect();
        let mut owned = Vec::with_capacity(points.len());
        let mut currents = Vec::with_capacity(points.len());
        for pt in &points {
            owned.push(OwnedAcPoint::from_point(pt, &node_names));
            let branch_currents = part_names
                .iter()
                .filter_map(|p| pt.current(p).map(|i| (p.as_str().into(), i.into_base())))
                .collect();
            currents.push(branch_currents);
        }
        Ok((owned, currents))
    }

    pub(super) fn transient_spec(
        &self,
        spec: TranSpec,
        uic: bool,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        net.transient_with_ic(spec, self.start(uic)?, options, accuracy)
    }

    /// What a transient starts from, with `uic` or without.
    fn start(&self, uic: bool) -> Result<&InitialConditions, NonlinearError> {
        match &self.charged_part {
            _ if uic => Ok(&self.from_zero),
            None => Ok(&self.ic),
            Some(name) => Err(NonlinearError::Source(format!(
                "{name}: IC takes effect with uic on .tran alone. Without it, use .ic"
            ))),
        }
    }

    /// Start a capacitor with a voltage, or an inductor with a current.
    fn charge(&mut self, name: &str, value: f64) {
        let ic = &mut self.from_zero;
        if name.starts_with(['C', 'c']) {
            let volts = ElectricPotential::from_base(value);
            ic.capacitor_voltages.push((name.into(), volts));
        } else {
            // The value of the part comes before one of .ic.
            let same = |(given, _): &(String, _)| given.eq_ignore_ascii_case(name);
            if self.ic.inductor_currents.iter().any(same) {
                ic.inductor_currents.retain(|given| !same(given));
            }
            let amperes = ElectricCurrent::from_base(value);
            ic.inductor_currents.push((name.into(), amperes));
        }
        self.charged_part.get_or_insert_with(|| name.into());
    }

    fn read(text: &str, path: Option<&Path>, overrides: Overrides<'_>) -> Result<Self, ParseError> {
        let (deck_title, lines) = gather_deck(text, path)?;
        Self::read_gathered(deck_title.as_deref(), lines, path, overrides, None)
    }

    fn read_gathered(
        deck_title: Option<&str>,
        lines: Vec<Line>,
        path: Option<&Path>,
        overrides: Overrides<'_>,
        control_dimensions: Option<&expr::Dimensions>,
    ) -> Result<Self, ParseError> {
        let mut depth = 0_usize;
        for line in &lines {
            if strip_directive(&line.text, ".subckt").is_some() {
                depth += 1;
            } else if strip_directive(&line.text, ".ends").is_some() {
                depth = depth.saturating_sub(1);
            }
            if depth > NESTED {
                let message = format!("more than {NESTED} subcircuits within each other");
                return Err(line.origin.error(message));
            }
        }
        let lines = super::functions::put(lines)?;
        // Inspect the gathered cards before definitions leave the top-level list.
        let dimensions = control_dimensions.cloned().or_else(|| {
            lines
                .iter()
                .any(|line| {
                    line.text.trim_start().starts_with(['K', 'k']) && line.text.contains('{')
                })
                .then(expr::Dimensions::new)
        });
        let given = overrides.given()?;
        let conditional = lines.iter().any(|line| conditions::belongs(&line.text));
        let lines = if conditional {
            let known = conditions::Known {
                outer: None,
                given: &given,
                defaults: &[],
            };
            conditions::choose(&lines, &known)?
        } else {
            lines
        };
        let (lines, definitions) = define(lines)?;
        let mut parts = Parts {
            base_dir: path.and_then(Path::parent).map(Path::to_path_buf),
            ..Parts::default()
        };
        for line in &lines {
            if let Some(names) = strip_directive(&line.text, ".global") {
                let names = names.split_whitespace().map(str::to_ascii_lowercase);
                parts.global.extend(names);
            }
        }
        let mut own = HashSet::new();
        for Line { origin, text } in &lines {
            if let Some(rest) = strip_directive(text, ".param") {
                let found = expr::definitions(rest).map_err(|e| origin.error(e))?;
                own.extend(found.into_iter().map(|(name, _)| name));
            }
        }
        if let Some(name) = given.keys().find(|name| !own.contains(*name)) {
            let message = format!("the deck has no parameter '{name}'");
            return Err(ParseError::new(1, message));
        }
        let params = Parts::params(None, given, dimensions, None, &lines)?;
        let models = parts.declare("", &params, &lines)?;
        let scope = Scope {
            path: String::new(),
            scope_id: 0,
            ports: HashMap::new(),
            params,
            levels: vec![Level {
                definitions: &definitions,
                models,
            }],
            lines: &lines,
            local_parts: OnceCell::new(),
        };
        let params = &scope.params;
        let mut settings = Settings {
            solver: NewtonOptions::default(),
            celsius: [None; 2],
        };
        let [
            mut dc,
            mut tran,
            mut ac,
            mut sp_req,
            mut noise_req,
            mut pz_req,
            mut tf_req,
            mut sens_req,
            mut disto_req,
        ] = [const { Request([const { None }; 2]) }; 9];
        let mut ic = InitialConditions::default();
        let mut measures: Vec<TranMeasure> = Vec::new();
        let mut control: Option<Origin> = None;
        let mut ended = false;
        for Line { origin, text: card } in &lines {
            let err = |message: String| origin.error(message);
            if ended {
                return Err(err("unexpected content after .end".into()));
            }
            if card.starts_with('.')
                && [".param", ".model", ".global"]
                    .iter()
                    .any(|name| strip_directive(card, name).is_some())
            {
                continue;
            }
            // A command that only shows results can hold braces of its own.
            let word = card.split_whitespace().next().unwrap_or("");
            let is = |name: &str| word.eq_ignore_ascii_case(name);
            if control.is_some() {
                if is(".endc") {
                    control = None;
                    continue;
                }
                if COMMANDS.iter().any(|command| is(command)) {
                    let text = card.to_ascii_lowercase();
                    let mut words = text.split(|c: char| c.is_whitespace() || c == '=');
                    let set = words.next() == Some("set");
                    if set && words.any(|word| word == "temp" || word == "tnom") {
                        return Err(err("set a temperature with .temp or .options".into()));
                    }
                    continue;
                }
            }
            if control.is_none() && SHOWS.iter().any(|directive| is(directive)) {
                continue;
            }
            if control.is_none() && !word.starts_with('.') {
                parts.place(&scope, origin, card, 0)?;
                continue;
            }
            let inside = control.is_some();
            let command = if inside {
                Some(word)
            } else {
                word.strip_prefix('.')
            };
            let request = |name: &str| command.is_some_and(|word| word.eq_ignore_ascii_case(name));
            if request("meas") || request("measure") {
                let (_, raw_rest) = card.split_once(char::is_whitespace).unwrap_or((card, ""));
                let raw_rest = raw_rest.trim();
                let meas = crate::analysis::tran::parse_meas_tran(raw_rest, |tok, dim| {
                    let unit = super::control::measure_unit(dim);
                    let mut env = Vec::new();
                    let expr = super::value::DimExpr::compile(tok, |name| {
                        let value = params.value(name)?;
                        let slot = env.len();
                        env.push(super::value::DimValue {
                            value,
                            dim: super::value::Dim::DIMENSIONLESS,
                        });
                        Ok((slot, super::value::Dim::DIMENSIONLESS))
                    })?;
                    let val = expr.eval(&env)?;
                    if val.dim == unit.dim() || val.dim == super::value::Dim::DIMENSIONLESS {
                        Ok(val.value)
                    } else {
                        Err(format!("expected {}, got {}", unit.symbol(), val.dim))
                    }
                })
                .map_err(err)?;
                if measures
                    .iter()
                    .any(|m| m.name.eq_ignore_ascii_case(&meas.name))
                {
                    return Err(err(format!("duplicate measurement name '{}'", meas.name)));
                }
                measures.push(meas);
                continue;
            }
            let card = expand(card, params).map_err(err)?;
            let (_, rest) = card.split_once(char::is_whitespace).unwrap_or((&card, ""));
            let rest = rest.trim();
            if request("dc") {
                dc.put(inside, origin, rest).map_err(err)?;
            } else if request("tran") {
                tran.put(inside, origin, rest).map_err(err)?;
            } else if request("ac") {
                ac.put(inside, origin, rest).map_err(err)?;
            } else if request("sp") {
                sp_req.put(inside, origin, rest).map_err(err)?;
            } else if request("noise") {
                noise_req.put(inside, origin, rest).map_err(err)?;
            } else if request("pz") {
                pz_req.put(inside, origin, rest).map_err(err)?;
            } else if request("tf") {
                tf_req.put(inside, origin, rest).map_err(err)?;
            } else if request("sens") {
                sens_req.put(inside, origin, rest).map_err(err)?;
            } else if request("disto") {
                disto_req.put(inside, origin, rest).map_err(err)?;
            } else if request("options") || request("option") {
                settings.read(rest, params).map_err(err)?;
            } else if inside {
                if is("alter") || is("alterparam") {
                    return Err(err(format!(
                        "unsupported .control command '{word}' in static deck parser (use ControlScript / 'electra control' to execute control scripts)"
                    )));
                }
                return Err(err(format!("unsupported .control command '{word}'")));
            } else if is(".ic") {
                parse_ic_directive(rest, params, &mut ic).map_err(err)?;
            } else if is(".end") && rest.is_empty() {
                ended = true;
            } else if is(".control") {
                control = Some(origin.clone());
            } else if is(".temp") {
                let celsius = params.eval_token(rest).map_err(err)?;
                settings.temperature(0, celsius).map_err(err)?;
            } else if !(is(".op") && rest.is_empty()) {
                return Err(err(format!("unsupported directive '{word}'")));
            }
        }
        if let Some(origin) = control {
            return Err(origin.error("unterminated .control block"));
        }
        let ac = ac.take().map(|Line { origin, text }| {
            let words: Vec<&str> = text.split_whitespace().collect();
            let [kind, points, start, stop] = words[..] else {
                let message = ".ac expects DEC|OCT|LIN, points, first and last frequency";
                return Err(origin.error(message));
            };
            AcSpec::from_tokens(kind, points, start, stop).map_err(|e| origin.error(e))
        });
        let ac = ac.transpose()?;
        let sp = sp_req.take().map(|Line { origin, text }| {
            let words: Vec<&str> = text.split_whitespace().collect();
            let [kind, points, start, stop] = words[..] else {
                let message = ".sp expects DEC|OCT|LIN, points, first and last frequency";
                return Err(origin.error(message));
            };
            AcSpec::from_tokens(kind, points, start, stop)
                .map_err(|e| origin.error(e.replace(".ac", ".sp")))
        });
        let sp = sp.transpose()?;
        let mut raw_ports = std::mem::take(&mut parts.ports);
        raw_ports.sort_by_key(|(_, port)| port.port_number);
        let mut ports = Vec::with_capacity(raw_ports.len());
        for (idx, (origin, port)) in raw_ports.into_iter().enumerate() {
            if let Some(prev) = ports.last()
                && prev_port_num(prev) == port.port_number
            {
                return Err(origin.error(format!("duplicate RF portnum {}", port.port_number)));
            }
            if port.port_number != idx + 1 {
                return Err(origin.error(format!(
                    "RF port numbers must be contiguous starting at 1 (expected {}, got {})",
                    idx + 1,
                    port.port_number
                )));
            }
            ports.push(port);
        }

        if let Some(celsius) = overrides.celsius {
            settings.celsius[0] = None;
            let set = settings.temperature(0, celsius);
            set.map_err(|message| ParseError::new(1, message))?;
        }
        if let Some(tnom) = overrides.tnom_celsius {
            settings.celsius[1] = None;
            let set = settings.temperature(1, tnom);
            set.map_err(|message| ParseError::new(1, message))?;
        }
        let [celsius, reference] = settings.celsius;
        let kelvin = |celsius: Option<f64>| celsius.map_or(ROOM_K, |c| c + CELSIUS_OFFSET);
        let kelvin = [kelvin(celsius), kelvin(reference)];
        let temperature = ThermodynamicTemperature::from_base(kelvin[0]);
        let noise = noise_req
            .take()
            .map(|Line { origin, text }| {
                let toks: Vec<String> = text.split_whitespace().map(str::to_owned).collect();
                parse_noise_directive(&toks, temperature).map_err(|e| origin.error(e))
            })
            .transpose()?;
        let source_terminals: Vec<(String, u8, String, String)> = parts
            .linear
            .iter()
            .filter_map(|line| {
                let mut w = line.text.split_whitespace();
                let name = w.next()?;
                let kind = name.as_bytes().first()?.to_ascii_uppercase();
                if kind != b'V' && kind != b'I' {
                    return None;
                }
                if kind == b'V'
                    && let Some(port) = ports.iter().find(|p| p.name.eq_ignore_ascii_case(name))
                {
                    return Some((
                        name.to_owned(),
                        kind,
                        port.positive.to_string(),
                        port.negative.to_string(),
                    ));
                }
                let a = w.next()?;
                let b = w.next()?;
                Some((name.to_owned(), kind, a.to_owned(), b.to_owned()))
            })
            .collect();
        let pz = pz_req
            .take()
            .map(|Line { origin, text }| {
                let toks: Vec<String> = text.split_whitespace().map(str::to_owned).collect();
                parse_pz_directive(&toks, &source_terminals).map_err(|e| origin.error(e))
            })
            .transpose()?;
        let tf = tf_req
            .take()
            .map(|Line { origin, text }| parse_tf_directive(&text).map_err(|e| origin.error(e)))
            .transpose()?;
        let sens = sens_req
            .take()
            .map(|Line { origin, text }| parse_sens_directive(&text).map_err(|e| origin.error(e)))
            .transpose()?;
        let disto = disto_req
            .take()
            .map(|Line { origin, text }| parse_disto_directive(&text).map_err(|e| origin.error(e)))
            .transpose()?;
        let mut deck = Self {
            title: deck_title.map(Into::into),
            linear_deck: String::new(),
            temperature,
            ac,
            sp,
            tran: None,
            measures,
            noise,
            pz,
            tf,
            sens,
            disto,
            ic,
            from_zero: InitialConditions::default(),
            charged_part: None,
            uic: false,
            flicker: Vec::new(),
            options: settings.solver,
            ac_sources: Vec::new(),
            distof1_sources: Vec::new(),
            distof2_sources: Vec::new(),
            ports,
            diodes: Vec::new(),
            bipolars: Vec::new(),
            mosfets: Vec::new(),
            ekv_mosfets: Vec::new(),
            psp103_mosfets: Vec::new(),
            power_mosfets: Vec::new(),
            plugins: Vec::new(),
            devices: std::mem::take(&mut parts.behavioral),
            uncharged: None,
            factors: Vec::new(),
            parameters: Params::default(),
        };
        let setting = Setting { kelvin };
        let mut series = Vec::new();
        for device in std::mem::take(&mut parts.devices) {
            let (origin, name) = (device.origin.clone(), device.name.clone());
            let made = deck.device(device, &mut parts, &setting);
            let made = made.map_err(|e| origin.error(format!("{name}: {e}")))?;
            series.extend(made.into_iter().map(|text| Line {
                origin: origin.clone(),
                text,
            }));
        }
        parts.separate()?;
        let mut linear = std::mem::take(&mut parts.linear);
        deck.from_zero = deck.ic.clone().without_operating_point();
        for Line { origin, text } in &mut linear {
            let scaled = super::passive::scaled(text, kelvin[0] - kelvin[1]);
            if let Some(scaled) = scaled.map_err(|error| origin.error(error))? {
                *text = scaled.card;
                if let Some(value) = scaled.initial {
                    deck.charge(&scaled.name, value);
                }
                deck.factors.push((scaled.name, scaled.factor));
            }
        }
        linear.append(&mut series);
        for (directive, request) in [(".dc", dc), (".tran", tran)] {
            linear.extend(request.take().map(|Line { origin, text }| {
                let times = text.rsplit_once(char::is_whitespace);
                let times = times.filter(|(_, last)| last.eq_ignore_ascii_case("uic"));
                deck.uic |= directive == ".tran" && times.is_some();
                let text = times.map_or(&*text, |(times, _)| times);
                Line {
                    origin,
                    text: format!("{directive} {text}"),
                }
            }));
        }
        // The first line is the title. Every other one is a card in the order of `linear`.
        let mut text = format!("* {}\n", deck_title.unwrap_or(""));
        for line in &linear {
            text.push_str(&line.text);
            text.push('\n');
        }
        let read = flat::parse(&text).map_err(|e| {
            match e.line.checked_sub(2).and_then(|at| linear.get(at)) {
                Some(card) => card.origin.error(&e.message),
                None => e,
            }
        })?;
        deck.tran = read.tran_spec();
        deck.linear_deck = text;
        deck.ac_sources = parts.sources;
        deck.distof1_sources = parts.distof1_sources;
        deck.distof2_sources = parts.distof2_sources;
        deck.parameters = scope.params.into_root(control_dimensions.is_some());
        Ok(deck)
    }

    /// Build a D, Q, J or M part. Gives the resistances of a JFET or MOSFET as cards of their own.
    fn device(
        &mut self,
        device: Device,
        parts: &mut Parts,
        setting: &Setting,
    ) -> Result<Vec<String>, String> {
        let Device {
            name,
            mut nodes,
            model,
            arguments,
            ..
        } = device;
        let missing = |_| "a node is missing".to_owned();
        let mut series = Vec::new();
        let card = &parts.models[&model];
        let uncharged = match card.kind {
            Kind::Diode => {
                self.diodes.push(card.diode(&arguments, setting)?);
                self.devices.push(DeviceSpec::Diode {
                    name: name.clone(),
                    nodes: nodes.try_into().map_err(missing)?,
                    model: self.diodes.len() - 1,
                });
                None
            }
            Kind::Bipolar(polarity) => {
                if nodes.len() < 3 {
                    return Err("a node is missing".into());
                }
                let (model, uncharged) =
                    card.bipolar(polarity, nodes.len(), &arguments, setting)?;
                match model {
                    BipolarModel::Level1(m) => {
                        if nodes.len() > 4 {
                            return Err(
                                "LEVEL=1 BJT accepts 3 or 4 terminals (c b e [s]), not 5".into()
                            );
                        }
                        let bjt_nodes = [nodes[0].clone(), nodes[1].clone(), nodes[2].clone()];
                        self.bipolars.push(*m);
                        self.devices.push(DeviceSpec::Bipolar {
                            name: name.clone(),
                            nodes: bjt_nodes,
                            model: self.bipolars.len() - 1,
                        });
                    }
                    BipolarModel::Vbic(m) => {
                        self.plugins.push(AssertUnwindSafe(Arc::from(*m)));
                        self.devices.push(DeviceSpec::Plugin {
                            name: name.clone(),
                            nodes,
                            model: self.plugins.len() - 1,
                        });
                    }
                    BipolarModel::HicumL2(m) => {
                        self.plugins.push(AssertUnwindSafe(Arc::from(*m)));
                        self.devices.push(DeviceSpec::Plugin {
                            name: name.clone(),
                            nodes,
                            model: self.plugins.len() - 1,
                        });
                    }
                }
                uncharged
            }
            Kind::Mosfet(polarity) => {
                let (
                    MosfetParts {
                        model,
                        series: ohms,
                    },
                    uncharged,
                ) = card.mosfet(polarity, nodes.len(), &arguments, setting)?;
                for (at, end, ohms) in [(0, "drain", ohms[0]), (2, "source", ohms[1])] {
                    series.extend(lead(&mut parts.inner, &name, end, ohms, &mut nodes[at]));
                }
                match model {
                    MosfetModel::Level1(m) => {
                        let nodes = nodes.try_into().map_err(missing)?;
                        self.mosfets.push(m);
                        self.devices.push(DeviceSpec::Mosfet {
                            name: name.clone(),
                            nodes,
                            model: self.mosfets.len() - 1,
                        });
                    }
                    MosfetModel::Ekv(m) => {
                        let nodes = nodes.try_into().map_err(missing)?;
                        self.ekv_mosfets.push(m);
                        self.devices.push(DeviceSpec::EkvMosfet {
                            name: name.clone(),
                            nodes,
                            model: self.ekv_mosfets.len() - 1,
                        });
                    }
                    MosfetModel::Psp103(m) => {
                        let nodes = nodes.try_into().map_err(missing)?;
                        self.psp103_mosfets.push(m);
                        self.devices.push(DeviceSpec::Psp103Mosfet {
                            name: name.clone(),
                            nodes,
                            model: self.psp103_mosfets.len() - 1,
                        });
                    }
                    MosfetModel::Bsim3(m) => {
                        let nodes: [String; 4] = nodes.try_into().map_err(missing)?;
                        self.plugins.push(AssertUnwindSafe(Arc::from(*m)));
                        self.devices.push(DeviceSpec::Plugin {
                            name: name.clone(),
                            nodes: nodes.into(),
                            model: self.plugins.len() - 1,
                        });
                    }
                    MosfetModel::BsimCmg(m) => {
                        self.plugins.push(AssertUnwindSafe(Arc::from(*m)));
                        self.devices.push(DeviceSpec::Plugin {
                            name: name.clone(),
                            nodes,
                            model: self.plugins.len() - 1,
                        });
                    }
                }
                uncharged
            }
            Kind::Vdmos(polarity) => {
                let VdmosParts {
                    model,
                    gate_resistance,
                } = card.vdmos(polarity, &arguments, setting)?;
                if nodes.len() != 3 {
                    return Err("VDMOS expects 3 terminals (drain gate source)".into());
                }
                series.extend(lead(
                    &mut parts.inner,
                    &name,
                    "gate",
                    gate_resistance,
                    &mut nodes[1],
                ));
                let nodes: [String; 3] = nodes.try_into().map_err(missing)?;
                self.power_mosfets.push(model);
                self.devices.push(DeviceSpec::PowerMosfet {
                    name: name.clone(),
                    nodes,
                    model: self.power_mosfets.len() - 1,
                });
                None
            }
            Kind::Jfet(polarity) => {
                let built = card.jfet(polarity, &arguments, setting)?;
                if nodes.len() != 3 {
                    return Err("a node is missing".into());
                }
                let [drain, source] = built.series;
                for (at, end, ohms) in [(0, "drain", drain), (2, "source", source)] {
                    series.extend(lead(&mut parts.inner, &name, end, ohms, &mut nodes[at]));
                }
                let [drain, gate, source]: [String; 3] = nodes.try_into().map_err(missing)?;
                let ends = [(&source, "gs"), (&drain, "gd")];
                for ((end, place), model) in ends.into_iter().zip(built.junctions) {
                    self.diodes.push(model);
                    let nodes = match polarity {
                        crate::semiconductor::Polarity::N => [gate.clone(), end.clone()],
                        crate::semiconductor::Polarity::P => [end.clone(), gate.clone()],
                    };
                    self.devices.push(DeviceSpec::Diode {
                        name: format!("{name}#{place}"),
                        nodes,
                        model: self.diodes.len() - 1,
                    });
                }
                self.mosfets.push(built.channel);
                self.devices.push(DeviceSpec::Mosfet {
                    name: name.clone(),
                    nodes: [drain, gate, source.clone(), source],
                    model: self.mosfets.len() - 1,
                });
                None
            }
            Kind::Hemt => {
                let model = card.hemt(nodes.len(), &arguments, setting)?;
                self.plugins.push(AssertUnwindSafe(Arc::new(model)));
                self.devices.push(DeviceSpec::Plugin {
                    name: name.clone(),
                    nodes,
                    model: self.plugins.len() - 1,
                });
                None
            }
            Kind::Switch(_) => unreachable!("switches are behavioral"),
            Kind::Ltra => {
                let spec = card.ltra(&arguments)?;
                let nodes: [String; 4] = nodes.try_into().map_err(missing)?;
                self.devices.push(DeviceSpec::TransmissionLine {
                    name: name.clone(),
                    nodes,
                    line: TransmissionLine::Lossy(spec),
                });
                None
            }
        };
        if let Some((kf, af)) = card.flicker()? {
            self.flicker.push(FlickerNoise {
                device_name: name.clone(),
                kf,
                af,
            });
        }
        if let Some(parameter) = uncharged {
            self.uncharged.get_or_insert((name, parameter));
        }
        Ok(series)
    }

    /// Refuse an analysis in time or frequency for a model without its charges.
    fn charged(&self) -> Result<(), NonlinearError> {
        self.uncharged.as_ref().map_or(Ok(()), |(name, parameter)| {
            Err(NonlinearError::Source(format!(
                "{name}: the charge of parameter '{parameter}' is not modelled, so only DC analyses hold"
            )))
        })
    }

    /// Value of a `.param` definition outside subcircuits.
    #[must_use]
    pub fn parameter(&self, name: &str) -> Option<f64> {
        self.parameters.local(&name.to_ascii_lowercase())
    }

    /// Title line of the deck, if present.
    #[must_use]
    pub fn title(&self) -> Option<&str> {
        self.title.as_deref()
    }

    /// Simulation temperature from `.temp` (default 27 °C / 300.15 K).
    #[must_use]
    pub fn temperature(&self) -> ThermodynamicTemperature {
        self.temperature
    }

    /// Parsed `.ac` sweep specification, if present.
    #[must_use]
    pub fn ac_spec(&self) -> Option<AcSpec> {
        self.ac
    }

    /// Parsed `.sp` S-parameter sweep specification, if present.
    #[must_use]
    pub fn sp_spec(&self) -> Option<AcSpec> {
        self.sp
    }

    /// RF port sources (`portnum`, `z0`) parsed from the deck, ordered by port number `1..=N`.
    #[must_use]
    pub fn sp_ports(&self) -> &[RfPort] {
        &self.ports
    }

    /// Parsed `.tran` specification, if present.
    #[must_use]
    pub fn tran_spec(&self) -> Option<TranSpec> {
        self.tran
    }

    /// Transient measurement statements (`.meas tran`) parsed from the deck.
    #[must_use]
    pub fn tran_measures(&self) -> &[TranMeasure] {
        &self.measures
    }

    /// Parsed `.noise` specification and frequency sweep, if present.
    #[must_use]
    pub fn noise_spec(&self) -> Option<(&NoiseSpec, AcSpec)> {
        self.noise.as_ref().map(|(ns, ac)| (ns, *ac))
    }

    /// Parsed `.pz` specification, if present.
    #[must_use]
    pub fn pz_spec(&self) -> Option<&PoleZeroSpec> {
        self.pz.as_ref()
    }

    /// Parsed `.ic` initial conditions (empty if none specified).
    /// With `uic` on `.tran` they have the values of `IC=` too.
    #[must_use]
    pub fn initial_conditions(&self) -> &InitialConditions {
        if self.uic { &self.from_zero } else { &self.ic }
    }

    /// Solver options parsed from `.options` (`gmin`, `reltol`, `abstol`, `vntol`, `itl1`/`itl2`).
    #[must_use]
    pub fn options(&self) -> NewtonOptions {
        self.options
    }

    /// Construct a [`NonlinearCircuit`] borrowing this deck's built semiconductor models.
    pub fn build(&self) -> Result<NonlinearCircuit<'_>, NonlinearError> {
        let mut base =
            flat::parse(&self.linear_deck).map_err(|e| NonlinearError::Source(e.message))?;
        base.measures = self.measures.clone();
        let mut net = NonlinearCircuit::new(base);
        self.attach_devices(&mut net)?;
        Ok(net)
    }

    fn attach_devices<'a>(&'a self, net: &mut NonlinearCircuit<'a>) -> Result<(), NonlinearError> {
        let mut pending_b_volts = Vec::new();
        let mut pending_b_currs = Vec::new();
        for dev in &self.devices {
            match dev {
                DeviceSpec::Diode { name, nodes, model } => {
                    net.diode(name, [&nodes[0], &nodes[1]], &self.diodes[*model])?;
                }
                DeviceSpec::Bipolar { name, nodes, model } => {
                    net.bipolar(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2]],
                        &self.bipolars[*model],
                    )?;
                }
                DeviceSpec::Mosfet { name, nodes, model } => {
                    net.mosfet(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2], &nodes[3]],
                        &self.mosfets[*model],
                    )?;
                }
                DeviceSpec::EkvMosfet { name, nodes, model } => {
                    net.ekv_mosfet(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2], &nodes[3]],
                        &self.ekv_mosfets[*model],
                    )?;
                }
                DeviceSpec::Psp103Mosfet { name, nodes, model } => {
                    net.psp103_mosfet(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2], &nodes[3]],
                        &self.psp103_mosfets[*model],
                    )?;
                }
                DeviceSpec::PowerMosfet { name, nodes, model } => {
                    net.power_mosfet(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2]],
                        &self.power_mosfets[*model],
                    )?;
                }
                DeviceSpec::Plugin { name, nodes, model } => {
                    let refs: Vec<&str> = nodes.iter().map(String::as_str).collect();
                    net.compact_model(name, &refs, Arc::clone(&self.plugins[*model].0))?;
                }
                DeviceSpec::Behavioral {
                    name,
                    nodes,
                    source,
                } => {
                    let node_refs = [&*nodes[0], &*nodes[1]];
                    match source {
                        BehavioralSource::Current(expression) => {
                            pending_b_currs.push((name.as_str(), node_refs, expression));
                        }
                        BehavioralSource::Voltage(expression) => {
                            let handle = net.reserve_behavioral_voltage(name, node_refs)?;
                            pending_b_volts.push((name.as_str(), handle, expression));
                        }
                    }
                }
                DeviceSpec::TransmissionLine { name, nodes, line } => {
                    net.transmission_line(
                        name,
                        [&nodes[0], &nodes[1], &nodes[2], &nodes[3]],
                        *line,
                    )?;
                }
                DeviceSpec::TouchstoneNPort { name, ports, spec } => {
                    let port_refs: Vec<(&str, &str)> = ports
                        .iter()
                        .map(|[p, m]| (p.as_str(), m.as_str()))
                        .collect();
                    net.touchstone_nport(name, &port_refs, spec.clone())?;
                }
            }
        }
        // Resolve behavioral `I(...)` controls after every behavioral voltage source buffer exists
        // so forward-referenced `I(B_other)` and self-referenced `I(B_self)` work in any order.
        for (name, handle, expression) in pending_b_volts {
            net.finish_behavioral_voltage(name, handle, expression.clone())?;
        }
        for (name, node_refs, expression) in pending_b_currs {
            net.behavioral_current(name, node_refs, expression.clone())?;
        }
        Ok(())
    }

    /// Solve the DC operating point of this deck.
    pub fn operating_point(
        &self,
        options: NewtonOptions,
    ) -> Result<OwnedNonlinearPoint, NonlinearError> {
        let net = self.build()?;
        let pt = net.operating_point(options)?;
        Ok(OwnedNonlinearPoint::from_point(&pt))
    }

    /// Build a [`SmallSignal`] network around the DC operating point with all deck `AC`
    /// source phasors applied.
    pub fn configure_small_signal<'c>(
        &'c self,
        net: &'c NonlinearCircuit<'c>,
        options: NewtonOptions,
    ) -> Result<SmallSignal<'c, 'c>, NonlinearError> {
        self.charged()?;
        let mut ac = net.small_signal(options)?;
        for (name, exc) in &self.ac_sources {
            ac.set_source(name, *exc)?;
        }
        Ok(ac)
    }

    /// Execute the deck's `.ac` sweep around its converged DC operating point.
    pub fn ac_sweep(&self, options: NewtonOptions) -> Result<Vec<OwnedAcPoint>, NonlinearError> {
        let spec = self.ac.ok_or_else(|| {
            NonlinearError::Source("deck carries no .ac directive or ac control command".into())
        })?;
        if self.ac_sources.is_empty() {
            return Err(NonlinearError::Source("no source has an AC part".into()));
        }
        let net = self.build()?;
        let ac = self.configure_small_signal(&net, options)?;
        let freqs = spec.frequencies();
        let points = ac.sweep(freqs)?;
        let node_names: Vec<String> = net.linear().names.iter().map(str::to_owned).collect();
        Ok(points
            .into_iter()
            .map(|pt| OwnedAcPoint::from_point(&pt, &node_names))
            .collect())
    }

    /// Execute the deck's `.sp` S-parameter sweep around its converged DC operating point.
    pub fn sp_sweep(&self, options: NewtonOptions) -> Result<SParameterResult, NonlinearError> {
        let spec = self.sp.ok_or_else(|| {
            NonlinearError::Source("deck carries no .sp directive or sp control command".into())
        })?;
        self.sp_sweep_at(&spec.frequencies(), options)
    }

    /// Compute N-port S-parameters at caller-specified `frequencies` using the deck's RF ports.
    pub fn sp_sweep_at(
        &self,
        frequencies: &[Frequency],
        options: NewtonOptions,
    ) -> Result<SParameterResult, NonlinearError> {
        if self.ports.is_empty() {
            return Err(NonlinearError::Source(
                "deck carries no RF port sources (portnum)".into(),
            ));
        }
        self.charged()?;
        let net = self.build()?;
        let ss = net.small_signal(options)?;
        ss.s_parameters(&self.ports, frequencies.iter().copied())
    }

    /// Execute the deck's `.tran` analysis (applying `.ic` initial conditions when present).
    pub fn transient(
        &self,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        let missing = NonlinearError::Transient(crate::analysis::tran::TranError::MissingDirective);
        let spec = self.tran.ok_or(missing)?;
        net.transient_with_ic(spec, self.start(self.uic)?, options, accuracy)
    }

    /// Execute the deck's transient request with contiguous output, preserving any `.ic`.
    pub fn transient_packed(
        &self,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<crate::PackedTransient, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        let missing = NonlinearError::Transient(crate::TranError::MissingDirective);
        let start = self.start(self.uic)?;
        net.transient_packed_with_ic(self.tran.ok_or(missing)?, start, options, accuracy)
    }

    /// Execute Shooting-Newton periodic steady-state analysis on this deck.
    pub fn shooting_pss(
        &self,
        spec: &ShootingSpec,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<ShootingResult, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        // Only the flux of loops stays in a periodic state, and IC= gives that as well as .ic.
        net.shooting_pss_with_ic(spec, &self.from_zero, options, accuracy)
    }

    /// Compute finite poles, zeros, and DC gain using the deck's `.pz` directive.
    pub fn run_pole_zero(&self, options: NewtonOptions) -> Result<PoleZeroResult, NonlinearError> {
        let spec = self
            .pz
            .as_ref()
            .ok_or_else(|| NonlinearError::Source("deck carries no .pz directive".into()))?;
        self.pole_zero(spec, options)
    }

    /// Small-signal transfer function specification parsed from `.tf`, if present.
    #[must_use]
    pub fn tf_spec(&self) -> Option<&TransferFunctionSpec> {
        self.tf.as_ref()
    }

    /// Compute DC transfer function, input resistance, and output resistance using `.tf`.
    pub fn run_tf(&self, options: NewtonOptions) -> Result<TransferFunctionResult, NonlinearError> {
        let spec = self
            .tf
            .as_ref()
            .ok_or_else(|| NonlinearError::Source("deck carries no .tf directive".into()))?;
        let net = self.build()?;
        net.transfer_function(spec, options)
    }

    /// Sensitivity specification parsed from `.sens`, if present.
    #[must_use]
    pub fn sens_spec(&self) -> Option<&SensitivitySpec> {
        self.sens.as_ref()
    }

    /// Compute DC or AC adjoint sensitivities using the deck's `.sens` directive.
    pub fn run_sens(&self, options: NewtonOptions) -> Result<SensitivityResult, NonlinearError> {
        let spec = self
            .sens
            .as_ref()
            .ok_or_else(|| NonlinearError::Source("deck carries no .sens directive".into()))?;
        let net = self.build()?;
        match spec.ac {
            None => Ok(SensitivityResult::Dc(
                net.dc_sensitivity(&spec.output, options)?,
            )),
            Some(ac_spec) => {
                if self.ac_sources.is_empty() {
                    return Err(NonlinearError::Source(
                        ".sens AC requires at least one source with an AC excitation".into(),
                    ));
                }
                let ss = self.configure_small_signal(&net, options)?;
                Ok(SensitivityResult::Ac(
                    ss.ac_sensitivity(&spec.output, ac_spec.frequencies())?,
                ))
            }
        }
    }

    /// Distortion specification parsed from `.disto`, if present.
    #[must_use]
    pub fn disto_spec(&self) -> Option<&DistoSpec> {
        self.disto.as_ref()
    }

    /// Compute Volterra-series small-signal harmonic & intermodulation distortion using `.disto`.
    ///
    /// Uses `DISTOF1` source excitations when specified on `V`/`I` cards, falling back to `AC`
    /// excitations otherwise. In two-tone mode, uses `DISTOF2` excitations when present, falling
    /// back to the `f1` excitations.
    pub fn run_disto(&self, options: NewtonOptions) -> Result<Vec<DistoPoint>, NonlinearError> {
        let spec = self
            .disto
            .as_ref()
            .ok_or_else(|| NonlinearError::Source("deck carries no .disto directive".into()))?;
        let f1_list = if !self.distof1_sources.is_empty() {
            &self.distof1_sources
        } else if !self.ac_sources.is_empty() {
            &self.ac_sources
        } else {
            return Err(NonlinearError::Source(
                ".disto requires at least one source with a DISTOF1 or AC excitation".into(),
            ));
        };
        self.charged()?;
        let net = self.build()?;
        let mut ss = net.small_signal(options)?;
        for (name, exc) in f1_list {
            ss.set_source(name, *exc)?;
        }
        let f2_owned: Option<Vec<(String, AcExcitation)>> = if !self.distof2_sources.is_empty() {
            Some(
                self.distof2_sources
                    .iter()
                    .map(|(n, e)| (n.to_string(), *e))
                    .collect(),
            )
        } else {
            None
        };
        ss.disto(spec, options.leakage, f2_owned.as_deref())
    }

    /// Compute small-signal adjoint noise using the deck's `.noise` directive.
    pub fn run_noise(&self, options: NewtonOptions) -> Result<NoiseSummary, NonlinearError> {
        let (spec, ac) = self
            .noise
            .as_ref()
            .ok_or_else(|| NonlinearError::Source("deck carries no .noise directive".into()))?;
        self.noise_sweep(spec, &ac.frequencies(), options)
    }

    /// Execute a single-tone multi-harmonic balance solve on this deck.
    pub fn harmonic_balance(
        &self,
        spec: &HarmonicBalanceSpec,
        options: NewtonOptions,
    ) -> Result<HarmonicBalancePoint, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        net.harmonic_balance(spec, options)
    }

    /// Execute a two-tone intermodulation harmonic balance solve on this deck.
    pub fn two_tone_harmonic_balance(
        &self,
        spec: &TwoToneHbSpec,
        options: NewtonOptions,
    ) -> Result<TwoToneHbPoint, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        net.two_tone_harmonic_balance(spec, options)
    }

    /// Compute finite poles, zeros, and DC gain around this deck's DC operating point.
    pub fn pole_zero(
        &self,
        spec: &PoleZeroSpec,
        options: NewtonOptions,
    ) -> Result<PoleZeroResult, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        let ss = net.small_signal(options)?;
        ss.pole_zero(spec)
    }

    /// Compute small-signal adjoint thermal, shot, and flicker (`1/f`) noise across `frequencies`.
    pub fn noise_sweep(
        &self,
        spec: &NoiseSpec,
        frequencies: &[electra_ac::Frequency],
        options: NewtonOptions,
    ) -> Result<NoiseSummary, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        let ss = net.small_signal(options)?;
        let added = AddedNoise {
            flicker: &self.flicker,
            generators: &[],
        };
        ss.noise_sweep_with(spec, &added, frequencies)
    }
}

fn prev_port_num(port: &RfPort) -> usize {
    port.port_number
}

fn is_global_node(node: &str) -> bool {
    node == "0" || node.eq_ignore_ascii_case("gnd")
}

fn parse_ic_directive(
    rest: &str,
    params: &Params<'_>,
    ic: &mut InitialConditions,
) -> Result<(), String> {
    let bytes = rest.as_bytes();
    let mut i = 0usize;
    let mut parsed_any = false;
    while i < bytes.len() {
        while i < bytes.len() && (bytes[i].is_ascii_whitespace() || bytes[i] == b',') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let kind = bytes[i].to_ascii_uppercase();
        if kind != b'V' && kind != b'I' {
            return Err(format!(
                ".ic expects V(node)=val or I(inductor)=val, got '{}'",
                &rest[i..]
            ));
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if bytes.get(i) != Some(&b'(') {
            return Err(".ic expects '(' after V or I".into());
        }
        i += 1;
        let name_start = i;
        while i < bytes.len() && bytes[i] != b')' {
            i += 1;
        }
        if i >= bytes.len() {
            return Err(".ic: unterminated '('".into());
        }
        let target = rest[name_start..i].trim().to_owned();
        if target.is_empty() {
            return Err(".ic: empty target name".into());
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if bytes.get(i) != Some(&b'=') {
            return Err(".ic expects '=' after target".into());
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let val_start = i;
        let mut brace_depth = 0usize;
        while i < bytes.len() {
            let b = bytes[i];
            if b == b'{' {
                brace_depth += 1;
            } else if b == b'}' {
                brace_depth = brace_depth.saturating_sub(1);
            } else if brace_depth == 0 && (b.is_ascii_whitespace() || b == b',') {
                break;
            }
            i += 1;
        }
        let val_tok = rest[val_start..i].trim();
        if val_tok.is_empty() {
            return Err(".ic expects a value after '='".into());
        }
        let val = params.eval_token(val_tok)?;
        if kind == b'V' {
            ic.node_voltages
                .push((target, ElectricPotential::from_base(val)));
        } else {
            ic.inductor_currents
                .push((target, ElectricCurrent::from_base(val)));
        }
        parsed_any = true;
    }
    if !parsed_any {
        return Err(".ic expects at least one V(node)=val assignment".into());
    }
    Ok(())
}

fn parse_noise_output(tok: &str) -> Result<(String, Option<String>), String> {
    let trimmed = tok.trim();
    let Some(inner) = trimmed
        .strip_prefix("v(")
        .or_else(|| trimmed.strip_prefix("V("))
        .and_then(|s| s.strip_suffix(')'))
    else {
        return Err(format!(".noise output must be V(out[,ref]), got '{tok}'"));
    };
    if let Some((a, b)) = inner.split_once(',') {
        let a = a.trim();
        let b = b.trim();
        if a.is_empty() || b.is_empty() {
            return Err(format!(".noise invalid output node pair '{tok}'"));
        }
        Ok((a.to_owned(), Some(b.to_owned())))
    } else {
        let a = inner.trim();
        if a.is_empty() {
            return Err(format!(".noise empty output node in '{tok}'"));
        }
        Ok((a.to_owned(), None))
    }
}

fn parse_noise_directive(
    tokens: &[String],
    temperature: ThermodynamicTemperature,
) -> Result<(NoiseSpec, AcSpec), String> {
    if tokens.len() != 6 {
        return Err(".noise expects: .noise V(out[,ref]) src DEC|OCT|LIN NP FSTART FSTOP".into());
    }
    let (output_positive, output_negative) = parse_noise_output(&tokens[0])?;
    let ac = AcSpec::from_tokens(&tokens[2], &tokens[3], &tokens[4], &tokens[5])?;
    Ok((
        NoiseSpec {
            output_positive,
            output_negative,
            input_source: Some(tokens[1].clone()),
            temperature,
        },
        ac,
    ))
}

fn parse_pz_directive(
    tokens: &[String],
    sources: &[(String, u8, String, String)],
) -> Result<PoleZeroSpec, String> {
    if tokens.len() == 6 {
        let want_kind = if tokens[4].eq_ignore_ascii_case("vol") {
            b'V'
        } else if tokens[4].eq_ignore_ascii_case("cur") {
            b'I'
        } else {
            return Err(format!(
                ".pz transfer type must be 'vol' or 'cur', got '{}'",
                tokens[4]
            ));
        };
        let mode = tokens[5].to_ascii_lowercase();
        if !matches!(mode.as_str(), "pol" | "zer" | "pz") {
            return Err(format!(
                ".pz analysis type must be 'pol', 'zer', or 'pz', got '{}'",
                tokens[5]
            ));
        }
        let n1 = &tokens[0];
        let n2 = &tokens[1];
        let src = sources
            .iter()
            .find(|(_, kind, a, b)| {
                *kind == want_kind
                    && ((a.eq_ignore_ascii_case(n1) && b.eq_ignore_ascii_case(n2))
                        || (a.eq_ignore_ascii_case(n2) && b.eq_ignore_ascii_case(n1)))
            })
            .ok_or_else(|| {
                format!(
                    ".pz: no matching {} source between nodes '{n1}' and '{n2}'",
                    tokens[4]
                )
            })?;
        let out_n = if is_global_node(&tokens[3]) {
            None
        } else {
            Some(tokens[3].clone())
        };
        Ok(PoleZeroSpec {
            input_source: src.0.clone(),
            output_positive: tokens[2].clone(),
            output_negative: out_n,
        })
    } else if tokens.len() == 2 || tokens.len() == 3 {
        let out_n = tokens.get(2).filter(|n| !is_global_node(n)).cloned();
        Ok(PoleZeroSpec {
            input_source: tokens[0].clone(),
            output_positive: tokens[1].clone(),
            output_negative: out_n,
        })
    } else {
        Err(".pz expects: .pz n1 n2 n3 n4 {vol|cur} {pol|zer|pz} or .pz src out_p [out_n]".into())
    }
}

/// Owned snapshot of a converged DC operating point returned by [`NonlinearDeck::operating_point`].
#[derive(Debug, Clone)]
pub struct OwnedNonlinearPoint {
    /// Named node voltages (reference first).
    pub volts: Vec<(Box<str>, ElectricPotential)>,
    /// Named branch currents for voltage-defined linear parts.
    pub amperes: Vec<(Box<str>, ElectricCurrent)>,
    /// Largest KCL current residual across nodes.
    pub residual_amperes: ElectricCurrent,
    /// Largest ideal-source voltage residual.
    pub residual_volts: ElectricPotential,
    /// Newton iterations used.
    pub iterations: usize,
}

impl OwnedNonlinearPoint {
    fn from_point(pt: &NonlinearPoint<'_>) -> Self {
        Self {
            volts: pt
                .linear
                .probes
                .volts
                .iter()
                .map(|&(k, v)| (k.into(), v))
                .collect(),
            amperes: pt
                .linear
                .probes
                .amperes
                .iter()
                .map(|&(k, v)| (k.into(), v))
                .collect(),
            residual_amperes: pt.linear.probes.residual_amperes,
            residual_volts: pt.linear.residual_volts,
            iterations: pt.linear.iterations,
        }
    }
}

/// Owned snapshot of one frequency point from [`NonlinearDeck::ac_sweep`].
#[derive(Debug, Clone)]
pub struct OwnedAcPoint {
    /// Evaluated frequency.
    pub frequency: electra_ac::Frequency,
    /// Named complex phasor node voltages.
    pub volts: Vec<(Box<str>, ElectricPotential<Complex64>)>,
    /// Largest KCL current residual magnitude.
    pub residual_amperes: ElectricCurrent,
    /// Largest ideal-source voltage residual magnitude.
    pub residual_volts: ElectricPotential,
}

impl OwnedAcPoint {
    fn from_point(pt: &SmallSignalPoint<'_>, names: &[String]) -> Self {
        let volts = names
            .iter()
            .filter_map(|n| pt.voltage(n).map(|v| (n.as_str().into(), v)))
            .collect();
        Self {
            frequency: pt.frequency(),
            volts,
            residual_amperes: pt.residual_amperes(),
            residual_volts: pt.residual_volts(),
        }
    }
}

fn split_paren_tokens(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for ch in text.chars() {
        match ch {
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                depth = depth.saturating_sub(1);
                cur.push(ch);
            }
            c if c.is_whitespace() && depth == 0 => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn parse_tf_directive(text: &str) -> Result<TransferFunctionSpec, String> {
    let toks = split_paren_tokens(text);
    if toks.len() != 2 {
        return Err(".tf expects: .tf V(out[,ref])|I(src) insrc".into());
    }
    let output = SmallSignalOutput::parse(&toks[0])?;
    Ok(TransferFunctionSpec {
        output,
        input_source: toks[1].clone(),
    })
}

fn parse_sens_directive(text: &str) -> Result<SensitivitySpec, String> {
    let toks = split_paren_tokens(text);
    match toks.as_slice() {
        [out_tok] => Ok(SensitivitySpec {
            output: SmallSignalOutput::parse(out_tok)?,
            ac: None,
        }),
        [out_tok, ac_kw, kind, np, fstart, fstop] if ac_kw.eq_ignore_ascii_case("ac") => {
            let output = SmallSignalOutput::parse(out_tok)?;
            let ac = AcSpec::from_tokens(kind, np, fstart, fstop)?;
            Ok(SensitivitySpec {
                output,
                ac: Some(ac),
            })
        }
        _ => {
            Err(".sens expects: .sens V(out[,ref])|I(src) [AC DEC|OCT|LIN NP FSTART FSTOP]".into())
        }
    }
}

fn parse_disto_directive(text: &str) -> Result<DistoSpec, String> {
    let toks = split_paren_tokens(text);
    match toks.as_slice() {
        [kind, np, fstart, fstop] => {
            let sweep = AcSpec::from_tokens(kind, np, fstart, fstop)?;
            Ok(DistoSpec {
                sweep,
                f2_over_f1: None,
            })
        }
        [kind, np, fstart, fstop, ratio_tok] => {
            let sweep = AcSpec::from_tokens(kind, np, fstart, fstop)?;
            let ratio = super::number::magnitude(ratio_tok)
                .ok_or_else(|| format!("invalid .disto f2overf1 ratio '{ratio_tok}'"))?;
            if !(ratio.is_finite()
                && ratio > 0.0
                && (ratio - 1.0).abs() > 1e-12
                && (ratio - 2.0).abs() > 1e-12)
            {
                return Err(".disto f2overf1 must be finite, > 0, != 1, and != 2".into());
            }
            Ok(DistoSpec {
                sweep,
                f2_over_f1: Some(ratio),
            })
        }
        _ => Err(".disto expects: .disto DEC|OCT|LIN NP FSTART FSTOP [f2overf1]".into()),
    }
}

#[inline]
pub(super) fn strip_directive<'a>(card: &'a str, directive: &str) -> Option<&'a str> {
    // Most cards are parts: the first byte tells them from a directive without a call.
    if card.as_bytes().first() != directive.as_bytes().first() {
        return None;
    }
    strip_word(card, directive)
}

fn strip_word<'a>(card: &'a str, directive: &str) -> Option<&'a str> {
    let (head, rest) = card.split_at_checked(directive.len())?;
    if !head.eq_ignore_ascii_case(directive) {
        return None;
    }
    if rest.is_empty() || rest.starts_with(char::is_whitespace) {
        Some(rest.trim())
    } else {
        None
    }
}
