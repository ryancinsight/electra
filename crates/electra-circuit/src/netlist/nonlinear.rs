//! SPICE decks with devices: `.model`, `D`, `Q`, `M`, `B`, `.subckt`, `X`, `.include`,
//! `.param`, `{expr}`, `.temp`, `.ac`, `.options` and the analyses of a `.control` block.
//!
//! What a deck states is either used, or known to have no effect on a result, or refused
//! with its line. Nothing is left out in silence.
use super::{
    Cards, FileError, ParseError,
    behavioral::{BehavioralExpr, BehavioralSource},
    device::Source,
    expr::Params,
    flat,
    model::{Card, Kind, MosfetParts, Setting, Uncharged},
    title,
    value::{Unit, Value},
};
use crate::analysis::ac_spec::AcSpec;
use crate::analysis::mna::nonlinear::{
    AcExcitation, HarmonicBalancePoint, HarmonicBalanceSpec, NewtonOptions, NonlinearCircuit,
    NonlinearError, NonlinearPoint, SmallSignal, SmallSignalPoint, TransientAccuracy,
};
use crate::semiconductor::{Bipolar, DiodeModel, Mosfet, ThermodynamicTemperature};
use crate::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, TranSpec, Transient,
};
use electra_ac::Complex64;
use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::fs;
use std::path::{Path, PathBuf};

const ROOM_K: f64 = 300.15;
const CELSIUS_OFFSET: f64 = 273.15;
/// Deepest nesting of files and of subcircuits.
const MAX_DEPTH: usize = 32;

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
    Behavioral {
        name: String,
        nodes: [String; 2],
        source: BehavioralSource,
    },
}

/// Parsed SPICE deck with semiconductor models, `.param` expressions, `.temp`, `.ac`, `.tran`,
/// `.options`, and pre-extracted small-signal AC source phasors.
pub struct NonlinearDeck {
    title: Option<Box<str>>,
    linear_deck: String,
    temperature: ThermodynamicTemperature,
    ac: Option<AcSpec>,
    tran: Option<TranSpec>,
    options: NewtonOptions,
    ac_sources: Vec<(Box<str>, AcExcitation)>,
    diodes: Vec<DiodeModel>,
    bipolars: Vec<Bipolar>,
    mosfets: Vec<Mosfet>,
    devices: Vec<DeviceSpec>,
    /// A device and the parameter whose charge its model leaves out.
    uncharged: Option<(String, &'static str)>,
}

/// Parse a SPICE nonlinear deck from text.
pub fn parse_nonlinear(text: &str) -> Result<NonlinearDeck, ParseError> {
    NonlinearDeck::read(text, None)
}

/// Parse a SPICE nonlinear deck from a file path, which `.include` paths are relative to.
pub fn parse_nonlinear_file(path: impl AsRef<Path>) -> Result<NonlinearDeck, FileError> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|err| FileError {
        path: path.to_path_buf(),
        error: ParseError::new(1, err.to_string()),
    })?;
    NonlinearDeck::read(&text, Some(path)).map_err(|error| FileError {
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
                .any(|pair| pair.is_none_or(|(_, value)| Value::literal(value).is_err()))
    };
    braced.any(operator) || strip_directive(card, ".param").is_some_and(bare)
}

/// Whether only [`parse_nonlinear`] reads a deck: one with `.model`, `D`, `Q`, `M`, `B`,
/// `.options`, `.temp`, `.ac`, arithmetic or parameters without a unit.
pub fn looks_nonlinear(text: &str) -> bool {
    let titled = nonlinear_title(text).is_some();
    let mut in_control = false;
    let mut found = false;
    for raw in text.lines().skip(usize::from(titled)) {
        let card = super::code(raw);
        let Some(head) = card.split_whitespace().next() else {
            continue;
        };
        let is = |names: &[&str]| names.iter().any(|name| head.eq_ignore_ascii_case(name));
        if head.starts_with('*') {
            continue;
        }
        if is(&[".control", ".endc"]) {
            in_control = is(&[".control"]);
        } else if in_control {
            found |= is(&["ac", "option", "options"]);
        } else {
            found |= is(&[".model", ".options", ".option", ".temp", ".ac"])
                || head.starts_with(['D', 'd', 'Q', 'q', 'M', 'm', 'B', 'b'])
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

    fn read(&mut self, rest: &str, params: &Params) -> Result<(), String> {
        for word in rest.split_whitespace() {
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
                "temp" => self.temperature(0, value)?,
                "tnom" => self.temperature(1, value)?,
                "gmin" => self.solver.leakage = ElectricConductance::from_base(value),
                "reltol" => self.solver.relative = Dimensionless::from_base(value),
                "abstol" => self.solver.current_absolute = ElectricCurrent::from_base(value),
                "vntol" => self.solver.voltage_absolute = ElectricPotential::from_base(value),
                "itl1" | "itl2" => {
                    self.solver.max_iterations = self.solver.max_iterations.max(value as usize);
                }
                _ => return Err(format!("option '{name}' is not supported")),
            }
        }
        Ok(())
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
struct Origin {
    line: usize,
    file: String,
}

impl Origin {
    fn error(&self, message: impl std::fmt::Display) -> ParseError {
        ParseError::new(self.line, format!("{}{message}", self.file))
    }
}

/// A card without its comment, joined with its continuation lines.
#[derive(Clone, Debug)]
struct Line {
    origin: Origin,
    text: String,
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
    ports: Vec<String>,
    /// Defaults of its parameters.
    defaults: Vec<(String, String)>,
    body: Vec<Line>,
    inner: Definitions,
}

type Definitions = HashMap<String, Subcircuit>;

/// Separate the subcircuits of a scope from its other cards.
fn define(lines: Vec<Line>) -> Result<(Vec<Line>, Definitions), ParseError> {
    let (mut rest, mut found) = (Vec::new(), Definitions::new());
    let mut lines = lines.into_iter();
    while let Some(line) = lines.next() {
        let Some(header) = strip_directive(&line.text, ".subckt") else {
            rest.push(line);
            continue;
        };
        let header = tighten(header);
        let mut words = header
            .split_whitespace()
            .filter(|word| !word.eq_ignore_ascii_case("params:"));
        let name = words
            .next()
            .ok_or_else(|| line.origin.error(".subckt expects a name"))?;
        let name = name.to_ascii_lowercase();
        let (mut ports, mut defaults) = (Vec::new(), Vec::new());
        for word in words {
            match word.split_once('=') {
                Some((name, value)) => defaults.push((name.to_ascii_lowercase(), value.into())),
                None if defaults.is_empty() => ports.push(word.to_ascii_lowercase()),
                None => return Err(line.origin.error(format!("unexpected field '{word}'"))),
            }
        }
        let distinct: HashSet<&String> = ports.iter().collect();
        if distinct.len() != ports.len() || ports.iter().any(|port| ground(port)) {
            return Err(line
                .origin
                .error("the ports must be distinct and not ground"));
        }
        let (mut body, mut depth) = (Vec::new(), 1);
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
            return Err(line.origin.error(format!("unterminated .subckt '{name}'")));
        }
        let (body, inner) = define(body)?;
        let definition = Subcircuit {
            ports,
            defaults,
            body,
            inner,
        };
        if found.insert(name.clone(), definition).is_some() {
            return Err(line.origin.error(format!("duplicate subcircuit '{name}'")));
        }
    }
    Ok((rest, found))
}

fn ground(node: &str) -> bool {
    node == "0" || node.eq_ignore_ascii_case("gnd")
}

/// Names that are valid in the deck or in one instance of a subcircuit.
struct Scope<'d> {
    /// Path of the instance, empty for the deck.
    path: String,
    ports: HashMap<String, String>,
    /// Full name of every model that is visible here.
    models: HashMap<String, String>,
    params: Params,
    /// Definitions from the outermost to the innermost.
    definitions: Vec<&'d Definitions>,
}

impl Scope<'_> {
    fn node(&self, name: &str) -> String {
        if self.path.is_empty() {
            return name.into();
        }
        if ground(name) {
            return "0".into();
        }
        let port = self.ports.get(&name.to_ascii_lowercase()).cloned();
        port.unwrap_or_else(|| format!("{}/{name}", self.path))
    }

    /// Full name of a part. Its first letter must stay the first, because it tells its kind.
    fn part(&self, name: &str) -> String {
        if self.path.is_empty() {
            return name.into();
        }
        match name.split_at_checked(1) {
            Some((kind, rest)) => format!("{kind}_{}_{rest}", self.path.replace('/', "_")),
            None => name.into(),
        }
    }

    fn model(&self, name: &str) -> Option<&String> {
        self.models.get(&name.to_ascii_lowercase())
    }

    /// Put the full names into a card.
    fn qualify(&self, card: &str) -> Result<String, String> {
        let mut words: Vec<String> = card.split_whitespace().map(Into::into).collect();
        let kind = words[0].as_bytes()[0].to_ascii_uppercase();
        let nodes = match kind {
            b'K' => 0,
            b'Q' => 3,
            b'M' | b'E' | b'G' => 4,
            _ => 2,
        };
        words[0] = self.part(&words[0]);
        for word in words.iter_mut().skip(1).take(nodes) {
            *word = self.node(word);
        }
        let Some(rest) = words.get_mut(nodes + 1..) else {
            // The reader of the part reports what is missing.
            return Ok(words.join(" "));
        };
        match kind {
            b'D' | b'M' | b'Q' => {
                // A substrate node stands before the model of a bipolar transistor.
                let substrate = kind == b'Q'
                    && rest.first().is_some_and(|word| self.model(word).is_none())
                    && rest.get(1).is_some_and(|word| self.model(word).is_some());
                if substrate {
                    rest[0] = self.node(&rest[0]);
                }
                if let Some(word) = rest.get_mut(usize::from(substrate))
                    && let Some(model) = self.model(word)
                {
                    *word = model.clone();
                }
            }
            b'F' | b'H' => {
                if let Some(word) = rest.first_mut() {
                    *word = self.part(word);
                }
            }
            b'K' => {
                for word in rest.iter_mut().take(2) {
                    *word = self.part(word);
                }
            }
            b'B' => {
                let (kind, source) = behavioral(&rest.join(" "), &self.params)?;
                let mut expression = source;
                if !self.path.is_empty() {
                    expression.rewrite_nodes(|node| self.node(node));
                }
                let text = format!("{kind}={}", expression.format_expr());
                words.truncate(nodes + 1);
                words.push(text);
            }
            _ => {}
        }
        Ok(words.join(" "))
    }
}

/// Read `I=expression` or `V=expression`.
fn behavioral(text: &str, params: &Params) -> Result<(char, BehavioralExpr), String> {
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
fn expand(card: &str, params: &Params) -> Result<String, String> {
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

/// Remove the space around `=`.
fn tighten(card: &str) -> String {
    let parts: Vec<&str> = card.split('=').map(str::trim).collect();
    parts.join("=")
}

/// Excitation of the AC part of a V or I card.
fn excitation(kind: u8, words: &str) -> Result<Option<AcExcitation>, String> {
    let unit = if kind == b'V' {
        Unit::Volt
    } else {
        Unit::Ampere
    };
    // The nodes come before the values. The linear reader reports missing ones.
    let mut fields = words.split_whitespace();
    let (Some(_), Some(_), Some(_)) = (fields.next(), fields.next(), fields.clone().next()) else {
        return Ok(None);
    };
    Ok(Source::read(fields, unit)?.phasor.map(|(size, degrees)| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let phasor = Complex64::new(size * cos, size * sin);
        if kind == b'V' {
            AcExcitation::Voltage(ElectricPotential::from_base(phasor))
        } else {
            AcExcitation::Current(ElectricCurrent::from_base(phasor))
        }
    }))
}

/// Cards of the parts, which wait for the temperatures of the whole deck.
#[derive(Default)]
struct Parts {
    models: HashMap<String, Card>,
    devices: Vec<Line>,
    linear: Vec<Line>,
    sources: Vec<(Box<str>, AcExcitation)>,
    names: HashSet<String>,
}

impl Parts {
    /// Read the models and parameters of a scope, which can stand after their use.
    fn open(&mut self, scope: &mut Scope<'_>, lines: &[Line]) -> Result<(), ParseError> {
        for Line { origin, text } in lines {
            if let Some(rest) = strip_directive(text, ".param") {
                scope.params.parse_card(rest).map_err(|e| origin.error(e))?;
            }
        }
        let mut own = HashSet::new();
        for Line { origin, text } in lines {
            let Some(rest) = strip_directive(text, ".model") else {
                continue;
            };
            let read = expand(rest, &scope.params).and_then(|rest| Card::read(&rest));
            let (name, card) = read.map_err(|e| origin.error(format!(".model: {e}")))?;
            if !own.insert(name.clone()) {
                return Err(origin.error(format!("duplicate model '{name}'")));
            }
            let full = if scope.path.is_empty() {
                name.clone()
            } else {
                format!("{}/{name}", scope.path).to_ascii_lowercase()
            };
            scope.models.insert(name, full.clone());
            self.models.insert(full, card);
        }
        Ok(())
    }

    /// Place a part, or all parts of a subcircuit.
    fn place(
        &mut self,
        scope: &Scope<'_>,
        origin: &Origin,
        text: &str,
        depth: usize,
    ) -> Result<(), ParseError> {
        let err = |message: String| origin.error(message);
        let card = expand(text, &scope.params).map_err(err)?;
        let label = card.split_whitespace().next().unwrap_or("");
        if label.starts_with('.') {
            return Err(err(format!("unsupported directive '{label}'")));
        }
        if label.starts_with(['X', 'x']) {
            return self.instance(scope, origin, &card, depth);
        }
        let named = |e: String| err(format!("{label}: {e}"));
        let card = scope.qualify(&card).map_err(named)?;
        let (name, rest) = card.split_once(char::is_whitespace).unwrap_or((&card, ""));
        if !self.names.insert(name.to_ascii_lowercase()) {
            return Err(err(format!("duplicate element name '{name}'")));
        }
        let kind = name.as_bytes()[0].to_ascii_uppercase();
        if matches!(kind, b'V' | b'I') {
            let found = excitation(kind, rest).map_err(named)?;
            self.sources.extend(found.map(|found| (name.into(), found)));
        }
        let line = Line {
            origin: origin.clone(),
            text: card,
        };
        if matches!(kind, b'D' | b'Q' | b'M' | b'B') {
            self.devices.push(line);
        } else {
            self.linear.push(line);
        }
        Ok(())
    }

    /// Place an instance `Xname node ... subcircuit [name=value ...]`.
    fn instance(
        &mut self,
        scope: &Scope<'_>,
        origin: &Origin,
        card: &str,
        depth: usize,
    ) -> Result<(), ParseError> {
        let mut words = card
            .split_whitespace()
            .filter(|word| !word.eq_ignore_ascii_case("params:"));
        let name = words.next().unwrap_or("");
        let err = |message: String| origin.error(format!("{name}: {message}"));
        if depth >= MAX_DEPTH {
            return Err(err("the subcircuits are nested too deeply".into()));
        }
        let (mut nodes, mut values) = (Vec::new(), Vec::new());
        for word in words {
            match word.split_once('=') {
                Some((name, value)) => {
                    let value = scope.params.eval_token(value).map_err(err)?;
                    values.push((name.to_ascii_lowercase(), value));
                }
                None if values.is_empty() => nodes.push(word),
                None => return Err(err(format!("unexpected field '{word}'"))),
            }
        }
        let kind = nodes
            .pop()
            .ok_or_else(|| err("expected a subcircuit".into()))?;
        let key = kind.to_ascii_lowercase();
        let known = (0..scope.definitions.len()).rev();
        let found = known
            .filter_map(|at| Some((at, scope.definitions[at].get(&key)?)))
            .next();
        let (at, definition) = found.ok_or_else(|| err(format!("unknown subcircuit '{kind}'")))?;
        if nodes.len() != definition.ports.len() {
            let (want, got) = (definition.ports.len(), nodes.len());
            return Err(err(format!(
                "'{kind}' has {want} ports, but {got} nodes are given"
            )));
        }
        let mut params = scope.params.clone();
        for (name, value) in &definition.defaults {
            params.insert(name, value.trim_start_matches('{').trim_end_matches('}'));
        }
        for (name, value) in values {
            if !definition.defaults.iter().any(|(known, _)| *known == name) {
                return Err(err(format!("'{kind}' has no parameter '{name}'")));
            }
            params.insert(&name, &format!("{value:e}"));
        }
        let mut definitions = scope.definitions[..=at].to_vec();
        definitions.push(&definition.inner);
        let path = if scope.path.is_empty() {
            name.to_owned()
        } else {
            format!("{}/{name}", scope.path)
        };
        let ports = definition.ports.iter().cloned();
        let mut inside = Scope {
            path,
            ports: ports
                .zip(nodes.iter().map(|node| scope.node(node)))
                .collect(),
            models: scope.models.clone(),
            params,
            definitions,
        };
        self.open(&mut inside, &definition.body)?;
        for Line { origin, text } in &definition.body {
            let declares = |name| strip_directive(text, name).is_some();
            if !declares(".param") && !declares(".model") {
                self.place(&inside, origin, text, depth + 1)?;
            }
        }
        Ok(())
    }

    /// Model that a device names, of the kind that `pick` accepts.
    fn model<T>(&self, name: &str, pick: impl Fn(Kind) -> Option<T>) -> Result<(&Card, T), String> {
        let card = self.models.get(&name.to_ascii_lowercase());
        let card = card.ok_or_else(|| format!("unknown model '{name}'"))?;
        let picked = pick(card.kind).ok_or_else(|| format!("model '{name}' is of another kind"))?;
        Ok((card, picked))
    }
}

impl NonlinearDeck {
    /// Parse a SPICE deck containing linear cards, `.model`/`D`/`Q`/`M`/`B` cards,
    /// `.subckt`/`X`, `.include`, `.param`/`{expr}`, `.temp`, `.ac`, `.tran`, `.dc`,
    /// `.options`, and `.control` blocks.
    pub fn parse(text: &str) -> Result<Self, ParseError> {
        Self::read(text, None)
    }

    fn read(text: &str, path: Option<&Path>) -> Result<Self, ParseError> {
        let deck_title = nonlinear_title(text);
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
        let (lines, definitions) = define(lines)?;
        let mut parts = Parts::default();
        let mut scope = Scope {
            path: String::new(),
            ports: HashMap::new(),
            models: HashMap::new(),
            params: Params::default(),
            definitions: vec![&definitions],
        };
        parts.open(&mut scope, &lines)?;
        let params = &scope.params;
        let mut settings = Settings {
            solver: NewtonOptions::default(),
            celsius: [None; 2],
        };
        let [mut dc, mut tran, mut ac] = [const { Request([const { None }; 2]) }; 3];
        let mut control: Option<Origin> = None;
        let mut ended = false;
        for Line { origin, text: card } in &lines {
            let err = |message: String| origin.error(message);
            if ended {
                return Err(err("unexpected content after .end".into()));
            }
            if [".param", ".model"]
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
            if control.is_none() && !word.starts_with('.') {
                parts.place(&scope, origin, card, 0)?;
                continue;
            }
            let card = expand(card, params).map_err(err)?;
            let rest = card[word.len().min(card.len())..].trim();
            let inside = control.is_some();
            let request = |name: &str| {
                if inside {
                    is(name)
                } else {
                    is(&format!(".{name}"))
                }
            };
            if request("dc") {
                dc.put(inside, origin, rest).map_err(err)?;
            } else if request("tran") {
                tran.put(inside, origin, rest).map_err(err)?;
            } else if request("ac") {
                ac.put(inside, origin, rest).map_err(err)?;
            } else if request("options") || request("option") {
                settings.read(rest, params).map_err(err)?;
            } else if inside {
                return Err(err(format!("unsupported .control command '{word}'")));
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

        let [celsius, reference] = settings.celsius;
        let kelvin = |celsius: Option<f64>| celsius.map_or(ROOM_K, |c| c + CELSIUS_OFFSET);
        let kelvin = [kelvin(celsius), kelvin(reference)];
        let mut deck = Self {
            title: deck_title.map(Into::into),
            linear_deck: String::new(),
            temperature: ThermodynamicTemperature::from_base(kelvin[0]),
            ac,
            tran: None,
            options: settings.solver,
            ac_sources: Vec::new(),
            diodes: Vec::new(),
            bipolars: Vec::new(),
            mosfets: Vec::new(),
            devices: Vec::new(),
            uncharged: None,
        };
        let setting = Setting { params, kelvin };
        let mut series = Vec::new();
        for Line { origin, text } in &parts.devices {
            let name = text.split_whitespace().next().unwrap_or("");
            let mut resistors = Vec::new();
            deck.device(text, &parts, &setting, &mut resistors)
                .map_err(|e| origin.error(format!("{name}: {e}")))?;
            series.extend(resistors.into_iter().map(|text| Line {
                origin: origin.clone(),
                text,
            }));
        }
        let mut linear = std::mem::take(&mut parts.linear);
        linear.append(&mut series);
        for (directive, request) in [(".dc", dc), (".tran", tran)] {
            linear.extend(request.take().map(|Line { origin, text }| Line {
                origin,
                text: format!("{directive} {text}"),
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
        Ok(deck)
    }

    /// Read a D, Q, M or B card. The resistances of a MOSFET become cards of their own.
    fn device(
        &mut self,
        card: &str,
        parts: &Parts,
        setting: &Setting<'_>,
        series: &mut Vec<String>,
    ) -> Result<(), String> {
        let words: Vec<&str> = card.split_whitespace().collect();
        let (name, args) = (words[0].to_owned(), &words[1..]);
        let mut note = |found: Uncharged| {
            if let Some(parameter) = found {
                self.uncharged.get_or_insert((name.clone(), parameter));
            }
        };
        match name.as_bytes()[0].to_ascii_uppercase() {
            b'B' => {
                let [a, b, source @ ..] = args else {
                    return Err("expected Bname n+ n- I=expression or V=expression".into());
                };
                let (kind, expression) = behavioral(&source.join(" "), setting.params)?;
                let source = if kind == 'I' {
                    BehavioralSource::Current(expression)
                } else {
                    BehavioralSource::Voltage(expression)
                };
                let nodes = [a, b].map(|node| node.to_string());
                self.devices.push(DeviceSpec::Behavioral {
                    name,
                    nodes,
                    source,
                });
            }
            b'D' => {
                let [a, b, model, rest @ ..] = args else {
                    return Err("expected Dname anode cathode model [area]".into());
                };
                let (card, ()) = parts.model(model, |kind| (kind == Kind::Diode).then_some(()))?;
                self.diodes.push(card.diode(rest, setting)?);
                let nodes = [a, b].map(|node| node.to_string());
                let model = self.diodes.len() - 1;
                self.devices.push(DeviceSpec::Diode { name, nodes, model });
            }
            b'Q' => {
                let [c, b, e, rest @ ..] = args else {
                    return Err("expected Qname c b e [substrate] model [area]".into());
                };
                // A substrate node stands before the model. It carries no direct current.
                let known = |at: usize| {
                    let word = rest.get(at)?.to_ascii_lowercase();
                    parts.models.contains_key(&word).then_some(at)
                };
                let at = known(0).or_else(|| known(1)).unwrap_or(0);
                let model = rest.get(at).ok_or("expected a model")?;
                let (card, polarity) = parts.model(model, |kind| match kind {
                    Kind::Bipolar(polarity) => Some(polarity),
                    _ => None,
                })?;
                let (model, uncharged) = card.bipolar(polarity, &rest[at + 1..], setting)?;
                note(uncharged);
                self.bipolars.push(model);
                let nodes = [c, b, e].map(|node| node.to_string());
                let model = self.bipolars.len() - 1;
                self.devices
                    .push(DeviceSpec::Bipolar { name, nodes, model });
            }
            _ => {
                let [d, g, s, b, model, rest @ ..] = args else {
                    return Err("expected Mname d g s b model [W=...] [L=...]".into());
                };
                let (card, polarity) = parts.model(model, |kind| match kind {
                    Kind::Mosfet(polarity) => Some(polarity),
                    _ => None,
                })?;
                let (
                    MosfetParts {
                        model,
                        series: ohms,
                    },
                    uncharged,
                ) = card.mosfet(polarity, rest, setting)?;
                note(uncharged);
                self.mosfets.push(model);
                let mut nodes = [d, g, s, b].map(|node| node.to_string());
                for (at, end, ohms) in [(0, "drain", ohms[0]), (2, "source", ohms[1])] {
                    if ohms > 0. {
                        let inner = format!("{name}#{end}");
                        series.push(format!("R{inner} {} {inner} {ohms:e}", nodes[at]));
                        nodes[at] = inner;
                    }
                }
                let model = self.mosfets.len() - 1;
                self.devices.push(DeviceSpec::Mosfet { name, nodes, model });
            }
        }
        Ok(())
    }

    /// Refuse an analysis in time or frequency for a model without its charges.
    fn charged(&self) -> Result<(), NonlinearError> {
        self.uncharged.as_ref().map_or(Ok(()), |(name, parameter)| {
            Err(NonlinearError::Source(format!(
                "{name}: the charge of parameter '{parameter}' is not modelled, so only DC analyses hold"
            )))
        })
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

    /// Parsed `.tran` specification, if present.
    #[must_use]
    pub fn tran_spec(&self) -> Option<TranSpec> {
        self.tran
    }

    /// Solver options parsed from `.options` (`gmin`, `reltol`, `abstol`, `vntol`, `itl1`/`itl2`).
    #[must_use]
    pub fn options(&self) -> NewtonOptions {
        self.options
    }

    /// Construct a [`NonlinearCircuit`] borrowing this deck's built semiconductor models.
    pub fn build(&self) -> Result<NonlinearCircuit<'_>, NonlinearError> {
        let base = flat::parse(&self.linear_deck).map_err(|e| NonlinearError::Source(e.message))?;
        let mut net = NonlinearCircuit::new(base);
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
                DeviceSpec::Behavioral {
                    name,
                    nodes,
                    source,
                } => {
                    let nodes = [&*nodes[0], &*nodes[1]];
                    match source {
                        BehavioralSource::Current(expression) => {
                            net.behavioral_current(name, nodes, expression.clone())?;
                        }
                        BehavioralSource::Voltage(expression) => {
                            net.behavioral_voltage(name, nodes, expression.clone())?;
                        }
                    }
                }
            }
        }
        Ok(net)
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

    /// Execute the deck's `.tran` analysis.
    pub fn transient(
        &self,
        options: NewtonOptions,
        accuracy: TransientAccuracy,
    ) -> Result<Transient, NonlinearError> {
        self.charged()?;
        let net = self.build()?;
        let missing = NonlinearError::Transient(crate::analysis::tran::TranError::MissingDirective);
        let spec = self.tran.ok_or(missing)?;
        net.transient_within(spec, options, accuracy)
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

fn strip_directive<'a>(card: &'a str, directive: &str) -> Option<&'a str> {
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
