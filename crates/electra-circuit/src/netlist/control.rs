use super::{ParseError, number::magnitude, value::Unit};
use crate::{
    AcSpec, Circuit, Element, LinearSweep, MeasureDim, SweepError, SweepRange, TranMeasure,
    TranSpec, analysis::sweep::SweepPlan, analysis::tran::parse_meas_tran,
};
use aequitas::Quantity;

/// A single parsed command inside a SPICE `.control` / `.endc` block.
#[derive(Clone, Debug, PartialEq)]
pub enum ControlCommand {
    /// DC operating-point analysis (`op`).
    Op,
    /// DC transfer sweep (`dc SOURCE START STOP STEP`).
    Dc {
        /// Independent source name.
        source: String,
        /// Start value token.
        start: String,
        /// Stop value token.
        stop: String,
        /// Step value token.
        step: String,
    },
    /// Small-signal AC frequency sweep (`ac DEC|OCT|LIN NP FSTART FSTOP`).
    Ac {
        /// Sweep spacing (`DEC`, `OCT`, or `LIN`).
        kind: String,
        /// Points count token (or `{expr}`).
        points: String,
        /// Start frequency token (or `{expr}`).
        start: String,
        /// Stop frequency token (or `{expr}`).
        stop: String,
    },
    /// Multi-port S-parameter sweep (`sp DEC|OCT|LIN NP FSTART FSTOP`).
    Sp {
        /// Sweep spacing (`DEC`, `OCT`, or `LIN`).
        kind: String,
        /// Points count token (or `{expr}`).
        points: String,
        /// Start frequency token (or `{expr}`).
        start: String,
        /// Stop frequency token (or `{expr}`).
        stop: String,
    },
    /// Transient time-domain sweep (`tran TSTEP TSTOP [TSTART [TMAX]] [UIC]`).
    Tran {
        /// Output time step token (or `{expr}`).
        step: String,
        /// Stop time token (or `{expr}`).
        stop: String,
        /// Optional start time token (or `{expr}`).
        start: Option<String>,
        /// Optional maximum internal step token (or `{expr}`).
        max_step: Option<String>,
        /// Whether the run starts from initial conditions and not from the operating point.
        uic: bool,
    },
    /// Print one or more node/branch expressions (or `all`) from the latest analysis.
    Print {
        /// Expressions (or `["all"]`) to evaluate and print.
        expressions: Vec<String>,
    },
    /// Emit text to script output (`echo ...`).
    Echo {
        /// Message text after `echo`.
        text: String,
    },
    /// Alter a circuit element value or parameter (`alter DEV [PARAM] [=] VALUE` or `alter @DEV[PARAM] [=] VALUE`).
    Alter {
        /// Element instance name (e.g. `"R2"`).
        device: String,
        /// Optional element parameter name (e.g. `"resistance"`, `"dc"`, `"ac"`).
        param: Option<String>,
        /// New value token (number with optional SPICE suffix, or `{expr}`).
        value: String,
    },
    /// Alter a top-level `.param` value (`alterparam NAME [=] VALUE`).
    AlterParam {
        /// Parameter name.
        name: String,
        /// New value token.
        value: String,
    },
    /// Evaluate a transient measurement (`meas ...` / `measure ...`).
    Meas {
        /// Argument text after `meas` / `measure`.
        raw: String,
    },
    /// Update solver options (`option ...` / `options ...`).
    Option {
        /// Option assignments after `option` / `options`.
        raw: String,
    },
    /// Terminate control script execution (`quit` or `end`).
    Quit,
}

/// Split a `print` command argument tail into individual expressions while keeping
/// parenthesized arguments intact and joining infix binary operators (`+`, `-`, `*`, `/`, `^`).
pub(super) fn split_print_expressions(rest: &str) -> Result<Vec<String>, String> {
    let mut raw_tokens: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut paren = 0usize;
    let mut brace = 0usize;
    for ch in rest.chars() {
        match ch {
            '(' => {
                paren += 1;
                cur.push(ch);
            }
            ')' => {
                if paren == 0 {
                    return Err("print: unmatched ')'".into());
                }
                paren -= 1;
                cur.push(ch);
            }
            '{' => {
                brace += 1;
                cur.push(ch);
            }
            '}' => {
                if brace == 0 {
                    return Err("print: unmatched '}'".into());
                }
                brace -= 1;
                cur.push(ch);
            }
            c if c.is_whitespace() && paren == 0 && brace == 0 => {
                if !cur.is_empty() {
                    raw_tokens.push(std::mem::take(&mut cur));
                }
            }
            c => cur.push(c),
        }
    }
    if paren != 0 {
        return Err("print: unterminated '('".into());
    }
    if brace != 0 {
        return Err("print: unterminated '{'".into());
    }
    if !cur.is_empty() {
        raw_tokens.push(cur);
    }
    if raw_tokens.is_empty() {
        return Err("print expects at least one expression".into());
    }
    // Merge tokens separated by standalone infix operators (`v(a) - v(b)` -> one expression).
    let is_binop = |s: &str| matches!(s, "+" | "-" | "*" | "/" | "^");
    let ends_with_op = |s: &str| {
        s.ends_with(['+', '-', '*', '/', '^'])
            && !s.ends_with("e+")
            && !s.ends_with("e-")
            && !s.ends_with("E+")
            && !s.ends_with("E-")
    };
    let mut exprs: Vec<String> = Vec::new();
    let mut i = 0;
    while i < raw_tokens.len() {
        let mut combined = raw_tokens[i].clone();
        i += 1;
        while i < raw_tokens.len() {
            let next = &raw_tokens[i];
            if is_binop(next) {
                combined.push(' ');
                combined.push_str(next);
                i += 1;
                if i < raw_tokens.len() {
                    combined.push(' ');
                    combined.push_str(&raw_tokens[i]);
                    i += 1;
                }
            } else if ends_with_op(&combined) {
                combined.push(' ');
                combined.push_str(next);
                i += 1;
            } else {
                break;
            }
        }
        exprs.push(combined);
    }
    Ok(exprs)
}

/// Split `rest` on whitespace and standalone `=` at brace depth 0 while keeping `{...}` intact.
fn tokenize_eq_braced(rest: &str, cmd: &str) -> Result<Vec<String>, String> {
    let mut toks: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut brace = 0usize;
    for ch in rest.chars() {
        match ch {
            '{' => {
                brace += 1;
                cur.push(ch);
            }
            '}' => {
                if brace == 0 {
                    return Err(format!("{cmd}: unmatched '}}'"));
                }
                brace -= 1;
                cur.push(ch);
            }
            '=' if brace == 0 => {
                if !cur.is_empty() {
                    toks.push(std::mem::take(&mut cur));
                }
                toks.push("=".into());
            }
            c if c.is_whitespace() && brace == 0 => {
                if !cur.is_empty() {
                    toks.push(std::mem::take(&mut cur));
                }
            }
            c => cur.push(c),
        }
    }
    if brace != 0 {
        return Err(format!("{cmd}: unterminated '{{'"));
    }
    if !cur.is_empty() {
        toks.push(cur);
    }
    Ok(toks)
}

/// Parse an `alter` argument tail:
/// - `alter R2 2k`
/// - `alter R2 = 2k`
/// - `alter R2 resistance 2k` / `alter R2 resistance = 2k` / `alter R2 resistance=2k`
/// - `alter @R2[resistance] = 2k` / `alter @R2[resistance] 2k`
fn parse_alter(rest: &str) -> Result<ControlCommand, String> {
    let rest = rest.trim();
    if rest.is_empty() {
        return Err("alter expects DEVICE [PARAM] [=] VALUE".into());
    }
    let toks = tokenize_eq_braced(rest, "alter")?;
    let refs: Vec<&str> = toks.iter().map(String::as_str).collect();
    if let Some(first) = refs.first()
        && let Some(at_body) = first.strip_prefix('@')
    {
        let Some((dev, bracket_rest)) = at_body.split_once('[') else {
            return Err(format!("alter: expected @DEVICE[PARAM], got '{first}'"));
        };
        let Some(param) = bracket_rest.strip_suffix(']') else {
            return Err(format!("alter: expected @DEVICE[PARAM], got '{first}'"));
        };
        if dev.is_empty() || param.is_empty() {
            return Err(format!("alter: empty device or parameter in '{first}'"));
        }
        let val = match &refs[1..] {
            [v] | ["=", v] if *v != "=" => *v,
            _ => return Err("alter @DEVICE[PARAM] expects [=] VALUE".into()),
        };
        return Ok(ControlCommand::Alter {
            device: dev.to_owned(),
            param: Some(param.to_owned()),
            value: val.to_owned(),
        });
    }
    match refs.as_slice() {
        [device, value] | [device, "=", value] if *device != "=" && *value != "=" => {
            Ok(ControlCommand::Alter {
                device: (*device).to_owned(),
                param: None,
                value: (*value).to_owned(),
            })
        }
        [device, param, value] | [device, param, "=", value]
            if *device != "=" && *param != "=" && *value != "=" =>
        {
            Ok(ControlCommand::Alter {
                device: (*device).to_owned(),
                param: Some((*param).to_owned()),
                value: (*value).to_owned(),
            })
        }
        _ => Err("alter expects DEVICE [PARAM] [=] VALUE".into()),
    }
}

/// Parse an `alterparam` argument tail: `alterparam NAME [=] VALUE`.
fn parse_alterparam(rest: &str) -> Result<ControlCommand, String> {
    let rest = rest.trim();
    if rest.is_empty() {
        return Err("alterparam expects NAME = VALUE".into());
    }
    let toks = tokenize_eq_braced(rest, "alterparam")?;
    let refs: Vec<&str> = toks.iter().map(String::as_str).collect();
    let (name, value) = match refs.as_slice() {
        [name, value] | [name, "=", value]
            if *name != "=" && !name.starts_with('{') && *value != "=" =>
        {
            (*name, *value)
        }
        _ => return Err("alterparam expects NAME = VALUE".into()),
    };
    Ok(ControlCommand::AlterParam {
        name: name.to_owned(),
        value: value.to_owned(),
    })
}

/// Parse one command line inside a `.control` / `.endc` block.
///
/// Supports Increment-1 core verbs (`op`, `dc`, `ac`, `tran`, `print`, `echo`, `alter`,
/// `alterparam`, `meas`/`measure`, `option`/`options`, `quit`/`end`) and fails closed on
/// unsupported verbs by naming the verb.
pub(crate) fn parse_control_line(card: &str) -> Result<ControlCommand, String> {
    let trimmed = card.trim();
    let (word, rest) = trimmed
        .split_once(char::is_whitespace)
        .map_or((trimmed, ""), |(w, r)| (w, r.trim()));
    let is = |name: &str| word.eq_ignore_ascii_case(name);
    if is("op") {
        if !rest.is_empty() {
            return Err(format!("unexpected fields after {word}"));
        }
        return Ok(ControlCommand::Op);
    }
    if is("dc") {
        let mut words = Vec::new();
        super::split_brace_fields_into(rest, &mut words)?;
        let [source, start, stop, step] = words[..] else {
            return Err("expected dc SOURCE START STOP STEP".into());
        };
        return Ok(ControlCommand::Dc {
            source: source.to_owned(),
            start: start.to_owned(),
            stop: stop.to_owned(),
            step: step.to_owned(),
        });
    }
    if is("ac") {
        let mut words = Vec::new();
        super::split_brace_fields_into(rest, &mut words)?;
        let [kind, points, start, stop] = words[..] else {
            return Err("ac expects DEC|OCT|LIN NP FSTART FSTOP".into());
        };
        if !matches!(kind.to_ascii_lowercase().as_str(), "dec" | "oct" | "lin") {
            return Err(format!("ac expects DEC, OCT or LIN, got '{kind}'"));
        }
        if ![points, start, stop].iter().any(|t| t.contains('{')) {
            AcSpec::from_tokens(kind, points, start, stop)?;
        }
        return Ok(ControlCommand::Ac {
            kind: kind.to_owned(),
            points: points.to_owned(),
            start: start.to_owned(),
            stop: stop.to_owned(),
        });
    }
    if is("sp") {
        let mut words = Vec::new();
        super::split_brace_fields_into(rest, &mut words)?;
        let [kind, points, start, stop] = words[..] else {
            return Err("sp expects DEC|OCT|LIN NP FSTART FSTOP".into());
        };
        if !matches!(kind.to_ascii_lowercase().as_str(), "dec" | "oct" | "lin") {
            return Err(format!("sp expects DEC, OCT or LIN, got '{kind}'"));
        }
        if ![points, start, stop].iter().any(|t| t.contains('{')) {
            AcSpec::from_tokens(kind, points, start, stop).map_err(|e| e.replace(".ac", "sp"))?;
        }
        return Ok(ControlCommand::Sp {
            kind: kind.to_owned(),
            points: points.to_owned(),
            start: start.to_owned(),
            stop: stop.to_owned(),
        });
    }
    if is("tran") {
        let mut words = Vec::new();
        super::split_brace_fields_into(rest, &mut words)?;
        let uic = words
            .pop_if(|word| word.eq_ignore_ascii_case("uic"))
            .is_some();
        if !(2..=4).contains(&words.len()) {
            return Err(".tran expects 2 to 4 time values".into());
        }
        if !words.iter().any(|t| t.contains('{')) {
            let _ = tran_spec(words.iter().copied())?;
        }
        return Ok(ControlCommand::Tran {
            step: words[0].to_owned(),
            stop: words[1].to_owned(),
            start: words.get(2).map(|&s| s.to_owned()),
            max_step: words.get(3).map(|&s| s.to_owned()),
            uic,
        });
    }
    if is("print") {
        let expressions = split_print_expressions(rest)?;
        return Ok(ControlCommand::Print { expressions });
    }
    if is("echo") {
        return Ok(ControlCommand::Echo {
            text: rest.to_owned(),
        });
    }
    if is("alter") {
        return parse_alter(rest);
    }
    if is("alterparam") {
        return parse_alterparam(rest);
    }
    if is("meas") || is("measure") {
        if rest.is_empty() {
            return Err(format!("{word} expects measurement arguments"));
        }
        return Ok(ControlCommand::Meas {
            raw: rest.to_owned(),
        });
    }
    if is("option") || is("options") {
        if rest.is_empty() {
            return Err(format!("{word} expects at least one option"));
        }
        return Ok(ControlCommand::Option {
            raw: rest.to_owned(),
        });
    }
    if is("quit") || is("end") {
        if !rest.is_empty() {
            return Err(format!("unexpected fields after {word}"));
        }
        return Ok(ControlCommand::Quit);
    }
    Err(format!("unsupported control command '{word}'"))
}

/// Map a `.meas tran` field dimension to its expected SI [`Unit`].
pub(super) const fn measure_unit(dim: Option<MeasureDim>) -> Unit {
    match dim {
        None => Unit::Gain,
        Some(MeasureDim::Time) => Unit::Second,
        Some(MeasureDim::Voltage) => Unit::Volt,
        Some(MeasureDim::Current) => Unit::Ampere,
    }
}

/// Parse deferred `.meas` / `meas` cards using a dimension-aware numeric evaluator.
///
/// Each entry pairs a card location `S` with an analysis epoch (`0` for top-level `.meas`
/// directives, incrementing for each subsequent `tran` inside `.control`). Duplicate names within
/// the same epoch fail closed; repeated names across distinct `tran` runs replace the earlier one.
pub(super) fn parse_measures<'a, S: Copy>(
    cards: &[(S, usize)],
    text: impl Fn(S) -> &'a str,
    eval: impl Fn(&str, Unit) -> Result<f64, String>,
) -> Result<Vec<TranMeasure>, (S, String)> {
    let mut measures: Vec<(TranMeasure, usize)> = Vec::with_capacity(cards.len());
    for &(at, epoch) in cards {
        let card = text(at);
        let rest = card
            .split_once(char::is_whitespace)
            .map_or("", |(_, r)| r.trim());
        let meas = parse_meas_tran(rest, |tok, dim| eval(tok, measure_unit(dim)))
            .map_err(|msg| (at, msg))?;
        if let Some(slot) = measures
            .iter_mut()
            .find(|(m, _)| m.name.eq_ignore_ascii_case(&meas.name))
        {
            if slot.1 == epoch {
                return Err((at, format!("duplicate measurement name '{}'", meas.name)));
            }
            *slot = (meas, epoch);
        } else {
            measures.push((meas, epoch));
        }
    }
    Ok(measures.into_iter().map(|(m, _)| m).collect())
}

enum ControlTran<S> {
    Ready(TranSpec),
    Deferred { at: S, tokens: Vec<String> },
}

/// Analyses that a deck asks for. `S` tells where a card stands.
pub(super) struct Requests<S> {
    pub sweep: Option<S>,
    control_sweep: Option<S>,
    control_sweep_source: Option<String>,
    directive: Option<TranSpec>,
    command: Option<ControlTran<S>>,
    dc_altered: bool,
    tran_altered: bool,
    measure_epoch: usize,
    pub measures: Vec<(S, usize)>,
    pub commands: Vec<ControlCommand>,
    /// Last card of a `.control` block that has not ended.
    open: Option<S>,
}

impl<S: Copy> Requests<S> {
    pub fn new() -> Self {
        Self {
            sweep: None,
            control_sweep: None,
            control_sweep_source: None,
            directive: None,
            command: None,
            dc_altered: false,
            tran_altered: false,
            measure_epoch: 0,
            measures: Vec::new(),
            commands: Vec::new(),
            open: None,
        }
    }

    /// Read a card that asks for an analysis or belongs to a `.control` block. Returns false
    /// for any other card.
    pub fn read(&mut self, card: &str, at: S) -> Result<bool, String> {
        let mut words = card.split_whitespace();
        let word = words.next().unwrap_or("");
        let is = |name: &str| word.eq_ignore_ascii_case(name);
        let alone = words.clone().next().is_none();
        let once = |fresh: bool, what: &str| {
            let error = || format!("duplicate {what}");
            fresh.then_some(true).ok_or_else(error)
        };
        if self.open.is_some() {
            self.open = Some(at);
            if is(".endc") && alone {
                self.open = None;
                return Ok(true);
            }
            let cmd = parse_control_line(card)?;
            match &cmd {
                ControlCommand::Tran {
                    step,
                    stop,
                    start,
                    max_step,
                    uic,
                } => {
                    if *uic {
                        return Err("uic needs the reader of nonlinear decks".into());
                    }
                    let mut toks = vec![step.clone(), stop.clone()];
                    if let Some(s) = start {
                        toks.push(s.clone());
                    }
                    if let Some(m) = max_step {
                        toks.push(m.clone());
                    }
                    let parsed = if toks.iter().any(|t| t.contains('{')) {
                        ControlTran::Deferred { at, tokens: toks }
                    } else {
                        ControlTran::Ready(tran_spec(toks.iter().map(String::as_str))?)
                    };
                    if !self.tran_altered && self.command.is_some() {
                        return Err("duplicate tran command in .control".into());
                    }
                    self.command = Some(parsed);
                    self.tran_altered = false;
                    self.measure_epoch += 1;
                }
                ControlCommand::Dc { source, .. } => {
                    let same_source = self
                        .control_sweep_source
                        .as_deref()
                        .is_some_and(|prev| prev.eq_ignore_ascii_case(source));
                    if !self.dc_altered && self.control_sweep.is_some() && same_source {
                        return Err("duplicate dc command in .control".into());
                    }
                    self.control_sweep = Some(at);
                    self.control_sweep_source = Some(source.clone());
                    self.dc_altered = false;
                }
                ControlCommand::Alter { .. }
                | ControlCommand::AlterParam { .. }
                | ControlCommand::Option { .. } => {
                    self.dc_altered = true;
                    self.tran_altered = true;
                }
                ControlCommand::Meas { .. } => {
                    self.measures.push((at, self.measure_epoch));
                }
                ControlCommand::Op
                | ControlCommand::Ac { .. }
                | ControlCommand::Sp { .. }
                | ControlCommand::Print { .. }
                | ControlCommand::Echo { .. }
                | ControlCommand::Quit => {}
            }
            self.commands.push(cmd);
            return Ok(true);
        }
        if is(".dc") {
            return once(self.sweep.replace(at).is_none(), ".dc directive");
        }
        if is(".tran") {
            let spec = tran_spec(words)?;
            return once(self.directive.replace(spec).is_none(), ".tran directive");
        }
        if is(".meas") || is(".measure") {
            self.measures.push((at, 0));
            return Ok(true);
        }
        if !is(".op") && !is(".control") {
            return Ok(false);
        }
        if !alone {
            return Err(format!("unexpected fields after {word}"));
        }
        if is(".control") {
            self.open = Some(at);
        }
        Ok(true)
    }

    /// The DC sweep to run (`dc` in `.control` wins over `.dc` directive).
    pub fn dc_sweep(&self) -> Option<S> {
        self.control_sweep.or(self.sweep)
    }

    /// The transient analysis to run. A `tran` command in a `.control` block is the executed
    /// request and wins over a `.tran` directive. A block without an end returns its last
    /// card.
    pub fn transient_with(
        &self,
        eval: impl Fn(&str, Unit) -> Result<f64, String>,
    ) -> Result<Option<TranSpec>, (S, String)> {
        if let Some(at) = self.open {
            return Err((at, "unterminated .control block (missing .endc)".to_owned()));
        }
        match &self.command {
            Some(ControlTran::Ready(spec)) => Ok(Some(*spec)),
            Some(ControlTran::Deferred { at, tokens }) => {
                let mut values = Vec::with_capacity(tokens.len());
                for tok in tokens {
                    let v = eval(tok, Unit::Second).map_err(|msg| (*at, msg))?;
                    values.push(v);
                }
                TranSpec::from_values(&values)
                    .map(Some)
                    .map_err(|msg| (*at, msg))
            }
            None => Ok(self.directive),
        }
    }
}

/// Parse the values after a `.tran` head (or a `tran` control command)
/// into a checked spec.
fn tran_spec<'a>(values: impl Iterator<Item = &'a str>) -> Result<TranSpec, String> {
    let read = |token| Unit::Second.number(token).map_err(|_| token);
    let numbers: Result<Vec<_>, _> = values.map(read).collect();
    let numbers = numbers.map_err(|token| format!(".tran: invalid time value '{token}'"))?;
    TranSpec::from_values(&numbers)
}

pub(super) fn parse_card_with(
    circuit: &Circuit,
    line: usize,
    card: &str,
    eval: impl Fn(&str, Unit) -> Result<f64, String>,
) -> Result<SweepPlan, ParseError> {
    let err = |message: String| ParseError::new(line, message);
    let mut fields = Vec::with_capacity(5);
    super::split_brace_fields_into(card, &mut fields).map_err(err)?;
    let [_, name, start_tok, stop_tok, step_tok] = fields[..] else {
        return Err(err("expected .dc SOURCE START STOP STEP".to_owned()));
    };
    let index = circuit.source(name).map_err(|e| err(e.to_string()))?;
    let unit = match circuit.parts[index].element {
        Element::Voltage { .. } => Unit::Volt,
        Element::Current { .. } => Unit::Ampere,
        _ => return Err(err(SweepError::SourceType(name.to_owned()).to_string())),
    };
    let eval_num = |tok: &str| -> Result<f64, ParseError> {
        let v = if super::value::strip_outer_braces(tok).is_some() {
            eval(tok, unit).map_err(err)?
        } else if let Some(v) = magnitude(tok) {
            v
        } else {
            eval(tok, unit).map_err(|_| {
                err(
                    "expected finite sweep values in source units with optional scale factors"
                        .to_owned(),
                )
            })?
        };
        if !v.is_finite() {
            return Err(err(
                "expected finite sweep values in source units with optional scale factors"
                    .to_owned(),
            ));
        }
        Ok(v)
    };
    let start = eval_num(start_tok)?;
    let stop = eval_num(stop_tok)?;
    let step = eval_num(step_tok)?;
    fn range<D>(start: f64, stop: f64, step: f64) -> LinearSweep<D> {
        LinearSweep {
            start: Quantity::from_base(start),
            stop: Quantity::from_base(stop),
            step: Quantity::from_base(step),
        }
    }
    let range = match unit {
        Unit::Volt => SweepRange::Voltage(range(start, stop, step)),
        Unit::Ampere => SweepRange::Current(range(start, stop, step)),
        _ => unreachable!(),
    };
    circuit
        .plan_at(index, range)
        .map_err(|e| err(e.to_string()))
}
