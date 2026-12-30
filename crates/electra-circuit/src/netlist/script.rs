//! Execution engine for SPICE `.control` / `.endc` scripts (Increment 1: non-interactive core).
//!
//! Supports `op`, `dc`, `ac`, `tran`, `print`, `echo`, `alter`, `alterparam`, `meas`/`measure`,
//! `option`/`options`, and `quit`/`end` over both linear and nonlinear decks. Commands outside
//! the supported set fail closed by name at parse time.
use super::{
    Cards, FileError, NonlinearDeck, Overrides, OwnedAcPoint, OwnedNonlinearPoint, ParseError,
    control::{ControlCommand, measure_unit, parse_control_line},
    device::replace_dc_level,
    number::magnitude,
    value::Unit,
};
use crate::analysis::mna::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearError, SParameterResult, TransientAccuracy,
};
use crate::analysis::tran::parse_meas_tran;
use crate::{MeasureError, MeasuredValue, SourceValue, Transient};
use electra_ac::Complex64;
use std::error::Error;
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};

/// Convergence and accuracy settings used when executing a [`ControlScript`].
#[derive(Clone, Copy, Debug)]
pub struct ControlOptions {
    /// DC / Newton-Raphson solver tolerances.
    pub newton: NewtonOptions,
    /// Transient integration accuracy limits.
    pub accuracy: TransientAccuracy,
}

impl Default for ControlOptions {
    fn default() -> Self {
        Self {
            newton: NewtonOptions::default(),
            accuracy: TransientAccuracy::LINEAR,
        }
    }
}

/// Failure while parsing or executing a `.control` script.
#[derive(Debug)]
pub enum ControlError {
    /// Syntax or deck parse error (including unsupported `.control` verbs).
    Parse(ParseError),
    /// Solver failure during `op`, `dc`, `ac`, or `tran`.
    Nonlinear(NonlinearError),
    /// Transient measurement failure during `meas`.
    Measure(MeasureError),
    /// Script runtime error (e.g. `alter` of unknown device, `print` before analysis, invalid expression).
    Runtime(String),
}

impl fmt::Display for ControlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parse(e) => write!(f, "{e}"),
            Self::Nonlinear(e) => write!(f, "{e}"),
            Self::Measure(e) => write!(f, "{e}"),
            Self::Runtime(msg) => f.write_str(msg),
        }
    }
}

impl Error for ControlError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Parse(e) => Some(e),
            Self::Nonlinear(e) => Some(e),
            Self::Measure(e) => Some(e),
            Self::Runtime(_) => None,
        }
    }
}

impl From<ParseError> for ControlError {
    fn from(e: ParseError) -> Self {
        Self::Parse(e)
    }
}

impl From<NonlinearError> for ControlError {
    fn from(e: NonlinearError) -> Self {
        Self::Nonlinear(e)
    }
}

impl From<MeasureError> for ControlError {
    fn from(e: MeasureError) -> Self {
        Self::Measure(e)
    }
}

/// One sweep sample produced by a `dc` command inside a `.control` script.
#[derive(Clone, Debug)]
pub struct DcControlPoint {
    /// Swept source value at this point.
    pub excitation: SourceValue,
    /// Converged operating point at this sweep value.
    pub point: OwnedNonlinearPoint,
}

/// Typed data payload produced by a `print` expression.
#[derive(Clone, Debug, PartialEq)]
pub enum PrintedData {
    /// Scalar real value from an `op` analysis.
    Scalar(f64),
    /// `(axis, value)` pairs from a `dc` sweep or `tran` analysis.
    RealVector(Vec<(f64, f64)>),
    /// `(frequency_hz, complex_value)` pairs from an `ac` sweep.
    ComplexVector(Vec<(f64, Complex64)>),
}

/// Structured output of one expression evaluated by a `print` command.
#[derive(Clone, Debug, PartialEq)]
pub struct ControlPrint {
    /// Original expression string (e.g., `"v(out)"`).
    pub expression: String,
    /// Evaluated numeric values.
    pub data: PrintedData,
}

/// Collected outputs and analysis snapshots produced by executing a `.control` script.
#[derive(Debug, Default)]
pub struct ControlReport {
    /// Text lines emitted by `print`, `echo`, and `meas` in execution order.
    pub output: Vec<String>,
    /// Structured numeric data emitted by every `print` item in execution order.
    pub prints: Vec<ControlPrint>,
    /// DC operating points executed by `op`, in order.
    pub op_results: Vec<OwnedNonlinearPoint>,
    /// DC sweeps executed by `dc`, each paired with its swept source name.
    pub dc_results: Vec<(String, Vec<DcControlPoint>)>,
    /// AC sweeps executed by `ac`, in order.
    pub ac_results: Vec<Vec<OwnedAcPoint>>,
    /// S-parameter sweeps executed by `sp`, in order.
    pub sp_results: Vec<SParameterResult>,
    /// Transient analyses executed by `tran`, in order.
    pub tran_results: Vec<Transient>,
    /// Transient measurements evaluated by `meas`/`measure`, in order.
    pub measures: Vec<MeasuredValue>,
}

impl ControlReport {
    /// Join all emitted output lines with `'\n'`.
    #[must_use]
    pub fn text(&self) -> String {
        self.output.join("\n")
    }

    /// Most recent `op` result, if any `op` command ran.
    #[must_use]
    pub fn last_op(&self) -> Option<&OwnedNonlinearPoint> {
        self.op_results.last()
    }
}

/// A parsed SPICE deck paired with its validated `.control` / `.endc` script.
#[derive(Clone, Debug)]
pub struct ControlScript {
    /// Circuit deck text with `.control` ... `.endc` blocks removed.
    circuit_source: String,
    /// Optional source file path for `.include` resolution.
    base_path: Option<PathBuf>,
    /// Validated control commands in execution order.
    commands: Vec<ControlCommand>,
}

impl ControlScript {
    /// Parse a SPICE deck and validate every command inside its `.control` / `.endc` block(s).
    ///
    /// Unsupported control verbs fail immediately at parse time with their verb name.
    pub fn parse(text: &str) -> Result<Self, ParseError> {
        Self::parse_with_path(text, None)
    }

    /// Parse a SPICE deck from a file path (so `.include` resolves relative to the file).
    pub fn parse_file(path: impl AsRef<Path>) -> Result<Self, FileError> {
        let path = path.as_ref();
        let text = fs::read_to_string(path).map_err(|err| FileError {
            path: path.to_path_buf(),
            error: ParseError::new(1, err.to_string()),
        })?;
        Self::parse_with_path(&text, Some(path.to_path_buf())).map_err(|error| FileError {
            path: path.to_path_buf(),
            error,
        })
    }

    fn parse_with_path(text: &str, base_path: Option<PathBuf>) -> Result<Self, ParseError> {
        // Preserve a title line if present so circuit_source retains the exact deck title.
        let has_title = super::nonlinear::deck_has_title(text);
        let cards = Cards::read(text, has_title)?;
        let mut circuit_lines: Vec<String> = Vec::new();
        if has_title && let Some(first) = text.lines().next() {
            circuit_lines.push(first.to_owned());
        }
        let mut commands: Vec<ControlCommand> = Vec::new();
        let mut open: Option<usize> = None;
        let mut ended = false;
        for (line, card) in cards.iter() {
            let err = |msg: String| ParseError::new(line, msg);
            if ended {
                return Err(ParseError::new(line, "unexpected content after .end"));
            }
            let mut words = card.split_whitespace();
            let head = words.next().unwrap_or("");
            let is = |name: &str| head.eq_ignore_ascii_case(name);
            let alone = words.clone().next().is_none();
            if open.is_some() {
                open = Some(line);
                if is(".endc") {
                    if !alone {
                        return Err(ParseError::new(line, "unexpected fields after .endc"));
                    }
                    open = None;
                    continue;
                }
                let cmd = parse_control_line(card).map_err(err)?;
                commands.push(cmd);
                continue;
            }
            if is(".control") {
                if !alone {
                    return Err(ParseError::new(line, "unexpected fields after .control"));
                }
                open = Some(line);
                continue;
            }
            if is(".end") {
                if !alone {
                    return Err(ParseError::new(line, "unexpected fields after .end"));
                }
                ended = true;
                continue;
            }
            circuit_lines.push(card.to_owned());
        }
        if let Some(line) = open {
            return Err(ParseError::new(
                line,
                "unterminated .control block (missing .endc)",
            ));
        }
        let circuit_source = circuit_lines.join("\n");
        // Validate that the base circuit parses cleanly upfront.
        NonlinearDeck::read_with_overrides(
            &circuit_source,
            base_path.as_deref(),
            Overrides::default(),
        )?;
        Ok(Self {
            circuit_source,
            base_path,
            commands,
        })
    }

    /// Parsed `.control` commands in execution order.
    #[must_use]
    pub fn commands(&self) -> &[ControlCommand] {
        &self.commands
    }

    /// Execute the script sequentially with the given solver options.
    pub fn run(&self, options: ControlOptions) -> Result<ControlReport, ControlError> {
        let mut report = ControlReport::default();
        let mut state = RunState {
            circuit_source: &self.circuit_source,
            base_path: self.base_path.as_deref(),
            param_overrides: Vec::new(),
            device_overrides: Vec::new(),
            option_commands: Vec::new(),
            celsius_override: None,
            caller_newton: options.newton,
            accuracy: options.accuracy,
            active: None,
            cached_deck: None,
            ac_currents: Vec::new(),
        };

        for cmd in &self.commands {
            match cmd {
                ControlCommand::Op => {
                    let (deck, opts) = state.deck_and_opts()?;
                    let pt = deck.operating_point(opts)?;
                    let idx = report.op_results.len();
                    report.op_results.push(pt);
                    state.active = Some(ActivePlot::Op(idx));
                }
                ControlCommand::Dc {
                    source,
                    start,
                    stop,
                    step,
                } => {
                    let (deck, opts) = state.deck_and_opts()?;
                    let start_v = eval_alter_value(start, deck)?;
                    let stop_v = eval_alter_value(stop, deck)?;
                    let step_v = eval_alter_value(step, deck)?;
                    let dc_card =
                        format!(".dc {source} {start_v:.17e} {stop_v:.17e} {step_v:.17e}");
                    let (swept_name, pts) = deck.run_dc_card(&dc_card, opts)?;
                    let idx = report.dc_results.len();
                    report.dc_results.push((swept_name, pts));
                    state.active = Some(ActivePlot::Dc(idx));
                }
                ControlCommand::Ac(spec) => {
                    let (deck, opts) = state.deck_and_opts()?;
                    let (pts, currents) = deck.ac_sweep_spec(*spec, opts)?;
                    let idx = report.ac_results.len();
                    report.ac_results.push(pts);
                    state.ac_currents.push(currents);
                    state.active = Some(ActivePlot::Ac(idx));
                }
                ControlCommand::Sp(spec) => {
                    let (deck, opts) = state.deck_and_opts()?;
                    let res = deck.sp_sweep_at(&spec.frequencies(), opts)?;
                    let idx = report.sp_results.len();
                    report.sp_results.push(res);
                    state.active = Some(ActivePlot::Sp(idx));
                }
                ControlCommand::Tran(spec) => {
                    let accuracy = state.accuracy;
                    let (deck, opts) = state.deck_and_opts()?;
                    let tran = deck.transient_spec(*spec, opts, accuracy)?;
                    let idx = report.tran_results.len();
                    report.tran_results.push(tran);
                    state.active = Some(ActivePlot::Tran(idx));
                }
                ControlCommand::Print { expressions } => {
                    let active = state.active.ok_or_else(|| {
                        ControlError::Runtime(
                            "print requires a prior analysis (op, dc, ac, sp, or tran)".into(),
                        )
                    })?;
                    eval_print(active, expressions, &state.ac_currents, &mut report)?;
                }
                ControlCommand::Echo { text } => {
                    let deck = state.ensure_deck()?;
                    let expanded = format_echo(text, deck);
                    report.output.push(expanded);
                }
                ControlCommand::Alter {
                    device,
                    param,
                    value,
                } => {
                    let deck = state.ensure_deck()?;
                    let val = eval_alter_value(value, deck)?;
                    let dev_key = device.to_ascii_lowercase();
                    let param_key = param.as_ref().map(|p| p.to_ascii_lowercase());
                    let slot = canonical_override_slot(device, param_key.as_deref());
                    if let Some(existing) = state
                        .device_overrides
                        .iter_mut()
                        .find(|o| o.device_lower == dev_key && o.slot == slot)
                    {
                        existing.param = param.clone();
                        existing.param_lower = param_key;
                        existing.value = val;
                    } else {
                        state.device_overrides.push(DeviceOverride {
                            device: device.clone(),
                            device_lower: dev_key,
                            slot,
                            param: param.clone(),
                            param_lower: param_key,
                            value: val,
                        });
                    }
                    state.cached_deck = None;
                    // Validate immediately so typos fail on the `alter` step itself.
                    let _ = state.ensure_deck()?;
                }
                ControlCommand::AlterParam { name, value } => {
                    let deck = state.ensure_deck()?;
                    let val = eval_alter_value(value, deck)?;
                    let key = name.to_ascii_lowercase();
                    if let Some(existing) =
                        state.param_overrides.iter_mut().find(|(k, _)| *k == key)
                    {
                        existing.1 = val;
                    } else {
                        state.param_overrides.push((key, val));
                    }
                    state.cached_deck = None;
                    // Re-elaborate immediately so unknown parameter names fail closed here.
                    let _ = state.ensure_deck()?;
                }
                ControlCommand::Meas { raw } => {
                    let tran = report.tran_results.last().ok_or_else(|| {
                        ControlError::Runtime("meas requires a prior tran analysis".into())
                    })?;
                    let deck = state.ensure_deck()?;
                    let meas = parse_meas_tran(raw, |tok, dim| {
                        let unit = measure_unit(dim);
                        eval_meas_token(tok, unit, deck)
                    })
                    .map_err(ControlError::Runtime)?;
                    let value = tran.measure(&meas)?;
                    let measured = MeasuredValue {
                        name: meas.name,
                        value,
                    };
                    let line = format_measured(&measured);
                    report.output.push(line);
                    report.measures.push(measured);
                }
                ControlCommand::Option { raw } => {
                    let (deck, effective) = state.deck_and_opts()?;
                    let (_, new_celsius) = deck
                        .parse_option_updates(raw, effective)
                        .map_err(ControlError::Runtime)?;
                    state.option_commands.push(raw.clone());
                    if let Some(c) = new_celsius {
                        state.celsius_override = Some(c);
                        state.cached_deck = None;
                    }
                }
                ControlCommand::Quit => break,
            }
        }
        Ok(report)
    }
}

/// Parse and execute a SPICE deck's `.control` / `.endc` script using default options.
pub fn run_control(text: &str) -> Result<ControlReport, ControlError> {
    ControlScript::parse(text)?.run(ControlOptions::default())
}

/// Parse and execute a SPICE deck's `.control` / `.endc` script with custom [`ControlOptions`].
pub fn run_control_with(
    text: &str,
    options: ControlOptions,
) -> Result<ControlReport, ControlError> {
    ControlScript::parse(text)?.run(options)
}

#[derive(Clone, Copy)]
enum ActivePlot {
    Op(usize),
    Dc(usize),
    Ac(usize),
    Sp(usize),
    Tran(usize),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum OverrideSlot {
    Primary,
    Ac,
}

fn canonical_override_slot(device: &str, param_lower: Option<&str>) -> OverrideSlot {
    let kind = device
        .as_bytes()
        .first()
        .copied()
        .unwrap_or(0)
        .to_ascii_uppercase();
    if matches!(kind, b'V' | b'I') && matches!(param_lower, Some("ac" | "acmag")) {
        OverrideSlot::Ac
    } else {
        OverrideSlot::Primary
    }
}

struct DeviceOverride {
    device: String,
    device_lower: String,
    slot: OverrideSlot,
    param: Option<String>,
    param_lower: Option<String>,
    value: f64,
}

type AcPointCurrents = Vec<(Box<str>, Complex64)>;
type AcSweepCurrents = Vec<AcPointCurrents>;

struct RunState<'a> {
    circuit_source: &'a str,
    base_path: Option<&'a Path>,
    param_overrides: Vec<(String, f64)>,
    device_overrides: Vec<DeviceOverride>,
    option_commands: Vec<String>,
    celsius_override: Option<f64>,
    caller_newton: NewtonOptions,
    accuracy: TransientAccuracy,
    active: Option<ActivePlot>,
    cached_deck: Option<NonlinearDeck>,
    ac_currents: Vec<AcSweepCurrents>,
}

impl RunState<'_> {
    fn deck_and_opts(&mut self) -> Result<(&NonlinearDeck, NewtonOptions), ControlError> {
        let caller = self.caller_newton;
        let _ = self.ensure_deck()?;
        let deck = self.cached_deck.as_ref().expect("cached_deck populated");
        let mut opts = deck.options();
        let def = NewtonOptions::default();
        if caller.current_absolute != def.current_absolute {
            opts.current_absolute = caller.current_absolute;
        }
        if caller.voltage_absolute != def.voltage_absolute {
            opts.voltage_absolute = caller.voltage_absolute;
        }
        if caller.relative != def.relative {
            opts.relative = caller.relative;
        }
        if caller.leakage != def.leakage {
            opts.leakage = caller.leakage;
        }
        if caller.max_iterations != def.max_iterations {
            opts.max_iterations = caller.max_iterations;
        }
        for raw in &self.option_commands {
            let (updated, _) = deck
                .parse_option_updates(raw, opts)
                .map_err(ControlError::Runtime)?;
            opts = updated;
        }
        Ok((deck, opts))
    }

    fn ensure_deck(&mut self) -> Result<&NonlinearDeck, ControlError> {
        if self.cached_deck.is_none() {
            let overrides = Overrides {
                parameters: &self.param_overrides,
                celsius: self.celsius_override,
            };
            let mut deck =
                NonlinearDeck::read_with_overrides(self.circuit_source, self.base_path, overrides)?;
            for ov in &self.device_overrides {
                apply_device_override(&mut deck, ov)?;
            }
            self.cached_deck = Some(deck);
        }
        Ok(self.cached_deck.as_ref().expect("cached_deck populated"))
    }
}

fn eval_alter_value(raw: &str, deck: &NonlinearDeck) -> Result<f64, ControlError> {
    let stripped = super::value::strip_outer_braces(raw).unwrap_or(raw).trim();
    if let Some(v) = magnitude(stripped) {
        return Ok(v);
    }
    if let Some(v) = deck.parameter(stripped) {
        return Ok(v);
    }
    // Try evaluating as a simple arithmetic expression over current parameters.
    let mut env = Vec::new();
    let expr = super::value::DimExpr::compile(raw, |name| {
        let val = deck
            .parameter(name)
            .ok_or_else(|| format!("unknown parameter '{name}'"))?;
        let slot = env.len();
        env.push(super::value::DimValue {
            value: val,
            dim: super::value::Dim::DIMENSIONLESS,
        });
        Ok((slot, super::value::Dim::DIMENSIONLESS))
    })
    .map_err(|e| ControlError::Runtime(format!("invalid alter value '{raw}': {e}")))?;
    let val = expr
        .eval(&env)
        .map_err(|e| ControlError::Runtime(format!("invalid alter value '{raw}': {e}")))?;
    if !val.value.is_finite() {
        return Err(ControlError::Runtime(format!(
            "alter value '{raw}' must be finite"
        )));
    }
    Ok(val.value)
}

fn eval_meas_token(tok: &str, unit: Unit, deck: &NonlinearDeck) -> Result<f64, String> {
    if super::value::strip_outer_braces(tok).is_some() {
        let mut env = Vec::new();
        let expr = super::value::DimExpr::compile(tok, |name| {
            let val = deck
                .parameter(name)
                .ok_or_else(|| format!("unknown parameter '{name}'"))?;
            let slot = env.len();
            env.push(super::value::DimValue {
                value: val,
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
    } else {
        unit.number(tok)
    }
}

fn apply_device_override(
    deck: &mut NonlinearDeck,
    ov: &DeviceOverride,
) -> Result<(), ControlError> {
    let val = ov.value;
    if !val.is_finite() {
        return Err(ControlError::Runtime(format!(
            "alter {}: value must be finite",
            ov.device
        )));
    }
    let mut matched = false;
    let mut ac_update: Option<(String, AcExcitation)> = None;
    let mut out_lines: Vec<String> = Vec::new();
    for line in deck.linear_deck_mut().lines() {
        let mut words = line.split_whitespace();
        let Some(head) = words.next() else {
            out_lines.push(line.to_owned());
            continue;
        };
        if !head.eq_ignore_ascii_case(&ov.device) {
            out_lines.push(line.to_owned());
            continue;
        }
        matched = true;
        let kind = head.as_bytes()[0].to_ascii_uppercase();
        let mut tokens = Vec::new();
        super::split_brace_fields_into(line, &mut tokens)
            .map_err(|e| ControlError::Runtime(format!("alter {}: {e}", ov.device)))?;
        let param = ov.param_lower.as_deref();
        match kind {
            b'R' => {
                if !matches!(param, None | Some("r" | "res" | "resistance" | "value")) {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
                if val <= 0.0 {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: resistance must be positive",
                        ov.device
                    )));
                }
                out_lines.push(format!(
                    "{} {} {} {val:.17e}",
                    tokens[0], tokens[1], tokens[2]
                ));
            }
            b'C' => {
                if !matches!(param, None | Some("c" | "cap" | "capacitance" | "value")) {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
                if val < 0.0 {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: capacitance must be non-negative",
                        ov.device
                    )));
                }
                out_lines.push(format!(
                    "{} {} {} {val:.17e}",
                    tokens[0], tokens[1], tokens[2]
                ));
            }
            b'L' => {
                if !matches!(param, None | Some("l" | "ind" | "inductance" | "value")) {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
                if val < 0.0 {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: inductance must be non-negative",
                        ov.device
                    )));
                }
                out_lines.push(format!(
                    "{} {} {} {val:.17e}",
                    tokens[0], tokens[1], tokens[2]
                ));
            }
            b'E' | b'G' => {
                if !matches!(param, None | Some("gain" | "value")) {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
                out_lines.push(format!(
                    "{} {} {} {} {} {val:.17e}",
                    tokens[0], tokens[1], tokens[2], tokens[3], tokens[4]
                ));
            }
            b'F' | b'H' => {
                if !matches!(param, None | Some("gain" | "value")) {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
                out_lines.push(format!(
                    "{} {} {} {} {val:.17e}",
                    tokens[0], tokens[1], tokens[2], tokens[3]
                ));
            }
            b'V' | b'I' => {
                if matches!(param, Some("ac" | "acmag")) {
                    if val < 0.0 {
                        return Err(ControlError::Runtime(format!(
                            "alter {}: AC magnitude must be non-negative",
                            ov.device
                        )));
                    }
                    let exc = if kind == b'V' {
                        AcExcitation::Voltage(crate::ElectricPotential::from_base(Complex64::new(
                            val, 0.0,
                        )))
                    } else {
                        AcExcitation::Current(crate::ElectricCurrent::from_base(Complex64::new(
                            val, 0.0,
                        )))
                    };
                    ac_update = Some((head.to_owned(), exc));
                    out_lines.push(line.to_owned());
                } else if matches!(param, None | Some("dc" | "value")) {
                    let unit = if kind == b'V' {
                        Unit::Volt
                    } else {
                        Unit::Ampere
                    };
                    let tail = replace_dc_level(&tokens[3..], unit, val)
                        .map_err(|e| ControlError::Runtime(format!("alter {}: {e}", ov.device)))?;
                    out_lines.push(format!(
                        "{} {} {} {}",
                        tokens[0],
                        tokens[1],
                        tokens[2],
                        tail.join(" ")
                    ));
                } else {
                    return Err(ControlError::Runtime(format!(
                        "alter {}: unsupported parameter '{}'",
                        ov.device,
                        ov.param.as_deref().unwrap_or("")
                    )));
                }
            }
            _ => {
                return Err(ControlError::Runtime(format!(
                    "alter: element '{}' cannot be altered",
                    ov.device
                )));
            }
        }
    }
    if !matched {
        return Err(ControlError::Runtime(format!(
            "alter: unknown device '{}'",
            ov.device
        )));
    }
    let mut rebuilt = out_lines.join("\n");
    rebuilt.push('\n');
    *deck.linear_deck_mut() = rebuilt;
    if let Some((name, exc)) = ac_update {
        let sources = deck.ac_sources_mut();
        if let Some(slot) = sources
            .iter_mut()
            .find(|(existing, _)| existing.eq_ignore_ascii_case(&name))
        {
            slot.1 = exc;
        } else {
            sources.push((name.into_boxed_str(), exc));
        }
    }
    Ok(())
}

fn format_echo(text: &str, deck: &NonlinearDeck) -> String {
    let trimmed = text.trim();
    if trimmed.len() >= 2
        && ((trimmed.starts_with('"')
            && trimmed.ends_with('"')
            && !trimmed[1..trimmed.len() - 1].contains('"'))
            || (trimmed.starts_with('\'')
                && trimmed.ends_with('\'')
                && !trimmed[1..trimmed.len() - 1].contains('\'')))
    {
        return trimmed[1..trimmed.len() - 1].to_owned();
    }
    // Expand simple `$param` references when matching a top-level `.param`.
    let mut out = Vec::new();
    for tok in trimmed.split_whitespace() {
        if let Some(name) = tok.strip_prefix('$')
            && !name.is_empty()
            && let Some(val) = deck.parameter(name)
        {
            out.push(format_sci(val));
        } else {
            out.push(tok.to_owned());
        }
    }
    out.join(" ")
}

fn format_sci(v: f64) -> String {
    let v = if v == 0.0 { 0.0 } else { v };
    let raw = format!("{v:.6e}");
    let Some((mantissa, exp)) = raw.split_once('e') else {
        return raw;
    };
    let (sign, digits) = if let Some(rest) = exp.strip_prefix('-') {
        ('-', rest)
    } else if let Some(rest) = exp.strip_prefix('+') {
        ('+', rest)
    } else {
        ('+', exp)
    };
    let exp_num: i32 = digits.parse().unwrap_or(0);
    format!("{mantissa}e{sign}{exp_num:02}")
}

fn format_measured(m: &MeasuredValue) -> String {
    match m.value {
        crate::MeasureValue::Time(v) => format!("{} = {}", m.name, format_sci(v.into_base())),
        crate::MeasureValue::Voltage(v) => format!("{} = {}", m.name, format_sci(v.into_base())),
        crate::MeasureValue::Current(v) => format!("{} = {}", m.name, format_sci(v.into_base())),
    }
}

fn eval_print(
    active: ActivePlot,
    expressions: &[String],
    ac_currents: &[AcSweepCurrents],
    report: &mut ControlReport,
) -> Result<(), ControlError> {
    match active {
        ActivePlot::Op(idx) => {
            let pt = &report.op_results[idx];
            if expressions.len() == 1 && expressions[0].eq_ignore_ascii_case("all") {
                for (name, v) in &pt.volts {
                    if name.as_ref() == "0" || name.eq_ignore_ascii_case("gnd") {
                        continue;
                    }
                    let val = v.into_base();
                    let expr = format!("v({name})");
                    report.output.push(format!("{expr} = {}", format_sci(val)));
                    report.prints.push(ControlPrint {
                        expression: expr,
                        data: PrintedData::Scalar(val),
                    });
                }
                for (name, i) in &pt.amperes {
                    let val = i.into_base();
                    let expr = format!("i({name})");
                    report.output.push(format!("{expr} = {}", format_sci(val)));
                    report.prints.push(ControlPrint {
                        expression: expr,
                        data: PrintedData::Scalar(val),
                    });
                }
                return Ok(());
            }
            for expr in expressions {
                let z = eval_expr_on_point(expr, &OpLookup(pt))?;
                report.output.push(format!("{expr} = {}", format_sci(z.re)));
                report.prints.push(ControlPrint {
                    expression: expr.clone(),
                    data: PrintedData::Scalar(z.re),
                });
            }
        }
        ActivePlot::Dc(idx) => {
            let (_, pts) = &report.dc_results[idx];
            let expanded = expand_all_dc(expressions, pts);
            for expr in &expanded {
                let mut pairs = Vec::with_capacity(pts.len());
                for sample in pts {
                    let axis = match sample.excitation {
                        SourceValue::Voltage(v) => v.into_base(),
                        SourceValue::Current(i) => i.into_base(),
                    };
                    let z = eval_expr_on_point(expr, &OpLookup(&sample.point))?;
                    pairs.push((axis, z.re));
                }
                for &(axis, val) in &pairs {
                    report.output.push(format!(
                        "{} {expr} = {}",
                        format_sci(axis),
                        format_sci(val)
                    ));
                }
                report.prints.push(ControlPrint {
                    expression: expr.clone(),
                    data: PrintedData::RealVector(pairs),
                });
            }
        }
        ActivePlot::Ac(idx) => {
            let pts = &report.ac_results[idx];
            let cur_table = &ac_currents[idx];
            let expanded = expand_all_ac(expressions, pts);
            for expr in &expanded {
                let mut pairs = Vec::with_capacity(pts.len());
                for (pt_idx, sample) in pts.iter().enumerate() {
                    let f = sample.frequency.into_base();
                    let currents = cur_table.get(pt_idx).map(Vec::as_slice).unwrap_or(&[]);
                    let z = eval_expr_on_point(
                        expr,
                        &AcLookup {
                            point: sample,
                            currents,
                        },
                    )?;
                    pairs.push((f, z));
                }
                for &(f, z) in &pairs {
                    if z.im == 0.0 {
                        report.output.push(format!(
                            "{} {expr} = {}",
                            format_sci(f),
                            format_sci(z.re)
                        ));
                    } else {
                        report.output.push(format!(
                            "{} {expr} = {}, {}",
                            format_sci(f),
                            format_sci(z.re),
                            format_sci(z.im)
                        ));
                    }
                }
                report.prints.push(ControlPrint {
                    expression: expr.clone(),
                    data: PrintedData::ComplexVector(pairs),
                });
            }
        }
        ActivePlot::Sp(idx) => {
            let res = &report.sp_results[idx];
            let expanded = expand_all_sp(expressions, res);
            for expr in &expanded {
                let mut pairs = Vec::with_capacity(res.points.len());
                for (pt_idx, sample) in res.points.iter().enumerate() {
                    let f = sample.frequency.into_base();
                    let z = eval_expr_on_point(
                        expr,
                        &SpLookup {
                            result: res,
                            point_idx: pt_idx,
                        },
                    )?;
                    pairs.push((f, z));
                }
                for &(f, z) in &pairs {
                    if z.im == 0.0 {
                        report.output.push(format!(
                            "{} {expr} = {}",
                            format_sci(f),
                            format_sci(z.re)
                        ));
                    } else {
                        report.output.push(format!(
                            "{} {expr} = {}, {}",
                            format_sci(f),
                            format_sci(z.re),
                            format_sci(z.im)
                        ));
                    }
                }
                report.prints.push(ControlPrint {
                    expression: expr.clone(),
                    data: PrintedData::ComplexVector(pairs),
                });
            }
        }
        ActivePlot::Tran(idx) => {
            let tran = &report.tran_results[idx];
            let expanded = expand_all_tran(expressions, tran);
            for expr in &expanded {
                let mut pairs = Vec::with_capacity(tran.samples.len());
                for sample in &tran.samples {
                    let t = sample.time.into_base();
                    let z = eval_expr_on_point(expr, &TranLookup(sample))?;
                    pairs.push((t, z.re));
                }
                for &(t, val) in &pairs {
                    report
                        .output
                        .push(format!("{} {expr} = {}", format_sci(t), format_sci(val)));
                }
                report.prints.push(ControlPrint {
                    expression: expr.clone(),
                    data: PrintedData::RealVector(pairs),
                });
            }
        }
    }
    Ok(())
}

fn expand_all_dc(expressions: &[String], pts: &[DcControlPoint]) -> Vec<String> {
    if expressions.len() == 1
        && expressions[0].eq_ignore_ascii_case("all")
        && let Some(first) = pts.first()
    {
        let mut out: Vec<String> = first
            .point
            .volts
            .iter()
            .filter(|(n, _)| n.as_ref() != "0" && !n.eq_ignore_ascii_case("gnd"))
            .map(|(n, _)| format!("v({n})"))
            .collect();
        out.extend(first.point.amperes.iter().map(|(n, _)| format!("i({n})")));
        return out;
    }
    expressions.to_vec()
}

fn expand_all_ac(expressions: &[String], pts: &[OwnedAcPoint]) -> Vec<String> {
    if expressions.len() == 1
        && expressions[0].eq_ignore_ascii_case("all")
        && let Some(first) = pts.first()
    {
        return first
            .volts
            .iter()
            .filter(|(n, _)| n.as_ref() != "0" && !n.eq_ignore_ascii_case("gnd"))
            .map(|(n, _)| format!("v({n})"))
            .collect();
    }
    expressions.to_vec()
}

fn expand_all_sp(expressions: &[String], res: &SParameterResult) -> Vec<String> {
    if expressions.len() == 1 && expressions[0].eq_ignore_ascii_case("all") {
        let mut out = Vec::with_capacity(res.ports * res.ports);
        for r in 1..=res.ports {
            for c in 1..=res.ports {
                out.push(format!("s({r},{c})"));
            }
        }
        return out;
    }
    expressions.to_vec()
}

fn expand_all_tran(expressions: &[String], tran: &Transient) -> Vec<String> {
    if expressions.len() == 1
        && expressions[0].eq_ignore_ascii_case("all")
        && let Some(first) = tran.samples.first()
    {
        let mut out: Vec<String> = first
            .volts
            .iter()
            .filter(|(n, _)| n.as_ref() != "0" && !n.eq_ignore_ascii_case("gnd"))
            .map(|(n, _)| format!("v({n})"))
            .collect();
        out.extend(first.amperes.iter().map(|(n, _)| format!("i({n})")));
        return out;
    }
    expressions.to_vec()
}

trait SignalLookup {
    fn voltage(&self, node: &str) -> Result<Complex64, ControlError>;
    fn current(&self, branch: &str) -> Result<Complex64, ControlError>;
    fn sparam(&self, row: usize, col: usize) -> Result<Complex64, ControlError> {
        Err(ControlError::Runtime(format!(
            "print: s({row},{col}) is only available after an sp analysis"
        )))
    }
}

struct OpLookup<'a>(&'a OwnedNonlinearPoint);

impl SignalLookup for OpLookup<'_> {
    fn voltage(&self, node: &str) -> Result<Complex64, ControlError> {
        if node == "0" || node.eq_ignore_ascii_case("gnd") {
            return Ok(Complex64::new(0.0, 0.0));
        }
        self.0
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(node))
            .map(|(_, v)| Complex64::new(v.into_base(), 0.0))
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown node '{node}'")))
    }

    fn current(&self, branch: &str) -> Result<Complex64, ControlError> {
        self.0
            .amperes
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(branch))
            .map(|(_, i)| Complex64::new(i.into_base(), 0.0))
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown branch '{branch}'")))
    }
}

struct AcLookup<'a> {
    point: &'a OwnedAcPoint,
    currents: &'a [(Box<str>, Complex64)],
}

impl SignalLookup for AcLookup<'_> {
    fn voltage(&self, node: &str) -> Result<Complex64, ControlError> {
        if node == "0" || node.eq_ignore_ascii_case("gnd") {
            return Ok(Complex64::new(0.0, 0.0));
        }
        self.point
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(node))
            .map(|(_, v)| v.into_base())
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown node '{node}'")))
    }

    fn current(&self, branch: &str) -> Result<Complex64, ControlError> {
        self.currents
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(branch))
            .map(|(_, i)| *i)
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown branch '{branch}'")))
    }
}

struct SpLookup<'a> {
    result: &'a SParameterResult,
    point_idx: usize,
}

impl SignalLookup for SpLookup<'_> {
    fn voltage(&self, node: &str) -> Result<Complex64, ControlError> {
        Err(ControlError::Runtime(format!(
            "print: node voltage v({node}) is not available on an sp plot (use s(i,j))"
        )))
    }

    fn current(&self, branch: &str) -> Result<Complex64, ControlError> {
        Err(ControlError::Runtime(format!(
            "print: branch current i({branch}) is not available on an sp plot (use s(i,j))"
        )))
    }

    fn sparam(&self, row: usize, col: usize) -> Result<Complex64, ControlError> {
        if row == 0 || col == 0 || row > self.result.ports || col > self.result.ports {
            return Err(ControlError::Runtime(format!(
                "print: s({row},{col}) out of range for {}-port network",
                self.result.ports
            )));
        }
        self.result
            .s(self.point_idx, row - 1, col - 1)
            .ok_or_else(|| ControlError::Runtime(format!("print: missing s({row},{col})")))
    }
}

struct TranLookup<'a>(&'a crate::TranSample);

impl SignalLookup for TranLookup<'_> {
    fn voltage(&self, node: &str) -> Result<Complex64, ControlError> {
        if node == "0" || node.eq_ignore_ascii_case("gnd") {
            return Ok(Complex64::new(0.0, 0.0));
        }
        self.0
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(node))
            .map(|(_, v)| Complex64::new(v.into_base(), 0.0))
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown node '{node}'")))
    }

    fn current(&self, branch: &str) -> Result<Complex64, ControlError> {
        self.0
            .amperes
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(branch))
            .map(|(_, i)| Complex64::new(i.into_base(), 0.0))
            .ok_or_else(|| ControlError::Runtime(format!("print: unknown branch '{branch}'")))
    }
}

fn eval_expr_on_point(src: &str, lookup: &dyn SignalLookup) -> Result<Complex64, ControlError> {
    let mut parser = ExprParser {
        src,
        pos: 0,
        lookup,
    };
    let val = parser.parse_add()?;
    parser.skip_ws();
    if parser.pos < parser.src.len() {
        return Err(ControlError::Runtime(format!(
            "print: unexpected trailing token '{}' in '{src}'",
            &parser.src[parser.pos..]
        )));
    }
    Ok(val)
}

struct ExprParser<'a> {
    src: &'a str,
    pos: usize,
    lookup: &'a dyn SignalLookup,
}

impl<'a> ExprParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.src.len() && self.src.as_bytes()[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.src.as_bytes().get(self.pos).copied()
    }

    fn parse_add(&mut self) -> Result<Complex64, ControlError> {
        let mut lhs = self.parse_mul()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    lhs += self.parse_mul()?;
                }
                Some(b'-') => {
                    self.pos += 1;
                    lhs -= self.parse_mul()?;
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_mul(&mut self) -> Result<Complex64, ControlError> {
        let mut lhs = self.parse_unary()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'*') => {
                    self.pos += 1;
                    lhs *= self.parse_unary()?;
                }
                Some(b'/') => {
                    self.pos += 1;
                    let rhs = self.parse_unary()?;
                    if rhs.norm_sqr() == 0.0 {
                        return Err(ControlError::Runtime("print: division by zero".into()));
                    }
                    lhs /= rhs;
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> Result<Complex64, ControlError> {
        self.skip_ws();
        match self.peek() {
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some(b'-') => {
                self.pos += 1;
                let v = self.parse_unary()?;
                Ok(Complex64::new(
                    if v.re == 0.0 { 0.0 } else { -v.re },
                    if v.im == 0.0 { 0.0 } else { -v.im },
                ))
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<Complex64, ControlError> {
        let base = self.parse_primary()?;
        self.skip_ws();
        if self.peek() == Some(b'^') {
            self.pos += 1;
            let exp = self.parse_unary()?;
            if base.im == 0.0 && exp.im == 0.0 {
                return Ok(Complex64::new(base.re.powf(exp.re), 0.0));
            }
            if base.norm_sqr() == 0.0 {
                return Ok(Complex64::new(0.0, 0.0));
            }
            return Ok((exp * base.ln()).exp());
        }
        Ok(base)
    }

    fn parse_primary(&mut self) -> Result<Complex64, ControlError> {
        self.skip_ws();
        if self.peek() == Some(b'(') {
            self.pos += 1;
            let val = self.parse_add()?;
            self.skip_ws();
            if self.peek() != Some(b')') {
                return Err(ControlError::Runtime("print: expected ')'".into()));
            }
            self.pos += 1;
            return Ok(val);
        }
        let start = self.pos;
        if let Some(b) = self.peek()
            && b.is_ascii_alphabetic()
        {
            while let Some(c) = self.peek() {
                if c.is_ascii_alphanumeric() || c == b'_' {
                    self.pos += 1;
                } else {
                    break;
                }
            }
            let ident = &self.src[start..self.pos];
            self.skip_ws();
            if self.peek() == Some(b'(') {
                return self.parse_call(ident);
            }
            return Err(ControlError::Runtime(format!(
                "print: unknown identifier '{ident}'"
            )));
        }
        // Numeric literal with optional SPICE suffix (e.g. 1k, 2.5e-3).
        while let Some(c) = self.peek() {
            let exp_sign = (c == b'+' || c == b'-')
                && self.pos > start
                && matches!(self.src.as_bytes()[self.pos - 1], b'e' | b'E');
            if c.is_ascii_alphanumeric() || c == b'.' || exp_sign {
                self.pos += 1;
            } else {
                break;
            }
        }
        let tok = &self.src[start..self.pos];
        if tok.is_empty() {
            return Err(ControlError::Runtime(format!(
                "print: expected expression in '{}'",
                self.src
            )));
        }
        let num = magnitude(tok)
            .ok_or_else(|| ControlError::Runtime(format!("print: invalid number '{tok}'")))?;
        Ok(Complex64::new(num, 0.0))
    }

    fn read_raw_paren_args(&mut self) -> Result<Vec<&'a str>, ControlError> {
        debug_assert_eq!(self.peek(), Some(b'('));
        self.pos += 1;
        let start = self.pos;
        let mut depth = 1usize;
        while self.pos < self.src.len() {
            match self.src.as_bytes()[self.pos] {
                b'(' => depth += 1,
                b')' => {
                    depth -= 1;
                    if depth == 0 {
                        let inner = &self.src[start..self.pos];
                        self.pos += 1;
                        let args: Vec<&str> = inner
                            .split(',')
                            .map(str::trim)
                            .filter(|s| !s.is_empty())
                            .collect();
                        return Ok(args);
                    }
                }
                _ => {}
            }
            self.pos += 1;
        }
        Err(ControlError::Runtime("print: unterminated '('".into()))
    }

    fn parse_call(&mut self, name: &str) -> Result<Complex64, ControlError> {
        let lower = name.to_ascii_lowercase();
        match lower.as_str() {
            "v" | "vm" | "vp" | "vr" | "vi" | "vdb" => {
                let args = self.read_raw_paren_args()?;
                let diff = match args.as_slice() {
                    [a] => self.lookup.voltage(a)?,
                    [a, b] => self.lookup.voltage(a)? - self.lookup.voltage(b)?,
                    _ => {
                        return Err(ControlError::Runtime(format!(
                            "print: {name}() expects 1 or 2 node names"
                        )));
                    }
                };
                Ok(match lower.as_str() {
                    "v" => diff,
                    "vm" => Complex64::new(diff.norm(), 0.0),
                    "vp" => Complex64::new(diff.arg(), 0.0),
                    "vr" => Complex64::new(diff.re, 0.0),
                    "vi" => Complex64::new(diff.im, 0.0),
                    "vdb" => Complex64::new(20.0 * diff.norm().log10(), 0.0),
                    _ => unreachable!(),
                })
            }
            "i" | "im" | "ip" | "ir" | "ii" | "idb" => {
                let args = self.read_raw_paren_args()?;
                let [branch] = args[..] else {
                    return Err(ControlError::Runtime(format!(
                        "print: {name}() expects 1 source/branch name"
                    )));
                };
                let val = self.lookup.current(branch)?;
                Ok(match lower.as_str() {
                    "i" => val,
                    "im" => Complex64::new(val.norm(), 0.0),
                    "ip" => Complex64::new(val.arg(), 0.0),
                    "ir" => Complex64::new(val.re, 0.0),
                    "ii" => Complex64::new(val.im, 0.0),
                    "idb" => Complex64::new(20.0 * val.norm().log10(), 0.0),
                    _ => unreachable!(),
                })
            }
            "s" | "sm" | "sp" | "sr" | "si" | "sdb" => {
                let args = self.read_raw_paren_args()?;
                let [r_tok, c_tok] = args[..] else {
                    return Err(ControlError::Runtime(format!(
                        "print: {name}() expects 2 1-based port indices, e.g. {name}(1,1)"
                    )));
                };
                let row = r_tok.parse::<usize>().map_err(|_| {
                    ControlError::Runtime(format!("print: invalid port index '{r_tok}'"))
                })?;
                let col = c_tok.parse::<usize>().map_err(|_| {
                    ControlError::Runtime(format!("print: invalid port index '{c_tok}'"))
                })?;
                let val = self.lookup.sparam(row, col)?;
                Ok(match lower.as_str() {
                    "s" => val,
                    "sm" => Complex64::new(val.norm(), 0.0),
                    "sp" => Complex64::new(val.arg(), 0.0),
                    "sr" => Complex64::new(val.re, 0.0),
                    "si" => Complex64::new(val.im, 0.0),
                    "sdb" => Complex64::new(20.0 * val.norm().log10(), 0.0),
                    _ => unreachable!(),
                })
            }
            "mag" | "abs" | "ph" | "phase" | "re" | "real" | "imag" | "db" | "sqrt" | "ln"
            | "log" | "log10" | "exp" | "sin" | "cos" => {
                self.pos += 1; // '('
                let arg = self.parse_add()?;
                self.skip_ws();
                if self.peek() != Some(b')') {
                    return Err(ControlError::Runtime(format!(
                        "print: expected ')' after {name}(...)"
                    )));
                }
                self.pos += 1;
                Ok(match lower.as_str() {
                    "mag" | "abs" => Complex64::new(arg.norm(), 0.0),
                    "ph" | "phase" => Complex64::new(arg.arg(), 0.0),
                    "re" | "real" => Complex64::new(arg.re, 0.0),
                    "imag" => Complex64::new(arg.im, 0.0),
                    "db" => Complex64::new(20.0 * arg.norm().log10(), 0.0),
                    "sqrt" => arg.sqrt(),
                    "ln" | "log" => arg.ln(),
                    "log10" => {
                        if arg.im == 0.0 && arg.re > 0.0 {
                            Complex64::new(arg.re.log10(), 0.0)
                        } else {
                            arg.ln() / std::f64::consts::LN_10
                        }
                    }
                    "exp" => arg.exp(),
                    "sin" => arg.sin(),
                    "cos" => arg.cos(),
                    _ => unreachable!(),
                })
            }
            _ => Err(ControlError::Runtime(format!(
                "print: unsupported function '{name}'"
            ))),
        }
    }
}
