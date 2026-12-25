//! SPICE nonlinear deck parser supporting `.model`, `D`, `Q`, `M`, `.param`, `{expr}`,
//! `.temp`, `.ac`, `.options`, and ngspice-compatible `.control` blocks.
use super::{
    Cards, FileError, ParseError,
    behavioral::{BehavioralExpr, BehavioralSource},
    expr::Params,
    flat,
    number::magnitude,
    title,
};
use crate::analysis::ac_spec::AcSpec;
use crate::analysis::mna::nonlinear::{
    AcExcitation, HarmonicBalancePoint, HarmonicBalanceSpec, NewtonOptions, NoiseSpec,
    NoiseSummary, NonlinearCircuit, NonlinearError, NonlinearPoint, PoleZeroResult, PoleZeroSpec,
    SmallSignal, SmallSignalPoint, TransientAccuracy, TwoToneHbPoint, TwoToneHbSpec,
};
use crate::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, Mosfet,
    MosfetSpec, PerVolt, Polarity, SaturationLaw, ThermodynamicTemperature,
};
use crate::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Time, TranSpec, Transient,
};
use electra_ac::Complex64;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

const ROOM_K: f64 = 300.15;
const CELSIUS_OFFSET: f64 = 273.15;
const MAX_SUBCKT_DEPTH: usize = 32;

#[derive(Clone, Debug)]
enum ModelKind {
    Diode,
    Npn,
    Pnp,
    Nmos,
    Pmos,
}

#[derive(Clone, Debug)]
struct RawModel {
    line: usize,
    kind: ModelKind,
    params: HashMap<String, f64>,
}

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
}

/// Parse a SPICE nonlinear deck from text.
pub fn parse_nonlinear(text: &str) -> Result<NonlinearDeck, ParseError> {
    NonlinearDeck::parse_with_base(text, None)
}

/// Parse a SPICE nonlinear deck from a file path, resolving `.include` relative to it.
pub fn parse_nonlinear_file(path: impl AsRef<Path>) -> Result<NonlinearDeck, FileError> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|err| FileError {
        path: path.to_path_buf(),
        error: ParseError::new(1, err.to_string()),
    })?;
    let base_dir = path.parent();
    NonlinearDeck::parse_with_base(&text, base_dir).map_err(|error| FileError {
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

/// Whether a deck contains cards handled only by [`parse_nonlinear`] (`.model`, `D`/`Q`/`M`/`B`,
/// `.options`, `.param`, `.temp`, or `.ac`).
pub fn looks_nonlinear(text: &str) -> bool {
    let skip_first = nonlinear_title(text).is_some();
    let mut in_control = false;
    let mut has_hierarchy = false;
    let mut has_nonlinear = false;
    let mut has_param = false;
    for (idx, raw) in text.lines().enumerate() {
        if skip_first && idx == 0 {
            continue;
        }
        let trimmed = super::code(raw);
        if trimmed.is_empty() || trimmed.starts_with('*') {
            continue;
        }
        let Some(head) = trimmed.split_whitespace().next() else {
            continue;
        };
        if head.eq_ignore_ascii_case(".control") {
            in_control = true;
            continue;
        }
        if head.eq_ignore_ascii_case(".endc") {
            in_control = false;
            continue;
        }
        if in_control {
            if head.eq_ignore_ascii_case("ac") {
                has_nonlinear = true;
            }
            continue;
        }
        if head.eq_ignore_ascii_case(".include") || head.eq_ignore_ascii_case(".subckt") {
            has_hierarchy = true;
            continue;
        }
        if head.eq_ignore_ascii_case(".param") {
            has_param = true;
            continue;
        }
        if head.eq_ignore_ascii_case(".model")
            || head.eq_ignore_ascii_case(".options")
            || head.eq_ignore_ascii_case(".option")
            || head.eq_ignore_ascii_case(".temp")
            || head.eq_ignore_ascii_case(".ac")
        {
            has_nonlinear = true;
            continue;
        }
        if !head.starts_with('.')
            && !head.starts_with('+')
            && let Some(b'D' | b'Q' | b'M' | b'B') =
                head.as_bytes().first().map(u8::to_ascii_uppercase)
        {
            has_nonlinear = true;
        }
    }
    has_nonlinear || (!has_hierarchy && has_param)
}

#[derive(Clone, Debug)]
struct SubcktDef {
    ports: Vec<String>,
    params: Vec<(String, String)>,
    body: Vec<(usize, String)>,
    subckts: HashMap<String, SubcktDef>,
}

fn strip_quotes(s: &str) -> &str {
    s.trim()
        .strip_prefix('"')
        .and_then(|v| v.strip_suffix('"'))
        .or_else(|| {
            s.trim()
                .strip_prefix('\'')
                .and_then(|v| v.strip_suffix('\''))
        })
        .unwrap_or(s.trim())
}

fn expand_includes(
    text: &str,
    base_dir: Option<&Path>,
    skip_title: bool,
    visited: &mut HashSet<PathBuf>,
    depth: usize,
) -> Result<String, ParseError> {
    if depth > MAX_SUBCKT_DEPTH {
        return Err(ParseError::new(1, ".include recursion depth exceeded"));
    }
    let mut out = String::with_capacity(text.len());
    for (idx, raw) in text.lines().enumerate() {
        let line_no = idx + 1;
        if skip_title && idx == 0 {
            continue;
        }
        let code = super::code(raw);
        if let Some(rest) = strip_directive(code, ".include") {
            let target = strip_quotes(rest);
            if target.is_empty() {
                return Err(ParseError::new(line_no, ".include expects a file path"));
            }
            let path = match base_dir {
                Some(dir) => dir.join(target),
                None => PathBuf::from(target),
            };
            let canon = fs::canonicalize(&path)
                .map_err(|e| ParseError::new(line_no, format!(".include '{target}': {e}")))?;
            if !visited.insert(canon.clone()) {
                return Err(ParseError::new(
                    line_no,
                    format!("cyclic .include '{target}'"),
                ));
            }
            let included = fs::read_to_string(&canon)
                .map_err(|e| ParseError::new(line_no, format!(".include '{target}': {e}")))?;
            let nested = expand_includes(&included, canon.parent(), false, visited, depth + 1)?;
            visited.remove(&canon);
            out.push_str(&nested);
            out.push('\n');
            continue;
        }
        out.push_str(raw);
        out.push('\n');
    }
    Ok(out)
}

fn needs_subckt_expansion(text: &str) -> bool {
    text.lines().any(|raw| {
        let t = super::code(raw);
        if t.is_empty() || t.starts_with('*') {
            return false;
        }
        let Some(head) = t.split_whitespace().next() else {
            return false;
        };
        head.eq_ignore_ascii_case(".subckt")
            || head.eq_ignore_ascii_case(".include")
            || (!head.starts_with('.')
                && !head.starts_with('+')
                && head.as_bytes().first().map(u8::to_ascii_uppercase) == Some(b'X'))
    })
}

type SubcktHeader = (String, Vec<String>, Vec<(String, String)>);
type SubcktScope = (Vec<(usize, String)>, HashMap<String, SubcktDef>);

struct FlattenCtx<'a> {
    prefix: &'a str,
    port_map: &'a HashMap<String, String>,
    model_map: &'a HashMap<String, String>,
    env_params: &'a Params,
    depth: usize,
}

fn parse_subckt_header(rest: &str) -> Result<SubcktHeader, String> {
    let mut tokens = rest.split_whitespace().peekable();
    let name = tokens
        .next()
        .ok_or_else(|| ".subckt expects a name".to_owned())?
        .to_ascii_lowercase();
    let mut ports = Vec::new();
    let mut params = Vec::new();
    let mut in_params = false;
    for tok in tokens {
        if tok.eq_ignore_ascii_case("params:") {
            in_params = true;
            continue;
        }
        if let Some((k, v)) = tok.split_once('=') {
            params.push((k.to_ascii_lowercase(), strip_braces(v).to_owned()));
            in_params = true;
        } else if !in_params {
            ports.push(tok.to_ascii_lowercase());
        } else {
            return Err(format!(".subckt '{name}': unexpected token '{tok}'"));
        }
    }
    Ok((name, ports, params))
}

fn strip_braces(s: &str) -> &str {
    let t = s.trim();
    t.strip_prefix('{')
        .and_then(|v| v.strip_suffix('}'))
        .unwrap_or(t)
}

fn is_global_node(node: &str) -> bool {
    node == "0" || node.eq_ignore_ascii_case("gnd")
}

fn map_subckt_node(node: &str, prefix: &str, port_map: &HashMap<String, String>) -> String {
    let low = node.to_ascii_lowercase();
    if is_global_node(&low) {
        return "0".to_owned();
    }
    if let Some(mapped) = port_map.get(&low) {
        return mapped.clone();
    }
    format!("{prefix}/{node}")
}

fn collect_subckts(cards: &[(usize, String)]) -> Result<SubcktScope, ParseError> {
    let mut top = Vec::new();
    let mut defs = HashMap::new();
    let mut i = 0usize;
    while i < cards.len() {
        let (line, ref card) = cards[i];
        if let Some(rest) = strip_directive(card, ".subckt") {
            let (name, ports, params) =
                parse_subckt_header(rest).map_err(|m| ParseError::new(line, m))?;
            let mut inner = Vec::new();
            let mut depth = 1usize;
            i += 1;
            while i < cards.len() {
                let (cl, ref ccard) = cards[i];
                if strip_directive(ccard, ".subckt").is_some() {
                    depth += 1;
                    inner.push((cl, ccard.clone()));
                } else if strip_directive(ccard, ".ends").is_some()
                    || ccard.eq_ignore_ascii_case(".ends")
                {
                    depth -= 1;
                    if depth == 0 {
                        i += 1;
                        break;
                    }
                    inner.push((cl, ccard.clone()));
                } else {
                    inner.push((cl, ccard.clone()));
                }
                i += 1;
            }
            if depth != 0 {
                return Err(ParseError::new(
                    line,
                    format!("unterminated .subckt '{name}'"),
                ));
            }
            let (body, subckts) = collect_subckts(&inner)?;
            defs.insert(
                name,
                SubcktDef {
                    ports,
                    params,
                    body,
                    subckts,
                },
            );
            continue;
        }
        top.push((line, card.clone()));
        i += 1;
    }
    Ok((top, defs))
}

fn flatten_subckts(
    cards: &[(usize, String)],
    defs_stack: &[&HashMap<String, SubcktDef>],
    ctx: &FlattenCtx<'_>,
    out: &mut Vec<String>,
) -> Result<(), ParseError> {
    let FlattenCtx {
        prefix,
        port_map,
        model_map,
        env_params,
        depth,
    } = *ctx;
    if depth > MAX_SUBCKT_DEPTH {
        return Err(ParseError::new(1, "subcircuit recursion depth exceeded"));
    }
    // Collect local `.model` and `.param` declarations inside this scope first.
    let mut local_models = model_map.clone();
    let mut local_params = env_params.clone();
    for (line, card) in cards {
        if let Some(rest) = strip_directive(card, ".param") {
            local_params
                .parse_card(rest)
                .map_err(|m| ParseError::new(*line, m))?;
        } else if let Some(rest) = strip_directive(card, ".model")
            && let Some(mname) = rest.split_whitespace().next()
        {
            let scoped = if prefix.is_empty() {
                mname.to_owned()
            } else {
                format!("{prefix}/{mname}")
            };
            local_models.insert(mname.to_ascii_lowercase(), scoped);
        }
    }
    let scope_name = |name: &str| -> String {
        if prefix.is_empty() {
            name.to_owned()
        } else {
            format!("{prefix}/{name}")
        }
    };
    let map_node = |n: &str| -> String {
        if prefix.is_empty() {
            n.to_owned()
        } else {
            map_subckt_node(n, prefix, port_map)
        }
    };
    let map_model = |m: &str| -> String {
        local_models
            .get(&m.to_ascii_lowercase())
            .cloned()
            .unwrap_or_else(|| m.to_owned())
    };
    for &(line, ref card) in cards {
        if card.eq_ignore_ascii_case(".end")
            || card.eq_ignore_ascii_case(".control")
            || card.eq_ignore_ascii_case(".endc")
        {
            out.push(card.clone());
            continue;
        }
        if strip_directive(card, ".param").is_some() {
            if prefix.is_empty() {
                out.push(card.clone());
            }
            continue;
        }
        if let Some(rest) = strip_directive(card, ".model") {
            let mut words = rest.split_whitespace();
            let Some(mname) = words.next() else {
                return Err(ParseError::new(line, ".model expects a name"));
            };
            let remainder: String = words.collect::<Vec<_>>().join(" ");
            let scoped = map_model(mname);
            out.push(format!(".model {scoped} {remainder}"));
            continue;
        }
        if card.starts_with('.') {
            out.push(card.clone());
            continue;
        }
        let words: Vec<&str> = card.split_whitespace().collect();
        let Some(&name) = words.first() else {
            continue;
        };
        let lead = name.as_bytes()[0].to_ascii_uppercase();
        if lead == b'X' {
            // Split positional nodes + subckt name from trailing `k=v` overrides.
            let mut pos_args = Vec::new();
            let mut overrides = Vec::new();
            let mut saw_param = false;
            for &tok in &words[1..] {
                if tok.eq_ignore_ascii_case("params:") {
                    saw_param = true;
                    continue;
                }
                if let Some((k, v)) = tok.split_once('=') {
                    let val = local_params
                        .eval_token(v)
                        .map_err(|m| ParseError::new(line, m))?;
                    overrides.push((k.to_ascii_lowercase(), val));
                    saw_param = true;
                } else if !saw_param {
                    pos_args.push(tok);
                } else {
                    return Err(ParseError::new(
                        line,
                        format!("{name}: unexpected token '{tok}'"),
                    ));
                }
            }
            let Some(&sub_name_raw) = pos_args.last() else {
                return Err(ParseError::new(
                    line,
                    format!("{name}: missing subckt name"),
                ));
            };
            let sub_key = sub_name_raw.to_ascii_lowercase();
            let def = defs_stack
                .iter()
                .rev()
                .find_map(|m| m.get(&sub_key))
                .ok_or_else(|| {
                    ParseError::new(line, format!("{name}: unknown subcircuit '{sub_name_raw}'"))
                })?;
            let call_nodes = &pos_args[..pos_args.len() - 1];
            if call_nodes.len() != def.ports.len() {
                return Err(ParseError::new(
                    line,
                    format!(
                        "{name}: expected {} port(s) for '{sub_name_raw}', got {}",
                        def.ports.len(),
                        call_nodes.len()
                    ),
                ));
            }
            let mut child_ports = HashMap::new();
            for (formal, &actual) in def.ports.iter().zip(call_nodes) {
                child_ports.insert(formal.clone(), map_node(actual));
            }
            let mut child_params = local_params.clone();
            for (pk, pv) in &def.params {
                child_params.insert(pk, pv);
            }
            for (ok, ov) in overrides {
                child_params.insert(&ok, &format!("{ov}"));
            }
            let child_prefix = scope_name(name);
            let mut child_stack = defs_stack.to_vec();
            child_stack.push(&def.subckts);
            let child_ctx = FlattenCtx {
                prefix: &child_prefix,
                port_map: &child_ports,
                model_map: &local_models,
                env_params: &child_params,
                depth: depth + 1,
            };
            flatten_subckts(&def.body, &child_stack, &child_ctx, out)?;
            continue;
        }
        if prefix.is_empty() {
            out.push(card.clone());
            continue;
        }
        let scoped_name = if prefix.is_empty() {
            name.to_owned()
        } else {
            let clean_prefix = prefix.replace('/', "_");
            format!("{}_{clean_prefix}_{}", &name[..1], &name[1..])
        };
        match lead {
            b'R' | b'C' | b'L' if words.len() >= 4 => {
                let val = local_params
                    .eval_token(words[3])
                    .map_err(|m| ParseError::new(line, m))?;
                let extra = words[4..].join(" ");
                out.push(
                    format!(
                        "{scoped_name} {} {} {val} {extra}",
                        map_node(words[1]),
                        map_node(words[2])
                    )
                    .trim_end()
                    .to_owned(),
                );
            }
            b'D' if words.len() >= 4 => {
                let rest = if let Some(a) = words.get(4) {
                    let av = local_params
                        .eval_token(a)
                        .map_err(|m| ParseError::new(line, m))?;
                    format!(" {av}")
                } else {
                    String::new()
                };
                out.push(format!(
                    "{scoped_name} {} {} {}{rest}",
                    map_node(words[1]),
                    map_node(words[2]),
                    map_model(words[3])
                ));
            }
            b'Q' if words.len() >= 5 => {
                let n1 = map_node(words[1]);
                let n2 = map_node(words[2]);
                let n3 = map_node(words[3]);
                if local_models.contains_key(&words[4].to_ascii_lowercase()) {
                    let rest = if let Some(a) = words.get(5) {
                        let av = local_params
                            .eval_token(a)
                            .map_err(|m| ParseError::new(line, m))?;
                        format!(" {av}")
                    } else {
                        String::new()
                    };
                    out.push(format!(
                        "{scoped_name} {n1} {n2} {n3} {}{rest}",
                        map_model(words[4])
                    ));
                } else if words.len() >= 6 {
                    out.push(format!(
                        "{scoped_name} {n1} {n2} {n3} {} {}",
                        map_node(words[4]),
                        map_model(words[5])
                    ));
                } else {
                    out.push(format!(
                        "{scoped_name} {n1} {n2} {n3} {}",
                        map_model(words[4])
                    ));
                }
            }
            b'M' if words.len() >= 6 => {
                let mut rest_parts = Vec::new();
                for &tok in &words[6..] {
                    if let Some((k, v)) = tok.split_once('=') {
                        let ev = local_params
                            .eval_token(v)
                            .map_err(|m| ParseError::new(line, m))?;
                        rest_parts.push(format!("{k}={ev}"));
                    } else {
                        rest_parts.push(tok.to_owned());
                    }
                }
                let tail = if rest_parts.is_empty() {
                    String::new()
                } else {
                    format!(" {}", rest_parts.join(" "))
                };
                out.push(format!(
                    "{scoped_name} {} {} {} {} {}{tail}",
                    map_node(words[1]),
                    map_node(words[2]),
                    map_node(words[3]),
                    map_node(words[4]),
                    map_model(words[5])
                ));
            }
            b'B' if words.len() >= 4 => {
                let rhs_joined = words[3..].join(" ");
                let (kind_ch, expr_s) =
                    parse_behavioral_rhs(&rhs_joined).map_err(|m| ParseError::new(line, m))?;
                let mut expr = BehavioralExpr::parse_with_params(expr_s, &local_params)
                    .map_err(|m| ParseError::new(line, m))?;
                expr.rewrite_nodes(|n| map_node(n));
                out.push(format!(
                    "{scoped_name} {} {} {kind_ch}={}",
                    map_node(words[1]),
                    map_node(words[2]),
                    expr.format_expr()
                ));
            }
            b'V' | b'I' if words.len() >= 4 => {
                let mut rewritten_args = Vec::new();
                for &tok in &words[3..] {
                    if tok.contains('{') {
                        let v = local_params
                            .eval_token(tok)
                            .map_err(|m| ParseError::new(line, m))?;
                        rewritten_args.push(format!("{v}"));
                    } else {
                        rewritten_args.push(tok.to_owned());
                    }
                }
                out.push(format!(
                    "{scoped_name} {} {} {}",
                    map_node(words[1]),
                    map_node(words[2]),
                    rewritten_args.join(" ")
                ));
            }
            b'E' | b'G' if words.len() >= 6 => {
                let val = local_params
                    .eval_token(words[5])
                    .map_err(|m| ParseError::new(line, m))?;
                out.push(format!(
                    "{scoped_name} {} {} {} {} {val}",
                    map_node(words[1]),
                    map_node(words[2]),
                    map_node(words[3]),
                    map_node(words[4])
                ));
            }
            _ => {
                out.push(format!("{scoped_name} {}", words[1..].join(" ")));
            }
        }
    }
    Ok(())
}

fn parse_behavioral_rhs(rhs: &str) -> Result<(char, &str), String> {
    let trimmed = rhs.trim();
    if let Some(rest) = trimmed
        .strip_prefix("I=")
        .or_else(|| trimmed.strip_prefix("i="))
    {
        Ok(('I', rest))
    } else if let Some(rest) = trimmed
        .strip_prefix("V=")
        .or_else(|| trimmed.strip_prefix("v="))
    {
        Ok(('V', rest))
    } else {
        Err("behavioral source B expects I=<expr> or V=<expr>".into())
    }
}

impl NonlinearDeck {
    /// Parse a SPICE deck containing linear cards, semiconductor `.model`/`D`/`Q`/`M`/`B` cards,
    /// `.subckt`/`.ends`/`X`, `.param`/`{expr}`, `.temp`, `.ac`, `.tran`, `.dc`, `.options`, and `.control` blocks.
    pub fn parse(text: &str) -> Result<Self, ParseError> {
        Self::parse_with_base(text, None)
    }

    fn parse_with_base(text: &str, base_dir: Option<&Path>) -> Result<Self, ParseError> {
        let orig_title = nonlinear_title(text);
        let mut visited = HashSet::new();
        let expanded_includes =
            expand_includes(text, base_dir, orig_title.is_some(), &mut visited, 0)?;
        let deck_title = orig_title;
        let working_text = if needs_subckt_expansion(&expanded_includes) {
            let raw_cards = Cards::read(&expanded_includes, false)?;
            let list: Vec<(usize, String)> =
                raw_cards.iter().map(|(l, s)| (l, s.to_owned())).collect();
            let (top, defs) = collect_subckts(&list)?;
            let mut flat_lines = Vec::new();
            let empty_ports = HashMap::new();
            let empty_models = HashMap::new();
            let empty_params = Params::default();
            let root_ctx = FlattenCtx {
                prefix: "",
                port_map: &empty_ports,
                model_map: &empty_models,
                env_params: &empty_params,
                depth: 0,
            };
            flatten_subckts(&top, &[&defs], &root_ctx, &mut flat_lines)?;
            flat_lines.join("\n")
        } else {
            expanded_includes
        };
        let cards = Cards::read(&working_text, false)?;

        let mut params = Params::default();
        let mut models: HashMap<String, RawModel> = HashMap::new();
        let mut pending_devices: Vec<(usize, String, Vec<String>)> = Vec::new();
        let mut linear_lines: Vec<String> = Vec::new();
        let mut ac_sources: Vec<(Box<str>, AcExcitation)> = Vec::new();
        let mut seen_names: HashSet<String> = HashSet::new();

        let mut temperature = ThermodynamicTemperature::from_base(ROOM_K);
        let mut options = NewtonOptions::default();
        let mut ac_directive: Option<AcSpec> = None;
        let mut ac_control: Option<AcSpec> = None;
        let mut dc_directive: Option<String> = None;
        let mut dc_control: Option<String> = None;
        let mut tran_directive: Option<String> = None;
        let mut tran_control: Option<String> = None;
        let mut in_control = false;
        let mut ended = false;

        // First pass: collect `.param` definitions so forward references in expressions resolve.
        for (line, card) in cards.iter() {
            let err = |msg: String| ParseError::new(line, msg);
            if let Some(rest) = strip_directive(card, ".param") {
                params.parse_card(rest).map_err(err)?;
            }
        }

        // Second pass: classify every card.
        for (line, card) in cards.iter() {
            let err = |msg: String| ParseError::new(line, msg);
            if ended {
                return Err(ParseError::new(line, "unexpected content after .end"));
            }
            if card.eq_ignore_ascii_case(".end") {
                ended = true;
                continue;
            }
            if in_control {
                let mut words = card.split_whitespace();
                let Some(word) = words.next() else {
                    continue;
                };
                if word.eq_ignore_ascii_case(".endc") {
                    in_control = false;
                    continue;
                }
                if word.eq_ignore_ascii_case("dc") {
                    let evaluated = eval_directive_tokens(words, &params).map_err(err)?;
                    dc_control = Some(format!(".dc {}", evaluated.join(" ")));
                    continue;
                }
                if word.eq_ignore_ascii_case("tran") {
                    let evaluated = eval_directive_tokens(words, &params).map_err(err)?;
                    tran_control = Some(format!(".tran {}", evaluated.join(" ")));
                    continue;
                }
                if word.eq_ignore_ascii_case("ac") {
                    let evaluated = eval_directive_tokens(words, &params).map_err(err)?;
                    if evaluated.len() != 4 {
                        return Err(err(
                            "ac command expects: ac DEC|OCT|LIN NP FSTART FSTOP".into()
                        ));
                    }
                    ac_control = Some(
                        AcSpec::from_tokens(
                            &evaluated[0],
                            &evaluated[1],
                            &evaluated[2],
                            &evaluated[3],
                        )
                        .map_err(err)?,
                    );
                    continue;
                }
                if word.eq_ignore_ascii_case("op")
                    || word.eq_ignore_ascii_case("set")
                    || word.eq_ignore_ascii_case("wrdata")
                    || word.eq_ignore_ascii_case("save")
                    || word.eq_ignore_ascii_case("let")
                    || word.eq_ignore_ascii_case("plot")
                    || word.eq_ignore_ascii_case("print")
                    || word.eq_ignore_ascii_case("run")
                    || word.eq_ignore_ascii_case("quit")
                    || word.eq_ignore_ascii_case("echo")
                    || word.eq_ignore_ascii_case("alter")
                    || word.eq_ignore_ascii_case("option")
                    || word.eq_ignore_ascii_case("options")
                    || word.eq_ignore_ascii_case("end")
                {
                    continue;
                }
                return Err(err(format!("unsupported .control command '{word}'")));
            }
            if card.eq_ignore_ascii_case(".control") {
                in_control = true;
                continue;
            }
            if strip_directive(card, ".param").is_some() {
                continue;
            }
            if card.eq_ignore_ascii_case(".op") {
                continue;
            }
            if let Some(rest) = strip_directive(card, ".temp") {
                let mut words = rest.split_whitespace();
                let Some(tok) = words.next() else {
                    return Err(err(".temp expects a temperature in degrees Celsius".into()));
                };
                if words.next().is_some() {
                    return Err(err(".temp expects a single value".into()));
                }
                let celsius = params.eval_token(tok).map_err(err)?;
                let kelvin = celsius + CELSIUS_OFFSET;
                if !(kelvin.is_finite() && kelvin > 0.) {
                    return Err(err(".temp must be above absolute zero (-273.15 C)".into()));
                }
                temperature = ThermodynamicTemperature::from_base(kelvin);
                continue;
            }
            if let Some(rest) =
                strip_directive(card, ".options").or_else(|| strip_directive(card, ".option"))
            {
                parse_options(rest, &params, &mut options).map_err(err)?;
                continue;
            }
            if let Some(rest) = strip_directive(card, ".model") {
                let (name, raw) = parse_model_card(line, rest, &params).map_err(err)?;
                models.insert(name, raw);
                continue;
            }
            if let Some(rest) = strip_directive(card, ".dc") {
                let evaluated =
                    eval_directive_tokens(rest.split_whitespace(), &params).map_err(err)?;
                dc_directive = Some(format!(".dc {}", evaluated.join(" ")));
                continue;
            }
            if let Some(rest) = strip_directive(card, ".tran") {
                let evaluated =
                    eval_directive_tokens(rest.split_whitespace(), &params).map_err(err)?;
                tran_directive = Some(format!(".tran {}", evaluated.join(" ")));
                continue;
            }
            if let Some(rest) = strip_directive(card, ".ac") {
                let evaluated =
                    eval_directive_tokens(rest.split_whitespace(), &params).map_err(err)?;
                if evaluated.len() != 4 {
                    return Err(err(
                        ".ac directive expects: .ac DEC|OCT|LIN NP FSTART FSTOP".into(),
                    ));
                }
                ac_directive = Some(
                    AcSpec::from_tokens(&evaluated[0], &evaluated[1], &evaluated[2], &evaluated[3])
                        .map_err(err)?,
                );
                continue;
            }
            let mut words = card.split_whitespace();
            let Some(name) = words.next() else {
                continue;
            };
            if name.starts_with('.') {
                return Err(err(format!("unsupported directive '{name}'")));
            }
            if !seen_names.insert(name.to_ascii_lowercase()) {
                return Err(err("duplicate element name".into()));
            }
            let rest: Vec<String> = words.map(str::to_owned).collect();
            let kind = name.as_bytes()[0].to_ascii_uppercase();
            match kind {
                b'D' | b'Q' | b'M' | b'B' => {
                    pending_devices.push((line, name.to_owned(), rest));
                }
                b'V' | b'I' => {
                    let (rewritten, ac_exc) =
                        rewrite_source(name, kind, &rest, &params).map_err(err)?;
                    if let Some(exc) = ac_exc {
                        ac_sources.push((name.into(), exc));
                    }
                    linear_lines.push(rewritten);
                }
                _ => {
                    let rewritten = rewrite_linear(name, &rest, &params).map_err(err)?;
                    linear_lines.push(rewritten);
                }
            }
        }
        if in_control {
            return Err(ParseError::new(1, "unterminated .control block"));
        }

        if let Some(dc) = dc_control.or(dc_directive) {
            linear_lines.push(dc);
        }
        if let Some(tran) = tran_control.or(tran_directive) {
            linear_lines.push(tran);
        }
        let mut linear_deck = String::new();
        if let Some(t) = deck_title {
            linear_deck.push('*');
            linear_deck.push(' ');
            linear_deck.push_str(t);
            linear_deck.push('\n');
        }
        for l in &linear_lines {
            linear_deck.push_str(l);
            linear_deck.push('\n');
        }
        let parsed_linear = flat::parse(&linear_deck)?;
        let tran = parsed_linear.tran_spec();
        let ac = ac_control.or(ac_directive);

        // Third pass: build semiconductor models at the deck's final `.temp`.
        let mut diodes = Vec::new();
        let mut bipolars = Vec::new();
        let mut mosfets = Vec::new();
        let mut devices = Vec::new();

        for (line, name, args) in pending_devices {
            let err = |msg: String| ParseError::new(line, msg);
            let kind = name.as_bytes()[0].to_ascii_uppercase();
            match kind {
                b'D' => {
                    if !(3..=4).contains(&args.len()) {
                        return Err(err(format!("{name}: expected Dname a b model [area]")));
                    }
                    let model_name = args[2].to_ascii_lowercase();
                    let raw = models
                        .get(&model_name)
                        .ok_or_else(|| err(format!("{name}: unknown model '{}'", args[2])))?;
                    if !matches!(raw.kind, ModelKind::Diode) {
                        return Err(err(format!(
                            "{name}: model '{}' is not a diode model",
                            args[2]
                        )));
                    }
                    let area = if let Some(a) = args.get(3) {
                        params.eval_token(a).map_err(err)?
                    } else {
                        1.
                    };
                    if !(area.is_finite() && area > 0.) {
                        return Err(err(format!("{name}: area must be positive")));
                    }
                    let model = build_diode(raw, temperature, area).map_err(err)?;
                    let idx = diodes.len();
                    diodes.push(model);
                    devices.push(DeviceSpec::Diode {
                        name,
                        nodes: [args[0].clone(), args[1].clone()],
                        model: idx,
                    });
                }
                b'Q' => {
                    if !(4..=5).contains(&args.len()) {
                        return Err(err(format!(
                            "{name}: expected Qname c b e [sub] model [area]"
                        )));
                    }
                    // Disambiguate `Qname c b e model`, `Qname c b e model area`, and `Qname c b e sub model`.
                    let (model_arg, area_arg) =
                        if models.contains_key(&args[3].to_ascii_lowercase()) {
                            (args[3].as_str(), args.get(4).map(String::as_str))
                        } else if args.len() == 5 {
                            (args[4].as_str(), None)
                        } else {
                            return Err(err(format!("{name}: unknown model '{}'", args[3])));
                        };
                    let raw = models
                        .get(&model_arg.to_ascii_lowercase())
                        .ok_or_else(|| err(format!("{name}: unknown model '{model_arg}'")))?;
                    let polarity = match raw.kind {
                        ModelKind::Npn => Polarity::N,
                        ModelKind::Pnp => Polarity::P,
                        _ => {
                            return Err(err(format!(
                                "{name}: model '{model_arg}' is not an NPN/PNP model"
                            )));
                        }
                    };
                    let area = if let Some(a) = area_arg {
                        params.eval_token(a).map_err(err)?
                    } else {
                        1.
                    };
                    if !(area.is_finite() && area > 0.) {
                        return Err(err(format!("{name}: area must be positive")));
                    }
                    let model = build_bipolar(raw, polarity, temperature, area).map_err(err)?;
                    let idx = bipolars.len();
                    bipolars.push(model);
                    devices.push(DeviceSpec::Bipolar {
                        name,
                        nodes: [args[0].clone(), args[1].clone(), args[2].clone()],
                        model: idx,
                    });
                }
                b'M' => {
                    if args.len() < 5 {
                        return Err(err(format!(
                            "{name}: expected Mname d g s b model [W=...] [L=...]"
                        )));
                    }
                    let model_name = args[4].to_ascii_lowercase();
                    let raw = models
                        .get(&model_name)
                        .ok_or_else(|| err(format!("{name}: unknown model '{}'", args[4])))?;
                    let polarity = match raw.kind {
                        ModelKind::Nmos => Polarity::N,
                        ModelKind::Pmos => Polarity::P,
                        _ => {
                            return Err(err(format!(
                                "{name}: model '{}' is not an NMOS/PMOS model",
                                args[4]
                            )));
                        }
                    };
                    let mut inst_params = HashMap::new();
                    for tok in &args[5..] {
                        if let Some((k, v)) = tok.split_once('=') {
                            let val = params.eval_token(v).map_err(err)?;
                            inst_params.insert(k.to_ascii_lowercase(), val);
                        }
                    }
                    let model =
                        build_mosfet(raw, polarity, temperature, &inst_params).map_err(err)?;
                    let idx = mosfets.len();
                    mosfets.push(model);
                    devices.push(DeviceSpec::Mosfet {
                        name,
                        nodes: [
                            args[0].clone(),
                            args[1].clone(),
                            args[2].clone(),
                            args[3].clone(),
                        ],
                        model: idx,
                    });
                }
                b'B' => {
                    if args.len() < 3 {
                        return Err(err(format!(
                            "{name}: expected Bname n+ n- I=<expr>|V=<expr>"
                        )));
                    }
                    let rhs_joined = args[2..].join(" ");
                    let (kind_ch, expr_s) = parse_behavioral_rhs(&rhs_joined).map_err(err)?;
                    let expr = BehavioralExpr::parse_with_params(expr_s, &params).map_err(err)?;
                    let source = if kind_ch == 'I' {
                        BehavioralSource::Current(expr)
                    } else {
                        BehavioralSource::Voltage(expr)
                    };
                    devices.push(DeviceSpec::Behavioral {
                        name,
                        nodes: [args[0].clone(), args[1].clone()],
                        source,
                    });
                }
                _ => unreachable!(),
            }
        }

        Ok(Self {
            title: deck_title.map(Into::into),
            linear_deck,
            temperature,
            ac,
            tran,
            options,
            ac_sources,
            diodes,
            bipolars,
            mosfets,
            devices,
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
                } => match source {
                    BehavioralSource::Current(expr) => {
                        net.behavioral_current(name, [&nodes[0], &nodes[1]], expr.clone())?;
                    }
                    BehavioralSource::Voltage(expr) => {
                        net.behavioral_voltage(name, [&nodes[0], &nodes[1]], expr.clone())?;
                    }
                },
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
        let net = self.build()?;
        net.harmonic_balance(spec, options)
    }

    /// Execute a two-tone intermodulation harmonic balance solve on this deck.
    pub fn two_tone_harmonic_balance(
        &self,
        spec: &TwoToneHbSpec,
        options: NewtonOptions,
    ) -> Result<TwoToneHbPoint, NonlinearError> {
        let net = self.build()?;
        net.two_tone_harmonic_balance(spec, options)
    }

    /// Compute finite poles, zeros, and DC gain around this deck's DC operating point.
    pub fn pole_zero(
        &self,
        spec: &PoleZeroSpec,
        options: NewtonOptions,
    ) -> Result<PoleZeroResult, NonlinearError> {
        let net = self.build()?;
        let ss = net.small_signal(options)?;
        ss.pole_zero(spec)
    }

    /// Compute small-signal adjoint thermal and shot noise across `frequencies`.
    pub fn noise_sweep(
        &self,
        spec: &NoiseSpec,
        frequencies: &[electra_ac::Frequency],
        options: NewtonOptions,
    ) -> Result<NoiseSummary, NonlinearError> {
        let net = self.build()?;
        let ss = net.small_signal(options)?;
        ss.noise_sweep(spec, frequencies)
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

fn eval_directive_tokens<'a>(
    words: impl Iterator<Item = &'a str>,
    params: &Params,
) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in words {
        if tok.starts_with('{') && tok.ends_with('}') {
            let v = params.eval_token(tok)?;
            out.push(format!("{v:.17e}"));
        } else {
            out.push(tok.to_owned());
        }
    }
    Ok(out)
}

fn parse_options(rest: &str, params: &Params, opts: &mut NewtonOptions) -> Result<(), String> {
    for tok in rest.split_whitespace() {
        let Some((k, v)) = tok.split_once('=') else {
            continue;
        };
        let key = k.to_ascii_lowercase();
        let val = params.eval_token(v)?;
        match key.as_str() {
            "gmin" => opts.leakage = ElectricConductance::from_base(val),
            "reltol" => opts.relative = Dimensionless::from_base(val),
            "abstol" => opts.current_absolute = ElectricCurrent::from_base(val),
            "vntol" => opts.voltage_absolute = ElectricPotential::from_base(val),
            "itl1" | "itl2" if val.is_finite() && val >= 1. => {
                opts.max_iterations = opts.max_iterations.max(val as usize);
            }
            _ => {}
        }
    }
    Ok(())
}

fn parse_model_card(
    line: usize,
    rest: &str,
    params: &Params,
) -> Result<(String, RawModel), String> {
    let mut words = rest.split_whitespace();
    let name = words
        .next()
        .ok_or(".model expects a model name")?
        .to_ascii_lowercase();
    let after_name = rest
        .trim_start()
        .split_once(char::is_whitespace)
        .ok_or(".model expects a device type (D, NPN, PNP, NMOS, PMOS)")?
        .1
        .trim_start();
    let (kind_str, param_text) = match after_name.find('(') {
        Some(open) => {
            let k = after_name[..open].trim();
            let tail = &after_name[open + 1..];
            let close = tail.rfind(')').ok_or(".model: unterminated '('")?;
            (k, tail[..close].trim())
        }
        None => match after_name.split_once(char::is_whitespace) {
            Some((k, p)) => (k.trim(), p.trim()),
            None => (after_name.trim(), ""),
        },
    };
    let kind = if kind_str.eq_ignore_ascii_case("d") {
        ModelKind::Diode
    } else if kind_str.eq_ignore_ascii_case("npn") {
        ModelKind::Npn
    } else if kind_str.eq_ignore_ascii_case("pnp") {
        ModelKind::Pnp
    } else if kind_str.eq_ignore_ascii_case("nmos") {
        ModelKind::Nmos
    } else if kind_str.eq_ignore_ascii_case("pmos") {
        ModelKind::Pmos
    } else {
        return Err(format!(
            ".model {name}: unsupported device type '{kind_str}'"
        ));
    };
    let mut map = HashMap::new();
    for tok in param_text.split(|c: char| c.is_whitespace() || c == ',') {
        if tok.is_empty() {
            continue;
        }
        let Some((k, v)) = tok.split_once('=') else {
            return Err(format!(".model {name}: expected key=value, got '{tok}'"));
        };
        let val = params.eval_token(v)?;
        map.insert(k.to_ascii_lowercase(), val);
    }
    Ok((
        name,
        RawModel {
            line,
            kind,
            params: map,
        },
    ))
}

fn rewrite_linear(name: &str, args: &[String], params: &Params) -> Result<String, String> {
    let mut out = String::from(name);
    for (i, tok) in args.iter().enumerate() {
        out.push(' ');
        if i >= 2 && tok.starts_with('{') && tok.ends_with('}') {
            let v = params.eval_token(tok)?;
            out.push_str(&format!("{v:.17e}"));
        } else {
            out.push_str(tok);
        }
    }
    Ok(out)
}

fn rewrite_source(
    name: &str,
    kind: u8,
    args: &[String],
    params: &Params,
) -> Result<(String, Option<AcExcitation>), String> {
    let mut out = String::from(name);
    let mut ac_exc = None;
    let mut at = 0usize;
    // First two tokens are node names.
    while at < args.len() && at < 2 {
        out.push(' ');
        out.push_str(&args[at]);
        at += 1;
    }
    while at < args.len() {
        let tok = &args[at];
        if tok.eq_ignore_ascii_case("ac") {
            out.push(' ');
            out.push_str(tok);
            at += 1;
            let mag_tok = args
                .get(at)
                .ok_or_else(|| format!("{name}: expected magnitude after AC"))?;
            let mag = params.eval_token(mag_tok)?;
            out.push(' ');
            out.push_str(&format!("{mag:.17e}"));
            at += 1;
            let mut phase = 0_f64;
            if let Some(p_tok) = args.get(at)
                && (magnitude(p_tok).is_some() || (p_tok.starts_with('{') && p_tok.ends_with('}')))
            {
                phase = params.eval_token(p_tok)?;
                out.push(' ');
                out.push_str(&format!("{phase:.17e}"));
                at += 1;
            }
            let (s, c) = phase.to_radians().sin_cos();
            let z = Complex64::new(mag * c, mag * s);
            ac_exc = Some(if kind == b'V' {
                AcExcitation::Voltage(ElectricPotential::from_base(z))
            } else {
                AcExcitation::Current(ElectricCurrent::from_base(z))
            });
            continue;
        }
        out.push(' ');
        if tok.starts_with('{') && tok.ends_with('}') {
            let v = params.eval_token(tok)?;
            out.push_str(&format!("{v:.17e}"));
        } else {
            out.push_str(tok);
        }
        at += 1;
    }
    Ok((out, ac_exc))
}

fn build_diode(
    raw: &RawModel,
    temp: ThermodynamicTemperature,
    area: f64,
) -> Result<DiodeModel, String> {
    let get = |k: &str, d: f64| raw.params.get(k).copied().unwrap_or(d);
    let is = get("is", 1e-14) * area;
    let n = get("n", 1.);
    let rs = get("rs", 0.) / area;
    let tnom = get("tnom", 27.) + CELSIUS_OFFSET;
    let eg = get("eg", 1.11);
    let xti = get("xti", 3.);
    let law = SaturationLaw {
        reference: ThermodynamicTemperature::from_base(tnom),
        gap: ElectricPotential::from_base(eg),
        exponent: Dimensionless::from_base(xti),
    };
    let mut junction = JunctionDiode::at_temperature(
        ElectricCurrent::from_base(is),
        Dimensionless::from_base(n),
        temp,
        &law,
    )
    .ok_or_else(|| format!("line {}: invalid diode parameters", raw.line))?;
    if let Some(&bv) = raw.params.get("bv") {
        let ibv = get("ibv", 1e-3) * area;
        let nbv = get("nbv", n);
        junction = junction
            .with_breakdown(
                ElectricPotential::from_base(bv),
                ElectricCurrent::from_base(ibv),
                Dimensionless::from_base(nbv),
            )
            .ok_or_else(|| format!("line {}: invalid diode breakdown parameters", raw.line))?;
    }
    let mut model = DiodeModel::new(junction)
        .with_series(ElectricalImpedance::from_base(rs))
        .ok_or_else(|| format!("line {}: invalid diode series resistance", raw.line))?;
    let cjo = raw
        .params
        .get("cjo")
        .or_else(|| raw.params.get("cj0"))
        .copied()
        .unwrap_or(0.)
        * area;
    if cjo > 0. {
        let dep = Depletion::new(&DepletionSpec {
            zero_bias: Capacitance::from_base(cjo),
            built_in: ElectricPotential::from_base(get("vj", 1.)),
            grading: Dimensionless::from_base(get("m", 0.5)),
            forward: Dimensionless::from_base(get("fc", 0.5)),
        })
        .ok_or_else(|| format!("line {}: invalid diode depletion parameters", raw.line))?;
        model = model.with_depletion(dep);
    }
    let tt = get("tt", 0.);
    if tt > 0. {
        model = model
            .with_transit(Time::from_base(tt))
            .ok_or_else(|| format!("line {}: invalid diode transit time", raw.line))?;
    }
    Ok(model)
}

fn build_bipolar(
    raw: &RawModel,
    polarity: Polarity,
    temp: ThermodynamicTemperature,
    area: f64,
) -> Result<Bipolar, String> {
    let get = |k: &str, d: f64| raw.params.get(k).copied().unwrap_or(d);
    let num = Dimensionless::from_base;
    let amp = ElectricCurrent::from_base;
    let volt = ElectricPotential::from_base;
    let ohm = ElectricalImpedance::from_base;
    let sec = Time::from_base;
    let farad = Capacitance::from_base;
    let fc = get("fc", 0.5);
    let spec = BipolarSpec {
        polarity,
        saturation: amp(get("is", 1e-16) * area),
        gain: [num(get("bf", 100.)), num(get("br", 1.))],
        emission: [num(get("nf", 1.)), num(get("nr", 1.))],
        early: [
            volt(get("vaf", f64::INFINITY)),
            volt(get("var", f64::INFINITY)),
        ],
        knee: [
            amp(get("ikf", f64::INFINITY) * area),
            amp(get("ikr", f64::INFINITY) * area),
        ],
        roll_off: num(get("nkf", 0.5)),
        leakage: [amp(get("ise", 0.) * area), amp(get("isc", 0.) * area)],
        leakage_emission: [num(get("ne", 1.5)), num(get("nc", 2.))],
        base_resistance: [
            ohm(get("rb", 0.) / area),
            ohm(get("rbm", get("rb", 0.)) / area),
        ],
        crowding: amp(get("irb", f64::INFINITY) * area),
        emitter_resistance: ohm(get("re", 0.) / area),
        collector_resistance: ohm(get("rc", 0.) / area),
        depletion: [
            DepletionSpec {
                zero_bias: farad(get("cje", 0.) * area),
                built_in: volt(get("vje", 0.75)),
                grading: num(get("mje", 0.33)),
                forward: num(fc),
            },
            DepletionSpec {
                zero_bias: farad(get("cjc", 0.) * area),
                built_in: volt(get("vjc", 0.75)),
                grading: num(get("mjc", 0.33)),
                forward: num(fc),
            },
        ],
        inner_collector: num(get("xcjc", 1.)),
        transit: [sec(get("tf", 0.)), sec(get("tr", 0.))],
        transit_growth: num(get("xtf", 0.)),
        transit_voltage: volt(get("vtf", f64::INFINITY)),
        transit_current: amp(get("itf", 0.) * area),
        gain_exponent: num(get("xtb", 0.)),
        law: SaturationLaw {
            reference: ThermodynamicTemperature::from_base(get("tnom", 27.) + CELSIUS_OFFSET),
            gap: volt(get("eg", 1.11)),
            exponent: num(get("xti", 3.)),
        },
    };
    Bipolar::new(&spec, temp)
        .ok_or_else(|| format!("line {}: invalid bipolar model parameters", raw.line))
}

fn build_mosfet(
    raw: &RawModel,
    polarity: Polarity,
    temp: ThermodynamicTemperature,
    inst: &HashMap<String, f64>,
) -> Result<Mosfet, String> {
    let get = |k: &str, d: f64| raw.params.get(k).copied().unwrap_or(d);
    if let Some(&level) = raw.params.get("level")
        && (level - 1.).abs() > 1e-9
    {
        return Err(format!(
            "line {}: only LEVEL=1 MOSFET models are supported (got LEVEL={level})",
            raw.line
        ));
    }
    let w = inst.get("w").copied().unwrap_or_else(|| get("w", 100e-6));
    let l = inst.get("l").copied().unwrap_or_else(|| get("l", 100e-6));
    if !(w.is_finite() && w > 0. && l.is_finite() && l > 0.) {
        return Err(format!(
            "line {}: MOSFET W and L must be positive",
            raw.line
        ));
    }
    let kp = get("kp", 2e-5);
    let raw_vto = raw
        .params
        .get("vto")
        .or_else(|| raw.params.get("vt0"))
        .copied()
        .unwrap_or(0.);
    // `MosfetSpec` mirrors P-channel parts to their N-channel image (positive enhancement VTO).
    let threshold = match polarity {
        Polarity::N => raw_vto,
        Polarity::P => -raw_vto,
    };
    let gamma = get("gamma", 0.);
    let is = get("is", 1e-14);
    let spec = MosfetSpec {
        polarity,
        threshold: ElectricPotential::from_base(threshold),
        gain: ChannelGain::from_base(kp * w / l),
        modulation: PerVolt::from_base(get("lambda", 0.)),
        body: ElectricPotential::from_base(gamma * gamma),
        surface: ElectricPotential::from_base(get("phi", 0.6)),
        transition: ElectricPotential::from_base(0.),
        junctions: [ElectricCurrent::from_base(is); 2],
        reference: ThermodynamicTemperature::from_base(get("tnom", 27.) + CELSIUS_OFFSET),
    };
    Mosfet::new(&spec, temp)
        .ok_or_else(|| format!("line {}: invalid MOSFET model parameters", raw.line))
}
