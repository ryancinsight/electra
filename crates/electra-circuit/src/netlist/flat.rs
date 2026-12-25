use super::{
    Circuit, ParseError, TranSpec, builder::Builder, control, device::Device, has_continuations,
    join_continuations, title::title,
};
use crate::names::Folded;
use std::collections::{HashMap, HashSet};

pub(super) fn parse(text: &str) -> Result<Circuit, ParseError> {
    let title = title(text);
    let joined_storage;
    let logical_lines: Vec<(usize, &str)> = if has_continuations(text) {
        let (joined, spans) = join_continuations(text, title.is_some())?;
        joined_storage = joined;
        spans
            .into_iter()
            .map(|(line, start, end)| (line, &joined_storage[start..end]))
            .collect()
    } else {
        text.lines()
            .enumerate()
            .skip(usize::from(title.is_some()))
            .map(|(index, raw)| (index + 1, raw))
            .collect()
    };

    let mut builder = Builder::new();
    let mut nodes = HashMap::from([(Folded("0"), 0)]);
    // The shortest card has eight characters.
    let cards = logical_lines.len().min(text.len() / 8 + 1);
    let mut names = HashSet::with_capacity(cards);
    let mut ended = false;
    let mut directive = None;
    let mut tran_directive: Option<TranSpec> = None;
    let mut control_tran: Option<TranSpec> = None;
    let mut in_control = false;
    for &(line, raw) in &logical_lines {
        let mut fields = raw.split_whitespace();
        let Some(name) = fields.next() else { continue };
        if name.starts_with('*') {
            continue;
        }
        if in_control {
            if raw.trim().eq_ignore_ascii_case(".endc") {
                in_control = false;
                continue;
            }
            if name.eq_ignore_ascii_case("tran") {
                let values: Vec<&str> = fields.collect();
                let spec = control::tran_spec(line, &values)?;
                if control_tran.replace(spec).is_some() {
                    return Err(ParseError::new(line, "duplicate tran command in .control"));
                }
                continue;
            }
            return Err(ParseError::new(
                line,
                format!("unsupported control command '{name}': only tran is supported"),
            ));
        }
        if ended {
            return Err(ParseError::new(line, "unexpected content after .end"));
        }
        if raw.trim().eq_ignore_ascii_case(".end") {
            ended = true;
            continue;
        }
        if raw.trim().eq_ignore_ascii_case(".op") {
            continue;
        }
        if name.eq_ignore_ascii_case(".dc") {
            if directive.replace((line, raw)).is_some() {
                return Err(ParseError::new(line, "duplicate .dc directive"));
            }
            continue;
        }
        if name.eq_ignore_ascii_case(".tran") {
            let values: Vec<&str> = fields.collect();
            let spec = control::tran_spec(line, &values)?;
            if tran_directive.replace(spec).is_some() {
                return Err(ParseError::new(line, "duplicate .tran directive"));
            }
            continue;
        }
        if name.eq_ignore_ascii_case(".control") {
            if fields.next().is_some() {
                return Err(ParseError::new(line, "unexpected fields after .control"));
            }
            in_control = true;
            continue;
        }
        if !names.insert(Folded(name)) {
            return Err(ParseError::new(line, "duplicate element name"));
        }
        let err = |msg| ParseError::new(line, msg);
        let card = Device::read(name, fields).map_err(err)?;
        let value = match card.magnitude {
            super::device::Magnitude::Token(token) => card.unit.value(token).map_err(err)?,
            super::device::Magnitude::Value(base) => card.unit.base(base),
        };
        let mut intern = |label| {
            *nodes
                .entry(Folded(label))
                .or_insert_with(|| builder.node("", label))
        };
        let [a, b] = card.ports.map(&mut intern);
        let input = card.input.map(|n| Ok(intern(n)), Ok).map_err(err)?;
        builder
            .emit(["", name], a, b, input, value, card.waveform)
            .map_err(err)?;
    }
    if in_control {
        return Err(ParseError::new(
            text.lines().count().max(1),
            "unterminated .control block (missing .endc)",
        ));
    }
    drop((names, nodes));
    let mut circuit = builder.finish(
        || ParseError::new(1, "empty circuit"),
        |source, reason| {
            let line = logical_lines
                .iter()
                .find(|&&(_, raw)| {
                    raw.split_whitespace()
                        .next()
                        .is_some_and(|w| w.eq_ignore_ascii_case(source))
                })
                .map_or(1, |&(line, _)| line);
            ParseError::new(line, format!("{source}: {reason}"))
        },
    )?;
    if let Some((line, card)) = directive {
        circuit.sweep = Some(control::parse_card(&circuit, line, card)?);
    }
    // A `tran` command in a .control block is the executed request and
    // wins over a .tran directive when a deck carries both.
    if let Some(spec) = control_tran.or(tran_directive) {
        circuit.tran = Some(spec);
    }
    circuit.title = title.map(Into::into);
    Ok(circuit)
}
