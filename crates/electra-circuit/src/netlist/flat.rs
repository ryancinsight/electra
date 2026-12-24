use super::{
    Circuit, ParseError, TranSpec, builder::Builder, control, device::Device, fold, is_title,
};
use std::{
    borrow::Cow,
    collections::{HashMap, HashSet},
};

pub(super) fn parse(text: &str) -> Result<Circuit, ParseError> {
    // SPICE continuation lines (a leading '+') extend the previous
    // logical line; logical lines keep their first line's number.
    let mut logical: Vec<(usize, String)> = Vec::new();
    for (index, raw) in text.lines().enumerate() {
        match raw.trim_start().strip_prefix('+') {
            Some(rest) => {
                let Some((_, previous)) = logical.last_mut() else {
                    return Err(ParseError::new(
                        index + 1,
                        "continuation line without a preceding card",
                    ));
                };
                previous.push(' ');
                previous.push_str(rest.trim());
            }
            None => logical.push((index + 1, raw.to_owned())),
        }
    }
    let mut builder = Builder::new();
    let mut nodes = HashMap::from([(Cow::Borrowed("0"), 0)]);
    let mut names = HashSet::new();
    let mut ended = false;
    let mut directive = None;
    let mut tran_directive: Option<TranSpec> = None;
    let mut control_tran: Option<TranSpec> = None;
    let mut in_control = false;
    for (line, raw) in &logical {
        let line = *line;
        let raw = raw.as_str();
        if line == 1 && is_title(raw) {
            continue;
        }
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
        if !names.insert(fold(name)) {
            return Err(ParseError::new(line, "duplicate element name"));
        }
        let err = |msg| ParseError::new(line, msg);
        let card = Device::read(name, fields).map_err(err)?;
        let value = match card.magnitude {
            super::device::Magnitude::Token(token) => card.unit.value(token).map_err(err)?,
            super::device::Magnitude::Value(base) => card.unit.base(base),
        };
        let mut intern = |label| {
            let key = fold(label);
            if let Some(&id) = nodes.get(key.as_ref()) {
                return id;
            }
            let id = builder.node(label.into());
            nodes.insert(key, id);
            id
        };
        let [a, b] = card.ports.map(&mut intern);
        let input = card
            .input
            .map(|n| Ok(intern(n)), |s| Ok(s.to_owned()))
            .map_err(err)?;
        builder
            .emit(name.into(), a, b, input, value, card.waveform)
            .map_err(err)?;
    }
    if in_control {
        return Err(ParseError::new(
            text.lines().count(),
            "unterminated .control block (missing .endc)",
        ));
    }
    drop((names, nodes));
    let mut circuit = builder.finish(
        || ParseError::new(1, "empty circuit"),
        |source, reason| {
            let line = text
                .lines()
                .position(|raw| {
                    raw.split_whitespace()
                        .next()
                        .is_some_and(|w| w.eq_ignore_ascii_case(source))
                })
                .unwrap()
                + 1;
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
    Ok(circuit)
}
