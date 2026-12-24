use super::{Circuit, ParseError, builder::Builder, control, device::Device, title::title};
use crate::names::Folded;
use std::collections::{HashMap, HashSet};

pub(super) fn parse(text: &str) -> Result<Circuit, ParseError> {
    let mut builder = Builder::new();
    let mut nodes = HashMap::from([(Folded("0"), 0)]);
    // The shortest card has eight characters.
    let cards = text.lines().count().min(text.len() / 8 + 1);
    let mut names = HashSet::with_capacity(cards);
    let mut ended = false;
    let mut directive = None;
    let title = title(text);
    for (line, raw) in text.lines().enumerate().skip(usize::from(title.is_some())) {
        let line = line + 1;
        let mut fields = raw.split_whitespace();
        let Some(name) = fields.next() else { continue };
        if name.starts_with('*') {
            continue;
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
        if !names.insert(Folded(name)) {
            return Err(ParseError::new(line, "duplicate element name"));
        }
        let err = |msg| ParseError::new(line, msg);
        let card = Device::read(name, fields).map_err(err)?;
        let value = card.unit.value(card.magnitude).map_err(err)?;
        let mut intern = |label| {
            *nodes
                .entry(Folded(label))
                .or_insert_with(|| builder.node("", label))
        };
        let [a, b] = card.ports.map(&mut intern);
        let input = card.input.map(|n| Ok(intern(n)), Ok).map_err(err)?;
        builder.emit(["", name], a, b, input, value).map_err(err)?;
    }
    drop((names, nodes));
    let mut circuit = builder.finish(
        || ParseError::new(1, "empty circuit"),
        |source, reason| {
            let skipped = usize::from(title.is_some());
            let line = text
                .lines()
                .skip(skipped)
                .position(|raw| {
                    raw.split_whitespace()
                        .next()
                        .is_some_and(|w| w.eq_ignore_ascii_case(source))
                })
                .unwrap()
                + skipped
                + 1;
            ParseError::new(line, format!("{source}: {reason}"))
        },
    )?;
    if let Some((line, card)) = directive {
        circuit.sweep = Some(control::parse_card(&circuit, line, card)?);
    }
    circuit.title = title.map(Into::into);
    Ok(circuit)
}
