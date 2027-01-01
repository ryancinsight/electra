use super::{
    Cards, Circuit, ParseError,
    builder::Builder,
    control::{self, Requests},
    device::{Device, coupling, is_coupling},
    title::title,
    value::Unit,
};
use crate::names::Folded;
use std::collections::{HashMap, HashSet};

pub(super) fn parse(text: &str) -> Result<Circuit, ParseError> {
    let title = title(text);
    let deck = Cards::read(text, title.is_some())?;
    let mut builder = Builder::new();
    // Most lines but the title and `.end` are parts, and most parts come with no more than half a
    // node. Both tables grow if that is not enough.
    let lines = text.bytes().filter(|byte| *byte == b'\n').count();
    let parts = lines.saturating_sub(2);
    let mut nodes = HashMap::with_capacity(parts / 2);
    nodes.extend([(Folded("0"), 0), (Folded("gnd"), 0)]);
    let mut names = HashSet::with_capacity(parts);
    let mut ended = false;
    let mut requests = Requests::new();
    let mut fields = Vec::with_capacity(8);
    for (line, card) in deck.iter() {
        let err = |msg| ParseError::new(line, msg);
        if ended {
            return Err(ParseError::new(line, "unexpected content after .end"));
        }
        if requests.read(card, (line, card)).map_err(err)? {
            continue;
        }
        if card.eq_ignore_ascii_case(".end") {
            ended = true;
            continue;
        }
        super::split_brace_fields_into(card, &mut fields).map_err(err)?;
        let Some(&name) = fields.first() else {
            continue;
        };
        if !names.insert(Folded(name)) {
            return Err(ParseError::new(line, "duplicate element name"));
        }
        if is_coupling(name) {
            let (inductors, factor) = coupling(name, &fields[1..]).map_err(err)?;
            let factor = Unit::Gain
                .base_of(factor)
                .map_err(|e| err(format!("{name}: {e}")))?;
            builder.couple(["", name], inductors, factor).map_err(err)?;
            continue;
        }
        let card = Device::read(name, &fields[1..]).map_err(err)?;
        let value = match card.magnitude {
            super::device::Magnitude::Token(token) => card.unit.base_of(token).map_err(err)?,
            super::device::Magnitude::Spaced(num, unit_tok) => {
                card.unit.value_spaced(num, unit_tok).map_err(err)?
            }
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
    let eval_flat = |tok: &str, unit: super::value::Unit| {
        if super::value::strip_outer_braces(tok).is_some() {
            let expr = super::value::DimExpr::compile(tok, |name| {
                Err(format!("unknown local parameter {name}"))
            })?;
            let val = expr.eval(&[])?;
            val.into_unit(unit)?;
            Ok(val.value)
        } else {
            unit.number(tok)
        }
    };
    let tran = requests
        .transient_with(eval_flat)
        .map_err(|((line, _), message)| ParseError::new(line, message))?;
    drop((names, nodes));
    let mut circuit = builder.finish(
        tran.is_some(),
        || ParseError::new(1, "empty circuit"),
        |source, reason| {
            let named = |card: &str| {
                let name = card.split_whitespace().next();
                name.is_some_and(|name| name.eq_ignore_ascii_case(source))
            };
            let line = deck.iter().find(|(_, card)| named(card));
            let line = line.map_or(1, |(line, _)| line);
            ParseError::new(line, format!("{source}: {reason}"))
        },
    )?;
    if let Some((line, card)) = requests.dc_sweep() {
        circuit.sweep = Some(control::parse_card_with(&circuit, line, card, eval_flat)?);
    }
    circuit.tran = tran;
    circuit.control = requests.commands;
    circuit.measures = control::parse_measures(&requests.measures, |(_, card)| card, eval_flat)
        .map_err(|((line, _), message)| ParseError::new(line, message))?;
    circuit.title = title.map(Into::into);
    Ok(circuit)
}
