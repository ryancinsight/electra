use super::{AcDeck, ParseError};
use crate::{
    names::Folded,
    netlist::{
        number::magnitude,
        title::{hint, title},
        value::Unit,
    },
};
use electra_ac::{
    Capacitance, ElectricPotential, ElectricalImpedance, Inductance,
    nodal::{PassiveBranch, PassiveElement},
};
use std::collections::{HashMap, HashSet};

/// Parse flat R/C/L cards and ground-referenced `Vname p n [DC value] AC magnitude
/// [degrees]` sources. The DC value has no effect. The first line can be a title, by the
/// rule of [`Circuit::title`](crate::Circuit::title). Node and element names are ASCII case-insensitive. Values accept
/// the same SI scale factors as DC decks. Frequency is supplied at assembly.
pub fn parse_ac(text: &str) -> Result<AcDeck, ParseError> {
    parse(text).map_err(|e| hint(e, text))
}

fn parse(text: &str) -> Result<AcDeck, ParseError> {
    let mut ids = HashMap::from([(Folded("0"), 0)]);
    let mut devices = HashSet::new();
    let title = title(text);
    let mut deck = AcDeck {
        title: title.map(Into::into),
        names: vec!["0".into()],
        boundary: vec![Some(ElectricPotential::default())],
        branches: Vec::new(),
    };
    let mut ended = false;
    for (index, raw) in text.lines().enumerate().skip(usize::from(title.is_some())) {
        let line = index + 1;
        let error = |s| ParseError::new(line, s);
        let mut fields = raw.split_whitespace();
        let Some(name) = fields.next() else { continue };
        if name.starts_with('*') {
            continue;
        }
        if ended {
            return Err(error("unexpected content after .end"));
        }
        if name.eq_ignore_ascii_case(".end") && fields.clone().next().is_none() {
            ended = true;
            continue;
        }
        let kind = name.as_bytes()[0].to_ascii_uppercase();
        if !matches!(kind, b'R' | b'C' | b'L' | b'V') {
            return Err(error(
                "expected R, C, L, ground-referenced AC voltage source or .end",
            ));
        }
        if !devices.insert(Folded(name)) {
            return Err(error("duplicate element name"));
        }
        let mut node = || {
            let label = fields.next().ok_or_else(|| error("missing endpoint"))?;
            let id = *ids.entry(Folded(label)).or_insert_with(|| {
                let id = deck.names.len();
                deck.names.push(label.to_owned());
                deck.boundary.push(None);
                id
            });
            Ok::<_, ParseError>(id)
        };
        let (a, b) = (node()?, node()?);
        if kind == b'V' {
            super::source::prescribe(a, b, fields, line, &mut deck.boundary)?;
            continue;
        }
        let token = fields.next();
        let x = match (kind, token) {
            (b'R', Some(token)) => Unit::Ohm
                .number(token)
                .map_err(|e| ParseError::new(line, e))?,
            (b'C', Some(token)) => Unit::Farad
                .number(token)
                .map_err(|e| ParseError::new(line, e))?,
            (b'L', Some(token)) => Unit::Henry
                .number(token)
                .map_err(|e| ParseError::new(line, e))?,
            _ => value(token, line)?,
        };
        let element = match kind {
            b'R' => PassiveElement::resistor(ElectricalImpedance::from_base(x)),
            b'C' => PassiveElement::capacitor(Capacitance::from_base(x)),
            _ => PassiveElement::inductor(Inductance::from_base(x)),
        }
        .map_err(|e| ParseError::new(line, e.to_string()))?;
        deck.branches
            .push((line, PassiveBranch::new(a, b, element)));
        if fields.next().is_some() {
            return Err(error("unexpected trailing field"));
        }
    }
    if deck.branches.is_empty() {
        return Err(ParseError::new(1, "AC deck requires a passive branch"));
    }
    Ok(deck)
}

fn value(token: Option<&str>, line: usize) -> Result<f64, ParseError> {
    token
        .and_then(magnitude)
        .ok_or_else(|| ParseError::new(line, "invalid or missing numeric value"))
}
