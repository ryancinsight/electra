//! Link device and parameter names to compact slots before instantiation.
use super::{
    declarations::{Block, Definitions},
    parameters::{Operand, ParamInit, identifier, parse_param_assignments},
    source::{Deck, Loc},
};
use crate::coupling::{Coupling, Factor, active};
use crate::names::Folded;
use crate::netlist::{
    FileError,
    device::{Device, Input, Magnitude, coupling, is_coupling},
    split_brace_fields_into,
    value::{Dim, DimValue, Unit},
    waveform::Waveform,
};
use std::{
    collections::{BTreeSet, HashMap, HashSet},
    ops::Range,
};

pub(super) enum Operation<'a> {
    Device {
        nodes: [usize; 2],
        unit: Unit,
        value: Operand,
        input: Input<usize, &'a str>,
        waveform: Option<Waveform>,
    },
    Coupling {
        inductors: Vec<&'a str>,
        factor: Operand,
    },
    Instance {
        target: usize,
        pins: Range<usize>,
        overrides: Range<usize>,
    },
}

pub(super) struct Card<'a> {
    pub name: &'a str,
    pub at: Loc,
    pub op: Operation<'a>,
}

/// Physical storage required by one expanded instance.
#[derive(Clone, Copy, Default)]
pub(super) struct Size {
    pub parts: usize,
    pub resistors: usize,
}

impl Size {
    pub fn checked_add(self, child: Self) -> Option<Self> {
        Some(Self {
            parts: self.parts.checked_add(child.parts)?,
            resistors: self.resistors.checked_add(child.resistors)?,
        })
    }
}

pub(super) struct Template<'a> {
    pub name: &'a str,
    pub nodes: Vec<&'a str>,
    pub param_dims: Vec<Dim>,
    pub param_inits: Vec<ParamInit>,
    pub eval_order: Vec<usize>,
    pub used_pins: Vec<bool>,
    pub size: Option<Size>,
    pub cards: Vec<Card<'a>>,
    pub pins: Vec<usize>,
    pub overrides: Vec<(usize, Operand)>,
}

struct NodeTable<'a> {
    names: Vec<&'a str>,
    ids: HashMap<Folded<'a>, usize>,
}

impl<'a> NodeTable<'a> {
    fn intern(&mut self, name: &'a str) -> Result<usize, String> {
        identifier(name)?;
        Ok(*self.ids.entry(Folded(name)).or_insert_with(|| {
            let i = self.names.len();
            self.names.push(name);
            i
        }))
    }
}

impl<'a> Template<'a> {
    pub fn compile(
        block: &Block<'a>,
        defs: &Definitions<'a>,
        deck: &'a Deck,
    ) -> Result<Self, FileError> {
        let mut nodes = NodeTable {
            names: vec!["0"],
            ids: HashMap::from([(Folded("0"), 0), (Folded("gnd"), 0)]),
        };
        for &pin in &block.pins {
            nodes.intern(pin).expect("validated formal pin");
        }
        let mut names = HashSet::new();
        let mut direct = Size::default();
        let mut template = Self {
            name: block.name,
            nodes: Vec::new(),
            param_dims: block.params.iter().map(|p| p.dim).collect(),
            param_inits: block.params.iter().map(|p| p.init.clone()).collect(),
            eval_order: block.eval_order.clone(),
            used_pins: vec![false; block.pins.len()],
            size: None,
            cards: Vec::with_capacity(block.cards.len()),
            pins: Vec::new(),
            overrides: Vec::new(),
        };
        let mut fields = Vec::with_capacity(8);
        for &span in &block.cards {
            let text = deck.text(span).trim();
            let first_end = text.find(char::is_whitespace).unwrap_or(text.len());
            let first = &text[..first_end];
            if first
                .as_bytes()
                .first()
                .is_some_and(|b| b.eq_ignore_ascii_case(&b'X'))
            {
                let name = first;
                let tail = &text[first_end..];
                let err =
                    |msg: String| deck.error(span.at, format!("{} / {name}: {msg}", block.name));
                identifier(name).map_err(err)?;
                if !names.insert(Folded(name)) {
                    return Err(err("duplicate element or instance name".into()));
                }
                let op = template.call(tail, block, defs, &mut nodes).map_err(err)?;
                template.cards.push(Card {
                    name,
                    at: span.at,
                    op,
                });
                continue;
            }
            split_brace_fields_into(text, &mut fields)
                .map_err(|msg| deck.error(span.at, format!("{}: {msg}", block.name)))?;
            let name = fields[0];
            let words = &fields[1..];
            let err = |msg: String| deck.error(span.at, format!("{} / {name}: {msg}", block.name));
            identifier(name).map_err(err)?;
            if !names.insert(Folded(name)) {
                return Err(err("duplicate element or instance name".into()));
            }
            let op = if is_coupling(name) {
                let (inductors, factor) = coupling(name, words).map_err(err)?;
                for inductor in inductors {
                    identifier(inductor).map_err(err)?;
                }
                Operation::Coupling {
                    inductors: inductors.to_vec(),
                    factor: Operand::bind_unit(factor, Unit::Gain, &block.params).map_err(err)?,
                }
            } else {
                let card = Device::read(name, words).map_err(err)?;
                let [a, b] = card.ports;
                let ports = [nodes.intern(a).map_err(err)?, nodes.intern(b).map_err(err)?];
                if ports[0] == ports[1] {
                    return Err(err("element endpoints must differ".into()));
                }
                let input = card
                    .input
                    .map(
                        |n| nodes.intern(n),
                        |b| {
                            identifier(b)?;
                            Ok(b)
                        },
                    )
                    .map_err(err)?;
                let value = match card.magnitude {
                    Magnitude::Token(token) => {
                        Operand::bind_unit(token, card.unit, &block.params).map_err(err)?
                    }
                    Magnitude::Spaced(num, unit_tok) => {
                        let v = card.unit.value_spaced(num, unit_tok).map_err(err)?;
                        Operand::Constant(DimValue::from_value(v))
                    }
                    Magnitude::Value(base) => {
                        Operand::Constant(DimValue::from_value(card.unit.base(base)))
                    }
                };
                direct.parts += 1;
                direct.resistors += usize::from(name.as_bytes()[0].eq_ignore_ascii_case(&b'R'));
                Operation::Device {
                    nodes: ports,
                    unit: card.unit,
                    input,
                    value,
                    waveform: card.waveform,
                }
            };
            template.cards.push(Card {
                name,
                at: span.at,
                op,
            });
        }
        // Validate every model, including definitions without an instance.
        let mut inductor_ids: HashMap<Folded<'a>, usize> = HashMap::new();
        for card in &template.cards {
            if matches!(card.op, Operation::Device { .. })
                && matches!(card.name.as_bytes()[0], b'L' | b'l')
            {
                let next = inductor_ids.len();
                inductor_ids.insert(Folded(card.name), next);
            }
        }
        let mut seen_pairs: HashSet<[usize; 2]> = HashSet::new();
        let mut const_couplings: Vec<(Coupling, Loc, &'a str)> = Vec::new();
        let mut param_edges: Vec<[usize; 2]> = Vec::new();

        for card in &template.cards {
            if let Operation::Coupling { inductors, factor } = &card.op {
                for &other in inductors {
                    if !inductor_ids.contains_key(&Folded(other)) {
                        return Err(deck.error(
                            card.at,
                            format!(
                                "{} / {}: {other} must name a local inductor to couple",
                                block.name, card.name
                            ),
                        ));
                    }
                }
                let const_factor = match factor {
                    Operand::Constant(v) => {
                        let Some(k) = Factor::new(crate::Dimensionless::from_base(v.value)) else {
                            return Err(deck.error(
                                card.at,
                                format!(
                                    "{} / {}: a coupling factor must lie from -1 to 1",
                                    block.name, card.name
                                ),
                            ));
                        };
                        Some(k)
                    }
                    Operand::Expr(_) | Operand::Parameter(_) => None,
                };
                for (at, &first) in inductors.iter().enumerate() {
                    for &second in &inductors[at + 1..] {
                        if first.eq_ignore_ascii_case(second) {
                            return Err(deck.error(
                                card.at,
                                format!(
                                    "{} / {}: {first} cannot couple to itself",
                                    block.name, card.name
                                ),
                            ));
                        }
                        let mut pair =
                            [inductor_ids[&Folded(first)], inductor_ids[&Folded(second)]];
                        pair.sort_unstable();
                        if !seen_pairs.insert(pair) {
                            return Err(deck.error(
                                card.at,
                                format!(
                                    "{} / {}: {first} and {second} are already coupled",
                                    block.name, card.name
                                ),
                            ));
                        }
                        if let Some(k) = const_factor {
                            let c = Coupling {
                                parts: pair,
                                factor: k,
                            };
                            const_couplings.push((c, card.at, card.name));
                        } else {
                            param_edges.push(pair);
                        }
                    }
                }
                // A single constant K card over 3+ inductors defines a complete clique principal
                // submatrix, so its passivity is determined regardless of other parameterized edges.
                if const_factor.is_some_and(|k| !k.passive_card(inductors.len())) {
                    return Err(deck.error(
                        card.at,
                        format!(
                            "{} / {}: the coupling factors of these inductors would let them give energy without end",
                            block.name, card.name
                        ),
                    ));
                }
            }
            if let Operation::Device {
                input: Input::Branch(sense),
                ..
            } = card.op
                && (!matches!(
                    sense.as_bytes()[0].to_ascii_uppercase(),
                    b'V' | b'E' | b'H' | b'L'
                ) || !names.contains(&Folded(sense)))
            {
                return Err(deck.error(
                    card.at,
                    format!(
                        "{} / {}: controlling branch {sense} must name a local voltage source (V, E or H) or an inductor",
                        block.name, card.name
                    ),
                ));
            }
        }
        // Check passivity on every fully-constant connected component, plus every fully-determined
        // constant principal submatrix inside a parameterized component (induced on constant-only
        // windings plus at most one parameterized-edge vertex, or any all-constant triangle).
        if !const_couplings.is_empty() {
            let active_error = |first: usize| {
                let (_, at, cname) = const_couplings
                    .iter()
                    .rev()
                    .find(|(c, _, _)| c.parts.contains(&first))
                    .expect("an active constant coupling exists");
                deck.error(
                    *at,
                    format!(
                        "{} / {cname}: the coupling factors of these inductors would let them give energy without end",
                        block.name
                    ),
                )
            };
            let n = inductor_ids.len();
            let mut parent: Vec<usize> = (0..n).collect();
            let find = |parent: &mut [usize], mut x: usize| {
                while parent[x] != x {
                    parent[x] = parent[parent[x]];
                    x = parent[x];
                }
                x
            };
            for &[a, b] in &seen_pairs {
                let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
                parent[ra.max(rb)] = ra.min(rb);
            }
            let mut param_roots: HashSet<usize> = HashSet::new();
            for &[a, _] in &param_edges {
                param_roots.insert(find(&mut parent, a));
            }
            let fully_const: Vec<Coupling> = const_couplings
                .iter()
                .filter(|(c, _, _)| !param_roots.contains(&find(&mut parent, c.parts[0])))
                .map(|(c, _, _)| *c)
                .collect();
            if let Some(first) = active(&fully_const) {
                return Err(active_error(first));
            }
            if !param_edges.is_empty() {
                let mut param_verts: BTreeSet<usize> = BTreeSet::new();
                for &[a, b] in &param_edges {
                    param_verts.insert(a);
                    param_verts.insert(b);
                }
                // Any subset with at most one vertex from `param_verts` contains no parameterized
                // edges, so its principal submatrix is fully determined regardless of parameters.
                for &v in &param_verts {
                    let sub: Vec<Coupling> = const_couplings
                        .iter()
                        .filter(|(c, _, _)| {
                            let ok = |u: usize| !param_verts.contains(&u) || u == v;
                            ok(c.parts[0]) && ok(c.parts[1])
                        })
                        .map(|(c, _, _)| *c)
                        .collect();
                    if sub.len() >= 2
                        && let Some(first) = active(&sub)
                    {
                        return Err(active_error(first));
                    }
                }
                // Also check complete constant 3-cliques whose vertices all touch parameterized edges.
                let edge_map: HashMap<[usize; 2], Coupling> = const_couplings
                    .iter()
                    .map(|(c, _, _)| (c.parts, *c))
                    .collect();
                let mut const_verts: BTreeSet<usize> = BTreeSet::new();
                for (c, _, _) in &const_couplings {
                    const_verts.insert(c.parts[0]);
                    const_verts.insert(c.parts[1]);
                }
                for (c_ab, _, _) in &const_couplings {
                    let [a, b] = c_ab.parts;
                    for &c in const_verts.range((b + 1)..) {
                        if let (Some(&c_ac), Some(&c_bc)) =
                            (edge_map.get(&[a, c]), edge_map.get(&[b, c]))
                            && let Some(first) = active(&[*c_ab, c_ac, c_bc])
                        {
                            return Err(active_error(first));
                        }
                    }
                }
            }
        }
        template.nodes = nodes.names;
        template.size = Some(direct);
        Ok(template)
    }

    fn call(
        &mut self,
        tail: &'a str,
        parent: &Block<'a>,
        defs: &Definitions<'a>,
        nodes: &mut NodeTable<'a>,
    ) -> Result<Operation<'a>, String> {
        let mut pos_tokens: Vec<&'a str> = Vec::new();
        let mut rest = tail.trim_start();
        let mut override_str = "";
        while !rest.is_empty() {
            let tok_end = rest.find(char::is_whitespace).unwrap_or(rest.len());
            let tok = &rest[..tok_end];
            let after = rest[tok_end..].trim_start();
            if tok.len() >= 7 && tok[..7].eq_ignore_ascii_case("params:") {
                override_str = if tok.len() == 7 { after } else { &rest[7..] };
                break;
            }
            if tok.contains('=') || after.starts_with('=') {
                override_str = rest;
                break;
            }
            pos_tokens.push(tok);
            rest = after;
        }
        let positional = pos_tokens.len();
        let model = positional
            .checked_sub(1)
            .and_then(|i| pos_tokens.get(i).copied())
            .ok_or("missing instance model")?;
        let target = *defs
            .ids
            .get(&Folded(model))
            .ok_or_else(|| format!("unknown subcircuit {model}"))?;
        let child = &defs.blocks[target];
        if positional - 1 != child.pins.len() {
            return Err(format!(
                "{model} expects {} pins, got {}",
                child.pins.len(),
                positional - 1
            ));
        }
        let start = self.pins.len();
        for &w in &pos_tokens[..positional - 1] {
            self.pins.push(nodes.intern(w)?);
        }
        let pins = start..self.pins.len();
        let start = self.overrides.len();
        if !override_str.is_empty() {
            let pairs = parse_param_assignments(override_str)?;
            for (key, val) in pairs {
                let slot = child.params[..child.formals]
                    .iter()
                    .position(|p| p.name.eq_ignore_ascii_case(key))
                    .ok_or_else(|| format!("{model} has no formal parameter {key}"))?;
                if self.overrides[start..].iter().any(|(s, _)| *s == slot) {
                    return Err(format!("duplicate override {key}"));
                }
                let want_dim = child.params[slot].dim;
                let operand = Operand::bind_dim(val, want_dim, None, &parent.params)
                    .map_err(|e| format!("{model}.{key}: {e}"))?;
                self.overrides.push((slot, operand));
            }
        }
        Ok(Operation::Instance {
            target,
            pins,
            overrides: start..self.overrides.len(),
        })
    }
}
