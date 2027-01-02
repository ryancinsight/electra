use super::{
    parameters::{
        CompiledParam, Operand, ParamInit, RawParameter, compile_block_params, declare_raw,
        identifier, parse_param_assignments,
    },
    source::{Deck, Loc, Span},
};
use crate::{
    TranMeasure, TranSpec,
    names::Folded,
    netlist::{
        FileError,
        control::{self, Requests},
        value::{Dim, DimValue},
    },
};
use std::collections::HashMap;

pub(super) struct Block<'a> {
    pub name: &'a str,
    pub pins: Vec<&'a str>,
    pub raw_params: Vec<RawParameter<'a>>,
    pub params: Vec<CompiledParam<'a>>,
    pub eval_order: Vec<usize>,
    pub formals: usize,
    pub cards: Vec<Span>,
}

impl<'a> Block<'a> {
    fn new(name: &'a str) -> Self {
        Self {
            name,
            pins: Vec::new(),
            raw_params: Vec::new(),
            params: Vec::new(),
            eval_order: Vec::new(),
            formals: 0,
            cards: Vec::new(),
        }
    }

    fn header(body: &'a str, at: Loc) -> Result<Self, String> {
        let mut rest = body.trim_start();
        let next_word = |s: &mut &'a str| -> Option<&'a str> {
            *s = s.trim_start();
            if s.is_empty() {
                return None;
            }
            let end = s.find(char::is_whitespace).unwrap_or(s.len());
            let word = &s[..end];
            *s = &s[end..];
            Some(word)
        };
        let name = next_word(&mut rest).ok_or("missing .subckt name")?;
        identifier(name)?;
        let mut block = Self::new(name);
        while !rest.trim_start().is_empty() {
            rest = rest.trim_start();
            let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
            let word = &rest[..end];
            let after = rest[end..].trim_start();
            if word
                .get(..7)
                .is_some_and(|head| head.eq_ignore_ascii_case("params:"))
            {
                let tail = if word.len() == 7 {
                    after.trim()
                } else {
                    rest[7..].trim()
                };
                if !tail.is_empty() {
                    for (key, val) in parse_param_assignments(tail)? {
                        declare_raw(&mut block.raw_params, key, val, at)?;
                    }
                }
                break;
            }
            if word.contains('=') || after.starts_with('=') {
                let tail = rest.trim();
                if !tail.is_empty() {
                    for (key, val) in parse_param_assignments(tail)? {
                        declare_raw(&mut block.raw_params, key, val, at)?;
                    }
                }
                break;
            }
            rest = after;
            identifier(word)?;
            if word == "0"
                || word.eq_ignore_ascii_case("gnd")
                || block.pins.iter().any(|p| p.eq_ignore_ascii_case(word))
            {
                return Err(format!("{name}: duplicate or ground formal pin {word}"));
            }
            block.pins.push(word);
        }
        block.formals = block.raw_params.len();
        Ok(block)
    }
}

pub(super) struct Definitions<'a> {
    pub blocks: Vec<Block<'a>>,
    pub ids: HashMap<Folded<'a>, usize>,
    pub sweep: Option<Span>,
    pub tran: Option<TranSpec>,
    pub measures: Vec<TranMeasure>,
    pub control: Vec<control::ControlCommand>,
    pub root_env: Vec<DimValue>,
}

impl<'a> Definitions<'a> {
    pub fn eval_root(&self, tok: &str, unit: super::super::value::Unit) -> Result<f64, String> {
        let op = Operand::bind_unit(tok, unit, &self.blocks[0].params)?;
        Ok(op.eval_dim(&self.root_env)?.value)
    }

    pub fn read(deck: &'a Deck, cards: Vec<Span>) -> Result<Self, FileError> {
        let mut d = Self {
            blocks: vec![Block::new("<root>")],
            ids: HashMap::new(),
            sweep: None,
            tran: None,
            measures: Vec::new(),
            control: Vec::new(),
            root_env: Vec::new(),
        };
        let mut scope = 0;
        let mut requests = Requests::new();
        for span in cards {
            let card = deck.text(span);
            let err = |msg: String| deck.error(span.at, msg);
            if requests.read(card, span).map_err(err)? {
                if scope != 0 {
                    return Err(err(format!("{card}: an analysis requires root scope")));
                }
                continue;
            }
            let first = card.split_whitespace().next();
            let Some(word) = first else { continue };
            if word.eq_ignore_ascii_case(".subckt") {
                let b = Block::header(&card[word.len()..], span.at).map_err(err)?;
                scope = d.blocks.len();
                if d.ids.insert(Folded(b.name), scope).is_some() {
                    return Err(err(format!("duplicate subcircuit {}", b.name)));
                }
                d.blocks.push(b);
            } else if word.eq_ignore_ascii_case(".ends") {
                let mut words = card.split_whitespace().skip(1);
                if words
                    .next()
                    .is_some_and(|name| !name.eq_ignore_ascii_case(d.blocks[scope].name))
                    || words.next().is_some()
                {
                    return Err(err(format!("expected .ends {}", d.blocks[scope].name)));
                }
                scope = 0;
            } else if word.eq_ignore_ascii_case(".param") {
                let body = card[word.len()..].trim();
                let pairs = parse_param_assignments(body).map_err(err)?;
                for (name, raw) in pairs {
                    declare_raw(&mut d.blocks[scope].raw_params, name, raw, span.at)
                        .map_err(err)?;
                }
            } else {
                d.blocks[scope].cards.push(span);
            }
        }
        for block in &mut d.blocks {
            let (params, eval_order) = compile_block_params(&block.raw_params, deck)?;
            block.params = params;
            block.eval_order = eval_order;
        }
        d.sweep = requests.dc_sweep();
        let root = &d.blocks[0];
        let mut root_env = vec![
            DimValue {
                value: 0.0,
                dim: Dim::DIMENSIONLESS,
            };
            root.params.len()
        ];
        for &idx in &root.eval_order {
            root_env[idx] = match &root.params[idx].init {
                ParamInit::Const(v) => *v,
                ParamInit::Expr(expr) => expr
                    .eval(&root_env)
                    .map_err(|msg| deck.error(root.raw_params[idx].at, msg))?,
            };
        }
        d.root_env = root_env;
        d.tran = requests
            .transient_with(|tok, unit| d.eval_root(tok, unit))
            .map_err(|(span, message)| deck.error(span.at, message))?;
        d.control = requests.commands;
        d.measures = control::parse_measures(
            &requests.measures,
            |span| deck.text(span),
            |tok, unit| d.eval_root(tok, unit),
        )
        .map_err(|(span, message)| deck.error(span.at, message))?;
        Ok(d)
    }
}
