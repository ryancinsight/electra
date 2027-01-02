//! `.if (condition)`, `.elseif (condition)`, `.else` and `.endif`: cards that a deck has only for
//! some values of its parameters.
use super::error::ParseError;
use super::expr::{Definitions, Params, definitions};
use super::nonlinear::{Line, Origin, strip_directive};
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Word {
    If,
    ElseIf,
    Else,
    EndIf,
}

/// The word of a conditional and its condition, which can follow without a space.
fn word(card: &str) -> Option<(Word, &str)> {
    let rest = card.strip_prefix('.')?;
    let end = rest.find(|c: char| !c.is_ascii_alphabetic());
    let (name, rest) = rest.split_at(end.unwrap_or(rest.len()));
    let words = [
        ("if", Word::If),
        ("elseif", Word::ElseIf),
        ("else", Word::Else),
        ("endif", Word::EndIf),
    ];
    let found = words
        .iter()
        .find(|(word, _)| name.eq_ignore_ascii_case(word))?;
    Some((found.1, rest.trim()))
}

/// Whether a card starts a conditional.
pub(super) fn starts(card: &str) -> bool {
    matches!(word(card), Some((Word::If, _)))
}

/// Whether a card ends one.
pub(super) fn ends(card: &str) -> bool {
    matches!(word(card), Some((Word::EndIf, _)))
}

/// Whether a card belongs to a conditional and to nothing else.
pub(super) fn belongs(card: &str) -> bool {
    word(card).is_some()
}

/// A conditional whose end was not read yet.
struct Open<'l> {
    origin: &'l Origin,
    /// Whether the cards around it are in the deck.
    around: bool,
    /// Whether those of the present branch are.
    inside: bool,
    /// Whether a branch was chosen.
    chosen: bool,
    last: bool,
}

/// Values for the conditions of one scope.
pub(super) struct Known<'a> {
    pub outer: Option<&'a Params<'a>>,
    pub given: &'a HashMap<String, f64>,
    /// Defaults in the header of a subcircuit.
    pub defaults: &'a [(String, String)],
}

impl Known<'_> {
    fn holds(&self, found: &Found, condition: &str) -> Result<bool, String> {
        let own = found.iter().flat_map(|(_, definitions)| definitions);
        let entries: Vec<_> = self.defaults.iter().chain(own).cloned().collect();
        let value = Params::single(self.outer, self.given.clone(), &entries, condition)?;
        Ok(value != 0.)
    }
}

/// Parameters of the cards in the deck, each with the place of its card and in this order.
type Found = Vec<(usize, Definitions)>;

/// The lines of a scope without the branches whose condition does not hold. Bodies of subcircuits
/// stay as they are, since their conditions depend on the instance.
///
/// A condition can use all parameters that stand outside of conditionals, and those of branches
/// chosen before.
pub(super) fn choose(lines: &[Line], known: &Known<'_>) -> Result<Vec<Line>, ParseError> {
    let mut found = Found::new();
    let (mut depth, mut nested) = (0_usize, 0_usize);
    for (at, line) in lines.iter().enumerate() {
        nested = body(nested, line);
        if nested > 0 {
            continue;
        }
        depth =
            (depth + usize::from(starts(&line.text))).saturating_sub(usize::from(ends(&line.text)));
        if depth == 0 {
            found.extend(parameters(at, line)?);
        }
    }
    let mut out = Vec::with_capacity(lines.len());
    let mut open: Vec<Open<'_>> = Vec::new();
    let mut read = Vec::new();
    nested = 0;
    for (at, line) in lines.iter().enumerate() {
        let error = |message: &str| line.origin.error(message);
        let before = nested;
        nested = body(nested, line);
        let word = if before.max(nested) == 0 {
            word(&line.text)
        } else {
            None
        };
        let Some((word, condition)) = word else {
            if open.last().is_none_or(|open| open.inside) {
                if before.max(nested) == 0
                    && !open.is_empty()
                    && let Some(own) = parameters(at, line)?
                {
                    let place = found.partition_point(|(known, _)| *known < at);
                    found.insert(place, own);
                }
                out.push(line.clone());
            }
            continue;
        };
        let conditional = matches!(word, Word::If | Word::ElseIf);
        if conditional && condition.is_empty() {
            return Err(error("a condition is missing"));
        }
        if !conditional && !condition.is_empty() {
            return Err(error("nothing can follow .else and .endif"));
        }
        if word == Word::If {
            let around = open.last().is_none_or(|open| open.inside);
            open.push(Open {
                origin: &line.origin,
                around,
                inside: false,
                chosen: false,
                last: false,
            });
        }
        let Some(top) = open.last_mut() else {
            return Err(error("there is no .if before"));
        };
        if word == Word::EndIf {
            open.pop();
            continue;
        }
        if top.last {
            return Err(error("only .endif can follow .else"));
        }
        top.last = word == Word::Else;
        top.inside = top.around && !top.chosen;
        if top.inside && conditional {
            let holds = known.holds(&found, condition);
            top.inside = holds.map_err(|message| line.origin.error(message))?;
            read.push((line, condition, top.inside));
        }
        top.chosen |= top.inside;
    }
    if let Some(open) = open.last() {
        return Err(open.origin.error("unterminated .if"));
    }
    for (line, condition, held) in read {
        let holds = known.holds(&found, condition);
        if holds.map_err(|message| line.origin.error(message))? != held {
            let message = "a .param card in a branch changes the value of this condition";
            return Err(line.origin.error(message));
        }
    }
    Ok(out)
}

/// Number of subcircuits around the lines after this one.
fn body(nested: usize, line: &Line) -> usize {
    if strip_directive(&line.text, ".subckt").is_some() {
        nested + 1
    } else if strip_directive(&line.text, ".ends").is_some() {
        nested.saturating_sub(1)
    } else {
        nested
    }
}

fn parameters(at: usize, line: &Line) -> Result<Option<(usize, Definitions)>, ParseError> {
    let Some(rest) = strip_directive(&line.text, ".param") else {
        return Ok(None);
    };
    let found = definitions(rest).map_err(|message| line.origin.error(message))?;
    Ok(Some((at, found)))
}
