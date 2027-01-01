//! `.func name(arguments) {expression}`: functions that a deck defines, put in place where
//! expressions call them.
use super::error::ParseError;
use super::nonlinear::{Line, strip_directive};
use std::collections::HashMap;

/// Calls within calls.
const DEPTH: usize = 32;
/// Length of a card with all calls in place.
const LONGEST: usize = 1 << 16;

struct Function {
    arguments: Vec<String>,
    body: String,
}

/// Take the definitions out of `lines` and put their expressions in place of the calls.
pub(super) fn put(lines: Vec<Line>) -> Result<Vec<Line>, ParseError> {
    let mut functions = HashMap::new();
    let mut cards = Vec::with_capacity(lines.len());
    for line in lines {
        let Some(text) = strip_directive(&line.text, ".func") else {
            cards.push(line);
            continue;
        };
        let (name, function) = define(text).map_err(|error| line.origin.error(error))?;
        if functions.insert(name.clone(), function).is_some() {
            return Err(line
                .origin
                .error(format!(".func: '{name}' is defined twice")));
        }
    }
    if functions.is_empty() {
        return Ok(cards);
    }
    for line in &mut cards {
        let placed = card(&line.text, &functions);
        line.text = placed.map_err(|error| line.origin.error(error))?;
    }
    Ok(cards)
}

fn part_of_name(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_' || c == '$'
}

fn define(text: &str) -> Result<(String, Function), String> {
    let wrong = || {
        format!(
            ".func expects name(arguments) {{expression}}, got '{}'",
            text.trim()
        )
    };
    let (name, rest) = text.split_once('(').ok_or_else(wrong)?;
    let (arguments, body) = rest.split_once(')').ok_or_else(wrong)?;
    let name = name.trim().to_ascii_lowercase();
    let proper = |name: &str| {
        name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
            && name.chars().all(part_of_name)
    };
    let arguments = arguments.trim();
    let arguments: Vec<String> = match arguments {
        "" => Vec::new(),
        _ => arguments
            .split(',')
            .map(|name| name.trim().to_ascii_lowercase())
            .collect(),
    };
    if !proper(&name) || !arguments.iter().all(|name| proper(name)) {
        return Err(wrong());
    }
    if name == "v" || name == "i" {
        return Err(format!(".func: '{name}' is a voltage or a current"));
    }
    let body = body.trim();
    let body = body.strip_prefix('=').unwrap_or(body).trim();
    let inner = [('{', '}'), ('\'', '\'')]
        .into_iter()
        .find_map(|(open, close)| body.strip_prefix(open)?.strip_suffix(close));
    let body = inner.unwrap_or(body).trim();
    if body.is_empty() {
        return Err(wrong());
    }
    let body = format!("({body})");
    Ok((name, Function { arguments, body }))
}

/// Put the calls in the expressions of a card in place.
fn card(text: &str, functions: &HashMap<String, Function>) -> Result<String, String> {
    let whole =
        text.trim_start().starts_with(['B', 'b']) || strip_directive(text, ".param").is_some();
    if whole {
        return calls(text, functions, 0);
    }
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(open) = rest.find(['{', '\'']) {
        out.push_str(&rest[..open]);
        rest = &rest[open..];
        let mut depth = 0_usize;
        let quoted = rest.starts_with('\'');
        let end = rest.char_indices().find(|&(at, c)| match c {
            '\'' if quoted => at > 0,
            '{' if !quoted => {
                depth += 1;
                false
            }
            '}' if !quoted => {
                depth -= 1;
                depth == 0
            }
            _ => false,
        });
        // The reader of the card reports what is not closed.
        let end = end.map_or(rest.len(), |(at, _)| at + 1);
        out.push_str(&calls(&rest[..end], functions, 0)?);
        rest = &rest[end..];
    }
    out.push_str(rest);
    Ok(out)
}

/// Put all calls in an expression in place, and those that these bring.
fn calls(
    text: &str,
    functions: &HashMap<String, Function>,
    depth: usize,
) -> Result<String, String> {
    if depth > DEPTH {
        return Err(".func: a function calls itself, or calls are too deep".into());
    }
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(start) = rest.find(part_of_name) {
        out.push_str(&rest[..start]);
        rest = &rest[start..];
        let end = rest.find(|c| !part_of_name(c)).unwrap_or(rest.len());
        let (word, after) = rest.split_at(end);
        let function = functions.get(&word.to_ascii_lowercase());
        let called = after.trim_start().strip_prefix('(');
        if let (Some(function), Some(inside)) = (function, called) {
            let (given, after) = arguments(inside)
                .ok_or_else(|| format!("{word}: expected ')' behind the arguments"))?;
            if given.len() != function.arguments.len() {
                let count = function.arguments.len();
                return Err(format!(
                    "{word} expects {count} arguments, got {}",
                    given.len()
                ));
            }
            let placed = fill(function, &given);
            out.push_str(&calls(&placed, functions, depth + 1)?);
            rest = after;
        } else {
            out.push_str(word);
            rest = after;
        }
        if out.len() > LONGEST {
            return Err(".func: the expression becomes too long".into());
        }
    }
    out.push_str(rest);
    Ok(out)
}

/// The arguments before the closing parenthesis, and the text behind it.
fn arguments(text: &str) -> Option<(Vec<&str>, &str)> {
    let (mut depth, mut from) = (0_usize, 0);
    let mut found = Vec::new();
    for (at, c) in text.char_indices() {
        match c {
            '(' => depth += 1,
            ',' if depth == 0 => {
                found.push(text[from..at].trim());
                from = at + 1;
            }
            ')' if depth == 0 => {
                let last = text[from..at].trim();
                if !(found.is_empty() && last.is_empty()) {
                    found.push(last);
                }
                return Some((found, &text[at + 1..]));
            }
            ')' => depth -= 1,
            _ => {}
        }
    }
    None
}

/// The expression of a function with its arguments in place.
fn fill(function: &Function, given: &[&str]) -> String {
    let mut out = String::with_capacity(function.body.len());
    let mut rest = function.body.as_str();
    while let Some(start) = rest.find(part_of_name) {
        out.push_str(&rest[..start]);
        rest = &rest[start..];
        let end = rest.find(|c| !part_of_name(c)).unwrap_or(rest.len());
        let (word, after) = rest.split_at(end);
        let mut names = function.arguments.iter();
        match names.position(|name| name.eq_ignore_ascii_case(word)) {
            // A name can be a node, as in `V(n)`.
            Some(at) if given[at].chars().all(part_of_name) => out.push_str(given[at]),
            Some(at) => {
                out.push('(');
                out.push_str(given[at]);
                out.push(')');
            }
            None => out.push_str(word),
        }
        rest = after;
    }
    out.push_str(rest);
    out
}
