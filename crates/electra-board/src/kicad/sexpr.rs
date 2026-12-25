//! Expressions of KiCad files, borrowed from the text, and the values that they hold.
use crate::geom::{Nm, Point};
use std::io::{Error, ErrorKind, Result};

pub(super) fn invalid(reason: &str) -> Error {
    Error::new(ErrorKind::InvalidData, reason)
}

pub(super) fn next<'a>(tail: &mut &'a str) -> Result<Option<&'a str>> {
    let source = tail.trim_start_matches(|c: char| c.is_ascii_whitespace());
    if source.is_empty() {
        *tail = source;
        return Ok(None);
    }
    let bytes = source.as_bytes();
    let mut i = 0;
    let mut depth = 0usize;
    loop {
        match bytes[i] {
            b'(' => {
                depth += 1;
                i += 1;
            }
            b')' => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unexpected closing parenthesis"))?;
                i += 1;
            }
            b'"' => {
                i += 1;
                loop {
                    match bytes.get(i) {
                        Some(b'\\') => i += 2,
                        Some(b'"') => {
                            i += 1;
                            break;
                        }
                        Some(_) => i += 1,
                        None => return Err(invalid("unterminated string")),
                    }
                }
            }
            b if b.is_ascii_whitespace() => i += 1,
            _ => {
                i += 1;
                while i < bytes.len()
                    && !bytes[i].is_ascii_whitespace()
                    && !b"()\"".contains(&bytes[i])
                {
                    i += 1;
                }
            }
        }
        if depth == 0 {
            break;
        }
        if i >= bytes.len() {
            return Err(invalid("unterminated expression"));
        }
    }
    *tail = &source[i..];
    Ok(Some(&source[..i]))
}

pub(super) fn split(expr: &str) -> Result<(&str, &str)> {
    let mut inner = expr
        .strip_prefix('(')
        .and_then(|v| v.strip_suffix(')'))
        .ok_or_else(|| invalid("expected list"))?;
    let tag = next(&mut inner)?.ok_or_else(|| invalid("missing list tag"))?;
    Ok((tag, inner))
}

/// Visit the lists inside a body.
pub(super) fn lists<'a>(
    mut body: &'a str,
    mut visit: impl FnMut(&'a str, &'a str) -> Result<()>,
) -> Result<()> {
    while let Some(node) = next(&mut body)? {
        if node.starts_with('(') {
            let (tag, inner) = split(node)?;
            visit(tag, inner)?;
        }
    }
    Ok(())
}

pub(super) fn unquote(token: &str) -> String {
    let inner = token.strip_prefix('"').and_then(|s| s.strip_suffix('"'));
    let Some(inner) = inner else {
        return token.into();
    };
    let mut out = String::with_capacity(inner.len());
    let mut chars = inner.chars();
    while let Some(c) = chars.next() {
        out.push(match c {
            '\\' => match chars.next() {
                Some('n') => '\n',
                Some('t') => '\t',
                Some('r') => '\r',
                Some(other) => other,
                None => break,
            },
            c => c,
        });
    }
    out
}

/// The text as a quoted string of a file.
pub(super) fn quote(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    out.push('"');
    for c in text.chars() {
        match c {
            '"' | '\\' => out.extend(['\\', c]),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Next word or string.
pub(super) fn text(body: &mut &str, what: &str) -> Result<String> {
    let token = next(body)?.filter(|token| !token.starts_with('('));
    token
        .map(unquote)
        .ok_or_else(|| invalid(&format!("expected {what}")))
}

/// Next number, below a kilometre in size where it is a length.
pub(super) fn real(body: &mut &str) -> Result<f64> {
    let token = next(body)?.ok_or_else(|| invalid("expected a number"))?;
    token
        .parse()
        .ok()
        .filter(|value: &f64| value.is_finite() && value.abs() < 1e6)
        .ok_or_else(|| invalid(&format!("invalid number '{token}'")))
}

pub(super) fn length(body: &mut &str) -> Result<Nm> {
    real(body).map(Nm::from_mm)
}

pub(super) fn point(body: &mut &str) -> Result<Point> {
    Ok(Point::new(length(body)?, length(body)?))
}

/// Position with an angle in degrees, which is zero if the file states none.
pub(super) fn placement(mut body: &str) -> Result<(Point, f64)> {
    let point = point(&mut body)?;
    let mut rest = body;
    let angle = match next(&mut rest)? {
        Some(token) if token != "unlocked" => real(&mut body)?,
        _ => 0.,
    };
    Ok((point, angle))
}
