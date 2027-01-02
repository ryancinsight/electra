//! Read linear DC decks and elaborate typed, hierarchical designs.
pub(crate) mod ac;
pub(crate) mod behavioral;
mod builder;
mod conditions;
pub(crate) use builder::sense;
mod control;
mod controlled;
mod device;
mod error;
pub(crate) mod expr;
mod flat;
mod functions;
mod hierarchy;
mod model;
mod nonlinear;
pub(crate) mod number;
mod passive;
mod script;
mod title;
mod value;
pub(crate) mod waveform;

use crate::Circuit;
pub use behavioral::{BehavioralExpr, BehavioralSource};
pub use control::ControlCommand;
pub use error::{FileError, ParseError};
pub(crate) use nonlinear::Overrides;
pub use nonlinear::{
    NonlinearDeck, OwnedAcPoint, OwnedNonlinearPoint, file_looks_nonlinear, looks_nonlinear,
    parse_nonlinear, parse_nonlinear_file,
};
pub use script::{
    ControlError, ControlOptions, ControlPrint, ControlReport, ControlScript, DcControlPoint,
    PrintedData, run_control, run_control_with,
};
use std::{fs, path::Path};

/// Split a deck card into whitespace-separated fields while keeping `{...}` brace
/// expressions (such as `{R1 + R2}` or `r={2 * R1}`) intact as single fields, reusing `out`.
pub(super) fn split_brace_fields_into<'a>(
    card: &'a str,
    out: &mut Vec<&'a str>,
) -> Result<(), String> {
    out.clear();
    if !card.contains('{') {
        out.extend(card.split_whitespace());
        return Ok(());
    }
    let bytes = card.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let start = i;
        let mut depth = 0usize;
        while i < bytes.len() {
            match bytes[i] {
                b'{' => depth += 1,
                b'}' => {
                    if depth == 0 {
                        return Err("unexpected '}' in card".into());
                    }
                    depth -= 1;
                }
                b if b.is_ascii_whitespace() && depth == 0 => break,
                _ => {}
            }
            i += 1;
        }
        if depth != 0 {
            return Err("unterminated '{' in card".into());
        }
        out.push(&card[start..i]);
    }
    Ok(())
}

/// Check whether `text` contains any SPICE `+` continuation lines.
pub(super) fn has_continuations(text: &str) -> bool {
    text.as_bytes().contains(&b'+') && text.lines().any(|raw| raw.trim_start().starts_with('+'))
}

/// `(first_line_1based, start_byte, end_byte)` of a joined logical line.
pub(super) type LogicalSpan = (usize, usize, usize);

/// A line without the space around it and without a comment that begins with `;`, or with
/// `$` between spaces. Neither begins one inside single or double quotes.
pub(super) fn code(line: &str) -> &str {
    if !line.bytes().any(|byte| matches!(byte, b';' | b'$')) {
        return line.trim();
    }
    let mut quote: Option<char> = None;
    let mut before = ' ';
    for (at, c) in line.char_indices() {
        match quote {
            Some(q) if c == q => quote = None,
            Some(_) => {}
            None if c == '"' || (c == '\'' && !before.is_ascii_alphanumeric()) => {
                quote = Some(c);
            }
            None => {
                let dollar = c == '$' && before.is_whitespace() && {
                    let after = line[at + 1..].chars().next();
                    after.is_none_or(char::is_whitespace)
                };
                if c == ';' || dollar {
                    return line[..at].trim();
                }
            }
        }
        before = c;
    }
    line.trim()
}

/// Join SPICE `+` continuation lines into a contiguous buffer and return
/// `(joined, spans)` where each span is `(first_line_1based, start_byte, end_byte)`.
///
/// Blank lines and `*` comment lines are skipped so a `+` continuation cannot
/// attach to a title or comment; a `+` with no preceding card fails closed on
/// its physical line.
pub(super) fn join_continuations(
    text: &str,
    skip_first_title: bool,
) -> Result<(String, Vec<LogicalSpan>), ParseError> {
    let mut joined = String::with_capacity(text.len());
    let mut spans: Vec<(usize, usize, usize)> = Vec::new();
    for (index, raw) in text.lines().enumerate() {
        let line = index + 1;
        if skip_first_title && line == 1 {
            continue;
        }
        let trimmed = code(raw);
        if trimmed.is_empty() || trimmed.starts_with('*') {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('+') {
            let Some((_, _, end)) = spans.last_mut() else {
                return Err(ParseError::new(
                    line,
                    "continuation line without a preceding card",
                ));
            };
            let rest = rest.trim();
            if !rest.is_empty() {
                joined.push(' ');
                joined.push_str(rest);
                *end = joined.len();
            }
        } else {
            let start = joined.len();
            joined.push_str(trimmed);
            let end = joined.len();
            spans.push((line, start, end));
        }
    }
    Ok((joined, spans))
}

/// Cards of a flat deck with the numbers of their first lines. Comments are left out, and
/// so is the title.
pub(super) struct Cards<'t> {
    text: &'t str,
    first: usize,
    /// Copy of the text for a deck with continuation lines.
    joined: Option<(String, Vec<LogicalSpan>)>,
}

impl<'t> Cards<'t> {
    pub fn read(text: &'t str, titled: bool) -> Result<Self, ParseError> {
        let joined = has_continuations(text).then(|| join_continuations(text, titled));
        Ok(Self {
            text,
            first: usize::from(titled),
            joined: joined.transpose()?,
        })
    }

    pub fn iter(&self) -> impl Iterator<Item = (usize, &str)> {
        let joined = self.joined.iter().flat_map(|(text, spans)| {
            let spans = spans.iter();
            spans.map(move |&(line, start, end)| (line, &text[start..end]))
        });
        let plain = self.joined.is_none().then(|| {
            let lines = self.text.lines().enumerate().skip(self.first);
            lines.map(|(index, raw)| (index + 1, code(raw)))
        });
        let cards = joined.chain(plain.into_iter().flatten());
        cards.filter(|(_, card)| !card.is_empty() && !card.starts_with('*'))
    }
}

fn needs_elaboration(text: &str) -> bool {
    text.lines().any(|raw| {
        let text = raw.trim_start();
        match text.as_bytes().first() {
            Some(b'X' | b'x') => true,
            Some(b'.') => text.split_whitespace().next().is_some_and(|w| {
                [".subckt", ".ends", ".param", ".include"]
                    .iter()
                    .any(|s| w.eq_ignore_ascii_case(s))
            }),
            _ => false,
        }
    })
}

/// Parse an in-memory netlist, with case-insensitive names and globally shared node zero.
/// Supports R/C/L/I/V/E/G/F/H, .op, .dc, .tran, .control/.endc, .end, .subckt/.ends, X instances and typed .param cards.
/// At DC a capacitor is an open circuit and an inductor an ideal short.
/// Part values are in base SI units and accept decimal or scientific notation with
/// optional SPICE scale factors. Blank lines, whole-line `*` comments and comments after
/// `;` are accepted, and lines starting with `+` continue the preceding card.
/// The first line can be a title: see [`Circuit::title`]. A V or I card also takes the
/// SPICE form `[DC value] [SIN|PULSE|PWL(...)] [AC magnitude [degrees]]`. Its AC part has no effect here, and
/// its DC value is the waveform at t = 0 (or zero when only the AC part is given).
/// Use [`parse_file`] for relative includes.
pub fn parse(text: &str) -> Result<Circuit, ParseError> {
    if needs_elaboration(text) {
        hierarchy::parse(text, None).map_err(|e| e.error)
    } else {
        flat::parse(text)
    }
    .map_err(|e| title::hint(e, text))
}

/// Read a root netlist and resolve .include relative to the containing file.
pub fn parse_file(path: impl AsRef<Path>) -> Result<Circuit, FileError> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| FileError {
        path: path.into(),
        error: ParseError::new(1, e.to_string()),
    })?;
    if needs_elaboration(&text) {
        hierarchy::parse(&text, Some(path)).map_err(|mut e| {
            if fs::canonicalize(path).is_ok_and(|root| root == e.path) {
                e.error = title::hint(e.error, &text);
            }
            e
        })
    } else {
        flat::parse(&text).map_err(|error| FileError {
            path: path.into(),
            error: title::hint(error, &text),
        })
    }
}
