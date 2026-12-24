//! Read linear DC decks and elaborate typed, hierarchical designs.
pub(crate) mod ac;
mod builder;
mod control;
mod device;
mod error;
mod flat;
mod hierarchy;
mod number;
mod title;
mod value;

use crate::Circuit;
pub use error::{FileError, ParseError};
use std::{fs, path::Path};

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
/// Supports R/I/V/E/G/F/H, .op, .dc, .end, .subckt/.ends, X instances and typed .param cards.
/// Part values are in base SI units and accept decimal or scientific notation with
/// optional SPICE scale factors. Blank lines and whole-line `*` comments are accepted.
/// The first line can be a title: see [`Circuit::title`]. A V or I card also takes the
/// SPICE form `[DC value] [AC magnitude [degrees]]`. Its AC part has no effect here, and
/// its DC value is zero when only the AC part is given.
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
