//! One card grammar for flat reading and subcircuit linking.
use super::{number::magnitude, value::Unit};

#[derive(Clone, Copy)]
pub(super) enum Input<N, B> {
    Independent,
    Potential([N; 2]),
    Branch(B),
}

impl<N, B> Input<N, B> {
    pub fn map<M, C, E>(
        self,
        mut node: impl FnMut(N) -> Result<M, E>,
        branch: impl FnOnce(B) -> Result<C, E>,
    ) -> Result<Input<M, C>, E> {
        Ok(match self {
            Self::Independent => Input::Independent,
            Self::Potential([a, b]) => Input::Potential([node(a)?, node(b)?]),
            Self::Branch(b) => Input::Branch(branch(b)?),
        })
    }
}

pub(super) struct Device<'a> {
    pub ports: [&'a str; 2],
    pub input: Input<&'a str, &'a str>,
    pub unit: Unit,
    pub magnitude: &'a str,
}

impl<'a> Device<'a> {
    pub fn read(name: &str, mut words: std::str::SplitWhitespace<'a>) -> Result<Self, String> {
        let unit = Unit::device(name)?;
        let kind = name.as_bytes()[0].to_ascii_uppercase();
        let missing = || {
            format!(
                "{name}: expected output terminals, control operands for the source type, and one value"
            )
        };
        let ports = [
            words.next().ok_or_else(missing)?,
            words.next().ok_or_else(missing)?,
        ];
        let input = match kind {
            b'E' | b'G' => Input::Potential([
                words.next().ok_or_else(missing)?,
                words.next().ok_or_else(missing)?,
            ]),
            b'F' | b'H' => Input::Branch(words.next().ok_or_else(missing)?),
            _ => Input::Independent,
        };
        let magnitude = if matches!(kind, b'V' | b'I') {
            let source = Source::read(words, unit).map_err(|e| format!("{name}: {e}"))?;
            source.level.unwrap_or("0")
        } else {
            let magnitude = words.next().ok_or_else(missing)?;
            if words.next().is_some() {
                return Err(format!("{name}: unexpected trailing fields"));
            }
            magnitude
        };
        Ok(Self {
            ports,
            input,
            unit,
            magnitude,
        })
    }
}

/// Excitation of an independent source: `[[DC] value] [AC magnitude [degrees]]`.
pub(super) struct Source<'a> {
    /// Unread constant value.
    pub level: Option<&'a str>,
    /// Magnitude in the unit of the source, and phase in degrees.
    pub phasor: Option<(f64, f64)>,
}

impl<'a> Source<'a> {
    pub fn read(words: std::str::SplitWhitespace<'a>, unit: Unit) -> Result<Self, String> {
        let mut words = words.peekable();
        let mut source = Self {
            level: None,
            phasor: None,
        };
        while let Some(word) = words.next() {
            if word.eq_ignore_ascii_case("AC") {
                let size = words.next().ok_or("expected a magnitude after AC")?;
                let size = unit.number(size)?;
                if size < 0. {
                    return Err("negative AC magnitude".into());
                }
                let phase = words.peek().and_then(|word| magnitude(word));
                if phase.is_some() {
                    words.next();
                }
                if source.phasor.replace((size, phase.unwrap_or(0.))).is_some() {
                    return Err("duplicate AC excitation".into());
                }
                continue;
            }
            let level = if word.eq_ignore_ascii_case("DC") {
                words.next().ok_or("expected a value after DC")?
            } else if source.level.is_none() && source.phasor.is_none() {
                word
            } else {
                return Err(format!("unexpected field '{word}'"));
            };
            if source.level.replace(level).is_some() {
                return Err("duplicate DC value".into());
            }
        }
        if source.level.is_none() && source.phasor.is_none() {
            return Err("expected [DC] value or AC magnitude [degrees]".into());
        }
        Ok(source)
    }
}
