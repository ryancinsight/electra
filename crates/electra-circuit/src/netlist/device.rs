//! One card grammar for flat reading and subcircuit linking.
use super::{
    number::magnitude,
    value::Unit,
    waveform::{Defaults, Waveform, opens},
};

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

/// The value position of a card: a literal or parameter token, or the DC
/// value computed from a waveform specification that carries none.
#[derive(Clone, Copy)]
pub(super) enum Magnitude<'a> {
    /// A deck token, bound literally or through a parameter.
    Token(&'a str),
    /// A base-unit value computed while reading the card.
    Value(f64),
}

pub(super) struct Device<'a> {
    pub ports: [&'a str; 2],
    pub input: Input<&'a str, &'a str>,
    pub unit: Unit,
    pub magnitude: Magnitude<'a>,
    /// A SIN, PULSE or PWL specification on an independent source card.
    pub waveform: Option<Waveform>,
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
        if matches!(kind, b'V' | b'I') {
            let source = Source::read(name, words, unit).map_err(|e| format!("{name}: {e}"))?;
            let magnitude = if let Some(level) = source.level {
                Magnitude::Token(level)
            } else if let Some(ref waveform) = source.waveform {
                Magnitude::Value(waveform.at(0., Defaults::PARSE))
            } else {
                Magnitude::Token("0")
            };
            return Ok(Self {
                ports,
                input,
                unit,
                magnitude,
                waveform: source.waveform,
            });
        }
        let magnitude = words.next().ok_or_else(missing)?;
        if words.next().is_some() {
            return Err(format!("{name}: unexpected trailing fields"));
        }
        Ok(Self {
            ports,
            input,
            unit,
            magnitude: Magnitude::Token(magnitude),
            waveform: None,
        })
    }
}

/// Excitation of an independent source:
/// `[[DC] value] [SIN|PULSE|PWL(...)] [AC magnitude [degrees]]`.
pub(super) struct Source<'a> {
    /// Unread constant value.
    pub level: Option<&'a str>,
    /// Magnitude in the unit of the source, and phase in degrees.
    pub phasor: Option<(f64, f64)>,
    /// Transient waveform specification.
    pub waveform: Option<Waveform>,
}

impl<'a> Source<'a> {
    pub fn read(
        name: &str,
        words: std::str::SplitWhitespace<'a>,
        unit: Unit,
    ) -> Result<Self, String> {
        let tokens: Vec<&'a str> = words.collect();
        let mut source = Self {
            level: None,
            phasor: None,
            waveform: None,
        };
        let mut at = 0;
        while at < tokens.len() {
            let word = tokens[at];
            if word.eq_ignore_ascii_case("AC") {
                at += 1;
                let size = *tokens.get(at).ok_or("expected a magnitude after AC")?;
                let size = unit.number(size)?;
                if size < 0. {
                    return Err("negative AC magnitude".into());
                }
                at += 1;
                let phase = tokens.get(at).and_then(|word| magnitude(word));
                if phase.is_some() {
                    at += 1;
                }
                if source.phasor.replace((size, phase.unwrap_or(0.))).is_some() {
                    return Err("duplicate AC excitation".into());
                }
                continue;
            }
            if opens(word) {
                let (parsed, used) = Waveform::parse(name, &tokens[at..])?;
                if source.waveform.replace(parsed).is_some() {
                    return Err("duplicate waveform specification".into());
                }
                at += used;
                continue;
            }
            if word.eq_ignore_ascii_case("DC") {
                at += 1;
                let Some(&next) = tokens.get(at) else {
                    return Err("expected a value after DC".into());
                };
                if next.eq_ignore_ascii_case("AC") {
                    return Err("expected a value after DC".into());
                }
                if opens(next) {
                    continue;
                }
                if source.level.replace(next).is_some() {
                    return Err("duplicate DC value".into());
                }
                at += 1;
                continue;
            }
            if source.level.is_none() && source.phasor.is_none() && source.waveform.is_none() {
                source.level = Some(word);
                at += 1;
            } else {
                return Err(format!("unexpected field '{word}'"));
            }
        }
        if source.level.is_none() && source.phasor.is_none() && source.waveform.is_none() {
            return Err("expected [DC] value, waveform or AC magnitude [degrees]".into());
        }
        Ok(source)
    }
}
