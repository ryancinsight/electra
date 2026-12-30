//! One card grammar for flat reading and subcircuit linking.
use super::{
    number::magnitude,
    value::{Unit, is_unit_token, parse_plain_number},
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

/// The value position of a card: a literal or parameter/expression token, a spaced
/// quantity literal (`10 kOhm`), or the DC value computed from a waveform specification
/// that carries none.
#[derive(Clone, Copy)]
pub(super) enum Magnitude<'a> {
    /// A deck token, bound literally or through a parameter/expression.
    Token(&'a str),
    /// A spaced quantity literal (`number` followed by a standalone `unit` token).
    Spaced(&'a str, &'a str),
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
    pub fn read(name: &str, words: &[&'a str]) -> Result<Self, String> {
        let unit = Unit::device(name)?;
        let kind = name.as_bytes()[0].to_ascii_uppercase();
        let missing = || {
            format!(
                "{name}: expected output terminals, control operands for the source type, and one value"
            )
        };
        let mut idx = 0usize;
        let next = |idx: &mut usize| -> Option<&'a str> {
            let word = words.get(*idx).copied()?;
            *idx += 1;
            Some(word)
        };
        let ports = [
            next(&mut idx).ok_or_else(missing)?,
            next(&mut idx).ok_or_else(missing)?,
        ];
        let input = match kind {
            b'E' | b'G' => Input::Potential([
                next(&mut idx).ok_or_else(missing)?,
                next(&mut idx).ok_or_else(missing)?,
            ]),
            b'F' | b'H' => Input::Branch(next(&mut idx).ok_or_else(missing)?),
            _ => Input::Independent,
        };
        let rest = &words[idx..];
        if matches!(kind, b'V' | b'I') {
            let source = Source::read(rest, unit).map_err(|e| format!("{name}: {e}"))?;
            let magnitude = if let Some(level) = source.level {
                level.into_magnitude()
            } else if let Some(ref waveform) = source.waveform {
                Magnitude::Value(waveform.start(Defaults::PARSE))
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
        let magnitude = match rest {
            [] => return Err(missing()),
            [token] => Magnitude::Token(token),
            [num, unit_tok] if parse_plain_number(num).is_some() && is_unit_token(unit_tok) => {
                Magnitude::Spaced(num, unit_tok)
            }
            _ => return Err(format!("{name}: unexpected trailing fields")),
        };
        Ok(Self {
            ports,
            input,
            unit,
            magnitude,
            waveform: None,
        })
    }
}

/// Unread constant DC level of an independent source.
#[derive(Clone, Copy)]
pub(super) enum SourceLevel<'a> {
    Token(&'a str),
    Spaced(&'a str, &'a str),
}

impl<'a> SourceLevel<'a> {
    pub fn into_magnitude(self) -> Magnitude<'a> {
        match self {
            Self::Token(t) => Magnitude::Token(t),
            Self::Spaced(n, u) => Magnitude::Spaced(n, u),
        }
    }

    pub fn number(self, unit: Unit) -> Result<f64, String> {
        match self {
            Self::Token(t) => unit.number(t),
            Self::Spaced(n, u) => unit.number_spaced(n, u),
        }
    }
}

/// Excitation of an independent source:
/// `[[DC] value] [SIN|PULSE|PWL(...)] [AC magnitude [degrees]] [DISTOF1 [mag [deg]]] [DISTOF2 [mag [deg]]]`.
pub(super) struct Source<'a> {
    /// Unread constant value.
    pub level: Option<SourceLevel<'a>>,
    /// Magnitude in the unit of the source, and phase in degrees.
    pub phasor: Option<(f64, f64)>,
    /// Optional `.DISTO` `f1` excitation `(magnitude, phase_degrees)`.
    pub distof1: Option<(f64, f64)>,
    /// Optional `.DISTO` `f2` excitation `(magnitude, phase_degrees)`.
    pub distof2: Option<(f64, f64)>,
    /// Transient waveform specification.
    pub waveform: Option<Waveform>,
}

impl<'a> Source<'a> {
    fn is_source_keyword(word: &str) -> bool {
        word.eq_ignore_ascii_case("AC")
            || word.eq_ignore_ascii_case("DC")
            || word.eq_ignore_ascii_case("DISTOF1")
            || word.eq_ignore_ascii_case("DISTOF2")
            || opens(word)
    }

    pub fn read(tokens: &[&'a str], unit: Unit) -> Result<Self, String> {
        let mut source = Self {
            level: None,
            phasor: None,
            distof1: None,
            distof2: None,
            waveform: None,
        };
        let mut at = 0;
        while at < tokens.len() {
            let word = tokens[at];
            if word.eq_ignore_ascii_case("AC") {
                at += 1;
                let size_tok = *tokens.get(at).ok_or("expected a magnitude after AC")?;
                let size = if parse_plain_number(size_tok).is_some()
                    && tokens.get(at + 1).is_some_and(|u| is_unit_token(u))
                {
                    let unit_tok = tokens[at + 1];
                    at += 2;
                    unit.number_spaced(size_tok, unit_tok)?
                } else {
                    at += 1;
                    unit.number(size_tok)?
                };
                if size < 0. {
                    return Err("negative AC magnitude".into());
                }
                let phase = tokens
                    .get(at)
                    .filter(|w| !Self::is_source_keyword(w))
                    .and_then(|word| magnitude(word));
                if phase.is_some() {
                    at += 1;
                }
                if source.phasor.replace((size, phase.unwrap_or(0.))).is_some() {
                    return Err("duplicate AC excitation".into());
                }
                continue;
            }
            if word.eq_ignore_ascii_case("DISTOF1") || word.eq_ignore_ascii_case("DISTOF2") {
                let is_f1 = word.eq_ignore_ascii_case("DISTOF1");
                let label = if is_f1 { "DISTOF1" } else { "DISTOF2" };
                at += 1;
                let (size, phase) = if let Some(&size_tok) = tokens.get(at)
                    && !Self::is_source_keyword(size_tok)
                {
                    let size = if parse_plain_number(size_tok).is_some()
                        && tokens.get(at + 1).is_some_and(|u| is_unit_token(u))
                    {
                        let unit_tok = tokens[at + 1];
                        at += 2;
                        unit.number_spaced(size_tok, unit_tok)?
                    } else {
                        at += 1;
                        unit.number(size_tok)?
                    };
                    if size < 0. {
                        return Err(format!("negative {label} magnitude"));
                    }
                    let phase = tokens
                        .get(at)
                        .filter(|w| !Self::is_source_keyword(w))
                        .and_then(|w| magnitude(w));
                    if phase.is_some() {
                        at += 1;
                    }
                    (size, phase.unwrap_or(0.))
                } else {
                    (1.0, 0.0)
                };
                let slot = if is_f1 {
                    &mut source.distof1
                } else {
                    &mut source.distof2
                };
                if slot.replace((size, phase)).is_some() {
                    return Err(format!("duplicate {label} excitation"));
                }
                continue;
            }
            if opens(word) {
                let (parsed, used) = Waveform::parse(&tokens[at..], unit)?;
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
                if next.eq_ignore_ascii_case("AC")
                    || next.eq_ignore_ascii_case("DISTOF1")
                    || next.eq_ignore_ascii_case("DISTOF2")
                {
                    return Err("expected a value after DC".into());
                }
                if opens(next) {
                    continue;
                }
                let level = if parse_plain_number(next).is_some()
                    && tokens.get(at + 1).is_some_and(|u| is_unit_token(u))
                {
                    let unit_tok = tokens[at + 1];
                    at += 2;
                    SourceLevel::Spaced(next, unit_tok)
                } else {
                    at += 1;
                    SourceLevel::Token(next)
                };
                if source.level.replace(level).is_some() {
                    return Err("duplicate DC value".into());
                }
                continue;
            }
            if source.level.is_none()
                && source.phasor.is_none()
                && source.distof1.is_none()
                && source.distof2.is_none()
                && source.waveform.is_none()
            {
                let level = if parse_plain_number(word).is_some()
                    && tokens.get(at + 1).is_some_and(|u| is_unit_token(u))
                {
                    let unit_tok = tokens[at + 1];
                    at += 2;
                    SourceLevel::Spaced(word, unit_tok)
                } else {
                    at += 1;
                    SourceLevel::Token(word)
                };
                source.level = Some(level);
            } else {
                return Err(format!("unexpected field '{word}'"));
            }
        }
        if source.level.is_none()
            && source.phasor.is_none()
            && source.distof1.is_none()
            && source.distof2.is_none()
            && source.waveform.is_none()
        {
            return Err("expected [DC] value, waveform or AC magnitude [degrees]".into());
        }
        Ok(source)
    }
}
