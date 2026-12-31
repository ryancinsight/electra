//! One card grammar for flat reading and subcircuit linking.
use super::{
    number::magnitude,
    value::{Unit, is_unit_token, parse_plain_number},
    waveform::{Defaults, Waveform, opens},
};

/// Whether a card couples inductors.
pub(super) fn is_coupling(name: &str) -> bool {
    matches!(name.as_bytes().first(), Some(b'K' | b'k'))
}

/// Read the inductors and the factor of a card `Kname L1 L2 [L3 ...] factor`.
pub(super) fn coupling<'w, 'a>(
    name: &str,
    words: &'w [&'a str],
) -> Result<(&'w [&'a str], &'a str), String> {
    match words.split_last() {
        Some((factor, inductors)) if inductors.len() >= 2 => Ok((inductors, factor)),
        _ => Err(format!("{name}: expected Kname L1 L2 [L3 ...] factor")),
    }
}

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
            if source.port.is_some() {
                return Err(format!(
                    "{name}: RF port sources (portnum/z0) require parse_nonlinear / .sp analysis"
                ));
            }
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

/// RF port attributes (`portnum`, `z0`) parsed from an independent voltage source card.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct PortAttr {
    /// 1-based port number (`portnum`).
    pub number: usize,
    /// Reference impedance in ohms (`z0`, default `50.0`).
    pub z0: f64,
}

/// Excitation of an independent source:
/// `[[DC] value] [SIN|PULSE|PWL(...)] [AC magnitude [degrees]] [DISTOF1 [mag [deg]]] [DISTOF2 [mag [deg]]] [portnum N [z0 R]]`.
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
    /// Optional RF port attributes (`portnum`, `z0`) for `.sp` analysis.
    pub port: Option<PortAttr>,
    /// Token span `[start, end)` of any explicit `[DC] value` or positional DC clause.
    dc_span: Option<(usize, usize)>,
}

/// Parse a `key=value` prefix case-insensitively.
fn strip_eq_key<'a>(word: &'a str, key: &str) -> Option<&'a str> {
    let (lhs, rhs) = word.split_once('=')?;
    lhs.eq_ignore_ascii_case(key).then_some(rhs)
}

/// Remove `portnum` and `z0`/`zo` clauses from source tokens while preserving DC/AC/waveform fields.
pub(super) fn strip_port_tokens<'a>(tokens: &[&'a str]) -> Vec<&'a str> {
    let mut kept = Vec::with_capacity(tokens.len());
    let mut at = 0;
    while at < tokens.len() {
        let word = tokens[at];
        if strip_eq_key(word, "portnum").is_some() {
            at += 1;
            continue;
        }
        if let Some(rhs) = strip_eq_key(word, "z0").or_else(|| strip_eq_key(word, "zo")) {
            at += 1;
            if parse_plain_number(rhs).is_some() && tokens.get(at).is_some_and(|u| is_unit_token(u))
            {
                at += 1;
            }
            continue;
        }
        if word.eq_ignore_ascii_case("portnum") {
            at += 1;
            if tokens.get(at).copied() == Some("=") {
                at += 1;
            }
            if at < tokens.len() {
                at += 1;
            }
            continue;
        }
        if word.eq_ignore_ascii_case("z0") || word.eq_ignore_ascii_case("zo") {
            at += 1;
            if tokens.get(at).copied() == Some("=") {
                at += 1;
            }
            if let Some(&val) = tokens.get(at) {
                at += 1;
                if parse_plain_number(val).is_some()
                    && tokens.get(at).is_some_and(|u| is_unit_token(u))
                {
                    at += 1;
                }
            }
            continue;
        }
        kept.push(word);
        at += 1;
    }
    kept
}

/// Replace (or insert) the DC value on a `V` or `I` source token tail while preserving
/// transient waveforms (`SIN`/`PULSE`/`PWL`), `AC`, `DISTOF1`, `DISTOF2`, and port clauses.
pub(super) fn replace_dc_level(
    tokens: &[&str],
    unit: Unit,
    new_dc: f64,
) -> Result<Vec<String>, String> {
    let parsed = Source::read(tokens, unit)?;
    let dc_str = format!("{new_dc:.17e}");
    let mut out = Vec::with_capacity(tokens.len() + 2);
    if let Some((start, end)) = parsed.dc_span {
        for &tok in &tokens[..start] {
            out.push(tok.to_owned());
        }
        out.push("DC".to_owned());
        out.push(dc_str);
        for &tok in &tokens[end..] {
            out.push(tok.to_owned());
        }
    } else {
        out.push("DC".to_owned());
        out.push(dc_str);
        for &tok in tokens {
            out.push(tok.to_owned());
        }
    }
    Ok(out)
}

impl<'a> Source<'a> {
    fn is_port_keyword(word: &str) -> bool {
        word.eq_ignore_ascii_case("portnum")
            || word.eq_ignore_ascii_case("z0")
            || word.eq_ignore_ascii_case("zo")
            || strip_eq_key(word, "portnum").is_some()
            || strip_eq_key(word, "z0").is_some()
            || strip_eq_key(word, "zo").is_some()
    }

    fn is_source_keyword(word: &str) -> bool {
        word.eq_ignore_ascii_case("AC")
            || word.eq_ignore_ascii_case("DC")
            || word.eq_ignore_ascii_case("DISTOF1")
            || word.eq_ignore_ascii_case("DISTOF2")
            || Self::is_port_keyword(word)
            || opens(word)
    }

    pub fn read(tokens: &[&'a str], unit: Unit) -> Result<Self, String> {
        Self::read_with_ohm(tokens, unit, |tok| Unit::Ohm.number(tok))
    }

    pub fn read_with_ohm(
        tokens: &[&'a str],
        unit: Unit,
        mut eval_ohm: impl FnMut(&str) -> Result<f64, String>,
    ) -> Result<Self, String> {
        let mut source = Self {
            level: None,
            phasor: None,
            distof1: None,
            distof2: None,
            waveform: None,
            port: None,
            dc_span: None,
        };
        let mut port_num: Option<usize> = None;
        let mut port_z0: Option<f64> = None;
        let mut at = 0;
        while at < tokens.len() {
            let word = tokens[at];
            if word.eq_ignore_ascii_case("portnum") || strip_eq_key(word, "portnum").is_some() {
                if unit != Unit::Volt {
                    return Err("portnum is only supported on voltage sources".into());
                }
                let raw = if let Some(rhs) = strip_eq_key(word, "portnum") {
                    at += 1;
                    rhs
                } else {
                    at += 1;
                    if tokens.get(at).copied() == Some("=") {
                        at += 1;
                    }
                    *tokens
                        .get(at)
                        .ok_or("expected a positive integer after portnum")
                        .inspect(|_| at += 1)?
                };
                if raw.is_empty() {
                    return Err("expected a positive integer after portnum".into());
                }
                let num = raw
                    .parse::<usize>()
                    .ok()
                    .or_else(|| {
                        raw.parse::<f64>()
                            .ok()
                            .filter(|v| {
                                v.is_finite()
                                    && *v >= 1.0
                                    && v.fract() == 0.0
                                    && *v <= usize::MAX as f64
                            })
                            .map(|v| v as usize)
                    })
                    .filter(|&n| n >= 1)
                    .ok_or_else(|| format!("portnum must be a positive integer, got '{raw}'"))?;
                if port_num.replace(num).is_some() {
                    return Err("duplicate portnum".into());
                }
                continue;
            }
            if word.eq_ignore_ascii_case("z0")
                || word.eq_ignore_ascii_case("zo")
                || strip_eq_key(word, "z0").is_some()
                || strip_eq_key(word, "zo").is_some()
            {
                if unit != Unit::Volt {
                    return Err("z0 is only supported on voltage sources".into());
                }
                let z0 = if let Some(rhs) =
                    strip_eq_key(word, "z0").or_else(|| strip_eq_key(word, "zo"))
                {
                    at += 1;
                    if rhs.is_empty() {
                        return Err("expected a positive resistance after z0".into());
                    }
                    if parse_plain_number(rhs).is_some()
                        && tokens.get(at).is_some_and(|u| is_unit_token(u))
                    {
                        let unit_tok = tokens[at];
                        at += 1;
                        Unit::Ohm.number_spaced(rhs, unit_tok)?
                    } else {
                        eval_ohm(rhs)?
                    }
                } else {
                    at += 1;
                    if tokens.get(at).copied() == Some("=") {
                        at += 1;
                    }
                    let val_tok = *tokens
                        .get(at)
                        .ok_or("expected a positive resistance after z0")?;
                    if parse_plain_number(val_tok).is_some()
                        && tokens.get(at + 1).is_some_and(|u| is_unit_token(u))
                    {
                        let unit_tok = tokens[at + 1];
                        at += 2;
                        Unit::Ohm.number_spaced(val_tok, unit_tok)?
                    } else {
                        at += 1;
                        eval_ohm(val_tok)?
                    }
                };
                if !(z0.is_finite() && z0 > 0.) {
                    return Err("z0 must be finite and positive".into());
                }
                if port_z0.replace(z0).is_some() {
                    return Err("duplicate z0".into());
                }
                continue;
            }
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
                let dc_start = at;
                at += 1;
                let Some(&next) = tokens.get(at) else {
                    return Err("expected a value after DC".into());
                };
                if next.eq_ignore_ascii_case("AC")
                    || next.eq_ignore_ascii_case("DISTOF1")
                    || next.eq_ignore_ascii_case("DISTOF2")
                    || Self::is_port_keyword(next)
                {
                    return Err("expected a value after DC".into());
                }
                if opens(next) {
                    if source.dc_span.is_none() {
                        source.dc_span = Some((dc_start, at));
                    }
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
                source.dc_span = Some((dc_start, at));
                continue;
            }
            if source.level.is_none()
                && source.phasor.is_none()
                && source.distof1.is_none()
                && source.distof2.is_none()
                && source.waveform.is_none()
                && port_num.is_none()
                && port_z0.is_none()
            {
                let dc_start = at;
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
                source.dc_span = Some((dc_start, at));
            } else {
                return Err(format!("unexpected field '{word}'"));
            }
        }
        if let Some(number) = port_num {
            source.port = Some(PortAttr {
                number,
                z0: port_z0.unwrap_or(50.0),
            });
        } else if port_z0.is_some() {
            return Err("z0 requires portnum on a voltage source".into());
        }
        if source.level.is_none()
            && source.phasor.is_none()
            && source.distof1.is_none()
            && source.distof2.is_none()
            && source.waveform.is_none()
            && source.port.is_none()
        {
            return Err(
                "expected [DC] value, waveform, AC magnitude [degrees], or portnum N [z0 R]".into(),
            );
        }
        Ok(source)
    }
}
