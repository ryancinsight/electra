//! One card grammar for flat reading and subcircuit linking.
use super::{
    number::magnitude,
    value::Unit,
    waveform::{Defaults, Waveform},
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
            let rest: Vec<&'a str> = words.collect();
            let (magnitude, waveform) = source_spec(name, unit, &rest)?;
            return Ok(Self {
                ports,
                input,
                unit,
                magnitude,
                waveform,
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

/// The value position of an independent source card: an optional `DC`
/// qualifier, a value or a SIN/PULSE/PWL specification, and an optional
/// `AC` qualifier tail. The AC qualifier is accepted and set aside — the
/// AC reader is a separate grammar — and a source with only an AC
/// qualifier has the SPICE DC value zero.
fn source_spec<'a>(
    name: &str,
    unit: Unit,
    rest: &[&'a str],
) -> Result<(Magnitude<'a>, Option<Waveform>), String> {
    let trailing = || format!("{name}: unexpected trailing fields");
    if rest.is_empty() {
        return Err(format!(
            "{name}: expected a source value or waveform specification"
        ));
    }
    let mut at = 0;
    let mut dc = None;
    if rest[0].eq_ignore_ascii_case("DC") {
        at = 1;
        if at < rest.len() && !super::waveform::opens(rest[at]) && !is_ac(rest[at]) {
            dc = Some(source_value(name, unit, rest[at])?);
            at += 1;
        }
    }
    let mut waveform = None;
    if at < rest.len() && super::waveform::opens(rest[at]) {
        let (parsed, used) = Waveform::parse(name, &rest[at..])?;
        waveform = Some(parsed);
        at += used;
    } else if dc.is_none() && at < rest.len() && !is_ac(rest[at]) {
        dc = Some(source_value(name, unit, rest[at])?);
        at += 1;
    }
    let mut ac_only = false;
    if at < rest.len() && is_ac(rest[at]) {
        ac_only = dc.is_none() && waveform.is_none();
        at += 1;
        let ac_value = rest
            .get(at)
            .ok_or_else(|| format!("{name}: AC qualifier expects a magnitude"))?;
        source_value(name, unit, ac_value)?;
        at += 1;
        if at < rest.len() {
            // An optional phase in degrees; validated, then set aside.
            magnitude(rest[at])
                .ok_or_else(|| format!("{name}: invalid AC phase '{}'", rest[at]))?;
            at += 1;
        }
    }
    if at != rest.len() {
        return Err(trailing());
    }
    let magnitude = match (dc, &waveform) {
        (Some(dc), _) => dc,
        (None, Some(waveform)) => Magnitude::Value(waveform.at(0., Defaults::PARSE)),
        (None, None) if ac_only => Magnitude::Value(0.),
        (None, None) => {
            return Err(format!(
                "{name}: expected a source value or waveform specification"
            ));
        }
    };
    Ok((magnitude, waveform))
}

fn is_ac(token: &str) -> bool {
    token.eq_ignore_ascii_case("AC")
}

/// A source value token, allowing the unit suffix of the source's own
/// dimension in place of a plain magnitude (`DC 5V`, `250mA`). Parameter
/// references pass through unvalidated for the hierarchy binder.
fn source_value<'a>(name: &str, unit: Unit, token: &'a str) -> Result<Magnitude<'a>, String> {
    if token.starts_with('{') || magnitude(token).is_some() {
        return Ok(Magnitude::Token(token));
    }
    let suffix = match unit {
        Unit::Volt => ['V', 'v'],
        Unit::Ampere => ['A', 'a'],
        _ => return Err(format!("{name}: invalid source value '{token}'")),
    };
    if let Some(stripped) = token.strip_suffix(suffix)
        && magnitude(stripped).is_some()
    {
        return Ok(Magnitude::Token(stripped));
    }
    Err(format!("{name}: invalid source value '{token}'"))
}
