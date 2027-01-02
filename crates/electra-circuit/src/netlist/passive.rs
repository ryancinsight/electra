//! Fields of a resistor, a capacitor or an inductor: `M`, `SCALE`, `TC`, `TC1` and `TC2` change its
//! value, and `IC` is what a transient with `uic` starts from.
use super::value::Unit;

/// A card with its value alone, and the value over the written one.
pub(super) struct Scaled {
    pub card: String,
    pub name: String,
    pub factor: f64,
    /// Voltage of a capacitor or current of an inductor at the start.
    pub initial: Option<f64>,
}

/// Whether a card of an R, C or L has one of these fields, or one that is refused by name.
pub(super) fn has_fields(card: &str) -> bool {
    const KNOWN: [&str; 11] = [
        "m", "scale", "tc", "tc1", "tc2", "r", "c", "l", "ic", "temp", "dtemp",
    ];
    let known = |before: &str| {
        let key = before.trim_end().rsplit(char::is_whitespace).next();
        key.is_some_and(|key| KNOWN.iter().any(|known| known.eq_ignore_ascii_case(key)))
    };
    card.starts_with(['R', 'r', 'C', 'c', 'L', 'l'])
        && card.match_indices('=').any(|(at, _)| known(&card[..at]))
}

/// Apply the fields of the card `text` at `warmer` kelvin above the reference temperature.
/// `None` if it has none.
pub(super) fn scaled(text: &str, warmer: f64) -> Result<Option<Scaled>, String> {
    let kind = text.as_bytes().first().map(u8::to_ascii_uppercase);
    if !matches!(kind, Some(b'R' | b'C' | b'L')) || !text.contains('=') {
        return Ok(None);
    }
    // `TC = 1m , 2u` is one field.
    let mut joined = text.to_owned();
    for sign in ['=', ','] {
        let mut parts = joined.split(sign).map(str::trim);
        let first = parts.next().unwrap_or("").to_owned();
        joined = parts.fold(first, |joined, part| joined + &sign.to_string() + part);
    }
    let mut fields = joined.split_whitespace();
    let [Some(name), Some(from), Some(to), Some(value)] = [(); 4].map(|()| fields.next()) else {
        return Ok(None);
    };
    let number = |field: &str, text: &str| {
        super::number::magnitude(text)
            .ok_or_else(|| format!("{name}: {field} has no number '{text}'"))
    };
    let [mut many, mut scale, mut first, mut second, mut initial] = [None; 5];
    for field in fields {
        let Some((key, text)) = field.split_once('=') else {
            return Err(format!("{name}: unexpected field '{field}'"));
        };
        let set = |place: &mut Option<f64>, text: &str| {
            let value = number(key, text)?;
            match place.replace(value) {
                None => Ok(()),
                Some(_) => Err(format!("{name}: {key} is given twice")),
            }
        };
        match key.to_ascii_lowercase().as_str() {
            "m" => set(&mut many, text)?,
            "scale" => set(&mut scale, text)?,
            "tc1" => set(&mut first, text)?,
            "tc2" => set(&mut second, text)?,
            "tc" => match text.split_once(',') {
                None => set(&mut first, text)?,
                Some((one, two)) => {
                    set(&mut first, one)?;
                    set(&mut second, two)?;
                }
            },
            "temp" | "dtemp" => {
                return Err(format!(
                    "{name}: a part has the temperature of the circuit; {key} is not supported"
                ));
            }
            "ic" if kind != Some(b'R') => set(&mut initial, text)?,
            _ => return Err(format!("{name}: unknown field '{key}'")),
        }
    }
    let (many, scale) = (many.unwrap_or(1.), scale.unwrap_or(1.));
    if !(many > 0. && scale > 0.) {
        return Err(format!("{name}: M and SCALE must be positive"));
    }
    let bend = second.unwrap_or(0.) * warmer;
    let warm = (first.unwrap_or(0.) + bend).mul_add(warmer, 1.);
    if !(warm > 0. && warm.is_finite()) {
        return Err(format!(
            "{name}: its temperature coefficients leave no positive value"
        ));
    }
    // Parallel parts add their capacitances and share their current otherwise.
    let parallel = if kind == Some(b'C') {
        many
    } else {
        many.recip()
    };
    let factor = warm * scale * parallel;
    let unit = Unit::device(name)?;
    // `R=1k` is the value too.
    let value = match value.split_once('=') {
        Some((key, value)) if key.len() == 1 && name[..1].eq_ignore_ascii_case(key) => value,
        _ => value,
    };
    let found = unit
        .number(value)
        .map_err(|error| format!("{name}: {error}"))?
        * factor;
    Ok(Some(Scaled {
        card: format!("{name} {from} {to} {found:e}"),
        name: name.to_ascii_lowercase(),
        factor,
        initial,
    }))
}
