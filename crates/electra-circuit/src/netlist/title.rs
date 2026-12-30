//! Title on the first line of a deck.
use super::ParseError;

/// First line of a deck when it reads as a title, without surrounding space.
///
/// SPICE takes any first line as a title, and so drops a card there without a word. A line
/// with a trait of a card stays a card here, so that a mistake in it is still reported.
pub(crate) fn title(text: &str) -> Option<&str> {
    let line = text.lines().next()?.trim();
    let mut words = line.split_whitespace();
    let first = words.next()?;
    let source = first.starts_with(['V', 'v', 'I', 'i'])
        && words.clone().nth(2).is_some_and(|word| {
            word.eq_ignore_ascii_case("AC")
                || word.eq_ignore_ascii_case("DC")
                || word.eq_ignore_ascii_case("DISTOF1")
                || word.eq_ignore_ascii_case("DISTOF2")
        });
    // The name of an instance and its nodes and model need not hold a digit.
    let card = source
        || first.starts_with(['*', '.', '+', 'X', 'x'])
        || first.contains(|c: char| c.is_ascii_digit())
        || line.contains(['{', '='])
        || words.any(|word| {
            word.eq_ignore_ascii_case("gnd")
                || word
                    .trim_start_matches(['+', '-', '.'])
                    .starts_with(|c: char| c.is_ascii_digit())
        });
    (!card).then_some(line)
}

/// Tell the author of a faulty first line how to mark it as a title.
pub(super) fn hint(mut error: ParseError, text: &str) -> ParseError {
    let words = text.lines().next().unwrap_or("").split_whitespace();
    if error.line == 1 && words.count() > 0 && !text.trim_start().starts_with('.') {
        error.message.push_str("; begin a title with *");
    }
    error
}
