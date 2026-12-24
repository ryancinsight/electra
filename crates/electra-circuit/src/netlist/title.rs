//! Title on the first line of a deck.

/// First line of a deck when it can only be a title, without surrounding space.
///
/// SPICE takes any first line as a title, and so drops a card there without a word. A line
/// with a trait of a card stays a card here, so that a mistake in it is still reported: a
/// digit in its first word, a number, node `0`, a parameter or an assignment.
pub(crate) fn title(text: &str) -> Option<&str> {
    let line = text.lines().next()?.trim();
    let mut words = line.split_whitespace();
    let first = words.next()?;
    let card = first.starts_with(['*', '.'])
        || first.contains(|c: char| c.is_ascii_digit())
        || line.contains(['{', '='])
        || words.any(|word| {
            word.trim_start_matches(['+', '-', '.'])
                .starts_with(|c: char| c.is_ascii_digit())
        });
    (!card).then_some(line)
}
