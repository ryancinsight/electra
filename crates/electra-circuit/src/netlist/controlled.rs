//! `VALUE`, `TABLE` and `POLY` of controlled sources, as the expression of a `B` source.

/// Words that start one of these forms, and those that are refused by name.
const FORMS: [&str; 9] = [
    "value",
    "vol",
    "cur",
    "table",
    "poly",
    "laplace",
    "freq",
    "chebyshev",
    "delay",
];

/// The form of the card and its text behind the nodes. `None` for a plain gain.
pub(super) fn form(card: &str) -> Option<(&'static str, &str)> {
    if !card.starts_with(['E', 'e', 'G', 'g', 'F', 'f', 'H', 'h']) {
        return None;
    }
    let mut rest = card;
    // The name and two nodes.
    for _ in 0..3 {
        rest = rest.trim_start();
        rest = &rest[rest.find(char::is_whitespace)?..];
    }
    let rest = rest.trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_alphanumeric())
        .unwrap_or(rest.len());
    let word = &rest[..end];
    let form = FORMS.iter().find(|form| form.eq_ignore_ascii_case(word))?;
    // A node may have such a name: a form goes on with one of these.
    let after = rest[end..].trim_start();
    after
        .starts_with(['=', '{', '(', '\''])
        .then_some((*form, after))
}

/// The expression of a source of the `kind` E, F, G or H.
pub(super) fn expression(kind: u8, form: &str, text: &str) -> Result<String, String> {
    let sensed = matches!(kind, b'F' | b'H');
    match form {
        "value" | "vol" | "cur" if !sensed => {
            let text = text.strip_prefix('=').unwrap_or(text).trim();
            Ok(format!("({})", bare(text)?))
        }
        "table" if !sensed => table(text),
        "poly" => polynomial(sensed, text),
        _ => Err(format!(
            "{} is not supported here",
            form.to_ascii_uppercase()
        )),
    }
}

/// An expression without its braces or quotes.
fn bare(text: &str) -> Result<&str, String> {
    let (inner, rest) = enclosed(text)?;
    match rest.trim() {
        "" => Ok(inner),
        rest => Err(format!("unexpected '{rest}' behind the expression")),
    }
}

/// The expression in the first braces or quotes, and what follows.
fn enclosed(text: &str) -> Result<(&str, &str), String> {
    let missing = || "expected an expression in braces".to_owned();
    if let Some(quoted) = text.strip_prefix('\'') {
        return quoted.split_once('\'').ok_or_else(missing);
    }
    let mut depth = 0_usize;
    for (at, c) in text.char_indices() {
        match c {
            '{' => depth += 1,
            '}' => depth = depth.checked_sub(1).ok_or_else(missing)?,
            _ => {}
        }
        if depth == 0 {
            // The first character is no brace.
            return match at {
                0 => Err(missing()),
                _ => Ok((&text[1..at], &text[at + 1..])),
            };
        }
    }
    Err(missing())
}

/// `{expression} = (x, y) (x, y) ...`
fn table(text: &str) -> Result<String, String> {
    let text = text.strip_prefix('=').unwrap_or(text).trim_start();
    let (input, points) = enclosed(text)?;
    let points = points.trim_start();
    let points = points.strip_prefix('=').unwrap_or(points);
    let points = points.replace(['(', ')', ','], " ");
    let points: Vec<&str> = points.split_whitespace().collect();
    if points.is_empty() {
        return Err("TABLE expects points (x, y)".into());
    }
    Ok(format!("table({input},{})", points.join(",")))
}

/// `(n) controls coefficients`, with the products in the order of SPICE: `1, x, y, x², xy, y², x³…`
fn polynomial(sensed: bool, text: &str) -> Result<String, String> {
    let wrong = || "expected POLY(n), its controls and its coefficients".to_owned();
    let (count, rest) = text
        .strip_prefix('(')
        .and_then(|text| text.split_once(')'))
        .ok_or_else(wrong)?;
    let count: usize = count.trim().parse().map_err(|_| wrong())?;
    // Node pairs may stand in parentheses.
    let rest = rest.replace(['(', ')', ','], " ");
    let words: Vec<&str> = rest.split_whitespace().collect();
    let taken = if sensed {
        count
    } else {
        count.saturating_mul(2)
    };
    if count == 0 || words.len() <= taken {
        return Err(wrong());
    }
    let (controls, coefficients) = words.split_at(taken);
    let inputs: Vec<String> = if sensed {
        controls.iter().map(|part| format!("I({part})")).collect()
    } else {
        let pairs = controls.chunks_exact(2);
        pairs
            .map(|pair| format!("V({},{})", pair[0], pair[1]))
            .collect()
    };
    // One coefficient of one input is a gain.
    if let ([input], [gain]) = (&inputs[..], coefficients) {
        return Ok(format!("({gain})*{input}"));
    }
    let mut terms = Vec::with_capacity(coefficients.len());
    // Inputs of the present product, never falling.
    let mut product: Vec<usize> = Vec::new();
    for coefficient in coefficients {
        let factors = product.iter().map(|&input| inputs[input].as_str());
        let factors: Vec<&str> = factors.collect();
        let coefficient = format!("({coefficient})");
        let term = std::iter::once(coefficient.as_str()).chain(factors);
        terms.push(term.collect::<Vec<_>>().join("*"));
        match product.iter().rposition(|&input| input + 1 < count) {
            Some(at) => {
                let next = product[at] + 1;
                product[at..].fill(next);
            }
            None => {
                let degree = product.len() + 1;
                product.clear();
                product.resize(degree, 0);
            }
        }
    }
    Ok(terms.join("+"))
}
