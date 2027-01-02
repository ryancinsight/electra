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

/// Length of the expression of a polynomial.
const LONGEST: usize = 1 << 16;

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
    // F and H have the name of a source or inductor here, which can be `value` or `laplace`.
    if card.starts_with(['F', 'f', 'H', 'h']) && *form != "poly" {
        return None;
    }
    // A node may have such a name: a form goes on with one of these.
    let after = rest[end..].trim_start();
    after
        .starts_with(['=', '{', '(', '\''])
        .then_some((*form, after))
}

/// The expression of a source of the `kind` E, F, G or H. `expand` gives the constants in braces.
pub(super) fn expression(
    kind: u8,
    form: &str,
    text: &str,
    expand: impl Fn(&str) -> Result<String, String>,
) -> Result<String, String> {
    let sensed = matches!(kind, b'F' | b'H');
    match form {
        "value" | "vol" | "cur" => {
            let text = text.strip_prefix('=').unwrap_or(text).trim();
            Ok(format!("({})", bare(text)?))
        }
        "table" => table(text, expand),
        "poly" => polynomial(sensed, text, expand),
        _ => Err(format!(
            "{} is not supported here",
            form.to_ascii_uppercase()
        )),
    }
}

/// Words between spaces. Pairs in parentheses, as in `(a, b)`, are two words.
fn fields(text: &str) -> Vec<&str> {
    let mut found = Vec::new();
    for word in text.split_whitespace() {
        for word in word.split(',') {
            let word = word.trim_start_matches('(');
            // A closing parenthesis without an opening one ends a pair.
            let opened = word.matches('(').count();
            let closed = word.matches(')').count();
            let mut word = word;
            for _ in opened..closed {
                word = word.strip_suffix(')').unwrap_or(word);
            }
            // `(1,2)(3,4)`
            found.extend(word.split(")(").filter(|word| !word.is_empty()));
        }
    }
    found
}

/// Refuse constants with a parenthesis left, which an expression around them would complete.
fn constants(words: &[&str]) -> Result<(), String> {
    match words.iter().find(|word| word.contains(['(', ')'])) {
        Some(word) => Err(format!("unexpected parenthesis in '{word}'")),
        None => Ok(()),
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
fn table(text: &str, expand: impl Fn(&str) -> Result<String, String>) -> Result<String, String> {
    let text = text.strip_prefix('=').unwrap_or(text).trim_start();
    let (input, points) = enclosed(text)?;
    let points = points.trim_start();
    let points = points.strip_prefix('=').unwrap_or(points);
    let points = expand(points)?;
    let points = fields(&points);
    constants(&points)?;
    if points.is_empty() {
        return Err("TABLE expects points (x, y)".into());
    }
    Ok(format!("table({input},{})", points.join(",")))
}

/// `(n) controls coefficients`, with the products in the order of SPICE: `1, x, y, x², xy, y², x³…`
fn polynomial(
    sensed: bool,
    text: &str,
    expand: impl Fn(&str) -> Result<String, String>,
) -> Result<String, String> {
    let wrong = || "expected POLY(n), its controls and its coefficients".to_owned();
    let (count, rest) = text
        .strip_prefix('(')
        .and_then(|text| text.split_once(')'))
        .ok_or_else(wrong)?;
    let count: usize = count.trim().parse().map_err(|_| wrong())?;
    let rest = expand(rest)?;
    let words = fields(&rest);
    let taken = if sensed {
        count
    } else {
        count.saturating_mul(2)
    };
    if count == 0 || words.len() <= taken {
        return Err(wrong());
    }
    // No expression can read a control with parentheses in its name.
    constants(&words)?;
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
    let mut sum = String::new();
    // Inputs of the present product, never falling.
    let mut product: Vec<usize> = Vec::new();
    for coefficient in coefficients {
        if !sum.is_empty() {
            sum.push('+');
        }
        sum.push('(');
        sum.push_str(coefficient);
        sum.push(')');
        for &input in &product {
            sum.push('*');
            sum.push_str(&inputs[input]);
        }
        if sum.len() > LONGEST {
            return Err("POLY has too many products".into());
        }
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
    Ok(sum)
}
