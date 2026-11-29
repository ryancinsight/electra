use super::{FabricationError, invalid};

/// Consume a macro aperture template without interpreting its blocks as plotted
/// features. Ucamco Gerber 2026.05 §4.5 specifies each primitive's arity.
/// Images and floating point expressions are not evaluated by this reader.
pub(super) fn consume<'a>(
    declaration: &'a str,
    lines: &mut std::str::Lines<'a>,
    artifact: &str,
) -> Result<(), FabricationError> {
    let (name, first) = declaration
        .split_once('*')
        .ok_or_else(|| invalid(artifact, "aperture macro lacks a name terminator"))?;
    if name.is_empty() || name.contains(['%', ' ', '\t']) {
        return Err(invalid(artifact, "invalid aperture macro name"));
    }
    let mut saw_block = false;
    let mut pending = String::new();
    for line in std::iter::once(first).chain(lines.by_ref()) {
        let (body, suffix) = line
            .split_once('%')
            .map_or((line, None), |(b, s)| (b, Some(s)));
        for part in body.split_inclusive('*') {
            let Some(end) = part.strip_suffix('*') else {
                pending.push_str(part);
                continue;
            };
            let block = if pending.is_empty() {
                end
            } else {
                pending.push_str(end);
                &pending
            };
            if !valid_block(block.trim()) {
                return Err(invalid(artifact, "invalid aperture macro block"));
            }
            pending.clear();
            saw_block = true;
        }
        if let Some(rest) = suffix {
            return if rest.trim().is_empty() && saw_block && pending.trim().is_empty() {
                Ok(())
            } else {
                Err(invalid(artifact, "invalid aperture macro delimiter"))
            };
        }
    }
    Err(invalid(artifact, "unterminated aperture macro"))
}

fn valid_block(block: &str) -> bool {
    if block == "0" || block.starts_with("0 ") {
        return true;
    }
    if let Some(variable) = block.strip_prefix('$') {
        return variable
            .split_once('=')
            .is_some_and(|(n, expr)| index(n) && expression(expr));
    }
    let mut fields = block.split(',').map(str::trim);
    let Some(code) = fields.next() else {
        return false;
    };
    let count = fields.clone().count();
    let arity = match code {
        "1" => matches!(count, 4 | 5),
        "20" => count == 7,
        "21" | "5" | "7" => count == 6,
        "4" => fields
            .clone()
            .nth(1)
            .and_then(|n| n.parse::<usize>().ok())
            .is_some_and(|n| (3..=5000).contains(&n) && count == 2 * n + 5),
        _ => false,
    };
    arity && fields.all(expression)
}

fn index(value: &str) -> bool {
    !value.is_empty() && value.bytes().all(|b| b.is_ascii_digit()) && !value.starts_with('0')
}

// Validate the operand/operator sequence without recursion or expression evaluation.
fn expression(text: &str) -> bool {
    let mut chars = text.bytes().filter(|b| !b.is_ascii_whitespace()).peekable();
    let mut depth = 0usize;
    let mut operand = true;
    while let Some(c) = chars.next() {
        if operand {
            match c {
                b'(' => depth += 1,
                b'+' | b'-' => {}
                b'$' => {
                    if !chars.next().is_some_and(|b| matches!(b, b'1'..=b'9')) {
                        return false;
                    }
                    while chars.next_if(u8::is_ascii_digit).is_some() {}
                    operand = false;
                }
                b'0'..=b'9' | b'.' => {
                    let mut digit = c.is_ascii_digit();
                    let mut dot = c == b'.';
                    while let Some(b) = chars.next_if(|b| b.is_ascii_digit() || *b == b'.') {
                        if b == b'.' && dot {
                            return false;
                        }
                        dot |= b == b'.';
                        digit |= b.is_ascii_digit();
                    }
                    if !digit {
                        return false;
                    }
                    operand = false;
                }
                _ => return false,
            }
        } else {
            match c {
                b')' if depth > 0 => depth -= 1,
                b'+' | b'-' | b'x' | b'/' => operand = true,
                _ => return false,
            }
        }
    }
    !operand && depth == 0
}
