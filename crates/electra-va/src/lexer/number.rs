use super::*;
use std::borrow::Cow;

fn digits(s: &str) -> Cow<'_, str> {
    if s.contains('_') {
        Cow::Owned(s.replace('_', ""))
    } else {
        Cow::Borrowed(s)
    }
}

/// Parse once, after applying a scale suffix as a decimal exponent. Multiplying two
/// rounded binary numbers can change equality (3n vs 3e-9), or overflow before scaling.
fn real(text: &str, span: Span, map: &SourceMap, source: &str) -> Result<TokenKind> {
    let invalid = || {
        Diagnostic::new(
            DiagnosticKind::Lexer,
            span,
            format!(
                "invalid or out-of-range real literal `{}`",
                &source[span.start..span.end]
            ),
        )
        .with_source_map(map, source)
    };
    let value = text.parse::<f64>().map_err(|_| invalid())?;
    if !value.is_finite()
        || (value == 0.
            && text
                .bytes()
                .take_while(|b| !matches!(b, b'e' | b'E'))
                .any(|b| matches!(b, b'1'..=b'9')))
    {
        return Err(invalid());
    }
    Ok(TokenKind::RealLit(value))
}

pub(super) fn scan_number(
    source: &str,
    start: usize,
    map: &SourceMap,
) -> Result<(TokenKind, usize)> {
    let bytes = source.as_bytes();
    let len = bytes.len();
    let mut i = start;

    // Optional hexadecimal integer literal `0x...` / `0X...`.
    if bytes[i] == b'0' && i + 1 < len && (bytes[i + 1] == b'x' || bytes[i + 1] == b'X') {
        i += 2;
        let hex_start = i;
        while i < len && (bytes[i].is_ascii_hexdigit() || bytes[i] == b'_') {
            i += 1;
        }
        if i < len && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
            let mut bad_end = i;
            while bad_end < len
                && (bytes[bad_end].is_ascii_alphanumeric() || bytes[bad_end] == b'_')
            {
                bad_end += 1;
            }
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, bad_end),
                format!(
                    "unexpected suffix in hexadecimal literal `{}`",
                    &source[start..bad_end]
                ),
            )
            .with_source_map(map, source));
        }
        let cleaned = digits(&source[hex_start..i]);
        if cleaned.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                "expected hexadecimal digits after `0x`",
            )
            .with_source_map(map, source));
        }
        let val = i64::from_str_radix(&cleaned, 16).map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid hexadecimal literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        return Ok((TokenKind::IntLit(val), i));
    }

    let mut is_real = false;
    while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
        i += 1;
    }
    if i < len && bytes[i] == b'.' {
        is_real = true;
        i += 1;
        while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
            i += 1;
        }
    }

    // Scientific exponent `e`/`E` vs single-letter Verilog-A / SPICE scale factor.
    if i < len && (bytes[i] == b'e' || bytes[i] == b'E') {
        is_real = true;
        i += 1;
        if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
            i += 1;
        }
        let exp_start = i;
        while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
            i += 1;
        }
        if i == exp_start {
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("expected exponent digits in `{}`", &source[start..i]),
            )
            .with_source_map(map, source));
        }
    } else if i < len && bytes[i].is_ascii_alphabetic() {
        let suffix_start = i;
        while i < len && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
            i += 1;
        }
        let suffix = &source[suffix_start..i];
        let scale_factor = match suffix {
            "T" => "e12",
            "G" => "e9",
            "M" => "e6",
            "K" | "k" => "e3",
            "m" => "e-3",
            "u" => "e-6",
            "n" => "e-9",
            "p" => "e-12",
            "f" => "e-15",
            "a" => "e-18",
            _ => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Lexer,
                    Span::new(start, i),
                    format!("unknown numeric scale suffix `{suffix}`"),
                )
                .with_source_map(map, source));
            }
        };
        let mut literal = digits(&source[start..suffix_start]).into_owned();
        literal.push_str(scale_factor);
        return Ok((real(&literal, Span::new(start, i), map, source)?, i));
    }

    // Reject stray trailing identifier characters after an exponent (e.g. `1e3foo`).
    if i < len && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
        let bad_end = {
            let mut k = i;
            while k < len && (bytes[k].is_ascii_alphanumeric() || bytes[k] == b'_') {
                k += 1;
            }
            k
        };
        return Err(Diagnostic::new(
            DiagnosticKind::Lexer,
            Span::new(start, bad_end),
            format!(
                "unexpected suffix in numeric literal `{}`",
                &source[start..bad_end]
            ),
        )
        .with_source_map(map, source));
    }

    let cleaned = digits(&source[start..i]);
    if is_real {
        Ok((real(&cleaned, Span::new(start, i), map, source)?, i))
    } else {
        let val = cleaned.parse::<i64>().map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid integer literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        Ok((TokenKind::IntLit(val), i))
    }
}
