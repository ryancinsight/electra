use super::*;

fn update_in_string(in_string: &mut bool, s: &str) {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if *in_string {
            if bytes[i] == b'\\' && i + 1 < bytes.len() {
                i += 2;
                continue;
            }
            if bytes[i] == b'"' {
                *in_string = false;
            }
        } else if bytes[i] == b'"' {
            *in_string = true;
        }
        i += 1;
    }
}

pub(super) fn collect_continued_line(
    source: &str,
    initial_tail: &str,
    mut next_pos: usize,
    initial_has_nl: bool,
) -> (String, usize, usize) {
    let mut buf = String::new();
    let mut current = initial_tail;
    let mut newlines = usize::from(initial_has_nl);
    let mut in_string = false;
    let bytes = source.as_bytes();
    let len = bytes.len();

    loop {
        let trimmed_end = current.trim_end_matches([' ', '\t']);
        if let Some(without_bs) = trimmed_end.strip_suffix('\\') {
            buf.push_str(without_bs);
            update_in_string(&mut in_string, without_bs);
            if next_pos >= len {
                break;
            }
            let line_start = next_pos;
            let mut line_end = line_start;
            while line_end < len && bytes[line_end] != b'\n' {
                line_end += 1;
            }
            let has_nl = line_end < len && bytes[line_end] == b'\n';
            next_pos = if has_nl { line_end + 1 } else { line_end };
            if has_nl {
                newlines += 1;
            }
            let next_current = source[line_start..line_end].trim_end_matches('\r');
            let prev_has_ws = without_bs.is_empty()
                || without_bs
                    .as_bytes()
                    .last()
                    .is_some_and(u8::is_ascii_whitespace);
            let next_has_ws = next_current.is_empty()
                || next_current
                    .as_bytes()
                    .first()
                    .is_some_and(u8::is_ascii_whitespace);
            if !in_string && !prev_has_ws && !next_has_ws {
                buf.push(' ');
            }
            current = next_current;
        } else {
            buf.push_str(current);
            break;
        }
    }
    (buf, next_pos, newlines)
}

pub(super) fn parse_include_path(
    raw: &str,
    span: Span,
    map: &SourceMap,
    source: &str,
) -> Result<String> {
    let trimmed = raw.trim();
    let parsed = if let Some(rest) = trimmed.strip_prefix('"')
        && let Some(end) = rest.find('"')
    {
        Some((&rest[..end], &rest[end + 1..]))
    } else if let Some(rest) = trimmed.strip_prefix('<')
        && let Some(end) = rest.find('>')
    {
        Some((&rest[..end], &rest[end + 1..]))
    } else {
        None
    };
    if let Some((path, trailing)) = parsed {
        if !trailing.trim().is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Preprocessor,
                span,
                "unexpected trailing tokens after `` `include `` path",
            )
            .with_source_map(map, source));
        }
        return Ok(path.to_owned());
    }
    Err(Diagnostic::new(
        DiagnosticKind::Preprocessor,
        span,
        "expected quoted `\"file\"` or `<file>` path after `` `include ``",
    )
    .with_source_map(map, source))
}
