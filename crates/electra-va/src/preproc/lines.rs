use super::*;
pub(super) fn collect_continued_line(
    source: &str,
    initial_tail: &str,
    mut next_pos: usize,
    initial_has_nl: bool,
) -> (String, usize, usize) {
    let mut buf = String::new();
    let mut current = initial_tail;
    let mut newlines = usize::from(initial_has_nl);
    let bytes = source.as_bytes();
    let len = bytes.len();

    loop {
        let trimmed_end = current.trim_end_matches([' ', '\t']);
        if let Some(without_bs) = trimmed_end.strip_suffix('\\') {
            buf.push_str(without_bs);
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
            current = source[line_start..line_end].trim_end_matches('\r');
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
    if let Some(rest) = trimmed.strip_prefix('"')
        && let Some(end) = rest.find('"')
    {
        return Ok(rest[..end].to_owned());
    }
    if let Some(rest) = trimmed.strip_prefix('<')
        && let Some(end) = rest.find('>')
    {
        return Ok(rest[..end].to_owned());
    }
    Err(Diagnostic::new(
        DiagnosticKind::Preprocessor,
        span,
        "expected quoted `\"file\"` or `<file>` path after `` `include ``",
    )
    .with_source_map(map, source))
}
