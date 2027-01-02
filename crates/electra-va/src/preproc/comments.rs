use super::*;
/// Strip `//` line comments and `/* ... */` block comments from `source` while preserving line
/// numbers (every `\n` inside a block comment is retained) and leaving string literals intact.
pub fn strip_comments(source: &str) -> Result<String> {
    let map = SourceMap::new("<input>", source);
    strip_comments_with_map(source, &map)
}

fn is_directive_keyword(name: &str) -> bool {
    matches!(
        name,
        "ifdef"
            | "ifndef"
            | "elsif"
            | "else"
            | "endif"
            | "define"
            | "undef"
            | "include"
            | "resetall"
            | "timescale"
            | "default_discipline"
            | "default_transition"
            | "pragma"
    )
}

pub(super) fn strip_comments_with_map(source: &str, map: &SourceMap) -> Result<String> {
    let bytes = source.as_bytes();
    let len = bytes.len();
    let mut out = String::with_capacity(len);
    let mut i = 0;
    let mut line_has_non_ws = false;
    let mut in_directive_line = false;
    let mut deferred_newlines = 0usize;
    let mut cur_line_start = 0usize;

    while i < len {
        match bytes[i] {
            b'"' => {
                line_has_non_ws = true;
                let start = i;
                let mut state = quotes::Quotes::default();
                state.feed(bytes[i]);
                i += 1;
                while i < len && state.inside {
                    if in_directive_line
                        && bytes[i] == b'\\'
                        && let Some(next) = quotes::splice(bytes, i)
                    {
                        i = next;
                        continue;
                    }
                    state.feed(bytes[i]);
                    i += 1;
                }
                out.push_str(&source[start..i]);
            }
            b'/' if i + 1 < len && bytes[i + 1] == b'/' => {
                i += 2;
                while i < len && bytes[i] != b'\n' {
                    i += 1;
                }
            }
            b'/' if i + 1 < len && bytes[i + 1] == b'*' => {
                let start = i;
                i += 2;
                let mut closed = false;
                // Emit a single space so adjacent tokens separated by `/*...*/` do not merge.
                out.push(' ');
                while i + 1 < len {
                    if bytes[i] == b'*' && bytes[i + 1] == b'/' {
                        i += 2;
                        closed = true;
                        break;
                    }
                    if bytes[i] == b'\n' {
                        if in_directive_line {
                            deferred_newlines += 1;
                        } else {
                            out.push('\n');
                            line_has_non_ws = false;
                            cur_line_start = out.len();
                        }
                    }
                    i += 1;
                }
                if !closed {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Preprocessor,
                        Span::new(start, len),
                        "unterminated block comment `/*`",
                    )
                    .with_source_map(map, source));
                }
            }
            b'\n' => {
                let continued = in_directive_line
                    && out[cur_line_start..]
                        .trim_end_matches([' ', '\t', '\r'])
                        .ends_with('\\');
                out.push('\n');
                if in_directive_line && !continued {
                    for _ in 0..deferred_newlines {
                        out.push('\n');
                    }
                    deferred_newlines = 0;
                    in_directive_line = false;
                }
                line_has_non_ws = false;
                cur_line_start = out.len();
                i += 1;
            }
            b' ' | b'\t' | b'\r' => {
                out.push(bytes[i] as char);
                i += 1;
            }
            b'`' if !line_has_non_ws => {
                let (dir, _) = split_ident(&source[i + 1..]);
                if is_directive_keyword(dir) {
                    in_directive_line = true;
                }
                line_has_non_ws = true;
                out.push('`');
                i += 1;
            }
            _ => {
                let ch = source[i..].chars().next().expect("valid UTF-8 char");
                line_has_non_ws |= !ch.is_whitespace();
                out.push(ch);
                i += ch.len_utf8();
            }
        }
    }
    out.extend(std::iter::repeat_n('\n', deferred_newlines));
    Ok(out)
}
