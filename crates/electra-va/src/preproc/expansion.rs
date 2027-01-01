use super::*;
impl Engine<'_> {
    pub(super) fn parse_and_insert_define(
        &mut self,
        after_define: &str,
        span: Span,
        map: &SourceMap,
        source: &str,
    ) -> Result<()> {
        let rest = after_define.trim_start();
        let (name, tail) = split_ident(rest);
        if name.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Preprocessor,
                span,
                "expected macro name after `` `define ``",
            )
            .with_source_map(map, source));
        }
        // Per IEEE 1364-2005, a function-like macro MUST have `(` immediately adjacent to NAME.
        if let Some(after_lparen) = tail.strip_prefix('(') {
            let Some(close_idx) = after_lparen.find(')') else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Preprocessor,
                    span,
                    format!("unterminated parameter list in macro `` `{name} ``"),
                )
                .with_source_map(map, source));
            };
            let params_str = &after_lparen[..close_idx];
            let mut params = Vec::new();
            let mut seen = BTreeSet::new();
            if !params_str.trim().is_empty() {
                for raw in params_str.split(',') {
                    let p = raw.trim();
                    if !is_valid_ident(p) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Preprocessor,
                            span,
                            format!("invalid macro parameter `{p}` in `` `{name} ``"),
                        )
                        .with_source_map(map, source));
                    }
                    if !seen.insert(p) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Preprocessor,
                            span,
                            format!("duplicate macro parameter `{p}`"),
                        )
                        .with_source_map(map, source));
                    }
                    params.push(p.to_owned());
                }
            }
            let body = after_lparen[close_idx + 1..].trim_start().to_owned();
            self.macros.insert(
                name.to_owned(),
                MacroDef {
                    params: Some(params),
                    body,
                },
            );
        } else {
            let body = tail.trim_start().to_owned();
            self.macros
                .insert(name.to_owned(), MacroDef { params: None, body });
        }
        Ok(())
    }

    pub(super) fn has_unclosed_macro_call(&self, text: &str) -> bool {
        let bytes = text.as_bytes();
        let len = bytes.len();
        let mut i = 0;
        while i < len {
            match bytes[i] {
                b'"' => {
                    i += 1;
                    while i < len {
                        if bytes[i] == b'\\' && i + 1 < len {
                            i += 2;
                        } else if bytes[i] == b'"' {
                            i += 1;
                            break;
                        } else {
                            i += 1;
                        }
                    }
                }
                b'`' => {
                    i += 1;
                    let (name, _) = split_ident(&text[i..]);
                    i += name.len();
                    if let Some(def) = self.macros.get(name)
                        && def.params.is_some()
                    {
                        let mut j = i;
                        while j < len && matches!(bytes[j], b' ' | b'\t' | b'\r' | b'\n') {
                            j += 1;
                        }
                        if j == len {
                            return true;
                        }
                        if bytes[j] == b'(' {
                            j += 1;
                            let mut depth = 1usize;
                            while j < len && depth > 0 {
                                match bytes[j] {
                                    b'"' => {
                                        j += 1;
                                        while j < len {
                                            if bytes[j] == b'\\' && j + 1 < len {
                                                j += 2;
                                            } else if bytes[j] == b'"' {
                                                j += 1;
                                                break;
                                            } else {
                                                j += 1;
                                            }
                                        }
                                    }
                                    b'(' => {
                                        depth += 1;
                                        j += 1;
                                    }
                                    b')' => {
                                        depth -= 1;
                                        j += 1;
                                    }
                                    _ => j += 1,
                                }
                            }
                            if depth > 0 {
                                return true;
                            }
                            i = j;
                        }
                    }
                }
                _ => i += 1,
            }
        }
        false
    }

    pub(super) fn expand_text(
        &self,
        text: &str,
        base_offset: usize,
        depth: usize,
        active_macros: &mut BTreeSet<String>,
        map: &SourceMap,
        source: &str,
    ) -> Result<String> {
        if depth > self.options.max_macro_depth {
            return Err(Diagnostic::new(
                DiagnosticKind::Preprocessor,
                Span::point(base_offset),
                format!(
                    "macro expansion depth exceeded limit ({})",
                    self.options.max_macro_depth
                ),
            )
            .with_source_map(map, source));
        }
        let bytes = text.as_bytes();
        let len = bytes.len();
        let mut out = String::with_capacity(len);
        let mut i = 0;

        while i < len {
            match bytes[i] {
                b'"' => {
                    let start = i;
                    i += 1;
                    while i < len {
                        if bytes[i] == b'\\' && i + 1 < len {
                            i += 2;
                        } else if bytes[i] == b'"' {
                            i += 1;
                            break;
                        } else {
                            i += 1;
                        }
                    }
                    out.push_str(&text[start..i]);
                }
                b'`' => {
                    let tick_pos = i;
                    i += 1;
                    let (name, _) = split_ident(&text[i..]);
                    if name.is_empty() {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Preprocessor,
                            Span::new(base_offset + tick_pos, base_offset + tick_pos + 1),
                            "expected macro name after `` ` ``",
                        )
                        .with_source_map(map, source));
                    }
                    i += name.len();
                    let call_span = Span::new(base_offset + tick_pos, base_offset + i);
                    let Some(def) = self.macros.get(name) else {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Preprocessor,
                            call_span,
                            format!("undefined macro `` `{name} ``"),
                        )
                        .with_source_map(map, source));
                    };
                    if active_macros.contains(name) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Preprocessor,
                            call_span,
                            format!("recursive macro expansion detected for `` `{name} ``"),
                        )
                        .with_source_map(map, source));
                    }

                    let substituted = if let Some(params) = &def.params {
                        // Skip whitespace before `(` in macro invocation (including multiline calls).
                        let mut j = i;
                        while j < len && matches!(bytes[j], b' ' | b'\t' | b'\r' | b'\n') {
                            j += 1;
                        }
                        if j >= len || bytes[j] != b'(' {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                call_span,
                                format!(
                                    "function-like macro `` `{name} `` requires an argument list `(...)`"
                                ),
                            )
                            .with_source_map(map, source));
                        }
                        let (mut raw_args, after_rparen) =
                            parse_macro_args(text, j, base_offset, call_span, map, source)?;
                        i = after_rparen;
                        // A single-parameter macro invoked as `` `F() `` passes one empty argument.
                        if params.len() == 1 && raw_args.is_empty() {
                            raw_args.push(String::new());
                        }
                        if raw_args.len() != params.len() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                Span::new(base_offset + tick_pos, base_offset + i),
                                format!(
                                    "macro `` `{name} `` expects {} argument(s), got {}",
                                    params.len(),
                                    raw_args.len()
                                ),
                            )
                            .with_source_map(map, source));
                        }
                        let mut expanded_args = Vec::with_capacity(raw_args.len());
                        for arg in raw_args {
                            expanded_args.push(self.expand_text(
                                &arg,
                                base_offset + tick_pos,
                                depth + 1,
                                active_macros,
                                map,
                                source,
                            )?);
                        }
                        substitute_params(&def.body, params, &expanded_args)
                    } else {
                        def.body.clone()
                    };

                    active_macros.insert(name.to_owned());
                    let reexpanded = self.expand_text(
                        &substituted,
                        base_offset + tick_pos,
                        depth + 1,
                        active_macros,
                        map,
                        source,
                    )?;
                    active_macros.remove(name);
                    out.push_str(&reexpanded);
                }
                _ => {
                    let ch = text[i..].chars().next().expect("valid UTF-8");
                    out.push(ch);
                    i += ch.len_utf8();
                }
            }
        }
        Ok(out)
    }
}

fn parse_macro_args(
    text: &str,
    lparen_idx: usize,
    base_offset: usize,
    call_span: Span,
    map: &SourceMap,
    source: &str,
) -> Result<(Vec<String>, usize)> {
    let bytes = text.as_bytes();
    let len = bytes.len();
    let mut i = lparen_idx + 1;
    let mut depth = 1usize;
    let mut args = Vec::new();
    let mut cur_start = i;

    while i < len {
        match bytes[i] {
            b'"' => {
                i += 1;
                while i < len {
                    if bytes[i] == b'\\' && i + 1 < len {
                        i += 2;
                    } else if bytes[i] == b'"' {
                        i += 1;
                        break;
                    } else {
                        i += 1;
                    }
                }
            }
            b'(' => {
                depth += 1;
                i += 1;
            }
            b')' => {
                depth -= 1;
                if depth == 0 {
                    let arg = text[cur_start..i].trim();
                    if !args.is_empty() || !arg.is_empty() {
                        args.push(arg.to_owned());
                    }
                    return Ok((args, i + 1));
                }
                i += 1;
            }
            b',' if depth == 1 => {
                args.push(text[cur_start..i].trim().to_owned());
                i += 1;
                cur_start = i;
            }
            _ => i += 1,
        }
    }

    Err(Diagnostic::new(
        DiagnosticKind::Preprocessor,
        Span::new(call_span.start, base_offset + len),
        "unterminated macro argument list (missing `)`)",
    )
    .with_source_map(map, source))
}

fn substitute_params(body: &str, params: &[String], args: &[String]) -> String {
    let bytes = body.as_bytes();
    let len = bytes.len();
    let mut out = String::with_capacity(body.len());
    let mut i = 0;

    while i < len {
        if bytes[i] == b'"' {
            let start = i;
            i += 1;
            while i < len {
                if bytes[i] == b'\\' && i + 1 < len {
                    i += 2;
                } else if bytes[i] == b'"' {
                    i += 1;
                    break;
                } else {
                    i += 1;
                }
            }
            out.push_str(&body[start..i]);
        } else if (bytes[i] == b'$' || bytes[i] == b'`')
            && i + 1 < len
            && is_ident_start(bytes[i + 1])
        {
            // Keep system identifiers (`$vt`, `$temperature`) and nested macro names (`` `FOO ``)
            // intact so a parameter sharing their name never corrupts them.
            let start = i;
            i += 2;
            while i < len && is_ident_continue(bytes[i]) {
                i += 1;
            }
            out.push_str(&body[start..i]);
        } else if bytes[i].is_ascii_digit()
            || (bytes[i] == b'.' && i + 1 < len && bytes[i + 1].is_ascii_digit())
        {
            // Keep numeric literals intact (including `0x...`, `1.0e-3`, and SPICE scale suffixes
            // like `10u` or `1m`) so parameter names like `e`, `u`, `m`, `n` never corrupt numbers.
            let start = i;
            if bytes[i] == b'0' && i + 1 < len && (bytes[i + 1] == b'x' || bytes[i + 1] == b'X') {
                i += 2;
                while i < len && (bytes[i].is_ascii_hexdigit() || bytes[i] == b'_') {
                    i += 1;
                }
            } else {
                while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
                    i += 1;
                }
                if i < len && bytes[i] == b'.' {
                    i += 1;
                    while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
                        i += 1;
                    }
                }
                if i < len && (bytes[i] == b'e' || bytes[i] == b'E') {
                    i += 1;
                    if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
                        i += 1;
                    }
                    while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
                        i += 1;
                    }
                } else if i < len && bytes[i].is_ascii_alphabetic() {
                    while i < len && is_ident_continue(bytes[i]) {
                        i += 1;
                    }
                }
            }
            out.push_str(&body[start..i]);
        } else if is_ident_start(bytes[i]) {
            let start = i;
            i += 1;
            while i < len && is_ident_continue(bytes[i]) {
                i += 1;
            }
            let ident = &body[start..i];
            if let Some(idx) = params.iter().position(|p| p == ident) {
                out.push_str(&args[idx]);
            } else {
                out.push_str(ident);
            }
        } else {
            let ch = body[i..].chars().next().expect("valid UTF-8");
            out.push(ch);
            i += ch.len_utf8();
        }
    }
    out
}

pub(super) fn split_ident(s: &str) -> (&str, &str) {
    let bytes = s.as_bytes();
    if bytes.is_empty() || !is_ident_start(bytes[0]) {
        return ("", s);
    }
    let mut i = 1;
    while i < bytes.len() && is_ident_continue(bytes[i]) {
        i += 1;
    }
    (&s[..i], &s[i..])
}

pub(super) fn is_valid_ident(s: &str) -> bool {
    let bytes = s.as_bytes();
    !bytes.is_empty()
        && is_ident_start(bytes[0])
        && bytes[1..].iter().all(|&b| is_ident_continue(b))
}

#[inline]
fn is_ident_start(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'_'
}

#[inline]
fn is_ident_continue(b: u8) -> bool {
    b.is_ascii_alphanumeric() || matches!(b, b'_' | b'$')
}
