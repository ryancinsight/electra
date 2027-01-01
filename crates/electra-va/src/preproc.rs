//! Verilog-A preprocessor supporting `` `define `` (object and function-like macros with
//! recursion guard), `` `undef ``, nested `` `ifdef ``/`` `ifndef ``/`` `elsif ``/`` `else ``/`` `endif ``,
//! `` `include `` via safe [`IncludeResolver`], and line-preserving comment stripping.

use std::collections::{BTreeMap, BTreeSet};

use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::span::{SourceMap, Span};

/// Safe, filesystem-agnostic resolver for Verilog-A `` `include `` directives.
pub trait IncludeResolver {
    /// Resolve an include path referenced from optional `from_file`, returning the included
    /// source text or an error message.
    fn resolve(&self, path: &str, from_file: Option<&str>) -> std::result::Result<String, String>;
}

/// Default [`IncludeResolver`] that rejects all `` `include `` directives.
#[derive(Clone, Copy, Debug, Default)]
pub struct NoIncludes;

impl IncludeResolver for NoIncludes {
    fn resolve(&self, path: &str, _from_file: Option<&str>) -> std::result::Result<String, String> {
        Err(format!("includes are disabled; cannot resolve `{path}`"))
    }
}

/// In-memory [`IncludeResolver`] backed by a map of logical paths to source strings.
#[derive(Clone, Debug, Default)]
pub struct MemoryIncludeResolver {
    files: BTreeMap<String, String>,
}

impl MemoryIncludeResolver {
    /// Construct an empty in-memory include map.
    #[must_use]
    pub fn new() -> Self {
        Self {
            files: BTreeMap::new(),
        }
    }

    /// Insert a virtual include file `path` with text `content`.
    pub fn insert(&mut self, path: impl Into<String>, content: impl Into<String>) -> &mut Self {
        self.files.insert(path.into(), content.into());
        self
    }

    /// Builder-style insertion returning `self`.
    #[must_use]
    pub fn with_file(mut self, path: impl Into<String>, content: impl Into<String>) -> Self {
        self.insert(path, content);
        self
    }
}

impl IncludeResolver for MemoryIncludeResolver {
    fn resolve(&self, path: &str, _from_file: Option<&str>) -> std::result::Result<String, String> {
        self.files
            .get(path)
            .cloned()
            .ok_or_else(|| format!("include file `{path}` not found"))
    }
}

/// Configuration for [`preprocess`].
#[derive(Clone, Debug)]
pub struct PreprocOptions {
    /// Maximum nested macro expansion depth before returning a recursion error (default `64`).
    pub max_macro_depth: usize,
    /// Maximum nested `` `include `` depth before returning a cycle error (default `32`).
    pub max_include_depth: usize,
    /// Predefined object-like macros (e.g. `{"__VAMS_COMPACT_MODELING__": "1"}`).
    pub initial_defines: BTreeMap<String, String>,
    /// Logical file name attached to diagnostics.
    pub file_name: String,
}

impl Default for PreprocOptions {
    fn default() -> Self {
        Self {
            max_macro_depth: 64,
            max_include_depth: 32,
            initial_defines: BTreeMap::new(),
            file_name: "<input>".to_owned(),
        }
    }
}

#[derive(Clone, Debug)]
struct MacroDef {
    params: Option<Vec<String>>,
    body: String,
}

#[derive(Clone, Copy, Debug)]
struct CondFrame {
    parent_active: bool,
    branch_taken: bool,
    currently_active: bool,
    saw_else: bool,
    open_span: Span,
}

/// Strip `//` line comments and `/* ... */` block comments from `source` while preserving line
/// numbers (every `\n` inside a block comment is retained) and leaving string literals intact.
pub fn strip_comments(source: &str) -> Result<String> {
    let map = SourceMap::new("<input>", source);
    strip_comments_with_map(source, &map)
}

fn strip_comments_with_map(source: &str, map: &SourceMap) -> Result<String> {
    let bytes = source.as_bytes();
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
                        out.push('\n');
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
            _ => {
                let ch = source[i..].chars().next().expect("valid UTF-8 char");
                out.push(ch);
                i += ch.len_utf8();
            }
        }
    }
    Ok(out)
}

/// Preprocess `source` with default [`PreprocOptions`] and [`NoIncludes`].
pub fn preprocess_str(source: &str) -> Result<String> {
    preprocess(source, &NoIncludes, &PreprocOptions::default())
}

/// Preprocess Verilog-A `source` using `resolver` for `` `include `` directives and `options`.
pub fn preprocess(
    source: &str,
    resolver: &dyn IncludeResolver,
    options: &PreprocOptions,
) -> Result<String> {
    let mut macros = BTreeMap::new();
    for (k, v) in &options.initial_defines {
        macros.insert(
            k.clone(),
            MacroDef {
                params: None,
                body: v.clone(),
            },
        );
    }
    let mut engine = Engine {
        resolver,
        options,
        macros,
    };
    engine.process_unit(source, &options.file_name, 0)
}

struct Engine<'a> {
    resolver: &'a dyn IncludeResolver,
    options: &'a PreprocOptions,
    macros: BTreeMap<String, MacroDef>,
}

impl Engine<'_> {
    fn process_unit(&mut self, raw_source: &str, file_name: &str, depth: usize) -> Result<String> {
        let map = SourceMap::new(file_name, raw_source);
        let stripped = strip_comments_with_map(raw_source, &map)?;
        let clean_map = SourceMap::new(file_name, &stripped);

        let mut output = String::with_capacity(stripped.len());
        let mut cond_stack: Vec<CondFrame> = Vec::new();

        // Walk logical lines, tracking byte offsets into `stripped`.
        let mut pos = 0usize;
        let bytes = stripped.as_bytes();
        let len = bytes.len();

        while pos < len {
            let line_start = pos;
            let mut line_end = pos;
            while line_end < len && bytes[line_end] != b'\n' {
                line_end += 1;
            }
            let has_newline = line_end < len && bytes[line_end] == b'\n';
            let next_pos = if has_newline { line_end + 1 } else { line_end };
            let line = stripped[line_start..line_end].trim_end_matches('\r');
            let trimmed = line.trim_start();
            let active = cond_stack.last().is_none_or(|f| f.currently_active);

            if let Some(rest_after_tick) = trimmed.strip_prefix('`') {
                let (directive, after_dir) = split_ident(rest_after_tick);
                let dir_span = Span::new(line_start, line_end);
                match directive {
                    "ifdef" | "ifndef" => {
                        let name = after_dir.trim();
                        if !is_valid_ident(name) {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                format!("expected macro identifier after `{directive}`"),
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
                        let defined = self.macros.contains_key(name);
                        let cond = if directive == "ifdef" {
                            defined
                        } else {
                            !defined
                        };
                        let currently_active = active && cond;
                        cond_stack.push(CondFrame {
                            parent_active: active,
                            branch_taken: currently_active,
                            currently_active,
                            saw_else: false,
                            open_span: dir_span,
                        });
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "elsif" => {
                        let Some(frame) = cond_stack.last_mut() else {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "unexpected `` `elsif `` without matching `` `ifdef ``/`` `ifndef ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        };
                        if frame.saw_else {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "`` `elsif `` cannot appear after `` `else ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
                        let name = after_dir.trim();
                        if !is_valid_ident(name) {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "expected macro identifier after `` `elsif ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
                        let cond = self.macros.contains_key(name);
                        if frame.parent_active && !frame.branch_taken && cond {
                            frame.currently_active = true;
                            frame.branch_taken = true;
                        } else {
                            frame.currently_active = false;
                        }
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "else" => {
                        let Some(frame) = cond_stack.last_mut() else {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "unexpected `` `else `` without matching `` `ifdef ``/`` `ifndef ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        };
                        if frame.saw_else {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "duplicate `` `else `` directive",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
                        frame.saw_else = true;
                        frame.currently_active = frame.parent_active && !frame.branch_taken;
                        if frame.currently_active {
                            frame.branch_taken = true;
                        }
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "endif" => {
                        if cond_stack.pop().is_none() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "unexpected `` `endif `` without matching `` `ifdef ``/`` `ifndef ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "define" => {
                        // Collect any backslash-continued lines for the macro body.
                        let (full_body_tail, new_pos, extra_newlines) =
                            collect_continued_line(&stripped, after_dir, next_pos, has_newline);
                        if active {
                            self.parse_and_insert_define(
                                &full_body_tail,
                                dir_span,
                                &clean_map,
                                &stripped,
                            )?;
                        }
                        for _ in 0..extra_newlines {
                            output.push('\n');
                        }
                        pos = new_pos;
                        continue;
                    }
                    "undef" => {
                        if active {
                            let name = after_dir.trim();
                            if !is_valid_ident(name) {
                                return Err(Diagnostic::new(
                                    DiagnosticKind::Preprocessor,
                                    dir_span,
                                    "expected macro identifier after `` `undef ``",
                                )
                                .with_source_map(&clean_map, &stripped));
                            }
                            self.macros.remove(name);
                        }
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "include" => {
                        if active {
                            let inc_path =
                                parse_include_path(after_dir, dir_span, &clean_map, &stripped)?;
                            if depth >= self.options.max_include_depth {
                                return Err(Diagnostic::new(
                                    DiagnosticKind::Preprocessor,
                                    dir_span,
                                    format!(
                                        "include depth exceeded limit ({}) while including `{inc_path}`",
                                        self.options.max_include_depth
                                    ),
                                )
                                .with_source_map(&clean_map, &stripped));
                            }
                            let included = self
                                .resolver
                                .resolve(&inc_path, Some(file_name))
                                .map_err(|msg| {
                                    Diagnostic::new(DiagnosticKind::Preprocessor, dir_span, msg)
                                        .with_source_map(&clean_map, &stripped)
                                })?;
                            let expanded = self.process_unit(&included, &inc_path, depth + 1)?;
                            output.push_str(&expanded);
                            if !expanded.ends_with('\n') && has_newline {
                                output.push('\n');
                            }
                        } else if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    "resetall" | "timescale" | "default_discipline" | "default_transition"
                    | "pragma" => {
                        if has_newline {
                            output.push('\n');
                        }
                        pos = next_pos;
                        continue;
                    }
                    _ => {
                        // Not a directive — could be a macro invocation starting the line (e.g. `` `FOO ``)!
                    }
                }
            }

            if active {
                let mut chunk_end = line_end;
                let mut chunk_next_pos = next_pos;
                let mut chunk_has_nl = has_newline;
                let mut interior_newlines = 0usize;
                while chunk_next_pos < len
                    && self.has_unclosed_macro_call(&stripped[line_start..chunk_end])
                {
                    let mut nl_end = chunk_next_pos;
                    while nl_end < len && bytes[nl_end] != b'\n' {
                        nl_end += 1;
                    }
                    chunk_end = nl_end;
                    chunk_has_nl = nl_end < len && bytes[nl_end] == b'\n';
                    chunk_next_pos = if chunk_has_nl { nl_end + 1 } else { nl_end };
                    interior_newlines += 1;
                }
                let raw_chunk = stripped[line_start..chunk_end].trim_end_matches('\r');
                let mut active_set = BTreeSet::new();
                let expanded = self.expand_text(
                    raw_chunk,
                    line_start,
                    0,
                    &mut active_set,
                    &clean_map,
                    &stripped,
                )?;
                output.push_str(&expanded);
                let expanded_nls = expanded.bytes().filter(|&b| b == b'\n').count();
                for _ in expanded_nls..interior_newlines {
                    output.push('\n');
                }
                if chunk_has_nl {
                    output.push('\n');
                }
                pos = chunk_next_pos;
                continue;
            }
            if has_newline {
                output.push('\n');
            }
            pos = next_pos;
        }

        if let Some(unclosed) = cond_stack.pop() {
            return Err(Diagnostic::new(
                DiagnosticKind::Preprocessor,
                unclosed.open_span,
                "unterminated `` `ifdef ``/`` `ifndef `` block (missing `` `endif ``)",
            )
            .with_source_map(&clean_map, &stripped));
        }

        Ok(output)
    }

    fn parse_and_insert_define(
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

    fn has_unclosed_macro_call(&self, text: &str) -> bool {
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
                        if j < len && bytes[j] == b'(' {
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

    fn expand_text(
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

fn collect_continued_line(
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

fn parse_include_path(raw: &str, span: Span, map: &SourceMap, source: &str) -> Result<String> {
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

fn split_ident(s: &str) -> (&str, &str) {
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

fn is_valid_ident(s: &str) -> bool {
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
    b.is_ascii_alphanumeric() || b == b'_'
}
