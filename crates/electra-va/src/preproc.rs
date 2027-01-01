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

fn strip_comments_with_map(source: &str, map: &SourceMap) -> Result<String> {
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
                line_has_non_ws = true;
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
                        if !after_dir.trim().is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "unexpected trailing tokens after `` `else ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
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
                        if !after_dir.trim().is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Preprocessor,
                                dir_span,
                                "unexpected trailing tokens after `` `endif ``",
                            )
                            .with_source_map(&clean_map, &stripped));
                        }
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
}

mod expansion;
mod lines;
use expansion::{is_valid_ident, split_ident};
use lines::{collect_continued_line, parse_include_path};
