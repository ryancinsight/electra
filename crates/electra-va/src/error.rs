//! Structured frontend diagnostics with span, file, and 1-based line/column rendering.

use std::fmt;

use crate::span::{LineCol, SourceMap, Span};

/// Compiler stage that emitted a [`Diagnostic`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DiagnosticKind {
    /// Error during Verilog-A preprocessing (`` `define ``, `` `ifdef ``, `` `include ``).
    Preprocessor,
    /// Error during lexical tokenization.
    Lexer,
    /// Error during recursive-descent or Pratt expression parsing.
    Parser,
    /// Error during semantic analysis, IR lowering, or parameter/instance validation.
    Semantic,
}

impl fmt::Display for DiagnosticKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Preprocessor => f.write_str("preprocessor error"),
            Self::Lexer => f.write_str("lexer error"),
            Self::Parser => f.write_str("parse error"),
            Self::Semantic => f.write_str("semantic error"),
        }
    }
}

/// Rich frontend error diagnostic carrying stage, byte span, optional resolved file/line/col,
/// and human-readable message.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Diagnostic {
    /// Frontend stage that produced the diagnostic.
    pub kind: DiagnosticKind,
    /// Human-readable error message.
    pub message: String,
    /// Byte span in the source buffer.
    pub span: Span,
    /// Optional logical file name.
    pub file: Option<String>,
    /// Optional resolved 1-based line and column of `span.start`.
    pub line_col: Option<LineCol>,
}

impl Diagnostic {
    /// Construct a new [`Diagnostic`] with stage `kind`, byte range `span`, and `message`.
    #[must_use]
    pub fn new(kind: DiagnosticKind, span: Span, message: impl Into<String>) -> Self {
        Self {
            kind,
            message: message.into(),
            span,
            file: None,
            line_col: None,
        }
    }

    /// Attach resolved file name and 1-based line/column coordinates using `map` and `source`.
    #[must_use]
    pub fn with_source_map(mut self, map: &SourceMap, source: &str) -> Self {
        self.file = Some(map.file().to_owned());
        self.line_col = Some(map.line_col(self.span.start, source));
        self
    }

    /// Render a multi-line diagnostic with source excerpt and caret underline.
    #[must_use]
    pub fn format_with_source(&self, source: &str) -> String {
        let file = self.file.as_deref().unwrap_or("<input>");
        let map = SourceMap::new(file, source);
        let start = self
            .line_col
            .unwrap_or_else(|| map.line_col(self.span.start, source));
        let end = map.line_col(self.span.end, source);
        let mut out = format!("{}:{}: {}: {}", file, start, self.kind, self.message);
        if let Some(line_str) = map.line_text(start.line, source) {
            let gutter = format!("{}", start.line);
            let pad = " ".repeat(gutter.len());
            let caret_pad = " ".repeat(start.col.saturating_sub(1));
            let caret_len = if end.line == start.line && end.col > start.col {
                end.col - start.col
            } else {
                1
            };
            let carets = "^".repeat(caret_len);
            out.push_str(&format!(
                "\n{pad} |\n{gutter} | {line_str}\n{pad} | {caret_pad}{carets}"
            ));
        }
        out
    }
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (&self.file, self.line_col) {
            (Some(file), Some(lc)) => write!(f, "{file}:{lc}: {}: {}", self.kind, self.message),
            (None, Some(lc)) => write!(f, "{lc}: {}: {}", self.kind, self.message),
            (Some(file), None) => write!(
                f,
                "{file}@{start}..{end}: {kind}: {msg}",
                start = self.span.start,
                end = self.span.end,
                kind = self.kind,
                msg = self.message
            ),
            (None, None) => write!(
                f,
                "{start}..{end}: {kind}: {msg}",
                start = self.span.start,
                end = self.span.end,
                kind = self.kind,
                msg = self.message
            ),
        }
    }
}

impl std::error::Error for Diagnostic {}

/// Convenience alias for Verilog-A compiler and instantiation errors carrying source spans.
pub type VaError = Diagnostic;

/// Convenience result alias for `electra-va` compiler operations.
pub type Result<T> = std::result::Result<T, Diagnostic>;
