//! Pure-Rust, zero-dependency Verilog-A compiler frontend and dual-number math kernel (`#433`).
//!
//! `electra-va` provides Phase 1a of Electra's native Verilog-A stack with `#![forbid(unsafe_code)]`,
//! `#![deny(missing_docs)]`, and zero external dependencies:
//! - [`span`]: byte spans, 1-based [`LineCol`], and `O(log N)` [`SourceMap`] lookup.
//! - [`error`]: structured [`Diagnostic`] errors with caret source rendering.
//! - [`dual`]: stack-allocated [`Dual<K>`] forward-mode automatic differentiation covering all 30+
//!   IEEE 1364-2005 Verilog-A math operators plus `limexp`, `smooth_pos`, and finite-domain guards.
//! - [`preproc`]: Verilog-A preprocessor supporting `` `define `` (object/function macros with
//!   recursion guard), `` `undef ``, nested `` `ifdef ``/`` `ifndef ``/`` `elsif ``/`` `else ``/
//!   `` `endif ``, `` `include `` via [`IncludeResolver`], and line-preserving comment stripping.
//! - [`lexer`]: Verilog-A tokenizer supporting SPICE scale suffixes (`T/G/M/k/m/u/n/p/f/a`),
//!   `(* ... *)` attributes, system functions (`$temperature`, `$vt`, `$mfactor`, `$limit`,
//!   `$param_given`, `$abstime`), and branch contribution operators (`<+`).
//! - [`ast`] & [`parser`]: recursive-descent + Pratt parser covering `discipline`/`nature`,
//!   `module`, ports, `electrical`/`thermal`/`ground`, `branch`, `parameter` bounds/attributes,
//!   `analog function`, `analog begin..end`, control flow, `V()`/`I()`/`ddt()`/`limexp()`/
//!   `white_noise()`/`flicker_noise()`/`analysis()`, and canonical round-trip AST formatting.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod ast;
pub mod dual;
pub mod error;
pub mod lexer;
pub mod parser;
pub mod preproc;
pub mod span;

pub use ast::{SourceFile, format_source_file};
pub use dual::{DEFAULT_LIMEXP_THRESHOLD, Dual};
pub use error::{Diagnostic, DiagnosticKind, Result};
pub use lexer::{Token, TokenKind, lex, lex_with_map};
pub use parser::{parse_preprocessed, parse_str, parse_tokens, parse_with_includes};
pub use preproc::{
    IncludeResolver, MemoryIncludeResolver, NoIncludes, PreprocOptions, preprocess, preprocess_str,
    strip_comments,
};
pub use span::{LineCol, SourceLocation, SourceMap, Span};
