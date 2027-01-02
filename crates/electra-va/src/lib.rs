//! Pure-Rust, zero-dependency Verilog-A compiler frontend, IR, semantic analyzer, and VM (`#433`).
//!
//! `electra-va` provides Phase 1a + 1b of Electra's native Verilog-A stack with
//! `#![forbid(unsafe_code)]`, `#![deny(missing_docs)]`, and zero external dependencies:
//! - [`span`]: byte spans, 1-based [`LineCol`], and `O(log N)` [`SourceMap`] lookup.
//! - [`error`]: structured [`Diagnostic`] / [`VaError`] errors with caret source rendering.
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
//! - [`ir`]: immutable hybrid-SSA (`ValueId`) + typed mutable local slots (`LocalId`) [`VaModuleIr`]
//!   with structured CFG, hoisted `init_insts`, flow nodes, paths/junctions, noise, and limit hooks.
//! - [`sema`]: discipline/port/parameter validation, `R_ref`-scaled flow-node synthesis,
//!   `BiasClass` hoisting, affine `ddt(...)` splitting across expressions and `real` locals,
//!   automatic `paths`/`junctions` extraction, and pure `analog function` inlining.
//! - [`vm`]: immutable `Send + Sync` [`VaCompiledModule`] and [`VaInstance`] executing
//!   monomorphized [`Dual<K>`] (`K ∈ {2, 3, 4, 5, 6, 8, 12, 16}` + flat-slab fallback for
//!   `M > 16`) and scalar `f64` noise evaluation.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

pub mod analysis;
pub mod ast;
pub mod dual;
pub mod error;
pub mod ir;
pub mod lexer;
pub mod parser;
pub mod preproc;
pub mod sema;
pub mod span;
pub mod vm;

pub use analysis::{AnalysisGuard, AnalysisKind, analysis_flag, current_analysis};
pub use ast::{SourceFile, format_source_file};
pub use dual::{DEFAULT_LIMEXP_THRESHOLD, Dual};
pub use error::{Diagnostic, DiagnosticKind, Result, VaError};
pub use ir::{
    BiasClass, BranchId, DEFAULT_FLOW_R_REF, DisciplineKind, LimitKind, LocalId, NodeId, NoiseId,
    ParamBoundIr, ParamBoundVal, ParamId, ParamValue, VaBranch, VaInternalNode, VaInternalNodeKind,
    VaLimitHook, VaModuleIr, VaNoiseDecl, VaNoiseKind, VaParamAlias, VaParamDecl, VaPort, ValueId,
    ValueType,
};
pub use lexer::{Token, TokenKind, lex, lex_with_map};
pub use parser::{parse_preprocessed, parse_str, parse_tokens, parse_with_includes};
pub use preproc::{
    IncludeResolver, MemoryIncludeResolver, NoIncludes, PreprocOptions, preprocess, preprocess_str,
    strip_comments,
};
pub use sema::{lower_module_decl, lower_source_file, validate_param_bounds};
pub use span::{LineCol, SourceLocation, SourceMap, Span};
pub use vm::{
    DEFAULT_TEMPERATURE_K, K_B, Q_E, VaCompiledModule, VaEvalResult, VaInstance, VaNoiseSample,
};
