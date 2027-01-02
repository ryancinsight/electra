//! The analysis that a Verilog-A evaluation belongs to, as queried by `analysis()`.
//!
//! The kind is a small `Copy` enum held in a thread-local slot. The circuit bridge sets it
//! for the duration of an analysis with [`AnalysisGuard`], and the VM reads it once per
//! evaluation, so no dynamic dispatch or extra argument reaches the hot path.

use std::cell::Cell;

/// `analysis()` type names of Verilog-AMS LRM 2.4, Table 4-22, as bits.
pub mod analysis_flag {
    /// `"nodeset"`.
    pub const NODESET: u8 = 1 << 0;
    /// `"static"`.
    pub const STATIC: u8 = 1 << 1;
    /// `"ic"`.
    pub const IC: u8 = 1 << 2;
    /// `"dc"`.
    pub const DC: u8 = 1 << 3;
    /// `"tran"`.
    pub const TRAN: u8 = 1 << 4;
    /// `"ac"`.
    pub const AC: u8 = 1 << 5;
    /// `"noise"`.
    pub const NOISE: u8 = 1 << 6;

    /// The bit of a known `analysis()` type name, or `None` for an unknown name.
    #[must_use]
    pub fn of_name(name: &str) -> Option<u8> {
        Some(match name.to_ascii_lowercase().as_str() {
            "nodeset" => NODESET,
            "static" => STATIC,
            "ic" => IC,
            "dc" => DC,
            "tran" => TRAN,
            "ac" => AC,
            "noise" => NOISE,
            _ => return None,
        })
    }
}

/// The analysis in which a Verilog-A model is evaluated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum AnalysisKind {
    /// No analysis is named, as for a standalone evaluation: `analysis()` is false for every name.
    #[default]
    Unspecified,
    /// A DC operating point or DC sweep.
    Dc,
    /// The initial operating point of a transient analysis.
    TranOp,
    /// A transient time point.
    Tran,
    /// The DC operating point of an AC analysis.
    AcOp,
    /// An AC small-signal evaluation.
    Ac,
    /// The DC operating point of a noise analysis.
    NoiseOp,
    /// A noise evaluation.
    Noise,
}

impl AnalysisKind {
    /// The `analysis()` names that are true in this analysis, as [`analysis_flag`] bits.
    #[must_use]
    pub const fn flags(self) -> u8 {
        use analysis_flag::{AC, DC, IC, NODESET, NOISE, STATIC, TRAN};
        match self {
            Self::Unspecified => 0,
            Self::Dc => NODESET | STATIC | DC,
            Self::TranOp => NODESET | STATIC | IC | TRAN,
            Self::Tran => TRAN,
            Self::AcOp => STATIC | AC,
            Self::Ac => AC,
            Self::NoiseOp => STATIC | NOISE,
            Self::Noise => NOISE,
        }
    }

    /// Whether `analysis()` is true for a query of the given [`analysis_flag`] bits.
    #[must_use]
    pub const fn matches(self, query: u8) -> bool {
        self.flags() & query != 0
    }
}

thread_local! {
    static CURRENT: Cell<AnalysisKind> = const { Cell::new(AnalysisKind::Unspecified) };
}

/// The analysis of the current thread.
#[must_use]
pub fn current_analysis() -> AnalysisKind {
    CURRENT.with(Cell::get)
}

/// Sets the analysis of the current thread until the guard is dropped, then restores the
/// previous one. An outer guard that already names an analysis wins: entering
/// [`AnalysisKind::Dc`] or [`AnalysisKind::TranOp`] inside it keeps the outer kind, so the
/// operating point that an AC, noise or transient analysis computes sees that analysis.
#[derive(Debug)]
#[must_use = "the analysis is restored when the guard is dropped"]
pub struct AnalysisGuard {
    previous: AnalysisKind,
}

impl AnalysisGuard {
    /// Enter `kind`, unless an outer guard names an analysis and `kind` is a plain DC solve.
    pub fn enter(kind: AnalysisKind) -> Self {
        let previous = current_analysis();
        let nested_dc = matches!(kind, AnalysisKind::Dc | AnalysisKind::TranOp)
            && previous != AnalysisKind::Unspecified;
        if !nested_dc {
            CURRENT.with(|c| c.set(kind));
        }
        Self { previous }
    }
}

impl Drop for AnalysisGuard {
    fn drop(&mut self) {
        CURRENT.with(|c| c.set(self.previous));
    }
}
