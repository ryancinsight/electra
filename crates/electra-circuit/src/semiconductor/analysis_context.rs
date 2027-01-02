//! Active circuit-analysis context for compact-model plugins (e.g. Verilog-A `analysis()`).
use std::cell::Cell;

/// The circuit analysis currently evaluating compact-model plugins on this thread.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum AnalysisKind {
    /// No circuit analysis is active on this thread.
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

thread_local! {
    static CURRENT: Cell<AnalysisKind> = const { Cell::new(AnalysisKind::Unspecified) };
}

/// The active circuit analysis of the current thread.
#[must_use]
pub fn current_analysis() -> AnalysisKind {
    CURRENT.with(Cell::get)
}

/// Sets the active circuit analysis on the current thread until dropped.
///
/// An outer guard that already names an analysis wins over a nested plain DC or transient
/// operating-point solve, so AC/noise/transient operating points retain their outer analysis kind.
#[derive(Debug)]
#[must_use = "the analysis is restored when the guard is dropped"]
pub struct AnalysisGuard {
    previous: AnalysisKind,
}

impl AnalysisGuard {
    /// Enter `kind`, unless an outer guard already names an analysis and `kind` is a nested OP solve.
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
