//! Unified board and schematic design review.
//!
//! Maps the verification results from `electra-board` and `electra-board-field`—and optionally
//! an [`ExtractedSchematic`]—into [`Finding`] and [`Report`] values compatible with JSON, SARIF,
//! and text reporting.

mod drc;
pub mod eco;
mod electrical;
mod mechanical;
mod schematic;

use crate::{Basis, Evidence, Finding, Level, Measure, Report, Verdict};
use electra_board::board::Board;
use electra_board::geom::GridSpec;
use electra_board::place::{Component, FootprintDef};
use electra_board::rules::DesignRules;
use electra_board_field::verify::Verification;
use electra_schematic::kicad::ExtractedSchematic;

/// Inputs required to review a routed PCB alongside its verification results and optional
/// source schematic.
#[derive(Debug, Clone)]
pub struct BoardReviewSubject<'a> {
    /// Routed PCB copper, netlist, and grid specification.
    pub board: &'a Board<GridSpec>,
    /// Placed component instances on the board.
    pub comps: &'a [Component],
    /// Footprint library indexed by [`Component::fp`].
    pub lib: &'a [FootprintDef],
    /// Manufacturing and electrical design rules applied to the board.
    pub rules: &'a DesignRules,
    /// Aggregated verification result across DRC, LVS, ERC, assembly, keep-in, BOM, isolation,
    /// AC coupling, and whole-design physics checks.
    pub verification: &'a Verification,
    /// Optional extracted KiCad schematic for schematic-vs-board cross-checking.
    pub schematic: Option<&'a ExtractedSchematic>,
}

impl Report {
    /// Render this report as human-readable text.
    #[must_use]
    pub fn to_text(&self) -> String {
        let mut out = Vec::new();
        let _ = self.write_text(&mut out);
        String::from_utf8(out).unwrap_or_default()
    }

    /// Render this report as JSON with values in SI units.
    #[must_use]
    pub fn to_json(&self) -> String {
        let mut out = Vec::new();
        let _ = self.write_json(&mut out);
        String::from_utf8(out).unwrap_or_default()
    }

    /// Render this report as SARIF 2.1.0 referencing `file`.
    #[must_use]
    pub fn to_sarif(&self, file: &str) -> String {
        let mut out = Vec::new();
        let _ = self.write_sarif(file, &mut out);
        String::from_utf8(out).unwrap_or_default()
    }
}

/// Review a board and its full [`Verification`] (plus optional [`ExtractedSchematic`]) and
/// emit structured [`Finding`] entries in a [`Report`].
#[must_use]
pub fn review_board(subject: &BoardReviewSubject<'_>) -> Report {
    let mut findings = Vec::new();

    drc::collect_drc_findings(subject, &mut findings);
    electrical::collect_lvs_findings(subject, &mut findings);
    electrical::collect_erc_findings(subject, &mut findings);
    mechanical::collect_assembly_findings(subject, &mut findings);
    mechanical::collect_keepin_findings(subject, &mut findings);
    electrical::collect_decoupling_findings(subject, &mut findings);
    electrical::collect_ac_coupling_findings(subject, &mut findings);
    electrical::collect_isolation_findings(subject, &mut findings);
    mechanical::collect_bom_findings(subject, &mut findings);
    electrical::collect_physics_findings(subject, &mut findings);

    if let Some(schematic) = subject.schematic {
        schematic::collect_schematic_cross_check(subject, schematic, &mut findings);
    }

    for finding in &findings {
        debug_assert!(finding.honest(), "{finding:?}");
    }

    Report {
        findings,
        accepted: Vec::new(),
        unknown_nets: Vec::new(),
        unknown_parts: Vec::new(),
        parts: subject.comps.len(),
        nets: subject.board.nets.len(),
    }
}

pub(super) fn push_finding(
    out: &mut Vec<Finding>,
    rule: &'static str,
    level: Level,
    scope: (Vec<String>, Vec<String>),
    copy: (String, String),
    evidence: Vec<Evidence>,
) {
    out.push(Finding {
        rule,
        level,
        verdict: Verdict::Found,
        parts: scope.0,
        nets: scope.1,
        message: copy.0,
        advice: copy.1,
        evidence,
        gains: Vec::new(),
    });
}

pub(super) fn ev_count(what: impl Into<String>, count: usize, basis: Basis) -> Evidence {
    Evidence {
        what: what.into(),
        value: Some(Measure::count(count)),
        basis,
    }
}

pub(super) fn ev_text(what: impl Into<String>, basis: Basis) -> Evidence {
    Evidence {
        what: what.into(),
        value: None,
        basis,
    }
}

pub(super) fn ev_measure(
    what: impl Into<String>,
    value: impl Into<Measure>,
    basis: Basis,
) -> Evidence {
    Evidence {
        what: what.into(),
        value: Some(value.into()),
        basis,
    }
}
