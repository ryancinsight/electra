//! Findings as text, JSON and SARIF.
mod json;
mod sarif;
mod text;

use crate::finding::{Accepted, Finding, Level};
use std::io::{Result, Write};

/// Result of a review.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    /// Findings in the order of the rules.
    pub findings: Vec<Finding>,
    /// Findings that the user has accepted.
    pub accepted: Vec<Accepted>,
    /// Names in the operating conditions that are no net of the design.
    pub unknown_nets: Vec<String>,
    /// References in the operating conditions that are no part of the design.
    pub unknown_parts: Vec<String>,
    /// Number of parts that were looked at.
    pub parts: usize,
    /// Number of nets that were looked at.
    pub nets: usize,
}

impl Report {
    /// Highest level of the findings that are not accepted.
    #[must_use]
    pub fn worst(&self) -> Option<Level> {
        self.findings.iter().map(|finding| finding.level).max()
    }

    /// Write the report for a person.
    pub fn write_text(&self, out: &mut impl Write) -> Result<()> {
        text::write(self, out)
    }

    /// Write the report as JSON, with each value in its SI unit.
    pub fn write_json(&self, out: &mut impl Write) -> Result<()> {
        json::write(self, out)
    }

    /// Write the report as SARIF 2.1.0 with the parts and nets as logical locations. `file` is
    /// the path of the schematic, which the report holds as an address.
    pub fn write_sarif(&self, file: &str, out: &mut impl Write) -> Result<()> {
        sarif::write(self, file, out)
    }
}
