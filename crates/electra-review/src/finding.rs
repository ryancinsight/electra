//! Findings and what they rest on.
use crate::Measure;
use std::fmt;

/// What a rule looks for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Aim {
    /// Fewer order lines, reels and parts for the same circuit.
    Consolidation,
    /// Parts within their ratings.
    Stress,
    /// A newer or integrated part or circuit that does the same with less loss or more function.
    Modernization,
    /// Behavior outside the normal case: start, faults and edges.
    Robustness,
}

impl Aim {
    /// Name in a report.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Consolidation => "consolidation",
            Self::Stress => "stress",
            Self::Modernization => "modernization",
            Self::Robustness => "robustness",
        }
    }
}

/// How much a finding matters if it is right.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    /// An improvement to weigh.
    Note,
    /// Likely to cost margin, life or function.
    Warning,
    /// A rating or a limit of a standard is passed.
    Error,
}

impl Level {
    /// Name in a report, as SARIF has it.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Note => "note",
            Self::Warning => "warning",
            Self::Error => "error",
        }
    }
}

/// How far the evidence carries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// The stated facts decide it.
    Found,
    /// It rests on an assumption, which the evidence names with [`Basis::Assumed`].
    Review,
    /// A fact is missing that would decide it. The finding says which.
    Open,
}

impl Verdict {
    /// Name in a report.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Found => "found",
            Self::Review => "review",
            Self::Open => "open",
        }
    }
}

/// Where a fact comes from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Basis {
    /// Text, field or net of the schematic.
    Schematic,
    /// The name of a net states it.
    NetName,
    /// The user stated it in the operating conditions.
    Conditions,
    /// Usual for a part of this kind, with the reason.
    Assumed(&'static str),
    /// Limit of the chosen profile or of a standard, with its origin.
    Limit(&'static str),
    /// Follows from the other facts.
    Calculated,
    /// Solved with the circuit simulator of Electra.
    Simulated,
}

impl fmt::Display for Basis {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Schematic => f.write_str("schematic"),
            Self::NetName => f.write_str("name of the net"),
            Self::Conditions => f.write_str("operating conditions"),
            Self::Assumed(why) => write!(f, "assumed: {why}"),
            Self::Limit(origin) => write!(f, "limit: {origin}"),
            Self::Calculated => f.write_str("calculated"),
            Self::Simulated => f.write_str("simulated"),
        }
    }
}

/// One fact behind a finding.
#[derive(Clone, Debug, PartialEq)]
pub struct Evidence {
    /// What the value is.
    pub what: String,
    /// The value, if it is one.
    pub value: Option<Measure>,
    /// Where it comes from.
    pub basis: Basis,
}

/// Change that the alternative makes to one figure.
#[derive(Clone, Debug, PartialEq)]
pub struct Gain {
    /// The figure, such as `order lines` or `loss at full load`.
    pub what: &'static str,
    /// Its value now.
    pub before: Measure,
    /// Its value with the alternative.
    pub after: Measure,
    /// How both were found.
    pub basis: Basis,
}

/// One observation of a rule, with its reasons.
#[derive(Clone, Debug, PartialEq)]
pub struct Finding {
    /// Identifier of the rule.
    pub rule: &'static str,
    /// How much it matters.
    pub level: Level,
    /// How far the evidence carries.
    pub verdict: Verdict,
    /// References of the parts, in natural order.
    pub parts: Vec<String>,
    /// Names of the nets.
    pub nets: Vec<String>,
    /// What was found.
    pub message: String,
    /// What to do instead, or which fact is missing.
    pub advice: String,
    /// Facts behind it.
    pub evidence: Vec<Evidence>,
    /// Figures that change.
    pub gains: Vec<Gain>,
}

impl Finding {
    /// Add a fact.
    pub(crate) fn because(
        mut self,
        what: impl Into<String>,
        value: impl Into<Measure>,
        basis: Basis,
    ) -> Self {
        self.evidence.push(Evidence {
            what: what.into(),
            value: Some(value.into()),
            basis,
        });
        self
    }
    /// Name an assumption that no number states.
    pub(crate) fn assuming(mut self, what: &str, why: &'static str) -> Self {
        self.evidence.push(Evidence {
            what: what.to_owned(),
            value: None,
            basis: Basis::Assumed(why),
        });
        self
    }
    /// Whether the verdict agrees with the facts: a finding rests on an assumption if and only if
    /// its verdict is [`Verdict::Review`].
    pub(crate) fn honest(&self) -> bool {
        let assumed = |basis: &Basis| matches!(basis, Basis::Assumed(_));
        let facts = self.evidence.iter().any(|fact| assumed(&fact.basis));
        self.verdict == Verdict::Open || facts == (self.verdict == Verdict::Review)
    }
    /// Add a figure that changes.
    pub(crate) fn gain(
        mut self,
        what: &'static str,
        before: impl Into<Measure>,
        after: impl Into<Measure>,
        basis: Basis,
    ) -> Self {
        self.gains.push(Gain {
            what,
            before: before.into(),
            after: after.into(),
            basis,
        });
        self
    }
}

/// Finding that the user has accepted.
#[derive(Clone, Debug, PartialEq)]
pub struct Accepted {
    /// The finding.
    pub finding: Finding,
    /// Why it stays as it is.
    pub reason: String,
    /// The schematic states it, and not the operating conditions.
    pub in_schematic: bool,
}
