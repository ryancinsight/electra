//! Design review of schematics.
//!
//! A [`Design`] holds the parts of a schematic with their ratings and the roles of its nets. Each
//! of the [`RULES`] looks for one pattern that costs parts, margin or function. A [`Finding`]
//! names the parts, the facts it rests on, where each fact comes from, and what to do instead.
//! What the schematic does not say is asked for ([`Verdict::Open`]) or assumed in the open
//! ([`Basis::Assumed`]).
//!
//! ```
//! use electra_review::{Conditions, Design, Verdict, review};
//! use electra_schematic::kicad::{ExtractedPin, ExtractedSchematic};
//! # fn read() -> ExtractedSchematic {
//! #     let text = "(kicad_sch (version 20250114) (generator x) (uuid a) (paper A4) (lib_symbols))";
//! #     electra_schematic::kicad::Document::parse(text).unwrap().extract_schematic().unwrap()
//! # }
//! let schematic: ExtractedSchematic = read();
//! let design = Design::new(&schematic);
//! let conditions: Conditions = "net VBUS voltage 4.5..5.5V".parse()?;
//! let report = review(&design, &conditions);
//! for finding in report.findings.iter().filter(|f| f.verdict == Verdict::Found) {
//!     println!("{}: {} {}", finding.rule, finding.message, finding.advice);
//! }
//! # Ok::<(), electra_review::ConditionsError>(())
//! ```
mod assumption;
pub mod board;
mod conditions;
mod design;
mod finding;
mod ideal;
mod mask;
mod measure;
mod report;
mod rules;
mod series;
mod switching;

pub use assumption::{Input, review_inputs};
pub use board::{BoardReviewSubject, review_board};
pub use ideal::review_ideals;
pub use mask::review_mask;
pub use switching::{
    BlankingCheck, CommandLinkCheck, ContinuousLoopCheck, DeadTimeLossCheck, DiscreteLoopCheck,
    OperatingPoint, SenseDelayCheck, SwitchingSubject, SwitchingTimingSubject, review_supply_range,
    review_switching, review_switching_timing,
};

pub use conditions::{
    Acceptance, Conditions, ConditionsError, NetConditions, PartConditions, Profile,
};
pub use design::{
    Chip, Construction, Design, Dielectric, Kind, Net, NetId, Nominal, Part, PartId, Passive, Pin,
    Role, Spec,
};
pub use finding::{Accepted, Aim, Basis, Evidence, Finding, Gain, Level, Verdict};
pub use measure::{Measure, Unit};
pub use report::Report;
pub use rules::{RULES, Rule, Source, find};
pub use series::Series;

/// Name of the field that accepts findings about a part, as `rule: reason`.
const ACCEPT: &str = "Electra.Accept";

/// Check a design with all rules.
#[must_use]
pub fn review(design: &Design, conditions: &Conditions) -> Report {
    review_with(design, conditions, RULES)
}

/// Check a design with some rules.
#[must_use]
pub fn review_with(
    design: &Design,
    conditions: &Conditions,
    rules: impl IntoIterator<Item = &'static Rule>,
) -> Report {
    let subject = rules::Subject { design, conditions };
    let mut found = Vec::new();
    for rule in rules {
        (rule.check)(&subject, &mut found);
    }
    let mut report = Report {
        parts: design.parts.len(),
        nets: design.nets.len(),
        unknown_nets: conditions
            .names()
            .filter(|name| design.find(name).is_none())
            .map(str::to_owned)
            .collect(),
        unknown_parts: conditions
            .references()
            .filter(|name| {
                let known = |part: &Part| part.reference.eq_ignore_ascii_case(name);
                !design.parts.iter().any(known)
            })
            .map(str::to_owned)
            .collect(),
        ..Report::default()
    };
    for finding in found {
        debug_assert!(finding.honest(), "{finding:?}");
        match acceptance(design, conditions, &finding) {
            Some((reason, in_schematic)) => report.accepted.push(Accepted {
                finding,
                reason,
                in_schematic,
            }),
            None => report.findings.push(finding),
        }
    }
    report
}

/// Reason for which a finding is accepted, and whether the schematic states it.
fn acceptance(
    design: &Design,
    conditions: &Conditions,
    finding: &Finding,
) -> Option<(String, bool)> {
    let listed = conditions.accepted.iter().find(|entry| {
        entry.rule == finding.rule
            && (entry.parts.is_empty()
                || finding.parts.iter().all(|part| entry.parts.contains(part)))
    });
    if let Some(entry) = listed {
        return Some((entry.reason.clone(), false));
    }
    // In the schematic every part of the finding has to accept it.
    let mut reason = None;
    for name in &finding.parts {
        let part = design.parts.iter().find(|part| part.reference == *name)?;
        let stated = part.field(ACCEPT)?.split(';').find_map(|entry| {
            let (rule, why) = entry.split_once(':')?;
            (rule.trim() == finding.rule && !why.trim().is_empty()).then(|| why.trim().to_owned())
        })?;
        reason.get_or_insert(stated);
    }
    reason.map(|reason| (reason, true))
}
