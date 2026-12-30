use super::Report;
use crate::finding::{Finding, Level, Verdict};
use crate::rules::{RULES, find};
use std::collections::BTreeMap;
use std::io::{Result, Write};

pub(super) fn write(report: &Report, out: &mut impl Write) -> Result<()> {
    writeln!(out, "{} parts and {} nets", report.parts, report.nets)?;
    let nets = report.unknown_nets.iter().map(|name| (name, "net"));
    let parts = report.unknown_parts.iter().map(|name| (name, "part"));
    for (name, kind) in nets.chain(parts) {
        writeln!(
            out,
            "The operating conditions name {name}, which is no {kind} of this design."
        )?;
    }
    for rule in RULES {
        let found: Vec<&Finding> = report
            .findings
            .iter()
            .filter(|f| f.rule == rule.id)
            .collect();
        if found.is_empty() {
            continue;
        }
        writeln!(out, "\n{} ({}): {}", rule.id, rule.aim.name(), rule.title)?;
        for finding in found {
            write_finding(finding, out)?;
        }
        for (label, lines) in [("Keep it if", rule.keep), ("After a change", rule.risks)] {
            for line in lines {
                writeln!(out, "  {label}: {line}")?;
            }
        }
        for source in rule.sources {
            writeln!(out, "  Source: {}, {}", source.title, source.url)?;
        }
    }
    let mut extra: BTreeMap<&str, Vec<&Finding>> = BTreeMap::new();
    for finding in &report.findings {
        if find(finding.rule).is_none() {
            extra.entry(finding.rule).or_default().push(finding);
        }
    }
    for (rule_id, found) in extra {
        writeln!(out, "\n{rule_id}")?;
        for finding in found {
            write_finding(finding, out)?;
        }
    }
    let count = |level| report.findings.iter().filter(|f| f.level == level).count();
    let open = report
        .findings
        .iter()
        .filter(|f| f.verdict == Verdict::Open)
        .count();
    writeln!(
        out,
        "\n{} errors, {} warnings, {} notes, of which {open} wait for a fact. {} accepted.",
        count(Level::Error),
        count(Level::Warning),
        count(Level::Note),
        report.accepted.len()
    )?;
    for entry in &report.accepted {
        writeln!(
            out,
            "  {} {}: {}",
            entry.finding.rule,
            entry.finding.parts.join(" "),
            entry.reason
        )?;
    }
    Ok(())
}

fn write_finding(finding: &Finding, out: &mut impl Write) -> Result<()> {
    writeln!(
        out,
        "- {} [{}] {}\n  {}",
        finding.level.name(),
        finding.verdict.name(),
        finding.message,
        finding.advice
    )?;
    for gain in &finding.gains {
        writeln!(
            out,
            "    {}: {} -> {} ({})",
            gain.what, gain.before, gain.after, gain.basis
        )?;
    }
    for fact in &finding.evidence {
        match fact.value {
            Some(value) => writeln!(out, "    {}: {value} ({})", fact.what, fact.basis)?,
            None => writeln!(out, "    {} ({})", fact.what, fact.basis)?,
        }
    }
    Ok(())
}
