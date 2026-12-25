//! SARIF 2.1.0, the exchange format of code review tools.
use super::Report;
use super::json::{ARRAY, Json, OBJECT, facts};
use crate::finding::{Finding, Verdict};
use crate::rules::RULES;
use std::io::{Result, Write};

const SCHEMA: &str =
    "https://docs.oasis-open.org/sarif/sarif/v2.1.0/errata01/os/schemas/sarif-schema-2.1.0.json";

pub(super) fn write(report: &Report, file: &str, out: &mut impl Write) -> Result<()> {
    Json::new(out).nest("", OBJECT, |json| {
        json.text("$schema", SCHEMA)?;
        json.text("version", "2.1.0")?;
        json.nest("runs", ARRAY, |json| {
            json.nest("", OBJECT, |json| {
                json.nest("tool", OBJECT, |json| json.nest("driver", OBJECT, driver))?;
                json.nest("results", ARRAY, |json| {
                    for finding in &report.findings {
                        json.nest("", OBJECT, |json| result(json, finding, file))?;
                    }
                    for entry in &report.accepted {
                        json.nest("", OBJECT, |json| {
                            result(json, &entry.finding, file)?;
                            json.nest("suppressions", ARRAY, |json| {
                                json.nest("", OBJECT, |json| {
                                    let kind = if entry.in_schematic {
                                        "inSource"
                                    } else {
                                        "external"
                                    };
                                    json.text("kind", kind)?;
                                    json.text("justification", &entry.reason)
                                })
                            })
                        })?;
                    }
                    Ok(())
                })
            })
        })
    })?;
    out.write_all(b"\n")
}

fn message<W: Write>(json: &mut Json<'_, W>, name: &str, text: &str) -> Result<()> {
    json.nest(name, OBJECT, |json| json.text("text", text))
}

fn driver<W: Write>(json: &mut Json<'_, W>) -> Result<()> {
    json.text("name", "electra-review")?;
    json.text("version", env!("CARGO_PKG_VERSION"))?;
    json.text("informationUri", env!("CARGO_PKG_REPOSITORY"))?;
    json.nest("rules", ARRAY, |json| {
        RULES.iter().try_for_each(|rule| {
            json.nest("", OBJECT, |json| {
                json.text("id", rule.id)?;
                message(json, "shortDescription", rule.title)?;
                let keep: Vec<String> = rule
                    .keep
                    .iter()
                    .map(|k| format!("Keep it if: {k}"))
                    .collect();
                message(json, "help", &keep.join("\n"))?;
                if let Some(source) = rule.sources.first() {
                    json.text("helpUri", source.url)?;
                }
                json.nest("properties", OBJECT, |json| {
                    json.texts("tags", &[rule.aim.name()])
                })
            })
        })
    })
}

fn result<W: Write>(json: &mut Json<'_, W>, finding: &Finding, file: &str) -> Result<()> {
    json.text("ruleId", finding.rule)?;
    // SARIF wants the level `none` for every kind but `fail`.
    let (kind, level) = match finding.verdict {
        Verdict::Found => ("fail", finding.level.name()),
        Verdict::Review => ("review", "none"),
        Verdict::Open => ("open", "none"),
    };
    json.text("kind", kind)?;
    json.text("level", level)?;
    message(
        json,
        "message",
        &format!("{} {}", finding.message, finding.advice),
    )?;
    json.nest("locations", ARRAY, |json| {
        json.nest("", OBJECT, |json| {
            json.nest("physicalLocation", OBJECT, |json| {
                json.nest("artifactLocation", OBJECT, |json| json.text("uri", file))
            })?;
            json.nest("logicalLocations", ARRAY, |json| {
                let parts = finding.parts.iter().map(|name| (name, "part"));
                let nets = finding.nets.iter().map(|name| (name, "net"));
                parts.chain(nets).try_for_each(|(name, kind)| {
                    json.nest("", OBJECT, |json| {
                        json.text("name", name)?;
                        json.text("kind", kind)
                    })
                })
            })
        })
    })?;
    json.nest("properties", OBJECT, |json| {
        json.text("level", finding.level.name())?;
        facts(json, finding)
    })
}
