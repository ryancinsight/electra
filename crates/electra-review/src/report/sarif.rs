//! SARIF 2.1.0, the exchange format of code review tools.
use super::Report;
use super::json::{ARRAY, Json, OBJECT, facts};
use crate::finding::{Finding, Verdict};
use crate::rules::RULES;
use std::io::{Result, Write};

const SCHEMA: &str =
    "https://docs.oasis-open.org/sarif/sarif/v2.1.0/errata01/os/schemas/sarif-schema-2.1.0.json";

/// Address of a file as RFC 3986 and RFC 8089 write it. A relative path stays relative.
fn uri(file: &str) -> String {
    let drive =
        matches!(file.as_bytes(), [letter, b':', b'\\' | b'/', ..] if letter.is_ascii_alphabetic());
    let share = file.starts_with(r"\\");
    let (mut out, rest) = if drive {
        (format!("file:///{}", &file[..2]), &file[2..])
    } else if share {
        ("file://".to_owned(), &file[2..])
    } else if file.starts_with('/') {
        ("file://".to_owned(), file)
    } else {
        (String::new(), file)
    };
    // Outside of Windows a file name can hold a backslash.
    let windows = drive || share || cfg!(windows);
    for byte in rest.bytes() {
        match byte {
            b'\\' if windows => out.push('/'),
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'.' | b'_' | b'~' | b'/' => {
                out.push(char::from(byte));
            }
            _ => {
                use std::fmt::Write;
                let _ = write!(out, "%{byte:02X}");
            }
        }
    }
    out
}

pub(super) fn write(report: &Report, file: &str, out: &mut impl Write) -> Result<()> {
    let file = &uri(file);
    Json::new(out).nest("", OBJECT, |json| {
        json.text("$schema", SCHEMA)?;
        json.text("version", "2.1.0")?;
        json.nest("runs", ARRAY, |json| {
            json.nest("", OBJECT, |json| {
                json.nest("tool", OBJECT, |json| json.nest("driver", OBJECT, driver))?;
                json.nest("invocations", ARRAY, |json| {
                    json.nest("", OBJECT, |json| invocation(json, report))
                })?;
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

/// What to know about this run: names in the conditions that match nothing.
fn invocation<W: Write>(json: &mut Json<'_, W>, report: &Report) -> Result<()> {
    json.flag("executionSuccessful", true)?;
    json.nest("toolConfigurationNotifications", ARRAY, |json| {
        let nets = report.unknown_nets.iter().map(|name| ("net", name));
        let parts = report.unknown_parts.iter().map(|name| ("part", name));
        nets.chain(parts).try_for_each(|(kind, name)| {
            json.nest("", OBJECT, |json| {
                json.text("level", "warning")?;
                let text = format!(
                    "The conditions name the {kind} {name}, which the schematic does not have."
                );
                message(json, "message", &text)
            })
        })
    })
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

#[cfg(test)]
mod tests {
    use super::uri;

    #[test]
    fn a_path_becomes_an_address() {
        for (path, address) in [
            ("board/main.kicad_sch", "board/main.kicad_sch"),
            (
                "my board/r&d #2.kicad_sch",
                "my%20board/r%26d%20%232.kicad_sch",
            ),
            ("a:b.kicad_sch", "a%3Ab.kicad_sch"),
            ("/home/x/50%.kicad_sch", "file:///home/x/50%25.kicad_sch"),
            (
                r"D:\atlas\a b.kicad_sch",
                "file:///D:/atlas/a%20b.kicad_sch",
            ),
            (
                r"\\server\share\a.kicad_sch",
                "file://server/share/a.kicad_sch",
            ),
            ("ä.kicad_sch", "%C3%A4.kicad_sch"),
        ] {
            assert_eq!(uri(path), address);
        }
    }
}
