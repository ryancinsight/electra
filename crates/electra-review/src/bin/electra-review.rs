//! Review a KiCad schematic: `electra-review FILE.kicad_sch [--with CONDITIONS] [--format text|json|sarif]
//! [--rule ID]... [--deny note|warning|error] [--list]`.
use electra_review::{Conditions, Design, Level, RULES, Report, Rule, find, review_with};
use std::error::Error;
use std::io::{BufWriter, Write, stdout};
use std::path::Path;
use std::process::ExitCode;

const USAGE: &str = "usage: electra-review FILE.kicad_sch [--with CONDITIONS] [--format text|json|sarif] \
                     [--rule ID]... [--deny note|warning|error] | --list";

fn main() -> ExitCode {
    match run(std::env::args().skip(1)) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(error) => {
            eprintln!("electra-review: {error}");
            ExitCode::from(2)
        }
    }
}

/// Whether the design stays below the denied level.
fn run(mut args: impl Iterator<Item = String>) -> Result<bool, Box<dyn Error>> {
    let mut file = None;
    let mut conditions = Conditions::default();
    let mut write: fn(&Report, &str, &mut dyn Write) -> std::io::Result<()> =
        |report, _, mut out| report.write_text(&mut out);
    let mut rules: Vec<&'static Rule> = Vec::new();
    let mut deny = None;
    while let Some(word) = args.next() {
        let mut value = || {
            args.next()
                .ok_or_else(|| format!("{word} needs a value\n{USAGE}"))
        };
        match word.as_str() {
            "--list" => {
                let mut out = stdout().lock();
                for rule in RULES {
                    writeln!(out, "{} ({}): {}", rule.id, rule.aim.name(), rule.title)?;
                }
                return Ok(true);
            }
            "--with" => {
                let path = value()?;
                let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
                conditions = text.parse().map_err(|e| format!("{path}: {e}"))?;
            }
            "--format" => {
                write = match value()?.as_str() {
                    "text" => |report, _, mut out| report.write_text(&mut out),
                    "json" => |report, _, mut out| report.write_json(&mut out),
                    "sarif" => |report, file, mut out| report.write_sarif(file, &mut out),
                    other => return Err(format!("unknown format '{other}'\n{USAGE}").into()),
                }
            }
            "--rule" => {
                let id = value()?;
                rules.push(find(&id).ok_or_else(|| format!("unknown rule '{id}', see --list"))?);
            }
            "--deny" => {
                deny = Some(match value()?.as_str() {
                    "note" => Level::Note,
                    "warning" => Level::Warning,
                    "error" => Level::Error,
                    other => return Err(format!("unknown level '{other}'\n{USAGE}").into()),
                });
            }
            _ if word.starts_with('-') || file.is_some() => {
                return Err(format!("unexpected '{word}'\n{USAGE}").into());
            }
            _ => file = Some(word),
        }
    }
    let file = file.ok_or(USAGE)?;
    let schematic = electra_schematic::kicad::extract_hierarchy_from_path(Path::new(&file))
        .map_err(|e| format!("{file}: {e}"))?;
    let design = Design::new(&schematic);
    if rules.is_empty() {
        rules.extend(RULES);
    }
    let report = review_with(&design, &conditions, rules);
    let mut out = BufWriter::new(stdout().lock());
    write(&report, &file, &mut out)?;
    out.flush()?;
    Ok(deny.is_none_or(|level| report.worst().is_none_or(|worst| worst < level)))
}
