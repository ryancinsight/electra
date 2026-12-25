//! JSON writer and the own format of a report.
use super::Report;
use crate::finding::{Basis, Finding};
use crate::measure::Measure;
use crate::rules::RULES;
use std::io::{Result, Write};

/// Writes members and elements with their commas. The caller closes what it opens.
pub(super) struct Json<'a, W: Write> {
    out: &'a mut W,
    first: bool,
}

impl<'a, W: Write> Json<'a, W> {
    pub fn new(out: &'a mut W) -> Self {
        Self { out, first: true }
    }

    fn comma(&mut self) -> Result<()> {
        if !std::mem::replace(&mut self.first, false) {
            self.out.write_all(b",")?;
        }
        Ok(())
    }

    /// An object or array, as an element or, with a name, as a member.
    pub fn nest(
        &mut self,
        name: &str,
        [open, close]: [&str; 2],
        inner: impl FnOnce(&mut Self) -> Result<()>,
    ) -> Result<()> {
        self.key(name)?;
        self.out.write_all(open.as_bytes())?;
        self.first = true;
        inner(self)?;
        self.out.write_all(close.as_bytes())?;
        self.first = false;
        Ok(())
    }

    fn key(&mut self, name: &str) -> Result<()> {
        self.comma()?;
        if !name.is_empty() {
            quote(name, self.out)?;
            self.out.write_all(b":")?;
        }
        Ok(())
    }

    /// A text, as an element or, with a name, as a member.
    pub fn text(&mut self, name: &str, value: &str) -> Result<()> {
        self.key(name)?;
        quote(value, self.out)
    }

    /// A number, which is `null` if it is not finite.
    pub fn number(&mut self, name: &str, value: f64) -> Result<()> {
        self.key(name)?;
        if value.is_finite() {
            write!(self.out, "{value}")
        } else {
            self.out.write_all(b"null")
        }
    }

    pub fn flag(&mut self, name: &str, value: bool) -> Result<()> {
        self.key(name)?;
        write!(self.out, "{value}")
    }

    pub fn texts(&mut self, name: &str, values: &[impl AsRef<str>]) -> Result<()> {
        self.nest(name, ARRAY, |json| {
            values
                .iter()
                .try_for_each(|value| json.text("", value.as_ref()))
        })
    }
}

pub(super) const OBJECT: [&str; 2] = ["{", "}"];
pub(super) const ARRAY: [&str; 2] = ["[", "]"];

fn quote(text: &str, out: &mut impl Write) -> Result<()> {
    out.write_all(b"\"")?;
    let mut buffer = [0; 4];
    for c in text.chars() {
        match c {
            '"' => out.write_all(b"\\\"")?,
            '\\' => out.write_all(b"\\\\")?,
            '\n' => out.write_all(b"\\n")?,
            c if c < ' ' => write!(out, "\\u{:04x}", u32::from(c))?,
            c => out.write_all(c.encode_utf8(&mut buffer).as_bytes())?,
        }
    }
    out.write_all(b"\"")
}

fn measure<W: Write>(json: &mut Json<'_, W>, name: &str, value: Measure) -> Result<()> {
    json.nest(name, OBJECT, |json| {
        json.number("value", value.value())?;
        json.text("unit", value.unit().symbol())
    })
}

fn basis<W: Write>(json: &mut Json<'_, W>, basis: &Basis) -> Result<()> {
    json.text("basis", &basis.to_string())
}

/// Facts and gains of a finding, which SARIF takes too.
pub(super) fn facts<W: Write>(json: &mut Json<'_, W>, finding: &Finding) -> Result<()> {
    json.nest("evidence", ARRAY, |json| {
        finding.evidence.iter().try_for_each(|fact| {
            json.nest("", OBJECT, |json| {
                json.text("what", &fact.what)?;
                if let Some(value) = fact.value {
                    measure(json, "measure", value)?;
                }
                basis(json, &fact.basis)
            })
        })
    })?;
    json.nest("gains", ARRAY, |json| {
        finding.gains.iter().try_for_each(|gain| {
            json.nest("", OBJECT, |json| {
                json.text("what", gain.what)?;
                measure(json, "before", gain.before)?;
                measure(json, "after", gain.after)?;
                basis(json, &gain.basis)
            })
        })
    })
}

fn body<W: Write>(json: &mut Json<'_, W>, finding: &Finding) -> Result<()> {
    json.text("rule", finding.rule)?;
    json.text("level", finding.level.name())?;
    json.text("verdict", finding.verdict.name())?;
    json.texts("parts", &finding.parts)?;
    json.texts("nets", &finding.nets)?;
    json.text("message", &finding.message)?;
    json.text("advice", &finding.advice)?;
    facts(json, finding)
}

pub(super) fn write(report: &Report, out: &mut impl Write) -> Result<()> {
    Json::new(out).nest("", OBJECT, |json| {
        json.number("version", 1.)?;
        json.number("parts", report.parts as f64)?;
        json.number("nets", report.nets as f64)?;
        json.texts("unknown_nets", &report.unknown_nets)?;
        json.texts("unknown_parts", &report.unknown_parts)?;
        json.nest("rules", ARRAY, |json| {
            RULES.iter().try_for_each(|rule| {
                json.nest("", OBJECT, |json| {
                    json.text("id", rule.id)?;
                    json.text("title", rule.title)?;
                    json.text("aim", rule.aim.name())?;
                    json.texts("keep", rule.keep)?;
                    json.texts("risks", rule.risks)?;
                    json.nest("sources", ARRAY, |json| {
                        rule.sources.iter().try_for_each(|source| {
                            json.nest("", OBJECT, |json| {
                                json.text("title", source.title)?;
                                json.text("url", source.url)
                            })
                        })
                    })
                })
            })
        })?;
        json.nest("findings", ARRAY, |json| {
            let mut all = report.findings.iter();
            all.try_for_each(|finding| json.nest("", OBJECT, |json| body(json, finding)))
        })?;
        json.nest("accepted", ARRAY, |json| {
            report.accepted.iter().try_for_each(|entry| {
                json.nest("", OBJECT, |json| {
                    body(json, &entry.finding)?;
                    json.text("reason", &entry.reason)
                })
            })
        })
    })?;
    out.write_all(b"\n")
}
