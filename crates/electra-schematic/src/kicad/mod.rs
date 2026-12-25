//! Lossless KiCad 9 and 10 property editing and native connectivity extraction.
//! Source text owns all unmodeled fields. Schematic symbols are addressed by UUID
//! and library symbols by entry name.
mod bus;
mod connect;
mod extract;
mod sexpr;
mod sheet;
mod spice;
pub use bus::expand_bus_name;
pub use extract::{
    ExtractedBus, ExtractedJunction, ExtractedLabel, ExtractedNet, ExtractedPin,
    ExtractedSchematic, ExtractedSheetPin, ExtractedSheetRef, ExtractedSymbol, ExtractedWire,
    extract_hierarchy, extract_hierarchy_from_path,
};
use sexpr::{field, invalid, next, split};
pub use sheet::PinType;
use std::io::{Result, Write};

/// Supported KiCad file schemas.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Schematic dated from 20250114 (KiCad 9) to 20260306 (KiCad 10).
    Schematic,
    /// Symbol library dated from 20241209 (KiCad 9) to 20251024 (KiCad 10).
    Symbols,
}
/// A validated root and version, borrowing the entire original document.
pub struct Document<'a> {
    source: &'a str,
    body: &'a str,
    version: &'a str,
    major: u8,
    kind: Kind,
}

/// Schema dates of KiCad 9.0 and of KiCad 10.0. Files of the versions between them hold a part
/// of what 10.0 can hold. Later ones can hold what this reader does not know.
const SCHEMATICS: [u32; 2] = [20_250_114, 20_260_306];
const LIBRARIES: [u32; 2] = [20_241_209, 20_251_024];

fn quoted(value: &str) -> Result<String> {
    if value.chars().any(char::is_control) {
        return Err(invalid("control character in edited field"));
    }
    Ok(format!(
        "\"{}\"",
        value.replace('\\', "\\\\").replace('"', "\\\"")
    ))
}

impl<'a> Document<'a> {
    /// Validate the root, balanced expressions, quoted strings and schema version.
    pub fn parse(source: &'a str) -> Result<Self> {
        let mut tail = source.strip_prefix('\u{feff}').unwrap_or(source);
        let root = next(&mut tail)?.ok_or_else(|| invalid("empty document"))?;
        if next(&mut tail)?.is_some() {
            return Err(invalid("trailing data"));
        }
        let (tag, body) = split(root)?;
        let (kind, [first, last]) = match tag {
            "kicad_sch" => (Kind::Schematic, SCHEMATICS),
            "kicad_symbol_lib" => (Kind::Symbols, LIBRARIES),
            _ => return Err(invalid("unsupported KiCad document")),
        };
        let version = field(body, "version")?
            .map(str::trim)
            .ok_or_else(|| invalid("the KiCad document has no version"))?;
        let date = version.parse::<u32>().unwrap_or(0);
        if version.len() != 8 || !(first..=last).contains(&date) {
            return Err(invalid(&format!(
                "KiCad version '{version}' is not supported, expected {first} to {last}"
            )));
        }
        let major = if date == first { 9 } else { 10 };
        Ok(Self {
            source,
            body,
            version,
            major,
            kind,
        })
    }
    /// Recognized interchange schema.
    pub fn kind(&self) -> Kind {
        self.kind
    }

    /// Raw schema version date string from the file header.
    pub fn version(&self) -> &str {
        self.version
    }

    /// Detected KiCad major version (`9` or `10`).
    pub fn major_version(&self) -> u8 {
        self.major
    }

    /// Write an exact copy, including unknown fields.
    pub fn write(&self, mut out: impl Write) -> Result<()> {
        out.write_all(self.source.as_bytes())
    }

    /// Replace one existing quoted property on one symbol. All other bytes
    /// pass through unchanged. Ambiguous selectors fail before writing.
    ///
    /// KiCad reads the `Reference` of a placed symbol from its sheet instance and not from the
    /// property. With one instance, both change. The edit fails if the symbol has several, as on
    /// a sheet that is used more than once or with an old instance of another project, and if
    /// its instance table is empty.
    pub fn write_property(
        &self,
        id: &str,
        key: &str,
        value: &str,
        mut out: impl Write,
    ) -> Result<()> {
        let id = quoted(id)?;
        let key = quoted(key)?;
        let replacement = quoted(value)?;
        let mut tail = self.body;
        let mut symbol = None;
        while let Some(node) = next(&mut tail)? {
            if !node.starts_with('(') {
                continue;
            }
            let (tag, mut body) = split(node)?;
            if tag != "symbol" {
                continue;
            }
            let matches = match self.kind {
                Kind::Schematic => field(body, "uuid")?.is_some_and(|v| v.trim() == id),
                Kind::Symbols => next(&mut body)? == Some(id.as_str()),
            };
            if matches && symbol.replace(body).is_some() {
                return Err(invalid("ambiguous symbol"));
            }
        }
        let properties = symbol.ok_or_else(|| invalid("symbol not found"))?;
        let mut body = properties;
        let mut target = None;
        while let Some(node) = next(&mut body)? {
            if !node.starts_with('(') {
                continue;
            }
            let (tag, mut args) = split(node)?;
            if tag == "property" && next(&mut args)? == Some(key.as_str()) {
                let token = next(&mut args)?
                    .filter(|s| s.starts_with('"'))
                    .ok_or_else(|| invalid("expected quoted property"))?;
                if target.replace(token).is_some() {
                    return Err(invalid("ambiguous property"));
                }
            }
        }
        let token = target.ok_or_else(|| invalid("property not found"))?;
        let mut tokens = vec![token];
        if self.kind == Kind::Schematic && key == "\"Reference\"" {
            tokens.extend(instance_reference(properties)?);
        }
        tokens.sort_by_key(|token| token.as_ptr());
        let mut done = 0;
        for token in tokens {
            let start = token.as_ptr() as usize - self.source.as_ptr() as usize;
            out.write_all(&self.source.as_bytes()[done..start])?;
            out.write_all(replacement.as_bytes())?;
            done = start + token.len();
        }
        out.write_all(&self.source.as_bytes()[done..])
    }
}

/// Quoted reference in the only instance of a placed symbol, if it has an instance table.
fn instance_reference(symbol: &str) -> Result<Option<&str>> {
    let Some(mut scope) = field(symbol, "instances")? else {
        return Ok(None);
    };
    for tag in ["project", "path", "reference"] {
        scope = field(scope, tag)
            .map_err(|_| invalid("the symbol has several instances"))?
            .ok_or_else(|| invalid("the symbol instance has no reference"))?;
    }
    next(&mut scope)?
        .filter(|token| token.starts_with('"'))
        .map(Some)
        .ok_or_else(|| invalid("expected quoted reference"))
}
