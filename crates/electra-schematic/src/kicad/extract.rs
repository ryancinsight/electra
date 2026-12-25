//! Connectivity of KiCad 9 and 10 schematics as plain data.
use super::{
    Document, Kind,
    bus::{self, Aliases},
    connect::{Nets, uses},
    sexpr::invalid,
    sheet::{PinType, Point, Scope, Sheet},
};
use std::collections::BTreeMap;
use std::io::Result;
use std::path::Path;

/// Extracted pin on a placed schematic symbol, with world position and resolved net name.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedPin {
    /// Pin number (e.g. `"1"`, `"2"`, `"A"`).
    pub number: String,
    /// Pin name (e.g. `"~"`, `"IN"`, `"C"`), which is that of the alternate function if the symbol
    /// has chosen one.
    pub name: String,
    /// World X coordinate in millimetres.
    pub x_mm: f64,
    /// World Y coordinate in millimetres.
    pub y_mm: f64,
    /// Electrical type of the pin in the same function.
    pub kind: PinType,
    /// Resolved net name connected to this pin.
    pub net: String,
}

/// A placed component symbol extracted from a schematic.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedSymbol {
    /// Symbol library identifier (e.g. `"Device:R"`).
    pub lib_id: String,
    /// Unique symbol instance UUID.
    pub uuid: String,
    /// Reference designator (e.g. `"R1"`, `"D1"`).
    pub reference: String,
    /// Component value (e.g. `"1k"`, `"10u"`).
    pub value: String,
    /// Symbol properties map (`Footprint`, `Sim.Device`, `Sim.Params`, `Sim.Pins`, etc.).
    pub properties: BTreeMap<String, String>,
    /// World X coordinate in millimetres.
    pub x_mm: f64,
    /// World Y coordinate in millimetres.
    pub y_mm: f64,
    /// Rotation angle in degrees.
    pub rotation_deg: f64,
    /// Unit of a part with several units.
    pub unit: u32,
    /// The symbol or its sheet is excluded from simulation.
    pub excluded_from_sim: bool,
    /// The symbol and its sheets take part in the bill of materials. KiCad never lists a power
    /// symbol, whatever this says.
    pub in_bom: bool,
    /// The symbol and its sheets take part in the board.
    pub on_board: bool,
    /// The symbol or its sheet is marked as not to be fitted ("do not populate").
    ///
    /// This and the flags above are those of one unit in the base design. KiCad keeps the units
    /// of a part alike, but a file can differ. Design variants are not read.
    pub dnp: bool,
    /// The symbol only names a net, as a supply or ground symbol does.
    pub power: bool,
    /// Resolved pins belonging to this placed symbol.
    pub pins: Vec<ExtractedPin>,
}

/// A wire segment connecting two schematic points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtractedWire {
    /// Start point `(x_mm, y_mm)`.
    pub start: (f64, f64),
    /// End point `(x_mm, y_mm)`.
    pub end: (f64, f64),
}

/// A schematic junction dot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtractedJunction {
    /// Position `(x_mm, y_mm)`.
    pub pos: (f64, f64),
}

/// A net label (`label`, `global_label`, or `hierarchical_label`).
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedLabel {
    /// Label text.
    pub name: String,
    /// Label kind (`"local"`, `"global"`, or `"hierarchical"`).
    pub kind: String,
    /// Position `(x_mm, y_mm)`.
    pub pos: (f64, f64),
}

/// A resolved electrical net linking placed symbol pins.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtractedNet {
    /// Canonical net name (`"0"` for ground).
    pub name: String,
    /// Connected `(reference, pin_number)` pairs, without those of power symbols.
    pub pins: Vec<(String, String)>,
}

/// A pin declared on a hierarchical `(sheet ...)` instance.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedSheetPin {
    /// Pin name (may be a scalar net or a bus like `"DATA[0..3]"`).
    pub name: String,
    /// Pin direction (`"input"`, `"output"`, `"bidirectional"`, `"tri_state"`, `"passive"`).
    pub direction: String,
    /// World position `(x_mm, y_mm)` on the parent sheet.
    pub pos: (f64, f64),
    /// Resolved parent net name (empty for bus pins).
    pub net: String,
}

/// A hierarchical child sheet instance `(sheet ...)` referencing a `.kicad_sch` file.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedSheetRef {
    /// Sheet instance name (`Sheetname` property).
    pub name: String,
    /// Relative schematic file path (`Sheetfile` property).
    pub file: String,
    /// Sheet instance UUID.
    pub uuid: String,
    /// Sheet boundary pins connecting parent wires/buses to child hierarchical labels.
    pub pins: Vec<ExtractedSheetPin>,
}

/// A bus segment connecting two schematic points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtractedBus {
    /// Start point `(x_mm, y_mm)`.
    pub start: (f64, f64),
    /// End point `(x_mm, y_mm)`.
    pub end: (f64, f64),
}

/// Extracted connectivity and simulation metadata from a KiCad 9/10 `.kicad_sch` document.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedSchematic {
    /// Schema version string from the file header (e.g. `"20250114"` or `"20260115"`).
    pub version: String,
    /// Placed symbols with resolved pin nets.
    pub symbols: Vec<ExtractedSymbol>,
    /// Resolved nets sorted by name.
    pub nets: Vec<ExtractedNet>,
    /// Wire segments.
    pub wires: Vec<ExtractedWire>,
    /// Bus segments.
    pub buses: Vec<ExtractedBus>,
    /// Junction dots.
    pub junctions: Vec<ExtractedJunction>,
    /// Net labels.
    pub labels: Vec<ExtractedLabel>,
    /// Hierarchical child sheet references on this sheet.
    pub sheets: Vec<ExtractedSheetRef>,
    /// Texts, which can hold SPICE directives.
    pub texts: Vec<String>,
}

impl Document<'_> {
    /// Extract placed symbols, wires, junctions, labels, and resolved net connectivity from a
    /// KiCad 9 or 10 schematic document. Child sheets are listed, and not read.
    pub fn extract_schematic(&self) -> Result<ExtractedSchematic> {
        let sheet = self.sheet()?;
        let links = vec![vec![None; sheet.children.len()]];
        extract(self.version, &[sheet], &links, Aliases::new())
    }

    fn sheet(&self) -> Result<Sheet> {
        if self.kind != Kind::Schematic {
            return Err(invalid("expected a kicad_sch document"));
        }
        Sheet::read(self.body)
    }
}

/// Position of a file that a sheet names, from the folder of the root file. One file has one
/// name, so that a cycle comes back to it.
fn beside(parent: &str, file: &str) -> String {
    let mut parts: Vec<&str> = Vec::new();
    let absolute = file.starts_with('/') || file.get(1..3) == Some(":/");
    if !absolute && let Some((folder, _)) = parent.rsplit_once('/') {
        parts.extend(folder.split('/'));
    }
    for part in file.split('/') {
        match part {
            "." => {}
            ".." if parts.last().is_some_and(|last| !["", ".."].contains(last)) => {
                parts.pop();
            }
            part => parts.push(part),
        }
    }
    parts.join("/")
}

/// Recursively extract and flatten a multi-sheet KiCad 9/10 schematic hierarchy with bus expansion.
///
/// Child sheets referenced by `(sheet ...)` are loaded once each via `loader(file)`, where the
/// name of a file is relative to the root file. Cycles are rejected with
/// `ErrorKind::InvalidData`. Local nets have the names of their sheets as a prefix, as
/// `Sheet/net`. A reference has it only if the file does not state one for this use of its
/// sheet.
///
/// KiCad 10 keeps the bus aliases in the project file, which only
/// [`extract_hierarchy_from_path`] reads.
pub fn extract_hierarchy(
    root: &Document<'_>,
    loader: &mut impl FnMut(&str) -> Result<String>,
) -> Result<ExtractedSchematic> {
    hierarchy(root, loader, Aliases::new())
}

fn hierarchy(
    root: &Document<'_>,
    loader: &mut impl FnMut(&str) -> Result<String>,
    aliases: Aliases,
) -> Result<ExtractedSchematic> {
    let mut sheets = vec![root.sheet()?];
    let mut names = vec![String::new()];
    let mut links: Vec<Vec<Option<usize>>> = Vec::new();
    while links.len() < sheets.len() {
        let at = links.len();
        let mut found = Vec::new();
        for index in 0..sheets[at].children.len() {
            let file = &sheets[at].children[index].file;
            if file.contains("${") {
                return Err(invalid(&format!(
                    "the sheet file '{file}' holds a variable"
                )));
            }
            let name = beside(&names[at], file);
            let known = names.iter().skip(1).position(|known| *known == name);
            found.push(Some(match known {
                Some(place) => place + 1,
                None => {
                    let source = loader(&name)?;
                    let read = Document::parse(&source).and_then(|document| document.sheet());
                    sheets.push(read.map_err(|e| invalid(&format!("{name}: {e}")))?);
                    names.push(name);
                    sheets.len() - 1
                }
            }));
        }
        links.push(found);
    }
    acyclic(&links, &names)?;
    extract(root.version, &sheets, &links, aliases)
}

/// Refuse a file that uses itself, over any number of others.
fn acyclic(links: &[Vec<Option<usize>>], names: &[String]) -> Result<()> {
    // Take away files that only files already taken use. A cycle stays.
    let mut waiting = vec![0_usize; links.len()];
    for file in links.iter().flatten().flatten() {
        waiting[*file] += 1;
    }
    let mut free: Vec<usize> = (0..links.len()).filter(|at| waiting[*at] == 0).collect();
    let mut taken = 0;
    while let Some(at) = free.pop() {
        taken += 1;
        for file in links[at].iter().flatten() {
            waiting[*file] -= 1;
            if waiting[*file] == 0 {
                free.push(*file);
            }
        }
    }
    if taken == links.len() {
        return Ok(());
    }
    let cyclic = waiting.iter().position(|count| *count > 0).unwrap_or(0);
    Err(invalid(&format!(
        "cyclic hierarchical sheet '{}'",
        names[cyclic]
    )))
}

/// Read a root `.kicad_sch` file and recursively extract its hierarchy from sibling paths. Takes
/// the bus aliases of the project file beside it, if there is one.
pub fn extract_hierarchy_from_path(path: &Path) -> Result<ExtractedSchematic> {
    let root_text = std::fs::read_to_string(path)?;
    let root_doc = Document::parse(&root_text)?;
    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));
    let aliases = match std::fs::read_to_string(path.with_extension("kicad_pro")) {
        Ok(project) => bus::project_aliases(&project)?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Aliases::new(),
        Err(e) => return Err(e),
    };
    // One file has one name, although paths can lead to it in several ways.
    let own = std::fs::canonicalize(path)?;
    let mut loader = |rel: &str| {
        let file = base_dir.join(rel);
        if std::fs::canonicalize(&file).is_ok_and(|full| full == own) {
            return Err(invalid(&format!("cyclic hierarchical sheet '{rel}'")));
        }
        std::fs::read_to_string(&file)
            .map_err(|e| std::io::Error::new(e.kind(), format!("sheet '{rel}': {e}")))
    };
    hierarchy(&root_doc, &mut loader, aliases)
}

fn extract(
    version: &str,
    sheets: &[Sheet],
    links: &[Vec<Option<usize>>],
    mut aliases: Aliases,
) -> Result<ExtractedSchematic> {
    let uses = uses(sheets, links)?;
    for sheet in sheets {
        for (name, members) in &sheet.aliases {
            if aliases.get(name).is_some_and(|known| known != members) {
                return Err(invalid(&format!("two bus aliases have the name '{name}'")));
            }
            aliases.insert(name.clone(), members.clone());
        }
    }
    let (mut nets, parts, points) = Nets::new(&uses, &aliases)?;
    let mut out = ExtractedSchematic {
        version: version.to_owned(),
        symbols: Vec::with_capacity(parts.len()),
        nets: Vec::new(),
        wires: Vec::new(),
        buses: Vec::new(),
        junctions: Vec::new(),
        labels: Vec::new(),
        sheets: Vec::new(),
        texts: Vec::new(),
    };
    let mut members: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
    for part in parts {
        let mut pins = Vec::with_capacity(part.pins.len());
        for pin in &part.pins {
            let net = nets.name(pin);
            if !part.reference.starts_with('#') {
                let entry = members.entry(net.clone()).or_default();
                entry.push((part.reference.clone(), pin.number.clone()));
            }
            let (x_mm, y_mm) = pin.at.millimetres();
            pins.push(ExtractedPin {
                number: pin.number.clone(),
                name: pin.name.clone(),
                kind: pin.kind,
                x_mm,
                y_mm,
                net,
            });
        }
        let symbol = part.symbol;
        let flags = symbol.flags.within(uses[part.scope].flags);
        let property = |name: &str| symbol.properties.get(name).cloned();
        let (x_mm, y_mm) = symbol.at.millimetres();
        out.symbols.push(ExtractedSymbol {
            lib_id: symbol.lib_id.clone(),
            uuid: symbol.uuid.clone(),
            reference: part.reference,
            value: property("Value").unwrap_or_default(),
            properties: symbol.properties.clone(),
            x_mm,
            y_mm,
            rotation_deg: symbol.rotation,
            unit: part.unit,
            excluded_from_sim: flags.no_simulation,
            in_bom: !flags.no_order,
            on_board: !flags.no_board,
            dnp: flags.not_fitted,
            power: part.power,
            pins,
        });
    }
    out.nets = members
        .into_iter()
        .map(|(name, mut pins)| {
            // Every unit of a part repeats the pins that they share.
            let mut seen = std::collections::HashSet::new();
            pins.retain(|pin| seen.insert(pin.clone()));
            ExtractedNet { name, pins }
        })
        .collect();
    let mm = Point::millimetres;
    for (one, points) in uses.iter().zip(&points) {
        let sheet = one.sheet;
        out.wires
            .extend(sheet.wires.iter().map(|[a, b]| ExtractedWire {
                start: mm(*a),
                end: mm(*b),
            }));
        out.buses
            .extend(sheet.buses.iter().map(|[a, b]| ExtractedBus {
                start: mm(*a),
                end: mm(*b),
            }));
        let junctions = sheet.junctions.iter();
        out.junctions
            .extend(junctions.map(|p| ExtractedJunction { pos: mm(*p) }));
        out.labels.extend(sheet.labels.iter().map(|label| {
            ExtractedLabel {
                name: label.name.clone(),
                kind: match label.scope {
                    Scope::Local => "local",
                    Scope::Global => "global",
                    Scope::Hierarchical => "hierarchical",
                }
                .into(),
                pos: mm(label.at),
            }
        }));
        out.sheets.extend(sheet.children.iter().map(|child| {
            ExtractedSheetRef {
                name: child.name.clone(),
                file: child.file.clone(),
                uuid: child.uuid.clone(),
                pins: child
                    .pins
                    .iter()
                    .map(|pin| ExtractedSheetPin {
                        name: pin.name.clone(),
                        direction: pin.direction.clone(),
                        pos: mm(pin.at),
                        net: nets.name_at(points, pin.at),
                    })
                    .collect(),
            }
        }));
        if !one.flags.no_simulation {
            out.texts.extend(sheet.texts.iter().cloned());
        }
    }
    Ok(out)
}
