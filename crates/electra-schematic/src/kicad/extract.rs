//! Native Rust schematic connectivity extraction and SPICE netlist export from KiCad 9/10 `.kicad_sch`.
use super::{
    Document, Kind,
    sexpr::{field, invalid, next, split},
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Result;
use std::path::Path;

/// Pin definition extracted from a `(lib_symbols ...)` entry.
#[derive(Debug, Clone, PartialEq)]
struct LibPin {
    number: String,
    name: String,
    /// Local coordinates relative to the symbol origin in millimetres.
    x_mm: f64,
    y_mm: f64,
}

/// Extracted pin on a placed schematic symbol, with world position and resolved net name.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtractedPin {
    /// Pin number (e.g. `"1"`, `"2"`, `"A"`).
    pub number: String,
    /// Pin name (e.g. `"~"`, `"IN"`, `"C"`).
    pub name: String,
    /// World X coordinate in millimetres.
    pub x_mm: f64,
    /// World Y coordinate in millimetres.
    pub y_mm: f64,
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
    /// Connected `(reference, pin_number)` pairs.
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
    /// Resolved parent net name (empty for unexpanded bus pins).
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
}

/// Expand KiCad bus notation into ordered scalar member net names.
///
/// Supports numeric ranges (`DATA[0..3]`, `DATA[3..0]`) and brace groups (`{A,B,C}`,
/// `BUS{CLK,MOSI}`). Plain scalar names return a single-element vector.
#[must_use]
pub fn expand_bus_name(name: &str) -> Vec<String> {
    let trimmed = name.trim();
    if let Some(open) = trimmed.find('[')
        && let Some(close) = trimmed[open..].find(']')
    {
        let prefix = &trimmed[..open];
        let range = &trimmed[open + 1..open + close];
        let suffix = &trimmed[open + close + 1..];
        if let Some((a_s, b_s)) = range.split_once("..")
            && let (Ok(a), Ok(b)) = (a_s.trim().parse::<i64>(), b_s.trim().parse::<i64>())
        {
            let mut out = Vec::new();
            if a <= b {
                for i in a..=b {
                    out.push(format!("{prefix}{i}{suffix}"));
                }
            } else {
                let mut i = a;
                while i >= b {
                    out.push(format!("{prefix}{i}{suffix}"));
                    i -= 1;
                }
            }
            return out;
        }
    }
    if let Some(open) = trimmed.find('{')
        && let Some(close) = trimmed[open..].find('}')
    {
        let prefix = &trimmed[..open];
        let inner = &trimmed[open + 1..open + close];
        let suffix = &trimmed[open + close + 1..];
        let members: Vec<String> = inner
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| format!("{prefix}{s}{suffix}"))
            .collect();
        if !members.is_empty() {
            return members;
        }
    }
    vec![trimmed.to_owned()]
}

/// Round millimetres to a 0.01 mm integer grid key so touching wire/pin endpoints match exactly.
fn grid_key(x_mm: f64, y_mm: f64) -> (i64, i64) {
    ((x_mm * 100.).round() as i64, (y_mm * 100.).round() as i64)
}

fn unquote(token: &str) -> String {
    let inner = token
        .strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .unwrap_or(token);
    let mut out = String::with_capacity(inner.len());
    let mut chars = inner.chars();
    while let Some(c) = chars.next() {
        if c == '\\' {
            if let Some(next_c) = chars.next() {
                out.push(next_c);
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn parse_at(body: &str) -> Result<(f64, f64, f64)> {
    let mut tail = body;
    let x = next(&mut tail)?
        .ok_or_else(|| invalid("missing x in (at ...)"))?
        .parse::<f64>()
        .map_err(|_| invalid("invalid x in (at ...)"))?;
    let y = next(&mut tail)?
        .ok_or_else(|| invalid("missing y in (at ...)"))?
        .parse::<f64>()
        .map_err(|_| invalid("invalid y in (at ...)"))?;
    let rot = next(&mut tail)?
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap_or(0.);
    Ok((x, y, rot))
}

fn parse_lib_symbol_pins(sym_body: &str, out: &mut Vec<LibPin>) -> Result<()> {
    let mut tail = sym_body;
    while let Some(node) = next(&mut tail)? {
        if !node.starts_with('(') {
            continue;
        }
        let (tag, body) = split(node)?;
        if tag == "symbol" {
            let mut inner = body;
            let _sub_name = next(&mut inner)?;
            parse_lib_symbol_pins(inner, out)?;
        } else if tag == "pin" {
            let (mut x_mm, mut y_mm) = (0., 0.);
            let (mut number, mut name) = (String::new(), String::new());
            let mut ptail = body;
            while let Some(child) = next(&mut ptail)? {
                if !child.starts_with('(') {
                    continue;
                }
                let (ctag, mut cbody) = split(child)?;
                match ctag {
                    "at" => {
                        let (x, y, _) = parse_at(cbody)?;
                        x_mm = x;
                        y_mm = y;
                    }
                    "number" => {
                        if let Some(tok) = next(&mut cbody)? {
                            number = unquote(tok);
                        }
                    }
                    "name" => {
                        if let Some(tok) = next(&mut cbody)? {
                            name = unquote(tok);
                        }
                    }
                    _ => {}
                }
            }
            if !number.is_empty() {
                out.push(LibPin {
                    number,
                    name,
                    x_mm,
                    y_mm,
                });
            }
        }
    }
    Ok(())
}

fn parse_lib_symbols(body: &str) -> Result<HashMap<String, Vec<LibPin>>> {
    let mut map = HashMap::new();
    let mut tail = body;
    while let Some(node) = next(&mut tail)? {
        if !node.starts_with('(') {
            continue;
        }
        let (tag, mut sym_body) = split(node)?;
        if tag != "symbol" {
            continue;
        }
        let Some(name_tok) = next(&mut sym_body)? else {
            continue;
        };
        let lib_id = unquote(name_tok);
        let mut pins = Vec::new();
        parse_lib_symbol_pins(sym_body, &mut pins)?;
        map.insert(lib_id, pins);
    }
    Ok(map)
}

fn transform_pin(
    pin: &LibPin,
    sym_x: f64,
    sym_y: f64,
    rot_deg: f64,
    mirror_x: bool,
    mirror_y: bool,
) -> (f64, f64) {
    // KiCad symbol-library Y points up; schematic sheet Y points down.
    let mut lx = pin.x_mm;
    let mut ly = -pin.y_mm;
    if mirror_x {
        ly = -ly;
    }
    if mirror_y {
        lx = -lx;
    }
    let rad = rot_deg.to_radians();
    let (s, c) = rad.sin_cos();
    let rx = lx * c + ly * s;
    let ry = -lx * s + ly * c;
    (sym_x + rx, sym_y + ry)
}

struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            self.parent[rb] = ra;
        }
    }
}

fn is_ground_name(name: &str) -> bool {
    let upper = name.trim().to_ascii_uppercase();
    matches!(
        upper.as_str(),
        "0" | "GND" | "AGND" | "DGND" | "PGND" | "POWER:GND" | "VSS"
    )
}

impl Document<'_> {
    /// Extract placed symbols, wires, junctions, labels, and resolved net connectivity from a
    /// KiCad 9 or 10 schematic document.
    pub fn extract_schematic(&self) -> Result<ExtractedSchematic> {
        if self.kind != Kind::Schematic {
            return Err(invalid("extract_schematic requires a kicad_sch document"));
        }
        let mut lib_symbols: HashMap<String, Vec<LibPin>> = HashMap::new();
        let mut raw_symbols: Vec<(ExtractedSymbol, bool, bool)> = Vec::new();
        let mut wires = Vec::new();
        let mut buses = Vec::new();
        let mut junctions = Vec::new();
        let mut labels = Vec::new();
        let mut sheets = Vec::new();

        let mut tail = self.body;
        while let Some(node) = next(&mut tail)? {
            if !node.starts_with('(') {
                continue;
            }
            let (tag, mut body) = split(node)?;
            match tag {
                "lib_symbols" => {
                    lib_symbols = parse_lib_symbols(body)?;
                }
                "wire" => {
                    if let Some(pts) = field(body, "pts")? {
                        let mut coords = Vec::new();
                        let mut pt_tail = pts;
                        while let Some(pt) = next(&mut pt_tail)? {
                            if !pt.starts_with('(') {
                                continue;
                            }
                            let (ptag, mut pbody) = split(pt)?;
                            if ptag == "xy" {
                                let x = next(&mut pbody)?
                                    .ok_or_else(|| invalid("missing x in (xy ...)"))?
                                    .parse::<f64>()
                                    .map_err(|_| invalid("invalid x in (xy ...)"))?;
                                let y = next(&mut pbody)?
                                    .ok_or_else(|| invalid("missing y in (xy ...)"))?
                                    .parse::<f64>()
                                    .map_err(|_| invalid("invalid y in (xy ...)"))?;
                                coords.push((x, y));
                            }
                        }
                        for pair in coords.windows(2) {
                            wires.push(ExtractedWire {
                                start: pair[0],
                                end: pair[1],
                            });
                        }
                    }
                }
                "bus" => {
                    if let Some(pts) = field(body, "pts")? {
                        let mut coords = Vec::new();
                        let mut pt_tail = pts;
                        while let Some(pt) = next(&mut pt_tail)? {
                            if !pt.starts_with('(') {
                                continue;
                            }
                            let (ptag, mut pbody) = split(pt)?;
                            if ptag == "xy" {
                                let x = next(&mut pbody)?
                                    .ok_or_else(|| invalid("missing x in (xy ...)"))?
                                    .parse::<f64>()
                                    .map_err(|_| invalid("invalid x in (xy ...)"))?;
                                let y = next(&mut pbody)?
                                    .ok_or_else(|| invalid("missing y in (xy ...)"))?
                                    .parse::<f64>()
                                    .map_err(|_| invalid("invalid y in (xy ...)"))?;
                                coords.push((x, y));
                            }
                        }
                        for pair in coords.windows(2) {
                            buses.push(ExtractedBus {
                                start: pair[0],
                                end: pair[1],
                            });
                        }
                    }
                }
                "sheet" => {
                    let mut name = String::new();
                    let mut file = String::new();
                    let mut uuid = String::new();
                    let mut pins = Vec::new();
                    let mut stail = body;
                    while let Some(child) = next(&mut stail)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "uuid" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    uuid = unquote(tok);
                                }
                            }
                            "property" => {
                                if let (Some(k), Some(v)) = (next(&mut cbody)?, next(&mut cbody)?) {
                                    let key = unquote(k);
                                    if key == "Sheetname" {
                                        name = unquote(v);
                                    } else if key == "Sheetfile" {
                                        file = unquote(v);
                                    }
                                }
                            }
                            "pin" => {
                                let pname = next(&mut cbody)?.map(unquote).unwrap_or_default();
                                let direction = next(&mut cbody)?.map(unquote).unwrap_or_default();
                                let pos = if let Some(at) = field(cbody, "at")? {
                                    let (x, y, _) = parse_at(at)?;
                                    (x, y)
                                } else {
                                    (0., 0.)
                                };
                                if !pname.is_empty() {
                                    pins.push(ExtractedSheetPin {
                                        name: pname,
                                        direction,
                                        pos,
                                        net: String::new(),
                                    });
                                }
                            }
                            _ => {}
                        }
                    }
                    if !file.is_empty() {
                        sheets.push(ExtractedSheetRef {
                            name: if name.is_empty() { file.clone() } else { name },
                            file,
                            uuid,
                            pins,
                        });
                    }
                }
                "junction" => {
                    if let Some(at) = field(body, "at")? {
                        let (x, y, _) = parse_at(at)?;
                        junctions.push(ExtractedJunction { pos: (x, y) });
                    }
                }
                "label" | "global_label" | "hierarchical_label" => {
                    let Some(name_tok) = next(&mut body)? else {
                        continue;
                    };
                    let name = unquote(name_tok);
                    let pos = if let Some(at) = field(body, "at")? {
                        let (x, y, _) = parse_at(at)?;
                        (x, y)
                    } else {
                        continue;
                    };
                    let kind = match tag {
                        "global_label" => "global",
                        "hierarchical_label" => "hierarchical",
                        _ => "local",
                    };
                    labels.push(ExtractedLabel {
                        name,
                        kind: kind.to_owned(),
                        pos,
                    });
                }
                "symbol" => {
                    let mut lib_id = String::new();
                    let mut uuid = String::new();
                    let mut properties = BTreeMap::new();
                    let (mut x_mm, mut y_mm, mut rotation_deg) = (0., 0., 0.);
                    let (mut mirror_x, mut mirror_y) = (false, false);
                    let mut stail = body;
                    while let Some(child) = next(&mut stail)? {
                        if !child.starts_with('(') {
                            continue;
                        }
                        let (ctag, mut cbody) = split(child)?;
                        match ctag {
                            "lib_id" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    lib_id = unquote(tok);
                                }
                            }
                            "uuid" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    uuid = unquote(tok);
                                }
                            }
                            "at" => {
                                let (x, y, r) = parse_at(cbody)?;
                                x_mm = x;
                                y_mm = y;
                                rotation_deg = r;
                            }
                            "mirror" => {
                                if let Some(tok) = next(&mut cbody)? {
                                    if tok == "x" {
                                        mirror_x = true;
                                    } else if tok == "y" {
                                        mirror_y = true;
                                    }
                                }
                            }
                            "property" => {
                                if let (Some(k), Some(v)) = (next(&mut cbody)?, next(&mut cbody)?) {
                                    properties.insert(unquote(k), unquote(v));
                                }
                            }
                            _ => {}
                        }
                    }
                    let reference = properties.get("Reference").cloned().unwrap_or_default();
                    let value = properties.get("Value").cloned().unwrap_or_default();
                    raw_symbols.push((
                        ExtractedSymbol {
                            lib_id,
                            uuid,
                            reference,
                            value,
                            properties,
                            x_mm,
                            y_mm,
                            rotation_deg,
                            pins: Vec::new(),
                        },
                        mirror_x,
                        mirror_y,
                    ));
                }
                _ => {}
            }
        }

        // Compute world coordinates for every placed symbol pin.
        for (sym, mx, my) in &mut raw_symbols {
            if let Some(lib_pins) = lib_symbols.get(&sym.lib_id) {
                for lp in lib_pins {
                    let (px, py) =
                        transform_pin(lp, sym.x_mm, sym.y_mm, sym.rotation_deg, *mx, *my);
                    sym.pins.push(ExtractedPin {
                        number: lp.number.clone(),
                        name: lp.name.clone(),
                        x_mm: px,
                        y_mm: py,
                        net: String::new(),
                    });
                }
            }
        }

        // Build point index and union-find over wires, junctions, labels, and pins.
        let mut pts: HashMap<(i64, i64), usize> = HashMap::new();
        let mut intern = |p: (f64, f64)| -> usize {
            let k = grid_key(p.0, p.1);
            let next_id = pts.len();
            *pts.entry(k).or_insert(next_id)
        };
        for w in &wires {
            intern(w.start);
            intern(w.end);
        }
        for b in &buses {
            intern(b.start);
            intern(b.end);
        }
        for j in &junctions {
            intern(j.pos);
        }
        for l in &labels {
            intern(l.pos);
        }
        for sh in &sheets {
            for p in &sh.pins {
                intern(p.pos);
            }
        }
        for (sym, _, _) in &raw_symbols {
            for p in &sym.pins {
                intern((p.x_mm, p.y_mm));
            }
        }

        let mut uf = UnionFind::new(pts.len());
        for w in &wires {
            let a = pts[&grid_key(w.start.0, w.start.1)];
            let b = pts[&grid_key(w.end.0, w.end.1)];
            uf.union(a, b);
        }
        for b in &buses {
            let a = pts[&grid_key(b.start.0, b.start.1)];
            let c = pts[&grid_key(b.end.0, b.end.1)];
            uf.union(a, c);
        }
        // Connect labels sharing the same name (case-sensitive per KiCad).
        let mut label_roots: HashMap<&str, usize> = HashMap::new();
        for l in &labels {
            let id = pts[&grid_key(l.pos.0, l.pos.1)];
            if let Some(&prev) = label_roots.get(l.name.as_str()) {
                uf.union(prev, id);
            } else {
                label_roots.insert(l.name.as_str(), id);
            }
        }
        // Connect all ground power symbols together.
        let mut gnd_root: Option<usize> = None;
        for (sym, _, _) in &raw_symbols {
            if is_ground_name(&sym.lib_id) || is_ground_name(&sym.value) {
                for p in &sym.pins {
                    let id = pts[&grid_key(p.x_mm, p.y_mm)];
                    if let Some(gr) = gnd_root {
                        uf.union(gr, id);
                    } else {
                        gnd_root = Some(id);
                    }
                }
            }
        }

        // Assign canonical net names per union-find root.
        let mut root_names: HashMap<usize, String> = HashMap::new();
        if let Some(gr) = gnd_root {
            root_names.insert(uf.find(gr), "0".to_owned());
        }
        for l in &labels {
            let root = uf.find(pts[&grid_key(l.pos.0, l.pos.1)]);
            let canonical = if is_ground_name(&l.name) {
                "0".to_owned()
            } else {
                l.name.clone()
            };
            root_names
                .entry(root)
                .and_modify(|existing| {
                    if existing != "0" && canonical == "0" {
                        *existing = "0".to_owned();
                    }
                })
                .or_insert(canonical);
        }
        let mut next_net = 1usize;
        let mut symbols = Vec::with_capacity(raw_symbols.len());
        let mut net_pins: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();

        for (mut sym, _, _) in raw_symbols {
            for p in &mut sym.pins {
                let root = uf.find(pts[&grid_key(p.x_mm, p.y_mm)]);
                let name = root_names
                    .entry(root)
                    .or_insert_with(|| {
                        let n = format!("N{next_net}");
                        next_net += 1;
                        n
                    })
                    .clone();
                p.net = name.clone();
                net_pins
                    .entry(name)
                    .or_default()
                    .push((sym.reference.clone(), p.number.clone()));
            }
            symbols.push(sym);
        }

        for sh in &mut sheets {
            for sp in &mut sh.pins {
                let root = uf.find(pts[&grid_key(sp.pos.0, sp.pos.1)]);
                sp.net = root_names
                    .entry(root)
                    .or_insert_with(|| {
                        let n = format!("N{next_net}");
                        next_net += 1;
                        n
                    })
                    .clone();
            }
        }

        let nets = net_pins
            .into_iter()
            .map(|(name, pins)| ExtractedNet { name, pins })
            .collect();

        Ok(ExtractedSchematic {
            version: self.version.to_owned(),
            symbols,
            nets,
            wires,
            buses,
            junctions,
            labels,
            sheets,
        })
    }
}

/// Recursively extract and flatten a multi-sheet KiCad 9/10 schematic hierarchy with bus expansion.
///
/// Child sheets referenced by `(sheet ...)` are loaded via `loader(&sheetfile)`. Cycles are
/// rejected with `ErrorKind::InvalidData`. Global labels and ground nets are merged across all
/// sheets; local nets and symbol references are prefixed with `/SheetName/...`.
pub fn extract_hierarchy(
    root: &Document<'_>,
    loader: &mut impl FnMut(&str) -> Result<String>,
) -> Result<ExtractedSchematic> {
    struct FlatBuilder {
        symbols: Vec<ExtractedSymbol>,
        wires: Vec<ExtractedWire>,
        buses: Vec<ExtractedBus>,
        junctions: Vec<ExtractedJunction>,
        labels: Vec<ExtractedLabel>,
        sheets: Vec<ExtractedSheetRef>,
        /// Union-find over flattened net names.
        net_ids: HashMap<String, usize>,
        net_names: Vec<String>,
        uf: UnionFind,
    }
    impl FlatBuilder {
        fn intern_net(&mut self, name: &str) -> usize {
            if let Some(&id) = self.net_ids.get(name) {
                return id;
            }
            let id = self.net_names.len();
            self.net_ids.insert(name.to_owned(), id);
            self.net_names.push(name.to_owned());
            self.uf.parent.push(id);
            id
        }
        fn connect(&mut self, a: &str, b: &str) {
            let ia = self.intern_net(a);
            let ib = self.intern_net(b);
            self.uf.union(ia, ib);
        }
    }

    fn visit(
        doc: &Document<'_>,
        prefix: &str,
        parent_pin_map: &HashMap<String, String>,
        loader: &mut impl FnMut(&str) -> Result<String>,
        stack: &mut HashSet<String>,
        out: &mut FlatBuilder,
    ) -> Result<()> {
        let local = doc.extract_schematic()?;
        let global_labels: HashSet<&str> = local
            .labels
            .iter()
            .filter(|l| l.kind == "global")
            .map(|l| l.name.as_str())
            .collect();
        let hier_labels: HashSet<&str> = local
            .labels
            .iter()
            .filter(|l| l.kind == "hierarchical")
            .map(|l| l.name.as_str())
            .collect();

        let scope_net = |raw: &str| -> String {
            if raw == "0" || is_ground_name(raw) {
                "0".to_owned()
            } else if global_labels.contains(raw) || prefix.is_empty() {
                raw.to_owned()
            } else {
                format!("{prefix}/{raw}")
            }
        };

        // Connect child hierarchical labels to parent sheet pin nets (expanding buses lane-by-lane).
        for hl in &hier_labels {
            let members = expand_bus_name(hl);
            for member in members {
                let child_net = scope_net(&member);
                out.intern_net(&child_net);
                if let Some(parent_net) = parent_pin_map.get(&member) {
                    out.connect(parent_net, &child_net);
                }
            }
        }

        for mut sym in local.symbols {
            if !prefix.is_empty() && !sym.reference.starts_with('#') {
                sym.reference = format!("{prefix}/{}", sym.reference);
            }
            for p in &mut sym.pins {
                let scoped = scope_net(&p.net);
                out.intern_net(&scoped);
                p.net = scoped;
            }
            out.symbols.push(sym);
        }
        out.wires.extend(local.wires);
        out.buses.extend(local.buses);
        out.junctions.extend(local.junctions);

        for sh in local.sheets {
            if !stack.insert(sh.file.clone()) {
                return Err(invalid(&format!("cyclic hierarchical sheet '{}'", sh.file)));
            }
            let child_src = loader(&sh.file)?;
            let child_doc = Document::parse(&child_src)?;
            let child_prefix = if prefix.is_empty() {
                sh.name.clone()
            } else {
                format!("{prefix}/{}", sh.name)
            };
            let mut child_pin_map = HashMap::new();
            for sp in &sh.pins {
                let pin_members = expand_bus_name(&sp.name);
                let net_members = expand_bus_name(&sp.net);
                if pin_members.len() == net_members.len() && pin_members.len() > 1 {
                    for (pm, nm) in pin_members.into_iter().zip(net_members) {
                        child_pin_map.insert(pm, scope_net(&nm));
                    }
                } else if pin_members.len() > 1 {
                    for pm in pin_members {
                        child_pin_map.insert(pm.clone(), scope_net(&pm));
                    }
                } else {
                    child_pin_map.insert(sp.name.clone(), scope_net(&sp.net));
                }
            }
            out.sheets.push(sh.clone());
            visit(
                &child_doc,
                &child_prefix,
                &child_pin_map,
                loader,
                stack,
                out,
            )?;
            stack.remove(&sh.file);
        }
        drop(global_labels);
        drop(hier_labels);
        out.labels.extend(local.labels);
        Ok(())
    }

    let mut builder = FlatBuilder {
        symbols: Vec::new(),
        wires: Vec::new(),
        buses: Vec::new(),
        junctions: Vec::new(),
        labels: Vec::new(),
        sheets: Vec::new(),
        net_ids: HashMap::new(),
        net_names: Vec::new(),
        uf: UnionFind::new(0),
    };
    let mut stack = HashSet::new();
    visit(root, "", &HashMap::new(), loader, &mut stack, &mut builder)?;

    // Choose canonical net name per equivalence class (prefer "0", then shortest unprefixed name).
    let mut root_name: HashMap<usize, String> = HashMap::new();
    for (name, &id) in &builder.net_ids {
        let r = builder.uf.find(id);
        root_name
            .entry(r)
            .and_modify(|cur| {
                let replace = name == "0"
                    || (cur != "0"
                        && ((cur.contains('/') && !name.contains('/'))
                            || (cur.contains('/') == name.contains('/') && name < cur)));
                if replace {
                    *cur = name.clone();
                }
            })
            .or_insert_with(|| name.clone());
    }

    let mut net_pins: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
    for sym in &mut builder.symbols {
        for p in &mut sym.pins {
            let id = builder.net_ids[&p.net];
            let r = builder.uf.find(id);
            p.net = root_name[&r].clone();
            net_pins
                .entry(p.net.clone())
                .or_default()
                .push((sym.reference.clone(), p.number.clone()));
        }
    }
    let nets = net_pins
        .into_iter()
        .map(|(name, pins)| ExtractedNet { name, pins })
        .collect();

    Ok(ExtractedSchematic {
        version: root.version.to_owned(),
        symbols: builder.symbols,
        nets,
        wires: builder.wires,
        buses: builder.buses,
        junctions: builder.junctions,
        labels: builder.labels,
        sheets: builder.sheets,
    })
}

/// Read a root `.kicad_sch` file and recursively extract its hierarchy from sibling paths.
pub fn extract_hierarchy_from_path(path: &Path) -> Result<ExtractedSchematic> {
    let root_text = std::fs::read_to_string(path)?;
    let root_doc = Document::parse(&root_text)?;
    let base_dir = path.parent().unwrap_or_else(|| Path::new("."));
    extract_hierarchy(&root_doc, &mut |rel| {
        std::fs::read_to_string(base_dir.join(rel))
    })
}

impl ExtractedSchematic {
    /// Emit a SPICE netlist directly parseable by `electra_circuit::parse_nonlinear`.
    #[must_use]
    pub fn to_spice_netlist(&self) -> String {
        let mut out = String::from("* Extracted by electra-schematic\n");
        let mut models = Vec::new();
        for sym in &self.symbols {
            if sym
                .properties
                .get("Spice_Netlist_Enabled")
                .is_some_and(|v| v.eq_ignore_ascii_case("N"))
            {
                continue;
            }
            if is_ground_name(&sym.lib_id)
                || is_ground_name(&sym.value)
                || sym.reference.starts_with('#')
            {
                continue;
            }
            let raw_ref = sym.reference.as_str();
            let (lead, spice_ref) = if let Some((scope, leaf)) = raw_ref.rsplit_once('/') {
                let first = leaf
                    .as_bytes()
                    .first()
                    .map(|b| b.to_ascii_uppercase())
                    .unwrap_or(b'R');
                let clean_scope = scope.replace('/', "_");
                (
                    first,
                    format!("{}_{clean_scope}_{}", &leaf[..1], &leaf[1..]),
                )
            } else {
                let Some(first) = raw_ref.as_bytes().first().map(u8::to_ascii_uppercase) else {
                    continue;
                };
                (first, raw_ref.to_owned())
            };
            let pin_order = ordered_pins(sym);
            let sim_dev = sym
                .properties
                .get("Sim.Device")
                .map(|s| s.to_ascii_uppercase());
            let prefix = sim_dev
                .as_deref()
                .and_then(|d| d.as_bytes().first().copied())
                .unwrap_or(lead);
            match prefix {
                b'R' | b'C' | b'L' if pin_order.len() >= 2 => {
                    let _ = writeln!(
                        out,
                        "{spice_ref} {} {} {}",
                        pin_order[0].net, pin_order[1].net, sym.value
                    );
                }
                b'V' | b'I' if pin_order.len() >= 2 => {
                    let val = sym
                        .properties
                        .get("Sim.Params")
                        .map(String::as_str)
                        .unwrap_or(sym.value.as_str());
                    let _ = writeln!(
                        out,
                        "{spice_ref} {} {} {}",
                        pin_order[0].net, pin_order[1].net, val
                    );
                }
                b'D' if pin_order.len() >= 2 => {
                    let model = sym
                        .properties
                        .get("Spice_Model")
                        .cloned()
                        .unwrap_or_else(|| sym.value.clone());
                    let _ = writeln!(
                        out,
                        "{spice_ref} {} {} {model}",
                        pin_order[0].net, pin_order[1].net
                    );
                    if let Some(params) = sym.properties.get("Sim.Params") {
                        models.push(format!(".model {model} D({params})"));
                    }
                }
                b'Q' if pin_order.len() >= 3 => {
                    let model = sym
                        .properties
                        .get("Spice_Model")
                        .cloned()
                        .unwrap_or_else(|| sym.value.clone());
                    let _ = writeln!(
                        out,
                        "{spice_ref} {} {} {} {model}",
                        pin_order[0].net, pin_order[1].net, pin_order[2].net
                    );
                    if let Some(params) = sym.properties.get("Sim.Params") {
                        let kind = sim_dev.as_deref().unwrap_or("NPN");
                        models.push(format!(".model {model} {kind}({params})"));
                    }
                }
                b'M' if pin_order.len() >= 4 => {
                    let model = sym
                        .properties
                        .get("Spice_Model")
                        .cloned()
                        .unwrap_or_else(|| sym.value.clone());
                    let _ = writeln!(
                        out,
                        "{spice_ref} {} {} {} {} {model}",
                        pin_order[0].net, pin_order[1].net, pin_order[2].net, pin_order[3].net
                    );
                    if let Some(params) = sym.properties.get("Sim.Params") {
                        let kind = sim_dev.as_deref().unwrap_or("NMOS");
                        models.push(format!(".model {model} {kind}({params})"));
                    }
                }
                _ => {}
            }
        }
        for m in models {
            out.push_str(&m);
            out.push('\n');
        }
        out.push_str(".end\n");
        out
    }
}

fn ordered_pins(sym: &ExtractedSymbol) -> Vec<&ExtractedPin> {
    if let Some(sim_pins) = sym.properties.get("Sim.Pins") {
        let mut out = Vec::new();
        for tok in sim_pins.split_whitespace() {
            let num = tok.split('=').next().unwrap_or(tok);
            if let Some(pin) = sym.pins.iter().find(|p| p.number == num) {
                out.push(pin);
            }
        }
        if !out.is_empty() {
            return out;
        }
    }
    sym.pins.iter().collect()
}
