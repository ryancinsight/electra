//! Objects of one `.kicad_sch` file that carry connections.
use super::{
    bus::Aliases,
    sexpr::{invalid, next, split},
};
use std::collections::{BTreeMap, HashMap};
use std::io::Result;

/// Position in units of 100 nm, the resolution of the schematic editor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub(super) struct Point {
    pub x: i64,
    pub y: i64,
}

impl Point {
    pub fn millimetres(self) -> (f64, f64) {
        (self.x as f64 / 1e4, self.y as f64 / 1e4)
    }
}

/// Which nets a power symbol joins.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Power {
    Global,
    Local,
}

/// Electrical type of a symbol pin, as the library states it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PinType {
    /// Takes a signal.
    Input,
    /// Drives a signal.
    Output,
    /// Does both.
    Bidirectional,
    /// Drives a signal or lets go of it.
    TriState,
    /// Part without a direction, such as a resistor.
    Passive,
    /// Not joined inside the part.
    Free,
    /// The library states no type.
    Unspecified,
    /// Takes a supply or ground.
    PowerInput,
    /// Delivers a supply.
    PowerOutput,
    /// Only pulls low.
    OpenCollector,
    /// Only pulls high.
    OpenEmitter,
    /// Must stay open.
    NoConnect,
}

impl PinType {
    fn read(name: &str) -> Result<Self> {
        Ok(match name {
            "input" => Self::Input,
            "output" => Self::Output,
            "bidirectional" => Self::Bidirectional,
            "tri_state" => Self::TriState,
            "passive" => Self::Passive,
            "free" => Self::Free,
            "unspecified" => Self::Unspecified,
            "power_in" => Self::PowerInput,
            "power_out" => Self::PowerOutput,
            "open_collector" => Self::OpenCollector,
            "open_emitter" => Self::OpenEmitter,
            // The second name is that of older files.
            "no_connect" | "unconnected" => Self::NoConnect,
            other => return Err(invalid(&format!("unknown pin type '{other}'"))),
        })
    }
}

/// What a pin is used for.
#[derive(Clone, Debug)]
pub(super) struct Function {
    pub name: String,
    pub kind: PinType,
}

#[derive(Clone, Debug)]
pub(super) struct LibPin {
    /// Unit and body style, where zero stands for all.
    unit: u32,
    style: u32,
    pub number: String,
    base: Function,
    /// Other functions, of which a placed symbol can choose one.
    alternates: Vec<Function>,
    pub hidden: bool,
    at: Point,
}

impl LibPin {
    /// The function that a placed symbol has chosen by its name.
    fn function(&self, chosen: Option<&str>) -> Result<&Function> {
        match chosen {
            None | Some("") => Ok(&self.base),
            Some(name) if name == self.base.name => Ok(&self.base),
            Some(name) => {
                let mut others = self.alternates.iter();
                others.find(|other| other.name == name).ok_or_else(|| {
                    invalid(&format!("pin {} has no function '{name}'", self.number))
                })
            }
        }
    }
}

#[derive(Clone, Debug, Default)]
pub(super) struct LibSymbol {
    pub power: Option<Power>,
    pins: Vec<LibPin>,
    /// Groups of pin numbers that the part joins inside.
    pub jumpers: Vec<Vec<String>>,
    /// Pins with one number are joined inside.
    pub same_number_joins: bool,
}

/// Where a symbol stands in the hierarchy.
#[derive(Clone, Debug)]
pub(super) struct Instance {
    pub path: String,
    pub reference: String,
    pub unit: Option<u32>,
}

#[derive(Clone, Debug, Default)]
pub(super) struct Symbol {
    pub lib_id: String,
    /// Name of the drawing in the file, if it differs from the library.
    lib_name: Option<String>,
    pub uuid: String,
    pub properties: BTreeMap<String, String>,
    pub at: Point,
    pub rotation: f64,
    mirror: Option<char>,
    pub unit: u32,
    style: u32,
    /// Numbers of the pins with another function than the first, and its name.
    functions: Vec<(String, String)>,
    pub flags: Flags,
    pub instances: Vec<Instance>,
}

/// What a symbol or a sheet takes no part in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Flags {
    pub no_simulation: bool,
    pub no_order: bool,
    pub no_board: bool,
    pub not_fitted: bool,
}

impl Flags {
    /// Take one of the flags from a list.
    fn read(&mut self, tag: &str, inner: &str) -> Result<()> {
        match tag {
            "exclude_from_sim" => self.no_simulation = flag(inner)?,
            "in_bom" => self.no_order = !flag(inner)?,
            "on_board" => self.no_board = !flag(inner)?,
            "dnp" => self.not_fitted = flag(inner)?,
            _ => {}
        }
        Ok(())
    }
    /// The flags of an object in a sheet with flags of its own.
    pub fn within(self, sheet: Self) -> Self {
        Self {
            no_simulation: self.no_simulation || sheet.no_simulation,
            no_order: self.no_order || sheet.no_order,
            no_board: self.no_board || sheet.no_board,
            not_fitted: self.not_fitted || sheet.not_fitted,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Scope {
    Local,
    Global,
    Hierarchical,
}

#[derive(Clone, Debug)]
pub(super) struct Label {
    pub name: String,
    pub scope: Scope,
    pub at: Point,
}

#[derive(Clone, Debug)]
pub(super) struct SheetPin {
    pub name: String,
    pub direction: String,
    pub at: Point,
}

#[derive(Clone, Debug, Default)]
pub(super) struct Child {
    pub name: String,
    pub file: String,
    pub uuid: String,
    pub flags: Flags,
    pub pins: Vec<SheetPin>,
}

#[derive(Debug, Default)]
pub(super) struct Sheet {
    pub uuid: String,
    pub library: HashMap<String, LibSymbol>,
    pub symbols: Vec<Symbol>,
    pub wires: Vec<[Point; 2]>,
    pub buses: Vec<[Point; 2]>,
    /// Both ends of each entry of a wire into a bus.
    pub entries: Vec<[Point; 2]>,
    pub junctions: Vec<Point>,
    pub labels: Vec<Label>,
    pub children: Vec<Child>,
    pub aliases: Aliases,
    pub texts: Vec<String>,
}

pub(super) fn unquote(token: &str) -> String {
    let inner = token.strip_prefix('"').and_then(|s| s.strip_suffix('"'));
    let Some(inner) = inner else {
        return token.into();
    };
    let mut out = String::with_capacity(inner.len());
    let mut chars = inner.chars();
    while let Some(c) = chars.next() {
        out.push(match c {
            '\\' => match chars.next() {
                Some('n') => '\n',
                Some('t') => '\t',
                Some('r') => '\r',
                Some(other) => other,
                None => break,
            },
            c => c,
        });
    }
    out
}

/// Net name without the escaped form that a file can hold for some characters.
pub(super) fn plain(name: &str) -> String {
    let mut out = name.to_owned();
    for (from, to) in [
        ("{slash}", "/"),
        ("{space}", " "),
        ("{backslash}", "\\"),
        ("{quote}", "'"),
        ("{dblquote}", "\""),
        ("{lt}", "<"),
        ("{gt}", ">"),
        ("{colon}", ":"),
        ("{bar}", "|"),
        ("{tab}", "\t"),
        ("{return}", "\n"),
    ] {
        if out.contains(from) {
            out = out.replace(from, to);
        }
    }
    out
}

/// A name that decides which nets are one.
fn net_name(token: &str) -> Result<String> {
    // One name can stand in both forms.
    let name = plain(&unquote(token));
    if name.contains("${") {
        return Err(invalid(&format!(
            "the net name '{name}' holds a text variable, which is not supported"
        )));
    }
    Ok(name)
}

fn text(body: &mut &str, what: &str) -> Result<String> {
    let token = next(body)?.filter(|token| !token.starts_with('('));
    token
        .map(unquote)
        .ok_or_else(|| invalid(&format!("expected {what}")))
}

fn real(body: &mut &str) -> Result<f64> {
    let token = next(body)?.ok_or_else(|| invalid("expected a number"))?;
    let value: f64 = token
        .parse()
        .map_err(|_| invalid(&format!("invalid number '{token}'")))?;
    // Far beyond any sheet, and small enough for exact positions.
    if value.is_finite() && value.abs() < 1e6 {
        Ok(value)
    } else {
        Err(invalid(&format!("number '{token}' is out of range")))
    }
}

fn point(body: &mut &str) -> Result<Point> {
    let [x, y] = [real(body)?, real(body)?].map(|v| (v * 1e4).round() as i64);
    Ok(Point { x, y })
}

fn at(mut body: &str) -> Result<(Point, f64)> {
    let point = point(&mut body)?;
    let angle = if body.trim().is_empty() {
        0.
    } else {
        real(&mut body)?
    };
    Ok((point, angle))
}

/// Value of a flag that older files write without `yes`.
fn flag(mut body: &str) -> Result<bool> {
    match next(&mut body)? {
        None | Some("yes") => Ok(true),
        Some("no") => Ok(false),
        Some(other) => Err(invalid(&format!("expected yes or no, got '{other}'"))),
    }
}

/// Visit the lists inside a body.
fn lists<'a>(
    mut body: &'a str,
    mut visit: impl FnMut(&'a str, &'a str) -> Result<()>,
) -> Result<()> {
    while let Some(node) = next(&mut body)? {
        if node.starts_with('(') {
            let (tag, inner) = split(node)?;
            visit(tag, inner)?;
        }
    }
    Ok(())
}

fn segments(body: &str, out: &mut Vec<[Point; 2]>) -> Result<()> {
    let mut points = Vec::new();
    lists(body, |tag, inner| {
        if tag == "pts" {
            lists(inner, |tag, mut inner| {
                if tag == "xy" {
                    points.push(point(&mut inner)?);
                }
                Ok(())
            })?;
        }
        Ok(())
    })?;
    if points.len() < 2 {
        return Err(invalid("a wire needs two points"));
    }
    out.extend(points.windows(2).map(|pair| [pair[0], pair[1]]));
    Ok(())
}

fn lib_pin(mut body: &str, [unit, style]: [u32; 2]) -> Result<LibPin> {
    let kind = PinType::read(&text(&mut body, "a pin type")?)?;
    let mut pin = LibPin {
        unit,
        style,
        number: String::new(),
        base: Function {
            name: String::new(),
            kind,
        },
        alternates: Vec::new(),
        hidden: false,
        at: Point::default(),
    };
    let mut rest = body;
    while let Some(node) = next(&mut rest)? {
        pin.hidden |= node == "hide";
    }
    lists(body, |tag, mut inner| {
        match tag {
            "at" => pin.at = at(inner)?.0,
            "number" => pin.number = text(&mut inner, "a pin number")?,
            "name" => pin.base.name = text(&mut inner, "a pin name")?,
            "alternate" => pin.alternates.push(Function {
                name: text(&mut inner, "the name of a pin function")?,
                kind: PinType::read(&text(&mut inner, "a pin type")?)?,
            }),
            "hide" => pin.hidden = flag(inner)?,
            _ => {}
        }
        Ok(())
    })?;
    Ok(pin)
}

fn lib_symbol(name: &str, body: &str) -> Result<LibSymbol> {
    let mut symbol = LibSymbol::default();
    lists(body, |tag, mut inner| {
        match tag {
            "power" => {
                symbol.power = Some(match next(&mut inner)? {
                    None | Some("global") => Power::Global,
                    Some("local") => Power::Local,
                    Some(_) => return Err(invalid("unknown kind of power symbol")),
                });
            }
            "extends" => {
                return Err(invalid(&format!(
                    "symbol '{name}' extends another one, which a schematic does not hold"
                )));
            }
            "duplicate_pin_numbers_are_jumpers" => symbol.same_number_joins = flag(inner)?,
            "jumper_pin_groups" => {
                while let Some(node) = next(&mut inner)? {
                    let group = node.strip_prefix('(').and_then(|s| s.strip_suffix(')'));
                    let mut group = group.ok_or_else(|| invalid("expected a group of pins"))?;
                    let mut pins = Vec::new();
                    while let Some(pin) = next(&mut group)? {
                        pins.push(unquote(pin));
                    }
                    symbol.jumpers.push(pins);
                }
            }
            "symbol" => {
                // The name ends with the unit and the body style.
                let part = text(&mut inner, "a symbol name")?;
                let mut numbers = part.rsplitn(3, '_').map(str::parse::<u32>);
                let (Some(Ok(style)), Some(Ok(unit))) = (numbers.next(), numbers.next()) else {
                    return Err(invalid(&format!("symbol part '{part}' has no unit")));
                };
                lists(inner, |tag, inner| {
                    if tag == "pin" {
                        symbol.pins.push(lib_pin(inner, [unit, style])?);
                    }
                    Ok(())
                })?;
            }
            "pin" => symbol.pins.push(lib_pin(inner, [0, 0])?),
            _ => {}
        }
        Ok(())
    })?;
    Ok(symbol)
}

fn property(mut body: &str) -> Result<(String, String)> {
    let mut key = next(&mut body)?;
    if key == Some("private") {
        key = next(&mut body)?;
    }
    let key = key.map(unquote).unwrap_or_default();
    Ok((key, text(&mut body, "the value of a property")?))
}

fn instances(body: &str, out: &mut Vec<Instance>) -> Result<()> {
    lists(body, |tag, inner| {
        if tag != "project" {
            return Ok(());
        }
        lists(inner, |tag, mut inner| {
            if tag != "path" {
                return Ok(());
            }
            let mut instance = Instance {
                path: text(&mut inner, "a sheet path")?,
                reference: String::new(),
                unit: None,
            };
            lists(inner, |tag, mut inner| {
                match tag {
                    "reference" => instance.reference = text(&mut inner, "a reference")?,
                    "unit" => instance.unit = Some(real(&mut inner)? as u32),
                    _ => {}
                }
                Ok(())
            })?;
            out.push(instance);
            Ok(())
        })
    })
}

fn placed(body: &str) -> Result<Symbol> {
    let mut symbol = Symbol {
        unit: 1,
        style: 1,
        ..Symbol::default()
    };
    lists(body, |tag, mut inner| {
        match tag {
            "lib_id" => symbol.lib_id = text(&mut inner, "a library name")?,
            "lib_name" => symbol.lib_name = Some(text(&mut inner, "a symbol name")?),
            "uuid" => symbol.uuid = text(&mut inner, "a UUID")?,
            "at" => (symbol.at, symbol.rotation) = at(inner)?,
            "mirror" => {
                symbol.mirror = Some(match next(&mut inner)? {
                    Some("x") => 'x',
                    Some("y") => 'y',
                    _ => return Err(invalid("a symbol is mirrored at x or y")),
                });
            }
            "unit" => symbol.unit = real(&mut inner)? as u32,
            "convert" | "body_style" => symbol.style = real(&mut inner)? as u32,
            "property" => {
                let (key, value) = property(inner)?;
                symbol.properties.insert(key, value);
            }
            "instances" => instances(inner, &mut symbol.instances)?,
            "pin" => {
                let number = text(&mut inner, "a pin number")?;
                lists(inner, |tag, mut inner| {
                    if tag == "alternate" {
                        let name = text(&mut inner, "the name of a pin function")?;
                        symbol.functions.push((number.clone(), name));
                    }
                    Ok(())
                })?;
            }
            _ => symbol.flags.read(tag, inner)?,
        }
        Ok(())
    })?;
    Ok(symbol)
}

fn child(body: &str) -> Result<Child> {
    let mut child = Child::default();
    lists(body, |tag, mut inner| {
        match tag {
            "uuid" => child.uuid = text(&mut inner, "a UUID")?,
            "property" => match property(inner)? {
                (key, value) if key == "Sheetname" || key == "Sheet name" => child.name = value,
                (key, value) if key == "Sheetfile" || key == "Sheet file" => child.file = value,
                _ => {}
            },
            "pin" => {
                let name = net_name(next(&mut inner)?.unwrap_or_default())?;
                let direction = text(&mut inner, "a pin direction")?;
                let mut place = None;
                lists(inner, |tag, inner| {
                    if tag == "at" {
                        place = Some(at(inner)?.0);
                    }
                    Ok(())
                })?;
                child.pins.push(SheetPin {
                    name,
                    direction,
                    at: place.ok_or_else(|| invalid("a sheet pin has no position"))?,
                });
            }
            _ => child.flags.read(tag, inner)?,
        }
        Ok(())
    })?;
    // Windows separates folders otherwise.
    child.file = child.file.replace('\\', "/");
    if child.file.is_empty() {
        return Err(invalid("a sheet names no file"));
    }
    if child.name.is_empty() {
        child.name.clone_from(&child.file);
    }
    Ok(child)
}

impl Sheet {
    /// Read the body of a `kicad_sch` document.
    pub fn read(body: &str) -> Result<Self> {
        let mut sheet = Self::default();
        lists(body, |tag, mut inner| {
            match tag {
                "uuid" => sheet.uuid = text(&mut inner, "a UUID")?,
                "lib_symbols" => lists(inner, |tag, mut inner| {
                    if tag == "symbol" {
                        let name = text(&mut inner, "a symbol name")?;
                        let symbol = lib_symbol(&name, inner)?;
                        sheet.library.insert(name, symbol);
                    }
                    Ok(())
                })?,
                "wire" => segments(inner, &mut sheet.wires)?,
                "bus" => segments(inner, &mut sheet.buses)?,
                "bus_entry" => {
                    let (mut start, mut size) = (Point::default(), Point::default());
                    lists(inner, |tag, mut inner| {
                        match tag {
                            "at" => start = point(&mut inner)?,
                            "size" => size = point(&mut inner)?,
                            _ => {}
                        }
                        Ok(())
                    })?;
                    let end = Point {
                        x: start.x + size.x,
                        y: start.y + size.y,
                    };
                    sheet.entries.push([start, end]);
                }
                "junction" => lists(inner, |tag, inner| {
                    if tag == "at" {
                        sheet.junctions.push(at(inner)?.0);
                    }
                    Ok(())
                })?,
                "label" | "global_label" | "hierarchical_label" => {
                    let name = net_name(next(&mut inner)?.unwrap_or_default())?;
                    let mut place = None;
                    lists(inner, |tag, inner| {
                        if tag == "at" {
                            place = Some(at(inner)?.0);
                        }
                        Ok(())
                    })?;
                    sheet.labels.push(Label {
                        name,
                        scope: match tag {
                            "label" => Scope::Local,
                            "global_label" => Scope::Global,
                            _ => Scope::Hierarchical,
                        },
                        at: place.ok_or_else(|| invalid("a label has no position"))?,
                    });
                }
                "symbol" => sheet.symbols.push(placed(inner)?),
                "sheet" => sheet.children.push(child(inner)?),
                "bus_alias" => {
                    let name = text(&mut inner, "the name of a bus alias")?;
                    let mut members = Vec::new();
                    lists(inner, |tag, mut inner| {
                        while tag == "members"
                            && let Some(member) = next(&mut inner)?
                        {
                            members.push(unquote(member));
                        }
                        Ok(())
                    })?;
                    sheet.aliases.insert(name, members);
                }
                "text" | "text_box" => {
                    let excluded = &mut false;
                    let content = text(&mut inner, "a text")?;
                    lists(inner, |tag, inner| {
                        if tag == "exclude_from_sim" {
                            *excluded = flag(inner)?;
                        }
                        Ok(())
                    })?;
                    if !*excluded {
                        sheet.texts.push(content);
                    }
                }
                _ => {}
            }
            Ok(())
        })?;
        Ok(sheet)
    }

    /// Drawing of a placed symbol.
    pub fn drawing(&self, symbol: &Symbol) -> Result<&LibSymbol> {
        let name = symbol.lib_name.as_ref().unwrap_or(&symbol.lib_id);
        self.library
            .get(name)
            .ok_or_else(|| invalid(&format!("the file holds no drawing of symbol '{name}'")))
    }
}

impl Symbol {
    /// Pins of one unit with their functions and their positions on the sheet.
    pub fn pins<'l>(
        &self,
        drawing: &'l LibSymbol,
        unit: u32,
    ) -> Result<impl Iterator<Item = Result<(&'l LibPin, &'l Function, Point)>>> {
        let (style, origin, mirror) = (self.style, self.at, self.mirror);
        let quarter = self.rotation.rem_euclid(360.) / 90.;
        if quarter.fract() != 0. {
            return Err(invalid(
                "a symbol is not turned by a multiple of 90 degrees",
            ));
        }
        let place = move |pin: &'l LibPin| {
            // The library counts upwards, the sheet downwards.
            let (x, y) = (pin.at.x, -pin.at.y);
            let (mut x, mut y) = match quarter as u32 {
                0 => (x, y),
                1 => (y, -x),
                2 => (-x, -y),
                _ => (-y, x),
            };
            match mirror {
                Some('x') => y = -y,
                Some(_) => x = -x,
                None => {}
            }
            let at = Point {
                x: origin.x + x,
                y: origin.y + y,
            };
            let mut functions = self.functions.iter();
            let chosen = functions.find(|(number, _)| *number == pin.number);
            let function = pin.function(chosen.map(|(_, name)| name.as_str()))?;
            Ok((pin, function, at))
        };
        let own = move |pin: &&LibPin| {
            (pin.unit == 0 || pin.unit == unit) && (pin.style == 0 || pin.style == style)
        };
        Ok(drawing.pins.iter().filter(own).map(place))
    }
}

/// Pin numbers of a pin that stands for several, written as `[1,3-5]`.
pub(super) fn stacked(number: &str) -> Vec<String> {
    let whole = || vec![number.to_owned()];
    let Some(inner) = number.strip_prefix('[').and_then(|n| n.strip_suffix(']')) else {
        return whole();
    };
    let mut found = Vec::new();
    for part in inner.split(',').map(str::trim) {
        let Some((first, last)) = part.split_once('-') else {
            found.push(part.to_owned());
            continue;
        };
        // Both ends share their letters, as in `A1-A4`.
        let letters = first.trim_end_matches(|c: char| c.is_ascii_digit());
        let ends = (
            first[letters.len()..].parse::<u32>(),
            last.strip_prefix(letters).map(str::parse::<u32>),
        );
        let (Ok(first), Some(Ok(last))) = ends else {
            return whole();
        };
        if last < first || last - first > 10_000 {
            return whole();
        }
        found.extend((first..=last).map(|n| format!("{letters}{n}")));
    }
    if found.iter().any(String::is_empty) {
        return whole();
    }
    found
}
