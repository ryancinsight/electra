//! Nets of a schematic with all of its sheets, by the rules of the KiCad editor.
//!
//! Wires connect at their ends. A junction, or a label, also connects a wire that passes through
//! its position. Labels, power symbols and members of a labelled bus with one name are one net
//! inside a sheet, and global ones are so everywhere. A sheet pin joins the hierarchical label of
//! its name inside the sheet.
use super::{
    bus::{Aliases, Bus},
    sexpr::invalid,
    sheet::{Flags, PinType, Point, Power, Scope, Sheet, Symbol, plain, stacked},
};
use std::collections::{HashMap, HashSet};
use std::io::Result;

/// Most sheets of a flat hierarchy.
const MOST_SHEETS: usize = 10_000;

/// One use of a sheet file.
pub(super) struct Use<'s> {
    pub sheet: &'s Sheet,
    /// UUIDs from the root to this sheet, as in the instances of a symbol.
    pub path: String,
    /// Names from the root to this sheet, empty for the root.
    pub name: String,
    pub depth: usize,
    pub flags: Flags,
    /// The use for each sheet symbol, if its file was read.
    pub children: Vec<Option<usize>>,
}

/// A pin of a placed symbol and its net.
pub(super) struct Pin {
    pub number: String,
    pub name: String,
    pub kind: PinType,
    pub at: Point,
    node: usize,
}

/// A placed symbol in one use of its sheet.
pub(super) struct Part<'s> {
    pub symbol: &'s Symbol,
    pub scope: usize,
    pub reference: String,
    pub unit: u32,
    pub power: bool,
    pub pins: Vec<Pin>,
}

#[derive(PartialEq, Eq, Hash)]
enum Key {
    Global(String),
    /// Any name inside one use of a sheet.
    Local(usize, String),
    /// Hierarchical label of one use of a sheet, seen from outside.
    Port(usize, String),
}

/// Straight pieces of wire or bus, found by a point on them.
#[derive(Default)]
struct Lines {
    level: HashMap<i64, Vec<[i64; 2]>>,
    upright: HashMap<i64, Vec<[i64; 2]>>,
    slanted: Vec<[Point; 2]>,
}

impl Lines {
    fn new(pieces: &[[Point; 2]]) -> Self {
        let mut lines = Self::default();
        for &[a, b] in pieces {
            if a.y == b.y {
                lines.level.entry(a.y).or_default().push([a.x, b.x]);
            } else if a.x == b.x {
                lines.upright.entry(a.x).or_default().push([a.y, b.y]);
            } else {
                lines.slanted.push([a, b]);
            }
        }
        lines
    }

    /// One end of every piece through a point.
    fn through(&self, p: Point) -> Vec<Point> {
        let holds = |[a, b]: &[i64; 2], v: i64| (*a.min(b)..=*a.max(b)).contains(&v);
        let level = self.level.get(&p.y).into_iter().flatten();
        let upright = self.upright.get(&p.x).into_iter().flatten();
        let slanted = self.slanted.iter().filter(|[a, b]| {
            let cross = i128::from(b.x - a.x) * i128::from(p.y - a.y)
                - i128::from(b.y - a.y) * i128::from(p.x - a.x);
            cross == 0 && holds(&[a.x, b.x], p.x) && holds(&[a.y, b.y], p.y)
        });
        level
            .filter(|ends| holds(ends, p.x))
            .map(|[x, _]| Point { x: *x, y: p.y })
            .chain(
                upright
                    .filter(|ends| holds(ends, p.y))
                    .map(|[y, _]| Point { x: p.x, y: *y }),
            )
            .chain(slanted.map(|[a, _]| *a))
            .collect()
    }
}

/// Sets of joined nodes.
#[derive(Default)]
struct Joined(Vec<usize>);

impl Joined {
    fn add(&mut self) -> usize {
        self.0.push(self.0.len());
        self.0.len() - 1
    }

    fn root(&mut self, mut node: usize) -> usize {
        while self.0[node] != node {
            self.0[node] = self.0[self.0[node]];
            node = self.0[node];
        }
        node
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        // The older node stays, which keeps the names in the order of the file.
        self.0[a.max(b)] = a.min(b);
    }
}

/// A name that a net can take. The least one wins.
#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Candidate {
    /// Global names come first, and then those of the outer sheets.
    rank: usize,
    hierarchical: bool,
    text: String,
    node: usize,
}

/// Points of one layer of one sheet.
type Points = HashMap<Point, usize>;

pub(super) struct Nets<'a> {
    /// Aliases of every sheet, which hold in all of them.
    aliases: &'a Aliases,
    joined: Joined,
    keys: HashMap<Key, usize>,
    names: Vec<Candidate>,
    assigned: HashMap<usize, String>,
}

/// A label or a sheet pin on a bus with the nodes of its members.
struct Tap {
    node: usize,
    text: String,
    bus: Bus,
    members: Vec<usize>,
    /// Whether the members are names of the sheet.
    named: bool,
}

impl<'a> Nets<'a> {
    fn key(&mut self, key: Key) -> usize {
        let joined = &mut self.joined;
        *self.keys.entry(key).or_insert_with(|| joined.add())
    }

    fn point(&mut self, points: &mut Points, at: Point) -> usize {
        *points.entry(at).or_insert_with(|| self.joined.add())
    }

    /// Node of a name inside a sheet.
    fn named(&mut self, uses: &[Use<'_>], scope: usize, name: &str, kind: Scope) -> usize {
        let local = &uses[scope];
        let text = name.to_owned();
        let (node, rank, text) = match kind {
            Scope::Global => {
                // SPICE has one ground, and calls it zero.
                let ground = text.eq_ignore_ascii_case("gnd") || text == "0";
                let text = if ground { "0".into() } else { text };
                let global = self.key(Key::Global(text.clone()));
                (global, 0, text)
            }
            Scope::Local | Scope::Hierarchical => {
                let node = self.key(Key::Local(scope, name.into()));
                let (rank, text) = if local.name.is_empty() {
                    (1, text)
                } else {
                    (1 + local.depth, format!("{}/{text}", local.name))
                };
                if kind == Scope::Hierarchical {
                    let port = self.key(Key::Port(scope, name.into()));
                    self.joined.join(node, port);
                }
                (node, rank, text)
            }
        };
        self.names.push(Candidate {
            rank,
            hierarchical: kind == Scope::Hierarchical,
            text,
            node,
        });
        node
    }

    /// Connect everything, and list the parts.
    pub fn new<'s>(
        uses: &[Use<'s>],
        aliases: &'a Aliases,
    ) -> Result<(Self, Vec<Part<'s>>, Vec<Points>)> {
        let mut nets = Self {
            aliases,
            joined: Joined::default(),
            keys: HashMap::new(),
            names: Vec::new(),
            assigned: HashMap::new(),
        };
        let mut parts = Vec::new();
        let mut points = Vec::new();
        for scope in 0..uses.len() {
            points.push(nets.sheet(uses, scope, &mut parts)?);
        }
        nets.names.sort();
        let mut used = HashSet::new();
        for candidate in std::mem::take(&mut nets.names) {
            let root = nets.joined.root(candidate.node);
            if nets.assigned.contains_key(&root) {
                continue;
            }
            // Two nets can have one text, as a local and a global label of one name.
            let mut text = candidate.text;
            while !used.insert(text.clone()) {
                text.insert(0, '/');
            }
            nets.assigned.insert(root, text);
        }
        // The nets without a name are numbered in the order of the parts.
        let mut number = 0;
        for pin in parts.iter().flat_map(|part: &Part<'_>| &part.pins) {
            let root = nets.joined.root(pin.node);
            nets.assigned.entry(root).or_insert_with(|| {
                loop {
                    number += 1;
                    let text = format!("N{number}");
                    if used.insert(text.clone()) {
                        return text;
                    }
                }
            });
        }
        Ok((nets, parts, points))
    }

    /// Name of the net of a pin.
    pub fn name(&mut self, pin: &Pin) -> String {
        self.name_of(pin.node)
    }

    fn name_of(&mut self, node: usize) -> String {
        let root = self.joined.root(node);
        self.assigned.get(&root).cloned().unwrap_or_default()
    }

    /// Name of the net at a point, empty if it has none.
    pub fn name_at(&mut self, points: &Points, at: Point) -> String {
        points
            .get(&at)
            .map_or_else(String::new, |node| self.name_of(*node))
    }

    fn sheet<'s>(
        &mut self,
        uses: &[Use<'s>],
        scope: usize,
        parts: &mut Vec<Part<'s>>,
    ) -> Result<Points> {
        let sheet = uses[scope].sheet;
        let (mut wires, mut buses) = (Points::new(), Points::new());
        for (pieces, layer) in [(&sheet.wires, &mut wires), (&sheet.buses, &mut buses)] {
            for &[a, b] in pieces {
                let [a, b] = [a, b].map(|p| self.point(layer, p));
                self.joined.join(a, b);
            }
        }
        let [wire_lines, bus_lines] = [&sheet.wires, &sheet.buses].map(|pieces| Lines::new(pieces));
        for &at in &sheet.junctions {
            for (lines, layer) in [(&wire_lines, &mut wires), (&bus_lines, &mut buses)] {
                let mut before = None;
                for end in lines.through(at) {
                    let node = self.point(layer, end);
                    if let Some(before) = before.replace(node) {
                        self.joined.join(before, node);
                    }
                }
                // Pins and labels meet the junction at its position.
                if let Some(node) = before {
                    let own = self.point(layer, at);
                    self.joined.join(own, node);
                }
            }
        }
        // Each entry that reaches a bus, with the node of its other end.
        let mut entries = Vec::new();
        for &[a, b] in &sheet.entries {
            match [a, b].map(|p| bus_lines.through(p).first().copied()) {
                [Some(bus), None] => {
                    entries.push((self.point(&mut buses, bus), self.point(&mut wires, b)))
                }
                [None, Some(bus)] => {
                    entries.push((self.point(&mut buses, bus), self.point(&mut wires, a)))
                }
                [Some(one), Some(two)] => {
                    let [one, two] = [one, two].map(|p| self.point(&mut buses, p));
                    self.joined.join(one, two);
                }
                [None, None] => {
                    let [a, b] = [a, b].map(|p| self.point(&mut wires, p));
                    self.joined.join(a, b);
                }
            }
        }

        let mut taps: Vec<Tap> = Vec::new();
        // Names on the wires, for the entries.
        let mut tags = Vec::new();
        for label in &sheet.labels {
            let bus = Bus::read(&label.name, self.aliases);
            let (on_wire, on_bus) = (wire_lines.through(label.at), bus_lines.through(label.at));
            let is_bus =
                bus.is_some() && on_wire.is_empty() || !on_bus.is_empty() && on_wire.is_empty();
            let (layer, ends) = if is_bus {
                (&mut buses, on_bus)
            } else {
                (&mut wires, on_wire)
            };
            let node = self.point(layer, label.at);
            for end in ends {
                let end = self.point(layer, end);
                self.joined.join(node, end);
            }
            if is_bus {
                let bus = bus.unwrap_or_else(|| single(&label.name));
                let names = bus.members.iter();
                let members = names.map(|m| self.named(uses, scope, &m.name, label.scope));
                taps.push(Tap {
                    node,
                    text: label.name.clone(),
                    members: members.collect(),
                    bus,
                    named: true,
                });
            } else {
                let name = self.named(uses, scope, &label.name, label.scope);
                self.joined.join(node, name);
                tags.push((node, &label.name));
            }
        }
        for (child, inner) in sheet.children.iter().zip(&uses[scope].children) {
            for pin in &child.pins {
                let Some(bus) = Bus::read(&pin.name, self.aliases) else {
                    let node = self.point(&mut wires, pin.at);
                    if let Some(inner) = inner {
                        let port = self.key(Key::Port(*inner, pin.name.clone()));
                        self.joined.join(node, port);
                    }
                    continue;
                };
                let node = self.point(&mut buses, pin.at);
                let members = bus.members.iter().map(|member| match inner {
                    Some(inner) => self.key(Key::Port(*inner, member.name.clone())),
                    None => self.joined.add(),
                });
                taps.push(Tap {
                    node,
                    text: pin.name.clone(),
                    members: members.collect(),
                    bus,
                    named: false,
                });
            }
        }
        self.buses(uses, scope, &taps, &entries, &tags);

        for symbol in &sheet.symbols {
            let part = self.part(uses, scope, symbol, &mut wires)?;
            parts.push(part);
        }
        Ok(wires)
    }

    /// Join the members of the names on each bus.
    fn buses(
        &mut self,
        uses: &[Use<'_>],
        scope: usize,
        taps: &[Tap],
        entries: &[(usize, usize)],
        tags: &[(usize, &String)],
    ) {
        let mut groups: HashMap<usize, Vec<&Tap>> = HashMap::new();
        let mut order = Vec::new();
        for tap in taps {
            let root = self.joined.root(tap.node);
            let group = groups.entry(root).or_default();
            if group.is_empty() {
                order.push(root);
            }
            group.push(tap);
        }
        for (root, group) in order.iter().map(|root| (*root, &groups[root])) {
            for (at, tap) in group.iter().enumerate() {
                for other in &group[..at] {
                    for (a, b) in other.bus.pairs(&tap.bus) {
                        self.joined.join(other.members[a], tap.members[b]);
                    }
                }
            }
            if group.iter().any(|tap| tap.named) {
                continue;
            }
            // A bus with no label of its own has the names of its first sheet pin. They reach the
            // wires at its entries, and if no other bus has this name, all wires of the sheet.
            let first = group[0];
            let alone = !taps.iter().any(|tap| {
                tap.text == first.text && !group.iter().any(|own| std::ptr::eq(*own, tap))
            });
            let mut nodes: HashMap<&str, usize> = HashMap::new();
            for (member, node) in first.bus.members.iter().zip(&first.members) {
                nodes.insert(&member.name, *node);
                if alone {
                    let name = self.named(uses, scope, &member.name, Scope::Local);
                    self.joined.join(name, *node);
                }
            }
            for &(bus, wire) in entries {
                if self.joined.root(bus) != root {
                    continue;
                }
                let wire = self.joined.root(wire);
                for (tag, name) in tags {
                    if self.joined.root(*tag) == wire
                        && let Some(member) = nodes.get(name.as_str())
                    {
                        self.joined.join(*tag, *member);
                    }
                }
            }
        }
    }

    /// Join the pins whose numbers belong together.
    fn link(&mut self, pins: &[Pin], same: impl Fn(&str) -> bool) {
        let mut found = pins.iter().filter(|pin| same(&pin.number));
        if let Some(first) = found.next() {
            for pin in found {
                self.joined.join(first.node, pin.node);
            }
        }
    }

    fn part<'s>(
        &mut self,
        uses: &[Use<'s>],
        scope: usize,
        symbol: &'s Symbol,
        wires: &mut Points,
    ) -> Result<Part<'s>> {
        let local = &uses[scope];
        let drawing = local.sheet.drawing(symbol)?;
        let property = |name: &str| symbol.properties.get(name).cloned().unwrap_or_default();
        let instance = symbol.instances.iter().find(|i| i.path == local.path);
        let own = property("Reference");
        let reference = match instance {
            Some(instance) if !instance.reference.is_empty() => instance.reference.clone(),
            // Without a statement for this use, its path keeps the references apart.
            _ if local.name.is_empty() || own.starts_with('#') => own,
            _ => format!("{}/{own}", local.name),
        };
        let unit = instance.and_then(|i| i.unit).unwrap_or(symbol.unit);
        let mut pins = Vec::new();
        for pin in symbol.pins(drawing, unit)? {
            let (pin, function, at) = pin.map_err(|e| invalid(&format!("{reference}: {e}")))?;
            let node = if function.kind == PinType::NoConnect {
                self.joined.add()
            } else {
                self.point(wires, at)
            };
            if function.kind == PinType::PowerInput && (drawing.power.is_some() || pin.hidden) {
                // A hidden supply pin of an ordinary part joins the net of its name.
                let name = plain(&if drawing.power.is_some() {
                    property("Value")
                } else {
                    function.name.clone()
                });
                if name.is_empty() || name.contains("${") {
                    return Err(invalid(&format!("{reference}: no net name in '{name}'")));
                }
                let kind = match drawing.power {
                    Some(Power::Local) => Scope::Local,
                    Some(Power::Global) | None => Scope::Global,
                };
                let name = self.named(uses, scope, &name, kind);
                self.joined.join(node, name);
            }
            pins.extend(stacked(&pin.number).into_iter().map(|number| Pin {
                number,
                name: function.name.clone(),
                kind: function.kind,
                at,
                node,
            }));
        }
        for group in &drawing.jumpers {
            self.link(&pins, |number| group.iter().any(|known| known == number));
        }
        if drawing.same_number_joins {
            for pin in &pins {
                self.link(&pins, |number| number == pin.number);
            }
        }
        Ok(Part {
            symbol,
            scope,
            reference,
            unit,
            power: drawing.power.is_some(),
            pins,
        })
    }
}

/// A single net that stands on a bus.
fn single(name: &str) -> Bus {
    Bus {
        vector: false,
        members: vec![super::bus::Member {
            name: name.into(),
            local: name.into(),
        }],
    }
}

/// List every use of the sheets, of which the first is the root. `links` gives the sheet for
/// each sheet symbol, if its file was read.
pub(super) fn uses<'s>(sheets: &'s [Sheet], links: &[Vec<Option<usize>>]) -> Result<Vec<Use<'s>>> {
    let mut uses = vec![Use {
        sheet: &sheets[0],
        path: format!("/{}", sheets[0].uuid),
        name: String::new(),
        depth: 0,
        flags: Flags::default(),
        children: Vec::new(),
    }];
    let mut files = vec![0];
    let mut at = 0;
    while at < uses.len() {
        for (child, link) in uses[at].sheet.children.iter().zip(&links[files[at]]) {
            let Some(file) = *link else {
                uses[at].children.push(None);
                continue;
            };
            let parent = &uses[at];
            let name = if parent.name.is_empty() {
                child.name.clone()
            } else {
                format!("{}/{}", parent.name, child.name)
            };
            let inner = Use {
                sheet: &sheets[file],
                path: format!("{}/{}", parent.path, child.uuid),
                name,
                depth: parent.depth + 1,
                flags: child.flags.within(parent.flags),
                children: Vec::new(),
            };
            let place = uses.len();
            uses[at].children.push(Some(place));
            uses.push(inner);
            files.push(file);
            if uses.len() > MOST_SHEETS {
                return Err(invalid("the hierarchy has too many sheets"));
            }
        }
        at += 1;
    }
    Ok(uses)
}
