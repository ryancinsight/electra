//! SPICE netlist of an extracted schematic from the simulation fields of KiCad.
//!
//! A part without a model that this writer knows is an error with its reference, because a
//! netlist without it would describe another circuit.
use super::{
    extract::{ExtractedPin, ExtractedSchematic, ExtractedSymbol},
    sexpr::invalid,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Result;

/// Directives by which KiCad knows a text that belongs to the netlist.
const DIRECTIVES: [&str; 38] = [
    "ac", "control", "csparam", "disto", "dc", "else", "elseif", "end", "endc", "endif", "ends",
    "four", "func", "global", "ic", "if", "include", "lib", "meas", "model", "nodeset", "noise",
    "op", "options", "param", "plot", "print", "probe", "pz", "save", "sens", "sp", "subckt",
    "temp", "tf", "title", "tran", "width",
];

/// Whether a line of a text is a directive, or couples two inductors.
fn directive(line: &str) -> bool {
    let mut words = line.split_whitespace();
    let first = words.next().unwrap_or("").to_ascii_lowercase();
    if let Some(name) = first.strip_prefix('.') {
        return DIRECTIVES.contains(&name) || name == "option";
    }
    let mut inductor = || {
        words
            .next()
            .is_some_and(|word| word.starts_with(['L', 'l']))
    };
    first.starts_with('k') && inductor() && inductor() && words.next().is_some()
}

/// A part with the pins of all of its units.
struct Part<'s> {
    reference: &'s str,
    fields: &'s BTreeMap<String, String>,
    /// Pin assignments of its units, which can differ.
    maps: Vec<&'s str>,
    /// The part repeats its model for each unit.
    divided: bool,
    pins: Vec<&'s ExtractedPin>,
}

/// Netlist under construction.
struct Deck<'s> {
    nodes: HashMap<&'s str, String>,
    used_nodes: HashSet<String>,
    includes: Vec<String>,
    models: String,
    parts: String,
    names: HashSet<String>,
    unconnected: usize,
}

impl ExtractedSchematic {
    /// Emit a SPICE netlist that `electra_circuit::parse_nonlinear` reads.
    ///
    /// Refuses a part that needs the file of a subcircuit, see
    /// [`to_spice_netlist_with`](Self::to_spice_netlist_with).
    pub fn to_spice_netlist(&self) -> Result<String> {
        self.to_spice_netlist_with(&mut |file| {
            Err(invalid(&format!("the library '{file}' is not at hand")))
        })
    }

    /// Emit a SPICE netlist. `library` gives the text of the file that a `Sim.Library` field
    /// names, for the order of the ports of a subcircuit. The netlist includes the file.
    pub fn to_spice_netlist_with(
        &self,
        library: &mut impl FnMut(&str) -> Result<String>,
    ) -> Result<String> {
        let mut parts: Vec<Part<'_>> = Vec::new();
        let mut known: HashMap<&str, usize> = HashMap::new();
        let mut units = HashSet::new();
        for symbol in self.symbols.iter().filter(|symbol| simulated(symbol)) {
            let place = *known.entry(&symbol.reference).or_insert_with(|| {
                parts.push(Part {
                    reference: &symbol.reference,
                    fields: &symbol.properties,
                    maps: Vec::new(),
                    divided: false,
                    pins: Vec::new(),
                });
                parts.len() - 1
            });
            let part = &mut parts[place];
            if !units.insert((&symbol.reference, symbol.unit)) {
                return Err(invalid(&format!(
                    "{}: two parts have this reference",
                    symbol.reference
                )));
            }
            if part.fields.get("Value") != symbol.properties.get("Value") {
                return Err(invalid(&format!(
                    "{}: its units differ in value",
                    symbol.reference
                )));
            }
            for (name, own) in &symbol.properties {
                if name == "Sim.Pins" {
                    if !part.maps.contains(&own.as_str()) {
                        part.maps.push(own);
                    }
                } else if name.starts_with("Sim.") || name.starts_with("Spice_") {
                    let known = part.fields.get(name);
                    // Only one unit needs to state how the part is divided.
                    if known != Some(own) && name != "Sim.Decomposition" {
                        return Err(invalid(&format!(
                            "{}: its units differ in the field {name}",
                            symbol.reference
                        )));
                    }
                    part.divided |= name == "Sim.Decomposition";
                }
            }
            for pin in &symbol.pins {
                match part.pins.iter().find(|known| known.number == pin.number) {
                    Some(known) if known.net != pin.net => {
                        return Err(invalid(&format!(
                            "{}: pin {} is on the nets '{}' and '{}'",
                            symbol.reference, pin.number, known.net, pin.net
                        )));
                    }
                    Some(_) => {}
                    None => part.pins.push(pin),
                }
            }
        }
        let (nodes, used_nodes) = self.nodes();
        let mut deck = Deck {
            nodes,
            used_nodes,
            includes: Vec::new(),
            models: String::new(),
            parts: String::new(),
            names: HashSet::new(),
            unconnected: 0,
        };
        for part in &parts {
            deck.part(part, library)
                .map_err(|e| invalid(&format!("{}: {e}", part.reference)))?;
        }
        let mut out = String::from("* Extracted by electra-schematic\n");
        for file in &deck.includes {
            let _ = writeln!(out, ".include \"{file}\"");
        }
        out.push_str(&deck.models);
        out.push_str(&deck.parts);
        for text in &self.texts {
            if text.lines().any(directive) {
                let own = |line: &&str| {
                    let word = line.split_whitespace().next().unwrap_or("");
                    // The deck has its own title and end.
                    ![".end", ".title"]
                        .iter()
                        .any(|name| word.eq_ignore_ascii_case(name))
                };
                for line in text.lines().filter(own) {
                    out.push_str(line.trim_end());
                    out.push('\n');
                }
            }
        }
        out.push_str(".end\n");
        Ok(out)
    }

    /// SPICE node of every net, plus the lowercase set of all assigned node names.
    /// Nets whose names differ only in what SPICE ignores stay apart.
    fn nodes(&self) -> (HashMap<&str, String>, HashSet<String>) {
        let mut used = HashSet::from(["0".to_owned()]);
        let mut nodes = HashMap::new();
        let pins = self.symbols.iter().flat_map(|symbol| &symbol.pins);
        for net in pins.map(|pin| pin.net.as_str()) {
            if nodes.contains_key(net) {
                continue;
            }
            // As in KiCad, a ground of one sheet is the ground of the simulation.
            let last = net.rsplit('/').next().unwrap_or(net);
            if last == "0" || last.eq_ignore_ascii_case("gnd") {
                nodes.insert(net, "0".to_owned());
                continue;
            }
            let mut node = plain(net);
            while !used.insert(node.to_ascii_lowercase()) {
                node.push('_');
            }
            nodes.insert(net, node);
        }
        (nodes, used)
    }
}

fn simulated(symbol: &ExtractedSymbol) -> bool {
    let is = |name: &str, off: &str| {
        let value = symbol.properties.get(name);
        value.is_some_and(|value| value.eq_ignore_ascii_case(off))
    };
    !(symbol.power
        || symbol.reference.starts_with('#')
        || symbol.excluded_from_sim
        || is("Sim.Enable", "0")
        || is("Spice_Netlist_Enabled", "N"))
}

/// Replace what ends or changes a word of a SPICE card.
fn plain(name: &str) -> String {
    let special = |c: char| c.is_whitespace() || "%(),[]<>~={}\"';$*!".contains(c);
    name.replace(special, "_")
}

/// Fields `name=value name="long value"`.
fn assignments(text: &str) -> Result<Vec<(String, String)>> {
    let mut found = Vec::new();
    let mut rest = text.trim();
    while !rest.is_empty() {
        let (name, tail) = rest
            .split_once('=')
            .ok_or_else(|| invalid(&format!("expected name=value, got '{rest}'")))?;
        let tail = tail.trim_start();
        let (value, tail) = if let Some(quoted) = tail.strip_prefix('"') {
            quoted
                .split_once('"')
                .ok_or_else(|| invalid("a quoted value has no end"))?
        } else {
            tail.split_once(char::is_whitespace).unwrap_or((tail, ""))
        };
        found.push((name.trim().to_ascii_lowercase(), value.to_owned()));
        rest = tail.trim_start();
    }
    Ok(found)
}

/// Rewrite a value with the prefixes of KiCad, where `1M` is a million and `4k7` is 4.7 k.
/// `None` for a text that is no such value.
fn value(text: &str) -> Option<String> {
    let text = text.trim();
    let unsigned = text.trim_start_matches(['+', '-']);
    let sign = if text.len() - unsigned.len() == 1 && text.starts_with('-') {
        "-"
    } else if text.len() - unsigned.len() <= 1 {
        ""
    } else {
        return None;
    };
    let digits = |s: &str| {
        s.find(|c: char| !c.is_ascii_digit() && c != '.')
            .unwrap_or(s.len())
    };
    let (mut number, mut rest) = unsigned.split_at(digits(unsigned));
    // An exponent, as in 1e-6.
    if let Some(tail) = rest.strip_prefix(['e', 'E']) {
        let count = tail.trim_start_matches(['+', '-']);
        let end = tail.len() - count.len() + digits(count);
        if tail.len() - count.len() <= 1 && !count.is_empty() && digits(count) > 0 {
            number = &unsigned[..number.len() + 1 + end];
            rest = &tail[end..];
        }
    }
    number.parse::<f64>().ok().filter(|n| n.is_finite())?;
    let bare = rest;
    let rest = rest.trim_start();
    let (scale, mut rest) = match rest.chars().next() {
        _ if rest.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("meg")) => ("Meg", &rest[3..]),
        Some('M') => ("Meg", &rest[1..]),
        Some(c @ ('µ' | 'μ' | 'u' | 'U')) => ("u", &rest[c.len_utf8()..]),
        Some('T' | 't') => ("T", &rest[1..]),
        Some('G' | 'g') => ("G", &rest[1..]),
        Some('K' | 'k') => ("k", &rest[1..]),
        Some('m') => ("m", &rest[1..]),
        Some('n' | 'N') => ("n", &rest[1..]),
        Some('p' | 'P') => ("p", &rest[1..]),
        Some('f') => ("f", &rest[1..]),
        // The letter of the unit, as in 4R7.
        Some('R') if rest[1..].starts_with(|c: char| c.is_ascii_digit()) => ("", &rest[1..]),
        _ => ("", rest),
    };
    let decimals = &rest[..digits(rest)];
    let mut number = number.to_owned();
    if !decimals.is_empty() {
        // Digits go on only behind a letter, and not behind a space.
        if number.contains(['.', 'e', 'E'])
            || decimals.contains('.')
            || rest.len() == bare.trim_start().len()
        {
            return None;
        }
        number = format!("{number}.{decimals}");
        rest = &rest[decimals.len()..];
    }
    let units = [
        "", "ohm", "ohms", "Ω", "\u{2126}", "r", "f", "h", "v", "a", "hz", "s",
    ];
    let unit = rest.trim().to_lowercase();
    (units.contains(&rest.trim()) || units.contains(&unit.as_str()))
        .then(|| format!("{sign}{number}{scale}"))
}

fn number(text: &str) -> Result<String> {
    value(text).ok_or_else(|| invalid(&format!("'{text}' is no value")))
}

impl<'s> Part<'s> {
    fn field(&self, name: &str) -> Result<Option<&'s str>> {
        match self.fields.get(name).map(|value| value.trim()) {
            None | Some("") => Ok(None),
            Some(value) if value.contains("${") => Err(invalid(&format!(
                "the field {name} holds a text variable, which is not supported"
            ))),
            Some(value) => Ok(Some(value)),
        }
    }

    fn pin(&self, number: &str) -> Result<&'s ExtractedPin> {
        let pin = self.pins.iter().find(|pin| pin.number == number);
        pin.copied()
            .ok_or_else(|| invalid(&format!("the symbol has no pin '{number}'")))
    }

    /// Pairs of a pin of the model and one of the symbol from `Sim.Pins`.
    fn assigned(&self) -> Result<Option<Vec<(&'s str, &'s ExtractedPin)>>> {
        let words = || self.maps.iter().flat_map(|map| map.split_whitespace());
        if words().next().is_none() {
            return Ok(None);
        }
        let mut seen = HashSet::new();
        let mut found = Vec::new();
        for word in words().filter(|word| seen.insert(*word)) {
            let (own, model) = word
                .split_once('=')
                .ok_or_else(|| invalid(&format!("expected pin=name in Sim.Pins, got '{word}'")))?;
            if model != "~" {
                found.push((model, self.pin(own)?));
            }
        }
        Ok(Some(found))
    }

    /// Nets in the order of the pins of a model.
    fn ordered(&self, names: &[&str]) -> Result<Vec<&'s str>> {
        let Some(assigned) = self.assigned()? else {
            if self.pins.len() != names.len() {
                return Err(invalid(&format!(
                    "the model has {} pins and the symbol {}, so Sim.Pins must assign them",
                    names.len(),
                    self.pins.len()
                )));
            }
            // The pins have the names of the model, or stand for them in the order of their
            // numbers where the model does not tell its pins apart.
            let named = |name: &&str| {
                let mut same = self
                    .pins
                    .iter()
                    .filter(|p| p.name.eq_ignore_ascii_case(name));
                same.next().filter(|_| same.next().is_none())
            };
            let by_name: Vec<_> = names.iter().filter_map(named).collect();
            if by_name.len() == names.len() {
                return Ok(by_name.iter().map(|pin| pin.net.as_str()).collect());
            }
            if names != ["+", "-"] {
                return Err(invalid("Sim.Pins must assign the pins to the model"));
            }
            return ["1", "2"].iter().map(|n| Ok(&*self.pin(n)?.net)).collect();
        };
        // Numbers count the pins of the model.
        let numbered = assigned
            .iter()
            .all(|(m, _)| m.bytes().all(|b| b.is_ascii_digit()));
        let place = |(at, name): (usize, &&str)| {
            let counted = (at + 1).to_string();
            let name: &str = if numbered { &counted } else { name };
            let mut same = assigned
                .iter()
                .filter(|(model, _)| model.eq_ignore_ascii_case(name));
            match (same.next(), same.next()) {
                (Some((_, pin)), None) => Ok(&*pin.net),
                _ => Err(invalid(&format!(
                    "Sim.Pins must assign the model pin {name} once"
                ))),
            }
        };
        if assigned.len() != names.len() {
            return Err(invalid(&format!(
                "the model has the pins {}",
                names.join(", ")
            )));
        }
        names.iter().enumerate().map(place).collect()
    }
}

/// Parameters of a source in the order of its SPICE function.
const SOURCES: [(&str, &[&str]); 3] = [
    ("SIN", &["dc", "ampl", "f", "td", "theta", "phase"]),
    ("PULSE", &["y1", "y2", "td", "tr", "tf", "tw", "per"]),
    ("EXP", &["y1", "y2", "td1", "tau1", "td2", "tau2"]),
];

/// Parameters of a transistor or diode that belong to its card and not to its model.
const OWN: [&str; 11] = [
    "area", "m", "l", "w", "ad", "as", "pd", "ps", "nrd", "nrs", "temp",
];

/// Values of a DC or time-dependent source.
fn source(kind: &str, mut params: Vec<(String, String)>) -> Result<String> {
    let mut take = |name: &str| {
        let at = params.iter().position(|(known, _)| known == name)?;
        Some(params.remove(at).1)
    };
    let mut small = String::new();
    if let Some(size) = take("ac") {
        let phase = take("ph").map_or_else(|| Ok("0".into()), |phase| number(&phase))?;
        small = format!(" AC {} {phase}", number(&size)?);
    }
    let text = if kind == "DC" {
        format!(
            "DC {}{small}",
            number(&take("dc").unwrap_or_else(|| "0".into()))?
        )
    } else if kind == "PWL" {
        let points = take("pwl").ok_or_else(|| invalid("PWL needs its points"))?;
        let points: Result<Vec<_>> = points.split_whitespace().map(number).collect();
        format!("{small} PWL({})", points?.join(" "))
    } else {
        let (_, names) = SOURCES
            .iter()
            .find(|(known, _)| *known == kind)
            .ok_or_else(|| invalid(&format!("the source type '{kind}' is not supported")))?;
        let found: Vec<_> = names.iter().map(|name| take(name)).collect();
        // The function takes its values by place, so those after the last stated one can go.
        let count = found
            .iter()
            .rposition(Option::is_some)
            .map_or(0, |at| at + 1)
            .max(2);
        let values = found[..count].iter();
        let values: Result<Vec<_>> = values
            .map(|value| value.as_deref().map_or_else(|| Ok("0".into()), number))
            .collect();
        format!("{small} {kind}({})", values?.join(" "))
    };
    match params.first() {
        Some((name, _)) => Err(invalid(&format!(
            "the source parameter '{name}' is not supported"
        ))),
        None => Ok(text),
    }
}

impl Deck<'_> {
    /// Add one card. Its name begins with the letter of its kind.
    fn card(&mut self, kind: char, part: &Part<'_>, nets: &[&str], rest: &str) -> Result<()> {
        let mut name = plain(part.reference).replace('/', "_");
        if !name.starts_with([kind, kind.to_ascii_lowercase()]) {
            name.insert(0, kind);
        }
        if !self.names.insert(name.to_ascii_lowercase()) {
            return Err(invalid(&format!("two parts have the SPICE name '{name}'")));
        }
        self.parts.push_str(&name);
        for net in nets {
            self.parts.push(' ');
            match self.nodes.get(net) {
                Some(node) => self.parts.push_str(node),
                None => loop {
                    self.unconnected += 1;
                    let candidate = format!("NC_{}", self.unconnected);
                    if self.used_nodes.insert(candidate.to_ascii_lowercase()) {
                        self.parts.push_str(&candidate);
                        break;
                    }
                },
            }
        }
        let _ = writeln!(self.parts, " {}", rest.trim());
        Ok(())
    }

    fn include(&mut self, file: &str) {
        if !self.includes.iter().any(|known| known == file) {
            self.includes.push(file.into());
        }
    }

    fn part(
        &mut self,
        part: &Part<'_>,
        library: &mut impl FnMut(&str) -> Result<String>,
    ) -> Result<()> {
        if part.field("Spice_Primitive")?.is_some() && part.field("Sim.Device")?.is_none() {
            return self.legacy(part);
        }
        if part.divided {
            return Err(invalid("the field Sim.Decomposition is not supported"));
        }
        let device = match part.field("Sim.Device")? {
            Some(device) => device.to_ascii_uppercase(),
            None if part.field("Sim.Library")?.is_some() => {
                let file = part.field("Sim.Library")?.unwrap_or_default();
                let name = part.field("Sim.Name")?;
                let name = name.ok_or_else(|| invalid("Sim.Library needs Sim.Name"))?;
                defined(&library(file)?, name)
                    .ok_or_else(|| invalid(&format!("the library '{file}' has no '{name}'")))?
            }
            // KiCad infers these from the letters of the reference.
            None => {
                let own = part.reference.rsplit('/').next().unwrap_or("");
                let letters = own.trim_end_matches(|c: char| !c.is_ascii_alphabetic());
                match letters {
                    "R" | "C" | "L" | "V" | "I" if part.pins.len() == 2 => letters.into(),
                    _ => {
                        return Err(invalid(
                            "the part has no simulation model, and is not excluded from simulation",
                        ));
                    }
                }
            }
        };
        let kind = part.field("Sim.Type")?.map(str::to_ascii_uppercase);
        let mut params = assignments(part.field("Sim.Params")?.unwrap_or(""))?;
        if matches!(device.as_str(), "R" | "C" | "L" | "V" | "I")
            && part.field("Sim.Library")?.is_some()
        {
            return Err(invalid(&format!(
                "a library model of the device '{device}' is not supported"
            )));
        }
        match device.as_str() {
            "R" | "C" | "L" => {
                if let Some(kind) = kind.filter(|kind| kind != "=" && *kind != device) {
                    return Err(invalid(&format!("the type '{kind}' is not supported")));
                }
                let name = device.to_ascii_lowercase();
                let stated = params.iter().position(|(known, _)| *known == name);
                let stated = stated.map(|at| params.remove(at).1);
                if let Some((name, _)) = params.first() {
                    return Err(invalid(&format!("the parameter '{name}' is not supported")));
                }
                let size = match stated {
                    Some(size) => number(&size)?,
                    None => number(part.field("Value")?.unwrap_or(""))?,
                };
                let letter = device.chars().next().unwrap_or('R');
                self.card(letter, part, &part.ordered(&["+", "-"])?, &size)
            }
            "V" | "I" => {
                let kind = kind.unwrap_or_else(|| "DC".into());
                if params.is_empty() && kind == "DC" {
                    // A value such as `5`, `DC 5` or `AC 1`.
                    let text = part.field("Value")?.unwrap_or("");
                    let mut words = text.split_whitespace();
                    if value(text).is_some() {
                        // One value whose unit can stand behind a space.
                        params.push(("dc".into(), text.into()));
                        words = "".split_whitespace();
                    }
                    while let Some(word) = words.next() {
                        let part = match word.to_ascii_lowercase().as_str() {
                            "dc" => "dc",
                            "ac" => "ac",
                            _ if params.is_empty() => {
                                params.push(("dc".into(), word.into()));
                                continue;
                            }
                            _ => return Err(invalid(&format!("'{word}' is no value"))),
                        };
                        let value = words.next().unwrap_or("");
                        params.push((part.into(), value.into()));
                    }
                    if params.is_empty() {
                        return Err(invalid("a source needs its value"));
                    }
                }
                let letter = device.chars().next().unwrap_or('V');
                self.card(
                    letter,
                    part,
                    &part.ordered(&["+", "-"])?,
                    &source(&kind, params)?,
                )
            }
            "D" | "NPN" | "PNP" | "NMOS" | "PMOS" | "NJFET" | "PJFET" => {
                let (letter, pins, known): (char, &[&str], &str) = match device.as_str() {
                    "D" => ('D', &["A", "K"], "D"),
                    "NPN" | "PNP" => ('Q', &["C", "B", "E"], "GUMMELPOON"),
                    "NJFET" | "PJFET" => ('J', &["D", "G", "S"], "SHICHMANHODGES"),
                    _ => ('M', &["D", "G", "S", "B"], "MOS1"),
                };
                if let Some(kind) = kind.filter(|kind| kind != known) {
                    return Err(invalid(&format!("the type '{kind}' is not supported")));
                }
                let nets = part.ordered(pins)?;
                let model = match part.field("Sim.Library")? {
                    Some(file) => {
                        self.include(file);
                        let name = part.field("Sim.Name")?;
                        name.ok_or_else(|| invalid("Sim.Library needs Sim.Name"))?
                            .into()
                    }
                    None => {
                        let name = format!("__{}", plain(part.reference).replace('/', "_"));
                        // KiCad names the device NJFET or PJFET; SPICE names the model NJF or PJF.
                        let kind = match device.as_str() {
                            "NJFET" => "NJF",
                            "PJFET" => "PJF",
                            other => other,
                        };
                        let _ = write!(self.models, ".model {name} {kind}(");
                        for (key, text) in params.iter().filter(|(k, _)| !OWN.contains(&&**k)) {
                            let _ = write!(self.models, " {key}={}", number(text)?);
                        }
                        self.models.push_str(" )\n");
                        params.retain(|(key, _)| OWN.contains(&&**key));
                        name
                    }
                };
                self.with_params(letter, part, &nets, model, &params)
            }
            "SUBCKT" => {
                let file = part.field("Sim.Library")?;
                let file = file.ok_or_else(|| invalid("a subcircuit needs Sim.Library"))?;
                let name = part.field("Sim.Name")?;
                let name = name.ok_or_else(|| invalid("a subcircuit needs Sim.Name"))?;
                let ports = ports(&library(file)?, name).ok_or_else(|| {
                    invalid(&format!("the library '{file}' has no subcircuit '{name}'"))
                })?;
                let assigned = part.assigned()?;
                let assigned = assigned.ok_or_else(|| invalid("a subcircuit needs Sim.Pins"))?;
                let mut nets = Vec::new();
                for port in &ports {
                    let mut same = assigned
                        .iter()
                        .filter(|(model, _)| model.eq_ignore_ascii_case(port));
                    let net = same.next().map_or("", |(_, pin)| pin.net.as_str());
                    if same.any(|(_, pin)| pin.net != net) {
                        return Err(invalid(&format!("port '{port}' has pins on two nets")));
                    }
                    nets.push(net);
                }
                if let Some((model, _)) = assigned
                    .iter()
                    .find(|(model, _)| !ports.iter().any(|port| port.eq_ignore_ascii_case(model)))
                {
                    return Err(invalid(&format!(
                        "the subcircuit '{name}' has no port '{model}'"
                    )));
                }
                self.include(file);
                self.with_params('X', part, &nets, name.into(), &params)
            }
            "SPICE" => {
                let find = |name: &str| {
                    let found = params.iter().find(|(known, _)| known == name);
                    found.map(|(_, value)| value.as_str())
                };
                let letter = find("type").and_then(|kind| kind.chars().next());
                let letter = letter.ok_or_else(|| invalid("a raw SPICE part needs its type"))?;
                let model = find("model").unwrap_or("").to_owned();
                if let Some(file) = find("lib").filter(|file| !file.is_empty()) {
                    self.include(file);
                }
                // The pins of a raw model have numbers.
                let mut pins = part.assigned()?.unwrap_or_else(|| {
                    let pins = part.pins.iter();
                    pins.map(|pin| (pin.number.as_str(), *pin)).collect()
                });
                pins.sort_by_key(|(model, _)| model.parse::<u32>().unwrap_or(u32::MAX));
                let nets: Vec<_> = pins.iter().map(|(_, pin)| pin.net.as_str()).collect();
                self.card(letter.to_ascii_uppercase(), part, &nets, &model)
            }
            other => Err(invalid(&format!("the device '{other}' is not supported"))),
        }
    }

    fn with_params(
        &mut self,
        letter: char,
        part: &Part<'_>,
        nets: &[&str],
        mut rest: String,
        params: &[(String, String)],
    ) -> Result<()> {
        for (key, text) in params {
            let _ = write!(rest, " {key}={}", number(text)?);
        }
        self.card(letter, part, nets, &rest)
    }

    /// Part with the simulation fields of KiCad 6, whose texts are SPICE.
    fn legacy(&mut self, part: &Part<'_>) -> Result<()> {
        let letter = part
            .field("Spice_Primitive")?
            .and_then(|p| p.chars().next());
        let letter = letter.unwrap_or('X').to_ascii_uppercase();
        let model = match part.field("Spice_Model")? {
            Some(model) => model.to_owned(),
            None => {
                let text = part.field("Value")?.unwrap_or("");
                value(text).unwrap_or_else(|| text.into())
            }
        };
        if let Some(file) = part.field("Spice_Lib_File")? {
            self.include(file);
        }
        let nets: Vec<&str> = match part.field("Spice_Node_Sequence")? {
            None => {
                let mut pins = part.pins.clone();
                pins.sort_by_key(|pin| natural(&pin.number));
                pins.iter().map(|pin| pin.net.as_str()).collect()
            }
            Some(order) => {
                // The entries are pin numbers.
                let words = order.split(|c: char| c.is_whitespace() || "{:,;}".contains(c));
                let words = words.filter(|word| !word.is_empty());
                let nets: Result<Vec<_>> = words.map(|w| Ok(&*part.pin(w)?.net)).collect();
                nets?
            }
        };
        self.card(letter, part, &nets, &model)
    }
}

/// Key that sorts pin 2 before pin 10.
fn natural(number: &str) -> (String, u64, String) {
    let letters = number
        .find(|c: char| c.is_ascii_digit())
        .unwrap_or(number.len());
    let (letters, rest) = number.split_at(letters);
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    (
        letters.to_ascii_lowercase(),
        rest[..end].parse().unwrap_or(0),
        rest[end..].into(),
    )
}

/// Kind of device that a library defines under a name, as a `Sim.Device` field states it.
fn defined(library: &str, name: &str) -> Option<String> {
    if ports(library, name).is_some() {
        return Some("SUBCKT".into());
    }
    library.lines().find_map(|line| {
        let line = line.replace('(', " ");
        let mut words = line.split_whitespace();
        let model = words.next()?.eq_ignore_ascii_case(".model")
            && words.next()?.eq_ignore_ascii_case(name);
        model.then(|| words.next().map(str::to_ascii_uppercase))?
    })
}

/// Ports of a subcircuit in the text of a library.
fn ports(library: &str, name: &str) -> Option<Vec<String>> {
    let mut found: Option<Vec<String>> = None;
    for line in library.lines() {
        let line = line.split(';').next().unwrap_or("").trim();
        if line.starts_with('*') || line.is_empty() {
            continue;
        }
        let mut words = line.split_whitespace();
        let first = words.next().unwrap_or("");
        let rest: Vec<&str> = match &mut found {
            Some(_) => match line.strip_prefix('+') {
                Some(more) => more.split_whitespace().collect(),
                None => break,
            },
            None if first.eq_ignore_ascii_case(".subckt")
                && words.next().is_some_and(|n| n.eq_ignore_ascii_case(name)) =>
            {
                words.collect()
            }
            None => continue,
        };
        found
            .get_or_insert_default()
            .extend(rest.iter().map(|word| (*word).to_owned()));
    }
    let mut ports = found?;
    // Parameters follow the ports.
    let end = ports
        .iter()
        .position(|word| word.contains('=') || word.eq_ignore_ascii_case("params:"));
    if let Some(end) = end {
        // A space can stand before the equals sign.
        let end = if ports[end].starts_with('=') {
            end.saturating_sub(1)
        } else {
            end
        };
        ports.truncate(end);
    }
    Some(ports)
}

#[cfg(test)]
mod tests {
    use super::{ports, value};

    #[test]
    fn values_have_the_prefixes_of_kicad() {
        for (text, want) in [
            ("1M", "1Meg"),
            ("1Meg", "1Meg"),
            ("4k7", "4.7k"),
            ("4R7", "4.7"),
            ("10 kΩ", "10k"),
            ("100nF", "100n"),
            ("2.2µF", "2.2u"),
            ("1m", "1m"),
            ("-1e-3", "-1e-3"),
            ("1e3k", "1e3k"),
            ("47", "47"),
            ("1UF", "1u"),
            ("10V", "10"),
        ] {
            assert_eq!(value(text).as_deref(), Some(want), "{text}");
        }
        for text in [
            "", "k", "LM358", "4.7k7", "1k 1%", "100n/50V", "--1", "1x", "1 000", "47 0402",
        ] {
            assert_eq!(value(text), None, "{text}");
        }
    }

    #[test]
    fn ports_end_before_the_parameters() {
        let text = "* .subckt amp x\n.SUBCKT amp in+ in-\n+ out PARAMS: gain=1\nR1 in+ in- 1\n";
        assert_eq!(ports(text, "AMP").unwrap(), ["in+", "in-", "out"]);
        assert_eq!(ports(".subckt a b c k = 3\n", "a").unwrap(), ["b", "c"]);
        assert!(ports(text, "other").is_none());
    }
}
