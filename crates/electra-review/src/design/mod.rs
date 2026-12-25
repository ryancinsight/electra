//! The design as a review sees it: parts with their ratings, and nets with their roles.
mod number;
pub(crate) mod rail;
mod spec;
pub use spec::{Chip, Construction, Dielectric, Nominal, Passive, Spec};

use aequitas::systems::si::quantities::ElectricPotential;
use electra_schematic::kicad::{ExtractedSchematic, PinType};
use std::collections::{BTreeMap, HashMap, HashSet};

/// Position of a [`Net`] in [`Design::nets`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NetId(pub(crate) usize);
/// Position of a [`Part`] in [`Design::parts`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PartId(pub(crate) usize);

/// What a part is, by the letters of its reference and its pins.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Two-terminal passive part.
    Passive(Passive),
    /// Diode of any type, also a light-emitting one or a suppressor.
    Diode,
    /// Transistor.
    Transistor,
    /// Integrated circuit or module.
    Integrated,
    /// Connector or jumper.
    Connector,
    /// Test point or mounting hole.
    Point,
    /// Switch or push button.
    Switch,
    /// Relay, motor or another coil that moves something.
    Actuator,
    /// Fuse.
    Fuse,
    /// Any other part.
    Other,
}

/// Pin of a part.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pin {
    /// Number.
    pub number: String,
    /// Name without the marks for bars and subscripts, so `V_{IN}` is `VIN`. It is `~` or empty
    /// where the symbol has none.
    pub name: String,
    /// Electrical type that the library states.
    pub kind: PinType,
    /// Net it is on.
    pub net: NetId,
}

/// Placed part with all of its units.
#[derive(Clone, Debug)]
pub struct Part {
    /// Reference, such as `R12`.
    pub reference: String,
    /// What it is.
    pub kind: Kind,
    /// Value text as drawn.
    pub value: String,
    /// Name of the library symbol.
    pub symbol: String,
    /// Footprint without its library, or an empty text.
    pub footprint: String,
    /// Manufacturer part number, if a field states one.
    pub number: Option<String>,
    /// Value and ratings of a passive part.
    pub spec: Spec,
    /// Words of the value text of a passive part that are neither its value nor a rating that
    /// [`Spec`] holds, such as `3A` or `NTC`, in capital letters and in order.
    pub remarks: Vec<String>,
    /// The schematic says that it is not fitted.
    pub absent: bool,
    /// It takes part in the bill of materials.
    pub ordered: bool,
    /// Pins in the order of the units.
    pub pins: Vec<Pin>,
    /// Fields of the symbol.
    pub fields: BTreeMap<String, String>,
}

impl Pin {
    /// Whether a supply other than ground can be on it: it takes one, delivers one, or its name
    /// is mostly that of a supply input.
    pub(crate) fn supplies(&self) -> bool {
        self.feeds()
            || self.kind == PinType::PowerOutput && !rail::ground(&self.name)
            || rail::input_pin(&self.name)
    }

    /// Whether it takes a supply other than ground.
    #[must_use]
    pub fn feeds(&self) -> bool {
        let ground =
            rail::ground(&self.name) || ["EP", "PAD", "EPAD"].contains(&self.name.as_str());
        !ground && (self.kind == PinType::PowerInput || rail::supply_pin(&self.name))
    }
}

impl Part {
    /// Nets of a part with two pins on two nets.
    #[must_use]
    pub fn ends(&self) -> Option<[NetId; 2]> {
        match self.pins.as_slice() {
            [a, b] if a.net != b.net => Some([a.net, b.net]),
            _ => None,
        }
    }
    /// The passive kind and the value, for a part that is fitted.
    #[must_use]
    pub fn passive(&self) -> Option<(Passive, Nominal)> {
        match self.kind {
            Kind::Passive(kind) if !self.absent => Some((kind, self.spec.nominal?)),
            _ => None,
        }
    }
    /// Text of a field, with its name in any case.
    #[must_use]
    pub fn field(&self, name: &str) -> Option<&str> {
        let found = self
            .fields
            .iter()
            .find(|(key, _)| key.eq_ignore_ascii_case(name));
        found
            .map(|(_, text)| text.trim())
            .filter(|text| !text.is_empty())
    }
}

/// Role of a net.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Role {
    /// Reference at zero volts.
    Ground,
    /// Supply, with its voltage if the name states it.
    Supply(Option<ElectricPotential>),
    /// Any other net.
    Signal,
}

/// Net with the pins on it.
#[derive(Clone, Debug)]
pub struct Net {
    /// Name.
    pub name: String,
    /// Role by its name.
    pub role: Role,
    /// Each part on it and the position of the pin in [`Part::pins`].
    pub pins: Vec<(PartId, usize)>,
}

/// Parts and nets of a schematic.
#[derive(Clone, Debug, Default)]
pub struct Design {
    /// Parts in order of their references.
    pub parts: Vec<Part>,
    /// Nets in order of their names.
    pub nets: Vec<Net>,
}

impl Design {
    /// Take the parts and nets of an extracted schematic. Units of one part come together, and
    /// symbols that only name a supply are left out.
    #[must_use]
    pub fn new(schematic: &ExtractedSchematic) -> Self {
        let mut order: Vec<usize> = (0..schematic.symbols.len())
            .filter(|at| {
                let reference = &schematic.symbols[*at].reference;
                !(reference.is_empty() || reference.starts_with('#'))
            })
            .collect();
        let key = |at: usize| natural(&schematic.symbols[at].reference);
        order.sort_by_cached_key(|at| key(*at));

        let mut design = Self::default();
        // A supply symbol names its net. A flag for the rule check only marks one.
        let marked: HashSet<&str> = schematic
            .symbols
            .iter()
            .filter(|symbol| symbol.power)
            .flat_map(|symbol| &symbol.pins)
            .filter(|pin| pin.kind == PinType::PowerInput)
            .map(|pin| pin.net.as_str())
            .collect();
        let mut places: HashMap<&str, NetId> = HashMap::new();
        let mut names: Vec<&str> = order
            .iter()
            .flat_map(|at| &schematic.symbols[*at].pins)
            .map(|pin| pin.net.as_str())
            .collect();
        names.sort_unstable();
        names.dedup();
        for name in names {
            places.insert(name, NetId(design.nets.len()));
            design.nets.push(Net {
                name: name.to_owned(),
                role: if rail::ground(name) {
                    Role::Ground
                } else {
                    let plain = if marked.contains(name) {
                        Role::Supply(None)
                    } else {
                        Role::Signal
                    };
                    rail::supply(name).map_or(plain, Role::Supply)
                },
                pins: Vec::new(),
            });
        }
        for at in order {
            let symbol = &schematic.symbols[at];
            let pins = symbol.pins.iter().map(|pin| Pin {
                number: pin.number.clone(),
                name: plain(&pin.name),
                kind: pin.kind,
                net: places[pin.net.as_str()],
            });
            // A symbol without an own number, as `R?`, is a part of its own.
            let known = design.parts.last_mut().filter(|part| {
                part.reference == symbol.reference && !part.reference.ends_with('?')
            });
            if let Some(part) = known {
                for pin in pins {
                    // Pins that all units share, such as supplies, count once.
                    if !part
                        .pins
                        .iter()
                        .any(|p| p.number == pin.number && p.net == pin.net)
                    {
                        part.pins.push(pin);
                    }
                }
                continue;
            }
            design.parts.push(Part {
                reference: symbol.reference.clone(),
                kind: Kind::Other,
                value: symbol.value.clone(),
                symbol: symbol.lib_id.clone(),
                footprint: String::new(),
                number: None,
                spec: Spec::default(),
                remarks: Vec::new(),
                absent: symbol.dnp,
                ordered: symbol.in_bom,
                pins: pins.collect(),
                fields: symbol.properties.clone(),
            });
        }
        for (at, part) in design.parts.iter_mut().enumerate() {
            part.finish();
            for (index, pin) in part.pins.iter().enumerate() {
                design.nets[pin.net.0].pins.push((PartId(at), index));
            }
        }
        design.confirm();
        design
    }

    /// Correct the roles that names alone get wrong. A net on the switch pin of a converter is no
    /// steady supply, and one whose name only may be that of a supply is one if it feeds a
    /// supply pin.
    fn confirm(&mut self) {
        for at in 0..self.nets.len() {
            let net = &self.nets[at];
            if matches!(net.role, Role::Supply(_)) {
                let switches = self.on(NetId(at)).any(|(_, part, pin)| {
                    part.kind == Kind::Integrated && rail::switch_pin(&pin.name)
                });
                if switches {
                    self.nets[at].role = Role::Signal;
                }
                continue;
            }
            if net.role != Role::Signal {
                continue;
            }
            let Some(volts) = rail::unsure(&net.name) else {
                continue;
            };
            let fed = self
                .on(NetId(at))
                .any(|(_, part, pin)| part.kind == Kind::Integrated && pin.feeds());
            if fed {
                self.nets[at].role = Role::Supply(Some(volts));
            }
        }
    }

    /// The part at a position.
    #[must_use]
    pub fn part(&self, id: PartId) -> &Part {
        &self.parts[id.0]
    }
    /// The net at a position.
    #[must_use]
    pub fn net(&self, id: NetId) -> &Net {
        &self.nets[id.0]
    }
    /// Each part with its position.
    pub fn numbered(&self) -> impl Iterator<Item = (PartId, &Part)> {
        self.parts
            .iter()
            .enumerate()
            .map(|(at, part)| (PartId(at), part))
    }
    /// Parts on a net that are fitted, each with its pin there.
    pub fn on(&self, net: NetId) -> impl Iterator<Item = (PartId, &Part, &Pin)> {
        self.net(net).pins.iter().filter_map(|(id, pin)| {
            let part = self.part(*id);
            (!part.absent).then(|| (*id, part, &part.pins[*pin]))
        })
    }
    /// The net with a name, in any case.
    #[must_use]
    pub fn find(&self, name: &str) -> Option<NetId> {
        let same = |net: &Net| net.name.eq_ignore_ascii_case(name);
        self.nets.iter().position(same).map(NetId)
    }
}

impl Part {
    /// Fill in what follows from the texts and pins.
    fn finish(&mut self) {
        let letters = self.reference.find(|c: char| !c.is_ascii_alphabetic());
        let letters = &self.reference[..letters.unwrap_or(self.reference.len())];
        let two = self.pins.len() == 2;
        let symbol = self.symbol.to_ascii_uppercase();
        let (library, drawn) = symbol.rsplit_once(':').unwrap_or(("", &symbol));
        // `Driver_Motor` holds circuits, and `JST_MOTOR` is a plug.
        let coil = ["RELAY", "MOTOR"]
            .iter()
            .any(|kind| library == *kind || drawn.starts_with(kind));
        let named = |names: &[&str]| {
            let known = |pin: &Pin| names.iter().any(|name| pin.name.eq_ignore_ascii_case(name));
            self.pins.iter().any(known)
        };
        let switches = named(&["G", "GATE"]) && named(&["S", "SOURCE"])
            || named(&["B", "BASE"]) && named(&["E", "EMITTER"]);
        self.kind = match letters.to_ascii_uppercase().as_str() {
            // Older designs use letters such as K for connectors, and M is a motor or a transistor.
            _ if drawn.starts_with("TESTPOINT") => Kind::Point,
            _ if library.starts_with("CONN") || drawn.starts_with("CONN") => Kind::Connector,
            "R" if two => Kind::Passive(Passive::Resistor),
            "C" if two => Kind::Passive(Passive::Capacitor),
            "L" if two => Kind::Passive(Passive::Inductor),
            "D" | "LED" | "LD" | "Z" | "ZD" | "TVS" | "DZ" | "CR" => Kind::Diode,
            "Q" => Kind::Transistor,
            // T is a transformer as well.
            "T" | "M" | "TR" if switches => Kind::Transistor,
            "U" | "IC" | "A" => Kind::Integrated,
            _ if coil => Kind::Actuator,
            "J" | "P" | "CN" | "CON" | "X" | "JP" | "SJ" => Kind::Connector,
            "TP" | "H" | "MH" => Kind::Point,
            "S" | "SW" | "PB" => Kind::Switch,
            "K" | "RL" | "RLY" | "REL" | "MOT" => Kind::Actuator,
            "F" => Kind::Fuse,
            _ => Kind::Other,
        };
        let footprint = self.field("Footprint").unwrap_or_default().to_owned();
        self.footprint = footprint.rsplit(':').next().unwrap_or_default().to_owned();
        self.number = NUMBERS
            .iter()
            .find_map(|name| self.field(name))
            .map(str::to_owned);
        if let Kind::Passive(kind) = self.kind {
            // A value that repeats the reference was never filled in. `R47` is 0.47 Ω elsewhere.
            let value = if self.value == self.reference {
                ""
            } else {
                &self.value
            };
            (self.spec, self.remarks) = Spec::read(kind, value, &self.fields, &footprint);
            if kind == Passive::Capacitor
                && let Some(number) = &self.number
            {
                self.spec.complete(number);
            }
            // The drawing can tell a thermistor whose value does not.
            if SPECIAL.iter().any(|kind| drawn.contains(kind)) {
                self.remarks.push(drawn.to_owned());
                self.remarks.sort_unstable();
            }
        }
        let says = |text: &str| {
            text.split(|c: char| !c.is_ascii_alphanumeric())
                .any(|word| ["DNP", "DNF", "DNI", "DNM", "NA"].contains(&word))
        };
        let no = |text: &str| {
            ["0", "no", "false"]
                .iter()
                .any(|no| text.eq_ignore_ascii_case(no))
        };
        self.absent |= says(&self.value)
            || self.field("Mounted").is_some_and(no)
            || self.field("DNP").is_some_and(|text| !no(text));
        self.ordered &= !self.absent;
    }

    /// Whether its value follows the temperature or the voltage.
    pub(crate) fn varies(&self) -> bool {
        let kinds = ["NTC", "PTC", "THERMISTOR", "VARISTOR", "PHOTO"];
        self.remarks
            .iter()
            .flat_map(|remark| remark.split(|c: char| !c.is_ascii_alphanumeric()))
            .any(|word| kinds.iter().any(|kind| word.starts_with(kind)))
    }

    /// Words of its value or drawing that a part of another value would have to keep.
    pub(crate) fn marks(&self) -> impl Iterator<Item = &String> {
        // The others are ratings: those in fields, and a drift such as `100PPM`.
        let rating = |remark: &str| remark.contains('=') || remark.ends_with("PPM");
        self.remarks.iter().filter(move |remark| !rating(remark))
    }

    /// Whether it is a capacitor of any kind, also one with more than two pins.
    pub(crate) fn stores(&self) -> bool {
        let digits = self.reference.find(|c: char| !c.is_ascii_alphabetic());
        let letters = &self.reference[..digits.unwrap_or(self.reference.len())];
        let known = [
            "C", "EC", "CE", "CP", "CX", "CY", "CB", "CA", "BC", "TC", "PC",
        ];
        let drawn = self
            .symbol
            .rsplit(':')
            .next()
            .unwrap_or_default()
            .to_ascii_uppercase();
        !self.absent
            && (self.kind == Kind::Passive(Passive::Capacitor)
                || known.iter().any(|name| letters.eq_ignore_ascii_case(name))
                || drawn == "C"
                || drawn.starts_with("C_")
                || drawn.starts_with("CAP"))
    }
}

/// Words in the names of drawings of passive parts that are more than their value.
const SPECIAL: [&str; 11] = [
    "THERMISTOR",
    "NTC",
    "PTC",
    "VARISTOR",
    "POTENTIOMETER",
    "VARIABLE",
    "TRIM",
    "PHOTO",
    "FUSE",
    "FERRITE",
    "SHUNT",
];

/// Text without the marks of KiCad for bars, subscripts and superscripts.
fn plain(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    let mut rest = name;
    let mut open = 0;
    while let Some(c) = rest.chars().next() {
        if ["~{", "_{", "^{"].iter().any(|mark| rest.starts_with(mark)) {
            open += 1;
            rest = &rest[2..];
        } else {
            if c == '}' && open > 0 {
                open -= 1;
            } else {
                out.push(c);
            }
            rest = &rest[c.len_utf8()..];
        }
    }
    out
}

/// Names of the field that holds a manufacturer part number.
const NUMBERS: [&str; 9] = [
    "MPN",
    "Manufacturer Part Number",
    "Manufacturer_Part_Number",
    "Mfr. Part #",
    "Mfr Part Number",
    "MFR_PN",
    "Mfg Part Number",
    "PartNumber",
    "Part Number",
];

/// Key that puts `R2` before `R10`.
pub(crate) fn natural(reference: &str) -> (String, u64, String) {
    let letters = reference
        .find(|c: char| c.is_ascii_digit())
        .unwrap_or(reference.len());
    let (letters, rest) = reference.split_at(letters);
    let digits = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    let (digits, rest) = rest.split_at(digits);
    let number = digits.parse().unwrap_or(u64::MAX);
    (letters.to_owned(), number, rest.to_owned())
}
