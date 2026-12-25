//! The rules, each with its reasons, its sources and the cases in which a design is right as it is.
mod bus;
mod coil;
mod gate;
mod lines;
mod power;
mod redundant;
mod stress;
mod supply;
mod values;

use crate::conditions::Conditions;
use crate::design::{Design, Kind, NetId, Nominal, Part, PartId, Passive, Pin, Role, Spec};
use crate::finding::{Aim, Basis, Finding, Level, Verdict};
use aequitas::systems::si::quantities::{ElectricPotential, ElectricalImpedance};
use electra_schematic::kicad::PinType;

/// Publication behind a rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Source {
    /// Title with the number of the document.
    pub title: &'static str,
    /// Address.
    pub url: &'static str,
}

/// One check of a design.
#[derive(Debug)]
pub struct Rule {
    /// Identifier, which stays the same between versions.
    pub id: &'static str,
    /// What it finds, in one sentence.
    pub title: &'static str,
    /// What it is for.
    pub aim: Aim,
    /// Cases in which the present design is right.
    pub keep: &'static [&'static str],
    /// What to check again after a change.
    pub risks: &'static [&'static str],
    /// Publications behind it.
    pub sources: &'static [Source],
    pub(crate) check: fn(&Subject<'_>, &mut Vec<Finding>),
}

/// All rules in the order of a report.
pub static RULES: [&Rule; 14] = [
    &stress::CAPACITOR,
    &stress::RESISTOR,
    &stress::BIAS,
    &bus::PULL_UP,
    &supply::DECOUPLING,
    &coil::CLAMP,
    &gate::FLOATING,
    &power::LINEAR,
    &power::DIODE,
    &power::SERIES,
    &lines::SAME_VALUE,
    &values::NEAR,
    &redundant::REDUNDANT,
    &values::ODD,
];

/// The rule with an identifier.
#[must_use]
pub fn find(id: &str) -> Option<&'static Rule> {
    RULES.into_iter().find(|rule| rule.id == id)
}

/// Range of a steady voltage and where it is known from.
pub(crate) type Volts = ([ElectricPotential; 2], Basis);

/// A design with its operating conditions, as the rules see it.
pub(crate) struct Subject<'a> {
    pub design: &'a Design,
    pub conditions: &'a Conditions,
}

impl<'a> Subject<'a> {
    /// Steady voltage of a net to ground: what the conditions state, or else its name.
    pub fn volts(&self, net: NetId) -> Option<Volts> {
        let net = self.design.net(net);
        if let Some(range) = self.conditions.net(&net.name).and_then(|c| c.voltage) {
            return Some((range, Basis::Conditions));
        }
        match net.role {
            Role::Ground => Some(([ElectricPotential::from_base(0.); 2], Basis::Schematic)),
            Role::Supply(Some(volts)) => Some(([volts; 2], Basis::NetName)),
            Role::Supply(None) | Role::Signal => None,
        }
    }

    /// Largest steady voltage between two nets, by size.
    pub fn across(&self, [a, b]: [NetId; 2]) -> Option<(ElectricPotential, Basis)> {
        let (a, first) = self.volts(a)?;
        let (b, second) = self.volts(b)?;
        let most = (a[1] - b[0]).abs().max((b[1] - a[0]).abs());
        let basis = if [&first, &second].contains(&&Basis::Conditions) {
            Basis::Conditions
        } else {
            Basis::NetName
        };
        Some((most, basis))
    }

    /// Largest voltage between any two supplies, if that of every supply is known. A net is a
    /// supply by its name, by a stated voltage, or because of a supply pin on it.
    pub fn span(&self) -> Option<(ElectricPotential, Basis)> {
        let zero = ElectricPotential::from_base(0.);
        let mut ends = [zero; 2];
        let mut basis = Basis::NetName;
        for at in 0..self.design.nets.len() {
            let net = NetId(at);
            if let Some((range, from)) = self.volts(net) {
                ends = [ends[0].min(range[0]), ends[1].max(range[1])];
                if from == Basis::Conditions {
                    basis = from;
                }
            } else {
                // The type of a pin counts on any part, and its name on a circuit.
                let supplied = |(_, part, pin): (_, &Part, &Pin)| match part.kind {
                    Kind::Integrated => pin.supplies(),
                    _ => matches!(pin.kind, PinType::PowerInput | PinType::PowerOutput),
                };
                if self.is_supply(net) || !self.is_ground(net) && self.design.on(net).any(supplied)
                {
                    return None;
                }
            }
        }
        (ends[1] > ends[0]).then(|| (ends[1] - ends[0], basis))
    }

    pub fn is_ground(&self, net: NetId) -> bool {
        self.design.net(net).role == Role::Ground
    }
    pub fn is_supply(&self, net: NetId) -> bool {
        matches!(self.design.net(net).role, Role::Supply(_))
    }

    /// Signal end and rail end of a two-pin part between a signal and a supply or ground.
    pub fn signal_and_rail(&self, [a, b]: [NetId; 2]) -> Option<[NetId; 2]> {
        let signal = |net| self.design.net(net).role == Role::Signal;
        match (signal(a), signal(b)) {
            (true, false) => Some([a, b]),
            (false, true) => Some([b, a]),
            _ => None,
        }
    }

    /// Whether a part is a capacitor from a supply to ground.
    pub fn decouples(&self, [a, b]: [NetId; 2]) -> bool {
        self.is_ground(a) && self.is_supply(b) || self.is_ground(b) && self.is_supply(a)
    }

    /// Nets joined to one by resistors of at most `limit`, the net itself first. The search ends
    /// at ground and at each net that `ends` names, and leaves them out.
    pub fn joined(
        &self,
        net: NetId,
        limit: ElectricalImpedance,
        ends: impl Fn(NetId) -> bool,
    ) -> Vec<NetId> {
        let mut found = vec![net];
        let mut at = 0;
        while at < found.len() {
            for (_, part, _) in self.design.on(found[at]) {
                let Some((Passive::Resistor, Nominal::Resistance(value))) = part.passive() else {
                    continue;
                };
                let Some([a, b]) = part.ends() else { continue };
                let next = if a == found[at] { b } else { a };
                let open = !self.is_ground(next) && !ends(next) && !found.contains(&next);
                if value <= limit && open {
                    found.push(next);
                }
            }
            at += 1;
        }
        found
    }

    /// Begin a finding about some parts and nets.
    pub fn finding(
        &self,
        rule: &'static Rule,
        (level, verdict): (Level, Verdict),
        parts: &[PartId],
        nets: &[NetId],
        message: String,
        advice: String,
    ) -> Finding {
        let mut parts = parts.to_vec();
        parts.sort_unstable();
        parts.dedup();
        Finding {
            rule: rule.id,
            level,
            verdict,
            parts: parts
                .iter()
                .map(|id| self.design.part(*id).reference.clone())
                .collect(),
            nets: nets
                .iter()
                .map(|id| self.design.net(*id).name.clone())
                .collect(),
            message,
            advice,
            evidence: Vec::new(),
            gains: Vec::new(),
        }
    }
}

/// Parts that share something, in the order in which each kind of them came first.
pub(crate) struct Groups<K>(pub Vec<(K, Vec<PartId>)>);

impl<K: PartialEq> Groups<K> {
    pub fn new() -> Self {
        Self(Vec::new())
    }
    pub fn add(&mut self, key: K, part: PartId) {
        match self.0.iter_mut().find(|(known, _)| *known == key) {
            Some((_, parts)) => parts.push(part),
            None => self.0.push((key, vec![part])),
        }
    }
}

/// All that an order line states besides the value and the part number.
#[derive(Clone, Copy, PartialEq)]
pub(crate) struct Grade<'a> {
    pub kind: Passive,
    pub footprint: &'a str,
    /// Ratings, without the value.
    pub spec: Spec,
    pub remarks: &'a [String],
}

impl<'a> Grade<'a> {
    pub fn of(part: &'a Part) -> Option<Self> {
        let (kind, _) = part.passive()?;
        let spec = Spec {
            nominal: None,
            ..part.spec
        };
        Some(Self {
            kind,
            footprint: &part.footprint,
            spec,
            remarks: &part.remarks,
        })
    }
}

/// Whether a part is one that can take or drive a signal.
pub(crate) fn active(kind: Kind) -> bool {
    matches!(kind, Kind::Integrated | Kind::Connector)
}

/// Some references of a list, and how many more there are.
pub(crate) fn some(design: &Design, parts: &[PartId]) -> String {
    const SHOWN: usize = 6;
    let names: Vec<&str> = parts
        .iter()
        .take(SHOWN)
        .map(|id| design.part(*id).reference.as_str())
        .collect();
    match parts.len().saturating_sub(SHOWN) {
        0 => names.join(", "),
        more => format!("{} and {more} more", names.join(", ")),
    }
}

/// Nominal value as text.
pub(crate) fn shown(value: Nominal) -> crate::Measure {
    match value {
        Nominal::Resistance(r) => r.into(),
        Nominal::Capacitance(c) => c.into(),
        Nominal::Inductance(l) => l.into(),
    }
}
