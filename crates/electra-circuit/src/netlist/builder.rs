use super::{device::Input, value::Value, waveform::Waveform};
use crate::coupling::{Coupling, active};
use crate::device::Controlled;
use crate::names::{Folded, Names};
use crate::{
    Capacitance, Circuit, ElectricConductance, ElectricalImpedance, Element, Inductance, Part,
    Resistor, constraints::Constraints,
};
use std::collections::{HashMap, HashSet};

/// End of the name of the source that senses an inductor.
const SENSE: &str = "#sense";

/// Put a source of zero volts before an inductor, whose current it carries. Returns its part.
pub(crate) fn sense(
    nodes: &mut Names,
    part_names: &mut Names,
    parts: &mut Vec<Part>,
    inductor: usize,
) -> usize {
    let name = part_names.get(inductor).to_owned();
    let inner = nodes.push(&name, SENSE);
    let positive = std::mem::replace(&mut parts[inductor].positive, inner);
    part_names.push(&name, SENSE);
    parts.push(Part {
        positive,
        negative: inner,
        element: Element::Voltage {
            volts: Default::default(),
        },
        waveform: None,
    });
    parts.len() - 1
}

pub(super) struct Builder {
    nodes: Names,
    part_names: Names,
    branches: Vec<Resistor>,
    parts: Vec<Part>,
    controlled: Vec<Controlled>,
    waveforms: Vec<Waveform>,
    // Resolve forward branch references once after elaboration.
    references: Vec<(usize, usize)>,
    senses: Names,
    /// Names of coupled inductors, the name of their card, and the factor of each pair.
    couplings: Vec<([String; 3], f64)>,
}

impl Builder {
    pub fn new() -> Self {
        let mut nodes = Names::default();
        nodes.push("", "0");
        Self {
            nodes,
            part_names: Names::default(),
            branches: Vec::new(),
            parts: Vec::new(),
            controlled: Vec::new(),
            waveforms: Vec::new(),
            references: Vec::new(),
            senses: Names::default(),
            couplings: Vec::new(),
        }
    }
    pub fn reserve(
        &mut self,
        parts: usize,
        resistors: usize,
    ) -> Result<(), std::collections::TryReserveError> {
        self.parts.try_reserve_exact(parts)?;
        self.part_names.try_reserve_exact(parts)?;
        self.branches.try_reserve_exact(resistors)
    }
    pub fn node(&mut self, path: &str, label: &str) -> usize {
        self.nodes.push(path, label)
    }
    /// Add a part. The path qualifies its label and the name of a sensed branch.
    pub fn emit(
        &mut self,
        [path, label]: [&str; 2],
        positive: usize,
        negative: usize,
        input: Input<usize, &str>,
        value: Value,
        waveform: Option<Waveform>,
    ) -> Result<(), String> {
        if positive == negative {
            return Err(format!("{path}{label}: element endpoints must differ"));
        }
        let element = match (input, value) {
            (Input::Independent, Value::Resistance(r)) => {
                let g: ElectricConductance = r.reciprocal();
                if r <= ElectricalImpedance::default() || !g.as_base().is_finite() {
                    return Err(format!(
                        "{path}{label}: resistance must have finite positive conductance"
                    ));
                }
                let branch = self.branches.len();
                self.branches.push(Resistor {
                    from: positive,
                    to: negative,
                    conductance: g,
                });
                Element::Resistor { branch }
            }
            (Input::Independent, Value::Voltage(volts)) => Element::Voltage { volts },
            (Input::Independent, Value::Current(amperes)) => Element::Current { amperes },
            (Input::Independent, Value::Capacitance(farads)) => {
                if farads <= Capacitance::default() || !farads.as_base().is_finite() {
                    return Err(format!(
                        "{path}{label}: capacitance must be finite and positive"
                    ));
                }
                Element::Capacitor { farads }
            }
            (Input::Independent, Value::Inductance(henries)) => {
                if henries <= Inductance::default() || !henries.as_base().is_finite() {
                    return Err(format!(
                        "{path}{label}: inductance must be finite and positive"
                    ));
                }
                Element::Inductor { henries }
            }
            (_, Value::Time(t)) => {
                return Err(format!(
                    "{path}{label}: time ({} s) cannot drive a DC primitive",
                    t.into_base()
                ));
            }
            (input, value) => {
                let slot = self.controlled.len();
                let law = match (input, value) {
                    (Input::Potential(pair), Value::Gain(k)) => Controlled::VoltageGain(pair, k),
                    (Input::Potential(pair), Value::Conductance(g)) => {
                        Controlled::Transconductance(pair, g)
                    }
                    (Input::Branch(sense), value) => {
                        self.references.push((slot, self.parts.len()));
                        self.senses.push(path, sense);
                        match value {
                            Value::Gain(k) => Controlled::CurrentGain(0, k),
                            Value::Resistance(r) => Controlled::Transresistance(0, r),
                            _ => {
                                return Err(format!(
                                    "{path}{label}: invalid current-control coefficient"
                                ));
                            }
                        }
                    }
                    _ => return Err(format!("{path}{label}: invalid device coefficient")),
                };
                self.controlled.push(law);
                Element::Controlled(slot)
            }
        };
        if waveform.is_some()
            && !matches!(element, Element::Voltage { .. } | Element::Current { .. })
        {
            return Err(format!(
                "{path}{label}: a waveform specification belongs to an independent source"
            ));
        }
        let waveform = waveform.map(|spec| {
            let slot = self.waveforms.len();
            self.waveforms.push(spec);
            slot
        });
        self.part_names.push(path, label);
        self.parts.push(Part {
            positive,
            negative,
            element,
            waveform,
        });
        Ok(())
    }
    /// Couple every two of the named inductors. The path qualifies all names.
    pub fn couple(
        &mut self,
        [path, label]: [&str; 2],
        inductors: &[&str],
        value: Value,
    ) -> Result<(), String> {
        let Value::Gain(factor) = value else {
            return Err(format!("{path}{label}: a coupling factor has no unit"));
        };
        let factor = factor.into_base();
        if factor.is_nan() || factor.abs() > 1. {
            return Err(format!(
                "{path}{label}: a coupling factor must lie from -1 to 1"
            ));
        }
        for (at, first) in inductors.iter().enumerate() {
            for second in &inductors[at + 1..] {
                if first.eq_ignore_ascii_case(second) {
                    return Err(format!("{path}{label}: {first} cannot couple to itself"));
                }
                let names = [first, second, &label].map(|name| format!("{path}{name}"));
                self.couplings.push((names, factor));
            }
        }
        Ok(())
    }
    /// Check the whole circuit. `transient` tells that the deck asks for a transient
    /// analysis, which can start and follow the currents of a loop of inductors.
    pub fn finish<E>(
        mut self,
        transient: bool,
        empty: impl FnOnce() -> E,
        locate: impl Fn(&str, String) -> E,
    ) -> Result<Circuit, E> {
        if self.parts.is_empty() {
            return Err(empty());
        }
        self.nodes.shrink_to_fit();
        self.part_names.shrink_to_fit();
        self.parts.shrink_to_fit();
        self.branches.shrink_to_fit();
        self.waveforms.shrink_to_fit();
        // A sensed inductor gets a source of zero volts in series, which every analysis can sense.
        let sensed: HashSet<_> = self.senses.iter().map(Folded).collect();
        let inductors: Vec<usize> = (0..self.parts.len())
            .filter(|&at| {
                matches!(self.parts[at].element, Element::Inductor { .. })
                    && sensed.contains(&Folded(self.part_names.get(at)))
            })
            .collect();
        drop(sensed);
        for at in inductors {
            sense(&mut self.nodes, &mut self.part_names, &mut self.parts, at);
        }
        let requires_mna = !self.controlled.is_empty()
            || self
                .parts
                .iter()
                .any(|p| matches!(p.element, Element::Inductor { .. }));
        let constraints = if requires_mna {
            Constraints::general(self.nodes.len(), &self.parts, !transient)
        } else {
            Constraints::compile(self.nodes.len(), &self.parts, &self.branches)
        }
        .map_err(|e| locate(self.part_names.get(e.source), e.reason.to_string()))?;
        let mut circuit = Circuit {
            title: None,
            names: self.nodes,
            part_names: self.part_names,
            parts: self.parts,
            branches: self.branches,
            constraints,
            sweep: None,
            tran: None,
            measures: Vec::new(),
            control: Vec::new(),
            controlled: self.controlled,
            couplings: Vec::new(),
            waveforms: self.waveforms,
        };
        if !self.couplings.is_empty() {
            let inductors: HashMap<_, _> = circuit
                .part_names
                .iter()
                .zip(&circuit.parts)
                .enumerate()
                .filter(|(_, (_, part))| matches!(part.element, Element::Inductor { .. }))
                .map(|(at, (name, _))| (Folded(name), at))
                .collect();
            let mut couplings: Vec<Coupling> = Vec::with_capacity(self.couplings.len());
            let mut known = HashSet::with_capacity(self.couplings.len());
            for ([first, second, card], factor) in &self.couplings {
                let find = |name: &str| {
                    let known = inductors.get(&Folded(name)).copied();
                    known.ok_or_else(|| locate(card, format!("no inductor {name} to couple")))
                };
                let mut parts = [find(first)?, find(second)?];
                parts.sort_unstable();
                if !known.insert(parts) {
                    return Err(locate(
                        card,
                        format!("{first} and {second} are already coupled"),
                    ));
                }
                couplings.push(Coupling {
                    card: card.as_str().into(),
                    parts,
                    factor: *factor,
                });
            }
            if let Some(first) = active(&couplings) {
                let at = couplings.iter().rposition(|c| c.parts.contains(&first));
                let (names, _) = &self.couplings[at.expect("a coupling of its group")];
                return Err(locate(
                    &names[2],
                    "the coupling factors of these inductors would let them give energy without end"
                        .into(),
                ));
            }
            circuit.couplings = couplings;
        }
        if !self.references.is_empty() {
            let branches: HashMap<_, _> = circuit
                .part_names
                .iter()
                .zip(&circuit.parts)
                .filter(|(_, p)| circuit.voltage_output(p))
                .enumerate()
                .filter(|(_, (_, p))| !matches!(p.element, Element::Inductor { .. }))
                .map(|(slot, (name, _))| (Folded(name.strip_suffix(SENSE).unwrap_or(name)), slot))
                .collect();
            for ((law, part), name) in self.references.into_iter().zip(self.senses.iter()) {
                let slot = *branches.get(&Folded(name)).ok_or_else(|| {
                    locate(
                        circuit.part_names.get(part),
                        format!("controlling branch {name} must name a voltage source (V, E or H) or an inductor"),
                    )
                })?;
                match &mut circuit.controlled[law] {
                    Controlled::CurrentGain(s, _) | Controlled::Transresistance(s, _) => *s = slot,
                    _ => unreachable!("only current controls have pending references"),
                }
            }
        }
        Ok(circuit)
    }
}
