//! Inputs of a circuit that a real one does not have.
//!
//! A run shows only what the circuit contains. Without a driver, a wire and a supply that are
//! circuits themselves, it has no late edge, no crosstalk and no sag, and gives no hint that
//! these were left out.
use super::circuit::{Closed, NonlinearCircuit, Placed};
use crate::{Element, device::Controlled};
use std::collections::BTreeMap;

/// Part of a circuit that stands for more than it models.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Ideal {
    /// A source that changes with time controls these devices with no impedance in between, so
    /// that nothing in the circuit can delay or disturb their switching.
    Timing {
        /// Source, or the first of several in a row.
        source: String,
        /// Devices and controlled sources that it controls.
        devices: Vec<String>,
    },
    /// Signals that reach controls through wires, but no capacitance, mutual inductance or
    /// shared impedance leads from any of them to another signal: they cannot disturb it, nor be
    /// disturbed.
    Alone {
        /// The sources of the signals.
        sources: Vec<String>,
    },
    /// A constant source feeds these devices with no impedance in between, so that their
    /// currents cannot move its voltage.
    Supply {
        /// The source.
        source: String,
        /// The devices.
        devices: Vec<String>,
    },
}

/// Voltages that a tree of ideal sources fixes.
#[derive(Clone, Copy)]
struct Fixed {
    /// Part that changes with time on the way from the reference.
    moving: Option<usize>,
    /// Last source on the way.
    last: usize,
}

/// Sets of nodes that are joined.
struct Joined(Vec<usize>);

impl Joined {
    fn of(&self, mut node: usize) -> usize {
        while self.0[node] != node {
            node = self.0[node];
        }
        node
    }

    fn join(&mut self, [a, b]: [usize; 2]) {
        let [a, b] = [self.of(a), self.of(b)];
        self.0[a.max(b)] = a.min(b);
    }
}

impl NonlinearCircuit<'_> {
    /// Timing signals and supplies without the circuit that would give them.
    ///
    /// The list tells what a run of this circuit cannot show, and is empty for a circuit with
    /// drivers, coupled wires and supplies that have an impedance.
    #[must_use]
    pub fn ideals(&self) -> Vec<Ideal> {
        self.net.ideals()
    }
}

impl Closed<'_> {
    fn ideals(&self) -> Vec<Ideal> {
        let fixed = self.fixed();
        let controls = self.controls();
        let circuit = &self.circuit;
        let name = |part: usize| circuit.part_names.get(part).to_owned();
        let mut timing = BTreeMap::<usize, Vec<String>>::new();
        for (node, device) in &controls {
            if let Some(source) = fixed[*node].and_then(|fixed| fixed.moving) {
                let devices = timing.entry(source).or_default();
                if devices.last() != Some(device) {
                    devices.push(device.clone());
                }
            }
        }
        let mut supplies = BTreeMap::<usize, Vec<String>>::new();
        for (node, device) in self.feeds() {
            if let Some(Fixed { moving: None, last }) = fixed[node] {
                let devices = supplies.entry(last).or_default();
                if devices.last() != Some(&device) {
                    devices.push(device);
                }
            }
        }
        let alone = self.alone(&fixed, &controls);
        let mut ideals: Vec<Ideal> = Vec::new();
        ideals.extend(timing.into_iter().map(|(source, devices)| Ideal::Timing {
            source: name(source),
            devices,
        }));
        if !alone.is_empty() {
            ideals.push(Ideal::Alone {
                sources: alone.into_iter().map(name).collect(),
            });
        }
        ideals.extend(supplies.into_iter().map(|(source, devices)| Ideal::Supply {
            source: name(source),
            devices,
        }));
        ideals
    }

    /// For each node whether ideal sources alone fix its voltage. The reference has none.
    fn fixed(&self) -> Vec<Option<Fixed>> {
        let circuit = &self.circuit;
        let mut fixed: Vec<Option<Fixed>> = vec![None; circuit.names.len()];
        let mut known = vec![false; circuit.names.len()];
        known[0] = true;
        // Nodes behind the current sources of expressions that depend on fixed voltages alone.
        let moving = |nodes: &[usize], fixed: &[Option<Fixed>]| {
            nodes.iter().find_map(|node| fixed[*node]?.moving)
        };
        loop {
            let of_part = circuit.parts.iter().enumerate().find_map(|(last, part)| {
                let moves = match part.element {
                    Element::Voltage { .. } => part.waveform.map(|_| last),
                    Element::Controlled(law) => match circuit.controlled[law] {
                        Controlled::VoltageGain(inputs, _) if inputs.iter().all(|n| known[*n]) => {
                            moving(&inputs, &fixed)
                        }
                        _ => return None,
                    },
                    _ => return None,
                };
                let (from, node) = match [part.positive, part.negative] {
                    [a, b] if known[a] && !known[b] => (a, b),
                    [a, b] if known[b] && !known[a] => (b, a),
                    _ => return None,
                };
                let moving = moves.or(fixed[from].and_then(|fixed| fixed.moving));
                Some((node, Fixed { moving, last }))
            });
            // The voltage of an expression comes from a current into a resistor of its own.
            let of_expression = || {
                self.behaviorals.iter().find_map(|source| {
                    let last = source.buffer_part?;
                    let Element::Controlled(law) = circuit.parts[last].element else {
                        return None;
                    };
                    let Controlled::VoltageGain([node, _], _) = circuit.controlled[law] else {
                        return None;
                    };
                    let ready = !known[node] && source.controls.iter().all(|node| known[*node]);
                    let moves = source.expr.uses_time().then_some(last);
                    let moving = moves.or_else(|| moving(&source.controls, &fixed));
                    ready.then_some((node, Fixed { moving, last }))
                })
            };
            let Some((node, state)) = of_part.or_else(of_expression) else {
                return fixed;
            };
            known[node] = true;
            fixed[node] = Some(state);
        }
    }

    fn device(&self, at: usize) -> String {
        let place = self.ends.partition_point(|&end| end <= at) - 1;
        self.names.get(place).to_owned()
    }

    /// Nodes whose voltage switches or sets a device, with its name.
    fn controls(&self) -> Vec<(usize, String)> {
        let mut all = Vec::new();
        let mut add = |node: usize, name: &dyn Fn() -> String| {
            if node != 0 {
                all.push((node, name()));
            }
        };
        fn of<'a, M, const N: usize>(
            devices: &'a [Placed<M, N>],
        ) -> impl Iterator<Item = (usize, usize)> + 'a {
            devices.iter().map(|device| (device.nodes[1], device.at))
        }
        let transistors = of(&self.bipolars)
            .chain(of(&self.mosfets))
            .chain(of(&self.ekv_mosfets))
            .chain(of(&self.psp103_mosfets))
            .chain(of(&self.power_mosfets));
        for (node, at) in transistors {
            add(node, &|| self.device(at));
        }
        for source in &self.behaviorals {
            for &node in &source.controls {
                add(node, &|| self.device(source.at));
            }
        }
        for (at, part) in self.circuit.parts.iter().enumerate() {
            if let Element::Controlled(law) = part.element
                && let Controlled::Transconductance(inputs, _) = self.circuit.controlled[law]
            {
                for node in inputs {
                    add(node, &|| self.circuit.part_names.get(at).to_owned());
                }
            }
        }
        all
    }

    /// Nodes that carry the current of a transistor, a switch or a diode, with its name.
    fn feeds(&self) -> Vec<(usize, String)> {
        fn of<'a, M, const N: usize>(
            devices: &'a [Placed<M, N>],
            ends: [usize; 2],
        ) -> impl Iterator<Item = (usize, usize)> + 'a {
            let node = move |device: &Placed<M, N>, end: usize| (device.nodes[end], device.at);
            devices
                .iter()
                .flat_map(move |device| ends.map(|end| node(device, end)))
        }
        let switches = self.behaviorals.iter().filter(|b| b.buffer_part.is_none());
        let all = of(&self.diodes, [0, 1])
            .chain(of(&self.bipolars, [0, 2]))
            .chain(of(&self.mosfets, [0, 2]))
            .chain(of(&self.ekv_mosfets, [0, 2]))
            .chain(of(&self.psp103_mosfets, [0, 2]))
            .chain(of(&self.power_mosfets, [0, 2]))
            .chain(switches.flat_map(|b| [(b.plus, b.at), (b.minus, b.at)]));
        all.filter(|(node, _)| *node != 0)
            .map(|(node, at)| (node, self.device(at)))
            .collect()
    }

    /// Sources of signals that reach a control and that nothing couples to another signal.
    fn alone(&self, fixed: &[Option<Fixed>], controls: &[(usize, String)]) -> Vec<usize> {
        let circuit = &self.circuit;
        let of = |node: usize| fixed[node].and_then(|fixed| fixed.moving);
        // A wire ends at the reference and at nodes that a source holds.
        let held = |node: &usize| *node == 0 || fixed[*node].is_some();
        let across = circuit.parts.iter().filter_map(|part| match part.element {
            Element::Resistor { .. } | Element::Inductor { .. } | Element::Capacitor { .. } => {
                Some(vec![part.positive, part.negative])
            }
            _ => None,
        });
        let lines = self
            .tlines
            .iter()
            .map(|line| vec![line.nodes[0], line.nodes[2]]);
        let cores = circuit.mutuals().map(|(parts, _)| {
            let ends = parts.map(|part| &circuit.parts[part]);
            ends.iter()
                .flat_map(|part| [part.positive, part.negative])
                .collect()
        });
        let sets: Vec<Vec<usize>> = across.chain(lines).chain(cores).collect();
        // Everything between held nodes shares the signals at its ends.
        let mut wires = Joined((0..circuit.names.len()).collect());
        for set in &sets {
            let free: Vec<usize> = set.iter().copied().filter(|node| !held(node)).collect();
            free.windows(2)
                .for_each(|pair| wires.join([pair[0], pair[1]]));
        }
        let mut owners: Vec<Vec<usize>> = vec![Vec::new(); circuit.names.len()];
        for set in &sets {
            if let Some(free) = set.iter().find(|node| !held(node)) {
                let wire = &mut owners[wires.of(*free)];
                wire.extend(set.iter().filter_map(|node| of(*node)));
                wire.sort_unstable();
                wire.dedup();
            }
        }
        let disturbed: Vec<usize> = owners
            .iter()
            .filter(|all| all.len() > 1)
            .flatten()
            .copied()
            .collect();
        let signals = |node: usize| match of(node) {
            Some(source) => vec![source],
            None => owners[wires.of(node)].clone(),
        };
        let mut reached: Vec<usize> = controls
            .iter()
            .flat_map(|(node, _)| signals(*node))
            .collect();
        reached.sort_unstable();
        reached.dedup();
        // One signal has no other to disturb it.
        if reached.len() < 2 {
            return Vec::new();
        }
        reached.retain(|source| !disturbed.contains(source));
        reached
    }
}
