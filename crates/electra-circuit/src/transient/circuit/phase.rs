//! State equations and outputs of one conduction pattern.
use super::{
    CircuitError, CircuitState, Conduction, Element, Level, Node, SwitchedCircuit,
    dense::Factor,
    netlist::{Groups, Link, Storage, Stored},
    run::SwitchState,
};
use crate::{
    ElectricCurrent,
    transient::{
        LinearMode, Time,
        switched::{Flow, Probe},
    },
};
use aequitas::{Quantity, systems::si::dimensions, systems::si::quantities::Energy};
use std::{marker::PhantomData, sync::Arc};

/// A quantity `weight . x + offset` of the state during one phase.
#[derive(Clone, Copy, Debug)]
pub struct Output<const STATES: usize, D> {
    pub(super) weight: [f64; STATES],
    pub(super) offset: f64,
    dimension: PhantomData<fn() -> D>,
}
/// Voltage between two nodes.
pub type VoltageOutput<const STATES: usize> = Output<STATES, dimensions::ElectricPotential>;
/// Current through a part, positive from its first node to its second.
pub type CurrentOutput<const STATES: usize> = Output<STATES, dimensions::ElectricCurrent>;

impl<const STATES: usize, D> Output<STATES, D> {
    fn new(weight: [f64; STATES], offset: f64) -> Self {
        Self {
            weight,
            offset,
            dimension: PhantomData,
        }
    }
    /// Value at a state.
    pub fn at(&self, state: &CircuitState<STATES>) -> Quantity<f64, D> {
        Quantity::from_base(value(&self.weight, self.offset, &state.values))
    }
    /// Weights in SI base units, for the methods of [`LinearMode`].
    pub fn weight(&self) -> &[f64; STATES] {
        &self.weight
    }
    /// Constant part in SI base units.
    pub fn offset(&self) -> f64 {
        self.offset
    }
}

pub(super) fn value<const N: usize>(weight: &[f64; N], offset: f64, state: &[f64; N]) -> f64 {
    weight.iter().zip(state).map(|(w, x)| w * x).sum::<f64>() + offset
}

/// Weights and offset of one linear output of the state.
pub(super) type Row<const N: usize> = ([f64; N], f64);

/// Solved unknowns as functions of the state: `weight . x + offset`.
struct Rows<const N: usize> {
    weight: Vec<[f64; N]>,
    offset: Vec<[f64; 1]>,
    /// Largest weight of each state and largest offset among the node voltages,
    /// then among the currents of the conducting parts.
    largest: [Row<N>; 2],
}
/// Rounding level of a solved weight relative to the largest one of its kind.
const RESIDUE: f64 = 256. * f64::EPSILON;
/// Rounding level of a sum of inductor currents relative to its terms.
const BALANCE: f64 = 16. * f64::EPSILON;
const VOLTAGE: usize = 0;
const CURRENT: usize = 1;

impl<const N: usize> Rows<N> {
    fn zero(n: usize) -> Self {
        Self {
            weight: vec![[0.; N]; n],
            offset: vec![[0.]; n],
            largest: [([0.; N], 0.); 2],
        }
    }
    /// Solve, with the node voltages in the first `nodes` rows and the currents of
    /// conducting parts from row `currents` on. `conductance` is the largest one in
    /// the node equations: its current rounds, and a part next to it that carries
    /// nothing takes up that error.
    fn solve(mut self, factor: &Factor, nodes: usize, currents: usize, conductance: f64) -> Self {
        factor.solve(&mut self.weight);
        factor.solve(&mut self.offset);
        self.measured(nodes, currents, conductance)
    }
    /// Find the largest weights of solved rows.
    fn measured(mut self, nodes: usize, currents: usize, conductance: f64) -> Self {
        for (kind, range) in [(VOLTAGE, 0..nodes), (CURRENT, currents..self.weight.len())] {
            let largest = &mut self.largest[kind];
            for (weight, offset) in self.weight[range.clone()].iter().zip(&self.offset[range]) {
                for (largest, w) in largest.0.iter_mut().zip(weight) {
                    *largest = largest.max(w.abs());
                }
                largest.1 = largest.1.max(offset[0].abs());
            }
        }
        let [(volts, constant), current] = &mut self.largest;
        for (largest, v) in current.0.iter_mut().zip(volts) {
            *largest = largest.max(conductance * *v);
        }
        current.1 = current.1.max(conductance * *constant);
        self
    }
    /// A state that does not act on an output has a weight of zero, not the
    /// rounding residue of the solution.
    fn clean(&self, kind: usize, (weight, offset): Row<N>) -> Row<N> {
        let zero = |v: f64, largest: f64| if v.abs() <= RESIDUE * largest { 0. } else { v };
        let (w, d) = self.largest[kind];
        (
            std::array::from_fn(|k| zero(weight[k], w[k])),
            zero(offset, d),
        )
    }
    /// `row a - row b` of two nodes; the reference node has no row.
    fn across(&self, [a, b]: [usize; 2]) -> Row<N> {
        let row = |n: usize| match n.checked_sub(1) {
            Some(n) => (self.weight[n], self.offset[n][0]),
            None => ([0.; N], 0.),
        };
        let ((wa, oa), (wb, ob)) = (row(a), row(b));
        self.clean(VOLTAGE, (std::array::from_fn(|k| wa[k] - wb[k]), oa - ob))
    }
    /// Current of a conducting part.
    fn through(&self, row: usize) -> Row<N> {
        self.clean(CURRENT, (self.weight[row], self.offset[row][0]))
    }
    /// Sizes that set the rounding error of an output: the largest weights of its
    /// kind where it has a weight at all.
    fn size(&self, kind: usize, (weight, offset): &Row<N>) -> Row<N> {
        let (w, d) = &self.largest[kind];
        (
            std::array::from_fn(|k| if weight[k] == 0. { 0. } else { w[k] }),
            if *offset == 0. { 0. } else { *d },
        )
    }
}

/// A linear output with the sizes of the terms behind it.
#[derive(Clone, Copy)]
pub(super) struct Sized<const N: usize> {
    pub(super) weight: [f64; N],
    pub(super) offset: f64,
    pub(super) size: Row<N>,
}
impl<const N: usize> Sized<N> {
    /// `sign * row + extra`.
    fn new(sign: f64, row: Row<N>, size: Row<N>, extra: f64) -> Self {
        Self {
            weight: row.0.map(|v| sign * v),
            offset: sign * row.1 + extra,
            size: (size.0, size.1 + extra.abs()),
        }
    }
    pub(super) fn at(&self, x: &[f64; N]) -> f64 {
        value(&self.weight, self.offset, x)
    }
    pub(super) fn parts(&self) -> ([f64; N], f64) {
        (self.weight, self.offset)
    }
    /// Event search for this output in one mode.
    pub(super) fn probe(
        &self,
        mode: &LinearMode<N>,
        stored: &Stored<N>,
        bonds: &[([f64; N], f64)],
    ) -> Probe<N> {
        mode.probe(
            &stored.metric,
            (&self.weight, self.offset),
            &self.size,
            bonds,
        )
    }
    /// Size of the terms at a state.
    pub(super) fn terms(&self, x: &[f64; N]) -> f64 {
        let sum: f64 = self.size.0.iter().zip(x).map(|(w, x)| (w * x).abs()).sum();
        sum + self.size.1
    }
}

/// A condition `output <= 0` that holds the present conduction, and the change
/// that follows when it fails.
pub(super) struct Guard<const N: usize> {
    pub(super) output: Sized<N>,
    /// The same output of the voltage impulse that an interrupted inductor current makes.
    pub(super) impulse: Sized<N>,
    pub(super) change: Change,
}
#[derive(Clone, Copy)]
pub(super) enum Change {
    Diode(usize, bool),
    Switch(usize, SwitchState),
    /// A curved part moves to a neighbouring piece.
    Piece(usize, u16),
}

/// The circuit in one conduction pattern: exact state equations and typed outputs.
pub struct Phase<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    conduction: Conduction,
    mode: LinearMode<STATES>,
    pub(super) flow: Flow<STATES>,
    /// `A` and `b` in SI base units.
    pub(super) equations: ([[f64; STATES]; STATES], [f64; STATES]),
    pub(super) stored: Arc<Stored<STATES>>,
    pub(super) network: Arc<Network<STATES>>,
    /// Conditions that keep the curved parts on their pieces.
    ends: Vec<Guard<STATES>>,
    /// Event search of every condition, in the order of [`Self::guards`].
    pub(super) probes: Vec<Probe<STATES>>,
}

/// Resistive network of one pattern of switches and diodes, solved for given
/// capacitor voltages and inductor currents. It depends on the inductances, but not
/// on the capacitances, so phases that differ in those share it.
pub(super) struct Network<const STATES: usize> {
    guards: Vec<Guard<STATES>>,
    /// Node voltages, source currents, capacitor-tree currents, slopes of the
    /// inductor currents and currents of the conducting parts.
    rows: Rows<STATES>,
    impulse: Rows<STATES>,
    /// Current that leaves each group of nodes held only by inductors. It must be zero.
    pub(super) excess: Vec<([f64; STATES], f64)>,
    /// Change of every unknown for one ampere out of each of these groups.
    response: Vec<Vec<[f64; 1]>>,
    /// Post-inductor connected component root of each node (`0` if connected to reference).
    component: Vec<usize>,
    /// Row of the current of each part that conducts through a small resistance.
    lanes: Lanes,
}
struct Lanes {
    resistors: Vec<Option<usize>>,
    switches: Vec<Option<usize>>,
    diodes: Vec<Option<usize>>,
}
/// Conductance ratio above which a resistor current is solved for itself. A
/// conductance next to a much larger one would round away in a node equation.
const SPREAD: f64 = 1e3;

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// State equations for a conduction pattern. [`Self::gates`] builds the
    /// pattern; its diodes block, its closed switches are ohmic and its nonlinear
    /// parts are at zero voltage and current, see [`Self::place`].
    pub fn phase(&self, conduction: &Conduction) -> Result<Phase<'_, STATES>, CircuitError> {
        let net = &self.parts;
        let known = conduction.pieces.iter().zip(&net.curved);
        if conduction.switches.len() != net.switches.len()
            || conduction.diodes.len() != net.diodes.len()
            || conduction.pieces.len() != net.curved.len()
            || known
                .into_iter()
                .any(|(&k, c)| usize::from(k) >= c.law.len())
        {
            return Err(CircuitError::Connection);
        }
        let stored = self.stored(&conduction.pieces)?;
        let network = Arc::new(self.network(conduction, &stored)?);
        self.combine(conduction, stored, network)
    }

    /// Solve the resistive network of a pattern.
    pub(super) fn network(
        &self,
        conduction: &Conduction,
        stored: &Stored<STATES>,
    ) -> Result<Network<STATES>, CircuitError> {
        let net = &self.parts;
        let (nodes, sources, caps) = (net.nodes, net.voltages.len(), self.tree.len());
        let coil = nodes + sources + caps;
        let first = coil + net.inductors.len();
        // Conducting parts with their own current unknown: `v - r i = drop`.
        let mut series: Vec<Link<[f64; 2]>> = Vec::new();
        let mut lane = |ends: [usize; 2], ohms: f64, drop: f64| {
            series.push(Link {
                ends,
                value: [ohms, drop],
            });
            Some(first + series.len() - 1)
        };
        // Constant current that a part drives out of its first node.
        let mut steady: Vec<Link<f64>> = net
            .currents
            .iter()
            .map(|s| Link {
                ends: s.ends,
                value: s.value.into_base(),
            })
            .collect();
        let least = net
            .resistors
            .iter()
            .fold(f64::INFINITY, |g, r| g.min(r.value.into_base()));
        let mut lanes = Lanes {
            resistors: Vec::with_capacity(net.resistors.len()),
            switches: Vec::with_capacity(net.switches.len()),
            diodes: Vec::with_capacity(net.diodes.len()),
        };
        for r in &net.resistors {
            let g = r.value.into_base();
            let stiff = g > SPREAD * least;
            lanes.resistors.push(if stiff {
                lane(r.ends, g.recip(), 0.)
            } else {
                None
            });
        }
        for (s, state) in net.switches.iter().zip(&conduction.switches) {
            let limit = s.value.limit.map(ElectricCurrent::into_base);
            lanes.switches.push(match (state, limit) {
                (SwitchState::Open, _) => None,
                (SwitchState::Closed, _) => lane(s.ends, s.value.on.into_base(), 0.),
                (_, None) => return Err(CircuitError::Conduction),
                (held, Some(limit)) => {
                    let sign = if *held == SwitchState::Forward {
                        1.
                    } else {
                        -1.
                    };
                    steady.push(Link {
                        ends: s.ends,
                        value: sign * limit,
                    });
                    None
                }
            });
        }
        for (d, &on) in net.diodes.iter().zip(&conduction.diodes) {
            let (ohms, drop) = (d.value.on.into_base(), d.value.drop.into_base());
            lanes
                .diodes
                .push(if on { lane(d.ends, ohms, drop) } else { None });
        }
        let size = first + series.len();
        let mut a = vec![0.; size * size];
        let mut rows = Rows::<STATES>::zero(size);
        let mut add = |row: usize, column: usize, value: f64| a[row * size + column] += value;
        let mut groups = Groups::new(nodes + 1);
        let mut most = 0_f64;
        for (r, lane) in net.resistors.iter().zip(&lanes.resistors) {
            if lane.is_some() {
                continue;
            }
            groups.join(r.ends);
            let g = r.value.into_base();
            most = most.max(g);
            for (this, other) in [(r.ends[0], r.ends[1]), (r.ends[1], r.ends[0])] {
                if this > 0 {
                    add(this - 1, this - 1, g);
                    if other > 0 {
                        add(this - 1, other - 1, -g);
                    }
                }
            }
        }
        for (k, part) in series.iter().enumerate() {
            groups.join(part.ends);
            let row = first + k;
            for (node, sign) in part.ends.into_iter().zip([1., -1.]) {
                if node > 0 {
                    add(node - 1, row, sign);
                    add(row, node - 1, sign);
                }
            }
            add(row, row, -part.value[0]);
            rows.offset[row][0] = part.value[1];
        }
        // Parts that fix a voltage: sources, then independent capacitors.
        let fixed = net
            .voltages
            .iter()
            .map(|v| v.ends)
            .chain(self.tree.iter().map(|&k| net.capacitors[k].ends));
        for (k, ends) in fixed.enumerate() {
            groups.join(ends);
            let row = nodes + k;
            for (node, sign) in ends.into_iter().zip([1., -1.]) {
                if node > 0 {
                    add(node - 1, row, sign);
                    add(row, node - 1, sign);
                }
            }
            match k.checked_sub(sources) {
                Some(state) => rows.weight[row][state] = 1.,
                None => rows.offset[row][0] = net.voltages[k].value.into_base(),
            }
        }
        for (k, l) in net.inductors.iter().enumerate() {
            for (node, sign) in l.ends.into_iter().zip([1., -1.]) {
                if node > 0 {
                    add(coil + k, node - 1, sign);
                    rows.weight[node - 1][caps + k] -= sign;
                }
            }
            for j in 0..net.inductors.len() {
                add(coil + k, coil + j, -stored.metric.store[caps + k][caps + j]);
            }
        }
        for s in &steady {
            for (node, sign) in s.ends.into_iter().zip([1., -1.]) {
                if node > 0 {
                    rows.offset[node - 1][0] -= sign * s.value;
                }
            }
        }
        // A group of nodes that only inductors and constant currents reach has no
        // current balance of its own: the balance fixes the sum of the inductor
        // currents, so its derivative takes the place of one node equation.
        let group: Vec<usize> = (0..=nodes).map(|n| groups.of(n)).collect();
        for l in &net.inductors {
            groups.join(l.ends);
        }
        let component: Vec<usize> = (0..=nodes).map(|n| groups.of(n)).collect();
        let mut impulse = Rows::<STATES>::zero(size);
        let mut excess = Vec::new();
        let mut response: Vec<Vec<[f64; 1]>> = Vec::new();
        for root in (1..=nodes).filter(|&n| group[n] == n) {
            let row = root - 1;
            a[row * size..(row + 1) * size].fill(0.);
            rows.weight[row] = [0.; STATES];
            rows.offset[row] = [0.];
            if component[root] == root {
                // Nothing reaches the reference. Verify net steady current balance across
                // the floating component, then fix its voltage gauge without pushing a
                // spurious impulse row.
                let (mut net_out, mut scale) = (0., 0.);
                for s in &steady {
                    let cross = f64::from(u8::from(component[s.ends[0]] == root))
                        - f64::from(u8::from(component[s.ends[1]] == root));
                    if cross != 0. {
                        net_out += cross * s.value;
                        scale += s.value.abs();
                    }
                }
                if net_out.abs() > BALANCE * scale {
                    return Err(CircuitError::InterruptedCurrent);
                }
                a[row * size + row] = 1.;
                continue;
            }
            let mut out = ([0.; STATES], 0.);
            let crossing = |ends: [usize; 2]| {
                f64::from(u8::from(group[ends[0]] == root))
                    - f64::from(u8::from(group[ends[1]] == root))
            };
            for (k, l) in net.inductors.iter().enumerate() {
                out.0[caps + k] = crossing(l.ends);
                a[row * size + coil + k] = out.0[caps + k];
            }
            out.1 = steady.iter().map(|s| crossing(s.ends) * s.value).sum();
            let mut unit = vec![[0.]; size];
            unit[row] = [-1.];
            response.push(unit);
            excess.push(out);
        }
        let factor = Factor::new(a, size).ok_or(CircuitError::Floating)?;
        let mut rows = rows.solve(&factor, nodes, first, most);
        // An inductor or a source drives its whole current through the network, also
        // when no part with a current of its own takes it. A part beside that path
        // carries nothing but its rounding.
        let (weight, offset) = &mut rows.largest[CURRENT];
        weight[caps..].iter_mut().for_each(|w| *w = w.max(1.));
        *offset = steady
            .iter()
            .fold(*offset, |most, s| most.max(s.value.abs()));
        for (column, (weight, offset)) in response.iter_mut().zip(&excess) {
            factor.solve(column);
            for (k, [gain]) in column.iter().enumerate() {
                for (total, w) in impulse.weight[k].iter_mut().zip(weight) {
                    *total += gain * w;
                }
                impulse.offset[k][0] += gain * offset;
            }
        }
        let impulse = impulse.measured(nodes, first, most);
        let mut network = Network {
            guards: Vec::new(),
            rows,
            impulse,
            excess,
            response,
            component,
            lanes,
        };
        network.guards = network.conditions(self, conduction);
        Ok(network)
    }

    /// State equations of a solved network with its storage.
    pub(super) fn combine(
        &self,
        conduction: &Conduction,
        stored: Arc<Stored<STATES>>,
        network: Arc<Network<STATES>>,
    ) -> Result<Phase<'_, STATES>, CircuitError> {
        let (caps, rows) = (self.tree.len(), &network.rows);
        let lead = self.parts.nodes + self.parts.voltages.len();
        // Capacitor voltages follow the tree currents, inductor currents the last rows.
        let (slope, drive) = if caps > 0 {
            let mut slope = rows.weight[lead..lead + caps].to_vec();
            let mut drive = rows.offset[lead..lead + caps].to_vec();
            stored.charge.solve(&mut slope);
            stored.charge.solve(&mut drive);
            (slope, drive)
        } else {
            (Vec::new(), Vec::new())
        };
        let coils = lead + caps;
        let state = std::array::from_fn(|i| match i.checked_sub(caps) {
            None => slope[i],
            Some(k) => rows.weight[coils + k],
        });
        let constant = std::array::from_fn(|i| match i.checked_sub(caps) {
            None => drive[i][0],
            Some(k) => rows.offset[coils + k][0],
        });
        let mode = LinearMode::new(state, constant)?;
        let ends = self.ends(&conduction.pieces);
        let mut probes = Vec::with_capacity(ends.len() + network.guards.len());
        probes.extend(
            ends.iter()
                .chain(&network.guards)
                .map(|guard| guard.output.probe(&mode, &stored, &network.excess)),
        );
        Ok(Phase {
            circuit: self,
            conduction: conduction.clone(),
            equations: mode.equations(),
            flow: Flow::new(&mode),
            mode,
            stored,
            network,
            ends,
            probes,
        })
    }

    /// Conditions that end the pieces of the curved parts.
    fn ends(&self, pieces: &[u16]) -> Vec<Guard<STATES>> {
        let still = Sized::new(1., ([0.; STATES], 0.), ([0.; STATES], 0.), 0.);
        let mut out = Vec::with_capacity(2 * pieces.len());
        for (k, (curved, &piece)) in self.parts.curved.iter().zip(pieces).enumerate() {
            let axis = &self.curves[k];
            let row = (axis.weight, axis.offset);
            // The limits are no finer than the rounding of the largest one, so a part
            // that rests on a limit of zero stays there.
            let size = (
                axis.weight.map(f64::abs),
                axis.offset.abs().max(curved.law.reach()),
            );
            let [low, high] = curved.law.ends(piece.into());
            for (end, sign, next) in [(high, 1., piece + 1), (low, -1., piece.wrapping_sub(1))] {
                if end.is_finite() {
                    out.push(Guard {
                        output: Sized::new(sign, row, size, -sign * end),
                        // The voltages do not jump, and neither do these currents.
                        impulse: still,
                        change: Change::Piece(k, next),
                    });
                }
            }
        }
        out
    }
}

impl<const STATES: usize> Phase<'_, STATES> {
    /// Exact state equations of the phase.
    pub fn mode(&self) -> &LinearMode<STATES> {
        &self.mode
    }

    /// State `after` from `start`. The phase keeps what the first call prepares, so
    /// many instants cost much less than a map of [`Self::mode`] for each.
    pub fn state(
        &self,
        start: &CircuitState<STATES>,
        after: Time,
    ) -> Result<CircuitState<STATES>, CircuitError> {
        Ok(CircuitState::from_raw(self.flow.state(
            &self.mode,
            &start.values,
            after,
        )?))
    }

    /// Conducting diodes and switch states.
    pub fn conduction(&self) -> &Conduction {
        &self.conduction
    }

    /// Voltage of `from` above `to`. Two nodes that nothing joins in this phase
    /// have no defined difference and return [`CircuitError::Floating`].
    pub fn voltage(&self, from: Node, to: Node) -> Result<VoltageOutput<STATES>, CircuitError> {
        let network = &self.network;
        let count = network.component.len();
        if from.0 >= count || to.0 >= count {
            return Err(CircuitError::Connection);
        }
        if network.component[from.0] != network.component[to.0] {
            return Err(CircuitError::Floating);
        }
        let (weight, offset) = network.rows.across([from.0, to.0]);
        Ok(Output::new(weight, offset))
    }

    /// Current through a part, positive from its first node to its second.
    pub fn current(&self, part: impl Into<Element>) -> Result<CurrentOutput<STATES>, CircuitError> {
        let net = &self.circuit.parts;
        let Network { rows, lanes, .. } = &*self.network;
        let part = part.into();
        let missing = CircuitError::Connection;
        let steady = |i: ElectricCurrent| Output::new([0.; STATES], i.into_base());
        Ok(match part {
            Element::Resistor(r) => {
                let part = net.resistors.get(r.0).ok_or(missing)?;
                match lanes.resistors[r.0] {
                    Some(row) => self.through(row),
                    None => {
                        let (weight, offset) = rows.across(part.ends);
                        let g = part.value.into_base();
                        Output::new(weight.map(|w| g * w), g * offset)
                    }
                }
            }
            Element::Capacitor(c) => {
                let linear = net.capacitors.get(c.0).ok_or(missing)?.value;
                let value = self.slope(Storage::Capacitor(c.0), linear.into_base());
                let (weight, offset) = self.charging(c.0, value);
                Output::new(weight, offset)
            }
            Element::Inductor(l) => {
                net.inductors.get(l.0).ok_or(missing)?;
                let mut weight = [0.; STATES];
                weight[self.circuit.tree.len() + l.0] = 1.;
                Output::new(weight, 0.)
            }
            Element::VoltageSource(v) => {
                net.voltages.get(v.0).ok_or(missing)?;
                let row = net.nodes + v.0;
                let (mut weight, mut offset) = (rows.weight[row], rows.offset[row][0]);
                // The solved current includes that of the capacitors in a loop with
                // the source.
                for (k, path) in self.circuit.paths.iter().enumerate() {
                    for &(_, sign) in path.sources.iter().filter(|s| s.0 == v.0) {
                        let linear = net.capacitors[k].value.into_base();
                        let value = self.slope(Storage::Capacitor(k), linear);
                        let (own, constant) = self.charging(k, sign * value);
                        weight = std::array::from_fn(|i| weight[i] - own[i]);
                        offset -= constant;
                    }
                }
                Output::new(weight, offset)
            }
            Element::CurrentSource(i) => steady(net.currents.get(i.0).ok_or(missing)?.value),
            Element::Switch(s) => {
                let switch = net.switches.get(s.0).ok_or(missing)?;
                let limit = switch.value.limit.unwrap_or_default();
                match (self.conduction.switches[s.0], lanes.switches[s.0]) {
                    (_, Some(row)) => self.through(row),
                    (SwitchState::Forward, _) => steady(limit),
                    (SwitchState::Reverse, _) => steady(-limit),
                    _ => steady(ElectricCurrent::default()),
                }
            }
            Element::Diode(d) => {
                net.diodes.get(d.0).ok_or(missing)?;
                lanes.diodes[d.0].map_or_else(
                    || steady(ElectricCurrent::default()),
                    |row| self.through(row),
                )
            }
        })
    }

    fn through(&self, row: usize) -> CurrentOutput<STATES> {
        let (weight, offset) = self.network.rows.through(row);
        Output::new(weight, offset)
    }

    /// `value` times the slope of the voltage across a capacitor.
    fn charging(&self, part: usize, value: f64) -> Row<STATES> {
        let (a, b) = &self.equations;
        let path = &self.circuit.paths[part].weight;
        let weight =
            std::array::from_fn(|j| value * (0..STATES).map(|i| path[i] * a[i][j]).sum::<f64>());
        (weight, value * crate::transient::switched::dot(path, b))
    }

    fn slope(&self, part: Storage, linear: f64) -> f64 {
        self.circuit.slope(part, linear, &self.conduction.pieces)
    }

    /// Energy that a part takes up during `dt`, starting from `state`. It is
    /// negative for a source that delivers. Capacitors and inductors return the
    /// change of their own stored energy; the energy of coupled windings is
    /// shared, so sum it over the set.
    pub fn energy(
        &self,
        part: impl Into<Element>,
        state: &CircuitState<STATES>,
        dt: Time,
    ) -> Result<Energy, CircuitError> {
        let state = &state.values;
        let part = part.into();
        let net = &self.circuit.parts;
        let current = self.current(part)?;
        let square = |g: f64| -> Result<f64, CircuitError> {
            // Zero conductance does not occur: `positive` checked the reciprocal.
            Ok(self
                .mode
                .square_integral(state, &current.weight, current.offset, dt)?
                / g)
        };
        let charge = || {
            self.mode
                .integral(state, &current.weight, current.offset, dt)
        };
        let flux = |[from, to]: [usize; 2]| -> Result<f64, CircuitError> {
            let v = self.voltage(Node(from), Node(to))?;
            Ok(self.mode.integral(state, &v.weight, v.offset, dt)?)
        };
        let joules = match part {
            Element::Resistor(r) => square(net.resistors[r.0].value.into_base())?,
            Element::Switch(s) => {
                let switch = &net.switches[s.0];
                match self.conduction.switches[s.0] {
                    SwitchState::Open => 0.,
                    SwitchState::Closed => square(switch.value.on.into_base().recip())?,
                    SwitchState::Forward | SwitchState::Reverse => {
                        current.offset * flux(switch.ends)?
                    }
                }
            }
            Element::Diode(d) => {
                let diode = &net.diodes[d.0].value;
                if self.conduction.diodes[d.0] {
                    square(diode.on.into_base().recip())? + diode.drop.into_base() * charge()?
                } else {
                    0.
                }
            }
            Element::VoltageSource(v) => net.voltages[v.0].value.into_base() * charge()?,
            Element::CurrentSource(i) => {
                let source = &net.currents[i.0];
                source.value.into_base() * flux(source.ends)?
            }
            Element::Capacitor(c) => {
                let end = self.flow.state(&self.mode, state, dt)?;
                let path = &self.circuit.paths[c.0];
                let v = |x: &[f64; STATES]| value(&path.weight, path.offset, x);
                let (first, last) = (v(state), v(&end));
                let linear = net.capacitors[c.0].value.into_base();
                let value = self.slope(Storage::Capacitor(c.0), linear);
                0.5 * value * (last - first) * (last + first)
            }
            Element::Inductor(l) => {
                let end = self.flow.state(&self.mode, state, dt)?;
                let row = self.circuit.tree.len() + l.0;
                // Its own terminal: half of the mutual terms belongs to each winding.
                let own =
                    |x: &[f64; STATES]| 0.5 * x[row] * value(&self.stored.metric.store[row], 0., x);
                own(&end) - own(state)
            }
        };
        Ok(Energy::from_base(joules))
    }

    /// Voltage or current less its level.
    pub(super) fn distance(&self, level: Level) -> Result<Sized<STATES>, CircuitError> {
        let (row, kind, at) = match level {
            Level::Voltage(from, to, at) => {
                let v = self.voltage(from, to)?;
                ((v.weight, v.offset), VOLTAGE, at.into_base())
            }
            Level::Current(part, at) => {
                let i = self.current(part)?;
                ((i.weight, i.offset), CURRENT, at.into_base())
            }
        };
        // The current of a capacitor or a state is not among the solved rows.
        let mut size = self.network.rows.size(kind, &row);
        for (size, weight) in size.0.iter_mut().zip(row.0) {
            *size = size.max(weight.abs());
        }
        size.1 = size.1.max(row.1.abs());
        Ok(Sized::new(1., row, size, -at))
    }

    /// Conditions of every curved part, diode and closed current-limited switch, in a
    /// fixed order. The curved parts come first, because the slopes that decide a
    /// diode at its limit depend on them.
    pub(super) fn guards(&self) -> impl Iterator<Item = &Guard<STATES>> {
        self.ends.iter().chain(&self.network.guards)
    }

    /// Change of the inductor currents that restores the current balance. A balance
    /// that holds within rounding changes nothing: the change would come back at
    /// every event and move the other windings off zero.
    pub(super) fn correction(&self, state: &[f64; STATES]) -> [f64; STATES] {
        let caps = self.circuit.tree.len();
        let coil = self.circuit.parts.nodes + self.circuit.parts.voltages.len() + caps;
        let Network {
            excess, response, ..
        } = &*self.network;
        let mut change = [0.; STATES];
        for ((weight, offset), column) in excess.iter().zip(response) {
            let terms: f64 = weight.iter().zip(state).map(|(w, x)| (w * x).abs()).sum();
            let out = value(weight, *offset, state);
            if out.abs() > BALANCE * (terms + offset.abs()) {
                for (total, [gain]) in change[caps..].iter_mut().zip(&column[coil..]) {
                    *total += gain * out;
                }
            }
        }
        change
    }
}

impl<const STATES: usize> Network<STATES> {
    fn conditions(
        &self,
        circuit: &SwitchedCircuit<STATES>,
        conduction: &Conduction,
    ) -> Vec<Guard<STATES>> {
        let net = &circuit.parts;
        let mut out = Vec::with_capacity(net.diodes.len() + 2 * net.switches.len());
        // `sign * output + extra <= 0` for the voltage across or the current through a part.
        let across = |ends: [usize; 2], sign: f64, extra: f64| {
            [(&self.rows, extra), (&self.impulse, 0.)].map(|(rows, extra)| {
                let row = rows.across(ends);
                Sized::new(sign, row, rows.size(VOLTAGE, &row), extra)
            })
        };
        let through = |lane: usize, sign: f64, extra: f64| {
            [(&self.rows, extra), (&self.impulse, 0.)].map(|(rows, extra)| {
                let row = rows.through(lane);
                Sized::new(sign, row, rows.size(CURRENT, &row), extra)
            })
        };
        let mut push = |[output, impulse]: [Sized<STATES>; 2], change: Change| {
            out.push(Guard {
                output,
                impulse,
                change,
            });
        };
        for (k, (d, lane)) in net.diodes.iter().zip(&self.lanes.diodes).enumerate() {
            match lane {
                Some(lane) => push(through(*lane, -1., 0.), Change::Diode(k, false)),
                None => push(
                    across(d.ends, 1., -d.value.drop.into_base()),
                    Change::Diode(k, true),
                ),
            }
        }
        for (k, (s, &state)) in net.switches.iter().zip(&conduction.switches).enumerate() {
            let Some(limit) = s.value.limit.map(ElectricCurrent::into_base) else {
                continue;
            };
            let knee = limit * s.value.on.into_base();
            match (state, self.lanes.switches[k]) {
                (_, Some(lane)) => {
                    let change = |state| Change::Switch(k, state);
                    push(through(lane, 1., -limit), change(SwitchState::Forward));
                    push(through(lane, -1., -limit), change(SwitchState::Reverse));
                }
                (SwitchState::Forward, _) => push(
                    across(s.ends, -1., knee),
                    Change::Switch(k, SwitchState::Closed),
                ),
                (SwitchState::Reverse, _) => push(
                    across(s.ends, 1., knee),
                    Change::Switch(k, SwitchState::Closed),
                ),
                _ => {}
            }
        }
        out
    }
}
