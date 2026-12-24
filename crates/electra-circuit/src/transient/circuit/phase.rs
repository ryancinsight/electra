//! State equations and outputs of one conduction pattern.
use super::{
    CircuitError, Conduction, Element, Node, SwitchedCircuit,
    dense::Factor,
    netlist::{Groups, Link},
    run::SwitchState,
};
use crate::{ElectricCurrent, transient::LinearMode};
use aequitas::{Quantity, systems::si::dimensions, systems::si::quantities::Energy};
use std::marker::PhantomData;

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
    pub fn at(&self, state: &[f64; STATES]) -> Quantity<f64, D> {
        Quantity::from_base(value(&self.weight, self.offset, state))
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

/// Rows of unknowns as functions of the state: `weight . x + offset`.
struct Rows<const N: usize> {
    weight: Vec<[f64; N]>,
    offset: Vec<[f64; 1]>,
    /// Largest weight of each state, and largest offset, among the node voltages.
    largest: ([f64; N], f64),
}
/// Rounding level of a solved voltage relative to the largest one.
const RESIDUE: f64 = 256. * f64::EPSILON;
impl<const N: usize> Rows<N> {
    fn zero(n: usize) -> Self {
        Self {
            weight: vec![[0.; N]; n],
            offset: vec![[0.]; n],
            largest: ([0.; N], 0.),
        }
    }
    fn solve(mut self, factor: &Factor, nodes: usize) -> Self {
        factor.solve(&mut self.weight);
        factor.solve(&mut self.offset);
        for (weight, offset) in self.weight.iter().zip(&self.offset).take(nodes) {
            for (largest, w) in self.largest.0.iter_mut().zip(weight) {
                *largest = largest.max(w.abs());
            }
            self.largest.1 = self.largest.1.max(offset[0].abs());
        }
        self
    }
    /// Size of the voltages that a difference between two nodes comes from. It
    /// sets the rounding error of the difference.
    fn size(&self, scale: f64, extra: f64) -> ([f64; N], f64) {
        let scale = scale.abs();
        (
            self.largest.0.map(|v| v * scale),
            self.largest.1 * scale + extra.abs(),
        )
    }
    /// `scale * (row a - row b) + extra`; the reference node has no row.
    fn across(&self, [a, b]: [usize; 2], scale: f64, extra: f64) -> ([f64; N], f64) {
        let row = |n: usize| match n.checked_sub(1) {
            Some(n) => (self.weight[n], self.offset[n][0]),
            None => ([0.; N], 0.),
        };
        let ((wa, oa), (wb, ob)) = (row(a), row(b));
        // A state that does not act on the difference has a weight of zero, not
        // the rounding residue of the solution.
        let clean = |v: f64, largest: f64| if v.abs() <= RESIDUE * largest { 0. } else { v };
        (
            std::array::from_fn(|k| scale * clean(wa[k] - wb[k], self.largest.0[k])),
            scale * clean(oa - ob, self.largest.1) + extra,
        )
    }
}

/// A condition `weight . x + offset <= 0` that holds the present conduction, and
/// the change that follows when it fails.
pub(super) struct Guard<const N: usize> {
    pub(super) weight: [f64; N],
    pub(super) offset: f64,
    /// Sizes of the terms behind `weight` and `offset`.
    pub(super) size: ([f64; N], f64),
    /// The same output of the voltage impulse that an interrupted inductor current makes.
    pub(super) impulse: ([f64; N], f64),
    pub(super) impulse_size: ([f64; N], f64),
    pub(super) change: Change,
}
#[derive(Clone, Copy)]
pub(super) enum Change {
    Diode(usize, bool),
    Switch(usize, SwitchState),
}

/// The circuit in one conduction pattern: exact state equations and typed outputs.
pub struct Phase<'a, const STATES: usize> {
    circuit: &'a SwitchedCircuit<STATES>,
    conduction: Conduction,
    mode: LinearMode<STATES>,
    /// Node voltages, source currents, capacitor-tree currents and inductor voltages over L.
    rows: Rows<STATES>,
    impulse: Rows<STATES>,
    /// Current that leaves each group of nodes held only by inductors. It must be zero.
    pub(super) excess: Vec<([f64; STATES], f64)>,
    /// Conductively joined group of each node, and whether anything holds its level.
    group: Vec<usize>,
    held: Vec<bool>,
}

impl<const STATES: usize> SwitchedCircuit<STATES> {
    /// State equations for a conduction pattern. [`Self::gates`] builds the
    /// pattern; its diodes block and its closed switches are ohmic.
    pub fn phase(&self, conduction: &Conduction) -> Result<Phase<'_, STATES>, CircuitError> {
        let net = &self.parts;
        if conduction.switches.len() != net.switches.len()
            || conduction.diodes.len() != net.diodes.len()
        {
            return Err(CircuitError::Connection);
        }
        let (nodes, sources, caps) = (net.nodes, net.voltages.len(), self.tree.len());
        let size = nodes + sources + caps + net.inductors.len();
        let mut a = vec![0.; size * size];
        let mut rows = Rows::<STATES>::zero(size);
        let mut add = |row: usize, column: usize, value: f64| a[row * size + column] += value;
        let mut groups = Groups::new(nodes + 1);
        // Constant current that a part drives out of its first node.
        let mut steady: Vec<Link<f64>> = net
            .currents
            .iter()
            .map(|s| Link {
                ends: s.ends,
                value: s.value.into_base(),
            })
            .collect();
        let mut conductive = |ends: [usize; 2], g: f64, bias: f64| {
            groups.join(ends);
            for (this, other, sign) in [(ends[0], ends[1], 1.), (ends[1], ends[0], -1.)] {
                if this > 0 {
                    add(this - 1, this - 1, g);
                    if other > 0 {
                        add(this - 1, other - 1, -g);
                    }
                    rows.offset[this - 1][0] += sign * g * bias;
                }
            }
        };
        for r in &net.resistors {
            conductive(r.ends, r.value.into_base(), 0.);
        }
        for (s, state) in net.switches.iter().zip(&conduction.switches) {
            let limit = s.value.limit.map_or(f64::INFINITY, |i| i.into_base());
            match state {
                SwitchState::Open => {}
                SwitchState::Closed => conductive(s.ends, s.value.on.into_base().recip(), 0.),
                SwitchState::Forward | SwitchState::Reverse if limit.is_infinite() => {
                    return Err(CircuitError::Conduction);
                }
                SwitchState::Forward => steady.push(Link {
                    ends: s.ends,
                    value: limit,
                }),
                SwitchState::Reverse => steady.push(Link {
                    ends: s.ends,
                    value: -limit,
                }),
            }
        }
        for (d, &on) in net.diodes.iter().zip(&conduction.diodes) {
            if on {
                conductive(
                    d.ends,
                    d.value.on.into_base().recip(),
                    d.value.drop.into_base(),
                );
            }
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
        let coil = nodes + sources + caps;
        for (k, l) in net.inductors.iter().enumerate() {
            for (node, sign) in l.ends.into_iter().zip([1., -1.]) {
                if node > 0 {
                    add(coil + k, node - 1, sign);
                    rows.weight[node - 1][caps + k] -= sign;
                }
            }
            for j in 0..net.inductors.len() {
                add(coil + k, coil + j, -self.metric.store[caps + k][caps + j]);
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
        let held: Vec<bool> = (0..=nodes).map(|n| groups.of(n) == 0).collect();
        let mut impulse = Rows::<STATES>::zero(size);
        let mut excess = Vec::new();
        for root in (1..=nodes).filter(|&n| group[n] == n) {
            let mut out = ([0.; STATES], 0.);
            let crossing = |ends: [usize; 2]| {
                f64::from(u8::from(group[ends[0]] == root))
                    - f64::from(u8::from(group[ends[1]] == root))
            };
            let row = root - 1;
            a[row * size..(row + 1) * size].fill(0.);
            for (k, l) in net.inductors.iter().enumerate() {
                out.0[caps + k] = crossing(l.ends);
                a[row * size + coil + k] = out.0[caps + k];
            }
            out.1 = steady.iter().map(|s| crossing(s.ends) * s.value).sum();
            if !held[root] && groups.of(root) == root {
                // Nothing reaches the reference. Read the levels from this node.
                a[row * size..(row + 1) * size].fill(0.);
                a[row * size + row] = 1.;
            }
            rows.weight[row] = [0.; STATES];
            rows.offset[row] = [0.];
            impulse.weight[row] = out.0.map(|v| -v);
            impulse.offset[row] = [-out.1];
            excess.push(out);
        }
        let factor = Factor::new(a, size).ok_or(CircuitError::Floating)?;
        let rows = rows.solve(&factor, nodes);
        let impulse = if excess.is_empty() {
            impulse
        } else {
            impulse.solve(&factor, nodes)
        };
        // Capacitor voltages follow the tree currents, inductor currents the last rows.
        let mut slope = vec![[0.; STATES]; caps];
        let mut drive = vec![[0.; 1]; caps];
        for k in 0..caps {
            slope[k] = rows.weight[nodes + sources + k];
            drive[k] = rows.offset[nodes + sources + k];
        }
        self.charge.solve(&mut slope);
        self.charge.solve(&mut drive);
        let state = std::array::from_fn(|i| {
            if i < caps {
                slope[i]
            } else {
                rows.weight[coil + i - caps]
            }
        });
        let constant = std::array::from_fn(|i| {
            if i < caps {
                drive[i][0]
            } else {
                rows.offset[coil + i - caps][0]
            }
        });
        Ok(Phase {
            circuit: self,
            conduction: conduction.clone(),
            mode: LinearMode::new(state, constant)?,
            rows,
            impulse,
            excess,
            group,
            held,
        })
    }
}

impl<const STATES: usize> Phase<'_, STATES> {
    /// Exact state equations of the phase.
    pub fn mode(&self) -> &LinearMode<STATES> {
        &self.mode
    }

    /// Conducting diodes and switch states.
    pub fn conduction(&self) -> &Conduction {
        &self.conduction
    }

    /// Voltage of `from` above `to`. Two nodes that nothing joins in this phase
    /// have no defined difference and return [`CircuitError::Floating`].
    pub fn voltage(&self, from: Node, to: Node) -> Result<VoltageOutput<STATES>, CircuitError> {
        let count = self.group.len();
        if from.0 >= count || to.0 >= count {
            return Err(CircuitError::Connection);
        }
        if self.group[from.0] != self.group[to.0] && !(self.held[from.0] && self.held[to.0]) {
            return Err(CircuitError::Floating);
        }
        let (weight, offset) = self.rows.across([from.0, to.0], 1., 0.);
        Ok(Output::new(weight, offset))
    }

    /// Current through a part, positive from its first node to its second.
    pub fn current(&self, part: impl Into<Element>) -> Result<CurrentOutput<STATES>, CircuitError> {
        let net = &self.circuit.parts;
        let part = part.into();
        let missing = CircuitError::Connection;
        let steady = |i: ElectricCurrent| Output::new([0.; STATES], i.into_base());
        Ok(match part {
            Element::Resistor(r) => {
                let r = net.resistors.get(r.0).ok_or(missing)?;
                self.conduct(r.ends, r.value.into_base(), 0.)
            }
            Element::Capacitor(c) => {
                let value = net.capacitors.get(c.0).ok_or(missing)?.value.into_base();
                let (a, b) = self.mode.equations();
                let path = self.circuit.paths[c.0];
                let weight = std::array::from_fn(|j| {
                    value * (0..STATES).map(|i| path[i] * a[i][j]).sum::<f64>()
                });
                Output::new(weight, value * crate::transient::switched::dot(&path, &b))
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
                Output::new(self.rows.weight[row], self.rows.offset[row][0])
            }
            Element::CurrentSource(i) => steady(net.currents.get(i.0).ok_or(missing)?.value),
            Element::Switch(s) => {
                let switch = net.switches.get(s.0).ok_or(missing)?;
                let limit = switch.value.limit.unwrap_or_default();
                match self.conduction.switches[s.0] {
                    SwitchState::Open => steady(ElectricCurrent::default()),
                    SwitchState::Closed => {
                        self.conduct(switch.ends, switch.value.on.into_base().recip(), 0.)
                    }
                    SwitchState::Forward => steady(limit),
                    SwitchState::Reverse => steady(-limit),
                }
            }
            Element::Diode(d) => {
                let diode = net.diodes.get(d.0).ok_or(missing)?;
                if self.conduction.diodes[d.0] {
                    let g = diode.value.on.into_base().recip();
                    self.conduct(diode.ends, g, -g * diode.value.drop.into_base())
                } else {
                    steady(ElectricCurrent::default())
                }
            }
        })
    }

    fn conduct(&self, ends: [usize; 2], g: f64, extra: f64) -> CurrentOutput<STATES> {
        let (weight, offset) = self.rows.across(ends, g, extra);
        Output::new(weight, offset)
    }

    /// Energy that a part takes up during `dt`, starting from `state`. It is
    /// negative for a source that delivers. Capacitors and inductors return the
    /// change of their own stored energy; the energy of coupled windings is
    /// shared, so sum it over the set.
    pub fn energy(
        &self,
        part: impl Into<Element>,
        state: &[f64; STATES],
        dt: crate::transient::Time,
    ) -> Result<Energy, CircuitError> {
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
        let flux = |ends: [usize; 2]| {
            let (weight, offset) = self.rows.across(ends, 1., 0.);
            self.mode.integral(state, &weight, offset, dt)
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
                let end = self.mode.over(dt)?.apply(state)?;
                let v = |x: &[f64; STATES]| value(&self.circuit.paths[c.0], 0., x);
                let (first, last) = (v(state), v(&end));
                0.5 * net.capacitors[c.0].value.into_base() * (last - first) * (last + first)
            }
            Element::Inductor(l) => {
                let end = self.mode.over(dt)?.apply(state)?;
                let row = self.circuit.tree.len() + l.0;
                // Its own terminal: half of the mutual terms belongs to each winding.
                let own = |x: &[f64; STATES]| {
                    0.5 * x[row] * value(&self.circuit.metric.store[row], 0., x)
                };
                own(&end) - own(state)
            }
        };
        Ok(Energy::from_base(joules))
    }

    /// Conditions of every diode and closed current-limited switch, in a fixed order.
    pub(super) fn guards(&self) -> Vec<Guard<STATES>> {
        let net = &self.circuit.parts;
        let mut out = Vec::new();
        let mut push = |ends: [usize; 2], scale: f64, extra: f64, change: Change| {
            let (weight, offset) = self.rows.across(ends, scale, extra);
            out.push(Guard {
                weight,
                offset,
                size: self.rows.size(scale, extra),
                impulse: self.impulse.across(ends, scale, 0.),
                impulse_size: self.impulse.size(scale, 0.),
                change,
            });
        };
        for (k, (d, &on)) in net.diodes.iter().zip(&self.conduction.diodes).enumerate() {
            let (drop, g) = (d.value.drop.into_base(), d.value.on.into_base().recip());
            if on {
                push(d.ends, -g, g * drop, Change::Diode(k, false));
            } else {
                push(d.ends, 1., -drop, Change::Diode(k, true));
            }
        }
        for (k, (s, &state)) in net
            .switches
            .iter()
            .zip(&self.conduction.switches)
            .enumerate()
        {
            let Some(limit) = s.value.limit.map(ElectricCurrent::into_base) else {
                continue;
            };
            let on = s.value.on.into_base();
            match state {
                SwitchState::Open => {}
                SwitchState::Closed => {
                    let g = on.recip();
                    push(s.ends, g, -limit, Change::Switch(k, SwitchState::Forward));
                    push(s.ends, -g, -limit, Change::Switch(k, SwitchState::Reverse));
                }
                SwitchState::Forward => push(
                    s.ends,
                    -1.,
                    limit * on,
                    Change::Switch(k, SwitchState::Closed),
                ),
                SwitchState::Reverse => push(
                    s.ends,
                    1.,
                    limit * on,
                    Change::Switch(k, SwitchState::Closed),
                ),
            }
        }
        out
    }

    /// Change of the inductor currents that restores the current balance.
    pub(super) fn correction(&self, state: &[f64; STATES]) -> [f64; STATES] {
        let (net, caps) = (&self.circuit.parts, self.circuit.tree.len());
        let first = net.nodes + net.voltages.len();
        std::array::from_fn(|i| {
            if i < caps || self.excess.is_empty() {
                0.
            } else {
                value(
                    &self.impulse.weight[first + i],
                    self.impulse.offset[first + i][0],
                    state,
                )
            }
        })
    }
}
