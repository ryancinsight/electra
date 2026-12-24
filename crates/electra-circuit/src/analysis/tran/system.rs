//! The companion system: layout, constant-matrix assembly and
//! per-step excitation for the transient solver.

use crate::{Circuit, Element, Part, device::Controlled, netlist::waveform::Defaults};
use std::collections::HashMap;

/// Companion state of one part: the voltage across it and the current
/// through it at the previous step. Only reactive parts use theirs.
#[derive(Clone, Copy, Default)]
pub(super) struct State {
    pub(super) volts: f64,
    pub(super) amperes: f64,
}

pub(super) fn node(node: usize) -> Option<usize> {
    (node != 0).then(|| node - 1)
}

pub(super) struct System {
    /// Branch (voltage-defined) part indices, in deck order.
    pub(super) branches: Vec<usize>,
    pub(super) slot: HashMap<usize, usize>,
    pub(super) nodes: usize,
}

impl System {
    pub(super) fn new(circuit: &Circuit) -> Self {
        let branches: Vec<usize> = circuit
            .parts
            .iter()
            .enumerate()
            .filter(|(_, part)| circuit.voltage_output(part))
            .map(|(index, _)| index)
            .collect();
        let slot = branches
            .iter()
            .enumerate()
            .map(|(slot, &part)| (part, slot))
            .collect();
        Self {
            branches,
            slot,
            nodes: circuit.names.len() - 1,
        }
    }

    pub(super) fn dim(&self) -> usize {
        self.nodes + self.branches.len()
    }

    pub(super) fn branch(&self, part: usize) -> usize {
        self.nodes + self.slot[&part]
    }
}

/// Assemble the constant system matrix. `step` is `None` for the DC
/// initial system (capacitors open, inductors ideal shorts) and
/// `Some(h)` for the trapezoidal companion system at step `h`.
pub(super) fn assemble(circuit: &Circuit, system: &System, step: Option<f64>) -> Vec<Vec<f64>> {
    let mut a = vec![vec![0.; system.dim()]; system.dim()];
    let conductance = |a: &mut Vec<Vec<f64>>, x: usize, y: usize, g: f64| {
        if let Some(i) = node(x) {
            a[i][i] += g;
            if let Some(j) = node(y) {
                a[i][j] -= g;
            }
        }
        if let Some(j) = node(y) {
            a[j][j] += g;
            if let Some(i) = node(x) {
                a[j][i] -= g;
            }
        }
    };
    for (index, part) in circuit.parts.iter().enumerate() {
        let (x, y) = (part.positive, part.negative);
        match part.element {
            Element::Resistor { branch } => {
                let g = circuit.branches[branch].conductance.into_base();
                conductance(&mut a, x, y, g);
            }
            Element::Capacitor { farads } => {
                if let Some(h) = step {
                    conductance(&mut a, x, y, 2. * farads.into_base() / h);
                }
            }
            Element::Voltage { .. } | Element::Inductor { .. } => {
                let row = system.branch(index);
                if let Some(i) = node(x) {
                    a[row][i] += 1.;
                    a[i][row] += 1.;
                }
                if let Some(j) = node(y) {
                    a[row][j] -= 1.;
                    a[j][row] -= 1.;
                }
                if let (Element::Inductor { henries }, Some(h)) = (&part.element, step) {
                    a[row][row] -= 2. * henries.into_base() / h;
                }
            }
            Element::Current { .. } => {}
            Element::Controlled(law) => {
                let law = circuit.controlled[law];
                match law {
                    Controlled::VoltageGain([c, d], gain) => {
                        let row = system.branch(index);
                        if let Some(i) = node(x) {
                            a[row][i] += 1.;
                            a[i][row] += 1.;
                        }
                        if let Some(j) = node(y) {
                            a[row][j] -= 1.;
                            a[j][row] -= 1.;
                        }
                        if let Some(i) = node(c) {
                            a[row][i] -= gain.into_base();
                        }
                        if let Some(j) = node(d) {
                            a[row][j] += gain.into_base();
                        }
                    }
                    Controlled::Transresistance(source, ohms) => {
                        let row = system.branch(index);
                        if let Some(i) = node(x) {
                            a[row][i] += 1.;
                            a[i][row] += 1.;
                        }
                        if let Some(j) = node(y) {
                            a[row][j] -= 1.;
                            a[j][row] -= 1.;
                        }
                        a[row][system.nodes + source] -= ohms.into_base();
                    }
                    Controlled::Transconductance([c, d], siemens) => {
                        let g = siemens.into_base();
                        if let Some(i) = node(x) {
                            if let Some(k) = node(c) {
                                a[i][k] += g;
                            }
                            if let Some(k) = node(d) {
                                a[i][k] -= g;
                            }
                        }
                        if let Some(j) = node(y) {
                            if let Some(k) = node(c) {
                                a[j][k] -= g;
                            }
                            if let Some(k) = node(d) {
                                a[j][k] += g;
                            }
                        }
                    }
                    Controlled::CurrentGain(source, gain) => {
                        let column = system.nodes + source;
                        if let Some(i) = node(x) {
                            a[i][column] += gain.into_base();
                        }
                        if let Some(j) = node(y) {
                            a[j][column] -= gain.into_base();
                        }
                    }
                }
            }
        }
    }
    a
}

/// The right-hand side at time `t`: independent sources at their value
/// at `t`, plus companion history terms in a stepped system.
pub(super) fn excite(
    circuit: &Circuit,
    system: &System,
    step: Option<f64>,
    t: f64,
    states: &[State],
    defaults: Defaults,
) -> Vec<f64> {
    let mut rhs = vec![0.; system.dim()];
    let inject = |rhs: &mut Vec<f64>, x: usize, y: usize, current: f64| {
        if let Some(i) = node(x) {
            rhs[i] -= current;
        }
        if let Some(j) = node(y) {
            rhs[j] += current;
        }
    };
    for (index, part) in circuit.parts.iter().enumerate() {
        let (x, y) = (part.positive, part.negative);
        match part.element {
            Element::Voltage { .. } => {
                rhs[system.branch(index)] = source(part, t, defaults);
            }
            Element::Current { .. } => {
                let current = source(part, t, defaults);
                inject(&mut rhs, x, y, current);
            }
            Element::Capacitor { farads } => {
                if let Some(h) = step {
                    let state = states[index];
                    let history = 2. * farads.into_base() / h * state.volts + state.amperes;
                    // i_next = g·v_next − history, so the Norton source
                    // in parallel with the companion conductance carries
                    // −history from the first terminal to the second.
                    inject(&mut rhs, x, y, -history);
                }
            }
            Element::Inductor { henries } => {
                if let Some(h) = step {
                    let state = states[index];
                    rhs[system.branch(index)] =
                        -(2. * henries.into_base() / h * state.amperes + state.volts);
                }
            }
            _ => {}
        }
    }
    rhs
}

/// A source's value at time `t`: its waveform when it carries one, its
/// DC value otherwise.
pub(super) fn source(part: &Part, t: f64, defaults: Defaults) -> f64 {
    if let Some(waveform) = &part.waveform {
        return waveform.at(t, defaults);
    }
    match part.element {
        Element::Voltage { volts } => volts.into_base(),
        Element::Current { amperes } => amperes.into_base(),
        _ => 0.,
    }
}
