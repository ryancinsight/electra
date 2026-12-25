//! Trapezoidal companion system assembly for the transient solver.

use crate::{Circuit, Element, Part, device::Controlled, netlist::waveform::Defaults};
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Method {
    Trapezoidal,
    BackwardEuler,
}

#[derive(Clone, Copy)]
pub(super) struct Step {
    pub(super) h: f64,
    pub(super) method: Method,
}

impl Step {
    fn scale(self) -> f64 {
        match self.method {
            Method::Trapezoidal => 2. / self.h,
            Method::BackwardEuler => 1. / self.h,
        }
    }
}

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
/// `Some(step)` for the companion system at `(h, method)`.
pub(super) fn assemble(circuit: &Circuit, system: &System, step: Option<Step>) -> Vec<Vec<f64>> {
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
                if let Some(step) = step {
                    conductance(&mut a, x, y, step.scale() * farads.into_base());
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
                if let (Element::Inductor { henries }, Some(step)) = (&part.element, step) {
                    a[row][row] -= step.scale() * henries.into_base();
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
    step: Option<Step>,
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
                rhs[system.branch(index)] = source(circuit, part, t, defaults);
            }
            Element::Current { .. } => {
                let current = source(circuit, part, t, defaults);
                inject(&mut rhs, x, y, current);
            }
            Element::Capacitor { farads } => {
                if let Some(step) = step {
                    let state = states[index];
                    let g = step.scale() * farads.into_base();
                    let history = match step.method {
                        Method::Trapezoidal => g * state.volts + state.amperes,
                        Method::BackwardEuler => g * state.volts,
                    };
                    // i_next = g·v_next − history, so the Norton source
                    // in parallel with the companion conductance carries
                    // −history from the first terminal to the second.
                    inject(&mut rhs, x, y, -history);
                }
            }
            Element::Inductor { henries } => {
                if let Some(step) = step {
                    let state = states[index];
                    let r = step.scale() * henries.into_base();
                    rhs[system.branch(index)] = match step.method {
                        Method::Trapezoidal => -(r * state.amperes + state.volts),
                        Method::BackwardEuler => -(r * state.amperes),
                    };
                }
            }
            _ => {}
        }
    }
    rhs
}

/// Physical KCL current residual and branch-voltage residual for a solved vector `x`.
/// Returns `(max_kcl, max_branch, passed)` where `passed` checks against MNA physical tolerances.
#[allow(clippy::too_many_arguments)]
pub(super) fn residual(
    circuit: &Circuit,
    system: &System,
    step: Option<Step>,
    t: f64,
    states: &[State],
    defaults: Defaults,
    x: &[f64],
    i_abs: f64,
    v_abs: f64,
    rel: f64,
) -> (f64, f64, bool) {
    let nodes = system.nodes;
    let mut kcl = vec![0.; nodes];
    let mut incident = vec![0.; nodes];
    let mut add_node = |n: usize, current: f64| {
        if let Some(i) = node(n) {
            kcl[i] += current;
            incident[i] += current.abs();
        }
    };
    let v_at = |n: usize| -> f64 { node(n).map_or(0., |i| x[i]) };
    let mut max_v = 0_f64;
    let mut ok = true;

    for (index, part) in circuit.parts.iter().enumerate() {
        let (p, n) = (part.positive, part.negative);
        let dv = v_at(p) - v_at(n);
        match part.element {
            Element::Resistor { branch } => {
                let i = dv * circuit.branches[branch].conductance.into_base();
                add_node(p, i);
                add_node(n, -i);
            }
            Element::Capacitor { farads } => {
                if let Some(step) = step {
                    let g = step.scale() * farads.into_base();
                    let state = states[index];
                    let history = match step.method {
                        Method::Trapezoidal => g * state.volts + state.amperes,
                        Method::BackwardEuler => g * state.volts,
                    };
                    let i = g * dv - history;
                    add_node(p, i);
                    add_node(n, -i);
                }
            }
            Element::Current { .. } => {
                let i = source(circuit, part, t, defaults);
                add_node(p, i);
                add_node(n, -i);
            }
            Element::Voltage { .. } => {
                let i_b = x[system.branch(index)];
                add_node(p, i_b);
                add_node(n, -i_b);
                let target = source(circuit, part, t, defaults);
                let err = (dv - target).abs();
                let scale = v_at(p).abs() + v_at(n).abs() + target.abs();
                max_v = max_v.max(err);
                if err > v_abs + rel * scale {
                    ok = false;
                }
            }
            Element::Inductor { henries } => {
                let i_b = x[system.branch(index)];
                add_node(p, i_b);
                add_node(n, -i_b);
                let (target, scale_extra) = if let Some(step) = step {
                    let state = states[index];
                    let r = step.scale() * henries.into_base();
                    let t_val = match step.method {
                        Method::Trapezoidal => r * (i_b - state.amperes) - state.volts,
                        Method::BackwardEuler => r * (i_b - state.amperes),
                    };
                    (
                        t_val,
                        r * (i_b.abs() + state.amperes.abs()) + state.volts.abs(),
                    )
                } else {
                    (0., 0.)
                };
                let err = (dv - target).abs();
                let scale = v_at(p).abs() + v_at(n).abs() + scale_extra;
                max_v = max_v.max(err);
                if err > v_abs + rel * scale {
                    ok = false;
                }
            }
            Element::Controlled(law) => match circuit.controlled[law] {
                Controlled::VoltageGain([c, d], gain) => {
                    let i_b = x[system.branch(index)];
                    add_node(p, i_b);
                    add_node(n, -i_b);
                    let target = gain.into_base() * (v_at(c) - v_at(d));
                    let err = (dv - target).abs();
                    let scale = v_at(p).abs() + v_at(n).abs() + target.abs();
                    max_v = max_v.max(err);
                    if err > v_abs + rel * scale {
                        ok = false;
                    }
                }
                Controlled::Transresistance(src, ohms) => {
                    let i_b = x[system.branch(index)];
                    add_node(p, i_b);
                    add_node(n, -i_b);
                    let target = ohms.into_base() * x[nodes + src];
                    let err = (dv - target).abs();
                    let scale = v_at(p).abs() + v_at(n).abs() + target.abs();
                    max_v = max_v.max(err);
                    if err > v_abs + rel * scale {
                        ok = false;
                    }
                }
                Controlled::Transconductance([c, d], g) => {
                    let i = g.into_base() * (v_at(c) - v_at(d));
                    add_node(p, i);
                    add_node(n, -i);
                }
                Controlled::CurrentGain(src, gain) => {
                    let i = gain.into_base() * x[nodes + src];
                    add_node(p, i);
                    add_node(n, -i);
                }
            },
        }
    }

    let mut max_i = 0_f64;
    for (r, inc) in kcl.into_iter().zip(incident) {
        let r = r.abs();
        max_i = max_i.max(r);
        if r > i_abs + rel * inc {
            ok = false;
        }
    }
    (max_i, max_v, ok)
}

/// A source's value at time `t`: its waveform when it carries one, its
/// DC value otherwise.
pub(super) fn source(circuit: &Circuit, part: &Part, t: f64, defaults: Defaults) -> f64 {
    if let Some(waveform) = part.waveform {
        return circuit.waveforms[waveform].at(t, defaults);
    }
    match part.element {
        Element::Voltage { volts } => volts.into_base(),
        Element::Current { amperes } => amperes.into_base(),
        _ => 0.,
    }
}
