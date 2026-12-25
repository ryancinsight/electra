//! Nonlinear companion transient simulation (Backward Euler and Trapezoidal)
//! reusing [`direct::sparse::Pattern`] and [`direct::sparse::Replay`].
use super::device::Model;
use super::{MnaError, MnaOptions, NewtonOptions, NonlinearCircuit, NonlinearError};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::analysis::tran::{TranError, TranSample, TranSpec, Transient, collect_breakpoints};
use crate::device::Controlled;
use crate::netlist::waveform::Defaults;
use crate::{
    Circuit, ElectricConductance, ElectricCurrent, ElectricPotential, Element, Part, constraints,
};
use aequitas::systems::si::quantities::Time;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Method {
    Trapezoidal,
    BackwardEuler,
}

#[derive(Clone, Copy)]
struct Step {
    h: f64,
    method: Method,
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
struct BranchState {
    volts: f64,
    amperes: f64,
}

#[derive(Clone, Copy, Default)]
struct CapChargeState {
    charge: f64,
    current: f64,
}

#[derive(Clone, Copy, Default)]
struct BipolarChargeState {
    emitter: CapChargeState,
    collector: CapChargeState,
    outer: CapChargeState,
}

#[derive(Clone, Copy, Default)]
struct PowerMosfetChargeState {
    gate_source: CapChargeState,
    gate_drain: CapChargeState,
    drain_source: CapChargeState,
}

struct SplitDiode {
    index: usize,
    anode: usize,
    junction: usize,
    cathode: usize,
    g_series: f64,
}

fn power_of_two(size: f64) -> f64 {
    if size.is_normal() {
        f64::from_bits(size.to_bits() & f64::INFINITY.to_bits())
    } else if size > 0. {
        size
    } else {
        1.
    }
}

fn drop_of(x: &[f64], a: usize, b: usize) -> f64 {
    let va = if a == 0 { 0. } else { x[a] };
    let vb = if b == 0 { 0. } else { x[b] };
    va - vb
}

fn source_at(circuit: &Circuit, part: &Part, t: f64, defaults: Defaults) -> f64 {
    if let Some(wf) = part.waveform {
        return circuit.waveforms[wf].at(t, defaults);
    }
    match part.element {
        Element::Voltage { volts } => volts.into_base(),
        Element::Current { amperes } => amperes.into_base(),
        _ => 0.,
    }
}

/// Evaluate bare junction `(current, conductance, charge, capacitance)` for a split `DiodeModel`.
fn split_diode_eval(model: &crate::semiconductor::DiodeModel, v_j: f64) -> Option<[f64; 4]> {
    let rs = model.series().into_base();
    let mut v_term = model.terminal(v_j)?;
    // Refine v_term so model.junction_voltage(v_term) == v_j accurately even at very low currents.
    for _ in 0..3 {
        let j_got = model
            .junction_voltage(ElectricPotential::from_base(v_term))?
            .into_base();
        let err = j_got - v_j;
        if err.abs() <= 1e-14 * (1. + v_j.abs()) {
            break;
        }
        v_term -= err;
    }
    let pt = model.at(ElectricPotential::from_base(v_term))?;
    let i_j = pt.current.into_base();
    let g_eff = pt.conductance.into_base();
    let denom = 1. - rs * g_eff;
    let g_j = if denom > 1e-10 {
        g_eff / denom
    } else {
        1e10 / rs.max(1e-18)
    };
    let q = model.charge(ElectricPotential::from_base(v_j))?;
    Some([i_j, g_j, q.charge.into_base(), q.capacitance.into_base()])
}

struct Solver<'c, 'm> {
    net: &'c NonlinearCircuit<'m>,
    defaults: Defaults,
    limits: MnaOptions,
    leakage: f64,
    circuit_nodes: usize,
    total_nodes: usize,
    branches: Vec<usize>,
    slot_of_part: HashMap<usize, usize>,
    split_diodes: Vec<SplitDiode>,
    is_split: Vec<bool>,
    units: Vec<f64>,
    matrix: Pattern,
    factor: Option<Replay>,
    x: Vec<f64>,
    part_states: Vec<BranchState>,
    diode_states: Vec<CapChargeState>,
    bipolar_states: Vec<BipolarChargeState>,
    power_mosfet_states: Vec<PowerMosfetChargeState>,
    worst_i: f64,
    worst_v: f64,
}

impl<'c, 'm> Solver<'c, 'm> {
    fn new(
        net: &'c NonlinearCircuit<'m>,
        spec: TranSpec,
        options: NewtonOptions,
    ) -> Result<Self, NonlinearError> {
        let limits = MnaOptions {
            current_absolute: options.current_absolute,
            voltage_absolute: options.voltage_absolute,
            relative: options.relative,
            max_iterations: options.max_iterations,
        };
        limits.validate()?;
        let leakage = options.leakage.into_base();
        if !(leakage.is_finite() && options.leakage >= ElectricConductance::default()) {
            return Err(MnaError::InvalidOptions.into());
        }
        let circuit = &net.circuit;
        if !circuit.requires_mna()
            && let Some(node) = constraints::floating_node(circuit, &net.paths())
        {
            return Err(NonlinearError::Floating(circuit.names.get(node).to_owned()));
        }
        let circuit_nodes = circuit.names.len();
        let branches: Vec<usize> = circuit
            .parts
            .iter()
            .enumerate()
            .filter(|(_, p)| circuit.voltage_output(p))
            .map(|(i, _)| i)
            .collect();
        let slot_of_part: HashMap<usize, usize> =
            branches.iter().enumerate().map(|(s, &p)| (p, s)).collect();

        // Split any DiodeModel that has both RS > 0 and nonzero stored charge.
        let mut next_node = circuit_nodes;
        let mut split_diodes = Vec::new();
        let mut is_split = vec![false; net.diodes.len()];
        for (i, d) in net.diodes.iter().enumerate() {
            let rs = d.model.series().into_base();
            if rs > 0. {
                let c0 = d
                    .model
                    .charge(ElectricPotential::from_base(0.))
                    .map_or(0., |q| q.capacitance.into_base());
                let c1 = d
                    .model
                    .charge(ElectricPotential::from_base(0.7))
                    .map_or(0., |q| q.capacitance.into_base());
                if c0 > 0. || c1 > 0. {
                    is_split[i] = true;
                    split_diodes.push(SplitDiode {
                        index: i,
                        anode: d.nodes[0],
                        junction: next_node,
                        cathode: d.nodes[1],
                        g_series: rs.recip(),
                    });
                    next_node += 1;
                }
            }
        }
        let total_nodes = next_node;
        let order = (total_nodes - 1) + branches.len();
        let x_len = total_nodes + branches.len();

        let spec_step = spec.step.into_base();
        let spec_stop = spec.stop.into_base();
        let spec_internal = spec.internal_step().into_base();
        let defaults = Defaults {
            edge: spec_step,
            span: spec_stop,
        };
        let ratio = spec_step / spec_internal;
        let per = (ratio - ratio * 1e-12).ceil().max(1.);
        let h_nom = spec_step / per;

        // Per-row power-of-two scaling so Pattern entries match O(1) for Markowitz pivoting.
        let mut units = vec![0_f64; total_nodes];
        let mut bumps = vec![1e-12_f64; total_nodes];
        for r in &circuit.branches {
            let g = r.conductance.into_base();
            for n in [r.from, r.to] {
                if n != 0 {
                    bumps[n] = bumps[n].max(g);
                }
            }
        }
        for p in &circuit.parts {
            if let Element::Capacitor { farads } = p.element {
                let g = 2. * farads.into_base() / h_nom;
                for n in [p.positive, p.negative] {
                    if n != 0 {
                        bumps[n] = bumps[n].max(g);
                    }
                }
            }
        }
        for sd in &split_diodes {
            for n in [sd.anode, sd.junction] {
                if n != 0 {
                    bumps[n] = bumps[n].max(sd.g_series);
                }
            }
        }
        for &part_idx in &branches {
            let p = &circuit.parts[part_idx];
            let s = bumps[p.positive].max(bumps[p.negative]).max(1e-3);
            for n in [p.positive, p.negative] {
                if n != 0 {
                    bumps[n] = bumps[n].max(s);
                }
            }
        }
        for n in 1..total_nodes {
            units[n] = power_of_two(bumps[n].max(1e-3));
        }

        let matrix = Pattern::new(order, |add| {
            Self::visit_pattern(
                net,
                total_nodes,
                &branches,
                &slot_of_part,
                &split_diodes,
                &is_split,
                add,
            );
        })?;

        Ok(Self {
            net,
            defaults,
            limits,
            leakage,
            circuit_nodes,
            total_nodes,
            branches,
            slot_of_part,
            split_diodes,
            is_split,
            units,
            matrix,
            factor: None,
            x: vec![0.; x_len],
            part_states: vec![BranchState::default(); circuit.parts.len()],
            diode_states: vec![CapChargeState::default(); net.diodes.len()],
            bipolar_states: vec![BipolarChargeState::default(); net.bipolars.len()],
            power_mosfet_states: vec![PowerMosfetChargeState::default(); net.power_mosfets.len()],
            worst_i: 0.,
            worst_v: 0.,
        })
    }

    fn visit_pattern(
        net: &NonlinearCircuit<'m>,
        total_nodes: usize,
        branches: &[usize],
        slot_of_part: &HashMap<usize, usize>,
        split_diodes: &[SplitDiode],
        is_split: &[bool],
        add: &mut dyn FnMut(usize, usize),
    ) {
        let circuit = &net.circuit;
        let nodes_m1 = total_nodes - 1;
        fn add_two(add: &mut dyn FnMut(usize, usize), a: usize, b: usize) {
            if a != 0 {
                add(a - 1, a - 1);
                if b != 0 {
                    add(a - 1, b - 1);
                }
            }
            if b != 0 {
                add(b - 1, b - 1);
                if a != 0 {
                    add(b - 1, a - 1);
                }
            }
        }
        fn add_quad(
            add: &mut dyn FnMut(usize, usize),
            from: usize,
            to: usize,
            cp: usize,
            cn: usize,
        ) {
            for r in [from, to] {
                if r == 0 {
                    continue;
                }
                for c in [cp, cn] {
                    if c != 0 {
                        add(r - 1, c - 1);
                    }
                }
            }
        }

        // Hold diagonals for continuation.
        for i in 0..nodes_m1 {
            add(i, i);
        }
        for (index, part) in circuit.parts.iter().enumerate() {
            let (p, n) = (part.positive, part.negative);
            match part.element {
                Element::Resistor { .. } | Element::Capacitor { .. } => add_two(add, p, n),
                Element::Voltage { .. } | Element::Inductor { .. } => {
                    let row = nodes_m1 + slot_of_part[&index];
                    if p != 0 {
                        add(row, p - 1);
                        add(p - 1, row);
                    }
                    if n != 0 {
                        add(row, n - 1);
                        add(n - 1, row);
                    }
                    if matches!(part.element, Element::Inductor { .. }) {
                        add(row, row);
                    }
                }
                Element::Current { .. } => {}
                Element::Controlled(law) => match circuit.controlled[law] {
                    Controlled::VoltageGain([c, d], _) => {
                        let row = nodes_m1 + slot_of_part[&index];
                        if p != 0 {
                            add(row, p - 1);
                            add(p - 1, row);
                        }
                        if n != 0 {
                            add(row, n - 1);
                            add(n - 1, row);
                        }
                        if c != 0 {
                            add(row, c - 1);
                        }
                        if d != 0 {
                            add(row, d - 1);
                        }
                    }
                    Controlled::Transresistance(src, _) => {
                        let row = nodes_m1 + slot_of_part[&index];
                        if p != 0 {
                            add(row, p - 1);
                            add(p - 1, row);
                        }
                        if n != 0 {
                            add(row, n - 1);
                            add(n - 1, row);
                        }
                        add(row, nodes_m1 + src);
                    }
                    Controlled::Transconductance([c, d], _) => add_quad(add, p, n, c, d),
                    Controlled::CurrentGain(src, _) => {
                        let col = nodes_m1 + src;
                        if p != 0 {
                            add(p - 1, col);
                        }
                        if n != 0 {
                            add(n - 1, col);
                        }
                    }
                },
            }
        }
        for sd in split_diodes {
            add_two(add, sd.anode, sd.junction);
            add_two(add, sd.junction, sd.cathode);
        }
        for (i, d) in net.diodes.iter().enumerate() {
            if !is_split[i] {
                add_two(add, d.nodes[0], d.nodes[1]);
            }
        }
        for bjt in &net.bipolars {
            for &r in &bjt.nodes {
                if r != 0 {
                    for &c in &bjt.nodes {
                        if c != 0 {
                            add(r - 1, c - 1);
                        }
                    }
                }
            }
        }
        for mos in &net.mosfets {
            for &r in &mos.nodes {
                if r != 0 {
                    for &c in &mos.nodes {
                        if c != 0 {
                            add(r - 1, c - 1);
                        }
                    }
                }
            }
        }
        for pm in &net.power_mosfets {
            for &r in &pm.nodes {
                if r != 0 {
                    for &c in &pm.nodes {
                        if c != 0 {
                            add(r - 1, c - 1);
                        }
                    }
                }
            }
        }
        let _ = branches;
    }

    /// Assemble residual and Jacobian matrix in exact `visit_pattern` order for candidate `x_cand`.
    /// Returns `(rhs, max_kcl_residual, max_branch_residual, accepted)` or `None` if evaluation fails.
    fn evaluate_and_stamp(
        &mut self,
        step: Option<Step>,
        t: f64,
        hold: f64,
        x_hold: &[f64],
        x_cand: &[f64],
    ) -> Option<(Vec<f64>, f64, f64, bool)> {
        let circuit = &self.net.circuit;
        let nodes_m1 = self.total_nodes - 1;
        let order = nodes_m1 + self.branches.len();
        let matrix = &mut self.matrix;
        matrix.clear();

        let mut kcl = vec![0_f64; self.total_nodes];
        let mut incident = vec![0_f64; self.total_nodes];
        let mut branch_err = vec![0_f64; self.branches.len()];
        let mut branch_scale = vec![0_f64; self.branches.len()];
        let mut add_kcl = |n: usize, i: f64| {
            if n != 0 {
                kcl[n] += i;
                incident[n] += i.abs();
            }
        };

        let stamp_two = |m: &mut Pattern, a: usize, b: usize, g: f64, units: &[f64]| {
            if a != 0 {
                let u = units[a];
                m.add(g / u);
                if b != 0 {
                    m.add(-g / u);
                }
            }
            if b != 0 {
                let u = units[b];
                m.add(g / u);
                if a != 0 {
                    m.add(-g / u);
                }
            }
        };
        let stamp_quad = |m: &mut Pattern,
                          from: usize,
                          to: usize,
                          cp: usize,
                          cn: usize,
                          g: f64,
                          units: &[f64]| {
            for (r, sr) in [(from, 1.), (to, -1.)] {
                if r == 0 {
                    continue;
                }
                let u = units[r];
                for (c, sc) in [(cp, 1.), (cn, -1.)] {
                    if c != 0 {
                        m.add(sr * sc * g / u);
                    }
                }
            }
        };

        // 1. Hold diagonals.
        for i in 1..self.total_nodes {
            matrix.add(hold);
            if hold != 0. {
                let i_hold = hold * self.units[i] * (x_cand[i] - x_hold[i]);
                add_kcl(i, i_hold);
            }
        }

        // 2. Linear parts.
        for (index, part) in circuit.parts.iter().enumerate() {
            let (p, n) = (part.positive, part.negative);
            let dv = drop_of(x_cand, p, n);
            match part.element {
                Element::Resistor { branch } => {
                    let g = circuit.branches[branch].conductance.into_base();
                    stamp_two(matrix, p, n, g, &self.units);
                    let i = g * dv;
                    add_kcl(p, i);
                    add_kcl(n, -i);
                }
                Element::Capacitor { farads } => {
                    let g = if let Some(step) = step {
                        step.scale() * farads.into_base()
                    } else {
                        0.
                    };
                    stamp_two(matrix, p, n, g, &self.units);
                    if let Some(step) = step {
                        let st = self.part_states[index];
                        let hist = match step.method {
                            Method::Trapezoidal => g * st.volts + st.amperes,
                            Method::BackwardEuler => g * st.volts,
                        };
                        let i = g * dv - hist;
                        add_kcl(p, i);
                        add_kcl(n, -i);
                    }
                }
                Element::Voltage { .. } => {
                    let slot = self.slot_of_part[&index];
                    let i_b = x_cand[self.total_nodes + slot];
                    if p != 0 {
                        matrix.add(1.);
                        matrix.add(1. / self.units[p]);
                    }
                    if n != 0 {
                        matrix.add(-1.);
                        matrix.add(-1. / self.units[n]);
                    }
                    add_kcl(p, i_b);
                    add_kcl(n, -i_b);
                    let target = source_at(circuit, part, t, self.defaults);
                    branch_err[slot] = dv - target;
                    let vp = if p == 0 { 0. } else { x_cand[p].abs() };
                    let vn = if n == 0 { 0. } else { x_cand[n].abs() };
                    branch_scale[slot] = vp + vn + target.abs();
                }
                Element::Inductor { henries } => {
                    let slot = self.slot_of_part[&index];
                    let i_b = x_cand[self.total_nodes + slot];
                    if p != 0 {
                        matrix.add(1.);
                        matrix.add(1. / self.units[p]);
                    }
                    if n != 0 {
                        matrix.add(-1.);
                        matrix.add(-1. / self.units[n]);
                    }
                    let (r, target, s_extra) = if let Some(step) = step {
                        let st = self.part_states[index];
                        let r = step.scale() * henries.into_base();
                        let rhs_val = match step.method {
                            Method::Trapezoidal => r * (i_b - st.amperes) - st.volts,
                            Method::BackwardEuler => r * (i_b - st.amperes),
                        };
                        (
                            r,
                            rhs_val,
                            r * (i_b.abs() + st.amperes.abs()) + st.volts.abs(),
                        )
                    } else {
                        (0., 0., 0.)
                    };
                    matrix.add(-r);
                    add_kcl(p, i_b);
                    add_kcl(n, -i_b);
                    branch_err[slot] = dv - target;
                    let vp = if p == 0 { 0. } else { x_cand[p].abs() };
                    let vn = if n == 0 { 0. } else { x_cand[n].abs() };
                    branch_scale[slot] = vp + vn + s_extra;
                }
                Element::Current { .. } => {
                    let i = source_at(circuit, part, t, self.defaults);
                    add_kcl(p, i);
                    add_kcl(n, -i);
                }
                Element::Controlled(law) => match circuit.controlled[law] {
                    Controlled::VoltageGain([c, d], gain) => {
                        let slot = self.slot_of_part[&index];
                        let i_b = x_cand[self.total_nodes + slot];
                        let g_val = gain.into_base();
                        if p != 0 {
                            matrix.add(1.);
                            matrix.add(1. / self.units[p]);
                        }
                        if n != 0 {
                            matrix.add(-1.);
                            matrix.add(-1. / self.units[n]);
                        }
                        if c != 0 {
                            matrix.add(-g_val);
                        }
                        if d != 0 {
                            matrix.add(g_val);
                        }
                        add_kcl(p, i_b);
                        add_kcl(n, -i_b);
                        let target = g_val * drop_of(x_cand, c, d);
                        branch_err[slot] = dv - target;
                        let vp = if p == 0 { 0. } else { x_cand[p].abs() };
                        let vn = if n == 0 { 0. } else { x_cand[n].abs() };
                        branch_scale[slot] = vp + vn + target.abs();
                    }
                    Controlled::Transresistance(src, ohms) => {
                        let slot = self.slot_of_part[&index];
                        let i_b = x_cand[self.total_nodes + slot];
                        let r_val = ohms.into_base();
                        if p != 0 {
                            matrix.add(1.);
                            matrix.add(1. / self.units[p]);
                        }
                        if n != 0 {
                            matrix.add(-1.);
                            matrix.add(-1. / self.units[n]);
                        }
                        matrix.add(-r_val);
                        add_kcl(p, i_b);
                        add_kcl(n, -i_b);
                        let target = r_val * x_cand[self.total_nodes + src];
                        branch_err[slot] = dv - target;
                        let vp = if p == 0 { 0. } else { x_cand[p].abs() };
                        let vn = if n == 0 { 0. } else { x_cand[n].abs() };
                        branch_scale[slot] = vp + vn + target.abs();
                    }
                    Controlled::Transconductance([c, d], siemens) => {
                        let g = siemens.into_base();
                        stamp_quad(matrix, p, n, c, d, g, &self.units);
                        let i = g * drop_of(x_cand, c, d);
                        add_kcl(p, i);
                        add_kcl(n, -i);
                    }
                    Controlled::CurrentGain(src, gain) => {
                        let g = gain.into_base();
                        if p != 0 {
                            matrix.add(g / self.units[p]);
                        }
                        if n != 0 {
                            matrix.add(-g / self.units[n]);
                        }
                        let i = g * x_cand[self.total_nodes + src];
                        add_kcl(p, i);
                        add_kcl(n, -i);
                    }
                },
            }
        }

        // 3. Split diodes (RS + internal junction node).
        for sd in &self.split_diodes {
            stamp_two(matrix, sd.anode, sd.junction, sd.g_series, &self.units);
            let i_rs = sd.g_series * drop_of(x_cand, sd.anode, sd.junction);
            add_kcl(sd.anode, i_rs);
            add_kcl(sd.junction, -i_rs);

            let v_j = drop_of(x_cand, sd.junction, sd.cathode);
            let [i_dc, g_j, q_val, c_j] = split_diode_eval(self.net.diodes[sd.index].model, v_j)?;
            let (i_q, g_q) = if let Some(step) = step {
                let s = step.scale();
                let prev = self.diode_states[sd.index];
                let i_q = match step.method {
                    Method::Trapezoidal => s * (q_val - prev.charge) - prev.current,
                    Method::BackwardEuler => s * (q_val - prev.charge),
                };
                (i_q, s * c_j)
            } else {
                (0., 0.)
            };
            let i_tot = i_dc + self.leakage * v_j + i_q;
            let g_tot = g_j + self.leakage + g_q;
            stamp_two(matrix, sd.junction, sd.cathode, g_tot, &self.units);
            add_kcl(sd.junction, i_tot);
            add_kcl(sd.cathode, -i_tot);
        }

        // 4. Unsplit diodes.
        for (i, d) in self.net.diodes.iter().enumerate() {
            if self.is_split[i] {
                continue;
            }
            let [a, b] = d.nodes;
            let vd = drop_of(x_cand, a, b);
            let load = d.model.shunted(&[vd, 0.], self.leakage)?;
            let q = d.model.charge(ElectricPotential::from_base(vd))?;
            let (i_q, g_q) = if let Some(step) = step {
                let s = step.scale();
                let q_val = q.charge.into_base();
                let c_val = q.capacitance.into_base();
                let prev = self.diode_states[i];
                let i_q = match step.method {
                    Method::Trapezoidal => s * (q_val - prev.charge) - prev.current,
                    Method::BackwardEuler => s * (q_val - prev.charge),
                };
                (i_q, s * c_val)
            } else {
                (0., 0.)
            };
            let g_tot = load.slope[0][0] + g_q;
            let i_tot = load.current[0] + i_q;
            stamp_two(matrix, a, b, g_tot, &self.units);
            add_kcl(a, i_tot);
            add_kcl(b, -i_tot);
        }

        // 5. Bipolars.
        for (idx, bjt) in self.net.bipolars.iter().enumerate() {
            let [c, b_out, b_in, e] = bjt.nodes;
            let ref_v = if e == 0 { 0. } else { x_cand[e] };
            let vc = if c == 0 { 0. } else { x_cand[c] };
            let vb_out = if b_out == 0 { 0. } else { x_cand[b_out] };
            let vb_in = if b_in == 0 { 0. } else { x_cand[b_in] };
            let volts = [vc - ref_v, vb_out - ref_v, vb_in - ref_v, 0.];
            let mut load = bjt.model.shunted(&volts, self.leakage)?;
            if let Some(step) = step {
                let s = step.scale();
                let vbe = ElectricPotential::from_base(volts[2]);
                let vbc = ElectricPotential::from_base(volts[2] - volts[0]);
                let vbc_out = ElectricPotential::from_base(volts[1] - volts[0]);
                let q = bjt.model.charge(vbe, vbc)?;
                let q_out = bjt.model.outer_charge(vbc_out)?;
                let prev = self.bipolar_states[idx];

                let iq_be = match step.method {
                    Method::Trapezoidal => {
                        s * (q.emitter.charge.into_base() - prev.emitter.charge)
                            - prev.emitter.current
                    }
                    Method::BackwardEuler => {
                        s * (q.emitter.charge.into_base() - prev.emitter.charge)
                    }
                };
                let iq_bc = match step.method {
                    Method::Trapezoidal => {
                        s * (q.collector.charge.into_base() - prev.collector.charge)
                            - prev.collector.current
                    }
                    Method::BackwardEuler => {
                        s * (q.collector.charge.into_base() - prev.collector.charge)
                    }
                };
                let iq_out = match step.method {
                    Method::Trapezoidal => {
                        s * (q_out.charge.into_base() - prev.outer.charge) - prev.outer.current
                    }
                    Method::BackwardEuler => s * (q_out.charge.into_base() - prev.outer.charge),
                };

                // Currents into terminals [C=0, B_out=1, B_in=2, E=3].
                load.current[2] += iq_be + iq_bc;
                load.current[3] -= iq_be;
                load.current[0] -= iq_bc + iq_out;
                load.current[1] += iq_out;

                let c_be = s * q.emitter.capacitance.into_base();
                let c_tr = s * q.emitter_transfer.into_base();
                let c_ci = s * q.collector.capacitance.into_base();
                let c_co = s * q_out.capacitance.into_base();

                // C_be across (2, 3)
                load.slope[2][2] += c_be;
                load.slope[2][3] -= c_be;
                load.slope[3][2] -= c_be;
                load.slope[3][3] += c_be;
                // C_trans: (2 -> 3) controlled by (2 - 0)
                load.slope[2][2] += c_tr;
                load.slope[2][0] -= c_tr;
                load.slope[3][2] -= c_tr;
                load.slope[3][0] += c_tr;
                // C_bc_inner across (2, 0)
                load.slope[2][2] += c_ci;
                load.slope[2][0] -= c_ci;
                load.slope[0][2] -= c_ci;
                load.slope[0][0] += c_ci;
                // C_bc_outer across (1, 0)
                load.slope[1][1] += c_co;
                load.slope[1][0] -= c_co;
                load.slope[0][1] -= c_co;
                load.slope[0][0] += c_co;
            }
            for (&r, row_slopes) in bjt.nodes.iter().zip(&load.slope) {
                if r == 0 {
                    continue;
                }
                let u = self.units[r];
                for (&col, &g) in bjt.nodes.iter().zip(row_slopes) {
                    if col != 0 {
                        matrix.add(g / u);
                    }
                }
            }
            for (&n, &curr) in bjt.nodes.iter().zip(&load.current) {
                add_kcl(n, curr);
            }
        }

        // 6. Mosfets (static DC).
        for mos in &self.net.mosfets {
            let ref_v = if mos.nodes[3] == 0 {
                0.
            } else {
                x_cand[mos.nodes[3]]
            };
            let volts = [
                drop_of(x_cand, mos.nodes[0], 0) - ref_v,
                drop_of(x_cand, mos.nodes[1], 0) - ref_v,
                drop_of(x_cand, mos.nodes[2], 0) - ref_v,
                0.,
            ];
            let load = mos.model.shunted(&volts, self.leakage)?;
            for (&r, row_slopes) in mos.nodes.iter().zip(&load.slope) {
                if r == 0 {
                    continue;
                }
                let u = self.units[r];
                for (&col, &g) in mos.nodes.iter().zip(row_slopes) {
                    if col != 0 {
                        matrix.add(g / u);
                    }
                }
            }
            for (&n, &curr) in mos.nodes.iter().zip(&load.current) {
                add_kcl(n, curr);
            }
        }

        // 7. PowerMosfets.
        for (idx, pm) in self.net.power_mosfets.iter().enumerate() {
            let [d, g, s_n] = pm.nodes;
            let ref_v = if s_n == 0 { 0. } else { x_cand[s_n] };
            let volts = [
                drop_of(x_cand, d, 0) - ref_v,
                drop_of(x_cand, g, 0) - ref_v,
                0.,
            ];
            let mut load = pm.model.shunted(&volts, self.leakage)?;
            if let Some(step) = step {
                let s = step.scale();
                let pt = pm.model.at(
                    ElectricPotential::from_base(volts[1]),
                    ElectricPotential::from_base(volts[0]),
                )?;
                let q = pm.model.charge(pt.channel)?;
                let prev = self.power_mosfet_states[idx];

                let iq_gs = match step.method {
                    Method::Trapezoidal => {
                        s * (q.gate_source.charge.into_base() - prev.gate_source.charge)
                            - prev.gate_source.current
                    }
                    Method::BackwardEuler => {
                        s * (q.gate_source.charge.into_base() - prev.gate_source.charge)
                    }
                };
                let iq_gd = match step.method {
                    Method::Trapezoidal => {
                        s * (q.gate_drain.charge.into_base() - prev.gate_drain.charge)
                            - prev.gate_drain.current
                    }
                    Method::BackwardEuler => {
                        s * (q.gate_drain.charge.into_base() - prev.gate_drain.charge)
                    }
                };
                let iq_ds = match step.method {
                    Method::Trapezoidal => {
                        s * (q.drain_source.charge.into_base() - prev.drain_source.charge)
                            - prev.drain_source.current
                    }
                    Method::BackwardEuler => {
                        s * (q.drain_source.charge.into_base() - prev.drain_source.charge)
                    }
                };

                // [D=0, G=1, S=2]
                load.current[1] += iq_gs + iq_gd;
                load.current[0] += iq_ds - iq_gd;
                load.current[2] -= iq_gs + iq_ds;

                let c_gs = s * q.gate_source.capacitance.into_base();
                let c_gd = s * q.gate_drain.capacitance.into_base();
                let c_ds = s * q.drain_source.capacitance.into_base();

                load.slope[1][1] += c_gs + c_gd;
                load.slope[1][2] -= c_gs;
                load.slope[1][0] -= c_gd;
                load.slope[2][1] -= c_gs;
                load.slope[2][2] += c_gs + c_ds;
                load.slope[2][0] -= c_ds;
                load.slope[0][1] -= c_gd;
                load.slope[0][2] -= c_ds;
                load.slope[0][0] += c_gd + c_ds;
            }
            for (&r, row_slopes) in pm.nodes.iter().zip(&load.slope) {
                if r == 0 {
                    continue;
                }
                let u = self.units[r];
                for (&col, &g) in pm.nodes.iter().zip(row_slopes) {
                    if col != 0 {
                        matrix.add(g / u);
                    }
                }
            }
            for (&n, &curr) in pm.nodes.iter().zip(&load.current) {
                add_kcl(n, curr);
            }
        }

        // Check physical acceptance (only valid at hold == 0).
        let i_abs = self.limits.current_absolute.into_base();
        let v_abs = self.limits.voltage_absolute.into_base();
        let rel = self.limits.relative.into_base();
        let mut max_i = 0_f64;
        let mut max_v = 0_f64;
        let mut accepted = hold == 0.;

        let mut rhs = vec![0_f64; order];
        for i in 1..self.total_nodes {
            let err = kcl[i];
            if !err.is_finite() {
                return None;
            }
            max_i = max_i.max(err.abs());
            if err.abs() > i_abs + rel * incident[i] {
                accepted = false;
            }
            rhs[i - 1] = -err / self.units[i];
        }
        for slot in 0..self.branches.len() {
            let err = branch_err[slot];
            if !err.is_finite() {
                return None;
            }
            max_v = max_v.max(err.abs());
            if err.abs() > v_abs + rel * branch_scale[slot] {
                accepted = false;
            }
            rhs[nodes_m1 + slot] = -err;
        }
        Some((rhs, max_i, max_v, accepted))
    }

    fn limit_step(&self, next: &mut [f64], prev: &[f64]) {
        for sd in &self.split_diodes {
            let (j, c) = (sd.junction, sd.cathode);
            let old = drop_of(prev, j, c);
            let new = drop_of(next, j, c);
            // Limit junction step using Model::limit on an unsplit-like junction bound.
            let limited = self.net.diodes[sd.index].model.limit([new, 0.], &[old, 0.])[0];
            if limited != new {
                let d = limited - new;
                if j != 0 {
                    next[j] += d;
                }
            }
        }
        for (i, d) in self.net.diodes.iter().enumerate() {
            if self.is_split[i] {
                continue;
            }
            let [a, b] = d.nodes;
            let old = drop_of(prev, a, b);
            let new = drop_of(next, a, b);
            let limited = d.model.limit([new, 0.], &[old, 0.])[0];
            if limited != new {
                let diff = limited - new;
                if a != 0 && b == 0 {
                    next[a] += diff;
                } else if b != 0 && a == 0 {
                    next[b] -= diff;
                } else if a != 0 {
                    next[a] += 0.5 * diff;
                    next[b] -= 0.5 * diff;
                }
            }
        }
        for bjt in &self.net.bipolars {
            let [c, b_out, b_in, e] = bjt.nodes;
            let p_ref = if e == 0 { 0. } else { prev[e] };
            let n_ref = if e == 0 { 0. } else { next[e] };
            let old = [
                drop_of(prev, c, 0) - p_ref,
                drop_of(prev, b_out, 0) - p_ref,
                drop_of(prev, b_in, 0) - p_ref,
                0.,
            ];
            let new = [
                drop_of(next, c, 0) - n_ref,
                drop_of(next, b_out, 0) - n_ref,
                drop_of(next, b_in, 0) - n_ref,
                0.,
            ];
            let limited = bjt.model.limit(new, &old);
            if limited != new {
                if c != 0 {
                    next[c] = n_ref + limited[0];
                }
                if b_out != 0 {
                    next[b_out] = n_ref + limited[1];
                }
                if b_in != 0 {
                    next[b_in] = n_ref + limited[2];
                }
            }
        }
        for mos in &self.net.mosfets {
            let [d, g, b, s] = mos.nodes;
            let p_ref = if s == 0 { 0. } else { prev[s] };
            let n_ref = if s == 0 { 0. } else { next[s] };
            let old = [
                drop_of(prev, d, 0) - p_ref,
                drop_of(prev, g, 0) - p_ref,
                drop_of(prev, b, 0) - p_ref,
                0.,
            ];
            let new = [
                drop_of(next, d, 0) - n_ref,
                drop_of(next, g, 0) - n_ref,
                drop_of(next, b, 0) - n_ref,
                0.,
            ];
            let limited = mos.model.limit(new, &old);
            if limited != new {
                if d != 0 {
                    next[d] = n_ref + limited[0];
                }
                if g != 0 {
                    next[g] = n_ref + limited[1];
                }
                if b != 0 {
                    next[b] = n_ref + limited[2];
                }
            }
        }
        for pm in &self.net.power_mosfets {
            let [d, g, s] = pm.nodes;
            let p_ref = if s == 0 { 0. } else { prev[s] };
            let n_ref = if s == 0 { 0. } else { next[s] };
            let old = [drop_of(prev, d, 0) - p_ref, drop_of(prev, g, 0) - p_ref, 0.];
            let new = [drop_of(next, d, 0) - n_ref, drop_of(next, g, 0) - n_ref, 0.];
            let limited = pm.model.limit(new, &old);
            if limited != new {
                if d != 0 {
                    next[d] = n_ref + limited[0];
                }
                if g != 0 {
                    next[g] = n_ref + limited[1];
                }
            }
        }
    }

    fn newton(
        &mut self,
        step: Option<Step>,
        t: f64,
        hold: f64,
        x_hold: &[f64],
        max_iters: usize,
        used: &mut usize,
    ) -> Result<(f64, f64), NonlinearError> {
        let order = (self.total_nodes - 1) + self.branches.len();
        let mut dx = vec![0_f64; order];
        for iter in 0..max_iters {
            if *used >= self.limits.max_iterations {
                return Err(NonlinearError::Convergence { iterations: *used });
            }
            *used += 1;
            let x_cur = self.x.clone();
            let (rhs, max_i, max_v, accepted) = self
                .evaluate_and_stamp(step, t, hold, x_hold, &x_cur)
                .ok_or(NonlinearError::Convergence { iterations: *used })?;
            if accepted && iter > 0 {
                return Ok((max_i, max_v));
            }
            let mut factor = match self.factor.take() {
                Some(mut f) => {
                    if f.refresh(&self.matrix) {
                        f
                    } else {
                        Replay::new(&self.matrix)?
                    }
                }
                None => Replay::new(&self.matrix)?,
            };
            factor.solve(&rhs, &mut dx);
            self.factor = Some(factor);

            let max_dx = dx.iter().fold(0_f64, |m, v| m.max(v.abs()));
            let max_x = x_cur.iter().fold(0_f64, |m, v| m.max(v.abs()));
            if hold != 0. && max_dx <= 1e-6 * max_x + 1e-7 {
                for (dst, &d) in self.x[1..=order].iter_mut().zip(&dx) {
                    *dst += d;
                }
                return Ok((max_i, max_v));
            }
            if accepted && max_dx <= 1e-9 * max_x + 1e-12 {
                return Ok((max_i, max_v));
            }

            let mut trial = x_cur.clone();
            for (dst, &d) in trial[1..=order].iter_mut().zip(&dx) {
                *dst += d;
            }
            self.limit_step(&mut trial, &x_cur);

            // Accept damped trial if full step lands out of model domain or huge overshoot.
            let mut damp = 1_f64;
            let mut stepped = false;
            for _ in 0..6 {
                let candidate = if damp == 1. {
                    trial.clone()
                } else {
                    x_cur
                        .iter()
                        .zip(&trial)
                        .map(|(&a, &b)| a + damp * (b - a))
                        .collect()
                };
                if candidate.iter().all(|v| v.is_finite())
                    && self
                        .evaluate_and_stamp(step, t, hold, x_hold, &candidate)
                        .is_some()
                {
                    self.x = candidate;
                    stepped = true;
                    break;
                }
                damp *= 0.5;
            }
            if !stepped {
                return Err(NonlinearError::Convergence { iterations: *used });
            }
        }
        Err(NonlinearError::Convergence { iterations: *used })
    }

    fn solve_step(
        &mut self,
        step: Option<Step>,
        t: f64,
        step_index: u64,
    ) -> Result<(), NonlinearError> {
        let prev_x = self.x.clone();
        let mut used = 0usize;
        if let Ok((ri, rv)) = self.newton(step, t, 0., &prev_x, 64, &mut used) {
            self.worst_i = self.worst_i.max(ri);
            self.worst_v = self.worst_v.max(rv);
            return Ok(());
        }
        // Fallback: damped pseudo-transient hold continuation from `prev_x`.
        self.x.clone_from(&prev_x);
        let mut hold = 1e-2;
        let mut anchor = prev_x.clone();
        while hold > 1e-11 {
            let start_used = used;
            match self.newton(step, t, hold, &anchor, 40, &mut used) {
                Ok(_) => {
                    anchor.clone_from(&self.x);
                    hold *= if used - start_used <= 6 { 0.1 } else { 0.3 };
                }
                Err(NonlinearError::Linear(e)) if !matches!(e, MnaError::RankDeficient) => {
                    return Err(e.into());
                }
                Err(_) => {
                    self.x.clone_from(&anchor);
                    hold *= 8.;
                    if hold > 1e6 || used >= self.limits.max_iterations {
                        return Err(NonlinearError::Convergence { iterations: used });
                    }
                }
            }
        }
        let (ri, rv) = self
            .newton(step, t, 0., &anchor, 64, &mut used)
            .map_err(|e| match e {
                NonlinearError::Linear(MnaError::Arithmetic) => {
                    NonlinearError::Transient(TranError::NonFinite { step: step_index })
                }
                other => other,
            })?;
        self.worst_i = self.worst_i.max(ri);
        self.worst_v = self.worst_v.max(rv);
        Ok(())
    }

    fn update_states(&mut self, step: Option<Step>) -> Result<(), NonlinearError> {
        let circuit = &self.net.circuit;
        for (index, part) in circuit.parts.iter().enumerate() {
            let dv = drop_of(&self.x, part.positive, part.negative);
            match part.element {
                Element::Capacitor { farads } => {
                    let i = if let Some(step) = step {
                        let g = step.scale() * farads.into_base();
                        let prev = self.part_states[index];
                        match step.method {
                            Method::Trapezoidal => g * dv - (g * prev.volts + prev.amperes),
                            Method::BackwardEuler => g * (dv - prev.volts),
                        }
                    } else {
                        0.
                    };
                    self.part_states[index] = BranchState {
                        volts: dv,
                        amperes: i,
                    };
                }
                Element::Inductor { .. } => {
                    let slot = self.slot_of_part[&index];
                    self.part_states[index] = BranchState {
                        volts: dv,
                        amperes: self.x[self.total_nodes + slot],
                    };
                }
                _ => {}
            }
        }

        let next_cap = |q_val: f64, prev: CapChargeState| -> CapChargeState {
            let current = if let Some(step) = step {
                let s = step.scale();
                match step.method {
                    Method::Trapezoidal => s * (q_val - prev.charge) - prev.current,
                    Method::BackwardEuler => s * (q_val - prev.charge),
                }
            } else {
                0.
            };
            CapChargeState {
                charge: q_val,
                current,
            }
        };

        for (i, d) in self.net.diodes.iter().enumerate() {
            let v_j = if self.is_split[i] {
                let sd = self.split_diodes.iter().find(|s| s.index == i).unwrap();
                drop_of(&self.x, sd.junction, sd.cathode)
            } else {
                drop_of(&self.x, d.nodes[0], d.nodes[1])
            };
            let q = d
                .model
                .charge(ElectricPotential::from_base(v_j))
                .ok_or(MnaError::Arithmetic)?;
            self.diode_states[i] = next_cap(q.charge.into_base(), self.diode_states[i]);
        }

        for (idx, bjt) in self.net.bipolars.iter().enumerate() {
            let [c, b_out, b_in, e] = bjt.nodes;
            let v_e = if e == 0 { 0. } else { self.x[e] };
            let vbe =
                ElectricPotential::from_base((if b_in == 0 { 0. } else { self.x[b_in] }) - v_e);
            let vc = if c == 0 { 0. } else { self.x[c] };
            let vbc =
                ElectricPotential::from_base((if b_in == 0 { 0. } else { self.x[b_in] }) - vc);
            let vbc_out =
                ElectricPotential::from_base((if b_out == 0 { 0. } else { self.x[b_out] }) - vc);
            let q = bjt.model.charge(vbe, vbc).ok_or(MnaError::Arithmetic)?;
            let q_out = bjt
                .model
                .outer_charge(vbc_out)
                .ok_or(MnaError::Arithmetic)?;
            let prev = self.bipolar_states[idx];
            self.bipolar_states[idx] = BipolarChargeState {
                emitter: next_cap(q.emitter.charge.into_base(), prev.emitter),
                collector: next_cap(q.collector.charge.into_base(), prev.collector),
                outer: next_cap(q_out.charge.into_base(), prev.outer),
            };
        }

        for (idx, pm) in self.net.power_mosfets.iter().enumerate() {
            let [d, g, s] = pm.nodes;
            let vs = if s == 0 { 0. } else { self.x[s] };
            let vgs = ElectricPotential::from_base((if g == 0 { 0. } else { self.x[g] }) - vs);
            let vds = ElectricPotential::from_base((if d == 0 { 0. } else { self.x[d] }) - vs);
            let pt = pm.model.at(vgs, vds).ok_or(MnaError::Arithmetic)?;
            let q = pm.model.charge(pt.channel).ok_or(MnaError::Arithmetic)?;
            let prev = self.power_mosfet_states[idx];
            self.power_mosfet_states[idx] = PowerMosfetChargeState {
                gate_source: next_cap(q.gate_source.charge.into_base(), prev.gate_source),
                gate_drain: next_cap(q.gate_drain.charge.into_base(), prev.gate_drain),
                drain_source: next_cap(q.drain_source.charge.into_base(), prev.drain_source),
            };
        }
        Ok(())
    }

    fn sample(&self, t: f64) -> TranSample {
        let circuit = &self.net.circuit;
        let volts = (0..self.circuit_nodes)
            .map(|id| {
                let name = circuit.names.get(id);
                let val = if id == 0 { 0. } else { self.x[id] };
                (name.into(), ElectricPotential::from_base(val))
            })
            .collect();
        let amperes = self
            .branches
            .iter()
            .enumerate()
            .map(|(slot, &part_idx)| {
                (
                    circuit.part_names.get(part_idx).into(),
                    ElectricCurrent::from_base(self.x[self.total_nodes + slot]),
                )
            })
            .collect();
        TranSample {
            time: Time::from_base(t),
            volts,
            amperes,
        }
    }
}

pub(super) fn run(
    net: &NonlinearCircuit<'_>,
    spec: TranSpec,
    options: NewtonOptions,
) -> Result<Transient, NonlinearError> {
    if !spec.is_valid() {
        return Err(MnaError::InvalidOptions.into());
    }
    let spec_step = spec.step.into_base();
    let spec_stop = spec.stop.into_base();
    let spec_start = spec.start.into_base();
    let spec_internal = spec.internal_step().into_base();
    let mut solver = Solver::new(net, spec, options)?;

    // Solve t = 0 operating point with waveforms at t = 0.
    solver.solve_step(None, 0., 0)?;
    solver.update_states(None)?;

    let mut samples = Vec::new();
    if spec_start == 0. {
        samples.push(solver.sample(0.));
    }

    let ratio = spec_step / spec_internal;
    let per = (ratio - ratio * 1e-12).ceil().max(1.) as u64;
    let h = spec_step / (per as f64);
    let full = (spec_stop / h).floor() as u64;
    let tol = 1e-12 * h;
    let breakpoints = collect_breakpoints(&net.circuit, spec_stop, solver.defaults, tol);
    let mut bp_idx = 0usize;
    let mut step_index = 0u64;
    let mut t_curr = 0_f64;

    let mut advance_to = |t_target: f64, record: bool| -> Result<(), NonlinearError> {
        while bp_idx < breakpoints.len() && breakpoints[bp_idx].0 <= t_target + tol {
            let (t_bp, disc) = breakpoints[bp_idx];
            bp_idx += 1;
            if t_bp <= t_curr + tol {
                continue;
            }
            let dt = t_bp - t_curr;
            step_index += 1;
            let step = Step {
                h: dt,
                method: if disc {
                    Method::BackwardEuler
                } else {
                    Method::Trapezoidal
                },
            };
            solver.solve_step(Some(step), t_bp, step_index)?;
            solver.update_states(Some(step))?;
            t_curr = t_bp;
        }
        let dt = t_target - t_curr;
        if dt > tol {
            step_index += 1;
            let step = Step {
                h: dt,
                method: Method::Trapezoidal,
            };
            solver.solve_step(Some(step), t_target, step_index)?;
            solver.update_states(Some(step))?;
            t_curr = t_target;
        }
        if record && t_target >= spec_start {
            samples.push(solver.sample(t_target));
        }
        Ok(())
    };

    for k in 1..=full {
        let t = k as f64 * h;
        advance_to(t, k % per == 0)?;
    }
    let remainder = spec_stop - full as f64 * h;
    if remainder > 1e-9 * h {
        advance_to(spec_stop, true)?;
    }

    Ok(Transient {
        step: Time::from_base(h),
        samples,
        residual_amperes: ElectricCurrent::from_base(solver.worst_i),
        residual_volts: ElectricPotential::from_base(solver.worst_v),
    })
}
