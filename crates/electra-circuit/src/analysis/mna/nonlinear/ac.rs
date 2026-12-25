//! Small-signal AC linearization around a converged nonlinear DC operating point.
use super::device::Model;
use super::{
    MnaError, MnaOptions, NewtonOptions, NonlinearCircuit, NonlinearError, NonlinearPoint,
};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::device::Controlled;
use crate::{ElectricCurrent, ElectricPotential, Element};
use electra_ac::{Complex64, Frequency};
use std::collections::HashMap;
use std::f64::consts::TAU;

fn power_of_two(size: f64) -> f64 {
    if size.is_normal() {
        f64::from_bits(size.to_bits() & f64::INFINITY.to_bits())
    } else if size > 0. {
        size
    } else {
        1.
    }
}

#[derive(Clone, Copy)]
struct SparseEntry {
    row: usize,
    col: usize,
    g: f64,
    c: f64,
}

struct AcWorkspace {
    pattern: Pattern,
    replay: Option<Replay>,
    scales: Vec<f64>,
    rhs_raw: Vec<f64>,
    rhs_scaled: Vec<f64>,
    rhs_c: Vec<Complex64>,
    x: Vec<f64>,
    trial: Vec<f64>,
    res: Vec<f64>,
    dx: Vec<f64>,
    ax: Vec<Complex64>,
    row_scale: Vec<f64>,
}

impl AcWorkspace {
    fn new(dim: usize, pattern: Pattern) -> Self {
        let real_dim = 2 * dim;
        Self {
            pattern,
            replay: None,
            scales: vec![1.; real_dim],
            rhs_raw: vec![0.; real_dim],
            rhs_scaled: vec![0.; real_dim],
            rhs_c: vec![Complex64::new(0., 0.); dim],
            x: vec![0.; real_dim],
            trial: vec![0.; real_dim],
            res: vec![0.; real_dim],
            dx: vec![0.; real_dim],
            ax: vec![Complex64::new(0., 0.); dim],
            row_scale: vec![0.; dim],
        }
    }
}

/// Small-signal AC phasor applied to an independent source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AcExcitation {
    /// Phasor amplitude in volts across an independent voltage source (`V`).
    Voltage(ElectricPotential<Complex64>),
    /// Phasor amplitude in amperes from positive to negative terminal of an independent current source (`I`).
    Current(ElectricCurrent<Complex64>),
}

#[derive(Clone, Copy)]
struct DiodeAc {
    nodes: [usize; 2],
    rs: f64,
    g_eff: f64,
    c_j: f64,
}

impl DiodeAc {
    fn admittance(self, omega: f64) -> Complex64 {
        let denom_dc = 1. - self.rs * self.g_eff;
        if denom_dc <= 1e-10 {
            return Complex64::new(self.rs.recip(), 0.);
        }
        let g_j = self.g_eff / denom_dc;
        let y_j = Complex64::new(g_j, omega * self.c_j);
        y_j / (Complex64::new(1., 0.) + y_j * self.rs)
    }
}

/// Linearized small-signal AC network frozen at a converged DC operating point.
pub struct SmallSignal<'c, 'm> {
    net: &'c NonlinearCircuit<'m>,
    dc: NonlinearPoint<'c>,
    limits: MnaOptions,
    nodes: usize,
    branches: Vec<usize>,
    slot_of_part: HashMap<usize, usize>,
    entries: Vec<SparseEntry>,
    rs_diodes: Vec<DiodeAc>,
    ac_sources: Vec<Complex64>,
}

impl<'c, 'm> SmallSignal<'c, 'm> {
    pub(super) fn new(
        net: &'c NonlinearCircuit<'m>,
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
        if !(leakage.is_finite() && options.leakage >= crate::ElectricConductance::default()) {
            return Err(MnaError::InvalidOptions.into());
        }

        let dc = net.operating_point(options)?;
        let circuit = &net.circuit;
        let nodes = circuit.names.len() - 1;
        let branches: Vec<usize> = circuit
            .parts
            .iter()
            .enumerate()
            .filter(|(_, p)| circuit.voltage_output(p))
            .map(|(i, _)| i)
            .collect();
        let slot_of_part: HashMap<usize, usize> =
            branches.iter().enumerate().map(|(s, &p)| (p, s)).collect();
        let dim = nodes + branches.len();

        let mut raw: Vec<(usize, usize, f64, f64)> = Vec::new();

        let stamp_two =
            |raw: &mut Vec<(usize, usize, f64, f64)>, a: usize, b: usize, g: f64, c: f64| {
                if g == 0. && c == 0. {
                    return;
                }
                if a != 0 {
                    let ia = a - 1;
                    raw.push((ia, ia, g, c));
                    if b != 0 {
                        let ib = b - 1;
                        raw.push((ia, ib, -g, -c));
                    }
                }
                if b != 0 {
                    let ib = b - 1;
                    raw.push((ib, ib, g, c));
                    if a != 0 {
                        let ia = a - 1;
                        raw.push((ib, ia, -g, -c));
                    }
                }
            };

        let stamp_quad = |raw: &mut Vec<(usize, usize, f64, f64)>,
                          from: usize,
                          to: usize,
                          ctrl_p: usize,
                          ctrl_n: usize,
                          g: f64,
                          c: f64| {
            if g == 0. && c == 0. {
                return;
            }
            for (r, s_r) in [(from, 1.), (to, -1.)] {
                if r == 0 {
                    continue;
                }
                let ir = r - 1;
                for (col, s_c) in [(ctrl_p, 1.), (ctrl_n, -1.)] {
                    if col != 0 {
                        let s = s_r * s_c;
                        raw.push((ir, col - 1, s * g, s * c));
                    }
                }
            }
        };

        for (index, part) in circuit.parts.iter().enumerate() {
            let (x, y) = (part.positive, part.negative);
            match part.element {
                Element::Resistor { branch } => {
                    stamp_two(
                        &mut raw,
                        x,
                        y,
                        circuit.branches[branch].conductance.into_base(),
                        0.,
                    );
                }
                Element::Capacitor { farads } => {
                    stamp_two(&mut raw, x, y, 0., farads.into_base());
                }
                Element::Voltage { .. } | Element::Inductor { .. } => {
                    let row = nodes + slot_of_part[&index];
                    if x != 0 {
                        raw.push((row, x - 1, 1., 0.));
                        raw.push((x - 1, row, 1., 0.));
                    }
                    if y != 0 {
                        raw.push((row, y - 1, -1., 0.));
                        raw.push((y - 1, row, -1., 0.));
                    }
                    if let Element::Inductor { henries } = part.element {
                        let l = henries.into_base();
                        if l != 0. {
                            raw.push((row, row, 0., -l));
                        }
                    }
                }
                Element::Current { .. } => {}
                Element::Controlled(law) => match circuit.controlled[law] {
                    Controlled::VoltageGain([c, d], gain) => {
                        let row = nodes + slot_of_part[&index];
                        if x != 0 {
                            raw.push((row, x - 1, 1., 0.));
                            raw.push((x - 1, row, 1., 0.));
                        }
                        if y != 0 {
                            raw.push((row, y - 1, -1., 0.));
                            raw.push((y - 1, row, -1., 0.));
                        }
                        if c != 0 {
                            raw.push((row, c - 1, -gain.into_base(), 0.));
                        }
                        if d != 0 {
                            raw.push((row, d - 1, gain.into_base(), 0.));
                        }
                    }
                    Controlled::Transresistance(source, ohms) => {
                        let row = nodes + slot_of_part[&index];
                        if x != 0 {
                            raw.push((row, x - 1, 1., 0.));
                            raw.push((x - 1, row, 1., 0.));
                        }
                        if y != 0 {
                            raw.push((row, y - 1, -1., 0.));
                            raw.push((y - 1, row, -1., 0.));
                        }
                        raw.push((row, nodes + source, -ohms.into_base(), 0.));
                    }
                    Controlled::Transconductance([c, d], siemens) => {
                        stamp_quad(&mut raw, x, y, c, d, siemens.into_base(), 0.);
                    }
                    Controlled::CurrentGain(source, gain) => {
                        let col = nodes + source;
                        let g = gain.into_base();
                        if x != 0 {
                            raw.push((x - 1, col, g, 0.));
                        }
                        if y != 0 {
                            raw.push((y - 1, col, -g, 0.));
                        }
                    }
                },
            }
        }

        let v_dc = &dc.linear.probes.volts;
        let node_v = |n: usize| v_dc[n].1.into_base();

        let stamp_device_g =
            |raw: &mut Vec<(usize, usize, f64, f64)>, dev_nodes: &[usize], slope: &[&[f64]]| {
                for (&r, row_slopes) in dev_nodes.iter().zip(slope) {
                    if r == 0 {
                        continue;
                    }
                    for (&c, &g) in dev_nodes.iter().zip(row_slopes.iter()) {
                        if c != 0 && g != 0. {
                            raw.push((r - 1, c - 1, g, 0.));
                        }
                    }
                }
            };

        let mut rs_diodes = Vec::new();
        for d in &net.diodes {
            let [a, b] = d.nodes;
            let vd = node_v(a) - node_v(b);
            let rs = d.model.series().into_base();
            let vj = d
                .model
                .junction_voltage(ElectricPotential::from_base(vd))
                .ok_or(MnaError::Arithmetic)?;
            let c_j = d
                .model
                .charge(vj)
                .ok_or(MnaError::Arithmetic)?
                .capacitance
                .into_base();
            let load = d
                .model
                .shunted(&[vd, 0.], leakage)
                .ok_or(MnaError::Arithmetic)?;
            if rs == 0. || c_j == 0. {
                let slope = [&load.slope[0][..], &load.slope[1][..]];
                stamp_device_g(&mut raw, &d.nodes, &slope);
                stamp_two(&mut raw, a, b, 0., c_j);
            } else {
                stamp_two(&mut raw, a, b, leakage, 0.);
                let pt = d
                    .model
                    .at(ElectricPotential::from_base(vd))
                    .ok_or(MnaError::Arithmetic)?;
                rs_diodes.push(DiodeAc {
                    nodes: [a, b],
                    rs,
                    g_eff: pt.conductance.into_base(),
                    c_j,
                });
            }
        }

        for bjt in &net.bipolars {
            let [c, b_out, b_in, e] = bjt.nodes;
            let ref_v = node_v(e);
            let volts = [
                node_v(c) - ref_v,
                node_v(b_out) - ref_v,
                node_v(b_in) - ref_v,
                0.,
            ];
            let load = bjt
                .model
                .shunted(&volts, leakage)
                .ok_or(MnaError::Arithmetic)?;
            let slope = [
                &load.slope[0][..],
                &load.slope[1][..],
                &load.slope[2][..],
                &load.slope[3][..],
            ];
            stamp_device_g(&mut raw, &bjt.nodes, &slope);
            let vbe = ElectricPotential::from_base(volts[2]);
            let vbc = ElectricPotential::from_base(volts[2] - volts[0]);
            let vbc_outer = ElectricPotential::from_base(volts[1] - volts[0]);
            let q = bjt.model.charge(vbe, vbc).ok_or(MnaError::Arithmetic)?;
            let q_out = bjt
                .model
                .outer_charge(vbc_outer)
                .ok_or(MnaError::Arithmetic)?;
            stamp_two(&mut raw, b_in, e, 0., q.emitter.capacitance.into_base());
            stamp_quad(
                &mut raw,
                b_in,
                e,
                b_in,
                c,
                0.,
                q.emitter_transfer.into_base(),
            );
            stamp_two(&mut raw, b_in, c, 0., q.collector.capacitance.into_base());
            stamp_two(&mut raw, b_out, c, 0., q_out.capacitance.into_base());
        }

        for mos in &net.mosfets {
            let ref_v = node_v(mos.nodes[3]);
            let volts = [
                node_v(mos.nodes[0]) - ref_v,
                node_v(mos.nodes[1]) - ref_v,
                node_v(mos.nodes[2]) - ref_v,
                0.,
            ];
            let load = mos
                .model
                .shunted(&volts, leakage)
                .ok_or(MnaError::Arithmetic)?;
            let slope = [
                &load.slope[0][..],
                &load.slope[1][..],
                &load.slope[2][..],
                &load.slope[3][..],
            ];
            stamp_device_g(&mut raw, &mos.nodes, &slope);
        }

        for pm in &net.power_mosfets {
            let [d, g, s] = pm.nodes;
            let ref_v = node_v(s);
            let volts = [node_v(d) - ref_v, node_v(g) - ref_v, 0.];
            let load = pm
                .model
                .shunted(&volts, leakage)
                .ok_or(MnaError::Arithmetic)?;
            let slope = [&load.slope[0][..], &load.slope[1][..], &load.slope[2][..]];
            stamp_device_g(&mut raw, &pm.nodes, &slope);
            let pt = pm
                .model
                .at(
                    ElectricPotential::from_base(volts[1]),
                    ElectricPotential::from_base(volts[0]),
                )
                .ok_or(MnaError::Arithmetic)?;
            let q = pm.model.charge(pt.channel).ok_or(MnaError::Arithmetic)?;
            stamp_two(&mut raw, g, s, 0., q.gate_source.capacitance.into_base());
            stamp_two(&mut raw, g, d, 0., q.gate_drain.capacitance.into_base());
            stamp_two(&mut raw, d, s, 0., q.drain_source.capacitance.into_base());
        }

        let _ = dim;
        raw.sort_unstable_by_key(|&(r, c, _, _)| (r, c));
        let mut entries: Vec<SparseEntry> = Vec::with_capacity(raw.len());
        for (row, col, g, c) in raw {
            if let Some(last) = entries.last_mut()
                && last.row == row
                && last.col == col
            {
                last.g += g;
                last.c += c;
            } else {
                entries.push(SparseEntry { row, col, g, c });
            }
        }
        entries.retain(|e| e.g != 0. || e.c != 0.);

        Ok(Self {
            net,
            dc,
            limits,
            nodes,
            branches,
            slot_of_part,
            entries,
            rs_diodes,
            ac_sources: vec![Complex64::new(0., 0.); circuit.parts.len()],
        })
    }

    /// Converged DC operating point around which this small-signal network was linearized.
    #[must_use]
    pub fn dc(&self) -> &NonlinearPoint<'c> {
        &self.dc
    }

    /// Set the small-signal AC excitation of independent source `name` (case-insensitive).
    pub fn set_source(
        &mut self,
        name: &str,
        excitation: AcExcitation,
    ) -> Result<(), NonlinearError> {
        let index = (0..self.net.circuit.parts.len())
            .find(|&i| {
                self.net
                    .circuit
                    .part_names
                    .get(i)
                    .eq_ignore_ascii_case(name)
            })
            .ok_or_else(|| NonlinearError::Source(format!("unknown AC source {name}")))?;
        let part = &self.net.circuit.parts[index];
        let val = match (&part.element, excitation) {
            (Element::Voltage { .. }, AcExcitation::Voltage(v)) => {
                let z = v.into_base();
                if !(z.re.is_finite() && z.im.is_finite()) {
                    return Err(NonlinearError::Source(format!(
                        "non-finite AC voltage on {name}"
                    )));
                }
                z
            }
            (Element::Current { .. }, AcExcitation::Current(i)) => {
                let z = i.into_base();
                if !(z.re.is_finite() && z.im.is_finite()) {
                    return Err(NonlinearError::Source(format!(
                        "non-finite AC current on {name}"
                    )));
                }
                z
            }
            (Element::Voltage { .. }, AcExcitation::Current(_)) => {
                return Err(NonlinearError::Source(format!(
                    "source {name} is a voltage source; expected AcExcitation::Voltage"
                )));
            }
            (Element::Current { .. }, AcExcitation::Voltage(_)) => {
                return Err(NonlinearError::Source(format!(
                    "source {name} is a current source; expected AcExcitation::Current"
                )));
            }
            _ => {
                return Err(NonlinearError::Source(format!(
                    "part {name} is not an independent V or I source"
                )));
            }
        };
        self.ac_sources[index] = val;
        Ok(())
    }

    /// Builder-style helper to set a small-signal AC excitation on `name`.
    pub fn with_source(
        mut self,
        name: &str,
        excitation: AcExcitation,
    ) -> Result<Self, NonlinearError> {
        self.set_source(name, excitation)?;
        Ok(self)
    }

    fn dim(&self) -> usize {
        self.nodes + self.branches.len()
    }

    fn build_pattern(&self) -> Result<Pattern, MnaError> {
        let real_dim = 2 * self.dim();
        Pattern::new(real_dim, |visit| {
            for e in &self.entries {
                let (r, c) = (2 * e.row, 2 * e.col);
                if e.g != 0. {
                    visit(r, c);
                    visit(r + 1, c + 1);
                }
                if e.c != 0. {
                    visit(r, c + 1);
                    visit(r + 1, c);
                }
            }
            for d in &self.rs_diodes {
                for &x in &d.nodes {
                    if x == 0 {
                        continue;
                    }
                    let r = 2 * (x - 1);
                    for &y_n in &d.nodes {
                        if y_n == 0 {
                            continue;
                        }
                        let c = 2 * (y_n - 1);
                        visit(r, c);
                        visit(r, c + 1);
                        visit(r + 1, c);
                        visit(r + 1, c + 1);
                    }
                }
            }
        })
    }

    fn stamp_values(&self, omega: f64, pattern: &mut Pattern) {
        pattern.clear();
        for e in &self.entries {
            if e.g != 0. {
                pattern.add(e.g);
                pattern.add(e.g);
            }
            if e.c != 0. {
                let wc = omega * e.c;
                pattern.add(-wc);
                pattern.add(wc);
            }
        }
        for d in &self.rs_diodes {
            let y = d.admittance(omega);
            for (ix, &x) in d.nodes.iter().enumerate() {
                if x == 0 {
                    continue;
                }
                for (iy, &y_n) in d.nodes.iter().enumerate() {
                    if y_n == 0 {
                        continue;
                    }
                    let s = if ix == iy { 1. } else { -1. };
                    pattern.add(s * y.re);
                    pattern.add(-s * y.im);
                    pattern.add(s * y.im);
                    pattern.add(s * y.re);
                }
            }
        }
    }

    fn eval_ax_and_scale(
        &self,
        omega: f64,
        x_real: &[f64],
        ax: &mut [Complex64],
        scale: &mut [f64],
    ) {
        ax.fill(Complex64::new(0., 0.));
        scale.fill(0.);
        for e in &self.entries {
            let a = Complex64::new(e.g, omega * e.c);
            let x_col = Complex64::new(x_real[2 * e.col], x_real[2 * e.col + 1]);
            let term = a * x_col;
            ax[e.row] += term;
            scale[e.row] += term.norm();
        }
        for d in &self.rs_diodes {
            let y = d.admittance(omega);
            let [n0, n1] = d.nodes;
            let v0 = if n0 == 0 {
                Complex64::new(0., 0.)
            } else {
                Complex64::new(x_real[2 * (n0 - 1)], x_real[2 * (n0 - 1) + 1])
            };
            let v1 = if n1 == 0 {
                Complex64::new(0., 0.)
            } else {
                Complex64::new(x_real[2 * (n1 - 1)], x_real[2 * (n1 - 1) + 1])
            };
            let term = y * (v0 - v1);
            let mag = term.norm();
            if n0 != 0 {
                ax[n0 - 1] += term;
                scale[n0 - 1] += mag;
            }
            if n1 != 0 {
                ax[n1 - 1] -= term;
                scale[n1 - 1] += mag;
            }
        }
    }

    fn fill_rhs(&self, rhs_c: &mut [Complex64], rhs_raw: &mut [f64]) {
        rhs_c.fill(Complex64::new(0., 0.));
        let circuit = &self.net.circuit;
        for (index, (part, &val)) in circuit.parts.iter().zip(&self.ac_sources).enumerate() {
            if val == Complex64::new(0., 0.) {
                continue;
            }
            match part.element {
                Element::Voltage { .. } => {
                    rhs_c[self.nodes + self.slot_of_part[&index]] = val;
                }
                Element::Current { .. } => {
                    if part.positive != 0 {
                        rhs_c[part.positive - 1] -= val;
                    }
                    if part.negative != 0 {
                        rhs_c[part.negative - 1] += val;
                    }
                }
                _ => {}
            }
        }
        for (r, &val) in rhs_c.iter().enumerate() {
            rhs_raw[2 * r] = val.re;
            rhs_raw[2 * r + 1] = val.im;
        }
    }

    fn max_rel_residual(&self, rhs_c: &[Complex64], ax: &[Complex64], scale: &[f64]) -> f64 {
        let i_abs = self.limits.current_absolute.into_base();
        let v_abs = self.limits.voltage_absolute.into_base();
        let rel = self.limits.relative.into_base();
        let mut worst = 0_f64;
        for (row, ((&ax_r, &b_r), &s_r)) in ax.iter().zip(rhs_c).zip(scale).enumerate() {
            let diff = (ax_r - b_r).norm();
            if !diff.is_finite() {
                return f64::INFINITY;
            }
            let abs_tol = if row < self.nodes { i_abs } else { v_abs };
            let limit = abs_tol + rel * (s_r + b_r.norm());
            if limit > 0. {
                worst = worst.max(diff / limit);
            } else if diff > 0. {
                return f64::INFINITY;
            }
        }
        worst
    }

    fn solve_with(
        &self,
        frequency: Frequency,
        ws: &mut AcWorkspace,
    ) -> Result<SmallSignalPoint<'_>, NonlinearError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.) {
            return Err(MnaError::InvalidOptions.into());
        }
        let omega = TAU * f;
        let dim = self.dim();
        if dim == 0 {
            return Ok(SmallSignalPoint {
                parent: self,
                frequency,
                omega,
                solution: Vec::new(),
                residual_amperes: ElectricCurrent::from_base(0.),
                residual_volts: ElectricPotential::from_base(0.),
            });
        }

        self.stamp_values(omega, &mut ws.pattern);
        for row in 0..dim {
            let m_re = ws.pattern.row_max(2 * row).ok_or(MnaError::Arithmetic)?;
            let m_im = ws
                .pattern
                .row_max(2 * row + 1)
                .ok_or(MnaError::Arithmetic)?;
            let m = m_re.max(m_im);
            if m == 0. {
                return Err(MnaError::RankDeficient.into());
            }
            let inv = power_of_two(m).recip();
            if !inv.is_finite() {
                return Err(MnaError::Arithmetic.into());
            }
            ws.scales[2 * row] = inv;
            ws.scales[2 * row + 1] = inv;
        }
        ws.pattern.scale_rows(&ws.scales);

        self.fill_rhs(&mut ws.rhs_c, &mut ws.rhs_raw);
        for ((dst, &b), &s) in ws.rhs_scaled.iter_mut().zip(&ws.rhs_raw).zip(&ws.scales) {
            *dst = b * s;
        }

        let need_factor = match ws.replay.as_mut() {
            Some(replay) => !replay.refresh(&ws.pattern),
            None => true,
        };
        if need_factor {
            ws.replay = Some(Replay::new(&ws.pattern)?);
        }
        let replay = ws.replay.as_mut().expect("replay initialized");
        replay.solve(&ws.rhs_scaled, &mut ws.x);
        if ws.x.iter().any(|v| !v.is_finite()) {
            return Err(MnaError::Arithmetic.into());
        }

        self.eval_ax_and_scale(omega, &ws.x, &mut ws.ax, &mut ws.row_scale);
        let mut worst_rel = self.max_rel_residual(&ws.rhs_c, &ws.ax, &ws.row_scale);
        if worst_rel > 1e-2 {
            for _ in 0..2 {
                for r in 0..dim {
                    let err = ws.rhs_c[r] - ws.ax[r];
                    ws.res[2 * r] = err.re * ws.scales[2 * r];
                    ws.res[2 * r + 1] = err.im * ws.scales[2 * r + 1];
                }
                replay.solve(&ws.res, &mut ws.dx);
                if ws.dx.iter().any(|v| !v.is_finite()) {
                    break;
                }
                let mut finite = true;
                for ((dst, &x_i), &d_i) in ws.trial.iter_mut().zip(&ws.x).zip(&ws.dx) {
                    let v = x_i + d_i;
                    if !v.is_finite() {
                        finite = false;
                        break;
                    }
                    *dst = v;
                }
                if !finite {
                    break;
                }
                self.eval_ax_and_scale(omega, &ws.trial, &mut ws.ax, &mut ws.row_scale);
                let next_rel = self.max_rel_residual(&ws.rhs_c, &ws.ax, &ws.row_scale);
                if next_rel < worst_rel {
                    std::mem::swap(&mut ws.x, &mut ws.trial);
                    worst_rel = next_rel;
                    if worst_rel <= 1e-2 {
                        break;
                    }
                } else {
                    self.eval_ax_and_scale(omega, &ws.x, &mut ws.ax, &mut ws.row_scale);
                    break;
                }
            }
        }

        // Check physical KCL and branch-voltage residuals against options.
        let mut residual_amperes = 0_f64;
        let mut residual_volts = 0_f64;
        let i_abs = self.limits.current_absolute.into_base();
        let v_abs = self.limits.voltage_absolute.into_base();
        let rel = self.limits.relative.into_base();

        for row in 0..dim {
            let diff = (ws.ax[row] - ws.rhs_c[row]).norm();
            let b_norm = ws.rhs_c[row].norm();
            if !diff.is_finite() {
                return Err(MnaError::Arithmetic.into());
            }
            if row < self.nodes {
                residual_amperes = residual_amperes.max(diff);
                let limit = i_abs + rel * (ws.row_scale[row] + b_norm);
                if diff > limit {
                    return Err(MnaError::CurrentBalance {
                        node: row + 1,
                        residual: ElectricCurrent::from_base(diff),
                        limit: ElectricCurrent::from_base(limit),
                    }
                    .into());
                }
            } else {
                residual_volts = residual_volts.max(diff);
                let limit = v_abs + rel * (ws.row_scale[row] + b_norm);
                if diff > limit {
                    let part = self.branches[row - self.nodes];
                    return Err(MnaError::SourceVoltage {
                        part,
                        residual: ElectricPotential::from_base(diff),
                        limit: ElectricPotential::from_base(limit),
                    }
                    .into());
                }
            }
        }

        let solution = (0..dim)
            .map(|i| Complex64::new(ws.x[2 * i], ws.x[2 * i + 1]))
            .collect();

        Ok(SmallSignalPoint {
            parent: self,
            frequency,
            omega,
            solution,
            residual_amperes: ElectricCurrent::from_base(residual_amperes),
            residual_volts: ElectricPotential::from_base(residual_volts),
        })
    }

    /// Solve the linearized complex MNA equations at `frequency`.
    pub fn solve(&self, frequency: Frequency) -> Result<SmallSignalPoint<'_>, NonlinearError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.) {
            return Err(MnaError::InvalidOptions.into());
        }
        let dim = self.dim();
        if dim == 0 {
            return Ok(SmallSignalPoint {
                parent: self,
                frequency,
                omega: TAU * f,
                solution: Vec::new(),
                residual_amperes: ElectricCurrent::from_base(0.),
                residual_volts: ElectricPotential::from_base(0.),
            });
        }
        let pattern = self.build_pattern()?;
        let mut ws = AcWorkspace::new(dim, pattern);
        self.solve_with(frequency, &mut ws)
    }

    /// Evaluate the small-signal solution across a sequence of frequencies, reusing sparse
    /// symbolic ordering and workspace buffers across points.
    pub fn sweep(
        &self,
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<Vec<SmallSignalPoint<'_>>, NonlinearError> {
        let dim = self.dim();
        if dim == 0 {
            return frequencies.into_iter().map(|f| self.solve(f)).collect();
        }
        let pattern = self.build_pattern()?;
        let mut ws = AcWorkspace::new(dim, pattern);
        frequencies
            .into_iter()
            .map(|f| self.solve_with(f, &mut ws))
            .collect()
    }
}

/// Complex solution of the linearized circuit at one AC frequency.
pub struct SmallSignalPoint<'a> {
    parent: &'a SmallSignal<'a, 'a>,
    frequency: Frequency,
    omega: f64,
    solution: Vec<Complex64>,
    residual_amperes: ElectricCurrent,
    residual_volts: ElectricPotential,
}

impl<'a> SmallSignalPoint<'a> {
    /// Evaluation frequency.
    #[must_use]
    pub fn frequency(&self) -> Frequency {
        self.frequency
    }

    /// Complex phasor node voltage for `name` (`"0"` and `"gnd"` return zero).
    #[must_use]
    pub fn voltage(&self, name: &str) -> Option<ElectricPotential<Complex64>> {
        if name == "0" || name.eq_ignore_ascii_case("gnd") {
            return Some(ElectricPotential::from_base(Complex64::new(0., 0.)));
        }
        let names = &self.parent.net.circuit.names;
        (1..names.len())
            .find(|&i| names.get(i).eq_ignore_ascii_case(name))
            .map(|i| ElectricPotential::from_base(self.solution[i - 1]))
    }

    /// Complex phasor current from positive to negative terminal of linear part `name`.
    #[must_use]
    pub fn current(&self, name: &str) -> Option<ElectricCurrent<Complex64>> {
        let circuit = &self.parent.net.circuit;
        let index = (0..circuit.parts.len())
            .find(|&i| circuit.part_names.get(i).eq_ignore_ascii_case(name))?;
        let part = &circuit.parts[index];
        let v = |n: usize| {
            if n == 0 {
                Complex64::new(0., 0.)
            } else {
                self.solution[n - 1]
            }
        };
        let dv = v(part.positive) - v(part.negative);
        let current = match part.element {
            Element::Voltage { .. } | Element::Inductor { .. } => {
                self.solution[self.parent.nodes + self.parent.slot_of_part[&index]]
            }
            Element::Controlled(law) => match circuit.controlled[law] {
                Controlled::VoltageGain(..) | Controlled::Transresistance(..) => {
                    self.solution[self.parent.nodes + self.parent.slot_of_part[&index]]
                }
                Controlled::Transconductance([c, d], g) => (v(c) - v(d)) * g.into_base(),
                Controlled::CurrentGain(source, gain) => {
                    self.solution[self.parent.nodes + source] * gain.into_base()
                }
            },
            Element::Resistor { branch } => dv * circuit.branches[branch].conductance.into_base(),
            Element::Capacitor { farads } => {
                dv * Complex64::new(0., self.omega * farads.into_base())
            }
            Element::Current { .. } => self.parent.ac_sources[index],
        };
        Some(ElectricCurrent::from_base(current))
    }

    /// Largest physical KCL nodal current residual magnitude.
    #[must_use]
    pub fn residual_amperes(&self) -> ElectricCurrent {
        self.residual_amperes
    }

    /// Largest physical branch-equation voltage residual magnitude.
    #[must_use]
    pub fn residual_volts(&self) -> ElectricPotential {
        self.residual_volts
    }
}
