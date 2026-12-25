//! Small-signal AC linearization around a converged nonlinear DC operating point.
use super::device::Model;
use super::{
    MnaError, MnaOptions, NewtonOptions, NonlinearCircuit, NonlinearError, NonlinearPoint,
};
use crate::device::Controlled;
use crate::{ElectricCurrent, ElectricPotential, Element};
use electra_ac::{Complex64, Frequency};
use std::collections::HashMap;
use std::f64::consts::TAU;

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
    g_mat: Vec<f64>,
    c_mat: Vec<f64>,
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

        let mut g_mat = vec![0.; dim * dim];
        let mut c_mat = vec![0.; dim * dim];

        let stamp_two = |mat: &mut [f64], a: usize, b: usize, val: f64| {
            if val == 0. {
                return;
            }
            if a != 0 {
                let ia = a - 1;
                mat[ia * dim + ia] += val;
                if b != 0 {
                    let ib = b - 1;
                    mat[ia * dim + ib] -= val;
                }
            }
            if b != 0 {
                let ib = b - 1;
                mat[ib * dim + ib] += val;
                if a != 0 {
                    let ia = a - 1;
                    mat[ib * dim + ia] -= val;
                }
            }
        };

        let stamp_quad =
            |mat: &mut [f64], from: usize, to: usize, ctrl_p: usize, ctrl_n: usize, val: f64| {
                if val == 0. {
                    return;
                }
                for (r, s_r) in [(from, 1.), (to, -1.)] {
                    if r == 0 {
                        continue;
                    }
                    let ir = r - 1;
                    for (c, s_c) in [(ctrl_p, 1.), (ctrl_n, -1.)] {
                        if c != 0 {
                            mat[ir * dim + (c - 1)] += s_r * s_c * val;
                        }
                    }
                }
            };

        for (index, part) in circuit.parts.iter().enumerate() {
            let (x, y) = (part.positive, part.negative);
            match part.element {
                Element::Resistor { branch } => {
                    stamp_two(
                        &mut g_mat,
                        x,
                        y,
                        circuit.branches[branch].conductance.into_base(),
                    );
                }
                Element::Capacitor { farads } => {
                    stamp_two(&mut c_mat, x, y, farads.into_base());
                }
                Element::Voltage { .. } | Element::Inductor { .. } => {
                    let row = nodes + slot_of_part[&index];
                    if x != 0 {
                        g_mat[row * dim + (x - 1)] += 1.;
                        g_mat[(x - 1) * dim + row] += 1.;
                    }
                    if y != 0 {
                        g_mat[row * dim + (y - 1)] -= 1.;
                        g_mat[(y - 1) * dim + row] -= 1.;
                    }
                    if let Element::Inductor { henries } = part.element {
                        c_mat[row * dim + row] -= henries.into_base();
                    }
                }
                Element::Current { .. } => {}
                Element::Controlled(law) => match circuit.controlled[law] {
                    Controlled::VoltageGain([c, d], gain) => {
                        let row = nodes + slot_of_part[&index];
                        if x != 0 {
                            g_mat[row * dim + (x - 1)] += 1.;
                            g_mat[(x - 1) * dim + row] += 1.;
                        }
                        if y != 0 {
                            g_mat[row * dim + (y - 1)] -= 1.;
                            g_mat[(y - 1) * dim + row] -= 1.;
                        }
                        if c != 0 {
                            g_mat[row * dim + (c - 1)] -= gain.into_base();
                        }
                        if d != 0 {
                            g_mat[row * dim + (d - 1)] += gain.into_base();
                        }
                    }
                    Controlled::Transresistance(source, ohms) => {
                        let row = nodes + slot_of_part[&index];
                        if x != 0 {
                            g_mat[row * dim + (x - 1)] += 1.;
                            g_mat[(x - 1) * dim + row] += 1.;
                        }
                        if y != 0 {
                            g_mat[row * dim + (y - 1)] -= 1.;
                            g_mat[(y - 1) * dim + row] -= 1.;
                        }
                        g_mat[row * dim + (nodes + source)] -= ohms.into_base();
                    }
                    Controlled::Transconductance([c, d], siemens) => {
                        stamp_quad(&mut g_mat, x, y, c, d, siemens.into_base());
                    }
                    Controlled::CurrentGain(source, gain) => {
                        let col = nodes + source;
                        let g = gain.into_base();
                        if x != 0 {
                            g_mat[(x - 1) * dim + col] += g;
                        }
                        if y != 0 {
                            g_mat[(y - 1) * dim + col] -= g;
                        }
                    }
                },
            }
        }

        let v_dc = &dc.linear.probes.volts;
        let node_v = |n: usize| v_dc[n].1.into_base();

        let stamp_device_g = |mat: &mut [f64], dev_nodes: &[usize], slope: &[&[f64]]| {
            for (&r, row_slopes) in dev_nodes.iter().zip(slope) {
                if r == 0 {
                    continue;
                }
                for (&c, &g) in dev_nodes.iter().zip(row_slopes.iter()) {
                    if c != 0 {
                        mat[(r - 1) * dim + (c - 1)] += g;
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
                stamp_device_g(&mut g_mat, &d.nodes, &slope);
                stamp_two(&mut c_mat, a, b, c_j);
            } else {
                stamp_two(&mut g_mat, a, b, leakage);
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
            stamp_device_g(&mut g_mat, &bjt.nodes, &slope);
            let vbe = ElectricPotential::from_base(volts[2]);
            let vbc = ElectricPotential::from_base(volts[2] - volts[0]);
            let vbc_outer = ElectricPotential::from_base(volts[1] - volts[0]);
            let q = bjt.model.charge(vbe, vbc).ok_or(MnaError::Arithmetic)?;
            let q_out = bjt
                .model
                .outer_charge(vbc_outer)
                .ok_or(MnaError::Arithmetic)?;
            stamp_two(&mut c_mat, b_in, e, q.emitter.capacitance.into_base());
            stamp_quad(&mut c_mat, b_in, e, b_in, c, q.emitter_transfer.into_base());
            stamp_two(&mut c_mat, b_in, c, q.collector.capacitance.into_base());
            stamp_two(&mut c_mat, b_out, c, q_out.capacitance.into_base());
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
            stamp_device_g(&mut g_mat, &mos.nodes, &slope);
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
            stamp_device_g(&mut g_mat, &pm.nodes, &slope);
            let pt = pm
                .model
                .at(
                    ElectricPotential::from_base(volts[1]),
                    ElectricPotential::from_base(volts[0]),
                )
                .ok_or(MnaError::Arithmetic)?;
            let q = pm.model.charge(pt.channel).ok_or(MnaError::Arithmetic)?;
            stamp_two(&mut c_mat, g, s, q.gate_source.capacitance.into_base());
            stamp_two(&mut c_mat, g, d, q.gate_drain.capacitance.into_base());
            stamp_two(&mut c_mat, d, s, q.drain_source.capacitance.into_base());
        }

        Ok(Self {
            net,
            dc,
            limits,
            nodes,
            branches,
            slot_of_part,
            g_mat,
            c_mat,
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

    /// Solve the linearized complex MNA equations at `frequency`.
    pub fn solve(&self, frequency: Frequency) -> Result<SmallSignalPoint<'_>, NonlinearError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.) {
            return Err(MnaError::InvalidOptions.into());
        }
        let omega = TAU * f;
        let dim = self.nodes + self.branches.len();
        let circuit = &self.net.circuit;

        let mut a = vec![Complex64::new(0., 0.); dim * dim];
        for (dst, (&g, &c)) in a.iter_mut().zip(self.g_mat.iter().zip(&self.c_mat)) {
            *dst = Complex64::new(g, omega * c);
        }
        for d in &self.rs_diodes {
            let y = d.admittance(omega);
            let [x, y_n] = d.nodes;
            if x != 0 {
                a[(x - 1) * dim + (x - 1)] += y;
                if y_n != 0 {
                    a[(x - 1) * dim + (y_n - 1)] -= y;
                }
            }
            if y_n != 0 {
                a[(y_n - 1) * dim + (y_n - 1)] += y;
                if x != 0 {
                    a[(y_n - 1) * dim + (x - 1)] -= y;
                }
            }
        }

        let mut rhs = vec![Complex64::new(0., 0.); dim];
        for (index, (part, &val)) in circuit.parts.iter().zip(&self.ac_sources).enumerate() {
            if val == Complex64::new(0., 0.) {
                continue;
            }
            match part.element {
                Element::Voltage { .. } => {
                    rhs[self.nodes + self.slot_of_part[&index]] = val;
                }
                Element::Current { .. } => {
                    if part.positive != 0 {
                        rhs[part.positive - 1] -= val;
                    }
                    if part.negative != 0 {
                        rhs[part.negative - 1] += val;
                    }
                }
                _ => {}
            }
        }

        let x = if dim == 0 {
            Vec::new()
        } else {
            solve_complex_lu(dim, &a, &rhs)?
        };

        // Check physical KCL and branch-voltage residuals against options.
        let mut residual_amperes = 0_f64;
        let mut residual_volts = 0_f64;
        let i_abs = self.limits.current_absolute.into_base();
        let v_abs = self.limits.voltage_absolute.into_base();
        let rel = self.limits.relative.into_base();

        for row in 0..dim {
            let mut ax = Complex64::new(0., 0.);
            let mut scale = 0_f64;
            for col in 0..dim {
                let term = a[row * dim + col] * x[col];
                ax += term;
                scale += term.norm();
            }
            let diff = (ax - rhs[row]).norm();
            let b_norm = rhs[row].norm();
            if !diff.is_finite() {
                return Err(MnaError::Arithmetic.into());
            }
            if row < self.nodes {
                residual_amperes = residual_amperes.max(diff);
                let limit = i_abs + rel * (scale + b_norm);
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
                let limit = v_abs + rel * (scale + b_norm);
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

        Ok(SmallSignalPoint {
            parent: self,
            frequency,
            omega,
            solution: x,
            residual_amperes: ElectricCurrent::from_base(residual_amperes),
            residual_volts: ElectricPotential::from_base(residual_volts),
        })
    }

    /// Evaluate the small-signal solution across a sequence of frequencies.
    pub fn sweep(
        &self,
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<Vec<SmallSignalPoint<'_>>, NonlinearError> {
        frequencies.into_iter().map(|f| self.solve(f)).collect()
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

/// Dense complex Gaussian elimination with row equilibration and partial pivoting.
fn solve_complex_lu(
    dim: usize,
    a_flat: &[Complex64],
    rhs: &[Complex64],
) -> Result<Vec<Complex64>, MnaError> {
    let mut a = a_flat.to_vec();
    let mut b = rhs.to_vec();

    // Equilibrate rows by their maximum entry norm.
    for row in 0..dim {
        let mut row_max = 0_f64;
        for col in 0..dim {
            let n = a[row * dim + col].norm();
            if !n.is_finite() {
                return Err(MnaError::Arithmetic);
            }
            row_max = row_max.max(n);
        }
        if row_max == 0. {
            return Err(MnaError::RankDeficient);
        }
        let inv = row_max.recip();
        for col in 0..dim {
            a[row * dim + col] *= inv;
        }
        b[row] *= inv;
    }

    for k in 0..dim {
        let mut pivot_row = k;
        let mut pivot_norm = a[k * dim + k].norm();
        for r in (k + 1)..dim {
            let n = a[r * dim + k].norm();
            if n > pivot_norm {
                pivot_norm = n;
                pivot_row = r;
            }
        }
        if !pivot_norm.is_finite() || pivot_norm < 1e-15 {
            return Err(MnaError::RankDeficient);
        }
        if pivot_row != k {
            for col in k..dim {
                a.swap(k * dim + col, pivot_row * dim + col);
            }
            b.swap(k, pivot_row);
        }
        let pivot = a[k * dim + k];
        for r in (k + 1)..dim {
            let factor = a[r * dim + k] / pivot;
            if factor == Complex64::new(0., 0.) {
                continue;
            }
            a[r * dim + k] = Complex64::new(0., 0.);
            for col in (k + 1)..dim {
                let sub = factor * a[k * dim + col];
                a[r * dim + col] -= sub;
            }
            let sub_b = factor * b[k];
            b[r] -= sub_b;
        }
    }

    let mut x = vec![Complex64::new(0., 0.); dim];
    for k in (0..dim).rev() {
        let mut sum = b[k];
        for col in (k + 1)..dim {
            sum -= a[k * dim + col] * x[col];
        }
        let val = sum / a[k * dim + k];
        if !(val.re.is_finite() && val.im.is_finite()) {
            return Err(MnaError::Arithmetic);
        }
        x[k] = val;
    }
    Ok(x)
}
