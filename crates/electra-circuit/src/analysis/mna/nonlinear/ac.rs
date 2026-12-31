//! Small-signal response around a DC operating point.
//!
//! The devices give the slopes of their currents and of their charges at the operating
//! point. Together with the linear parts they form `(G + jωC) x = b`. The real and the
//! imaginary part of each unknown are two unknowns of a real system, so the sparse factor of
//! the other analyses solves it, and every frequency of a sweep keeps the first pivot order.
use super::circuit::{
    Placed, PlacedBehavioral, PlacedPlugin, strip_nport_dc_placeholders,
    strip_tline_dc_placeholders,
};
use super::device::Model;
use super::nport::TouchstoneNPortSpec;
use super::tline::TransmissionLine;
use super::{
    MnaError, MnaOptions, NewtonOptions, NonlinearCircuit, NonlinearError, NonlinearPoint,
};
use crate::analysis::mna::System;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::{Circuit, ElectricCurrent, ElectricPotential, Element, SourceValue};
use aequitas::systems::si::quantities::AngularFrequency;
use athena_core::LinearOperator;
use electra_ac::{Complex64, Frequency};

/// Solutions of the same factor, each for the remainder of the last one.
const REFINEMENTS: usize = 4;
const ZERO: Complex64 = Complex64::new(0., 0.);

/// Phasor of an independent source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AcExcitation {
    /// Voltage of a voltage source.
    Voltage(ElectricPotential<Complex64>),
    /// Current from the positive to the negative terminal through a current source.
    Current(ElectricCurrent<Complex64>),
}

/// Coefficient of the equations. The rows are normalized, the unknowns are too.
#[derive(Clone, Copy)]
pub(crate) struct Stamp {
    pub row: u32,
    pub column: u32,
    /// Conductance part.
    pub steady: f64,
    /// Part that grows with the angular frequency.
    pub moving: f64,
    /// What rounding took from the sums of both.
    pub rest: [f64; 2],
}

/// Frequency-dependent transmission-line wave stamp in [`SmallSignal`].
#[derive(Clone, Copy)]
pub(crate) struct AcTline {
    pub nodes: [usize; 4],
    pub spec: TransmissionLine,
    /// Two 1-based branch unknown indices `[b1, b2]` representing `Z_ref * [I1, I2]`.
    pub branches: [usize; 2],
}

/// Frequency-dependent tabulated Touchstone N-port wave stamp in [`SmallSignal`].
#[derive(Clone)]
pub(crate) struct AcNPort {
    pub name: String,
    pub ports: Vec<[usize; 2]>,
    pub spec: TouchstoneNPortSpec,
    /// `N` 1-based branch unknown indices representing `u_k = sqrt(Z_{0,k}) * I_k`.
    pub branches: Vec<usize>,
    /// `1 / sqrt(Z_{0,k})` for each port.
    pub inv_sqrt_z0: Vec<f64>,
}

/// Linear equations of a circuit around its DC operating point.
///
/// ```
/// use electra_ac::{Complex64, Frequency};
/// use electra_circuit::nonlinear::{AcExcitation, NonlinearCircuit};
/// use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
/// use electra_circuit::{Dimensionless, ElectricCurrent, ElectricPotential, Time, parse};
///
/// let junction = JunctionDiode::new(
///     ElectricCurrent::from_base(1e-12),
///     Dimensionless::from_base(1.),
///     ThermodynamicTemperature::from_base(300.15),
/// ).unwrap();
/// let diode = DiodeModel::new(junction).with_transit(Time::from_base(10e-9)).unwrap();
/// let mut net = NonlinearCircuit::new(parse("I1 0 a 1m\nR1 a 0 1meg")?);
/// net.diode("D1", ["a", "0"], &diode)?;
/// let one = AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(1., 0.)));
/// let ac = net.small_signal(Default::default())?.with_source("I1", one)?;
/// // The slope resistance of 25.9 Ω at 1 mA, and 10 ns behind it.
/// let slow = ac.solve(Frequency::from_base(1.))?.voltage("a").unwrap().into_base();
/// let fast = ac.solve(Frequency::from_base(1e9))?.voltage("a").unwrap().into_base();
/// assert!((slow.norm() - 25.9).abs() < 0.1);
/// assert!((slow / fast).norm() > 60.);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct SmallSignal<'c, 'm> {
    pub(crate) net: &'c NonlinearCircuit<'m>,
    pub(super) dc: NonlinearPoint<'c>,
    limits: MnaOptions,
    pub(crate) stamps: Vec<Stamp>,
    /// Distributed transmission-line wave blocks stamped per frequency via `Line::at`.
    pub(crate) tlines: Vec<AcTline>,
    /// Tabulated Touchstone N-port wave blocks stamped per frequency via `s_at`.
    pub(crate) nports: Vec<AcNPort>,
    /// Volt or ampere for one unit of each unknown, and ampere or volt for that of each row.
    pub(crate) units: [Vec<f64>; 2],
    /// Nodes with the reference and with those inside the devices.
    pub(crate) nodes: usize,
    /// Voltage-defined branch of each part that has one.
    pub(crate) branches: Vec<Option<usize>>,
    /// Opened `PowerMosfet` (VDMOS) channel terms `(name, inner_drain, inner_source, i_ch, beta)`
    /// for exact DC adjoint `BETA` sensitivity (automatically accounting for `RD`/`RS`).
    power_mosfet_beta_terms: Vec<(String, usize, usize, f64, f64)>,
    pub(super) sources: Vec<Complex64>,
}

/// Slopes of the currents and charges of devices at an operating point.
fn stamp_devices<M: Model<N>, const N: usize>(
    devices: &[Placed<M, N>],
    volts: &[f64],
    leakage: f64,
    add: &mut dyn FnMut(usize, usize, [f64; 2]),
) -> Option<()> {
    for device in devices {
        let across = device.nodes.map(|n| volts[n] - volts[device.nodes[N - 1]]);
        let load = device.model.shunted(&across, leakage)?;
        let stored = device.model.stored(&across)?;
        for ((&row, slopes), charges) in device.nodes.iter().zip(&load.slope).zip(&stored.slope) {
            for ((&column, &g), &c) in device.nodes.iter().zip(slopes).zip(charges) {
                add(row, column, [g, c]);
            }
        }
    }
    Some(())
}

fn stamp_plugins(
    plugins: &[PlacedPlugin],
    volts: &[f64],
    leakage: f64,
    add: &mut dyn FnMut(usize, usize, [f64; 2]),
) -> Option<()> {
    for device in plugins {
        let m = device.nodes.len();
        let last = volts[device.nodes[m - 1]];
        let across: Vec<f64> = device.nodes.iter().map(|&n| volts[n] - last).collect();
        let mut load = device.model.load(&across)?;
        if !load.is_valid(m) {
            return None;
        }
        if leakage != 0.0 {
            for &[a, b] in device.model.junctions() {
                load.jacobian[a * m + a] += leakage;
                load.jacobian[a * m + b] -= leakage;
                load.jacobian[b * m + a] -= leakage;
                load.jacobian[b * m + b] += leakage;
            }
        }
        let stored = device.model.stored(&across)?;
        if !stored.is_valid(m, device.model.stores().len()) {
            return None;
        }
        for (r, &row) in device.nodes.iter().enumerate() {
            let g_row = &load.jacobian[r * m..(r + 1) * m];
            let c_row = &stored.capacitance[r * m..(r + 1) * m];
            for ((&column, &g), &c) in device.nodes.iter().zip(g_row).zip(c_row) {
                add(row, column, [g, c]);
            }
        }
    }
    Some(())
}

fn stamp_behaviorals(
    devices: &[PlacedBehavioral],
    volts: &[f64],
    add: &mut dyn FnMut(usize, usize, [f64; 2]),
) -> Option<()> {
    for dev in devices {
        let ctrl_v: Vec<f64> = dev.controls.iter().map(|&n| volts[n]).collect();
        let (_, grad) = dev.expr.eval_with_grad_controls(&ctrl_v, 0.0)?;
        for (&col, &g) in dev.controls.iter().zip(&grad) {
            add(dev.plus, col, [g, 0.]);
            add(dev.minus, col, [-g, 0.]);
        }
    }
    Some(())
}

/// Equations of one circuit at changing frequencies.
pub(super) struct Work {
    matrix: Pattern,
    factor: Option<Replay>,
    pub(super) rhs: Vec<f64>,
    residual: Vec<f64>,
    scale: Vec<f64>,
    step: Vec<f64>,
}

/// Frequency-evaluated distributed/tabulated element data paired with the factored matrix.
pub(super) struct FactoredAt {
    pub(super) angular: f64,
    pub(super) tline_ports: Vec<electra_ac::interconnect::TwoPort>,
    pub(super) nport_s: Vec<Vec<Complex64>>,
}

impl<'c, 'm> SmallSignal<'c, 'm> {
    pub(super) fn new(
        net: &'c NonlinearCircuit<'m>,
        options: NewtonOptions,
    ) -> Result<Self, NonlinearError> {
        let dc = net.operating_point(options)?;
        let volts = dc.linear.probes.volts.iter();
        let volts: Vec<f64> = volts.map(|(_, v)| v.into_base()).collect();
        let (mut open, volts) = net.net.open(&volts).ok_or(MnaError::Arithmetic)?;
        strip_tline_dc_placeholders(&mut open.circuit, &open.tlines);
        strip_nport_dc_placeholders(&mut open.circuit, &open.nports);
        let circuit = &open.circuit;
        let system = System::new(circuit, u32::MAX as usize, &open.paths())?;
        let nodes = system.node_count();
        let base_order = system.dimension();
        let mut stamps = Vec::new();
        system.coefficients(|row, column, value| {
            stamps.push((row, column, [value, 0.]));
        });
        // Rows of nodes count currents in the unit of the node, those of branches volts.
        let mut rows = vec![1.; base_order];
        let mut columns = vec![1.; base_order];
        for (node, unit) in rows.iter_mut().enumerate().take(nodes).skip(1) {
            *unit = system.unit(node);
        }
        for (branch, source) in system.sources.iter().enumerate() {
            columns[nodes + branch] = source.current_unit.into_base();
        }
        let mut ac_tlines = Vec::with_capacity(open.tlines.len());
        for line in &open.tlines {
            let b1 = columns.len();
            let b2 = b1 + 1;
            let z_ref = line.spec.reference_impedance().into_base();
            let inv_z = z_ref.recip();
            // Unknown u_k = Z_ref * I_k has unit `1 / Z_ref` A per 1 V-equivalent unit.
            columns.push(inv_z);
            columns.push(inv_z);
            rows.push(1.0);
            rows.push(1.0);
            let [p1, m1, p2, m2] = line.nodes;
            // Frequency-independent KCL stamps for port currents I1, I2.
            for (node, col, sign) in [(p1, b1, 1.0), (m1, b1, -1.0), (p2, b2, 1.0), (m2, b2, -1.0)]
            {
                if node != 0 {
                    stamps.push((node, col, [sign * inv_z / rows[node], 0.0]));
                }
            }
            ac_tlines.push(AcTline {
                nodes: line.nodes,
                spec: line.spec,
                branches: [b1, b2],
            });
        }
        let mut ac_nports = Vec::with_capacity(open.nports.len());
        for np in &open.nports {
            let n = np.ports.len();
            let mut np_branches = Vec::with_capacity(n);
            let mut inv_sqrt_z0 = Vec::with_capacity(n);
            for (k, &[pk, mk]) in np.ports.iter().enumerate() {
                let bk = columns.len();
                let inv_sz = np.spec.references()[k].into_base().sqrt().recip();
                columns.push(inv_sz);
                rows.push(1.0);
                np_branches.push(bk);
                inv_sqrt_z0.push(inv_sz);
                if pk != 0 {
                    stamps.push((pk, bk, [inv_sz / rows[pk], 0.0]));
                }
                if mk != 0 {
                    stamps.push((mk, bk, [-inv_sz / rows[mk], 0.0]));
                }
            }
            ac_nports.push(AcNPort {
                name: np.name.clone(),
                ports: np.ports.clone(),
                spec: np.spec.clone(),
                branches: np_branches,
                inv_sqrt_z0,
            });
        }
        let mut add = |row: usize, column: usize, [g, c]: [f64; 2]| {
            if row != 0 && column != 0 && (g != 0. || c != 0.) {
                stamps.push((row, column, [g / rows[row], c / rows[row]]));
            }
        };
        let mut next = 0;
        let mut branches = Vec::with_capacity(circuit.parts.len());
        for part in &circuit.parts {
            let branch = circuit.voltage_output(part).then(|| {
                next += 1;
                next - 1
            });
            branches.push(branch);
            match (part.element, branch) {
                (Element::Capacitor { farads }, _) => {
                    let c = farads.into_base();
                    for (row, column, sign) in [
                        (part.positive, part.positive, 1.),
                        (part.positive, part.negative, -1.),
                        (part.negative, part.positive, -1.),
                        (part.negative, part.negative, 1.),
                    ] {
                        add(row, column, [0., sign * c]);
                    }
                }
                (Element::Inductor { henries }, Some(branch)) => {
                    let at = nodes + branch;
                    add(at, at, [0., -henries.into_base() * columns[at]]);
                }
                _ => (),
            }
        }
        for coupling in &open.couplings {
            if let (Some(b1), Some(b2)) = (branches[coupling.first], branches[coupling.second]) {
                let at1 = nodes + b1;
                let at2 = nodes + b2;
                add(at1, at2, [0., -coupling.mutual_henries * columns[at2]]);
                add(at2, at1, [0., -coupling.mutual_henries * columns[at1]]);
            }
        }
        let leakage = options.leakage.into_base();
        stamp_devices(&open.diodes, &volts, leakage, &mut add)
            .and_then(|()| stamp_devices(&open.bipolars, &volts, leakage, &mut add))
            .and_then(|()| stamp_devices(&open.mosfets, &volts, leakage, &mut add))
            .and_then(|()| stamp_devices(&open.ekv_mosfets, &volts, leakage, &mut add))
            .and_then(|()| stamp_devices(&open.psp103_mosfets, &volts, leakage, &mut add))
            .and_then(|()| stamp_devices(&open.power_mosfets, &volts, leakage, &mut add))
            .and_then(|()| stamp_plugins(&open.plugins, &volts, leakage, &mut add))
            .and_then(|()| stamp_behaviorals(&open.behaviorals, &volts, &mut add))
            .ok_or(MnaError::Arithmetic)?;
        let closed = &net.net;
        let power_mosfet_beta_terms = open
            .power_mosfets
            .iter()
            .zip(&closed.power_mosfets)
            .filter_map(|(open_p, closed_p)| {
                let beta = open_p.model.gain();
                if !(beta.is_finite() && beta > 0.0) {
                    return None;
                }
                let [d_in, g, s_in] = open_p.nodes;
                let [id, _, _] = open_p
                    .model
                    .evaluate(volts[g] - volts[s_in], volts[d_in] - volts[s_in]);
                let device = closed.ends.partition_point(|end| *end < closed_p.at);
                let name = closed.names.get(device).to_owned();
                Some((name, d_in, s_in, id, beta))
            })
            .collect();
        Ok(Self {
            net,
            dc,
            limits: MnaOptions {
                current_absolute: options.current_absolute,
                voltage_absolute: options.voltage_absolute,
                relative: options.relative,
                max_iterations: options.max_iterations,
            },
            sources: vec![ZERO; net.net.circuit.parts.len()],
            stamps: merged(stamps),
            tlines: ac_tlines,
            nports: ac_nports,
            units: [columns, rows],
            nodes,
            branches,
            power_mosfet_beta_terms,
        })
    }

    /// The DC operating point.
    #[must_use]
    pub fn dc(&self) -> &NonlinearPoint<'c> {
        &self.dc
    }

    /// Active MOSFET (`EkvMosfet` and Level-1 `Mosfet`) DC channel terms
    /// `(device_name, drain_node, source_node, channel_current, beta)` for single-solve
    /// DC adjoint sensitivity `dV_out / d(beta) = -(lambda_D - lambda_S) * I_D / beta`.
    pub(crate) fn mosfet_dc_beta_terms(&self) -> Vec<(String, usize, usize, f64, f64)> {
        let closed = &self.net.net;
        let v_dc = |node: usize| -> f64 {
            if node == 0 {
                0.0
            } else {
                self.dc
                    .voltage(closed.circuit.names.get(node))
                    .map_or(0.0, |v| v.into_base())
            }
        };
        let dev_name = |at: usize| {
            let device = closed.ends.partition_point(|end| *end < at);
            closed.names.get(device).to_owned()
        };
        let mut terms = Vec::with_capacity(
            closed.mosfets.len()
                + closed.ekv_mosfets.len()
                + closed.psp103_mosfets.len()
                + closed.plugins.len()
                + self.power_mosfet_beta_terms.len(),
        );
        for m in &closed.mosfets {
            let [d, g, b, s] = m.nodes;
            let vs = v_dc(s);
            let beta = m.model.effective_gain();
            if beta > 0.0
                && let Some([channel, _]) =
                    m.model.evaluate([v_dc(g) - vs, v_dc(d) - vs, v_dc(b) - vs])
            {
                terms.push((dev_name(m.at), d, s, channel[0], beta));
            }
        }
        for m in &closed.ekv_mosfets {
            let [d, g, b, s] = m.nodes;
            let vs = v_dc(s);
            let beta = m.model.effective_gain().into_base();
            if beta > 0.0 {
                let raw = m
                    .model
                    .evaluate_raw([v_dc(g) - vs, v_dc(d) - vs, v_dc(b) - vs]);
                terms.push((dev_name(m.at), d, s, raw.id, beta));
            }
        }
        for m in &closed.psp103_mosfets {
            let [d, g, b, s] = m.nodes;
            let vs = v_dc(s);
            let beta = m.model.effective_gain().into_base();
            if beta > 0.0 {
                let raw = m
                    .model
                    .evaluate_raw([v_dc(g) - vs, v_dc(d) - vs, v_dc(b) - vs]);
                terms.push((dev_name(m.at), d, s, raw.id, beta));
            }
        }
        for p in &closed.plugins {
            let m = p.nodes.len();
            let v_ref = v_dc(p.nodes[m - 1]);
            let volts: Vec<f64> = p.nodes.iter().map(|&n| v_dc(n) - v_ref).collect();
            if let Some((d_idx, s_idx, id, beta)) = p.model.dc_beta_term(&volts)
                && d_idx < m
                && s_idx < m
                && beta.is_finite()
                && beta > 0.0
            {
                terms.push((p.name.clone(), p.nodes[d_idx], p.nodes[s_idx], id, beta));
            }
        }
        terms.extend(self.power_mosfet_beta_terms.iter().cloned());
        terms
    }

    /// Set the phasor of an independent source, found without regard to ASCII case. Every
    /// source starts at zero.
    pub fn set_source(
        &mut self,
        name: &str,
        excitation: AcExcitation,
    ) -> Result<(), NonlinearError> {
        let circuit = &self.net.net.circuit;
        let fault = |reason: &str| Err(NonlinearError::Source(format!("{name}: {reason}")));
        let Some(at) = position(circuit.part_names.iter(), name) else {
            return fault("no such source");
        };
        let phasor = match (circuit.parts[at].element, excitation) {
            (Element::Voltage { .. }, AcExcitation::Voltage(v)) => v.into_base(),
            (Element::Current { .. }, AcExcitation::Current(i)) => i.into_base(),
            (Element::Voltage { .. }, _) => return fault("a voltage source takes a voltage"),
            (Element::Current { .. }, _) => return fault("a current source takes a current"),
            _ => return fault("not an independent source"),
        };
        if !phasor.is_finite() {
            return fault("the phasor must be finite");
        }
        self.sources[at] = phasor;
        Ok(())
    }

    /// The same equations with the phasor of one source set.
    pub fn with_source(
        mut self,
        name: &str,
        excitation: AcExcitation,
    ) -> Result<Self, NonlinearError> {
        self.set_source(name, excitation)?;
        Ok(self)
    }

    /// Solve at one frequency. [`SmallSignal::sweep`] is faster for many.
    pub fn solve(&self, frequency: Frequency) -> Result<SmallSignalPoint<'_>, NonlinearError> {
        self.at(&mut self.work()?, frequency)
    }

    /// Solve at one frequency with a single temporarily applied source excitation, returning
    /// the physical unknown vector (reference first, then nodes, then voltage/inductor branches).
    pub(crate) fn solve_with_single_source(
        &self,
        name: &str,
        excitation: AcExcitation,
        frequency: Frequency,
    ) -> Result<Vec<Complex64>, NonlinearError> {
        let circuit = &self.net.net.circuit;
        let fault = |reason: &str| Err(NonlinearError::Source(format!("{name}: {reason}")));
        let Some(at) = position(circuit.part_names.iter(), name) else {
            return fault("no such source");
        };
        let phasor = match (circuit.parts[at].element, excitation) {
            (Element::Voltage { .. }, AcExcitation::Voltage(v)) => v.into_base(),
            (Element::Current { .. }, AcExcitation::Current(i)) => i.into_base(),
            (Element::Voltage { .. }, _) => return fault("a voltage source takes a voltage"),
            (Element::Current { .. }, _) => return fault("a current source takes a current"),
            _ => return fault("not an independent source"),
        };
        if !phasor.is_finite() {
            return fault("the phasor must be finite");
        }
        let mut temp_sources = vec![ZERO; self.sources.len()];
        temp_sources[at] = phasor;
        let tmp = SmallSignal {
            net: self.net,
            dc: NonlinearPoint {
                linear: crate::analysis::mna::MnaPoint::new(&self.net.net.circuit),
                names: self.dc.names,
                ends: self.dc.ends,
                currents: Vec::new(),
            },
            limits: self.limits,
            stamps: self.stamps.clone(),
            tlines: self.tlines.clone(),
            nports: self.nports.clone(),
            units: self.units.clone(),
            nodes: self.nodes,
            branches: self.branches.clone(),
            power_mosfet_beta_terms: Vec::new(),
            sources: temp_sources,
        };
        let mut work = tmp.work()?;
        let pt = tmp.at(&mut work, frequency)?;
        Ok(pt.solution)
    }

    /// Solve at several frequencies. They share one order of elimination.
    pub fn sweep(
        &self,
        frequencies: impl IntoIterator<Item = Frequency>,
    ) -> Result<Vec<SmallSignalPoint<'_>>, NonlinearError> {
        let mut work = self.work()?;
        let points = frequencies.into_iter();
        points.map(|f| self.at(&mut work, f)).collect()
    }

    pub(super) fn work(&self) -> Result<Work, MnaError> {
        let order = 2 * (self.units[0].len() - 1);
        let matrix = Pattern::new(order, |add| {
            for (row, column) in self.stamps.iter().map(Stamp::place) {
                for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                    add(row + i, column + j);
                }
            }
            for tl in &self.tlines {
                let [p1, m1, p2, m2] = tl.nodes;
                let [b1, b2] = tl.branches;
                for &r in &[b1, b2] {
                    let row = 2 * (r - 1);
                    for &c in &[p1, m1, p2, m2, b1, b2] {
                        if c != 0 {
                            let col = 2 * (c - 1);
                            for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                                add(row + i, col + j);
                            }
                        }
                    }
                }
            }
            for np in &self.nports {
                for &r in &np.branches {
                    let row = 2 * (r - 1);
                    for &[pj, mj] in &np.ports {
                        for c in [pj, mj] {
                            if c != 0 {
                                let col = 2 * (c - 1);
                                for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                                    add(row + i, col + j);
                                }
                            }
                        }
                    }
                    for &bj in &np.branches {
                        let col = 2 * (bj - 1);
                        for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                            add(row + i, col + j);
                        }
                    }
                }
            }
        })?;
        let mut rhs = vec![0.; order];
        let parts = self.net.net.circuit.parts.iter().zip(&self.sources);
        for ((part, phasor), branch) in parts.zip(&self.branches) {
            let mut add = |row: usize, value: Complex64| {
                if row != 0 {
                    let value = value / self.units[1][row];
                    rhs[2 * row - 2] += value.re;
                    rhs[2 * row - 1] += value.im;
                }
            };
            match (part.element, branch) {
                (Element::Voltage { .. }, Some(branch)) => add(self.nodes + branch, *phasor),
                (Element::Current { .. }, _) => {
                    add(part.positive, -*phasor);
                    add(part.negative, *phasor);
                }
                _ => (),
            }
        }
        Ok(Work {
            matrix,
            factor: None,
            residual: vec![0.; order],
            scale: vec![0.; order],
            step: vec![0.; order],
            rhs,
        })
    }

    pub(super) fn factor_at(
        &self,
        work: &mut Work,
        frequency: Frequency,
    ) -> Result<FactoredAt, NonlinearError> {
        let angular = AngularFrequency::from_frequency(frequency).into_base();
        if !(angular.is_finite() && angular >= 0.) {
            return Err(MnaError::InvalidOptions.into());
        }
        work.matrix.clear();
        for stamp in &self.stamps {
            let steady = stamp.steady + stamp.rest[0];
            let moving = angular * (stamp.moving + stamp.rest[1]);
            for value in [steady, steady, -moving, moving] {
                work.matrix.add(value);
            }
        }
        let mut tline_ports = Vec::with_capacity(self.tlines.len());
        for tl in &self.tlines {
            let tp = tl.spec.ac_two_port(frequency).ok_or(MnaError::Arithmetic)?;
            tline_ports.push(tp);
            let [p1, m1, p2, m2] = tl.nodes;
            let [b1, b2] = tl.branches;
            let one = Complex64::new(1.0, 0.0);
            let s11 = tp.reflection;
            let s21 = tp.transmission;
            let row_coeffs = [
                [one - s11, -(one - s11), -s21, s21, -(one + s11), -s21],
                [-s21, s21, one - s11, -(one - s11), -s21, -(one + s11)],
            ];
            let cols = [p1, m1, p2, m2, b1, b2];
            for coeffs in &row_coeffs {
                for (&c, &val) in cols.iter().zip(coeffs) {
                    if c != 0 {
                        for entry in [val.re, val.re, -val.im, val.im] {
                            work.matrix.add(entry);
                        }
                    }
                }
            }
        }
        let mut nport_s = Vec::with_capacity(self.nports.len());
        for np in &self.nports {
            let s_mat = np
                .spec
                .s_at(frequency)
                .map_err(|e| NonlinearError::Source(format!("{}: {e}", np.name)))?;
            let n = np.ports.len();
            for i in 0..n {
                for j in 0..n {
                    let delta = if i == j {
                        Complex64::new(1.0, 0.0)
                    } else {
                        ZERO
                    };
                    let coeff = (delta - s_mat[i * n + j]) * np.inv_sqrt_z0[j];
                    let [pj, mj] = np.ports[j];
                    if pj != 0 {
                        for entry in [coeff.re, coeff.re, -coeff.im, coeff.im] {
                            work.matrix.add(entry);
                        }
                    }
                    if mj != 0 {
                        let neg = -coeff;
                        for entry in [neg.re, neg.re, -neg.im, neg.im] {
                            work.matrix.add(entry);
                        }
                    }
                }
                for j in 0..n {
                    let delta = if i == j {
                        Complex64::new(1.0, 0.0)
                    } else {
                        ZERO
                    };
                    let coeff = -(delta + s_mat[i * n + j]);
                    for entry in [coeff.re, coeff.re, -coeff.im, coeff.im] {
                        work.matrix.add(entry);
                    }
                }
            }
            nport_s.push(s_mat);
        }
        if !work
            .factor
            .as_mut()
            .is_some_and(|f| f.refresh(&work.matrix))
        {
            work.factor = Some(Replay::new(&work.matrix)?);
        }
        Ok(FactoredAt {
            angular,
            tline_ports,
            nport_s,
        })
    }

    pub(super) fn solve_rhs(
        &self,
        work: &mut Work,
        factored: &FactoredAt,
    ) -> Result<(Vec<Complex64>, [f64; 2]), MnaError> {
        let mut x = vec![0.; work.rhs.len()];
        let mut checked = Err(MnaError::RankDeficient);
        for _ in 0..=REFINEMENTS {
            checked = self.check(
                work,
                factored.angular,
                &factored.tline_ports,
                &factored.nport_s,
                &x,
            );
            if checked.is_ok() {
                break;
            }
            if let Some(factor) = &mut work.factor {
                factor.solve(&work.residual, &mut work.step);
            }
            for (x, step) in x.iter_mut().zip(&work.step) {
                *x += step;
            }
        }
        let residuals = checked?;
        let pairs = x.chunks_exact(2).zip(&self.units[0][1..]);
        let solution = std::iter::once(ZERO)
            .chain(pairs.map(|(z, unit)| Complex64::new(z[0], z[1]) * *unit))
            .collect();
        Ok((solution, residuals))
    }

    fn at(
        &self,
        work: &mut Work,
        frequency: Frequency,
    ) -> Result<SmallSignalPoint<'_>, NonlinearError> {
        let factored = self.factor_at(work, frequency)?;
        let (solution, [amperes, volts]) = self.solve_rhs(work, &factored)?;
        Ok(SmallSignalPoint {
            nodes: &self.net.net.circuit,
            branches: &self.branches,
            sources: &self.sources,
            first: self.nodes,
            frequency,
            solution,
            residual_amperes: ElectricCurrent::from_base(amperes),
            residual_volts: ElectricPotential::from_base(volts),
        })
    }

    /// Remainder of every equation, checked against the limits. Returns the largest one of
    /// the nodes and of the branches.
    fn check(
        &self,
        work: &mut Work,
        angular: f64,
        tline_ports: &[electra_ac::interconnect::TwoPort],
        nport_s: &[Vec<Complex64>],
        x: &[f64],
    ) -> Result<[f64; 2], MnaError> {
        let (residual, scale) = (&mut work.residual, &mut work.scale);
        residual.copy_from_slice(&work.rhs);
        for (scale, rhs) in scale.iter_mut().zip(&work.rhs) {
            *scale = rhs.abs();
        }
        for stamp in &self.stamps {
            let (row, column) = stamp.place();
            let moving = angular * stamp.moving;
            let (re, im) = (x[column], x[column + 1]);
            for (row, a, b) in [
                (row, stamp.steady * re, -moving * im),
                (row + 1, stamp.steady * im, moving * re),
            ] {
                residual[row] -= a + b;
                scale[row] += a.abs() + b.abs();
            }
        }
        let one = Complex64::new(1.0, 0.0);
        for (tl, tp) in self.tlines.iter().zip(tline_ports) {
            let [p1, m1, p2, m2] = tl.nodes;
            let [b1, b2] = tl.branches;
            let s11 = tp.reflection;
            let s21 = tp.transmission;
            let row_coeffs = [
                (b1, [one - s11, -(one - s11), -s21, s21, -(one + s11), -s21]),
                (b2, [-s21, s21, one - s11, -(one - s11), -s21, -(one + s11)]),
            ];
            let cols = [p1, m1, p2, m2, b1, b2];
            for (r, coeffs) in &row_coeffs {
                let row = 2 * (*r - 1);
                for (&c, &val) in cols.iter().zip(coeffs) {
                    if c != 0 {
                        let col = 2 * (c - 1);
                        let (re, im) = (x[col], x[col + 1]);
                        for (rr, a, b) in [
                            (row, val.re * re, -val.im * im),
                            (row + 1, val.re * im, val.im * re),
                        ] {
                            residual[rr] -= a + b;
                            scale[rr] += a.abs() + b.abs();
                        }
                    }
                }
            }
        }
        for (np, s_mat) in self.nports.iter().zip(nport_s) {
            let n = np.ports.len();
            for (i, &r) in np.branches.iter().enumerate() {
                let row = 2 * (r - 1);
                for (j, &[pj, mj]) in np.ports.iter().enumerate() {
                    let delta = if i == j { one } else { ZERO };
                    let coeff = (delta - s_mat[i * n + j]) * np.inv_sqrt_z0[j];
                    for (c, val) in [(pj, coeff), (mj, -coeff)] {
                        if c != 0 {
                            let col = 2 * (c - 1);
                            let (re, im) = (x[col], x[col + 1]);
                            for (rr, a, b) in [
                                (row, val.re * re, -val.im * im),
                                (row + 1, val.re * im, val.im * re),
                            ] {
                                residual[rr] -= a + b;
                                scale[rr] += a.abs() + b.abs();
                            }
                        }
                    }
                }
                for (j, &bj) in np.branches.iter().enumerate() {
                    let delta = if i == j { one } else { ZERO };
                    let val = -(delta + s_mat[i * n + j]);
                    let col = 2 * (bj - 1);
                    let (re, im) = (x[col], x[col + 1]);
                    for (rr, a, b) in [
                        (row, val.re * re, -val.im * im),
                        (row + 1, val.re * im, val.im * re),
                    ] {
                        residual[rr] -= a + b;
                        scale[rr] += a.abs() + b.abs();
                    }
                }
            }
        }
        let relative = self.limits.relative.into_base();
        let absolute = [
            self.limits.current_absolute.into_base(),
            self.limits.voltage_absolute.into_base(),
        ];
        let mut largest = [0_f64; 2];
        let mut failed = None;
        for (at, (r, s)) in residual.iter().zip(&*scale).enumerate() {
            let row = at / 2 + 1;
            let (r, s) = (r.abs() * self.units[1][row], s * self.units[1][row]);
            if !(r.is_finite() && s.is_finite()) {
                return Err(MnaError::Arithmetic);
            }
            let kind = usize::from(row >= self.nodes);
            let limit = absolute[kind] + relative * s;
            largest[kind] = largest[kind].max(r);
            if r > limit && failed.is_none() {
                failed = Some(if kind == 0 {
                    MnaError::CurrentBalance {
                        node: row,
                        residual: ElectricCurrent::from_base(r),
                        limit: ElectricCurrent::from_base(limit),
                    }
                } else {
                    let branch = Some(row - self.nodes);
                    let part = self.branches.iter().position(|b| *b == branch);
                    MnaError::SourceVoltage {
                        part: part.unwrap_or_default(),
                        residual: ElectricPotential::from_base(r),
                        limit: ElectricPotential::from_base(limit),
                    }
                });
            }
        }
        failed.map_or(Ok(largest), Err)
    }
}

impl Stamp {
    /// Row and column of the real part.
    fn place(&self) -> (usize, usize) {
        (2 * self.row as usize - 2, 2 * self.column as usize - 2)
    }
}

/// One stamp for each place.
fn merged(mut stamps: Vec<(usize, usize, [f64; 2])>) -> Vec<Stamp> {
    stamps.sort_by_key(|&(row, column, _)| (row, column));
    let mut out: Vec<Stamp> = Vec::with_capacity(stamps.len());
    for (row, column, [g, c]) in stamps {
        let (row, column) = (row as u32, column as u32);
        match out.last_mut() {
            Some(last) if (last.row, last.column) == (row, column) => {
                for ((sum, rest), part) in [&mut last.steady, &mut last.moving]
                    .into_iter()
                    .zip(&mut last.rest)
                    .zip([g, c])
                {
                    let (high, low) = two_sum(*sum, part);
                    (*sum, *rest) = (high, *rest + low);
                }
            }
            _ => out.push(Stamp {
                row,
                column,
                steady: g,
                moving: c,
                rest: [0.; 2],
            }),
        }
    }
    out
}

/// Sum of two numbers and its rounding, exactly (Knuth).
pub(super) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let part = sum - a;
    (sum, (a - (sum - part)) + (b - part))
}

pub(super) fn position<'a>(mut names: impl Iterator<Item = &'a str>, name: &str) -> Option<usize> {
    names.position(|n| n.eq_ignore_ascii_case(name))
}

/// Phasors of all voltages and currents at one frequency.
pub struct SmallSignalPoint<'a> {
    nodes: &'a Circuit,
    branches: &'a [Option<usize>],
    sources: &'a [Complex64],
    /// First branch in `solution`.
    first: usize,
    frequency: Frequency,
    /// Volts of the nodes, reference first, and then amperes of the branches.
    solution: Vec<Complex64>,
    residual_amperes: ElectricCurrent,
    residual_volts: ElectricPotential,
}

impl SmallSignalPoint<'_> {
    /// Frequency of this point.
    #[must_use]
    pub fn frequency(&self) -> Frequency {
        self.frequency
    }

    /// Voltage of a node to the reference.
    #[must_use]
    pub fn voltage(&self, node: &str) -> Option<ElectricPotential<Complex64>> {
        let at = if node.eq_ignore_ascii_case("gnd") {
            0
        } else {
            position(self.nodes.names.iter(), node)?
        };
        Some(ElectricPotential::from_base(self.solution[at]))
    }

    /// Current through a linear part from its positive to its negative terminal.
    #[must_use]
    pub fn current(&self, part: &str) -> Option<ElectricCurrent<Complex64>> {
        let at = position(self.nodes.part_names.iter(), part)?;
        let part = &self.nodes.parts[at];
        let drop = |a: usize, b: usize| self.solution[a] - self.solution[b];
        let across = drop(part.positive, part.negative);
        let current = match (part.element, self.branches[at]) {
            (_, Some(branch)) => self.solution[self.first + branch],
            (Element::Current { .. }, _) => self.sources[at],
            (Element::Resistor { branch }, _) => {
                across * self.nodes.branches[branch].conductance.into_base()
            }
            (Element::Capacitor { farads }, _) => {
                let angular = AngularFrequency::from_frequency(self.frequency).into_base();
                across * Complex64::new(0., angular * farads.into_base())
            }
            (Element::Controlled(law), _) => {
                // The law is linear, so it holds for the real and the imaginary part.
                let part = |of: fn(&Complex64) -> f64| {
                    let volts = |a, b| ElectricPotential::from_base(of(&drop(a, b)));
                    let amperes =
                        |b| ElectricCurrent::from_base(of(&self.solution[self.first + b]));
                    match self.nodes.controlled[law].response(volts, amperes) {
                        SourceValue::Current(i) => i.into_base(),
                        SourceValue::Voltage(v) => v.into_base(),
                    }
                };
                Complex64::new(part(|z| z.re), part(|z| z.im))
            }
            (Element::Voltage { .. } | Element::Inductor { .. }, None) => return None,
        };
        Some(ElectricCurrent::from_base(current))
    }

    /// Largest current that is left over at a node, by real and imaginary part.
    #[must_use]
    pub fn residual_amperes(&self) -> ElectricCurrent {
        self.residual_amperes
    }

    /// Largest error of a voltage-defined branch, by real and imaginary part.
    #[must_use]
    pub fn residual_volts(&self) -> ElectricPotential {
        self.residual_volts
    }
}
