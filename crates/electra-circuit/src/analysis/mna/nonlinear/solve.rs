//! Newton's method on the normalized equations.
use super::circuit::{Network, Placed, PlacedBehavioral, PlacedPlugin};
use super::device::{Load, Model};
use super::{NewtonOptions, NonlinearError, NonlinearPoint};
use crate::analysis::excitation::{CurrentSum, Excitation};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::analysis::mna::system::{Refined, rank};
use crate::analysis::mna::{Balance, Drive, MnaError, MnaOptions, MnaPoint, System};
use crate::constraints::Loose;
use crate::netlist::behavioral::Tape;
use crate::semiconductor::{DynCompactCharge, DynCompactLoad};
use crate::{Circuit, ElectricConductance, ElectricCurrent};
use athena_core::LinearOperator;

/// Linear solutions of one attempt without a continuation.
const ATTEMPT: usize = 60;
/// Correction after which a step of a time integration ends with a check, over the largest
/// unknown. The error left is of the order of its square.
const CLOSE: f64 = 1e-6;
/// Linear solutions for one step of a continuation.
const STAGE: usize = 40;
/// Largest step that can be rounding: over the largest unknown, and in volt.
const NOISE: [f64; 2] = [1e-9, 1e-15];
/// First and least step of the sources, over their full value.
const STEPS: [f64; 2] = [0.1, 1e-5];
/// First, largest and least conductance that holds a node, over the largest one of its
/// linear parts. The least one no longer matters beside the leakage of the devices.
const HOLDS: [f64; 3] = [10., 1e9, 1e-13];
/// Maximum change in the argument of a periodic behavioral function (`sin`, `cos`, `tan`)
/// per Newton iteration, in radians. Kept strictly below `pi / 2` so a single step cannot
/// jump across a zero-slope extremum into an unstable or distant `2 * pi` branch.
const MAX_PERIODIC_STEP: f64 = 1.0;
/// Number of consecutive clamped steps in the same direction before relaxing the periodic
/// step cap (allows legitimate large-argument operating points to converge without hitting
/// iteration limits while protecting the initial `~2 * pi` neighborhood around the start).
const PERIODIC_RELAX_AFTER: u8 = 6;

/// Last linearization of a device.
#[derive(Clone, Copy)]
struct State<const N: usize> {
    volts: [f64; N],
    load: Load<N>,
    /// Charge of each pair of terminals and the size for its rounding, zero without a
    /// [`Motion`].
    stored: [[f64; 2]; N],
}

impl<const N: usize> State<N> {
    const REST: Self = Self {
        volts: [0.; N],
        load: Load::ZERO,
        stored: [[0.; 2]; N],
    };
}

/// Currents of the charges of the devices in one step of a time integration.
pub(super) struct Motion {
    /// Nodes at both ends of each charge of a device.
    pub ends: Vec<[usize; 2]>,
    /// Current for each unit of charge, in 1/s.
    pub rate: f64,
    /// What the charges at earlier times take off that current, by charge of a device.
    pub past: Vec<f64>,
    /// Sum of the sizes of these currents and of those of the linear parts.
    pub size: f64,
    /// Longest step over the present one. What is left over at a node lasts only for the
    /// step, so for the same charge it may be larger by this factor.
    pub brevity: f64,
    /// Whether the sums of the sources hold what is missing in their right-hand side. Where only
    /// inductors and sources meet, their currents have to cancel beyond its precision, because
    /// the conductance of a short step turns a remainder into a large voltage.
    pub fine: bool,
}

/// Memory of the evaluation of behavioral sources, kept from one iteration to the next.
#[derive(Default)]
struct BehavioralScratch {
    tape: Tape,
    grad: Vec<f64>,
    target: Vec<f64>,
    present: Vec<f64>,
    old_periodic: Vec<(usize, f64, bool)>,
    new_periodic: Vec<(usize, f64, bool)>,
}

/// Last linearization of a behavioral current source.
#[derive(Clone)]
struct BehavioralState {
    volts: Vec<f64>,
    current: f64,
    grad: Vec<f64>,
    /// Arguments `(op_index, arg, depends_on_controls)` of executed periodic ops at `(volts, time)`.
    periodic_args: Vec<(usize, f64, bool)>,
    time: f64,
    /// Consecutive clamped iterations in the same argument direction.
    periodic_streak: u8,
    /// Consecutive clamped iterations whose dominant periodic argument sign reversed.
    periodic_osc: u8,
    /// Cumulative clamped iterations since the last small converging step.
    periodic_clamps: u8,
    /// Sign (`-1`, `0`, `+1`) of the dominant periodic argument delta during recent steps.
    periodic_sign: i8,
}

impl BehavioralState {
    fn rest(controls: usize) -> Self {
        Self {
            volts: vec![0.; controls],
            current: 0.,
            grad: vec![0.; controls],
            periodic_args: Vec::new(),
            time: 0.,
            periodic_streak: 0,
            periodic_osc: 0,
            periodic_clamps: 0,
            periodic_sign: 0,
        }
    }
}

/// Reusable scratch buffers for evaluating [`crate::semiconductor::CompactModelPlugin`]
/// instances inside the Newton hot loop without per-iteration heap allocation.
#[derive(Default)]
struct PluginScratch {
    present: Vec<f64>,
    target: Vec<f64>,
    load: DynCompactLoad,
    charge: DynCompactCharge,
}

/// Last linearization of a dynamically-sized [`crate::semiconductor::CompactModelPlugin`].
#[derive(Clone)]
struct PluginState {
    volts: Vec<f64>,
    currents: Vec<f64>,
    jacobian: Vec<f64>,
    stored: Vec<[f64; 2]>,
}

impl PluginState {
    fn rest(nodes: usize, stores: usize) -> Self {
        Self {
            volts: vec![0.; nodes],
            currents: vec![0.; nodes],
            jacobian: vec![0.; nodes * nodes],
            stored: vec![[0.; 2]; stores],
        }
    }
}

/// Everything that a step of Newton's method changes.
pub(super) struct Iterate {
    pub x: Refined,
    /// Whether the devices have a linearization yet.
    warm: bool,
    diodes: Vec<State<2>>,
    bipolars: Vec<State<4>>,
    mosfets: Vec<State<4>>,
    ekv_mosfets: Vec<State<4>>,
    psp103_mosfets: Vec<State<4>>,
    power_mosfets: Vec<State<3>>,
    plugins: Vec<PluginState>,
    behaviorals: Vec<BehavioralState>,
}

impl Iterate {
    /// Give the charges of all devices with the sizes for their rounding to `take`. Loops one after
    /// the other set up faster than a chain of iterators.
    fn stored<D: Model<2>, P: Model<3>>(
        &self,
        net: &Network<'_, D, P>,
        mut take: impl FnMut([f64; 2]),
    ) {
        charges(&net.diodes, &self.diodes, &mut take);
        charges(&net.bipolars, &self.bipolars, &mut take);
        charges(&net.mosfets, &self.mosfets, &mut take);
        charges(&net.ekv_mosfets, &self.ekv_mosfets, &mut take);
        charges(&net.psp103_mosfets, &self.psp103_mosfets, &mut take);
        charges(&net.power_mosfets, &self.power_mosfets, &mut take);
        for (plugin, state) in net.plugins.iter().zip(&self.plugins) {
            let used = state.stored.iter().take(plugin.model.stores().len());
            used.for_each(|store| take(*store));
        }
    }

    /// Every voltage and current at zero, with the devices at their first linearization.
    fn rest(&mut self) {
        self.x.head.fill(0.);
        self.x.restart();
        self.warm = false;
    }
}

impl Clone for Iterate {
    fn clone(&self) -> Self {
        Self {
            x: self.x.clone(),
            warm: self.warm,
            diodes: self.diodes.clone(),
            bipolars: self.bipolars.clone(),
            mosfets: self.mosfets.clone(),
            ekv_mosfets: self.ekv_mosfets.clone(),
            psp103_mosfets: self.psp103_mosfets.clone(),
            power_mosfets: self.power_mosfets.clone(),
            plugins: self.plugins.clone(),
            behaviorals: self.behaviorals.clone(),
        }
    }
    /// Copy without new memory. The derived method would allocate.
    fn clone_from(&mut self, source: &Self) {
        self.x.copy_from(&source.x);
        self.warm = source.warm;
        self.diodes.copy_from_slice(&source.diodes);
        self.bipolars.copy_from_slice(&source.bipolars);
        self.mosfets.copy_from_slice(&source.mosfets);
        self.ekv_mosfets.copy_from_slice(&source.ekv_mosfets);
        self.psp103_mosfets.copy_from_slice(&source.psp103_mosfets);
        self.power_mosfets.copy_from_slice(&source.power_mosfets);
        for (dst, src) in self.plugins.iter_mut().zip(&source.plugins) {
            dst.volts.copy_from_slice(&src.volts);
            dst.currents.copy_from_slice(&src.currents);
            dst.jacobian.copy_from_slice(&src.jacobian);
            dst.stored.copy_from_slice(&src.stored);
        }
        for (dst, src) in self.behaviorals.iter_mut().zip(&source.behaviorals) {
            dst.volts.copy_from_slice(&src.volts);
            dst.current = src.current;
            dst.grad.copy_from_slice(&src.grad);
            dst.periodic_args.clone_from(&src.periodic_args);
            dst.time = src.time;
            dst.periodic_streak = src.periodic_streak;
            dst.periodic_osc = src.periodic_osc;
            dst.periodic_clamps = src.periodic_clamps;
            dst.periodic_sign = src.periodic_sign;
        }
    }
}

#[inline]
fn volts<const N: usize>(x: &Refined, nodes: [usize; N]) -> [f64; N] {
    let mut volts = [0.; N];
    for (volts, node) in volts.iter_mut().zip(nodes) {
        *volts = x.difference(node, nodes[N - 1]);
    }
    volts
}

/// Linearize devices at the present voltages, or closer to the last linearization.
/// Returns whether all took the present voltages, or `None` outside the range of a model.
/// `rate` is the current for each unit of charge, if the charges take part.
fn linearize<M: Model<N>, const N: usize>(
    devices: &[Placed<M, N>],
    states: &mut [State<N>],
    x: &Refined,
    warm: bool,
    leakage: f64,
    rate: Option<f64>,
) -> Option<bool> {
    let mut exact = true;
    for (device, state) in devices.iter().zip(states) {
        let evaluate = |volts: &[f64; N]| {
            let mut load = device.model.shunted(volts, leakage)?;
            let mut stored = [[0.; 2]; N];
            if let Some(rate) = rate {
                let found = device.model.stored(volts)?;
                let slopes = load.slope.iter_mut().flatten();
                for (slope, capacitance) in slopes.zip(found.slope.iter().flatten()) {
                    *slope += rate * capacitance;
                }
                let charges = found.charge.iter().zip(found.grain);
                for (to, (charge, grain)) in stored.iter_mut().zip(charges) {
                    *to = [*charge, grain];
                }
            }
            load.is_finite().then_some((load, stored))
        };
        let present = volts(x, device.nodes);
        let mut target = if warm {
            device.model.limit(present, &state.volts)
        } else {
            device.model.start()
        };
        let mut halvings = 0;
        let (load, stored) = loop {
            if let Some(found) = evaluate(&target) {
                break found;
            }
            // Outside the range of the model, such as an overflow of its exponential.
            halvings += 1;
            if halvings > 60 || !target.iter().all(|v| v.is_finite()) {
                return None;
            }
            for (to, from) in target.iter_mut().zip(&state.volts) {
                *to = 0.5 * *to + 0.5 * from;
            }
        };
        exact &= target == present;
        *state = State {
            volts: target,
            load,
            stored,
        };
    }
    Some(exact)
}

/// Currents of the linearized devices at the present voltages, by node.
fn currents<const N: usize, M>(
    devices: &[Placed<M, N>],
    states: &[State<N>],
    x: &Refined,
    add: &mut dyn FnMut(usize, f64),
) {
    for (device, state) in devices.iter().zip(states) {
        let present = volts(x, device.nodes);
        for ((&node, &at), slopes) in device
            .nodes
            .iter()
            .zip(&state.load.current)
            .zip(&state.load.slope)
        {
            let differences = present.iter().zip(&state.volts);
            let change = slopes
                .iter()
                .zip(differences)
                .map(|(g, (v, w))| g * (v - w));
            add(node, at + change.sum::<f64>());
        }
    }
}

fn charges<M: Model<N>, const N: usize>(
    _: &[Placed<M, N>],
    states: &[State<N>],
    take: &mut impl FnMut([f64; 2]),
) {
    if !M::STORES.is_empty() {
        for state in states {
            for store in &state.stored[..M::STORES.len()] {
                take(*store);
            }
        }
    }
}

fn places_plugins(plugins: &[PlacedPlugin], add: &mut dyn FnMut(usize, usize)) {
    for plugin in plugins {
        for &row in &plugin.nodes {
            for &column in &plugin.nodes {
                if row != 0 && column != 0 {
                    add(row - 1, column - 1);
                }
            }
        }
    }
}

fn linearize_plugins(
    plugins: &[PlacedPlugin],
    states: &mut [PluginState],
    x: &Refined,
    warm: bool,
    leakage: f64,
    rate: Option<f64>,
    scratch: &mut PluginScratch,
) -> Option<bool> {
    let mut exact = true;
    let PluginScratch {
        present,
        target,
        load,
        charge,
    } = scratch;
    for (device, state) in plugins.iter().zip(states) {
        let m = device.nodes.len();
        let last = device.nodes[m - 1];
        present.clear();
        present.extend(device.nodes.iter().map(|&n| x.difference(n, last)));
        target.clear();
        target.resize(m, 0.0);
        if warm {
            device.model.limit(present, &state.volts, target);
        } else {
            let start = device.model.start();
            if start.len() != m {
                return None;
            }
            target.copy_from_slice(&start);
        }
        let stores = device.model.stores().len();
        let mut halvings = 0;
        loop {
            let ok = (|| -> Option<()> {
                device.model.load_into(target, load)?;
                if !load.is_valid(m) {
                    return None;
                }
                if leakage != 0.0 {
                    for &[a, b] in device.model.junctions() {
                        let i = leakage * (target[a] - target[b]);
                        load.currents[a] += i;
                        load.currents[b] -= i;
                        load.jacobian[a * m + a] += leakage;
                        load.jacobian[a * m + b] -= leakage;
                        load.jacobian[b * m + a] -= leakage;
                        load.jacobian[b * m + b] += leakage;
                    }
                }
                if let Some(rate) = rate {
                    device.model.stored_into(target, charge)?;
                    if !charge.is_valid(m, stores) {
                        return None;
                    }
                    for (g, &c) in load.jacobian.iter_mut().zip(&charge.capacitance) {
                        *g += rate * c;
                    }
                }
                load.is_finite().then_some(())
            })();
            if ok.is_some() {
                break;
            }
            halvings += 1;
            if halvings > 60 || !target.iter().all(|v| v.is_finite()) {
                return None;
            }
            for (to, &from) in target.iter_mut().zip(&state.volts) {
                *to = 0.5 * *to + 0.5 * from;
            }
        }
        exact &= target == present;
        state.volts.copy_from_slice(target);
        state.currents.copy_from_slice(&load.currents);
        state.jacobian.copy_from_slice(&load.jacobian);
        if rate.is_some() {
            for ((to, &q), &g) in state
                .stored
                .iter_mut()
                .zip(&charge.charges)
                .zip(&charge.grain)
            {
                *to = [q, g];
            }
        } else {
            state.stored.fill([0.0; 2]);
        }
    }
    Some(exact)
}

fn currents_plugins(
    plugins: &[PlacedPlugin],
    states: &[PluginState],
    x: &Refined,
    add: &mut dyn FnMut(usize, f64),
) {
    if plugins.is_empty() {
        return;
    }
    let mut stack_buf = [0.0_f64; 16];
    let mut heap_buf = Vec::new();
    for (device, state) in plugins.iter().zip(states) {
        let m = device.nodes.len();
        let last = device.nodes[m - 1];
        let present: &mut [f64] = if m <= stack_buf.len() {
            &mut stack_buf[..m]
        } else {
            heap_buf.resize(m, 0.0);
            &mut heap_buf[..m]
        };
        for (p, &n) in present.iter_mut().zip(&device.nodes) {
            *p = x.difference(n, last);
        }
        for (r, &node) in device.nodes.iter().enumerate() {
            let row = &state.jacobian[r * m..(r + 1) * m];
            let mut change = 0.0;
            for ((&g, &v), &w) in row.iter().zip(present.iter()).zip(&state.volts) {
                change += g * (v - w);
            }
            add(node, state.currents[r] + change);
        }
    }
}

fn stamp_plugins(
    plugins: &[PlacedPlugin],
    states: &[PluginState],
    system: &System,
    matrix: &mut Pattern,
) {
    for (device, state) in plugins.iter().zip(states) {
        let m = device.nodes.len();
        for (r, &row) in device.nodes.iter().enumerate() {
            if row == 0 {
                continue;
            }
            let unit = system.unit(row);
            let slopes = &state.jacobian[r * m..(r + 1) * m];
            for (&column, &slope) in device.nodes.iter().zip(slopes) {
                if column != 0 {
                    matrix.add(slope / unit);
                }
            }
        }
    }
}

/// Currents of the charges at the last linearization, by node. Each goes to both ends as one
/// number. The past stays apart, so that the checks know from which sizes a small difference
/// comes.
fn flows<D: Model<2>, P: Model<3>>(
    net: &Network<'_, D, P>,
    now: &Iterate,
    motion: &Option<Motion>,
    add: &mut impl FnMut(usize, f64),
) {
    if let Some(motion) = motion {
        let mut places = motion.ends.iter().zip(&motion.past);
        now.stored(net, |[charge, _]| {
            if let Some((&[from, to], past)) = places.next() {
                for current in [motion.rate * charge, -past] {
                    add(from, current);
                    add(to, -current);
                }
            }
        });
    }
}

/// Row and column nodes of every slope, in the order of [`stamp`].
fn places<const N: usize, M>(devices: &[Placed<M, N>], add: &mut dyn FnMut(usize, usize)) {
    for device in devices {
        for row in device.nodes {
            for column in device.nodes {
                if row != 0 && column != 0 {
                    add(row - 1, column - 1);
                }
            }
        }
    }
}

fn stamp<const N: usize, M>(
    devices: &[Placed<M, N>],
    states: &[State<N>],
    system: &System,
    matrix: &mut Pattern,
) {
    for (device, state) in devices.iter().zip(states) {
        for (&row, slopes) in device.nodes.iter().zip(&state.load.slope) {
            if row == 0 {
                continue;
            }
            let unit = system.unit(row);
            for (&column, slope) in device.nodes.iter().zip(slopes) {
                if column != 0 {
                    matrix.add(slope / unit);
                }
            }
        }
    }
}

/// Largest argument jump among matching periodic ops whose argument depends on controls,
/// together with its direction (`+1`, `-1`, or `0`).
fn max_periodic_delta(old: &[(usize, f64, bool)], new: &[(usize, f64, bool)]) -> (f64, i8) {
    let mut best = 0.0_f64;
    let mut sign = 0_i8;
    let (mut i, mut j) = (0, 0);
    while i < old.len() && j < new.len() {
        let (oi, oa, od) = old[i];
        let (ni, na, nd) = new[j];
        if oi == ni {
            if od || nd {
                let diff = na - oa;
                let d = diff.abs();
                if d.is_nan() {
                    return (f64::INFINITY, 0);
                }
                if d > best {
                    best = d;
                    sign = if diff > 0.0 {
                        1
                    } else if diff < 0.0 {
                        -1
                    } else {
                        0
                    };
                }
            }
            i += 1;
            j += 1;
        } else if oi < ni {
            i += 1;
        } else {
            j += 1;
        }
    }
    (best, sign)
}

fn linearize_behaviorals(
    devices: &[PlacedBehavioral],
    states: &mut [BehavioralState],
    x: &Refined,
    warm: bool,
    time: f64,
    skip_periodic_clamp: bool,
    scratch: &mut BehavioralScratch,
) -> Option<bool> {
    let mut exact = true;
    let BehavioralScratch {
        tape,
        grad,
        target,
        present,
        old_periodic,
        new_periodic,
    } = scratch;
    for (dev, state) in devices.iter().zip(states) {
        let read = |&n: &usize| if warm { x.difference(n, 0) } else { 0. };
        present.clear();
        present.extend(dev.controls.iter().map(read));
        if !present.iter().all(|v| v.is_finite()) {
            return None;
        }
        target.clear();
        target.extend_from_slice(present);
        grad.clear();
        grad.resize(dev.controls.len(), 0.);
        let check_periodic = dev.expr.has_periodic() && !dev.controls.is_empty();
        let mut halvings = 0;
        let current = if !check_periodic {
            loop {
                if let Some(value) = dev.expr.eval_with_grad_on(target, time, tape, grad) {
                    break value;
                }
                if !warm {
                    // An expression such as ln(V(a)) has no value at rest. The source then stays
                    // off until the first solution gives its voltages.
                    exact = false;
                    grad.fill(0.);
                    break 0.;
                }
                if *target == state.volts {
                    return None;
                }
                halvings += 1;
                if halvings > 60 {
                    return None;
                }
                for (t, &old) in target.iter_mut().zip(&state.volts) {
                    *t = 0.5 * *t + 0.5 * old;
                }
            }
        } else if !warm || skip_periodic_clamp {
            state.periodic_streak = 0;
            state.periodic_osc = 0;
            state.periodic_clamps = 0;
            state.periodic_sign = 0;
            if let Some(value) =
                dev.expr
                    .eval_with_grad_on_periodic(target, time, tape, grad, new_periodic)
            {
                value
            } else {
                new_periodic.clear();
                if !skip_periodic_clamp {
                    exact = false;
                }
                grad.fill(0.);
                0.
            }
        } else {
            let old_args: &[(usize, f64, bool)] = if dev.expr.uses_time() && state.time != time {
                if dev
                    .expr
                    .eval_with_grad_on_periodic(&state.volts, time, tape, grad, old_periodic)
                    .is_some()
                {
                    old_periodic
                } else {
                    old_periodic.clear();
                    &[]
                }
            } else {
                &state.periodic_args
            };
            let mut alpha = 1.0_f64;
            let mut value = loop {
                if let Some(v) =
                    dev.expr
                        .eval_with_grad_on_periodic(target, time, tape, grad, new_periodic)
                {
                    break v;
                }
                if *target == state.volts {
                    return None;
                }
                halvings += 1;
                if halvings > 60 {
                    return None;
                }
                alpha *= 0.5;
                for ((t, &old), &new) in target.iter_mut().zip(&state.volts).zip(present.iter()) {
                    *t = old + alpha * (new - old);
                }
            };
            let (delta, sign) = max_periodic_delta(old_args, new_periodic);
            let reversed = sign != 0 && state.periodic_sign != 0 && sign == -state.periodic_sign;
            let next_streak = if sign != 0 && sign == state.periodic_sign {
                state.periodic_streak.saturating_add(1)
            } else if sign != 0 {
                1
            } else {
                0
            };
            let next_osc = if reversed {
                state.periodic_osc.saturating_add(1)
            } else if sign != 0 && sign == state.periodic_sign {
                0
            } else {
                state.periodic_osc
            };
            let next_clamps = state.periodic_clamps.saturating_add(1);
            let cap = if (1..=4).contains(&next_osc) && next_clamps <= PERIODIC_RELAX_AFTER + 2 {
                // Sign reversal across a root or extremum: damp step geometrically to break
                // period-2 limit cycles and bisect into a local basin.
                MAX_PERIODIC_STEP * 0.5_f64.powi(i32::from(next_osc))
            } else if next_streak > PERIODIC_RELAX_AFTER {
                // Monotonic walk toward a distant operating point: relax step cap exponentially.
                MAX_PERIODIC_STEP
                    * 2.0_f64.powi(i32::from(next_streak - PERIODIC_RELAX_AFTER).min(30))
            } else if next_osc > 4 || next_clamps > PERIODIC_RELAX_AFTER + 2 {
                // Sustained oscillation around a fold extremum (f' = 0, f != 0): relax step cap
                // so Newton can escape the local extremum well.
                let over = next_clamps.saturating_sub(PERIODIC_RELAX_AFTER + 2);
                MAX_PERIODIC_STEP * 2.0_f64.powi(i32::from(over.max(1)).min(30))
            } else {
                MAX_PERIODIC_STEP
            };
            if delta <= cap * (1.0 + 1e-9) {
                state.periodic_streak = 0;
                if delta <= 0.25 * MAX_PERIODIC_STEP {
                    state.periodic_osc = 0;
                    state.periodic_clamps = 0;
                    state.periodic_sign = 0;
                } else if sign != 0 {
                    if reversed {
                        state.periodic_osc = state.periodic_osc.saturating_add(1);
                    }
                    state.periodic_sign = sign;
                }
                value
            } else {
                let mut alpha_lo = 0.0_f64;
                let mut zero_lo = 0.0_f64;
                let mut alpha_hi = alpha;
                let mut valid_hi = alpha;
                let mut trial = (alpha * (0.95 * cap / delta).min(0.5)).max(1e-12 * alpha_hi);
                let mut last_valid = true;
                let mut last_over_cap = true;
                let shrink_from_zero = |zlo: f64, ahi: f64| -> f64 {
                    if zlo > 0.0 && ahi > 4.0 * zlo {
                        (zlo.sqrt() * ahi.sqrt()).min(0.5 * ahi)
                    } else {
                        0.5 * ahi
                    }
                };
                for _ in 0..48 {
                    for ((t, &old), &new) in target.iter_mut().zip(&state.volts).zip(present.iter())
                    {
                        *t = old + trial * (new - old);
                    }
                    if *target == state.volts {
                        if alpha_lo == 0.0 && trial < 0.5 * alpha_hi {
                            zero_lo = zero_lo.max(trial);
                            trial = shrink_from_zero(zero_lo, alpha_hi);
                            continue;
                        }
                        if alpha_lo == 0.0 && last_valid {
                            for ((t, &old), &new) in
                                target.iter_mut().zip(&state.volts).zip(present.iter())
                            {
                                *t = old + valid_hi * (new - old);
                            }
                            last_over_cap = false;
                        } else if alpha_lo > 0.0 {
                            last_valid = false;
                        }
                        break;
                    }
                    let Some(v) =
                        dev.expr
                            .eval_with_grad_on_periodic(target, time, tape, grad, new_periodic)
                    else {
                        last_valid = false;
                        alpha_hi = trial;
                        if alpha_lo > 0.0 {
                            if alpha_hi - alpha_lo <= 1e-6 * alpha_hi {
                                break;
                            }
                            trial = 0.5 * (alpha_lo + alpha_hi);
                        } else {
                            trial = shrink_from_zero(zero_lo, alpha_hi);
                        }
                        continue;
                    };
                    last_valid = true;
                    last_over_cap = false;
                    let (d, _) = max_periodic_delta(old_args, new_periodic);
                    if d <= cap * (1.0 + 1e-9) {
                        value = v;
                        if d >= 0.5 * cap {
                            break;
                        }
                        alpha_lo = trial;
                        if alpha_lo > 0.0 && alpha_hi - alpha_lo <= 1e-6 * alpha_hi {
                            if valid_hi == alpha_hi {
                                // Jump discontinuity detected: step cleanly across to `valid_hi`.
                                for ((t, &old), &new) in
                                    target.iter_mut().zip(&state.volts).zip(present.iter())
                                {
                                    *t = old + valid_hi * (new - old);
                                }
                                if let Some(v_hi) = dev.expr.eval_with_grad_on_periodic(
                                    target,
                                    time,
                                    tape,
                                    grad,
                                    new_periodic,
                                ) {
                                    value = v_hi;
                                } else {
                                    for ((t, &old), &new) in
                                        target.iter_mut().zip(&state.volts).zip(present.iter())
                                    {
                                        *t = old + alpha_lo * (new - old);
                                    }
                                    value = dev.expr.eval_with_grad_on_periodic(
                                        target,
                                        time,
                                        tape,
                                        grad,
                                        new_periodic,
                                    )?;
                                }
                            }
                            break;
                        }
                        trial = 0.5 * (alpha_lo + alpha_hi);
                    } else {
                        alpha_hi = trial;
                        valid_hi = trial;
                        value = v;
                        if alpha_lo > 0.0 && alpha_hi - alpha_lo <= 1e-6 * alpha_hi {
                            break;
                        }
                        last_over_cap = true;
                        trial = if alpha_lo == 0.0 {
                            let secant = (trial * (0.95 * cap / d).min(0.5)).max(1e-12 * alpha_hi);
                            if secant > zero_lo {
                                secant
                            } else {
                                shrink_from_zero(zero_lo, alpha_hi)
                            }
                        } else {
                            0.5 * (alpha_lo + alpha_hi)
                        };
                    }
                }
                if last_valid && alpha_lo == 0.0 && *target == state.volts {
                    for ((t, &old), &new) in target.iter_mut().zip(&state.volts).zip(present.iter())
                    {
                        *t = old + valid_hi * (new - old);
                    }
                    last_over_cap = false;
                }
                if !last_valid || (alpha_lo > 0.0 && last_over_cap) {
                    if alpha_lo == 0.0 {
                        // Every trial in `(0, alpha_hi]` hit a domain hole; refuse to teleport
                        // across the hole to unclamped `valid_hi`.
                        return None;
                    }
                    for ((t, &old), &new) in target.iter_mut().zip(&state.volts).zip(present.iter())
                    {
                        *t = old + alpha_lo * (new - old);
                    }
                    value = dev.expr.eval_with_grad_on_periodic(
                        target,
                        time,
                        tape,
                        grad,
                        new_periodic,
                    )?;
                }
                state.periodic_streak = next_streak;
                state.periodic_osc = next_osc;
                state.periodic_clamps = next_clamps;
                state.periodic_sign = sign;
                value
            }
        };
        exact &= target == present;
        state.volts.copy_from_slice(target);
        state.current = current;
        state.grad.copy_from_slice(grad);
        if check_periodic {
            state.periodic_args.clone_from(new_periodic);
        } else {
            state.periodic_args.clear();
        }
        state.time = time;
    }
    Some(exact)
}

fn currents_behaviorals(
    devices: &[PlacedBehavioral],
    states: &[BehavioralState],
    x: &Refined,
    periodic_scale: f64,
    add: &mut dyn FnMut(usize, f64),
) {
    for (dev, state) in devices.iter().zip(states) {
        let i = dev.current(state, x, periodic_scale);
        add(dev.plus, i);
        add(dev.minus, -i);
    }
}

impl PlacedBehavioral {
    /// Factor on the current while a continuation brings in the periodic sources.
    fn scale(&self, periodic_scale: f64) -> f64 {
        if self.expr.has_periodic() {
            periodic_scale
        } else {
            1.
        }
    }

    /// Current from `plus` to `minus` of the linearized source at the present voltages.
    fn current(&self, state: &BehavioralState, x: &Refined, periodic_scale: f64) -> f64 {
        let scale = self.scale(periodic_scale);
        if scale == 0. {
            return 0.;
        }
        let mut i = state.current;
        for ((&node, &g), &v0) in self.controls.iter().zip(&state.grad).zip(&state.volts) {
            i += g * (x.difference(node, 0) - v0);
        }
        i * scale
    }
}

/// The sources whose current leaves an island, each with its place, the row of the sum and the sign
/// of its current there.
fn leaving_behaviorals<'a>(
    devices: &'a [PlacedBehavioral],
    system: &'a System,
) -> impl Iterator<Item = (&'a PlacedBehavioral, usize, usize, f64)> {
    let islands = system.islands();
    let some = if islands.is_empty() { &[] } else { devices };
    some.iter().enumerate().flat_map(move |(at, dev)| {
        let ends = [dev.plus, dev.minus].map(|node| islands.of(node));
        let leaves = ends[0] != ends[1];
        let ends = ends.into_iter().zip([1., -1.]);
        let ends = ends.filter(move |(island, _)| leaves && *island != 0);
        ends.map(move |(island, sign)| (dev, at, islands.nodes[island - 1], sign))
    })
}

fn places_behaviorals(devices: &[PlacedBehavioral], add: &mut dyn FnMut(usize, usize)) {
    for dev in devices {
        for row in [dev.plus, dev.minus] {
            if row != 0 {
                for &col in &dev.controls {
                    if col != 0 {
                        add(row - 1, col - 1);
                    }
                }
            }
        }
    }
}

fn stamp_behaviorals(
    devices: &[PlacedBehavioral],
    states: &[BehavioralState],
    system: &System,
    periodic_scale: f64,
    matrix: &mut Pattern,
) {
    for (dev, state) in devices.iter().zip(states) {
        let scale = dev.scale(periodic_scale);
        for (row, sign) in [(dev.plus, 1.), (dev.minus, -1.)] {
            if row == 0 {
                continue;
            }
            let unit = system.unit(row);
            for (&col, &g) in dev.controls.iter().zip(&state.grad) {
                if col != 0 {
                    matrix.add(sign * scale * g / unit);
                }
            }
        }
    }
}

/// Point on the way from a circuit that is easy to solve to the one in question.
#[derive(Clone, Copy)]
struct Stage {
    /// Factor on every independent source.
    sources: f64,
    /// Conductance that holds each node at its voltage before the stage, over the unit of
    /// the node.
    hold: f64,
    /// Homotopy scale (`0.0..=1.0`) applied to periodic behavioral sources.
    periodic_scale: f64,
}

impl Stage {
    const END: Self = Self {
        sources: 1.,
        hold: 0.,
        periodic_scale: 1.,
    };
}

/// Why an attempt ended without a solution.
enum Stop {
    /// The iterations for the whole point are used up.
    Budget,
    /// This attempt does not converge.
    Lost(Option<MnaError>),
}

/// Derivatives of the charges of devices by the potentials of their nodes.
#[derive(Default)]
pub(super) struct Slopes {
    terms: Vec<(usize, f64)>,
    /// End of the terms of each charge.
    ends: Vec<usize>,
}

impl Slopes {
    /// Nodes and derivatives of the charge `k`.
    pub fn of(&self, k: usize) -> &[(usize, f64)] {
        let from = if k == 0 { 0 } else { self.ends[k - 1] };
        &self.terms[from..self.ends[k]]
    }
}

pub(super) struct Session<'c, 'm, D, P> {
    net: &'c Network<'m, D, P>,
    /// Values that replace those of the circuit, with the memory to assemble them.
    pub values: Option<(Circuit, Vec<CurrentSum>)>,
    pub system: System,
    drive: Drive,
    /// Right-hand side with the sources at full value, and scaled for a stage.
    rhs: [Vec<f64>; 2],
    pub now: Iterate,
    /// Initial iterate until settling starts, then the last accepted continuation point.
    /// Source ramping starts from rest and can reuse the same storage.
    saved: Iterate,
    /// A periodic ramp can fail before settling, which still needs the initial iterate.
    periodic: Option<Iterate>,
    /// Voltages that a stage holds the nodes at.
    held: Vec<f64>,
    matrix: Pattern,
    pub factor: Option<Replay>,
    /// Conductance that holds the nodes in the matrix of `factor`.
    factored: Option<f64>,
    /// Whether a matrix has needed another pivot order than the first one.
    pub reordered: bool,
    residual: Vec<f64>,
    pub step: Vec<f64>,
    balance: Vec<Balance>,
    limits: MnaOptions,
    leakage: f64,
    pub(super) used: usize,
    /// Zero-`RS` junctions detected running away during the current `run()`/`advance()`.
    runaway: Vec<String>,
    /// Currents of the charges. Without it the solutions are those of direct current.
    pub motion: Option<Motion>,
    /// Current transient simulation time in seconds (`0.0` during DC solves).
    pub time: f64,
    pub point: NonlinearPoint<'c>,
    /// Memory of the evaluation of behavioral sources.
    scratch: BehavioralScratch,
    /// Reusable scratch buffers for compact model plugins.
    plugin_scratch: PluginScratch,
}

impl<'c, 'm, D: Model<2>, P: Model<3>> Session<'c, 'm, D, P> {
    pub fn new(
        net: &'c Network<'m, D, P>,
        options: NewtonOptions,
        swept: Option<usize>,
    ) -> Result<Self, NonlinearError> {
        let mut sums = vec![CurrentSum::default(); net.circuit.names.len()];
        Self::with_loose(net, options, swept, None, &mut sums)
    }

    /// The same with the sums of the islands that the branches for which `loose` holds connect to
    /// the rest. `sums` is memory for one value by node.
    pub fn with_loose(
        net: &'c Network<'m, D, P>,
        options: NewtonOptions,
        swept: Option<usize>,
        loose: Option<&dyn Fn(usize) -> bool>,
        sums: &mut [CurrentSum],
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
        if let Some(part) = crate::coupling::active(&circuit.couplings) {
            return Err(NonlinearError::Source(format!(
                "{}: the coupling factors of this inductor and those that it couples to would \
                 let them give energy without end",
                circuit.part_names.get(part)
            )));
        }
        let inside = |join: &mut dyn FnMut([usize; 2])| net.joined(join);
        let loose = loose.map(|branch| Loose {
            branch,
            inside: &inside,
        });
        let paths = net.paths();
        let system = System::with_loose(circuit, u32::MAX as usize, &paths, loose.as_ref())
            .map_err(|e| match e {
                MnaError::Floating(node) => {
                    NonlinearError::Floating(circuit.names.get(node).to_owned())
                }
                other => other.into(),
            })?;
        let order = system.dimension();
        let nodes = system.node_count();
        let mut rhs = vec![0.; order];
        let drive = system.rhs_with(circuit, swept, &mut rhs, sums)?;
        let mut matrix = Pattern::new(order - 1, |mut add| {
            system.coefficients(|row, column, _| add(row - 1, column - 1));
            (0..nodes - 1).for_each(|node| add(node, node));
            places(&net.diodes, &mut add);
            places(&net.bipolars, &mut add);
            places(&net.mosfets, &mut add);
            places(&net.ekv_mosfets, &mut add);
            places(&net.psp103_mosfets, &mut add);
            places(&net.power_mosfets, &mut add);
            places_plugins(&net.plugins, &mut add);
            places_behaviorals(&net.behaviorals, &mut add);
            for &row in &system.islands().nodes {
                add(row - 1, row - 1);
            }
            for (dev, _, row, _) in leaving_behaviorals(&net.behaviorals, &system) {
                let controls = dev.controls.iter().filter(|control| **control != 0);
                controls.for_each(|control| add(row - 1, control - 1));
            }
            system.island_coefficients(|row, column, _| add(row - 1, column - 1));
        })?;
        system.coefficients(|_, _, value| matrix.add(value));
        matrix.hold();
        let terminals = net.ends[net.ends.len() - 1];
        let rest = Iterate {
            x: Refined::new(order),
            warm: false,
            diodes: vec![State::REST; net.diodes.len()],
            bipolars: vec![State::REST; net.bipolars.len()],
            mosfets: vec![State::REST; net.mosfets.len()],
            ekv_mosfets: vec![State::REST; net.ekv_mosfets.len()],
            psp103_mosfets: vec![State::REST; net.psp103_mosfets.len()],
            power_mosfets: vec![State::REST; net.power_mosfets.len()],
            plugins: net
                .plugins
                .iter()
                .map(|p| PluginState::rest(p.nodes.len(), p.model.stores().len()))
                .collect(),
            behaviorals: net
                .behaviorals
                .iter()
                .map(|b| BehavioralState::rest(b.controls.len()))
                .collect(),
        };
        Ok(Self {
            net,
            values: None,
            drive,
            rhs: [rhs.clone(), rhs],
            periodic: net
                .behaviorals
                .iter()
                .any(|b| b.expr.has_periodic())
                .then(|| rest.clone()),
            saved: rest.clone(),
            now: rest,
            held: vec![0.; order],
            matrix,
            factor: None,
            factored: None,
            reordered: false,
            residual: vec![0.; order],
            step: vec![0.; order],
            balance: vec![Balance::default(); nodes],
            limits,
            leakage,
            used: 0,
            runaway: Vec::new(),
            motion: None,
            time: 0.0,
            scratch: BehavioralScratch::default(),
            plugin_scratch: PluginScratch::default(),
            point: NonlinearPoint {
                linear: MnaPoint::new(circuit),
                names: &net.names,
                ends: &net.ends,
                currents: vec![ElectricCurrent::default(); terminals],
            },
            system,
        })
    }

    /// Assemble the matrix of the linear parts again from `values`.
    pub fn refresh_matrix(&mut self) -> Result<(), MnaError> {
        if let Some((circuit, _)) = &self.values {
            self.system.refresh(circuit)?;
            self.factored = None;
            let matrix = &mut self.matrix;
            matrix.clear();
            self.system.coefficients(|_, _, value| matrix.add(value));
            matrix.hold();
        }
        Ok(())
    }

    /// Assemble the independent sources again from `values`.
    pub fn refresh_sources(&mut self) -> Result<(), MnaError> {
        if let Some((circuit, sums)) = &mut self.values {
            self.system
                .rhs_with(circuit, None, &mut self.rhs[0], sums)?;
        }
        Ok(())
    }

    /// Leave in the sums only what their right-hand side has not got.
    pub fn keep_rest(&mut self) {
        if let Some((_, sums)) = &mut self.values {
            for (node, (sum, taken)) in sums.iter_mut().zip(&self.rhs[0]).enumerate().skip(1) {
                // Units are powers of two.
                sum.add(ElectricCurrent::from_base(-taken * self.system.unit(node)));
            }
        }
    }

    /// Take the potentials of a known solution, with every device linearized there. Returns
    /// `None` outside the range of a model.
    pub fn place(&mut self, potentials: &[f64]) -> Option<()> {
        fn at<const N: usize, M>(d: &[Placed<M, N>], states: &mut [State<N>], x: &Refined) {
            for (device, state) in d.iter().zip(states) {
                state.volts = volts(x, device.nodes);
            }
        }
        let (net, now) = (self.net, &mut self.now);
        now.x.head.fill(0.);
        now.x.head[..potentials.len()].copy_from_slice(potentials);
        now.x.restart();
        at(&net.diodes, &mut now.diodes, &now.x);
        at(&net.bipolars, &mut now.bipolars, &now.x);
        at(&net.mosfets, &mut now.mosfets, &now.x);
        at(&net.ekv_mosfets, &mut now.ekv_mosfets, &now.x);
        at(&net.psp103_mosfets, &mut now.psp103_mosfets, &now.x);
        at(&net.power_mosfets, &mut now.power_mosfets, &now.x);
        for (dev, state) in net.plugins.iter().zip(&mut now.plugins) {
            let last = dev.nodes[dev.nodes.len() - 1];
            for (v, &n) in state.volts.iter_mut().zip(&dev.nodes) {
                *v = now.x.difference(n, last);
            }
        }
        for (dev, state) in net.behaviorals.iter().zip(&mut now.behaviorals) {
            for (v, &n) in state.volts.iter_mut().zip(&dev.controls) {
                *v = now.x.difference(n, 0);
            }
            state.periodic_args.clear();
            state.periodic_streak = 0;
            state.periodic_osc = 0;
            state.periodic_clamps = 0;
            state.periodic_sign = 0;
        }
        now.warm = true;
        self.linearize(false).map(drop)
    }

    /// Give `take` the charges of the devices at the last solution, each with the size of the numbers that it
    /// comes from, in the order of the past of a [`Motion`].
    pub fn stored(&self, take: impl FnMut([f64; 2])) {
        self.now.stored(self.net, take);
    }

    /// One solution from the present iterate. With `detour` the nodes may move in steps if
    /// Newton's method alone does not converge.
    pub fn advance(&mut self, detour: bool) -> Result<(), NonlinearError> {
        self.used = 0;
        self.runaway.clear();
        if detour {
            self.saved.clone_from(&self.now);
        }
        let result = match self.newton(Stage::END, ATTEMPT, None) {
            Err(Stop::Lost(_)) if detour => self.settle(None),
            other => other,
        };
        self.finish(result)
    }

    /// Take the matrix at the present solution, whose last step may have been solved with the
    /// one before.
    pub fn tangent(&mut self) -> Result<(), MnaError> {
        self.solve(Stage::END)
    }

    /// Rows of the last matrix.
    pub fn equations(&self) -> Result<crate::analysis::mna::direct::sparse::Rows, MnaError> {
        self.matrix.rows()
    }

    /// Put the derivatives of the charge of each pair of terminals of the devices by the
    /// potentials of their nodes at the present solution into `out`, in the order of
    /// [`stored`](Self::stored). `None` outside the range of a model.
    pub fn capacitances(&self, out: &mut Slopes) -> Option<()> {
        fn of<M: Model<N>, const N: usize>(
            devices: &[Placed<M, N>],
            states: &[State<N>],
            out: &mut Slopes,
        ) -> Option<()> {
            if M::STORES.is_empty() {
                return Some(());
            }
            for (device, state) in devices.iter().zip(states) {
                let stored = device.model.stored(&state.volts)?;
                for gradient in &stored.gradient[..M::STORES.len()] {
                    let slopes = device.nodes.iter().copied().zip(gradient.iter().copied());
                    out.terms.extend(slopes.filter(|(_, slope)| *slope != 0.));
                    out.ends.push(out.terms.len());
                }
            }
            Some(())
        }
        out.terms.clear();
        out.ends.clear();
        let (net, now) = (self.net, &self.now);
        of(&net.diodes, &now.diodes, out)?;
        of(&net.bipolars, &now.bipolars, out)?;
        of(&net.mosfets, &now.mosfets, out)?;
        of(&net.ekv_mosfets, &now.ekv_mosfets, out)?;
        of(&net.psp103_mosfets, &now.psp103_mosfets, out)?;
        of(&net.power_mosfets, &now.power_mosfets, out)?;
        for (device, state) in net.plugins.iter().zip(&now.plugins) {
            let stores = device.model.stores().len();
            if stores == 0 {
                continue;
            }
            let m = device.nodes.len();
            let stored = device.model.stored(&state.volts)?;
            if !stored.is_valid(m, stores) {
                return None;
            }
            for s in 0..stores {
                let grad = &stored.gradient[s * m..(s + 1) * m];
                let slopes = device.nodes.iter().copied().zip(grad.iter().copied());
                out.terms.extend(slopes.filter(|(_, slope)| *slope != 0.));
                out.ends.push(out.terms.len());
            }
        }
        Some(())
    }

    /// Change of the unknowns for small currents that leave the nodes, by the last matrix.
    /// It takes the place of `step`.
    pub fn respond(&mut self, leaving: impl FnOnce(&mut dyn FnMut(usize, f64))) {
        self.respond_all(leaving, |_| ());
    }

    /// Like [`respond`](Self::respond), also for voltages that are added to those of branches.
    pub fn respond_all(
        &mut self,
        leaving: impl FnOnce(&mut dyn FnMut(usize, f64)),
        added: impl FnOnce(&mut dyn FnMut(usize, f64)),
    ) {
        let Self {
            system,
            residual,
            step,
            factor,
            ..
        } = self;
        residual.fill(0.);
        leaving(&mut |node, current| {
            if node != 0 {
                residual[node] -= current / system.unit(node);
            }
        });
        system.sum_islands(residual);
        added(&mut |branch, volts| {
            residual[system.node_count() + branch] += volts * system.output_weight(branch);
        });
        step.fill(0.);
        if let Some(factor) = factor {
            factor.solve(&residual[1..], &mut step[1..]);
        }
    }

    pub fn run(&mut self, excitation: Excitation) -> Result<(), NonlinearError> {
        if let Some((_, value)) = excitation {
            self.drive.update(value, &mut self.rhs[0])?;
        }
        self.used = 0;
        self.runaway.clear();
        let result = self.search(excitation);
        self.finish(result)?;
        self.report();
        Ok(())
    }

    /// Names of zero-`RS` junctions that are overflowing or exceed a conductance of `1e12 S`.
    fn runaway_junctions(&self) -> Vec<String> {
        let mut names = Vec::new();
        for ((placed, state), ideal_name) in self
            .net
            .diodes
            .iter()
            .zip(&self.now.diodes)
            .zip(&self.net.ideal_diode_names)
        {
            let Some(name) = ideal_name else {
                continue;
            };
            let raw = [self.now.x.difference(placed.nodes[0], placed.nodes[1]), 0.];
            if (placed.model.runaway_junction(&state.volts) || placed.model.runaway_junction(&raw))
                && !names.contains(name)
            {
                names.push(name.clone());
            }
        }
        for (placed, state) in self.net.plugins.iter().zip(&self.now.plugins) {
            let last = placed.nodes[placed.nodes.len() - 1];
            let raw: Vec<f64> = placed
                .nodes
                .iter()
                .map(|&n| self.now.x.difference(n, last))
                .collect();
            if (placed.model.runaway_junction(&state.volts) || placed.model.runaway_junction(&raw))
                && !names.contains(&placed.name)
            {
                names.push(placed.name.clone());
            }
        }
        names
    }

    fn record_runaway(&mut self) {
        let found = self.runaway_junctions();
        for name in found {
            if !self.runaway.contains(&name) {
                self.runaway.push(name);
            }
        }
    }

    fn finish(&mut self, result: Result<(), Stop>) -> Result<(), NonlinearError> {
        self.point.linear.iterations = self.used;
        result.map_err(|stop| match stop {
            Stop::Lost(Some(error)) => error.into(),
            Stop::Lost(None) if !self.runaway.is_empty() => NonlinearError::UnboundedJunction {
                iterations: self.used,
                devices: std::mem::take(&mut self.runaway),
            },
            Stop::Lost(None) | Stop::Budget => NonlinearError::Convergence {
                iterations: self.used,
            },
        })
    }

    /// Newton's method from the last solution, then continuation:
    /// - During DC (`motion.is_none()`): periodic-source homotopy (when periodic behavioral
    ///   sources are present), then pseudo-transient `settle`, then source-stepping `rise`.
    /// - During transient (`motion.is_some()`): `settle` first (warm-started from the previous
    ///   time step to preserve multi-well branch continuity), then periodic-source homotopy,
    ///   then `rise`.
    fn search(&mut self, excitation: Excitation) -> Result<(), Stop> {
        self.saved.clone_from(&self.now);
        let mut lost = match self.newton(Stage::END, ATTEMPT, excitation) {
            Err(Stop::Lost(error)) => error,
            other => return other,
        };
        #[derive(Clone, Copy)]
        enum Continuation {
            Periodic,
            Settle,
            Rise,
        }
        let order = if self.motion.is_some() {
            [
                Continuation::Settle,
                Continuation::Periodic,
                Continuation::Rise,
            ]
        } else {
            [
                Continuation::Periodic,
                Continuation::Settle,
                Continuation::Rise,
            ]
        };
        for step in order {
            let result = match step {
                Continuation::Periodic => {
                    let Some(mut scratch) = self.periodic.take() else {
                        continue;
                    };
                    let result = self.periodic_homotopy(excitation, &mut scratch);
                    self.periodic = Some(scratch);
                    result
                }
                Continuation::Settle => self.settle(excitation),
                Continuation::Rise => self.rise(excitation),
            };
            match result {
                Err(Stop::Lost(error)) => lost = error.or(lost),
                other => return other,
            }
        }
        Err(Stop::Lost(lost))
    }

    /// Ramp periodic behavioral sources from 0 (linear/non-periodic DC bias) to 1 so Newton
    /// starts inside the root band rather than marching across distant `2π` fold bifurcations.
    fn periodic_homotopy(
        &mut self,
        excitation: Excitation,
        saved: &mut Iterate,
    ) -> Result<(), Stop> {
        let reserve = self.limits.max_iterations / 2;
        if reserve > 0 && self.used + reserve >= self.limits.max_iterations {
            return Err(Stop::Lost(None));
        }
        self.now.rest();
        self.newton(
            Stage {
                sources: 1.,
                hold: 0.,
                periodic_scale: 0.,
            },
            STAGE,
            None,
        )?;
        saved.clone_from(&self.now);
        let (mut at, mut step) = (0.0_f64, 0.25_f64);
        loop {
            if reserve > 0 && self.used + reserve >= self.limits.max_iterations {
                return Err(Stop::Lost(None));
            }
            let next = f64::min(at + step, 1.0);
            let result = if next == 1.0 {
                self.newton(Stage::END, STAGE, excitation)
            } else {
                self.newton(
                    Stage {
                        sources: 1.,
                        hold: 0.,
                        periodic_scale: next,
                    },
                    STAGE,
                    None,
                )
            };
            match result {
                Ok(()) if next == 1.0 => return Ok(()),
                Ok(()) => {
                    at = next;
                    step = (step * 1.5).min(1.0);
                    saved.clone_from(&self.now);
                }
                Err(Stop::Lost(error)) => {
                    self.now.clone_from(saved);
                    step *= 0.25;
                    if step < 1e-4 {
                        return Err(Stop::Lost(error));
                    }
                }
                other => return other,
            }
        }
    }

    /// Hold every node at its last voltage by a conductance that falls from step to step.
    ///
    /// These are the implicit steps of a circuit with a capacitor at each node. It leaves an
    /// unstable state and settles in a stable one, also where the last state has ended, as
    /// at the threshold of a trigger.
    fn settle(&mut self, excitation: Excitation) -> Result<(), Stop> {
        let [mut hold, most, least] = HOLDS;
        self.now.clone_from(&self.saved);
        // The slow return after a lost step and the reserve of iterations serve the many wells of
        // periodic sources. Other circuits, such as chains of saturating switches, need their
        // iterations to get back to a small conductance. A source of time alone has no wells.
        let sources = &self.net.behaviorals;
        let folds = sources
            .iter()
            .any(|b| b.expr.has_periodic() && !b.controls.is_empty());
        let mut ever_succeeded = false;
        let mut backed_off = false;
        let mut cooldown: u8 = 0;
        let mut backoff_streak: u8 = 0;
        let reserve = if folds {
            self.limits.max_iterations / 4
        } else {
            0
        };
        while hold > least {
            if reserve > 0 && self.used + reserve >= self.limits.max_iterations {
                return Err(Stop::Lost(None));
            }
            self.held.copy_from_slice(&self.saved.x.head);
            let start = self.used;
            let stage = Stage {
                sources: 1.,
                hold,
                periodic_scale: 1.,
            };
            match self.newton(stage, STAGE, None) {
                Ok(()) => {
                    ever_succeeded = true;
                    let moved = self
                        .now
                        .x
                        .head
                        .iter()
                        .zip(&self.saved.x.head)
                        .fold(0.0_f64, |acc, (a, b)| acc.max((a - b).abs()));
                    let scale = Refined::size(&self.now.x.head).max(1.0);
                    self.saved.clone_from(&self.now);
                    if cooldown > 0 && hold * moved > 1e-3 * scale {
                        // Actively marching along a stiff pseudo-transient trajectory (e.g. across
                        // multi-well periodic folds): hold the stable time step while `|f(x)| =
                        // hold * |dx|` remains large.
                        cooldown -= 1;
                    } else {
                        cooldown = 0;
                        backoff_streak = 0;
                        hold *= if backed_off {
                            match self.used - start {
                                0..=6 => 0.5,
                                7..=12 => 0.7,
                                _ => 0.85,
                            }
                        } else {
                            match self.used - start {
                                0..=6 => 0.1,
                                7..=12 => 0.3,
                                _ => 0.7,
                            }
                        };
                    }
                }
                Err(Stop::Lost(error)) => {
                    self.now.clone_from(&self.saved);
                    if folds && ever_succeeded {
                        backed_off = true;
                        backoff_streak = backoff_streak.saturating_add(1);
                        cooldown = 8u8.saturating_mul(1u8 << backoff_streak.min(4));
                        hold *= 2.0;
                    } else {
                        hold *= 8.0;
                    }
                    if hold > most {
                        return Err(Stop::Lost(error));
                    }
                }
                other => return other,
            }
        }
        self.newton(Stage::END, ATTEMPT, excitation)
    }

    /// Forget the last solution and its pivot order.
    pub fn rest(&mut self) {
        self.now.rest();
        self.factor = None;
    }

    /// Raise all sources together from zero, where every voltage and current is zero.
    fn rise(&mut self, excitation: Excitation) -> Result<(), Stop> {
        self.now.rest();
        let (mut at, mut step) = (0., STEPS[0]);
        self.newton(
            Stage {
                sources: at,
                hold: 0.,
                periodic_scale: 1.,
            },
            STAGE,
            None,
        )?;
        self.saved.clone_from(&self.now);
        loop {
            let next: f64 = f64::min(at + step, 1.);
            let result = if next == 1. {
                self.newton(Stage::END, STAGE, excitation)
            } else {
                let stage = Stage {
                    sources: next,
                    hold: 0.,
                    periodic_scale: 1.,
                };
                self.newton(stage, STAGE, None)
            };
            match result {
                Ok(()) if next == 1. => return Ok(()),
                Ok(()) => {
                    at = next;
                    step *= 1.5;
                    self.saved.clone_from(&self.now);
                }
                Err(Stop::Lost(error)) => {
                    self.now.clone_from(&self.saved);
                    step *= 0.25;
                    if step < STEPS[1] {
                        return Err(Stop::Lost(error));
                    }
                }
                other => return other,
            }
        }
    }

    /// Iterate at one stage. The circuit itself, without a stage, ends with the checks of
    /// its physical residuals; other stages end once a step changes little.
    fn newton(
        &mut self,
        stage: Stage,
        attempts: usize,
        excitation: Excitation,
    ) -> Result<(), Stop> {
        let last = stage.sources == 1. && stage.hold == 0. && stage.periodic_scale == 1.;
        let [full, scaled] = &mut self.rhs;
        for (to, from) in scaled.iter_mut().zip(full.iter()) {
            *to = stage.sources * from;
        }
        let mut previous = f64::INFINITY;
        let mut failed = None;
        // Whether the last correction was so small that the next iterate only needs a check.
        let mut close = false;
        let [part, floor] = NOISE;
        for _ in 0..attempts {
            if self.used == self.limits.max_iterations {
                return Err(Stop::Budget);
            }
            self.used += 1;
            let Some(exact) = self.linearize(stage.periodic_scale == 0.0) else {
                self.record_runaway();
                return Err(Stop::Lost(None));
            };
            if close && exact {
                match self.check(excitation) {
                    Ok(()) => return Ok(()),
                    Err(error) => failed = Some(error),
                }
            }
            if let Err(e) = self.solve(stage) {
                return Err(match e {
                    // Without controlled sources or plugins only a conductance beyond all others,
                    // as of an ideal junction far above its forward voltage, makes the rows
                    // dependent. Plugins can define ideal voltage branches whose parallel loops
                    // are genuinely singular (`RankDeficient`) unless a runaway junction fired.
                    MnaError::RankDeficient
                        if self.net.circuit.controlled.is_empty()
                            && self.net.plugins.is_empty() =>
                    {
                        self.record_runaway();
                        Stop::Lost(None)
                    }
                    MnaError::RankDeficient if !self.net.plugins.is_empty() => {
                        self.record_runaway();
                        if !self.runaway.is_empty() {
                            Stop::Lost(None)
                        } else {
                            Stop::Lost(Some(MnaError::RankDeficient))
                        }
                    }
                    other => Stop::Lost(Some(other)),
                });
            }
            let size = Refined::size(&self.step);
            if !size.is_finite() {
                return Err(Stop::Lost(None));
            }
            if exact {
                if !last {
                    let near = |(x, d): (&f64, &f64)| d.abs() <= 1e-6 * x.abs() + 1e-7;
                    if self.now.x.head.iter().zip(&self.step).all(near) {
                        self.now.x.correct(&self.step);
                        return Ok(());
                    }
                } else if self.now.x.settled(&self.step)
                    || (size > 0.5 * previous
                        && size <= part.mul_add(Refined::size(&self.now.x.head), floor))
                {
                    // Another step would only change the rounding. Larger steps of one size are
                    // those down the exponential of a junction, and go on.
                    match self.check(excitation) {
                        Ok(()) => return self.unique().map_err(|e| Stop::Lost(Some(e))),
                        Err(error) => failed = Some(error),
                    }
                }
                previous = size;
            } else {
                previous = f64::INFINITY;
            }
            close = last
                && exact
                && self.motion.is_some()
                && size <= CLOSE * Refined::size(&self.now.x.head);
            if !self.now.x.correct(&self.step) {
                return Err(Stop::Lost(None));
            }
        }
        Err(Stop::Lost(failed))
    }

    fn linearize(&mut self, skip_periodic_clamp: bool) -> Option<bool> {
        // The nonlinear transient driver also handles passive coupled circuits.
        // With no device states the empty passes are exact and only set warm.
        if self.net.is_linear() {
            self.now.warm = true;
            return Some(true);
        }
        let Iterate {
            x,
            warm,
            diodes,
            bipolars,
            mosfets,
            ekv_mosfets,
            psp103_mosfets,
            power_mosfets,
            plugins,
            behaviorals,
        } = &mut self.now;
        let (net, started, leak, time) = (self.net, *warm, self.leakage, self.time);
        let scratch = &mut self.scratch;
        let plugin_scratch = &mut self.plugin_scratch;
        let rate = self.motion.as_ref().map(|motion| motion.rate);
        let exact = linearize(&net.diodes, diodes, x, started, leak, rate)?
            & linearize(&net.bipolars, bipolars, x, started, leak, rate)?
            & linearize(&net.mosfets, mosfets, x, started, leak, rate)?
            & linearize(&net.ekv_mosfets, ekv_mosfets, x, started, leak, rate)?
            & linearize(&net.psp103_mosfets, psp103_mosfets, x, started, leak, rate)?
            & linearize(&net.power_mosfets, power_mosfets, x, started, leak, rate)?
            & linearize_plugins(
                &net.plugins,
                plugins,
                x,
                started,
                leak,
                rate,
                plugin_scratch,
            )?
            & linearize_behaviorals(
                &net.behaviorals,
                behaviorals,
                x,
                started,
                time,
                skip_periodic_clamp,
                scratch,
            )?;
        *warm = true;
        Some(exact)
    }

    /// Solve for the step from the present unknowns to those of the linearized circuit.
    fn solve(&mut self, stage: Stage) -> Result<(), MnaError> {
        let Self {
            net,
            system,
            now,
            motion,
            ..
        } = self;
        let (x, held) = (&now.x, &self.held);
        let sums = match (&*motion, &self.values) {
            (Some(Motion { fine: true, .. }), Some((_, sums))) => sums.as_slice(),
            _ => &[],
        };
        // A node takes the same hold whether it stands for an island or not.
        let volts = |node: usize| stage.hold * (x.head[node] - held[node]);
        let leaving = |out: &mut dyn FnMut(usize, f64)| {
            for &row in &system.islands().nodes {
                out(row, volts(row));
                if let Some(rest) = sums.get(row) {
                    out(row, -rest.value().into_base() / system.unit(row));
                }
            }
            for (dev, at, row, sign) in leaving_behaviorals(&net.behaviorals, system) {
                let current = dev.current(&now.behaviorals[at], x, stage.periodic_scale);
                out(row, sign * current / system.unit(row));
            }
        };
        let attached = |out: &mut dyn FnMut(usize, f64)| {
            let mut add = |node: usize, current: f64| {
                if node != 0 {
                    out(node, current / system.unit(node));
                }
            };
            currents(&net.diodes, &now.diodes, x, &mut add);
            currents(&net.bipolars, &now.bipolars, x, &mut add);
            currents(&net.mosfets, &now.mosfets, x, &mut add);
            currents(&net.ekv_mosfets, &now.ekv_mosfets, x, &mut add);
            currents(&net.psp103_mosfets, &now.psp103_mosfets, x, &mut add);
            currents(&net.power_mosfets, &now.power_mosfets, x, &mut add);
            currents_plugins(&net.plugins, &now.plugins, x, &mut add);
            currents_behaviorals(
                &net.behaviorals,
                &now.behaviorals,
                x,
                stage.periodic_scale,
                &mut add,
            );
            flows(net, now, motion, &mut add);
            for (node, rest) in sums.iter().enumerate().skip(1) {
                let rest = rest.value().into_base();
                if rest != 0. {
                    add(node, -rest);
                }
            }
            if stage.hold != 0. {
                (1..system.node_count()).for_each(|node| out(node, volts(node)));
            }
        };
        let (residual, carry) = (&mut self.residual, &mut self.step);
        system.residual(x, &self.rhs[1], residual, carry, attached, leaving);
        self.step[0] = 0.;
        // Without devices the matrix of the last iteration still holds.
        if net.is_linear()
            && self.factored == Some(stage.hold)
            && let Some(factor) = &mut self.factor
        {
            factor.solve(&self.residual[1..], &mut self.step[1..]);
            return Ok(());
        }
        self.factored = None;
        let matrix = &mut self.matrix;
        matrix.restore();
        for _ in 1..system.node_count() {
            matrix.add(stage.hold);
        }
        stamp(&net.diodes, &now.diodes, system, matrix);
        stamp(&net.bipolars, &now.bipolars, system, matrix);
        stamp(&net.mosfets, &now.mosfets, system, matrix);
        stamp(&net.ekv_mosfets, &now.ekv_mosfets, system, matrix);
        stamp(&net.psp103_mosfets, &now.psp103_mosfets, system, matrix);
        stamp(&net.power_mosfets, &now.power_mosfets, system, matrix);
        stamp_plugins(&net.plugins, &now.plugins, system, matrix);
        stamp_behaviorals(
            &net.behaviorals,
            &now.behaviorals,
            system,
            stage.periodic_scale,
            matrix,
        );
        for &row in &system.islands().nodes {
            matrix.clear_row(row - 1);
        }
        for _ in &system.islands().nodes {
            matrix.add(stage.hold);
        }
        for (dev, at, row, sign) in leaving_behaviorals(&net.behaviorals, system) {
            let factor = sign * dev.scale(stage.periodic_scale) / system.unit(row);
            for (&control, &g) in dev.controls.iter().zip(&now.behaviorals[at].grad) {
                if control != 0 {
                    matrix.add(factor * g);
                }
            }
        }
        system.island_coefficients(|_, _, value| matrix.add(value));
        let factor = match self.factor.take() {
            Some(mut factor) => factor.refresh(matrix).then_some(factor),
            None => None,
        };
        let factor = match factor {
            Some(factor) => factor,
            None => {
                self.reordered = true;
                Replay::new(matrix)?
            }
        };
        self.factored = Some(stage.hold);
        self.factor
            .insert(factor)
            .solve(&self.residual[1..], &mut self.step[1..]);
        Ok(())
    }

    /// Check the residual of every equation with the exact device currents.
    fn check(&mut self, excitation: Excitation) -> Result<(), MnaError> {
        let (net, now) = (self.net, &self.now);
        let x = &now.x;
        let mut limits = self.limits;
        if let Some(motion) = &self.motion {
            limits.current_absolute *= motion.brevity;
        }
        let circuit = self.values.as_ref().map_or(&net.circuit, |v| &v.0);
        self.point.linear.project(
            circuit,
            &self.system,
            &x.head,
            |a, b| x.difference(a, b),
            excitation,
            limits,
            &mut self.balance,
            |out| {
                let mut add =
                    |node: usize, current: f64| out(node, ElectricCurrent::from_base(current));
                currents(&net.diodes, &now.diodes, x, &mut add);
                currents(&net.bipolars, &now.bipolars, x, &mut add);
                currents(&net.mosfets, &now.mosfets, x, &mut add);
                currents(&net.ekv_mosfets, &now.ekv_mosfets, x, &mut add);
                currents(&net.psp103_mosfets, &now.psp103_mosfets, x, &mut add);
                currents(&net.power_mosfets, &now.power_mosfets, x, &mut add);
                currents_plugins(&net.plugins, &now.plugins, x, &mut add);
                currents_behaviorals(&net.behaviorals, &now.behaviorals, x, 1.0, &mut add);
                flows(net, now, &self.motion, &mut add);
                if let Some(motion) = &self.motion {
                    // The reference has no equation of its own. It takes what is left over at
                    // all other nodes, so all currents decide how much that may be.
                    add(0, motion.size);
                    add(0, -motion.size);
                }
            },
        )
    }

    /// Controlled sources can satisfy every equation without a unique solution.
    ///
    /// The test costs more than a factor. The steps of a time integration start from an
    /// operating point that has passed it, and rely on the pivots from there on.
    fn unique(&self) -> Result<(), MnaError> {
        if (!self.net.circuit.controlled.is_empty()
            || !self.net.behaviorals.is_empty()
            || !self.net.plugins.is_empty())
            && self.motion.is_none()
        {
            rank::independent(self.matrix.rows()?).map(drop)
        } else {
            Ok(())
        }
    }

    /// Terminal currents in the order in which the terminals were given.
    fn report(&mut self) {
        if self.point.currents.is_empty() {
            return;
        }
        let (net, now) = (self.net, &self.now);
        let linear_amperes = &self.point.linear.probes.amperes;
        let out = &mut self.point.currents;
        let mut set = |at: usize, currents: &[f64]| {
            for (to, &current) in out[at..].iter_mut().zip(currents) {
                *to = ElectricCurrent::from_base(current);
            }
        };
        for (d, s) in net.diodes.iter().zip(&now.diodes) {
            set(d.at, &s.load.current);
        }
        for (d, s) in net.bipolars.iter().zip(&now.bipolars) {
            // The base resistance passes on what the inner base takes.
            let [collector, base, inner, emitter] = s.load.current;
            set(d.at, &[collector, base + inner, emitter]);
        }
        for (d, s) in net.mosfets.iter().zip(&now.mosfets) {
            let [drain, gate, bulk, source] = s.load.current;
            set(d.at, &[drain, gate, source, bulk]);
        }
        for (d, s) in net.ekv_mosfets.iter().zip(&now.ekv_mosfets) {
            let [drain, gate, bulk, source] = s.load.current;
            set(d.at, &[drain, gate, source, bulk]);
        }
        for (d, s) in net.psp103_mosfets.iter().zip(&now.psp103_mosfets) {
            let [drain, gate, bulk, source] = s.load.current;
            set(d.at, &[drain, gate, source, bulk]);
        }
        for (d, s) in net.power_mosfets.iter().zip(&now.power_mosfets) {
            set(d.at, &s.load.current);
        }
        for (d, s) in net.plugins.iter().zip(&now.plugins) {
            set(d.at, &s.currents[..d.external_terminals]);
        }
        for (d, s) in net.behaviorals.iter().zip(&now.behaviorals) {
            let current = match d.buffer_part {
                Some(part) => linear_amperes[part].1.into_base(),
                None => s.current,
            };
            set(d.at, &[current, -current]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::mna::nonlinear::circuit::NonlinearCircuit;
    use crate::{BehavioralExpr, parse};

    #[test]
    fn periodic_ramp_keeps_the_start_for_settling() {
        let mut ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        let plain = Session::new(&ckt.net, NewtonOptions::default(), None).unwrap();
        assert!(plain.periodic.is_none());
        drop(plain);
        ckt.behavioral_current(
            "B1",
            ["out", "0"],
            BehavioralExpr::parse("sin(V(out))").unwrap(),
        )
        .unwrap();
        let mut session = Session::new(&ckt.net, NewtonOptions::default(), None).unwrap();
        let mut scratch = session.periodic.take().unwrap();
        let node = ckt.net.behaviorals[0].controls[0];
        session.saved.x.head[node] = 0.25;
        let start = session.saved.x.head.clone();
        let buffer = scratch.x.head.as_ptr();
        assert!(session.periodic_homotopy(None, &mut scratch).is_ok());
        assert_eq!(scratch.x.head[node], 0.);
        assert_eq!(scratch.x.head.as_ptr(), buffer);
        assert_eq!(session.saved.x.head, start);
        session.used = session.limits.max_iterations;
        assert!(matches!(
            session.periodic_homotopy(None, &mut scratch),
            Err(Stop::Lost(_))
        ));
        assert_eq!(session.saved.x.head, start);
    }

    #[test]
    fn place_linearizes_periodic_and_domain_restricted_behaviorals_at_target() {
        // 1. Periodic behavioral source: placing at a new operating point > MAX_PERIODIC_STEP away
        //    must linearize directly at `potentials` without damping toward the previous state.
        let mut ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt.behavioral_current(
            "B1",
            ["out", "0"],
            BehavioralExpr::parse("sin(V(out))").unwrap(),
        )
        .unwrap();
        let mut session = Session::new(&ckt.net, NewtonOptions::default(), None).unwrap();
        session.run(None).unwrap();
        assert_eq!(session.now.behaviorals[0].volts, vec![0.0]);
        let mut moved = vec![0.0; session.now.x.head.len()];
        let out_node = ckt.net.behaviorals[0].controls[0];
        moved[out_node] = 3.0;
        assert!(session.place(&moved).is_some());
        assert!(
            (session.now.behaviorals[0].volts[0] - 3.0).abs() < 1e-12,
            "place() damped periodic behavioral away from 3.0: got {:?}",
            session.now.behaviorals[0].volts
        );
        assert!((session.now.behaviorals[0].current - 3.0_f64.sin()).abs() < 1e-12);

        // 2. Domain-restricted behavioral source: placing outside domain after a valid point must
        //    return None instead of halving back toward the stale valid voltage.
        let mut ln_ckt = NonlinearCircuit::new(parse("V1 in 0 2\nR1 in out 1k\n").unwrap());
        ln_ckt
            .behavioral_current(
                "Bln",
                ["out", "0"],
                BehavioralExpr::parse("1e-6 * ln(V(out))").unwrap(),
            )
            .unwrap();
        let mut ln_session = Session::new(&ln_ckt.net, NewtonOptions::default(), None).unwrap();
        ln_session.run(None).unwrap();
        let mut invalid = ln_session.now.x.head.clone();
        let ln_node = ln_ckt.net.behaviorals[0].controls[0];
        invalid[ln_node] = -1.0;
        assert!(
            ln_session.place(&invalid).is_none(),
            "place() must reject out-of-domain behavioral voltages"
        );
    }

    #[test]
    fn r11_3_periodic_domain_hole_keeps_alpha_lo_instead_of_teleporting() {
        // Expression is valid for V <= 0.4 and V >= 1.6, and returns None inside (0.4, 1.6).
        // Starting from old = 0.0 and stepping to present = 2.0:
        // - alpha = 1.0 (V = 2.0) is valid with periodic delta = 2.0 > MAX_PERIODIC_STEP (pi/2).
        // - First trial (0.5 -> V = 1.0) and second trial (0.25 -> V = 0.5) hit the domain hole.
        // - Bisection converges onto the domain boundary at alpha = 0.2 (V = 0.4), where
        //   d = 0.4 < 0.5 * MAX_PERIODIC_STEP and valid_hi (1.0) != alpha_hi (~0.2).
        // - Must keep alpha_lo (~0.2 -> V <= 0.4), NOT teleport across the hole to valid_hi (2.0)!
        let mut ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt.behavioral_current(
            "Bhole",
            ["out", "0"],
            BehavioralExpr::parse("sin(V(out)) + sqrt((V(out) - 1.0)^2 - 0.36)").unwrap(),
        )
        .unwrap();
        let mut session = Session::new(&ckt.net, NewtonOptions::default(), None).unwrap();
        let out_node = ckt.net.behaviorals[0].controls[0];
        let mut x = Refined::new(session.now.x.head.len());
        // Seed warm state at V(out) = 0.0.
        assert!(session.place(&x.head).is_some());
        assert_eq!(session.now.behaviorals[0].volts, vec![0.0]);

        // Now step toward V(out) = 2.0 (across the domain hole).
        x.head[out_node] = 2.0;
        let mut scratch = BehavioralScratch::default();
        let exact = linearize_behaviorals(
            &ckt.net.behaviorals,
            &mut session.now.behaviorals,
            &x,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("domain-hole step should remain valid on alpha_lo");
        assert!(!exact, "step should be damped to the domain boundary");
        let landed = session.now.behaviorals[0].volts[0];
        assert!(
            (0.39..=0.400_001).contains(&landed),
            "expected domain-hole bracket to stop near V=0.4, not teleport to valid_hi=2.0; got {landed}"
        );

        // Contrast: a genuine jump discontinuity (valid on both sides, `valid_hi == alpha_hi`)
        // must still step cleanly across to `valid_hi`.
        let mut jump_ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        jump_ckt
            .behavioral_current(
                "Bjump",
                ["out", "0"],
                BehavioralExpr::parse("sin(if(V(out) > 0.4, 10.0 + 0.1 * V(out), V(out)))")
                    .unwrap(),
            )
            .unwrap();
        let mut jsession = Session::new(&jump_ckt.net, NewtonOptions::default(), None).unwrap();
        let jnode = jump_ckt.net.behaviorals[0].controls[0];
        let mut jx = Refined::new(jsession.now.x.head.len());
        assert!(jsession.place(&jx.head).is_some());
        jx.head[jnode] = 2.0;
        let _ = linearize_behaviorals(
            &jump_ckt.net.behaviorals,
            &mut jsession.now.behaviorals,
            &jx,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("jump discontinuity should succeed");
        let jlanded = jsession.now.behaviorals[0].volts[0];
        assert!(
            jlanded > 0.4 && jlanded < 0.41,
            "genuine jump discontinuity should step just past 0.4, got {jlanded}"
        );

        // Domain hole starting right at `old` (`V in (0.0, 1.6)` is invalid while `V = 0.0` and
        // `V = 2.0` are valid): `alpha_lo` stays `0.0` and `last_valid` is `false`. Must return
        // `None` instead of teleporting across the hole to unclamped `valid_hi` (`V = 2.0`).
        let mut edge_ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        edge_ckt
            .behavioral_current(
                "Bedge",
                ["out", "0"],
                BehavioralExpr::parse("sin(V(out)) + sqrt(V(out) * (V(out) - 1.6))").unwrap(),
            )
            .unwrap();
        let mut esession = Session::new(&edge_ckt.net, NewtonOptions::default(), None).unwrap();
        let enode = edge_ckt.net.behaviorals[0].controls[0];
        let mut ex = Refined::new(esession.now.x.head.len());
        assert!(esession.place(&ex.head).is_some());
        ex.head[enode] = 2.0;
        assert!(
            linearize_behaviorals(
                &edge_ckt.net.behaviorals,
                &mut esession.now.behaviorals,
                &ex,
                true,
                0.0,
                false,
                &mut scratch,
            )
            .is_none(),
            "domain hole immediately adjacent to old (alpha_lo == 0) must return None, not teleport to valid_hi"
        );
    }

    #[test]
    fn r13_1_periodic_bisection_scale_invariant_below_1e_18() {
        let mut scratch = BehavioralScratch::default();

        // 1. Path A (`halvings = 60` domain hole):
        //    Pre-loop halves `alpha` 60 times down to `2^-60 ≈ 8.674e-19 <= 1e-18` (because
        //    `sqrt(9e-19 - V(out))` fails for `V >= 2^-59` and succeeds at `V = 2^-60`).
        //    At `V = 2^-60`, `3e18 * V ≈ 2.602 > MAX_PERIODIC_STEP`, and `(0.2*h, 0.8*h)` is a
        //    domain hole while `[0, 0.2*h]` is valid. Must bisect down to `~0.2 * 2^-60` rather
        //    than aborting with `None` on the first hit due to an absolute `1e-18` width floor.
        let h = 2.0_f64.powi(-60);
        let c = 0.5 * h;
        let r_sq = (0.3 * h).powi(2);
        let path_a_expr = format!(
            "sin(3e18 * V(out)) + sqrt(9e-19 - V(out)) + sqrt((V(out) - {c:.17e})^2 - {r_sq:.17e})"
        );
        let mut ckt_a = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_a
            .behavioral_current(
                "Ba",
                ["out", "0"],
                BehavioralExpr::parse(&path_a_expr).unwrap(),
            )
            .unwrap();
        let mut sess_a = Session::new(&ckt_a.net, NewtonOptions::default(), None).unwrap();
        let node_a = ckt_a.net.behaviorals[0].controls[0];
        let mut xa = Refined::new(sess_a.now.x.head.len());
        assert!(sess_a.place(&xa.head).is_some());
        xa.head[node_a] = 1.0;
        let exact_a = linearize_behaviorals(
            &ckt_a.net.behaviorals,
            &mut sess_a.now.behaviorals,
            &xa,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("Path A (halvings=60) domain hole must bisect to valid boundary instead of returning None");
        assert!(!exact_a);
        let landed_a = sess_a.now.behaviorals[0].volts[0];
        assert!(
            (0.19 * h..=0.200_1 * h).contains(&landed_a),
            "Path A should land near 0.2 * 2^-60 ({:.6e}), got {landed_a:.6e}",
            0.2 * h
        );

        // 2. Path B (`delta >= 1e18` domain hole):
        //    At `alpha = 1.0`, `delta = 1e20`. Iter 0 shrinks to `alpha_hi = 1e-12` (`d = 1e8`),
        //    iter 1 tries `~1.49e-20`, which falls inside the domain hole `(0.5e-20, 1.95e-19)`.
        //    Must continue bisecting into `[0, 0.5e-20]` instead of aborting on `alpha_hi <= 1e-18`.
        let mut ckt_b = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_b
            .behavioral_current(
                "Bb",
                ["out", "0"],
                BehavioralExpr::parse("sin(1e20 * V(out)) + sqrt((V(out) - 1e-19)^2 - 9.025e-39)")
                    .unwrap(),
            )
            .unwrap();
        let mut sess_b = Session::new(&ckt_b.net, NewtonOptions::default(), None).unwrap();
        let node_b = ckt_b.net.behaviorals[0].controls[0];
        let mut xb = Refined::new(sess_b.now.x.head.len());
        assert!(sess_b.place(&xb.head).is_some());
        xb.head[node_b] = 1.0;
        let exact_b = linearize_behaviorals(
            &ckt_b.net.behaviorals,
            &mut sess_b.now.behaviorals,
            &xb,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("Path B (delta>=1e18) domain hole must bisect to valid boundary instead of returning None");
        assert!(!exact_b);
        let landed_b = sess_b.now.behaviorals[0].volts[0];
        assert!(
            (0.49e-20..=0.500_1e-20).contains(&landed_b),
            "Path B should land near 0.5e-20, got {landed_b:.6e}"
        );

        // 3a. Smooth `sin(1e10 * V(out))` clamping under huge Newton trial (`present = 1e15`):
        //     `delta = 1e25` pushes `alpha_hi` to `1e-24` (`d = 10 > MAX_PERIODIC_STEP`).
        //     Must keep shrinking until `1e10 * V(out) <= MAX_PERIODIC_STEP` instead of breaking
        //     unclamped when `alpha_hi <= 1e-18`.
        let mut ckt_s = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_s
            .behavioral_current(
                "Bs",
                ["out", "0"],
                BehavioralExpr::parse("sin(1e10 * V(out))").unwrap(),
            )
            .unwrap();
        let mut sess_s = Session::new(&ckt_s.net, NewtonOptions::default(), None).unwrap();
        let node_s = ckt_s.net.behaviorals[0].controls[0];
        let mut xs = Refined::new(sess_s.now.x.head.len());
        assert!(sess_s.place(&xs.head).is_some());
        xs.head[node_s] = 1e15;
        let exact_s = linearize_behaviorals(
            &ckt_s.net.behaviorals,
            &mut sess_s.now.behaviorals,
            &xs,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("smooth sin(1e10 * V(out)) should clamp cleanly");
        assert!(!exact_s);
        let landed_s = sess_s.now.behaviorals[0].volts[0];
        let phase_s = 1e10 * landed_s;
        assert!(
            (0.5 * MAX_PERIODIC_STEP..=MAX_PERIODIC_STEP * (1.0 + 1e-9)).contains(&phase_s),
            "smooth sin(1e10 * V(out)) must clamp phase into [0.5*cap, cap], got phase={phase_s}"
        );

        // 3b. Smooth nonlinear curve at `alpha_hi <= 1e-18` must NOT falsely trigger the jump
        //     discontinuity teleport (`valid_hi == alpha_hi`) when `d < 0.5 * cap` sets `alpha_lo`.
        let mut ckt_nl = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_nl
            .behavioral_current(
                "Bnl",
                ["out", "0"],
                BehavioralExpr::parse("sin(1e10 * V(out) * (1 + 1e10 * V(out)))").unwrap(),
            )
            .unwrap();
        let mut sess_nl = Session::new(&ckt_nl.net, NewtonOptions::default(), None).unwrap();
        let node_nl = ckt_nl.net.behaviorals[0].controls[0];
        let mut xnl = Refined::new(sess_nl.now.x.head.len());
        assert!(sess_nl.place(&xnl.head).is_some());
        xnl.head[node_nl] = 1e15;
        let exact_nl = linearize_behaviorals(
            &ckt_nl.net.behaviorals,
            &mut sess_nl.now.behaviorals,
            &xnl,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("smooth nonlinear curve must bisect cleanly without false jump teleport");
        assert!(!exact_nl);
        let landed_nl = sess_nl.now.behaviorals[0].volts[0];
        let phase_nl = 1e10 * landed_nl * (1.0 + 1e10 * landed_nl);
        assert!(
            (0.5 * MAX_PERIODIC_STEP..=MAX_PERIODIC_STEP * (1.0 + 1e-9)).contains(&phase_nl),
            "smooth nonlinear curve must clamp phase into [0.5*cap, cap], not teleport to valid_hi; got phase={phase_nl}"
        );

        // 3c. Domain hole immediately adjacent to nonzero `old = 1.0` with huge `delta`:
        //     Must return `None` once trial collapses to `state.volts` instead of treating `old`
        //     as a valid step `alpha_lo > 0`.
        let mut ckt_adj = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_adj
            .behavioral_current(
                "Badj",
                ["out", "0"],
                BehavioralExpr::parse(
                    "sin(1e10 * (V(out) - 1.0)) + sqrt((V(out) - 1.0) * (V(out) - 1.6))",
                )
                .unwrap(),
            )
            .unwrap();
        let mut sess_adj = Session::new(&ckt_adj.net, NewtonOptions::default(), None).unwrap();
        let node_adj = ckt_adj.net.behaviorals[0].controls[0];
        let mut xadj = Refined::new(sess_adj.now.x.head.len());
        xadj.head[node_adj] = 1.0;
        assert!(sess_adj.place(&xadj.head).is_some());
        xadj.head[node_adj] = 2.0;
        assert!(
            linearize_behaviorals(
                &ckt_adj.net.behaviorals,
                &mut sess_adj.now.behaviorals,
                &xadj,
                true,
                0.0,
                false,
                &mut scratch,
            )
            .is_none(),
            "domain hole immediately adjacent to nonzero old=1.0 must return None when trial collapses to state.volts"
        );
    }

    #[test]
    fn r13_1_periodic_bisection_geometric_undershoot_exhaustion_and_atomic_none() {
        let mut scratch = BehavioralScratch::default();

        // 1. Secant ULP undershoot after many `1e-12` shrinks (`old = 1e-80`, `new = 1e131`):
        //    Geometric bisection on `(zero_lo, alpha_hi)` finds the representable smooth clamping
        //    point (`dv ≈ 0.94e-95`, ~5 ULPs above `old`) well within the 48-iteration budget
        //    instead of permanently falling back to 40 linear halvings and exiting unclamped.
        let mut ckt_a = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_a
            .behavioral_current(
                "Ba",
                ["out", "0"],
                BehavioralExpr::parse(
                    "sin(1e95 * (V(out) - 1e-80) + 0.5e100 * ((V(out) - 1e-80 - 1e-94) + abs(V(out) - 1e-80 - 1e-94)))",
                )
                .unwrap(),
            )
            .unwrap();
        let mut sess_a = Session::new(&ckt_a.net, NewtonOptions::default(), None).unwrap();
        let node_a = ckt_a.net.behaviorals[0].controls[0];
        let mut xa = Refined::new(sess_a.now.x.head.len());
        xa.head[node_a] = 1e-80;
        assert!(sess_a.place(&xa.head).is_some());
        xa.head[node_a] = 1e131;
        let exact_a = linearize_behaviorals(
            &ckt_a.net.behaviorals,
            &mut sess_a.now.behaviorals,
            &xa,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("smooth curve after secant undershoot must clamp cleanly");
        assert!(!exact_a);
        let dv_a = sess_a.now.behaviorals[0].volts[0] - 1e-80;
        let phase_a = 1e95 * dv_a + 0.5e100 * ((dv_a - 1e-94) + (dv_a - 1e-94).abs());
        assert!(
            (0.5 * MAX_PERIODIC_STEP..=MAX_PERIODIC_STEP * (1.0 + 1e-9)).contains(&phase_a),
            "must clamp phase into [0.5*cap, cap], got phase={phase_a:.6e}"
        );

        // 2. Secant ULP undershoot combined with a domain hole `(old + 1e-95, old + 0.5e-85)`:
        //    Geometric bisection locates the valid ~5-ULP region `[old, old + 1e-95]` instead of
        //    exhausting 48 linear halvings inside the hole and falsely returning `None`.
        let mut ckt_b = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_b
            .behavioral_current(
                "Bb",
                ["out", "0"],
                BehavioralExpr::parse(
                    "sin(1e95 * (V(out) - 1e-80) + 0.5e100 * ((V(out) - 1e-80 - 1e-94) + abs(V(out) - 1e-80 - 1e-94))) + sqrt((V(out) - 1e-80 - 1e-95) * (V(out) - 1e-80 - 0.5e-85))",
                )
                .unwrap(),
            )
            .unwrap();
        let mut sess_b = Session::new(&ckt_b.net, NewtonOptions::default(), None).unwrap();
        let node_b = ckt_b.net.behaviorals[0].controls[0];
        let mut xb = Refined::new(sess_b.now.x.head.len());
        xb.head[node_b] = 1e-80;
        assert!(sess_b.place(&xb.head).is_some());
        xb.head[node_b] = 1e131;
        let exact_b = linearize_behaviorals(
            &ckt_b.net.behaviorals,
            &mut sess_b.now.behaviorals,
            &xb,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("valid region below domain hole after secant undershoot must not return None");
        assert!(!exact_b);
        let dv_b = sess_b.now.behaviorals[0].volts[0] - 1e-80;
        let phase_b = 1e95 * dv_b + 0.5e100 * ((dv_b - 1e-94) + (dv_b - 1e-94).abs());
        assert!(
            dv_b > 0.0 && dv_b <= 1e-95 && phase_b <= MAX_PERIODIC_STEP * (1.0 + 1e-9),
            "must land inside valid clamped region (0, 1e-95], got dv={dv_b:.6e}, phase={phase_b:.6e}"
        );

        // 3. Loop budget exhaustion while `alpha_lo > 0.0` on a `d > cap` iteration:
        //    After ~35 halvings through the domain hole `(2e-11, 0.9)`, only ~12 iterations remain
        //    to bisect a steep smooth bump inside `(1.7e-11, 2e-11)`. If the 48-iteration loop ends
        //    without converging to `1e-6 * alpha_hi`, `linearize_behaviorals` must restore `alpha_lo`
        //    instead of returning the unconverged unclamped `d > cap` trial.
        let c = 0.45 + 1e-11;
        let r_sq = (0.45 - 1e-11_f64).powi(2);
        let expr_c = format!(
            "sin(2 * V(out) + 2.5e29 * ((V(out) - 1.7e-11) + abs(V(out) - 1.7e-11)) * ((2.0e-11 - V(out)) + abs(2.0e-11 - V(out)))) + sqrt((V(out) - {c:.17e})^2 - {r_sq:.17e})"
        );
        let mut ckt_c = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_c
            .behavioral_current("Bc", ["out", "0"], BehavioralExpr::parse(&expr_c).unwrap())
            .unwrap();
        let mut sess_c = Session::new(&ckt_c.net, NewtonOptions::default(), None).unwrap();
        let node_c = ckt_c.net.behaviorals[0].controls[0];
        let mut xc = Refined::new(sess_c.now.x.head.len());
        assert!(sess_c.place(&xc.head).is_some());
        xc.head[node_c] = 1.0;
        let exact_c = linearize_behaviorals(
            &ckt_c.net.behaviorals,
            &mut sess_c.now.behaviorals,
            &xc,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("loop exhaustion with alpha_lo > 0 must restore clamped alpha_lo");
        assert!(!exact_c);
        let landed_c = sess_c.now.behaviorals[0].volts[0];
        let phase_c = 2.0 * landed_c
            + 2.5e29
                * ((landed_c - 1.7e-11) + (landed_c - 1.7e-11).abs())
                * ((2.0e-11 - landed_c) + (2.0e-11 - landed_c).abs());
        assert!(
            phase_c <= MAX_PERIODIC_STEP * (1.0 + 1e-9),
            "must restore clamped alpha_lo when budget exhausts on d > cap, got phase={phase_c:.6e}"
        );

        // 4. Atomic `None` return: rejecting a step into an adjacent domain hole must not mutate
        //    `periodic_streak`, `periodic_osc`, `periodic_clamps`, or `periodic_sign`.
        let mut ckt_d = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt_d
            .behavioral_current(
                "Bd",
                ["out", "0"],
                BehavioralExpr::parse("sin(V(out)) + sqrt(V(out) * (V(out) - 1.6))").unwrap(),
            )
            .unwrap();
        let mut sess_d = Session::new(&ckt_d.net, NewtonOptions::default(), None).unwrap();
        let node_d = ckt_d.net.behaviorals[0].controls[0];
        let mut xd = Refined::new(sess_d.now.x.head.len());
        assert!(sess_d.place(&xd.head).is_some());
        xd.head[node_d] = 2.0;
        let before = (
            sess_d.now.behaviorals[0].periodic_streak,
            sess_d.now.behaviorals[0].periodic_osc,
            sess_d.now.behaviorals[0].periodic_clamps,
            sess_d.now.behaviorals[0].periodic_sign,
        );
        assert!(
            linearize_behaviorals(
                &ckt_d.net.behaviorals,
                &mut sess_d.now.behaviorals,
                &xd,
                true,
                0.0,
                false,
                &mut scratch,
            )
            .is_none()
        );
        let after = (
            sess_d.now.behaviorals[0].periodic_streak,
            sess_d.now.behaviorals[0].periodic_osc,
            sess_d.now.behaviorals[0].periodic_clamps,
            sess_d.now.behaviorals[0].periodic_sign,
        );
        assert_eq!(
            after, before,
            "rejected linearization must leave periodic counters unchanged"
        );
    }

    #[test]
    fn r14_1_periodic_bisection_iter_47_ulp_collapse_keeps_volts_and_eval_synchronized() {
        // Regression for PR #420: when iteration 47 hits `*target == state.volts` with
        // `alpha_lo == 0.0 && trial < 0.5 * alpha_hi`, the loop used to exit on `continue`
        // leaving `target == old` while `value`, `grad`, and `new_periodic` held the evaluation
        // from `valid_hi` (`state.volts = 1.0`, `state.current = +0.598472`, desync = 0.5985).
        let mut ckt = NonlinearCircuit::new(parse("R1 out 0 1k\n").unwrap());
        ckt.behavioral_current(
            "Bdesync",
            ["out", "0"],
            BehavioralExpr::parse("sin(2.5 * tanh(1e17 * (V(out) - 1.0)))").unwrap(),
        )
        .unwrap();
        let mut sess = Session::new(&ckt.net, NewtonOptions::default(), None).unwrap();
        let node = ckt.net.behaviorals[0].controls[0];
        let mut x = Refined::new(sess.now.x.head.len());
        x.head[node] = 1.0;
        assert!(sess.place(&x.head).is_some());
        x.head[node] = 1.0 + 1e4;
        let mut scratch = BehavioralScratch::default();
        let exact = linearize_behaviorals(
            &ckt.net.behaviorals,
            &mut sess.now.behaviorals,
            &x,
            true,
            0.0,
            false,
            &mut scratch,
        )
        .expect("steep step discontinuity must linearize without failing");
        assert!(!exact);

        let st = &sess.now.behaviorals[0];
        let mut check_tape = Tape::default();
        let mut check_grad = vec![0.0; st.volts.len()];
        let mut check_periodic = Vec::new();
        let expected_i = ckt.net.behaviorals[0]
            .expr
            .eval_with_grad_on_periodic(
                &st.volts,
                0.0,
                &mut check_tape,
                &mut check_grad,
                &mut check_periodic,
            )
            .expect("committed volts must be evaluable");
        assert!(
            st.volts[0] > 1.0,
            "committed volts must restore valid_hi > 1.0 rather than collapsing to old=1.0, got {}",
            st.volts[0]
        );
        assert!(
            (st.current - expected_i).abs() < 1e-12,
            "state.current ({}) desynchronized from eval(state.volts={}) ({expected_i})",
            st.current,
            st.volts[0]
        );
        assert!(
            (st.grad[0] - check_grad[0]).abs() <= 1e-12 * (1.0 + check_grad[0].abs()),
            "state.grad ({}) desynchronized from grad(state.volts) ({})",
            st.grad[0],
            check_grad[0]
        );
        assert_eq!(st.periodic_args, check_periodic);
    }
}
