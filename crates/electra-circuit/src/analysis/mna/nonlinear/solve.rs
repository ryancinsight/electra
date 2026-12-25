//! Newton's method on the normalized equations.
use super::circuit::{NonlinearCircuit, Placed};
use super::device::{Load, Model};
use super::{NewtonOptions, NonlinearError, NonlinearPoint};
use crate::analysis::excitation::{CurrentSum, Excitation};
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::analysis::mna::system::{Refined, rank};
use crate::analysis::mna::{Balance, Drive, MnaError, MnaOptions, MnaPoint, System};
use crate::{Circuit, ElectricConductance, ElectricCurrent};
use athena_core::LinearOperator;

/// Linear solutions of one attempt without a continuation.
const ATTEMPT: usize = 60;
/// Linear solutions for one step of a continuation.
const STAGE: usize = 40;
/// Largest step that can be rounding: over the largest unknown, and in volt.
const NOISE: [f64; 2] = [1e-9, 1e-15];
/// First and least step of the sources, over their full value.
const STEPS: [f64; 2] = [0.1, 1e-5];
/// First, largest and least conductance that holds a node, over the largest one of its
/// linear parts. The least one no longer matters beside the leakage of the devices.
const HOLDS: [f64; 3] = [10., 1e9, 1e-13];

/// Last linearization of a device.
#[derive(Clone, Copy)]
struct State<const N: usize> {
    volts: [f64; N],
    load: Load<N>,
}

impl<const N: usize> State<N> {
    const REST: Self = Self {
        volts: [0.; N],
        load: Load::ZERO,
    };
}

/// Everything that a step of Newton's method changes.
pub(super) struct Iterate {
    pub x: Refined,
    /// Whether the devices have a linearization yet.
    warm: bool,
    diodes: Vec<State<2>>,
    bipolars: Vec<State<4>>,
    mosfets: Vec<State<4>>,
    power_mosfets: Vec<State<3>>,
}

impl Iterate {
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
            power_mosfets: self.power_mosfets.clone(),
        }
    }
    /// Copy without new memory. The derived method would allocate.
    fn clone_from(&mut self, source: &Self) {
        self.x.copy_from(&source.x);
        self.warm = source.warm;
        self.diodes.copy_from_slice(&source.diodes);
        self.bipolars.copy_from_slice(&source.bipolars);
        self.mosfets.copy_from_slice(&source.mosfets);
        self.power_mosfets.copy_from_slice(&source.power_mosfets);
    }
}

fn volts<const N: usize>(x: &Refined, nodes: [usize; N]) -> [f64; N] {
    nodes.map(|node| x.difference(node, nodes[N - 1]))
}

/// Linearize devices at the present voltages, or closer to the last linearization.
/// Returns whether all took the present voltages, or `None` outside the range of a model.
fn linearize<M: Model<N>, const N: usize>(
    devices: &[Placed<'_, M, N>],
    states: &mut [State<N>],
    x: &Refined,
    warm: bool,
    leakage: f64,
) -> Option<bool> {
    let mut exact = true;
    for (device, state) in devices.iter().zip(states) {
        let present = volts(x, device.nodes);
        let mut target = if warm {
            device.model.limit(present, &state.volts)
        } else {
            device.model.start()
        };
        let mut halvings = 0;
        let load = loop {
            if let Some(load) = device.model.shunted(&target, leakage) {
                break load;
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
        };
    }
    Some(exact)
}

/// Currents of the linearized devices at the present voltages, by node.
fn currents<const N: usize, M>(
    devices: &[Placed<'_, M, N>],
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

/// Row and column nodes of every slope, in the order of [`stamp`].
fn places<const N: usize, M>(devices: &[Placed<'_, M, N>], add: &mut dyn FnMut(usize, usize)) {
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
    devices: &[Placed<'_, M, N>],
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

/// Point on the way from a circuit that is easy to solve to the one in question.
#[derive(Clone, Copy)]
struct Stage {
    /// Factor on every independent source.
    sources: f64,
    /// Conductance that holds each node at its voltage before the stage, over the unit of
    /// the node.
    hold: f64,
}

impl Stage {
    const END: Self = Self {
        sources: 1.,
        hold: 0.,
    };
}

/// Why an attempt ended without a solution.
enum Stop {
    /// The iterations for the whole point are used up.
    Budget,
    /// This attempt does not converge.
    Lost(Option<MnaError>),
}

pub(super) struct Session<'c, 'm> {
    net: &'c NonlinearCircuit<'m>,
    /// Values that replace those of the circuit, with the memory to assemble them.
    pub values: Option<(Circuit, Vec<CurrentSum>)>,
    pub system: System,
    drive: Drive,
    /// Right-hand side with the sources at full value, and scaled for a stage.
    rhs: [Vec<f64>; 2],
    pub now: Iterate,
    /// The iterate before the present point.
    before: Iterate,
    /// Reusable scratch iterate for `settle` and `rise` continuation stages.
    saved: Iterate,
    /// Voltages that a stage holds the nodes at.
    held: Vec<f64>,
    matrix: Pattern,
    pub factor: Option<Replay>,
    /// Conductance that holds the nodes in the matrix of `factor`.
    factored: Option<f64>,
    /// Whether a matrix has needed another pivot order than the first one.
    pub reordered: bool,
    residual: Vec<f64>,
    step: Vec<f64>,
    balance: Vec<Balance>,
    limits: MnaOptions,
    leakage: f64,
    used: usize,
    pub point: NonlinearPoint<'c>,
}

impl<'c, 'm> Session<'c, 'm> {
    pub fn new(
        net: &'c NonlinearCircuit<'m>,
        options: NewtonOptions,
        swept: Option<usize>,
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
        let system =
            System::new(circuit, u32::MAX as usize, &net.paths()).map_err(|e| match e {
                MnaError::Floating(node) => {
                    NonlinearError::Floating(circuit.names.get(node).to_owned())
                }
                other => other.into(),
            })?;
        let order = system.dimension();
        let nodes = system.node_count();
        let mut rhs = vec![0.; order];
        let drive = system.rhs(circuit, swept, &mut rhs)?;
        let mut matrix = Pattern::new(order - 1, |mut add| {
            system.coefficients(|row, column, _| add(row - 1, column - 1));
            (0..nodes - 1).for_each(|node| add(node, node));
            places(&net.diodes, &mut add);
            places(&net.bipolars, &mut add);
            places(&net.mosfets, &mut add);
            places(&net.power_mosfets, &mut add);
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
            power_mosfets: vec![State::REST; net.power_mosfets.len()],
        };
        Ok(Self {
            net,
            values: None,
            drive,
            rhs: [rhs.clone(), rhs],
            before: rest.clone(),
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
            point: NonlinearPoint {
                linear: MnaPoint::new(circuit),
                names: &net.names,
                ends: &net.ends,
                currents: vec![ElectricCurrent::default(); terminals],
            },
            system,
        })
    }

    /// Assemble the linear parts again from `values`.
    pub fn refresh(&mut self, refresh_rhs: bool) -> Result<(), MnaError> {
        let Some((circuit, sums)) = &mut self.values else {
            return Ok(());
        };
        self.system.refresh(circuit)?;
        self.factored = None;
        let matrix = &mut self.matrix;
        matrix.clear();
        self.system.coefficients(|_, _, value| matrix.add(value));
        matrix.hold();
        if refresh_rhs {
            self.system
                .rhs_with(circuit, None, &mut self.rhs[0], sums)?;
        }
        Ok(())
    }

    pub fn run(&mut self, excitation: Excitation) -> Result<(), NonlinearError> {
        if let Some((_, value)) = excitation {
            self.drive.update(value, &mut self.rhs[0])?;
        }
        self.used = 0;
        let result = self.search(excitation);
        self.point.linear.iterations = self.used;
        result.map_err(|stop| match stop {
            Stop::Lost(Some(error)) => error.into(),
            Stop::Lost(None) | Stop::Budget => NonlinearError::Convergence {
                iterations: self.used,
            },
        })?;
        self.report();
        Ok(())
    }

    /// Newton's method from the last solution, then with nodes that move in steps, and at
    /// last with sources that rise from zero.
    fn search(&mut self, excitation: Excitation) -> Result<(), Stop> {
        self.before.clone_from(&self.now);
        let mut lost = match self.newton(Stage::END, ATTEMPT, excitation) {
            Err(Stop::Lost(error)) => error,
            other => return other,
        };
        let ways = [Self::settle, Self::rise];
        for way in ways {
            match way(self, excitation) {
                Err(Stop::Lost(error)) => lost = error.or(lost),
                other => return other,
            }
        }
        Err(Stop::Lost(lost))
    }

    /// Hold every node at its last voltage by a conductance that falls from step to step.
    ///
    /// These are the implicit steps of a circuit with a capacitor at each node. It leaves an
    /// unstable state and settles in a stable one, also where the last state has ended, as
    /// at the threshold of a trigger.
    fn settle(&mut self, excitation: Excitation) -> Result<(), Stop> {
        let [mut hold, most, least] = HOLDS;
        self.saved.clone_from(&self.before);
        self.now.clone_from(&self.saved);
        while hold > least {
            self.held.copy_from_slice(&self.saved.x.head);
            let start = self.used;
            let stage = Stage { sources: 1., hold };
            match self.newton(stage, STAGE, None) {
                Ok(()) => {
                    self.saved.clone_from(&self.now);
                    hold *= match self.used - start {
                        0..=6 => 0.1,
                        7..=12 => 0.3,
                        _ => 0.7,
                    };
                }
                Err(Stop::Lost(error)) => {
                    self.now.clone_from(&self.saved);
                    hold *= 8.;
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
        let last = stage.sources == 1. && stage.hold == 0.;
        let [full, scaled] = &mut self.rhs;
        for (to, from) in scaled.iter_mut().zip(full.iter()) {
            *to = stage.sources * from;
        }
        let mut previous = f64::INFINITY;
        let mut failed = None;
        let [part, floor] = NOISE;
        for _ in 0..attempts {
            if self.used == self.limits.max_iterations {
                return Err(Stop::Budget);
            }
            self.used += 1;
            let exact = self.linearize().ok_or(Stop::Lost(None))?;
            self.solve(stage).map_err(|e| match e {
                // Without controlled sources only a conductance beyond all others, as of an
                // ideal junction far above its forward voltage, makes the rows dependent.
                MnaError::RankDeficient if self.net.circuit.controlled.is_empty() => {
                    Stop::Lost(None)
                }
                other => Stop::Lost(Some(other)),
            })?;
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
            if !self.now.x.correct(&self.step) {
                return Err(Stop::Lost(None));
            }
        }
        Err(Stop::Lost(failed))
    }

    fn linearize(&mut self) -> Option<bool> {
        let Iterate {
            x,
            warm,
            diodes,
            bipolars,
            mosfets,
            power_mosfets,
        } = &mut self.now;
        let (net, leakage) = (self.net, self.leakage);
        let exact = linearize(&net.diodes, diodes, x, *warm, leakage)?
            & linearize(&net.bipolars, bipolars, x, *warm, leakage)?
            & linearize(&net.mosfets, mosfets, x, *warm, leakage)?
            & linearize(&net.power_mosfets, power_mosfets, x, *warm, leakage)?;
        *warm = true;
        Some(exact)
    }

    /// Solve for the step from the present unknowns to those of the linearized circuit.
    fn solve(&mut self, stage: Stage) -> Result<(), MnaError> {
        let Self {
            net, system, now, ..
        } = self;
        let (x, held) = (&now.x, &self.held);
        system.residual(x, &self.rhs[1], &mut self.residual, &mut self.step, |out| {
            let mut add = |node: usize, current: f64| {
                if node != 0 {
                    out(node, current / system.unit(node));
                }
            };
            currents(&net.diodes, &now.diodes, x, &mut add);
            currents(&net.bipolars, &now.bipolars, x, &mut add);
            currents(&net.mosfets, &now.mosfets, x, &mut add);
            currents(&net.power_mosfets, &now.power_mosfets, x, &mut add);
            if stage.hold != 0. {
                let volts = x.head[..system.node_count()].iter().zip(held);
                for (node, (v, held)) in volts.enumerate().skip(1) {
                    out(node, stage.hold * (v - held));
                }
            }
        });
        self.step[0] = 0.;
        // Without devices the matrix of the last iteration still holds.
        if net.ends.len() == 1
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
        stamp(&net.power_mosfets, &now.power_mosfets, system, matrix);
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
        let circuit = self.values.as_ref().map_or(&net.circuit, |v| &v.0);
        self.point.linear.project(
            circuit,
            &self.system,
            &x.head,
            |a, b| x.difference(a, b),
            excitation,
            self.limits,
            &mut self.balance,
            |out| {
                let mut add =
                    |node: usize, current: f64| out(node, ElectricCurrent::from_base(current));
                currents(&net.diodes, &now.diodes, x, &mut add);
                currents(&net.bipolars, &now.bipolars, x, &mut add);
                currents(&net.mosfets, &now.mosfets, x, &mut add);
                currents(&net.power_mosfets, &now.power_mosfets, x, &mut add);
            },
        )
    }

    /// Controlled sources can satisfy every equation without a unique solution.
    fn unique(&self) -> Result<(), MnaError> {
        if !self.net.circuit.controlled.is_empty() {
            rank::independent(self.matrix.rows()?).map(drop)
        } else {
            Ok(())
        }
    }

    /// Terminal currents in the order in which the terminals were given.
    fn report(&mut self) {
        let (net, now) = (self.net, &self.now);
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
        for (d, s) in net.power_mosfets.iter().zip(&now.power_mosfets) {
            set(d.at, &s.load.current);
        }
    }
}
