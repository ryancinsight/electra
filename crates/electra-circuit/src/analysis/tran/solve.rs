//! Time integration of a linear circuit with control of its error.
//!
//! The run goes from print step to print step and stops at every corner of a source, so
//! that each step sees smooth sources. The steps between are the interval divided by a
//! power of two. An embedded solution of lower order measures the error of each step, and
//! a step whose error exceeds the [`TransientAccuracy`] is repeated with a smaller one.
use super::{
    PackedTransient, Readings, Seconds,
    drive::{Drive, Intervals, SAME},
    packed::Record,
    scheme::{ERROR, GAMMA, NODES, STAGES, WEIGHTS},
    start,
    system::{Equations, across},
};
use crate::{
    Circuit, ElectricCurrent, ElectricPotential, Element, MnaError, MnaOptions, Time, TranSignal,
    analysis::mna::{System, nonlinear::TransientAccuracy},
    netlist::waveform::Defaults,
};
use std::{error::Error, fmt, sync::Arc};

/// One reported instant of a transient run.
#[derive(Clone, Debug)]
pub struct TranSample {
    /// The instant, measured from t = 0.
    pub time: Time,
    /// Every named node voltage, reference first.
    pub volts: Readings<ElectricPotential>,
    /// Every voltage-defined branch current (V, L, E and H parts), in
    /// deck order: the current from the part's first terminal to its
    /// second through the part.
    pub amperes: Readings<ElectricCurrent>,
}

/// Names of what a run reports, which its samples share.
pub(crate) struct Probes {
    /// Whether each node and each branch is reported, and the names of those that are.
    pub(super) nodes: (Box<[bool]>, Arc<[Arc<str>]>),
    pub(super) branches: (Box<[bool]>, Arc<[Arc<str>]>),
    /// Part of each branch.
    pub parts: Vec<usize>,
}

impl Probes {
    pub fn new(circuit: &Circuit) -> Self {
        Self::watching(circuit, None)
    }

    /// Report only what the signals need, or everything without a list of signals. Signals that
    /// the circuit does not have are left out.
    pub fn watching(circuit: &Circuit, signals: Option<&[&TranSignal]>) -> Self {
        let parts = circuit.parts.iter().enumerate();
        let parts = parts.filter(|(_, part)| circuit.voltage_output(part));
        let parts: Vec<usize> = parts.map(|(at, _)| at).collect();
        let keeps = |name: &str, current: bool| {
            let same = |other: &str| other.eq_ignore_ascii_case(name);
            let needs = |signal: &&TranSignal| match signal {
                TranSignal::Voltage(node) => !current && same(node),
                TranSignal::VoltageDiff(a, b) => !current && (same(a) || same(b)),
                TranSignal::Current(part) => current && same(part),
            };
            signals.is_none_or(|signals| signals.iter().any(needs))
        };
        let select = |names: &mut dyn ExactSizeIterator<Item = &str>, current: bool| {
            if signals.is_none() {
                let mask = vec![true; names.len()].into_boxed_slice();
                return (mask, names.map(Arc::from).collect());
            }
            let names: Vec<&str> = names.collect();
            let kept: Box<[bool]> = names.iter().map(|name| keeps(name, current)).collect();
            let chosen = names.iter().zip(&kept).filter(|(_, kept)| **kept);
            let chosen = chosen.map(|(name, _)| Arc::from(*name)).collect();
            (kept, chosen)
        };
        let mut branches = parts.iter().map(|&part| circuit.part_names.get(part));
        Self {
            nodes: select(&mut circuit.names.iter(), false),
            branches: select(&mut branches, true),
            parts,
        }
    }

    pub(super) fn selected_volts(
        &self,
        values: impl Iterator<Item = f64>,
    ) -> impl Iterator<Item = ElectricPotential> {
        self.nodes
            .0
            .iter()
            .zip(values)
            .filter_map(|(&keep, v)| keep.then_some(ElectricPotential::from_base(v)))
    }

    pub(super) fn selected_amperes(
        &self,
        values: impl Iterator<Item = f64>,
    ) -> impl Iterator<Item = ElectricCurrent> {
        self.branches
            .0
            .iter()
            .zip(values)
            .filter_map(|(&keep, i)| keep.then_some(ElectricCurrent::from_base(i)))
    }

    /// Sample of the potentials in volt, the reference first, and the currents in ampere.
    pub fn sample(
        &self,
        t: f64,
        volts: impl Iterator<Item = f64>,
        amperes: impl Iterator<Item = f64>,
    ) -> TranSample {
        fn named<Q: Copy>(names: &Arc<[Arc<str>]>, values: impl Iterator<Item = Q>) -> Readings<Q> {
            let mut list = Vec::with_capacity(names.len());
            list.extend(values);
            Readings::new(names.clone(), list.into())
        }
        TranSample {
            time: Time::from_base(t),
            volts: named(&self.nodes.1, self.selected_volts(volts)),
            amperes: named(&self.branches.1, self.selected_amperes(amperes)),
        }
    }
}

/// Potentials of the nodes and currents of the parts with a voltage at time zero, for sources that
/// have risen from zero.
pub(crate) fn steady(circuit: &Circuit, defaults: Defaults) -> Result<[Vec<f64>; 2], TranError> {
    let spec = Seconds {
        step: defaults.edge,
        stop: defaults.span,
        start: 0.,
        max_step: defaults.edge,
    };
    let run = Run::new(circuit, spec, TransientAccuracy::LINEAR)?;
    let (volts, currents) = run.x.split_at(run.equations.nodes);
    let volts = std::iter::once(&0.).chain(volts).copied();
    let units = &run.equations.units[run.equations.nodes..];
    let mut amperes = vec![0.; circuit.parts.len()];
    let parts = run.probes.parts.iter().zip(currents.iter().zip(units));
    parts.for_each(|(part, (i, unit))| amperes[*part] = i * unit);
    Ok([volts.collect(), amperes])
}

/// Step and Newton-iteration statistics from a transient run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TranStats {
    /// Accepted integration steps.
    pub accepted: usize,
    /// Steps rejected because local truncation error exceeded tolerance.
    pub rejected_lte: usize,
    /// Steps rejected because a Newton solve failed (nonlinear runs only).
    pub rejected_newton: usize,
    /// Total Newton linearizations/iterations performed (nonlinear runs only; includes
    /// the operating-point solve).
    pub newton_iterations: usize,
}

/// A completed transient with independently owned samples.
pub type Transient = TransientRun<Vec<TranSample>>;

/// A completed transient run with sample storage `S`. Use [`Transient`] for owned rows.
#[derive(Debug)]
pub struct TransientRun<S> {
    /// Distance of the instants that the solver always meets: the print step, or an equal
    /// part of it that does not exceed the largest step of the request.
    pub step: Time,
    /// Samples from the spec's start time through its stop time. The one at t = 0 is the
    /// start, before any step of a source there. One at a later step of a source shows the
    /// circuit just after it. In a circuit with devices, what dies out within about a
    /// billionth of the longest step is partly or wholly over by then.
    pub samples: S,
    /// Largest physical KCL nodal current residual across all solved instants.
    pub residual_amperes: ElectricCurrent,
    /// Largest physical branch-equation voltage residual across all solved instants.
    pub residual_volts: ElectricPotential,
    /// Step and Newton-iteration statistics for the run.
    pub stats: TranStats,
}

/// Why a transient run could not be produced.
#[derive(Debug)]
pub enum TranError {
    /// The deck carries no `.tran` directive or `tran` control command.
    MissingDirective,
    /// Neither a part with a current nor a capacitor joins this node to the reference.
    Floating(Box<str>),
    /// At t = 0 the sources charge this node, which only capacitors join to the reference,
    /// or raise the current of this inductor in a loop without resistance.
    Unsteady(Box<str>),
    /// The accuracy is finer than rounding lets a run be, or not a number.
    Accuracy,
    /// The pulses of this source follow each other so fast that instants near the print step
    /// cannot tell them apart.
    Period(Box<str>),
    /// The (initial or companion) system has no unique solution.
    Singular,
    /// The equations of the circuit could not be formed or factored.
    Equations(MnaError),
    /// A step produced a non-finite value.
    NonFinite {
        /// The failing step index, counted from t = 0.
        step: u64,
    },
    /// A step failed physical KCL or branch-voltage acceptance checks.
    Residual {
        /// The failing step index, counted from t = 0.
        step: u64,
    },
    /// No step that the numbers can resolve keeps the error within the accuracy.
    StepSize {
        /// Start of the failing step.
        time: Time,
    },
}

impl fmt::Display for TranError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDirective => {
                write!(f, "deck carries no .tran directive or tran control command")
            }
            Self::Floating(node) => write!(f, "{node}: no part joins this node to the reference"),
            Self::Unsteady(name) => write!(
                f,
                "{name}: the sources at t = 0 leave no steady state to start from"
            ),
            Self::Accuracy => {
                let finest = TransientAccuracy::FINEST;
                write!(
                    f,
                    "the accuracy of a transient has to be at least {:e} relative, {:e} V and {:e} A",
                    finest.relative.into_base(),
                    finest.voltage_absolute.as_base(),
                    finest.current_absolute.as_base()
                )
            }
            Self::Period(name) => write!(
                f,
                "{name}: the period of the pulses is too short beside the print step"
            ),
            Self::Singular => write!(f, "transient system is singular"),
            Self::Equations(error) => error.fmt(f),
            Self::NonFinite { step } => write!(f, "step {step} produced a non-finite value"),
            Self::Residual { step } => {
                write!(
                    f,
                    "step {step} failed physical KCL or branch-voltage residual check"
                )
            }
            Self::StepSize { time } => write!(
                f,
                "no step at t = {:e} s keeps the error within the accuracy",
                time.as_base()
            ),
        }
    }
}

impl Error for TranError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Equations(error) => Some(error),
            _ => None,
        }
    }
}

impl From<MnaError> for TranError {
    fn from(error: MnaError) -> Self {
        match error {
            MnaError::RankDeficient => Self::Singular,
            error => Self::Equations(error),
        }
    }
}

/// Part of the expected step that the first trial of a short step after a jump takes.
const SETTLE: f64 = 1. / 64.;
/// Largest difference over the accuracy that a jump may keep if no length gives less.
const CLOSE: f64 = 10.;
/// Parts of the last step after which the circuit follows the rate of a source, in the order
/// of trial. A longer one is for a circuit whose conductances are lost beside its storage at
/// a shorter one.
const SHORT: [f64; 3] = [1. / (1 << 20) as f64, 1. / (1 << 15) as f64, 1. / 1024.];
/// Largest growth of the step after one that had almost no error.
const GROWTH: f64 = 16.;

struct Run<'c> {
    equations: Equations,
    drive: Drive,
    intervals: Intervals<'c>,
    /// Absolute accuracy of each storing part, in the unit of its unknowns, for a step and
    /// for a jump, and its largest magnitude so far.
    limits: Vec<([f64; 2], f64)>,
    /// Relative accuracy of a step and of a jump.
    relative: [f64; 2],
    checks: MnaOptions,
    /// Distance of the instants that are always met.
    grid: f64,
    /// Every unknown at the last sample, and the state from which the next step starts.
    ///
    /// The unknowns that are not stored have no effect on the step. Their last values keep the
    /// numbers small: from zero, a small resistance would carry a current whose rounding covers
    /// that of the others.
    x: Vec<f64>,
    state: Vec<f64>,
    /// Slope of the stored unknowns at the present time, then at the stages of a step.
    slopes: [Vec<f64>; STAGES + 1],
    /// Unknowns at the end of the step, and scratch space.
    next: Vec<f64>,
    reached: Vec<f64>,
    rhs: Vec<f64>,
    change: Vec<f64>,
    residuals: [f64; 2],
    /// Last step, and the step that its error allows for the next.
    last: f64,
    wish: f64,
    taken: u64,
    stats: TranStats,
    probes: Probes,
}

impl<'c> Run<'c> {
    fn new(
        circuit: &'c Circuit,
        spec: Seconds,
        accuracy: TransientAccuracy,
    ) -> Result<Self, TranError> {
        // A jump that is not resolved can lose a whole ringing, so it takes the least accuracy
        // that is known to work.
        let [step, linear] = [accuracy, TransientAccuracy::LINEAR].map(TransientAccuracy::validate);
        let (step, linear) = (step?, linear?);
        let jump: [f64; 3] = std::array::from_fn(|k| step[k].min(linear[k]));
        let capacitors = circuit.parts.iter();
        let links: Vec<_> = capacitors
            .filter(|part| matches!(part.element, Element::Capacitor { .. }))
            .map(|part| [part.positive, part.negative])
            .collect();
        let system =
            System::new(circuit, u32::MAX as usize, &links).map_err(|error| match error {
                MnaError::Floating(node) => TranError::Floating(circuit.names.get(node).into()),
                error => error.into(),
            })?;
        let mut equations = Equations::new(circuit, &system)?;
        let drive = Drive::new(circuit, &system);
        if !(spec.step.is_finite()
            && spec.step > 0.
            && spec.stop.is_finite()
            && spec.stop > 0.
            && spec.start.is_finite()
            && (0. ..spec.stop).contains(&spec.start)
            && spec.max_step.is_finite()
            && spec.max_step > 0.)
        {
            return Err(MnaError::Backend("transient spec must be finite and positive").into());
        }
        let ratio = spec.step / spec.internal_step();
        let grid = spec.step / (ratio * (1. - SAME)).ceil().max(1.);
        if !grid.is_finite() || grid <= 0. {
            return Err(MnaError::Backend("transient step grid is not finite and positive").into());
        }
        let defaults = Defaults {
            edge: spec.step,
            span: spec.stop,
        };
        // Late instants are rounded more coarsely than the grid.
        let near = (SAME * grid).max(16. * f64::EPSILON * spec.stop);
        let intervals = Intervals::new(circuit, defaults, near)?;
        let checks = MnaOptions::default();
        let order = equations.order();
        let mut rhs = vec![0.; order];
        drive.values(&mut rhs, |slot| intervals.pieces[slot].at(0.));
        let x = start::rest(circuit, &system, &mut equations, &rhs, grid, checks)?;
        let stores = equations.stores.iter().map(|&ends| {
            let absolute = [step, jump].map(|accuracy| match equations.units.get(ends[0]) {
                Some(unit) if ends[0] >= equations.nodes => accuracy[2] / unit,
                _ => accuracy[1],
            });
            (absolute, across(ends, &x).abs())
        });
        Ok(Self {
            limits: stores.collect(),
            relative: [step[0], jump[0]],
            checks,
            grid,
            state: x.clone(),
            x,
            slopes: std::array::from_fn(|_| vec![0.; order]),
            next: vec![0.; order],
            reached: vec![0.; order],
            change: vec![0.; order],
            rhs,
            residuals: [0.; 2],
            last: grid,
            wish: grid,
            taken: 0,
            stats: TranStats::default(),
            probes: Probes::new(circuit),
            drive,
            intervals,
            equations,
        })
    }

    /// Unknowns after `step` from `t` on, in `next`, with their slope as the last one of
    /// `slopes`. Returns the error of the step over its limit.
    fn attempt(&mut self, t: f64, step: f64, lu: usize) -> f64 {
        let equations = &mut self.equations;
        let rate = (GAMMA * step).recip();
        let pieces = &self.intervals.pieces;
        for (stage, (node, weights)) in NODES.into_iter().zip(WEIGHTS).enumerate() {
            let (known, fresh) = self.slopes.split_at_mut(stage + 1);
            self.next.copy_from_slice(&self.state);
            for (slope, weight) in known.iter().zip(weights) {
                add(&mut self.next, step * weight, slope);
            }
            let time = t + node * step;
            self.drive
                .values(&mut self.rhs, |slot| pieces[slot].at(time));
            equations.conduction.subtract(&self.next, &mut self.rhs);
            equations.solve_stage(lu, &self.rhs, &mut self.change);
            add(&mut self.next, 1., &self.change);
            equations.take_stored(&mut fresh[0], rate, &self.change);
        }
        self.change.fill(0.);
        for (slope, weight) in self.slopes.iter().zip(ERROR) {
            add(&mut self.change, step * weight, slope);
        }
        self.over(0)
    }

    /// Largest error of a storing part over its accuracy: that in `change` for the end of a
    /// step (0), or that in `reached` for a jump (1).
    fn over(&self, kind: usize) -> f64 {
        let errors = [&self.change, &self.reached][kind];
        let mut worst = 0.;
        for (&ends, (absolute, peak)) in self.equations.stores.iter().zip(&self.limits) {
            let error = across(ends, errors).abs();
            let size = peak.max(across(ends, &self.next).abs());
            let limit = absolute[kind] + self.relative[kind] * size;
            if error > worst * limit {
                worst = error / limit;
            }
        }
        worst
    }

    /// Find the state and its slope right after a jump of a source at `t`, before the interval
    /// `rest`.
    ///
    /// Four short implicit steps pass the charge that flows at once. They would also pass a
    /// ringing that is faster than themselves, as if it had died out. Then the result depends
    /// on their length, so it counts only when half the length gives the same.
    fn jump(&mut self, t: f64, rest: f64) -> Result<(), TranError> {
        if self.equations.stores.is_empty() {
            return self.integrate(t, t);
        }
        let rest = rest.min(self.intervals.end - t);
        let mut length = SETTLE * self.wish.min(rest);
        let mut nearest = (f64::INFINITY, length);
        let failure = loop {
            if length <= (8. * f64::EPSILON * t).max(f64::MIN_POSITIVE) {
                break Some(TranError::StepSize {
                    time: Time::from_base(t),
                });
            }
            match self.difference(t, length) {
                Ok(error) if error <= 1. => break None,
                Ok(error) if error < nearest.0 => nearest = (error, length),
                Ok(_) => (),
                Err(error) => break Some(error),
            }
            length *= 0.125;
        };
        if let Some(error) = failure {
            // Rounding grows as the steps get shorter and can end just above the accuracy.
            if nearest.0 > CLOSE {
                return Err(error);
            }
            length = nearest.1;
            self.difference(t, length)?;
        }
        std::mem::swap(&mut self.state, &mut self.next);
        self.slopes.swap(0, STAGES);
        self.last = self.last.min(length / SETTLE);
        Ok(())
    }

    /// Settle in steps of a length and of half of it. The second result stays. Returns the
    /// difference over the accuracy of a jump.
    fn difference(&mut self, t: f64, length: f64) -> Result<f64, TranError> {
        self.settle(t, length)?;
        std::mem::swap(&mut self.next, &mut self.reached);
        self.settle(t, 0.5 * length)?;
        add(&mut self.reached, -1., &self.next);
        if !self.next.iter().all(|x| x.is_finite()) {
            return Err(TranError::NonFinite {
                step: self.taken + 1,
            });
        }
        Ok(self.over(1))
    }

    /// Set `next` to the state that four steps of a length from the present one lead back to,
    /// and the last one of `slopes` to its slope. The first step passes the charge that flows
    /// at once, and the second one what a source controlled by that current adds.
    fn settle(&mut self, t: f64, step: f64) -> Result<(), TranError> {
        let (lu, step) = self.equations.prepare(step / GAMMA)?;
        let pieces = &self.intervals.pieces;
        let [_, third, .., slope] = &mut self.slopes;
        let (next, rhs, change) = (&mut self.next, &mut self.rhs, &mut self.change);
        next.copy_from_slice(&self.state);
        for count in 1..=4 {
            self.drive.values(rhs, |slot| pieces[slot].at(t));
            self.equations.conduction.subtract(next, rhs);
            self.equations.solve_closely(lu, rhs, change);
            self.equations.add_stored(next, 1., change);
            if count == 3 {
                self.equations.take_stored(third, 1., change);
            }
        }
        // With changes on a line the four add up to six times the third less twice the
        // fourth, and the one that ends at the jump is four times the third less three times
        // the fourth.
        add(next, -6., third);
        self.equations.add_stored(next, 2., change);
        let rate = (GAMMA * step).recip();
        self.equations.take_stored(slope, -3. * rate, change);
        add(slope, 4. * rate, third);
        Ok(())
    }

    /// Take the result of the last attempt as the present state.
    fn accept(&mut self, end: f64, step: f64, lu: usize) -> Result<(), TranError> {
        self.taken += 1;
        let [.., slope] = &mut self.slopes;
        let pieces = &self.intervals.pieces;
        let mut repeated = false;
        loop {
            self.drive
                .values(&mut self.rhs, |slot| pieces[slot].at(end));
            let (next, rhs) = (&mut self.next, &mut self.rhs);
            // The solution is complete, so `change` is free for the sizes.
            let (worst, passes) =
                self.equations
                    .balance(next, Some(slope), rhs, &mut self.change, self.checks);
            if passes {
                for (most, rest) in self.residuals.iter_mut().zip(worst) {
                    *most = most.max(rest);
                }
                break;
            }
            if repeated {
                return Err(TranError::Residual { step: self.taken });
            }
            // One correction removes the rounding of the factors.
            repeated = true;
            self.equations.solve(lu, rhs, &mut self.change);
            add(next, 1., &self.change);
            self.equations
                .add_stored(slope, (GAMMA * step).recip(), &self.change);
        }
        std::mem::swap(&mut self.x, &mut self.next);
        self.slopes.swap(0, STAGES);
        self.state.copy_from_slice(&self.x);
        for (&ends, (_, peak)) in self.equations.stores.iter().zip(&mut self.limits) {
            *peak = peak.max(across(ends, &self.x).abs());
        }
        Ok(())
    }

    /// Integrate over a smooth interval.
    fn integrate(&mut self, from: f64, to: f64) -> Result<(), TranError> {
        if self.equations.stores.is_empty() {
            // The sources alone determine the circuit at every instant.
            let (lu, step) = self.equations.prepare(self.grid)?;
            let pieces = &self.intervals.pieces;
            self.drive.values(&mut self.rhs, |slot| pieces[slot].at(to));
            self.equations.solve(lu, &self.rhs, &mut self.next);
            self.accept(to, step, lu)?;
            self.stats.accepted += 1;
            return Ok(());
        }
        let whole = to - from;
        let part = |level: i32| whole * 0.5_f64.powi(level);
        // The position is in steps of the present level.
        let (mut level, mut at) = (0, 0_u64);
        while part(level) > self.wish * (1. + SAME) {
            level += 1;
        }
        loop {
            let t = from + at as f64 * part(level);
            if level >= 64 || part(level) <= 8. * f64::EPSILON * to {
                return Err(TranError::StepSize {
                    time: Time::from_base(t),
                });
            }
            let (lu, step) = self.equations.prepare(part(level))?;
            let error = self.attempt(t, step, lu);
            if !(error.is_finite() && self.next.iter().all(|x| x.is_finite())) {
                return Err(TranError::NonFinite {
                    step: self.taken + 1,
                });
            }
            // The error grows with the fourth power of the step.
            let fit = (0.9 * error.powf(-0.25)).min(GROWTH);
            if error > 1. {
                self.stats.rejected_lte += 1;
                let halvings = (-fit.log2()).ceil().clamp(1., 8.) as i32;
                level += halvings;
                at = at.checked_shl(halvings as u32).unwrap_or(u64::MAX);
                continue;
            }
            self.accept(t + step, step, lu)?;
            self.stats.accepted += 1;
            (self.last, self.wish) = (step, step * fit);
            at += 1;
            while level > 0 && at % 2 == 0 && (at == 1 << level || 2. * part(level) <= self.wish) {
                (level, at) = (level - 1, at / 2);
            }
            if level == 0 && at == 1 {
                return Ok(());
            }
        }
    }

    /// Set `next` to the unknowns with the exact rates of the sources.
    ///
    /// The rate of a capacitor in a loop of ideal sources follows from the rates of the
    /// sources, and the last stage has it to second order only. The slopes of all unknowns
    /// satisfy the differentiated equations. A short implicit step of these brings the slopes
    /// to the rates of the sources, and a second one those that follow from a second
    /// derivative. The first one leaves these far off, and a third one removes what is left
    /// of that by rounding. Then the equations themselves give the unknowns, one kind after
    /// the other: those that sources fix, the stored ones that follow from a rate, and the
    /// rest. Each takes the rounding of the one before over the step, so that step is a long
    /// one.
    fn imply(&mut self, t: f64) -> Result<(), TranError> {
        let pieces = &self.intervals.pieces;
        let (rhs, change) = (&mut self.rhs, &mut self.change);
        // The slopes of the stages are not in use between two steps.
        let [now, slope, state, ..] = &mut self.slopes;
        slope.copy_from_slice(now);
        for part in SHORT {
            let (lu, step) = match self.equations.prepare(part * self.last) {
                // The storage hides the conductances. The last stage has the slopes to
                // second order, which has to do if this is so at every length.
                Err(TranError::Singular) => continue,
                result => result?,
            };
            slope.copy_from_slice(now);
            let mut close = true;
            for ahead in [2., 1., 0.] {
                let time = t - ahead * GAMMA * step;
                self.drive.rates(rhs, |slot| pieces[slot].slope(time));
                self.equations.conduction.subtract(slope, rhs);
                close &= self.equations.solve_closely(lu, rhs, change);
                self.equations.add_stored(slope, 1., change);
            }
            if close {
                break;
            }
        }
        let (lu, _) = self.equations.prepare(self.last)?;
        state.copy_from_slice(&self.state);
        for _ in 0..3 {
            self.drive.values(rhs, |slot| pieces[slot].at(t));
            self.equations.conduction.subtract(state, rhs);
            self.equations.storage.subtract(slope, rhs);
            self.equations.solve(lu, rhs, change);
            self.next.copy_from_slice(state);
            add(&mut self.next, 1., change);
            self.equations.add_stored(state, 1., change);
        }
        Ok(())
    }

    /// Values at `t`, which the last step reached or where a source has just jumped.
    fn sample(&mut self, t: f64, jump: bool, samples: &mut impl Record) -> Result<(), TranError> {
        let mut unknowns = &self.x;
        let stores = !self.equations.stores.is_empty();
        if stores && (jump || self.equations.implied && self.taken > 0) {
            self.imply(t)?;
            unknowns = &self.next;
        }
        let (volts, currents) = unknowns.split_at(self.equations.nodes);
        let currents = currents.iter().zip(&self.equations.units[volts.len()..]);
        let volts = std::iter::once(&0.).chain(volts).copied();
        let amperes = currents.map(|(i, unit)| i * unit);
        Ok(samples.record(&self.probes, t, volts, amperes)?)
    }
}

/// Add a multiple of `terms` to `sum`.
fn add(sum: &mut [f64], factor: f64, terms: &[f64]) {
    if factor != 0. {
        for (sum, term) in sum.iter_mut().zip(terms) {
            *sum += factor * term;
        }
    }
}

impl Circuit {
    /// Run the deck's `.tran` request with the accuracy [`TransientAccuracy::LINEAR`].
    ///
    /// The circuit starts at rest with its sources at the values they have before t = 0: a
    /// `DC 5 SIN(...)` source starts at the waveform and not at 5 V. A node that only
    /// capacitors join to the rest starts without charge, and a loop of inductors without
    /// flux.
    pub fn transient(&self) -> Result<Transient, TranError> {
        self.transient_within(TransientAccuracy::LINEAR)
    }

    /// Run the deck's `.tran` request with the given accuracy of each step, for the voltages
    /// of capacitors and the currents of inductors.
    pub fn transient_within(&self, accuracy: TransientAccuracy) -> Result<Transient, TranError> {
        self.integrate_into(accuracy)
    }

    /// As [`Self::transient`], storing the reported rows in contiguous typed buffers.
    pub fn transient_packed(&self) -> Result<PackedTransient, TranError> {
        self.transient_packed_within(TransientAccuracy::LINEAR)
    }

    /// As [`Self::transient_within`], with borrowed output rows.
    pub fn transient_packed_within(
        &self,
        accuracy: TransientAccuracy,
    ) -> Result<PackedTransient, TranError> {
        self.integrate_into(accuracy)
    }

    fn integrate_into<S: Record>(
        &self,
        accuracy: TransientAccuracy,
    ) -> Result<TransientRun<S>, TranError> {
        let spec = self.tran.ok_or(TranError::MissingDirective)?.seconds();
        let mut run = Run::new(self, spec, accuracy)?;
        let grid = run.grid;
        let near = run.intervals.tolerance;
        let every_f = (spec.step / grid).round();
        if !every_f.is_finite() || every_f < 1. || every_f > u64::MAX as f64 {
            return Err(MnaError::Backend("transient output cadence is out of range").into());
        }
        let every = every_f as u64;
        if every == 0 {
            return Err(MnaError::Backend("transient output cadence is zero").into());
        }
        let count_f = (spec.stop / grid - SAME).ceil().max(1.);
        if !count_f.is_finite() || count_f > (1u64 << 52) as f64 {
            return Err(MnaError::Backend("too many transient steps").into());
        }
        let count = count_f as u64;
        let mut samples = S::prepare(&run.probes, spec)?;
        if spec.start == 0. {
            run.sample(0., false, &mut samples)?;
        }
        let goal = |k: u64| {
            if k < count {
                k as f64 * grid
            } else {
                spec.stop
            }
        };
        let mut t = 0.;
        if run.intervals.enter() {
            run.jump(t, goal(1))?;
        }
        for k in 1..=count {
            let (goal, after) = (goal(k), goal(k + 1));
            while run.intervals.end < goal - near {
                run.integrate(t, run.intervals.end)?;
                t = run.intervals.end;
                if run.intervals.enter() {
                    run.jump(t, goal - t)?;
                }
            }
            run.integrate(t, goal)?;
            t = goal;
            let jump = run.intervals.end <= goal + near && run.intervals.enter();
            if jump {
                // At the end there is no interval left, and any length does.
                run.jump(t, if after > t { after - t } else { grid })?;
            }
            if (k == count || k % every == 0) && goal >= spec.start - near {
                run.sample(goal, jump, &mut samples)?;
            }
        }
        let [amperes, volts] = run.residuals;
        Ok(TransientRun {
            step: Time::from_base(grid),
            samples,
            residual_amperes: ElectricCurrent::from_base(amperes),
            residual_volts: ElectricPotential::from_base(volts),
            stats: run.stats,
        })
    }
}
