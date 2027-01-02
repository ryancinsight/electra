//! Periodic steady state by shooting, with the Floquet multipliers of its stability.
//!
//! The state is the charge of every capacitor and device and the flux of every inductor at
//! the start of the period. Newton's method finds the state that comes back after a period.
//! Its derivatives come from the equations of each step of the integration, so they are those
//! of the steps that were taken. The steps stay the same while Newton's method runs.
//!
//! In a circuit that forgets slowly, the errors of many periods add up. The accuracy is
//! therefore checked on the periodic state itself: every step is divided, and the waveforms are
//! extrapolated from both grids, until they no longer change by more than what the
//! [`TransientAccuracy`] allows.
use super::{
    AHEAD, Circuit, Defaults, Dimensionless, ElectricCurrent, ElectricPotential, Formula,
    InitialConditions, Integrator, Iterate, MIDDLE, MnaError, NewtonOptions, NonlinearCircuit,
    NonlinearError, RATE, ROUNDING, Rest, Seconds, Size, Slopes, Store, Time, TranSample,
    Transient, TransientAccuracy, Wave, give_currents, inductor_currents, longest, rest, store,
};
use crate::Element;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::analysis::tran::Probes;
use electra_ac::Complex64;
use std::rc::Rc;

/// Configuration for [`NonlinearCircuit::shooting_pss`].
#[derive(Clone, Copy, Debug)]
pub struct ShootingSpec {
    /// Period `T` of the state. Every source has to repeat after it.
    pub period: Time,
    /// Number of output samples per period (`>= 4`).
    pub samples_per_period: usize,
    /// Warm-up cycles executed before Newton iterations begin.
    pub pre_cycles: usize,
    /// Most steps of Newton's method on one grid of time steps.
    pub max_iterations: usize,
    /// Change of the state by Newton's method, relative to the largest voltage, current and
    /// charge, at which the state counts as periodic.
    pub tolerance: Dimensionless,
}

impl ShootingSpec {
    /// Construct a shooting specification with sensible defaults for period `T`.
    #[must_use]
    pub fn new(period: Time) -> Self {
        Self {
            period,
            samples_per_period: 64,
            pre_cycles: 1,
            max_iterations: 20,
            tolerance: Dimensionless::from_base(1e-7),
        }
    }
}

/// Periodic steady state that [`NonlinearCircuit::shooting_pss`] found.
#[derive(Debug)]
pub struct ShootingResult {
    /// Period `T`.
    pub period: Time,
    /// Number of steps of Newton's method on all grids of time steps.
    pub iterations: usize,
    /// Largest change of the voltage of a capacitor or junction over the period.
    pub periodicity_error_volts: ElectricPotential,
    /// Largest change of the current of an inductor over the period.
    pub periodicity_error_amperes: ElectricCurrent,
    /// Estimate of the largest error that the time steps leave in the node voltages.
    pub waveform_error_volts: ElectricPotential,
    /// Estimate of the largest error that the time steps leave in the branch currents.
    pub waveform_error_amperes: ElectricCurrent,
    /// Waveforms from zero to `T`, which end as they begin. Where a source jumps between two
    /// periods, both have the values just after the jump. What dies out much faster than
    /// a billionth of the distance of two samples counts as part of the jump.
    pub waveform: Transient,
    /// Factors by which disturbances of the state change over a period, the largest first.
    /// There is one for each charge and flux. It is zero for one that the others determine.
    pub floquet_multipliers: Vec<Complex64>,
    /// True if every Floquet multiplier satisfies `|μ| < 1 + 1e-6`.
    pub is_stable: bool,
}

/// Part of an integration that can be repeated for another state.
#[derive(Clone, Copy)]
pub(super) enum Act {
    /// Three Euler steps of length `h` from `t`.
    Restart { t: f64, h: f64, resolved: bool },
    /// Step of length `h` from `t`, with the sources at `end` in the end.
    Step { t: f64, h: f64, end: f64 },
    /// Output for this time, and whether a source has just jumped.
    Sample { at: f64, jump: bool },
}

/// Most acts of a period.
const LONGEST: usize = 1 << 21;
/// Most halvings of all steps at once.
const HALVINGS: f64 = 3.;

/// The same course with every step in two halves.
fn halved(acts: &[Act]) -> Vec<Act> {
    let mut finer = Vec::with_capacity(2 * acts.len());
    let mut acts = acts.iter().peekable();
    while let Some(&act) = acts.next() {
        match act {
            Act::Restart { t, h, resolved } => {
                let half = 0.5 * h;
                let t1 = half.mul_add(3., t);
                let t2 = half.mul_add(4., t);
                let t3 = half.mul_add(5., t);
                let end = h.mul_add(3., t);
                finer.push(Act::Restart {
                    t,
                    h: half,
                    resolved,
                });
                // The values after a jump come from the restart alone.
                if let Some(&&sample) = acts.peek()
                    && let Act::Sample { jump: true, .. } = sample
                {
                    finer.push(sample);
                    acts.next();
                }
                finer.push(Act::Step {
                    t: t1,
                    h: t2 - t1,
                    end: t2,
                });
                finer.push(Act::Step {
                    t: t2,
                    h: t3 - t2,
                    end: t3,
                });
                finer.push(Act::Step {
                    t: t3,
                    h: end - t3,
                    end,
                });
            }
            Act::Step { t, h, end } => {
                let middle = 0.5f64.mul_add(h, t);
                let first = Act::Step {
                    t,
                    h: 0.5 * h,
                    end: middle,
                };
                finer.push(first);
                finer.push(Act::Step {
                    t: middle,
                    h: 0.5 * h,
                    end,
                });
            }
            Act::Sample { .. } => finer.push(act),
        }
    }
    finer
}

/// Derivatives of the charges and flows at the start, the middle and the end of a step by the
/// charges at the start of the period, which are the outer index.
pub(super) struct Tangent {
    count: usize,
    charge: [Vec<f64>; 3],
    flow: [Vec<f64>; 3],
    /// Derivatives of the device charges by the node voltages.
    slopes: Slopes,
}

impl Tangent {
    fn new(count: usize) -> Self {
        let zero = || vec![0.; count * count];
        let mut own = Self {
            count,
            charge: [zero(), zero(), zero()],
            flow: [zero(), zero(), zero()],
            slopes: Slopes::default(),
        };
        own.charge[0]
            .iter_mut()
            .step_by(count + 1)
            .for_each(|d| *d = 1.);
        own
    }

    pub(super) fn accept(&mut self) {
        self.charge.swap(0, 2);
        self.flow.swap(0, 2);
    }
}

impl Integrator<'_, '_, '_> {
    /// Take the derivatives through the stage that was just solved.
    pub(super) fn derive(&mut self, formula: Formula) -> Result<(), NonlinearError> {
        let Some(tangent) = &mut self.tangent else {
            return Ok(());
        };
        let count = tangent.count;
        if count == 0 {
            return Ok(());
        }
        let session = &mut self.session;
        session.tangent()?;
        session
            .capacitances(&mut tangent.slopes)
            .ok_or(MnaError::Arithmetic)?;
        let (rate, linear) = (self.rate, self.stores.len());
        let size = |k: usize| self.stores.get(k).map(|store| store.size);
        let [first, middle, last] = &mut tangent.charge;
        let [flow, middle_flow, last_flow] = &mut tangent.flow;
        for column in 0..count {
            let own = column * count..(column + 1) * count;
            let (first, flow) = (&first[own.clone()], &flow[own.clone()]);
            let known = |k: usize, middle: &[f64]| match formula {
                Formula::Euler => 0.,
                Formula::Trapezoid => flow[k] / rate,
                Formula::Backward => AHEAD * (middle[k] - first[k]),
            };
            {
                let middle = &middle[own.clone()];
                session.respond(|leave| {
                    for (k, &[from, to]) in self.ends.iter().enumerate() {
                        let past = |k: usize| first[k] + known(k, middle);
                        let current = match self.stores.get(k) {
                            Some(store) => match store.size {
                                Size::Inductor(l) => store.through(k, l, past),
                                Size::Capacitor(_) => -rate * past(k),
                            },
                            None => -rate * past(k),
                        };
                        leave(from, current);
                        leave(to, -current);
                    }
                });
            }
            let volts = &session.step;
            for (k, first) in first.iter().enumerate() {
                let at = column * count + k;
                let known = known(k, &middle[own.clone()]);
                let across = || {
                    let [a, b] = self.ends[k];
                    volts[a] - volts[b]
                };
                let (charge, change) = match size(k) {
                    Some(Size::Inductor(_)) => {
                        let across = across();
                        (first + known + across / rate, across)
                    }
                    size => {
                        let charge = match size {
                            Some(Size::Capacitor(c)) => c.into_base() * across(),
                            _ => {
                                let slopes = tangent.slopes.of(k - linear).iter();
                                slopes.map(|(node, slope)| slope * volts[*node]).sum()
                            }
                        };
                        (charge, rate * ((charge - first) - known))
                    }
                };
                match formula {
                    Formula::Trapezoid => (middle[at], middle_flow[at]) = (charge, change),
                    _ => (last[at], last_flow[at]) = (charge, change),
                }
            }
        }
        Ok(())
    }

    /// Go back to t = 0 with other charges. `guess` is a solution that is close.
    fn begin(&mut self, charges: &[f64], guess: &Iterate) {
        self.charge[0].copy_from_slice(charges);
        self.lost.fill([0.; 3]);
        self.flow[0].fill(0.);
        self.rough = [0.; 3];
        self.grain.fill(0.);
        self.session.now.clone_from(guess);
        self.kept[0].clone_from(guess);
        self.volts[0].copy_from_slice(&guess.x.head);
        self.tail = None;
        self.size = self.longest;
        self.worst = Default::default();
        self.log = None;
        self.tangent = None;
        for peaks in &mut self.peaks {
            peaks.fill(0.);
        }
    }
}

/// One period.
struct Lap {
    /// Charges at its end.
    end: Vec<f64>,
    /// Solver iterate at the end of the period, reused as initial guess for the next lap.
    end_state: Iterate,
    /// State scales captured at the end of this lap.
    sizes: Vec<f64>,
    /// Peak node voltage and peak branch current observed during this lap.
    peak_max: [f64; 2],
    samples: Vec<TranSample>,
    /// Derivatives of the charges at the end, by the charges at the start as outer index.
    slope: Vec<f64>,
    /// Change that Newton's method would still make, over the largest sizes.
    left: f64,
}

struct Shooting<'a, 'n, 'm, 'w> {
    course: Integrator<'n, 'm, 'w>,
    circuit: &'a Circuit,
    probes: Probes,
    seconds: Seconds,
    defaults: Defaults,
    /// Whether a source jumps from the end of a period to its start.
    jump: bool,
    guess: Iterate,
    /// Loops whose flux every period keeps.
    loops: Rc<[Loop]>,
    spec: &'a ShootingSpec,
    /// Steps of Newton's method so far.
    iterations: usize,
}

impl Shooting<'_, '_, '_, '_> {
    /// Integrate over a period with steps of its own. Returns the charges at its end and the
    /// steps.
    fn free(&mut self, charges: &[f64]) -> Result<(Vec<f64>, Vec<Act>), NonlinearError> {
        let course = &mut self.course;
        course.begin(charges, &self.guess);
        course.log = Some(Vec::new());
        let mut take = |at: f64, jump: bool, course: &mut Integrator| {
            if let Some(log) = &mut course.log {
                log.push(Act::Sample { at, jump });
            }
            Ok(())
        };
        course.follow(self.circuit, self.seconds, self.defaults, &mut take)?;
        let mut acts = course.log.take().unwrap_or_default();
        let stop = self.seconds.stop;
        // A jump at the end leaves the last output open, and the first one is not there yet.
        acts.retain(|act| !matches!(act, Act::Sample { at, .. } if *at >= stop));
        if self.jump {
            acts.insert(1, Act::Sample { at: 0., jump: true });
        } else {
            acts.push(Act::Sample {
                at: stop,
                jump: false,
            });
        }
        self.guess.clone_from(&course.session.now);
        Ok((course.charge[0].clone(), acts))
    }

    /// Integrate over a period with these steps.
    fn lap(&mut self, charges: &[f64], acts: &[Act]) -> Result<Lap, NonlinearError> {
        let course = &mut self.course;
        course.begin(charges, &self.guess);
        course.tangent = Some(Tangent::new(charges.len()));
        let mut samples = Vec::with_capacity(self.spec.samples_per_period + 1);
        for &act in acts {
            match act {
                Act::Restart { t, h, resolved } => {
                    course.settle(t, h)?;
                    course.resolved = resolved;
                    course.tail = None;
                    course.record();
                }
                Act::Step { t, h, end } => {
                    course.step(t, h, end)?;
                    course.accept();
                    course.record();
                    course.tail = Some((1. - MIDDLE) * h);
                }
                Act::Sample { at, jump } => course.sample(&self.probes, at, jump, &mut samples)?,
            }
        }
        let stop = self.seconds.stop;
        if self.jump {
            samples.extend(samples.first().cloned().map(|first| TranSample {
                time: Time::from_base(stop),
                ..first
            }));
        } else if let Some(last) = samples.last().cloned() {
            let time = Time::default();
            samples.insert(0, TranSample { time, ..last });
        }
        let slope = course.tangent.take().map(|tangent| {
            let [first, ..] = tangent.charge;
            first
        });
        let end = course.charge[0].clone();
        let end_state = course.session.now.clone();
        let most = |values: &[f64]| values.iter().fold(0_f64, |most, v| most.max(*v));
        let nodes = course.session.system.node_count();
        let peak_max = [most(&course.peaks[0][..nodes]), most(&course.peaks[1])];
        let sizes = self.sizes();
        Ok(Lap {
            end,
            end_state,
            sizes,
            peak_max,
            samples,
            slope: slope.unwrap_or_default(),
            left: 0.,
        })
    }

    /// Size of each charge and flux in the last period: that of the largest voltage across its
    /// capacitance, of the largest current in its inductance, or of the largest charge of a
    /// device.
    fn sizes(&self) -> Vec<f64> {
        let course = &self.course;
        let nodes = course.session.system.node_count();
        let largest = |values: &[f64]| values.iter().fold(0_f64, |most, v| most.max(*v));
        let volts = largest(&course.peaks[0][..nodes]);
        let amperes = largest(&course.peaks[1]);
        let linear = course.stores.len();
        let device = largest(&course.grain[linear..]) / ROUNDING;
        let stores = course.stores.iter().map(|store| match store.size {
            Size::Capacitor(c) => c.into_base() * volts,
            Size::Inductor(l) if store.links.is_empty() => l.into_base() * amperes,
            Size::Inductor(_) => {
                let shares = store.links.iter().map(|link| link.henries.abs());
                shares.sum::<f64>() * amperes
            }
        });
        let devices = std::iter::repeat_n(device, course.grain.len() - linear);
        stores.chain(devices).collect()
    }

    /// Find the state that comes back after a period of these steps, from a state near it.
    /// `None` if Newton's method does not converge from there.
    fn close(
        &mut self,
        charges: &mut Vec<f64>,
        acts: &[Act],
    ) -> Result<Option<Lap>, NonlinearError> {
        let tolerance = self.spec.tolerance.into_base();
        let stall_floor = (0.05 * self.course.accuracy[0]).min(1e-4).max(tolerance);
        let Ok(mut lap) = self.lap(charges, acts) else {
            return Ok(None);
        };
        let mut last = f64::INFINITY;
        for iter in 0..self.spec.max_iterations {
            self.iterations += 1;
            let sizes = lap.sizes.clone();
            let mut solver = Closing::new(&lap.slope, &sizes, Rc::clone(&self.loops))?;
            let step = solver.step(&lap.end, charges);
            let size = largest(&step, &sizes);
            if !size.is_finite() {
                return Ok(None);
            }
            // Rounding, which a circuit that forgets slowly adds up, does not fall any more.
            let settled = size <= tolerance || (size <= stall_floor && size > 0.5 * last);
            last = size;
            if settled {
                let next: Vec<f64> = charges.iter().zip(&step).map(|(q, d)| q + d).collect();
                if let Ok(mut found) = self.lap(&next, acts) {
                    let left = largest(&solver.step(&found.end, &next), &sizes);
                    if left.is_finite() && left <= size.max(tolerance) {
                        found.left = left;
                        self.guess.clone_from(&found.end_state);
                        *charges = next;
                        return Ok(Some(found));
                    }
                }
                // Already within tolerance or at the integration noise floor; do not discard
                // the converged iterate if the final polish step fails on a stiff edge.
                lap.left = size;
                self.guess.clone_from(&lap.end_state);
                self.course.session.now.clone_from(&lap.end_state);
                return Ok(Some(lap));
            }
            let mut share = 1.;
            let mut evaluated = false;
            let mut best: Option<(Vec<f64>, Lap, f64)> = None;
            loop {
                let parts = charges.iter().zip(&step);
                let next: Vec<f64> = parts.map(|(q, d)| q + share * d).collect();
                if let Ok(found) = self.lap(&next, acts) {
                    evaluated = true;
                    // The step that would follow with the same derivatives has to be smaller.
                    let ahead = solver.step(&found.end, &next);
                    let ahead_size = largest(&ahead, &sizes);
                    if ahead_size <= (1. - 0.25 * share) * size {
                        self.guess.clone_from(&found.end_state);
                        (*charges, lap) = (next, found);
                        break;
                    }
                    if ahead_size.is_finite()
                        && best.as_ref().is_none_or(|(_, _, prev)| ahead_size < *prev)
                    {
                        best = Some((next, found, ahead_size));
                    }
                }
                share *= 0.5;
                if share < 1e-2 {
                    if let Some((best_next, best_found, best_ahead)) = best
                        && best_ahead < size
                    {
                        self.guess.clone_from(&best_found.end_state);
                        (*charges, lap) = (best_next, best_found);
                        break;
                    }
                    // Near a slow-decaying mode's integration rounding floor, a prior step
                    // can already sit within the accuracy floor without further monotone reduction.
                    if evaluated && iter > 0 && size <= stall_floor {
                        lap.left = size;
                        self.guess.clone_from(&lap.end_state);
                        self.course.session.now.clone_from(&lap.end_state);
                        return Ok(Some(lap));
                    }
                    return Ok(None);
                }
            }
        }
        Ok(None)
    }

    /// Largest difference of the voltages and currents, and of any over its allowance.
    fn change(&self, coarse: &[TranSample], fine: &[TranSample], accuracy: [f64; 3]) -> [f64; 3] {
        let [relative, volt, ampere] = accuracy;
        let mut found = [0_f64; 3];
        let columns = |samples: &[TranSample]| {
            samples
                .first()
                .map_or([0, 0], |s| [s.volts.len(), s.amperes.len()])
        };
        let [nodes, branches] = columns(fine);
        let mut meet = |kind: usize, absolute: f64, value: &dyn Fn(&TranSample) -> f64| {
            let (mut most, mut peak) = (0_f64, 0_f64);
            for (a, b) in coarse.iter().zip(fine) {
                let (a, b) = (value(a), value(b));
                most = most.max((a - b).abs());
                peak = peak.max(b.abs());
            }
            found[kind] = found[kind].max(most);
            found[2] = found[2].max(most / relative.mul_add(peak, absolute));
        };
        for node in 0..nodes {
            meet(0, volt, &|sample| sample.volts[node].into_base());
        }
        for branch in 0..branches {
            meet(1, ampere, &|sample| sample.amperes[branch].into_base());
        }
        found
    }

    /// Largest change of a voltage and of an inductor current over a period.
    fn mismatch(&mut self, charges: &[f64], end: &[f64]) -> Result<[f64; 2], NonlinearError> {
        let course = &mut self.course;
        let mut slopes = Slopes::default();
        course
            .session
            .capacitances(&mut slopes)
            .ok_or(MnaError::Arithmetic)?;
        let mut worst = [0_f64; 2];
        let changes: Vec<f64> = charges.iter().zip(end).map(|(a, b)| b - a).collect();
        for (k, change) in changes.iter().map(|change| change.abs()).enumerate() {
            if let Some(store) = course.stores.get(k)
                && !store.links.is_empty()
            {
                worst[1] = worst[1].max(store.linked(|k| changes[k]).abs());
                continue;
            }
            let (kind, unit) = match course.stores.get(k).map(|store| store.size) {
                Some(Size::Capacitor(c)) => (0, c.into_base()),
                Some(Size::Inductor(l)) => (1, l.into_base()),
                None => {
                    let slopes = slopes.of(k - course.stores.len()).iter();
                    (0, slopes.fold(0_f64, |most, (_, c)| most.max(c.abs())))
                }
            };
            if unit > 0. {
                worst[kind] = worst[kind].max(change / unit);
            }
        }
        Ok(worst)
    }
}

/// Samples without the error of second order, which is `gain` times smaller in what the
/// samples of the finer steps are away from the others.
fn extrapolated(coarse: &[TranSample], fine: &[TranSample], gain: f64) -> Vec<TranSample> {
    let beyond = |coarse: f64, fine: f64| fine + (fine - coarse) / gain;
    let sample = |(coarse, fine): (&TranSample, &TranSample)| {
        let mut sample = fine.clone();
        for (to, from) in sample
            .volts
            .values_mut()
            .iter_mut()
            .zip(coarse.volts.values())
        {
            *to = ElectricPotential::from_base(beyond(from.into_base(), to.into_base()));
        }
        for (to, from) in sample
            .amperes
            .values_mut()
            .iter_mut()
            .zip(coarse.amperes.values())
        {
            *to = ElectricCurrent::from_base(beyond(from.into_base(), to.into_base()));
        }
        sample
    };
    coarse.iter().zip(fine).map(sample).collect()
}

/// Largest of the values over its size.
fn largest(values: &[f64], sizes: &[f64]) -> f64 {
    let ratios = values.iter().zip(sizes).map(|(value, size)| {
        if *value == 0. {
            0.
        } else {
            (value / size).abs()
        }
    });
    ratios.fold(0., |most, ratio| if ratio <= most { most } else { ratio })
}

/// Units for the charges of these sizes. Any serves for a charge that stays zero.
fn units(sizes: &[f64]) -> Vec<f64> {
    let unit = |size: &f64| if *size > 0. { *size } else { 1. };
    sizes.iter().map(unit).collect()
}

/// Loop of inductors and sources. Nothing in it takes flux away, so each period keeps the flux of
/// the start, and the currents of the periodic state follow from it.
struct Loop {
    /// Inductors with their direction in the loop, by place among the stores.
    fluxes: Vec<(usize, f64)>,
    /// Sources with their direction in the loop, by place among the parts.
    sources: Vec<(usize, f64)>,
    /// The inductor that closes the loop.
    closing: usize,
    /// Flux at the start.
    given: f64,
}

impl Loop {
    fn flux(&self, charges: &[f64]) -> f64 {
        self.fluxes.iter().map(|&(k, sign)| sign * charges[k]).sum()
    }

    /// An error if the sources in the loop have a mean voltage.
    fn check(
        &self,
        circuit: &Circuit,
        part: usize,
        period: f64,
        defaults: Defaults,
    ) -> Result<(), NonlinearError> {
        let (mut mean, mut size) = (0., 0.);
        for &(at, sign) in &self.sources {
            let part = &circuit.parts[at];
            let volts = match (part.waveform, part.element) {
                (Some(slot), _) => circuit.waveforms[slot].mean(period, defaults),
                (None, Element::Voltage { volts }) => volts.into_base(),
                _ => 0.,
            };
            mean += sign * volts;
            size += match part.waveform {
                Some(slot) => circuit.waveforms[slot].largest(period, defaults),
                None => volts.abs(),
            };
        }
        if f64::abs(mean) <= 1e-9 * size {
            return Ok(());
        }
        Err(NonlinearError::Source(format!(
            "{}: the sources in a loop with this inductor have a mean voltage of {mean:e} V, so its \
             current grows with every period",
            circuit.part_names.get(part)
        )))
    }
}

/// Part on a way, and its direction there.
#[derive(Clone, Copy)]
enum Branch {
    Inductor(usize),
    Source(usize),
}

/// Way from a node to the next one, with the branch on it and its direction.
type Way = (usize, Option<(Branch, f64)>);

/// Independent loops of inductors and independent voltage sources, with their fluxes.
fn loops(circuit: &Circuit, stores: &[Store], charges: &[f64]) -> Vec<Loop> {
    // Branches without a loop, in both directions.
    let mut forest: Vec<Vec<Way>> = vec![Vec::new(); circuit.names.len()];
    let sources = circuit.parts.iter().enumerate().filter_map(|(at, part)| {
        let source = matches!(part.element, Element::Voltage { .. });
        source.then_some(([part.positive, part.negative], Branch::Source(at)))
    });
    let inductors = stores.iter().enumerate().filter_map(|(k, store)| {
        let inductor = store.is_inductor();
        inductor.then_some((store.nodes, Branch::Inductor(k)))
    });
    let mut found = Vec::new();
    for ([from, to], branch) in sources.chain(inductors) {
        // The way from each node to the end of this branch.
        let mut ways: Vec<Option<Way>> = vec![None; forest.len()];
        let mut open = vec![to];
        ways[to] = Some((to, None));
        while let Some(at) = open.pop() {
            for &(next, part) in &forest[at] {
                if ways[next].is_none() {
                    ways[next] = Some((at, part));
                    open.push(next);
                }
            }
        }
        if ways[from].is_none() {
            forest[from].push((to, Some((branch, 1.))));
            forest[to].push((from, Some((branch, -1.))));
        } else if let Branch::Inductor(closing) = branch {
            let mut around = Loop {
                fluxes: vec![(closing, 1.)],
                sources: Vec::new(),
                closing,
                given: 0.,
            };
            let mut at = from;
            while let Some((next, part)) = ways[at].filter(|_| at != to) {
                match part {
                    Some((Branch::Inductor(k), sign)) => around.fluxes.push((k, sign)),
                    Some((Branch::Source(k), sign)) => around.sources.push((k, sign)),
                    None => (),
                }
                at = next;
            }
            around.given = around.flux(charges);
            found.push(around);
        }
    }
    found
}

/// Equations of the state that comes back: one less the derivatives over a period. For each loop
/// one of them follows from the others, and the flux of the loop takes its place.
struct Closing {
    factor: Option<Replay>,
    units: Vec<f64>,
    loops: Rc<[Loop]>,
}

impl Closing {
    fn new(slope: &[f64], sizes: &[f64], loops: Rc<[Loop]>) -> Result<Self, MnaError> {
        let count = sizes.len();
        let units = units(sizes);
        if count == 0 {
            return Ok(Self {
                factor: None,
                units,
                loops,
            });
        }
        let places = || (0..count).flat_map(|row| (0..count).map(move |column| (row, column)));
        let mut matrix = Pattern::new(count, |add| {
            places().for_each(|(row, column)| add(row, column));
        })?;
        for (row, column) in places() {
            if let Some(around) = loops.iter().find(|around| around.closing == row) {
                let mut signs = around.fluxes.iter();
                let sign = signs.find_map(|(k, sign)| (*k == column).then_some(*sign));
                matrix.add(sign.unwrap_or(0.) * (units[column] / units[row]));
                continue;
            }
            let one = if row == column { 1. } else { 0. };
            let slope = slope[column * count + row] * (units[column] / units[row]);
            matrix.add(one - slope);
        }
        Ok(Self {
            factor: Some(Replay::new(&matrix)?),
            units,
            loops,
        })
    }

    /// Change of the state that Newton's method asks for.
    fn step(&mut self, end: &[f64], start: &[f64]) -> Vec<f64> {
        let parts = end.iter().zip(start).zip(&self.units);
        let mut miss: Vec<f64> = parts
            .map(|((end, start), unit)| (end - start) / unit)
            .collect();
        for around in self.loops.iter() {
            let at = around.closing;
            miss[at] = (around.given - around.flux(start)) / self.units[at];
        }
        let mut step = vec![0.; miss.len()];
        if let Some(factor) = &mut self.factor {
            factor.solve(&miss, &mut step);
        }
        for (step, unit) in step.iter_mut().zip(&self.units) {
            *step *= unit;
        }
        step
    }
}

/// The circuit with all sources in their periodic course, and whether one jumps from the end
/// of a period to its start.
fn repeating(
    circuit: &Circuit,
    period: f64,
    defaults: Defaults,
) -> Result<(Circuit, bool), NonlinearError> {
    let mut jump = false;
    let mut waveforms = Vec::with_capacity(circuit.waveforms.len());
    for (slot, waveform) in circuit.waveforms.iter().enumerate() {
        let steady = waveform.steady(period).map_err(|reason| {
            let part = circuit.parts.iter().position(|p| p.waveform == Some(slot));
            let name = part.map_or("", |part| circuit.part_names.get(part));
            NonlinearError::Source(format!("{name}: the source {reason}"))
        })?;
        let first = steady.piece(0., false, defaults);
        let last = steady.piece(period, true, defaults);
        let (from, to) = (last.at(period), first.at(0.));
        jump |= (to - from).abs() > 1e-6 * first.size().max(last.size());
        waveforms.push(steady);
    }
    Ok((circuit.with_waveforms(waveforms), jump))
}

/// Find the periodic steady state of `net`.
pub(in crate::analysis::mna::nonlinear) fn run(
    net: &NonlinearCircuit<'_>,
    spec: &ShootingSpec,
    ic: &InitialConditions,
    options: NewtonOptions,
    accuracy: TransientAccuracy,
) -> Result<ShootingResult, NonlinearError> {
    if !net.net.tlines.is_empty() {
        return Err(NonlinearError::Source(
            "shooting PSS does not yet support distributed transmission lines".into(),
        ));
    }
    if !net.net.nports.is_empty() {
        return Err(NonlinearError::Source(
            "shooting PSS does not yet support Touchstone n-port elements".into(),
        ));
    }
    let period = spec.period.into_base();
    let tolerance = spec.tolerance.into_base();
    if !(period.is_finite()
        && period > 0.
        && (4..=LONGEST).contains(&spec.samples_per_period)
        && spec.max_iterations >= 1
        && tolerance.is_finite()
        && tolerance > 0.)
    {
        return Err(MnaError::InvalidOptions.into());
    }
    let accuracy = accuracy.validate()?;
    let step = period / spec.samples_per_period as f64;
    let seconds = Seconds {
        step,
        stop: period,
        start: 0.,
        max_step: step,
    };
    let defaults = Defaults {
        edge: step,
        span: period,
    };
    let (circuit, jump) = repeating(&net.net.circuit, period, defaults)?;

    // The operating point with the sources at their first values.
    let given = inductor_currents(&circuit, ic)?;
    // The initial operating point is the transient OP: `analysis()` answers `ic`, `static`, `tran`.
    let _analysis =
        crate::semiconductor::AnalysisGuard::enter(crate::semiconductor::AnalysisKind::TranOp);
    let Rest { volts, amperes, .. } = rest(net, &circuit, &given, defaults, options)?;
    let (mut open, volts) = net.net.open(&volts).ok_or(MnaError::Arithmetic)?;
    give_currents(&mut open);
    let stores = store(&mut open.circuit, RATE / longest(seconds))?;
    let waves = Wave::of(&circuit);
    let state = [&volts[..], &amperes[..]];
    let course = Integrator::new(
        &open,
        stores,
        Vec::new(),
        Vec::new(),
        waves,
        state,
        seconds,
        options,
        accuracy,
    )?;

    let mut charges = course.charge[0].clone();
    let loops = loops(&open.circuit, &course.stores, &charges);
    for around in &loops {
        let part = course.stores[around.closing].part;
        around.check(&circuit, part, period, defaults)?;
    }
    let mut shooting = Shooting {
        guess: course.session.now.clone(),
        loops: loops.into(),
        probes: Probes::new(&circuit),
        course,
        circuit: &circuit,
        seconds,
        defaults,
        jump,
        spec,
        iterations: 0,
    };
    for _ in 0..spec.pre_cycles {
        charges = shooting.free(&charges)?.0;
    }
    // The steps for a state that is not periodic yet may not suit the one that is.
    let mut closed = 0;
    let mut rounds = 0;
    let (mut lap, mut acts) = loop {
        let (end, acts) = shooting.free(&charges)?;
        if let Some(lap) = shooting.close(&mut charges, &acts)? {
            closed += 1;
            if closed == 2 {
                break (lap, acts);
            }
        } else {
            // The circuit itself leads closer.
            closed = 0;
            charges = end;
        }
        rounds += 1;
        if rounds > spec.max_iterations {
            return Err(NonlinearError::Convergence {
                iterations: shooting.iterations,
            });
        }
    };

    // The method is of second order, so a halving takes three quarters of the error away, and
    // the difference tells the rest. What is then left falls to an eighth with each halving.
    let target_accuracy = shooting.course.accuracy;
    let mut halvings = 1;
    let mut max_step = step;
    let mut best: Option<Vec<TranSample>> = None;
    let mut best_extrapolated = false;
    let (error, mut slope) = loop {
        for _ in 0..halvings {
            if acts.len() > LONGEST / 2 || max_step * 0.5 < period / LONGEST as f64 {
                let message = "the steps of the periodic state would be too many for the accuracy. A source \
                               that jumps may need a rise time";
                return Err(NonlinearError::Source(message.into()));
            }
            acts = halved(&acts);
            max_step *= 0.5;
        }
        let saved_charges = charges.clone();
        let saved_guess = shooting.guess.clone();
        let mut finer = shooting.close(&mut charges, &acts)?;
        let mut extrapolated_grid = true;
        if finer.is_none() {
            // Try brief adaptive relaxation before retrying the halved fixed grid.
            charges.clone_from(&saved_charges);
            shooting.guess.clone_from(&saved_guess);
            for _ in 0..2 {
                charges = shooting.free(&charges)?.0;
                if let Some(found) = shooting.close(&mut charges, &acts)? {
                    finer = Some(found);
                    break;
                }
            }
        }
        if finer.is_none() {
            // Fall back to a fresh adaptive grid at the finer max_step AND tighter local
            // integration accuracy (so stiff edges where adaptive steps are already < max_step
            // are genuinely refined rather than repeating the same grid).
            charges.clone_from(&saved_charges);
            shooting.guess.clone_from(&saved_guess);
            shooting.seconds.max_step = max_step;
            shooting.course.longest = max_step;
            let tighten = 0.25_f64.powi(halvings);
            for acc in &mut shooting.course.accuracy {
                *acc = (*acc * tighten).max(1e-12);
            }
            for _ in 0..4 {
                let (end, fresh_acts) = shooting.free(&charges)?;
                if let Some(found) = shooting.close(&mut charges, &fresh_acts)? {
                    acts = fresh_acts;
                    finer = Some(found);
                    extrapolated_grid = false;
                    break;
                }
                charges = end;
            }
        }
        let finer = finer.ok_or(NonlinearError::Convergence {
            iterations: shooting.iterations,
        })?;
        let (mut error, next, slope) = if extrapolated_grid {
            let gain = 4_f64.powi(halvings) - 1.;
            let error = shooting
                .change(&lap.samples, &finer.samples, target_accuracy)
                .map(|change| change / gain);
            let next = extrapolated(&lap.samples, &finer.samples, gain);
            let both = lap.slope.iter().zip(&finer.slope);
            let slope: Vec<f64> = both
                .map(|(coarse, fine)| fine + (fine - coarse) / gain)
                .collect();
            (error, next, slope)
        } else {
            let error = shooting.change(&lap.samples, &finer.samples, target_accuracy);
            (error, finer.samples.clone(), finer.slope.clone())
        };
        if extrapolated_grid
            && best_extrapolated
            && let Some(best) = &best
        {
            let change = shooting
                .change(best, &next, target_accuracy)
                .map(|change| change / 3.);
            if change[2] < error[2] {
                error = change;
            }
        }
        lap = finer;
        best = Some(next);
        best_extrapolated = extrapolated_grid;
        if error[2] <= 1. {
            break (error, slope);
        }
        if !error[2].is_finite() {
            return Err(MnaError::Arithmetic.into());
        }
        halvings = (error[2].log2() / 3.).ceil().clamp(1., HALVINGS) as i32;
    };

    // What Newton's method left over counts too.
    let [volts_left, amperes_left] = lap.peak_max.map(|peak| lap.left * peak);
    shooting.course.session.now.clone_from(&lap.end_state);
    let [volts, amperes] = shooting.mismatch(&charges, &lap.end)?;
    let units = units(&lap.sizes);
    let count = charges.len();
    for (at, slope) in slope.iter_mut().enumerate() {
        *slope *= units[at / count] / units[at % count];
    }
    let multipliers = electra_ac::vector_fit::real_eigenvalues(count, &mut slope);
    let mut multipliers = multipliers.ok_or(MnaError::Arithmetic)?;
    multipliers.sort_by(|a, b| b.norm().total_cmp(&a.norm()));
    Ok(ShootingResult {
        period: spec.period,
        iterations: shooting.iterations,
        periodicity_error_volts: ElectricPotential::from_base(volts),
        periodicity_error_amperes: ElectricCurrent::from_base(amperes),
        waveform_error_volts: ElectricPotential::from_base(error[0] + volts_left),
        waveform_error_amperes: ElectricCurrent::from_base(error[1] + amperes_left),
        waveform: Transient {
            step: Time::from_base(step),
            samples: best.unwrap_or(lap.samples),
            residual_amperes: shooting.course.worst.0,
            residual_volts: shooting.course.worst.1,
            stats: shooting.course.stats,
        },
        is_stable: multipliers.iter().all(|mu| mu.norm() < 1. + 1e-6),
        floquet_multipliers: multipliers,
    })
}

#[cfg(test)]
mod tests {
    use super::{Act, halved};

    #[test]
    fn halved_splits_restart_into_half_steps_never_one_and_a_half() {
        let acts = vec![
            Act::Restart {
                t: 0.0,
                h: 2.0e-9,
                resolved: true,
            },
            Act::Sample {
                at: 0.0,
                jump: true,
            },
            Act::Step {
                t: 6.0e-9,
                h: 4.0e-9,
                end: 10.0e-9,
            },
        ];
        let finer = halved(&acts);
        // Restart(2ns) covers [0, 6ns]: halved becomes Restart(1ns) [0, 3ns] + Sample + 3x Step(1ns).
        assert!(matches!(
            finer[0],
            Act::Restart { t, h, resolved: true } if (t - 0.0).abs() < 1e-18 && (h - 1.0e-9).abs() < 1e-18
        ));
        assert!(matches!(finer[1], Act::Sample { jump: true, .. }));
        for act in &finer[2..] {
            if let Act::Step { h, .. } = *act {
                assert!(h <= 2.0e-9 + 1e-18, "unexpectedly large step {h:e}");
            }
        }
        // First 3 steps after Restart cover [3ns, 6ns] in 1ns increments.
        assert!(matches!(finer[2], Act::Step { h, .. } if (h - 1.0e-9).abs() < 1e-18));
        assert!(matches!(finer[3], Act::Step { h, .. } if (h - 1.0e-9).abs() < 1e-18));
        assert!(matches!(finer[4], Act::Step { h, .. } if (h - 1.0e-9).abs() < 1e-18));
    }
}
