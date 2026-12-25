//! Tolerances of the parts of a whole circuit.
use super::uniform::Uniform;
use crate::nonlinear::{NewtonOptions, NonlinearCircuit, NonlinearError, Output, Slope, Varied};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, Element};
use aequitas::{Quantity, systems::si::dimensions};
use std::{fmt, marker::PhantomData, num::NonZero, sync::Mutex, thread};

/// Most independent tolerances of a complete set of corners.
const MOST_CORNERS: usize = 20;
/// Samples that a thread takes at a time.
const BATCH: usize = 64;
/// Rounds of the search for one extreme.
const ROUNDS: usize = 10;

/// Distribution of a value between the ends of its tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Spread {
    /// Every value is as likely as any other.
    Uniform,
    /// Normal distribution around the nominal value. The ends of the tolerance are this many
    /// standard deviations away, and values beyond them are sorted out.
    Normal {
        /// At least 0.1; three is usual.
        deviations: Dimensionless,
    },
}

/// Failure to define or run a study.
#[derive(Debug)]
pub enum StudyError {
    /// The circuit has no part or node of this name.
    UnknownName(String),
    /// The tolerance is negative, not finite or so wide that a value could reach zero, or
    /// it does not fit the kind of part.
    Tolerance(String),
    /// Corners were asked for more than 20 independent tolerances.
    TooManyCorners(usize),
    /// The circuit with nominal values has no solution.
    Nominal(NonlinearError),
    /// One sample has no solution.
    Sample(usize, NonlinearError),
}

impl fmt::Display for StudyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownName(name) => write!(f, "unknown part or node {name}"),
            Self::Tolerance(name) => write!(f, "tolerance does not fit {name}"),
            Self::TooManyCorners(n) => {
                write!(
                    f,
                    "{n} tolerances have too many corners; the limit is {MOST_CORNERS}"
                )
            }
            Self::Nominal(e) => write!(f, "nominal circuit: {e}"),
            Self::Sample(k, e) => write!(f, "sample {k}: {e}"),
        }
    }
}

impl std::error::Error for StudyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Nominal(e) | Self::Sample(_, e) => Some(e),
            _ => None,
        }
    }
}

/// Independent tolerance, which can move several parts together.
struct Factor {
    parts: Vec<usize>,
    /// Half of the width: relative to the nominal value, and in SI units.
    half: [f64; 2],
    spread: Spread,
}

/// Quantity that a study watches, with the dimension `D`.
///
/// It belongs to the study that returned it and to the samples that this study takes
/// afterwards. Samples and studies panic for a probe that they do not have.
pub struct Probe<D> {
    index: usize,
    dimension: PhantomData<fn() -> D>,
}
impl<D> Clone for Probe<D> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<D> Copy for Probe<D> {}

/// Tolerance analysis of a circuit with linear parts, sources and devices.
///
/// Resistors, independent sources and the gains of controlled sources can vary. The
/// device models stay as they are. Every sample is a checked operating point.
///
/// ```
/// use electra_circuit::nonlinear::NonlinearCircuit;
/// use electra_circuit::tolerance::{Spread, Study};
/// use electra_circuit::{Dimensionless, parse};
///
/// let divider = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k")?);
/// let mut study = Study::new(&divider, Default::default());
/// let percent = |p: f64| Dimensionless::from_base(p / 100.);
/// study.vary(&["R1"], percent(5.), Spread::Uniform)?;
/// study.vary(&["R2"], percent(5.), Spread::Uniform)?;
/// let tap = study.voltage("tap")?;
///
/// // 1050 ohm over 1900 ohm, and 950 ohm over 2100 ohm.
/// let [low, high] = study.corners()?.range(tap);
/// assert!((low.into_base() - 9. * 1900. / 2950.).abs() < 1e-12);
/// assert!((high.into_base() - 9. * 2100. / 3050.).abs() < 1e-12);
///
/// let samples = study.monte_carlo(1, 1000)?;
/// assert!((samples.mean(tap).into_base() - 6.).abs() < 0.01);
/// // One per cent more of R2 gives 20 mV more.
/// let slope = study.sensitivity(tap)?[2];
/// assert!((slope.change.into_base() - 2.).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Study<'c, 'm> {
    net: &'c NonlinearCircuit<'m>,
    options: NewtonOptions,
    factors: Vec<Factor>,
    outputs: Vec<Output>,
}

impl<'c, 'm> Study<'c, 'm> {
    /// Begin a study without tolerances.
    #[must_use]
    pub fn new(net: &'c NonlinearCircuit<'m>, options: NewtonOptions) -> Self {
        Self {
            net,
            options,
            factors: Vec::new(),
            outputs: Vec::new(),
        }
    }

    fn part(&self, name: &str) -> Result<usize, StudyError> {
        let circuit = self.net.linear();
        circuit
            .source(name)
            .map_err(|_| StudyError::UnknownName(name.to_owned()))
    }

    /// Give parts a common relative tolerance. `tolerance` is half of the width, so 0.01
    /// means ±1 %.
    ///
    /// Parts of one call move together, as resistors of one array do. Tolerances of several
    /// calls on the same part are independent and add up, such as one for the lot and one
    /// for each piece.
    pub fn vary(
        &mut self,
        parts: &[&str],
        tolerance: Dimensionless,
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        let half = [tolerance.into_base(), 0.];
        let parts = parts.iter().map(|name| self.part(name));
        self.add(parts.collect::<Result<_, _>>()?, half, spread)
    }

    /// Give a voltage source an absolute tolerance, as for an offset voltage of zero.
    pub fn vary_voltage(
        &mut self,
        source: &str,
        tolerance: ElectricPotential,
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        let part = self.part(source)?;
        if !matches!(
            self.net.linear().parts[part].element,
            Element::Voltage { .. }
        ) {
            return Err(StudyError::Tolerance(source.to_owned()));
        }
        self.add(vec![part], [0., tolerance.into_base()], spread)
    }

    /// Give a current source an absolute tolerance, as for a bias current of zero.
    pub fn vary_current(
        &mut self,
        source: &str,
        tolerance: ElectricCurrent,
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        let part = self.part(source)?;
        if !matches!(
            self.net.linear().parts[part].element,
            Element::Current { .. }
        ) {
            return Err(StudyError::Tolerance(source.to_owned()));
        }
        self.add(vec![part], [0., tolerance.into_base()], spread)
    }

    fn add(
        &mut self,
        parts: Vec<usize>,
        half: [f64; 2],
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        let names = &self.net.linear().part_names;
        let spread_fits = match spread {
            Spread::Uniform => true,
            Spread::Normal { deviations } => {
                deviations.into_base() >= 0.1 && deviations.into_base().is_finite()
            }
        };
        for &part in &parts {
            if matches!(
                self.net.linear().parts[part].element,
                Element::Capacitor { .. } | Element::Inductor { .. }
            ) {
                return Err(StudyError::Tolerance(names.get(part).to_owned()));
            }
            // All tolerances of a part together must leave its value on its side of zero.
            let others = self.factors.iter().filter(|f| f.parts.contains(&part));
            let whole = others.map(|f| f.half[0]).sum::<f64>() + half[0];
            let once = parts.iter().filter(|p| **p == part).count() == 1;
            let sizes = half.iter().all(|h| h.is_finite() && *h >= 0.);
            if !(sizes && once && spread_fits && whole < 1.) {
                return Err(StudyError::Tolerance(names.get(part).to_owned()));
            }
        }
        self.factors.push(Factor {
            parts,
            half,
            spread,
        });
        Ok(self)
    }

    fn probe<D>(&mut self, output: Output) -> Probe<D> {
        self.outputs.push(output);
        Probe {
            index: self.outputs.len() - 1,
            dimension: PhantomData,
        }
    }

    /// Watch the voltage of a node.
    pub fn voltage(
        &mut self,
        node: &str,
    ) -> Result<Probe<dimensions::ElectricPotential>, StudyError> {
        let mut names = self.net.linear().names.iter();
        let node = names
            .position(|name| name.eq_ignore_ascii_case(node))
            .ok_or_else(|| StudyError::UnknownName(node.to_owned()))?;
        Ok(self.probe(Output::Voltage(node)))
    }

    /// Watch the current of a linear part, from its first node to its second.
    pub fn current(
        &mut self,
        part: &str,
    ) -> Result<Probe<dimensions::ElectricCurrent>, StudyError> {
        let part = self.part(part)?;
        Ok(self.probe(Output::Current(part)))
    }

    /// Change of the probe for a change of each part by its whole nominal value, in the order
    /// of the circuit. One solution of the transposed equations gives all of them.
    ///
    /// These are derivatives at the nominal values: a hundredth of one is the effect of one
    /// per cent. The slope of a source without a nominal value is zero.
    pub fn sensitivity<D>(&self, probe: Probe<D>) -> Result<Vec<Sensitivity<'c, D>>, StudyError> {
        let mut solver = Varied::new(self.net, self.options).map_err(StudyError::Nominal)?;
        let mut slopes = Vec::new();
        solver
            .slopes(self.outputs[probe.index], &mut slopes)
            .map_err(|e| StudyError::Nominal(e.into()))?;
        let names = self.net.linear().part_names.iter();
        let slope = |(part, slope): (&'c str, &Slope)| Sensitivity {
            part,
            change: Quantity::from_base(slope.relative),
        };
        Ok(names.zip(&slopes).map(slope).collect())
    }

    /// Every combination of the ends of all tolerances. Bit k of the number of a sample tells
    /// whether the tolerance that was added as number k is at its upper end.
    pub fn corners(&self) -> Result<Samples, StudyError> {
        if self.factors.len() > MOST_CORNERS {
            return Err(StudyError::TooManyCorners(self.factors.len()));
        }
        self.run(1 << self.factors.len(), |corner, settings| {
            for (k, setting) in settings.iter_mut().enumerate() {
                *setting = if corner >> k & 1 == 1 { 1. } else { -1. };
            }
        })
    }

    /// Draw every tolerance at random. A seed gives the same samples on every run, for any
    /// number of processors, and more draws extend the same sequence.
    pub fn monte_carlo(&self, seed: u64, draws: usize) -> Result<Samples, StudyError> {
        self.run(draws, |draw, settings| {
            let mut random = Uniform::of_draw(seed, draw);
            for (setting, factor) in settings.iter_mut().zip(&self.factors) {
                *setting = match factor.spread {
                    Spread::Uniform => 2. * random.next() - 1.,
                    Spread::Normal { deviations } => normal(&mut random, deviations.into_base()),
                };
            }
        })
    }

    /// Least and largest value of the probe, each with the tolerances at their upper end.
    ///
    /// The search follows the slopes from corner to corner until they all point there. That
    /// takes a few solutions for any number of tolerances. It finds the true extreme where the
    /// probe rises or falls with each part over the whole tolerance, as in a linear circuit
    /// whose slopes keep their sign; [`Study::corners`] makes sure for up to 20 tolerances.
    pub fn extremes<D>(&self, probe: Probe<D>) -> Result<[Extreme<D>; 2], StudyError> {
        let mut solver = Varied::new(self.net, self.options).map_err(StudyError::Nominal)?;
        let output = self.outputs[probe.index];
        let mut changes = self.changes();
        let mut slopes: Vec<Slope> = Vec::new();
        let mut search = |direction: f64| {
            let mut settings = vec![0.; self.factors.len()];
            let mut best: Option<(f64, Vec<f64>)> = None;
            for round in 0..ROUNDS {
                self.apply(&settings, &mut changes);
                solver
                    .solve(changes.iter().copied())
                    .map_err(|e| StudyError::Sample(round, e))?;
                let value = solver.read(output);
                if best.as_ref().is_none_or(|b| direction * (value - b.0) > 0.) {
                    best = Some((value, settings.clone()));
                }
                solver
                    .slopes(output, &mut slopes)
                    .map_err(|e| StudyError::Sample(round, e.into()))?;
                let mut moved = false;
                for (setting, factor) in settings.iter_mut().zip(&self.factors) {
                    let [relative, absolute] = factor.half;
                    let slope = factor.parts.iter().map(|&part| {
                        slopes[part].relative * relative + slopes[part].absolute * absolute
                    });
                    let end = if direction * slope.sum::<f64>() >= 0. {
                        1.
                    } else {
                        -1.
                    };
                    moved |= end != *setting;
                    *setting = end;
                }
                if !moved {
                    break;
                }
            }
            let (value, settings) = best.unwrap_or_default();
            // The search starts at zero and puts every tolerance at an end at once.
            let nominal = settings.iter().all(|s| *s == 0.);
            Ok(Extreme {
                value: Quantity::from_base(value),
                upper: (!nominal).then(|| settings.into_iter().map(|s| s > 0.).collect()),
            })
        };
        Ok([search(-1.)?, search(1.)?])
    }

    /// The parts that vary, once each, at their nominal values.
    fn changes(&self) -> Vec<(usize, [f64; 2])> {
        let mut parts: Vec<_> = self.factors.iter().flat_map(|f| &f.parts).collect();
        parts.sort_unstable();
        parts.dedup();
        parts.into_iter().map(|&part| (part, [1., 0.])).collect()
    }

    /// Put every tolerance at its setting between -1 and 1.
    fn apply(&self, settings: &[f64], changes: &mut [(usize, [f64; 2])]) {
        changes
            .iter_mut()
            .for_each(|(_, change)| *change = [1., 0.]);
        for (factor, setting) in self.factors.iter().zip(settings) {
            for part in &factor.parts {
                if let Ok(at) = changes.binary_search_by_key(part, |c| c.0) {
                    for (change, half) in changes[at].1.iter_mut().zip(factor.half) {
                        *change += setting * half;
                    }
                }
            }
        }
    }

    fn run(
        &self,
        count: usize,
        settings: impl Fn(usize, &mut [f64]) + Sync,
    ) -> Result<Samples, StudyError> {
        let width = self.outputs.len();
        let mut values = vec![0.; count * width];
        let batches = Mutex::new(values.chunks_mut((BATCH * width).max(1)).enumerate());
        let failure: Mutex<Option<(usize, StudyError)>> = Mutex::new(None);
        // Keep the failure of the first sample, whatever thread reports first.
        let fail = |sample: usize, error: StudyError| {
            if let Ok(mut failure) = failure.lock()
                && failure.as_ref().is_none_or(|(first, _)| sample < *first)
            {
                *failure = Some((sample, error));
            }
        };
        let work = || {
            let mut solver = match Varied::new(self.net, self.options) {
                Ok(solver) => solver,
                Err(error) => return fail(0, StudyError::Nominal(error)),
            };
            let mut set = vec![0.; self.factors.len()];
            let mut changes = self.changes();
            loop {
                // The guard is released before the work starts.
                let next = batches.lock().map_or(None, |mut batches| batches.next());
                let Some((batch, values)) = next else { break };
                for (row, values) in values.chunks_exact_mut(width).enumerate() {
                    let sample = batch * BATCH + row;
                    settings(sample, &mut set);
                    self.apply(&set, &mut changes);
                    if let Err(error) = solver.solve(changes.iter().copied()) {
                        return fail(sample, StudyError::Sample(sample, error));
                    }
                    for (value, output) in values.iter_mut().zip(&self.outputs) {
                        *value = solver.read(*output);
                    }
                }
            }
        };
        let threads = thread::available_parallelism().map_or(1, NonZero::get);
        let helpers = threads.min(count.div_ceil(BATCH)).saturating_sub(1);
        thread::scope(|scope| {
            for _ in 0..helpers {
                // This thread takes what no helper takes, so a failed start is harmless.
                let _ = thread::Builder::new().spawn_scoped(scope, work);
            }
            work();
        });
        match failure.into_inner() {
            Ok(Some((_, error))) => Err(error),
            _ => Ok(Samples { width, values }),
        }
    }
}

/// Normal value between -1 and 1, which are `deviations` standard deviations from zero.
fn normal(random: &mut Uniform, deviations: f64) -> f64 {
    loop {
        // Box and Muller. The logarithm needs a number above zero.
        let radius = (-2. * (1. - random.next()).ln()).sqrt();
        let value = radius * (std::f64::consts::TAU * random.next()).cos();
        if value.abs() <= deviations {
            return value / deviations;
        }
    }
}

/// Effect of one part on a probe.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sensitivity<'c, D> {
    /// Name of the part.
    pub part: &'c str,
    /// Change of the probe over the relative change of the part.
    pub change: Quantity<f64, D>,
}

/// One end of the range of a probe.
#[derive(Clone, Debug, PartialEq)]
pub struct Extreme<D> {
    /// Value of the probe.
    pub value: Quantity<f64, D>,
    /// Whether each tolerance is at its upper end, in the order in which they were added.
    /// `None` if no corner that the search saw goes beyond the nominal value.
    pub upper: Option<Vec<bool>>,
}

/// Values for each sample of the probes that the study had. The methods panic for a probe
/// that the study got later.
#[derive(Clone, Debug, PartialEq)]
pub struct Samples {
    width: usize,
    values: Vec<f64>,
}

impl Samples {
    fn raw<D>(&self, probe: Probe<D>) -> impl ExactSizeIterator<Item = f64> + '_ {
        assert!(
            probe.index < self.width,
            "the study got this probe after it took the samples"
        );
        let values = self.values.iter().skip(probe.index);
        values.step_by(self.width.max(1)).copied()
    }

    /// Values of a probe in the order of the samples.
    pub fn values<'a, D: 'a>(
        &'a self,
        probe: Probe<D>,
    ) -> impl ExactSizeIterator<Item = Quantity<f64, D>> + 'a {
        self.raw(probe).map(Quantity::from_base)
    }

    /// Mean and sum of the squared differences from it, by Welford's recurrence.
    fn moments<D>(&self, probe: Probe<D>) -> [f64; 3] {
        self.raw(probe)
            .fold([0.; 3], |[count, mean, squares], value| {
                let count = count + 1.;
                let before = value - mean;
                let mean = mean + before / count;
                [count, mean, squares + before * (value - mean)]
            })
    }

    /// Mean value, zero without samples.
    #[must_use]
    pub fn mean<D>(&self, probe: Probe<D>) -> Quantity<f64, D> {
        Quantity::from_base(self.moments(probe)[1])
    }

    /// Standard deviation, estimated with one degree of freedom less than samples.
    #[must_use]
    pub fn deviation<D>(&self, probe: Probe<D>) -> Quantity<f64, D> {
        let [count, _, squares] = self.moments(probe);
        Quantity::from_base((squares / (count - 1.).max(1.)).sqrt())
    }

    /// Least and largest value.
    #[must_use]
    pub fn range<D>(&self, probe: Probe<D>) -> [Quantity<f64, D>; 2] {
        let start = [f64::INFINITY, f64::NEG_INFINITY];
        let ends = self
            .raw(probe)
            .fold(start, |[low, high], v| [low.min(v), high.max(v)]);
        ends.map(Quantity::from_base)
    }

    /// Value below which a part of the samples lies, with a straight line between
    /// neighbours. `None` without samples or for a part outside 0 to 1.
    pub fn quantile<D>(&self, probe: Probe<D>, part: Dimensionless) -> Option<Quantity<f64, D>> {
        let part = part.into_base();
        let mut sorted: Vec<f64> = self.raw(probe).collect();
        if sorted.is_empty() || !(0. ..=1.).contains(&part) {
            return None;
        }
        sorted.sort_unstable_by(f64::total_cmp);
        let place = part * (sorted.len() - 1) as f64;
        let below = place as usize;
        let above = (below + 1).min(sorted.len() - 1);
        let (low, high) = (sorted[below], sorted[above]);
        Some(Quantity::from_base(
            (high - low).mul_add(place - below as f64, low),
        ))
    }

    /// Part of the samples from `low` to `high`, both included. This is the yield of a
    /// specification.
    #[must_use]
    pub fn share<D>(&self, probe: Probe<D>, [low, high]: [Quantity<f64, D>; 2]) -> Dimensionless {
        let inside = self
            .raw(probe)
            .filter(|v| (*low.as_base()..=*high.as_base()).contains(v));
        let count = self.raw(probe).len().max(1);
        Dimensionless::from_base(inside.count() as f64 / count as f64)
    }
}
