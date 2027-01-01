//! Tolerances of the parts of a whole circuit.
use crate::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearCircuit, NonlinearError, Output, Slope,
    TransientAccuracy, Varied,
};
use crate::{
    Dimensionless, ElectricCurrent, ElectricPotential, Element, Frequency, MeasureDim,
    MeasureError, TranMeasure, TranSignal, TranSpec,
};
use aequitas::{Quantity, systems::si::dimensions};
use std::{fmt, marker::PhantomData, num::NonZero, sync::Mutex, thread};
use tyche_core::statistics::SortedSample;
use tyche_core::{
    CheckedMoments, Counter, SampleVariance, Seed, SplitMix64, StandardNormal, UserDomain,
};

const STUDY_UNIFORM_DOMAIN: u64 = u64::from_le_bytes(*b"elstudyt");
type StudyUniformStream = Counter<UserDomain<STUDY_UNIFORM_DOMAIN>, SplitMix64>;

const STUDY_NORMAL_DOMAIN: u64 = u64::from_le_bytes(*b"elstudyn");
type StudyNormalStream = Counter<UserDomain<STUDY_NORMAL_DOMAIN>, SplitMix64>;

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
    /// The samples of a trial do not fit the memory.
    TooManySamples,
    /// The circuit with nominal values has no solution.
    Nominal(NonlinearError),
    /// One sample has no solution.
    Sample(usize, NonlinearError),
    /// A registered probe does not match the requested analysis domain (DC, transient, or AC).
    IncompatibleProbe,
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
            Self::TooManySamples => write!(f, "the samples of the trial do not fit the memory"),
            Self::Nominal(e) => write!(f, "nominal circuit: {e}"),
            Self::Sample(k, e) => write!(f, "sample {k}: {e}"),
            Self::IncompatibleProbe => write!(f, "probe does not match the requested analysis"),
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

/// Registered probe kind across DC, transient, and AC tolerance analyses.
#[derive(Clone, Debug)]
enum StudyOutput {
    Dc(Output),
    Tran(TranMeasure),
    AcVoltageMag(usize),
}

/// Category of failure recorded for one tolerance sample.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SampleFailureKind {
    /// The circuit solver failed on this sample.
    Solver,
    /// A transient waveform measurement failed on this sample.
    Measure(MeasureError),
}

/// Failure recorded for a single sample without aborting the study.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleFailure {
    /// Zero-based sample index in study draw order.
    pub sample: usize,
    /// Whether the failure originated in the solver or in a measurement.
    pub kind: SampleFailureKind,
    /// Formatted error message.
    pub message: String,
}

impl fmt::Display for SampleFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "sample {}: {}", self.sample, self.message)
    }
}

/// Tolerance analysis of a circuit with linear parts, sources and devices.
///
/// Resistors, independent sources and the gains of controlled sources can vary via
/// [`Study::vary`]; reactive parts (`C`, `L`) can vary via [`Study::vary_reactive`] for
/// transient and AC studies. Every sample is checked independently using deterministic
/// counter-based draws from `tyche_core`.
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
    outputs: Vec<StudyOutput>,
    threads: Option<usize>,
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
            threads: None,
        }
    }

    /// Pin the worker thread count used by parallel runners (clamped to at least 1).
    #[must_use]
    pub fn with_threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self
    }

    fn worker_threads(&self) -> usize {
        self.threads
            .unwrap_or_else(|| thread::available_parallelism().map_or(1, NonZero::get))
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

    /// Give reactive parts (`C` or `L`) a common relative tolerance for transient or AC studies.
    pub fn vary_reactive(
        &mut self,
        parts: &[&str],
        tolerance: Dimensionless,
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        let half = [tolerance.into_base(), 0.];
        let indices: Vec<usize> = parts
            .iter()
            .map(|name| self.part(name))
            .collect::<Result<_, _>>()?;
        let names = &self.net.linear().part_names;
        for &part in &indices {
            if !matches!(
                self.net.linear().parts[part].element,
                Element::Capacitor { .. } | Element::Inductor { .. }
            ) {
                return Err(StudyError::Tolerance(names.get(part).to_owned()));
            }
        }
        self.add_checked(indices, half, spread, true)
    }

    fn add(
        &mut self,
        parts: Vec<usize>,
        half: [f64; 2],
        spread: Spread,
    ) -> Result<&mut Self, StudyError> {
        self.add_checked(parts, half, spread, false)
    }

    fn add_checked(
        &mut self,
        parts: Vec<usize>,
        half: [f64; 2],
        spread: Spread,
        allow_reactive: bool,
    ) -> Result<&mut Self, StudyError> {
        let names = &self.net.linear().part_names;
        let spread_fits = match spread {
            Spread::Uniform => true,
            Spread::Normal { deviations } => {
                deviations.into_base() >= 0.1 && deviations.into_base().is_finite()
            }
        };
        let sizes = half.iter().all(|h| h.is_finite() && *h >= 0.);
        if !(sizes && spread_fits && half[0] < 1.) {
            let label = parts
                .first()
                .map(|&p| names.get(p).to_owned())
                .unwrap_or_default();
            return Err(StudyError::Tolerance(label));
        }
        if parts.is_empty() {
            return Ok(self);
        }
        for &part in &parts {
            let is_reactive = matches!(
                self.net.linear().parts[part].element,
                Element::Capacitor { .. } | Element::Inductor { .. }
            );
            if !allow_reactive && is_reactive {
                return Err(StudyError::Tolerance(names.get(part).to_owned()));
            }
            // All tolerances of a part together must leave its value on its side of zero.
            let others = self.factors.iter().filter(|f| f.parts.contains(&part));
            let whole = others.map(|f| f.half[0]).sum::<f64>() + half[0];
            let once = parts.iter().filter(|p| **p == part).count() == 1;
            if !(once && whole < 1.) {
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

    fn probe<D>(&mut self, output: StudyOutput) -> Probe<D> {
        self.outputs.push(output);
        Probe {
            index: self.outputs.len() - 1,
            dimension: PhantomData,
        }
    }

    fn find_node(&self, node: &str) -> Result<usize, StudyError> {
        let mut names = self.net.linear().names.iter();
        names
            .position(|name| name.eq_ignore_ascii_case(node))
            .ok_or_else(|| StudyError::UnknownName(node.to_owned()))
    }

    /// Watch the DC voltage of a node.
    pub fn voltage(
        &mut self,
        node: &str,
    ) -> Result<Probe<dimensions::ElectricPotential>, StudyError> {
        let node = self.find_node(node)?;
        Ok(self.probe(StudyOutput::Dc(Output::Voltage(node))))
    }

    /// Watch the DC current of a linear part, from its first node to its second.
    pub fn current(
        &mut self,
        part: &str,
    ) -> Result<Probe<dimensions::ElectricCurrent>, StudyError> {
        let part = self.part(part)?;
        Ok(self.probe(StudyOutput::Dc(Output::Current(part))))
    }

    /// Register a time-valued transient measurement (`when`, `trig`/`targ`).
    pub fn measure_time(
        &mut self,
        measure: TranMeasure,
    ) -> Result<Probe<dimensions::Time>, StudyError> {
        if measure.output_kind() != MeasureDim::Time {
            return Err(StudyError::IncompatibleProbe);
        }
        Ok(self.probe(StudyOutput::Tran(measure)))
    }

    /// Register a voltage-valued transient measurement (`max`, `min`, `pp`, `avg`, `rms` on `V(...)`).
    pub fn measure_voltage(
        &mut self,
        measure: TranMeasure,
    ) -> Result<Probe<dimensions::ElectricPotential>, StudyError> {
        if measure.output_kind() != MeasureDim::Voltage {
            return Err(StudyError::IncompatibleProbe);
        }
        Ok(self.probe(StudyOutput::Tran(measure)))
    }

    /// Register a current-valued transient measurement (`max`, `min`, `pp`, `avg`, `rms` on `I(...)`).
    pub fn measure_current(
        &mut self,
        measure: TranMeasure,
    ) -> Result<Probe<dimensions::ElectricCurrent>, StudyError> {
        if measure.output_kind() != MeasureDim::Current {
            return Err(StudyError::IncompatibleProbe);
        }
        Ok(self.probe(StudyOutput::Tran(measure)))
    }

    /// Watch the small-signal AC voltage magnitude `|V(node)|` at the study frequency.
    pub fn ac_voltage_magnitude(
        &mut self,
        node: &str,
    ) -> Result<Probe<dimensions::ElectricPotential>, StudyError> {
        let node = self.find_node(node)?;
        Ok(self.probe(StudyOutput::AcVoltageMag(node)))
    }

    fn dc_outputs(&self) -> Result<Vec<Output>, StudyError> {
        self.outputs
            .iter()
            .map(|o| match *o {
                StudyOutput::Dc(out) => Ok(out),
                _ => Err(StudyError::IncompatibleProbe),
            })
            .collect()
    }

    fn tran_outputs(&self) -> Result<Vec<&TranMeasure>, StudyError> {
        self.outputs
            .iter()
            .map(|o| match o {
                StudyOutput::Tran(m) => Ok(m),
                _ => Err(StudyError::IncompatibleProbe),
            })
            .collect()
    }

    fn ac_outputs(&self) -> Result<Vec<usize>, StudyError> {
        self.outputs
            .iter()
            .map(|o| match *o {
                StudyOutput::AcVoltageMag(node) => Ok(node),
                _ => Err(StudyError::IncompatibleProbe),
            })
            .collect()
    }

    /// Change of the probe for a change of each part by its whole nominal value, in the order
    /// of the circuit. One solution of the transposed equations gives all of them.
    ///
    /// These are derivatives at the nominal values: a hundredth of one is the effect of one
    /// per cent. The slope of a source without a nominal value is zero.
    pub fn sensitivity<D>(&self, probe: Probe<D>) -> Result<Vec<Sensitivity<'c, D>>, StudyError> {
        let StudyOutput::Dc(output) = self.outputs[probe.index] else {
            return Err(StudyError::IncompatibleProbe);
        };
        let mut solver = Varied::new(self.net, self.options).map_err(StudyError::Nominal)?;
        let mut slopes = Vec::new();
        solver
            .slopes(output, &mut slopes)
            .map_err(|e| StudyError::Nominal(e.into()))?;
        let names = self.net.linear().part_names.iter();
        let slope = |(part, slope): (&'c str, &Slope)| Sensitivity {
            part,
            change: Quantity::from_base(slope.relative),
        };
        Ok(names.zip(&slopes).map(slope).collect())
    }

    fn corner_settings(factors_len: usize, corner: usize, settings: &mut [f64]) {
        for (k, setting) in settings.iter_mut().take(factors_len).enumerate() {
            *setting = if corner >> k & 1 == 1 { 1. } else { -1. };
        }
    }

    fn draw_settings(&self, seed: Seed, draw: usize, settings: &mut [f64]) {
        for (at, setting) in settings.iter_mut().enumerate().take(self.factors.len()) {
            *setting = self.draw_setting(seed, draw, at);
        }
    }

    /// Random setting of one tolerance.
    fn draw_setting(&self, seed: Seed, draw: usize, factor: usize) -> f64 {
        let sample = u64::try_from(draw).unwrap_or(u64::MAX);
        let key = u64::try_from(factor).unwrap_or(u64::MAX);
        match self.factors[factor].spread {
            Spread::Uniform => 2. * StudyUniformStream::unit::<f64>(seed, sample, key) - 1.,
            Spread::Normal { deviations } => normal(seed, sample, key, deviations.into_base()),
        }
    }

    /// Every combination of the ends of all tolerances. Fails on the first non-converging corner.
    pub fn corners(&self) -> Result<Samples, StudyError> {
        if self.factors.len() > MOST_CORNERS {
            return Err(StudyError::TooManyCorners(self.factors.len()));
        }
        let n = self.factors.len();
        self.run_dc(
            1 << n,
            |corner, settings| Self::corner_settings(n, corner, settings),
            false,
        )
    }

    /// Every combination of tolerance corners, recording failed corners instead of aborting.
    pub fn corners_tolerant(&self) -> Result<Samples, StudyError> {
        if self.factors.len() > MOST_CORNERS {
            return Err(StudyError::TooManyCorners(self.factors.len()));
        }
        let n = self.factors.len();
        self.run_dc(
            1 << n,
            |corner, settings| Self::corner_settings(n, corner, settings),
            true,
        )
    }

    /// Draw every tolerance at random. A seed gives the same samples on every run, for any
    /// number of processors, and more draws extend the same sequence. Fails on the first error.
    pub fn monte_carlo(&self, seed: u64, draws: usize) -> Result<Samples, StudyError> {
        let seed = Seed::new(seed);
        self.run_dc(
            draws,
            |draw, settings| self.draw_settings(seed, draw, settings),
            false,
        )
    }

    /// Draw every tolerance at random, recording per-sample failures instead of aborting.
    ///
    /// Failed rows hold `NaN`; statistical accessors (`mean`, `deviation`, `range`, `quantile`,
    /// `share`) summarize converged draws only.
    pub fn monte_carlo_tolerant(&self, seed: u64, draws: usize) -> Result<Samples, StudyError> {
        let seed = Seed::new(seed);
        self.run_dc(
            draws,
            |draw, settings| self.draw_settings(seed, draw, settings),
            true,
        )
    }

    /// Run a transient analysis at every corner, recording per-corner failures instead of aborting.
    pub fn transient_corners(
        &self,
        spec: TranSpec,
        accuracy: TransientAccuracy,
    ) -> Result<Samples, StudyError> {
        if self.factors.len() > MOST_CORNERS {
            return Err(StudyError::TooManyCorners(self.factors.len()));
        }
        let n = self.factors.len();
        self.run_transient(spec, accuracy, 1 << n, |corner, settings| {
            Self::corner_settings(n, corner, settings)
        })
    }

    /// Run a seeded transient Monte Carlo study over all registered transient probes.
    ///
    /// Draws are counter-addressed via `tyche_core` so results are bit-identical across thread
    /// counts and prefix-stable as `draws` grows. Failed samples hold `NaN` and are recorded in
    /// [`Samples::failures`] without aborting the batch.
    pub fn transient_monte_carlo(
        &self,
        spec: TranSpec,
        accuracy: TransientAccuracy,
        seed: u64,
        draws: usize,
    ) -> Result<Samples, StudyError> {
        let seed = Seed::new(seed);
        self.run_transient(spec, accuracy, draws, |draw, settings| {
            self.draw_settings(seed, draw, settings)
        })
    }

    /// Run a small-signal AC solve at every corner, recording per-corner failures instead of aborting.
    pub fn ac_corners(
        &self,
        source: &str,
        excitation: AcExcitation,
        frequency: Frequency,
    ) -> Result<Samples, StudyError> {
        if self.factors.len() > MOST_CORNERS {
            return Err(StudyError::TooManyCorners(self.factors.len()));
        }
        let n = self.factors.len();
        self.run_ac(source, excitation, frequency, 1 << n, |corner, settings| {
            Self::corner_settings(n, corner, settings)
        })
    }

    /// Run a seeded small-signal AC Monte Carlo study over registered AC voltage-magnitude probes.
    pub fn ac_monte_carlo(
        &self,
        source: &str,
        excitation: AcExcitation,
        frequency: Frequency,
        seed: u64,
        draws: usize,
    ) -> Result<Samples, StudyError> {
        let seed = Seed::new(seed);
        self.run_ac(source, excitation, frequency, draws, |draw, settings| {
            self.draw_settings(seed, draw, settings)
        })
    }

    /// Least and largest value of the probe, each with the tolerances at their upper end.
    ///
    /// The search follows the slopes from corner to corner until they all point there. That
    /// takes a few solutions for any number of tolerances. It finds the true extreme where the
    /// probe rises or falls with each part over the whole tolerance, as in a linear circuit
    /// whose slopes keep their sign; [`Study::corners`] makes sure for up to 20 tolerances.
    pub fn extremes<D>(&self, probe: Probe<D>) -> Result<[Extreme<D>; 2], StudyError> {
        let StudyOutput::Dc(output) = self.outputs[probe.index] else {
            return Err(StudyError::IncompatibleProbe);
        };
        let mut solver = Varied::new(self.net, self.options).map_err(StudyError::Nominal)?;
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

    /// Take samples that show how much each tolerance adds to the spread of the probes.
    ///
    /// Each of the `rows` takes two independent sets of random values, and for each tolerance one
    /// more that has the value of this tolerance from the second set and all others from the first.
    /// That makes `rows` times the number of tolerances plus two solutions. Use some hundred rows or
    /// more, and look at the errors of the result. A seed gives the same samples on every run.
    pub fn trial(
        &self,
        analysis: Analysis<'_>,
        seed: u64,
        rows: usize,
    ) -> Result<Trial<'c>, StudyError> {
        let seed = Seed::new(seed);
        let count = self.factors.len();
        let width = count + 2;
        // Ask for the memory first. What the run takes besides the values is less than they are.
        let room = |len: Option<usize>| -> Result<Vec<f64>, StudyError> {
            let mut values = Vec::new();
            let len = len.ok_or(StudyError::TooManySamples)?;
            let found = values.try_reserve_exact(len);
            found.map_err(|_| StudyError::TooManySamples)?;
            Ok(values)
        };
        let total = rows.checked_mul(width).ok_or(StudyError::TooManySamples)?;
        let mut steps = room(rows.checked_mul(count))?;
        drop(room(total.checked_mul(2 * self.outputs.len().max(1)))?);
        let settings = |sample: usize, settings: &mut [f64]| {
            let (row, kind) = (sample / width, sample % width);
            self.draw_settings(seed, 2 * row + usize::from(kind == 1), settings);
            if let Some(at) = kind.checked_sub(2) {
                settings[at] = self.draw_setting(seed, 2 * row + 1, at);
            }
        };
        let samples = match analysis {
            Analysis::Dc => self.run_dc(total, settings, true),
            Analysis::Transient(spec, accuracy) => {
                self.run_transient(spec, accuracy, total, settings)
            }
            Analysis::Ac(source, excitation, frequency) => {
                self.run_ac(source, excitation, frequency, total, settings)
            }
        }?;
        let names = &self.net.linear().part_names;
        steps.extend((0..rows).flat_map(|row| {
            (0..count).map(move |at| {
                self.draw_setting(seed, 2 * row + 1, at) - self.draw_setting(seed, 2 * row, at)
            })
        }));
        Ok(Trial {
            samples,
            steps,
            parts: self
                .factors
                .iter()
                .map(|f| f.parts.iter().map(|part| names.get(*part)).collect())
                .collect(),
        })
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

    fn sample_batches(
        values: &mut [f64],
        count: usize,
        width: usize,
        batch_size: usize,
    ) -> Mutex<std::vec::IntoIter<(usize, usize, &mut [f64])>> {
        let mut rest = values;
        let mut batches = Vec::with_capacity(count.div_ceil(batch_size));
        let mut start = 0;
        while start < count {
            let len = (count - start).min(batch_size);
            let (chunk, tail) = rest.split_at_mut(len * width);
            rest = tail;
            batches.push((start, len, chunk));
            start += len;
        }
        Mutex::new(batches.into_iter())
    }

    fn run_dc(
        &self,
        count: usize,
        settings: impl Fn(usize, &mut [f64]) + Sync,
        tolerant: bool,
    ) -> Result<Samples, StudyError> {
        let outputs = self.dc_outputs()?;
        let width = outputs.len();
        let mut values = vec![f64::NAN; count * width];
        let batches = Self::sample_batches(&mut values, count, width, BATCH);
        let failure: Mutex<Option<(usize, StudyError)>> = Mutex::new(None);
        let collected: Mutex<Vec<SampleFailure>> = Mutex::new(Vec::new());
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
                let Some((start, len, chunk)) = next else {
                    break;
                };
                for row in 0..len {
                    let sample = start + row;
                    let values = &mut chunk[row * width..(row + 1) * width];
                    settings(sample, &mut set);
                    self.apply(&set, &mut changes);
                    if let Err(error) = solver.solve(changes.iter().copied()) {
                        if tolerant {
                            values.fill(f64::NAN);
                            if let Ok(mut list) = collected.lock() {
                                list.push(SampleFailure {
                                    sample,
                                    kind: SampleFailureKind::Solver,
                                    message: error.to_string(),
                                });
                            }
                            continue;
                        }
                        return fail(sample, StudyError::Sample(sample, error));
                    }
                    for (value, &output) in values.iter_mut().zip(&outputs) {
                        *value = solver.read(output);
                    }
                }
            }
        };
        let threads = self.worker_threads();
        let helpers = threads.min(count.div_ceil(BATCH)).saturating_sub(1);
        thread::scope(|scope| {
            for _ in 0..helpers {
                // This thread takes what no helper takes, so a failed start is harmless.
                let _ = thread::Builder::new().spawn_scoped(scope, work);
            }
            work();
        });
        if let Ok(Some((_, error))) = failure.into_inner() {
            return Err(error);
        }
        let mut failures = collected.into_inner().unwrap_or_default();
        failures.sort_unstable_by_key(|f| f.sample);
        Ok(Samples {
            width,
            count,
            values,
            failures,
        })
    }

    fn run_transient(
        &self,
        spec: TranSpec,
        accuracy: TransientAccuracy,
        count: usize,
        settings: impl Fn(usize, &mut [f64]) + Sync,
    ) -> Result<Samples, StudyError> {
        let measures = self.tran_outputs()?;
        let signals: Vec<&TranSignal> = measures.iter().flat_map(|m| m.signals()).collect();
        let width = measures.len();
        let mut values = vec![f64::NAN; count * width];
        let batch_size = BATCH.clamp(1, 16);
        let batches = Self::sample_batches(&mut values, count, width, batch_size);
        let collected: Mutex<Vec<SampleFailure>> = Mutex::new(Vec::new());
        let work = || {
            let mut set = vec![0.; self.factors.len()];
            let mut changes = self.changes();
            loop {
                let next = batches.lock().map_or(None, |mut batches| batches.next());
                let Some((start, len, chunk)) = next else {
                    break;
                };
                for row in 0..len {
                    let sample = start + row;
                    let values = &mut chunk[row * width..(row + 1) * width];
                    settings(sample, &mut set);
                    self.apply(&set, &mut changes);
                    let varied = self.net.with_scaled_parts(&changes);
                    let tran = match varied.transient_for(spec, self.options, accuracy, &signals) {
                        Ok(t) => t,
                        Err(err) => {
                            values.fill(f64::NAN);
                            if let Ok(mut list) = collected.lock() {
                                list.push(SampleFailure {
                                    sample,
                                    kind: SampleFailureKind::Solver,
                                    message: err.to_string(),
                                });
                            }
                            continue;
                        }
                    };
                    let mut failed = None;
                    for (value, &meas) in values.iter_mut().zip(&measures) {
                        match tran.measure(meas) {
                            Ok(val) => *value = val.into_base(),
                            Err(err) => {
                                failed = Some(err);
                                break;
                            }
                        }
                    }
                    if let Some(err) = failed {
                        values.fill(f64::NAN);
                        if let Ok(mut list) = collected.lock() {
                            list.push(SampleFailure {
                                sample,
                                kind: SampleFailureKind::Measure(err.clone()),
                                message: err.to_string(),
                            });
                        }
                    }
                }
            }
        };
        let threads = self.worker_threads();
        let helpers = threads.min(count.div_ceil(batch_size)).saturating_sub(1);
        thread::scope(|scope| {
            for _ in 0..helpers {
                let _ = thread::Builder::new().spawn_scoped(scope, work);
            }
            work();
        });
        let mut failures = collected.into_inner().unwrap_or_default();
        failures.sort_unstable_by_key(|f| f.sample);
        Ok(Samples {
            width,
            count,
            values,
            failures,
        })
    }

    fn run_ac(
        &self,
        source: &str,
        excitation: AcExcitation,
        frequency: Frequency,
        count: usize,
        settings: impl Fn(usize, &mut [f64]) + Sync,
    ) -> Result<Samples, StudyError> {
        let nodes = self.ac_outputs()?;
        let width = nodes.len();
        let mut values = vec![f64::NAN; count * width];
        let batches = Self::sample_batches(&mut values, count, width, BATCH);
        let collected: Mutex<Vec<SampleFailure>> = Mutex::new(Vec::new());
        let node_names: Vec<String> = nodes
            .iter()
            .map(|&idx| self.net.linear().names.get(idx).to_owned())
            .collect();
        let work = || {
            let mut set = vec![0.; self.factors.len()];
            let mut changes = self.changes();
            loop {
                let next = batches.lock().map_or(None, |mut batches| batches.next());
                let Some((start, len, chunk)) = next else {
                    break;
                };
                for row in 0..len {
                    let sample = start + row;
                    let values = &mut chunk[row * width..(row + 1) * width];
                    settings(sample, &mut set);
                    self.apply(&set, &mut changes);
                    let varied = self.net.with_scaled_parts(&changes);
                    let mags = (|| -> Result<Vec<f64>, NonlinearError> {
                        let ac = varied
                            .small_signal(self.options)?
                            .with_source(source, excitation)?;
                        let pt = ac.solve(frequency)?;
                        Ok(node_names
                            .iter()
                            .map(|node_name| {
                                pt.voltage(node_name).map_or(0., |v| v.into_base().norm())
                            })
                            .collect())
                    })();
                    let mags = match mags {
                        Ok(m) => m,
                        Err(err) => {
                            values.fill(f64::NAN);
                            if let Ok(mut list) = collected.lock() {
                                list.push(SampleFailure {
                                    sample,
                                    kind: SampleFailureKind::Solver,
                                    message: err.to_string(),
                                });
                            }
                            continue;
                        }
                    };
                    values.copy_from_slice(&mags);
                }
            }
        };
        let threads = self.worker_threads();
        let helpers = threads.min(count.div_ceil(BATCH)).saturating_sub(1);
        thread::scope(|scope| {
            for _ in 0..helpers {
                let _ = thread::Builder::new().spawn_scoped(scope, work);
            }
            work();
        });
        let mut failures = collected.into_inner().unwrap_or_default();
        failures.sort_unstable_by_key(|f| f.sample);
        Ok(Samples {
            width,
            count,
            values,
            failures,
        })
    }
}

/// Normal value between -1 and 1, which are `deviations` standard deviations from zero.
fn normal(seed: Seed, sample: u64, factor: u64, deviations: f64) -> f64 {
    let factor_seed = Seed::new(StudyNormalStream::word(seed, sample, factor));
    let mut attempt = 0_u64;
    loop {
        let value = StandardNormal::<f64, SplitMix64>::at(factor_seed, attempt, 0);
        if value.abs() <= deviations {
            return value / deviations;
        }
        attempt = attempt.wrapping_add(1);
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

/// What a [`Study::trial`] solves for each sample.
#[derive(Clone, Copy, Debug)]
pub enum Analysis<'a> {
    /// Operating point.
    Dc,
    /// Transient run.
    Transient(TranSpec, TransientAccuracy),
    /// Small-signal solution for a source at a frequency.
    Ac(&'a str, AcExcitation, Frequency),
}

/// Samples of a [`Study::trial`].
#[derive(Clone, Debug)]
pub struct Trial<'c> {
    samples: Samples,
    /// Step of each tolerance from the first set of each row to the second one.
    steps: Vec<f64>,
    parts: Vec<Vec<&'c str>>,
}

/// How much a tolerance adds to the spread of a probe.
///
/// The shares are parts of the variance (Sobol indices), estimated from random samples. Without
/// effects that several tolerances have only together, both shares are equal and those of all
/// tolerances add up to one.
#[derive(Clone, Debug, PartialEq)]
pub struct Cause<'c, D> {
    /// The parts that the tolerance moves.
    pub parts: Vec<&'c str>,
    /// Share by which the variance falls on average if this tolerance alone is removed first. An
    /// estimate can lie a little below zero.
    pub alone: Dimensionless,
    /// Standard error of `alone`.
    pub alone_error: Dimensionless,
    /// Share that is left on average if all other tolerances are removed. It includes what this
    /// tolerance does together with others. A tolerance with a share of zero does not matter.
    pub total: Dimensionless,
    /// Standard error of `total`.
    pub total_error: Dimensionless,
    /// Change of the probe from the middle of the tolerance to its upper end, by the mean slope
    /// between samples that differ in this tolerance alone.
    pub change: Quantity<f64, D>,
    /// Standard error of `change`. It is zero if the probe follows the tolerance on a line that
    /// the others do not tilt.
    pub change_error: Quantity<f64, D>,
}

/// Mean of `top` over mean of `bottom`, with its standard error.
fn ratio(pairs: &[[f64; 2]]) -> [f64; 2] {
    let count = pairs.len() as f64;
    let mean = |k: usize| pairs.iter().map(|pair| pair[k]).sum::<f64>() / count;
    let [top, bottom] = [mean(0), mean(1)];
    if bottom == 0. {
        return [0.; 2];
    }
    let share = top / bottom;
    let square: f64 = pairs.iter().map(|[t, b]| (t - share * b).powi(2)).sum();
    [
        share,
        (square / (count * (count - 1.).max(1.))).sqrt() / bottom,
    ]
}

impl<'c> Trial<'c> {
    /// All samples, with those that failed.
    #[must_use]
    pub fn samples(&self) -> &Samples {
        &self.samples
    }

    /// The tolerances by their share of the spread of a probe, the largest total first.
    ///
    /// Rows with a sample that failed are left out. Look at [`Samples::failures`]: if many samples
    /// fail, the result holds only where the circuit works. `None` with fewer than two rows.
    #[must_use]
    pub fn causes<D>(&self, probe: Probe<D>) -> Option<Vec<Cause<'c, D>>> {
        let count = self.parts.len();
        let values: Vec<f64> = self.samples.raw(probe).collect();
        let rows: Vec<(usize, &[f64])> = values
            .chunks_exact(count + 2)
            .enumerate()
            .filter(|(_, row)| row.iter().all(|v| v.is_finite()))
            .collect();
        if rows.len() < 2 {
            return None;
        }
        // Differences from one value first, so that a large mean does not hide a small spread.
        let origin = rows[0].1[0];
        let sum: f64 = rows
            .iter()
            .map(|(_, r)| (r[0] - origin) + (r[1] - origin))
            .sum();
        let mean = sum / (2 * rows.len()) as f64;
        let off = |value: f64| (value - origin) - mean;
        let spread = |row: &[f64]| 0.5 * (off(row[0]).powi(2) + off(row[1]).powi(2));
        let mut causes: Vec<Cause<'c, D>> = (0..count)
            .map(|k| {
                let pairs = |top: &dyn Fn(&[f64]) -> f64| -> Vec<[f64; 2]> {
                    rows.iter()
                        .map(|(_, row)| [top(row), spread(row)])
                        .collect()
                };
                // Saltelli et al. (2010) for the first share and Jansen (1999) for the second.
                let alone = ratio(&pairs(&|row| off(row[1]) * (row[k + 2] - row[0])));
                let total = ratio(&pairs(&|row| 0.5 * (row[0] - row[k + 2]).powi(2)));
                let line: Vec<[f64; 2]> = rows
                    .iter()
                    .map(|(at, row)| {
                        let step = self.steps[at * count + k];
                        [(row[k + 2] - row[0]) * step, step * step]
                    })
                    .collect();
                let [change, change_error] = ratio(&line).map(Quantity::from_base);
                Cause {
                    parts: self.parts[k].clone(),
                    alone: Dimensionless::from_base(alone[0]),
                    alone_error: Dimensionless::from_base(alone[1]),
                    total: Dimensionless::from_base(total[0]),
                    total_error: Dimensionless::from_base(total[1]),
                    change,
                    change_error,
                }
            })
            .collect();
        causes.sort_by(|a, b| b.total.as_base().total_cmp(a.total.as_base()));
        Some(causes)
    }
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
    count: usize,
    values: Vec<f64>,
    failures: Vec<SampleFailure>,
}

impl Samples {
    /// Total number of draws requested (including failed samples).
    #[must_use]
    pub fn total(&self) -> usize {
        self.count
    }

    /// Number of draws that succeeded without error.
    #[must_use]
    pub fn succeeded(&self) -> usize {
        self.count.saturating_sub(self.failures.len())
    }

    /// Per-sample failures sorted by sample index (empty when all samples succeeded).
    #[must_use]
    pub fn failures(&self) -> &[SampleFailure] {
        &self.failures
    }

    fn raw<D>(&self, probe: Probe<D>) -> impl ExactSizeIterator<Item = f64> + '_ {
        assert!(
            probe.index < self.width,
            "the study got this probe after it took the samples"
        );
        let values = self.values.iter().skip(probe.index);
        values.step_by(self.width.max(1)).copied()
    }

    fn finite<D>(&self, probe: Probe<D>) -> impl Iterator<Item = f64> + '_ {
        self.raw(probe).filter(|v| v.is_finite())
    }

    /// Values of a probe in the order of the samples (`NaN` for failed samples).
    pub fn values<'a, D: 'a>(
        &'a self,
        probe: Probe<D>,
    ) -> impl ExactSizeIterator<Item = Quantity<f64, D>> + 'a {
        self.raw(probe).map(Quantity::from_base)
    }

    /// Online sample moments backed by Tyche's translation-stable accumulator over converged draws.
    fn moments<D>(&self, probe: Probe<D>) -> CheckedMoments<f64> {
        let mut moments = CheckedMoments::new();
        for value in self.finite(probe) {
            let _ = moments.update(value);
        }
        moments
    }

    /// Mean value over converged samples, zero without converged samples.
    #[must_use]
    pub fn mean<D>(&self, probe: Probe<D>) -> Quantity<f64, D> {
        Quantity::from_base(self.moments(probe).mean().unwrap_or(0.))
    }

    /// Standard deviation over converged samples, estimated with one degree of freedom less than samples.
    #[must_use]
    pub fn deviation<D>(&self, probe: Probe<D>) -> Quantity<f64, D> {
        let std_dev = self
            .moments(probe)
            .standard_deviation::<SampleVariance>()
            .unwrap_or(0.);
        Quantity::from_base(std_dev)
    }

    /// Least and largest value if every sample succeeded, and `None` otherwise. Use these as bounds,
    /// for example of a delay: a sample that failed may have been the worst one.
    #[must_use]
    pub fn bounds<D>(&self, probe: Probe<D>) -> Option<[Quantity<f64, D>; 2]> {
        let complete = self.count > 0 && self.raw(probe).all(f64::is_finite);
        complete.then(|| self.range(probe))
    }

    /// Least and largest converged value.
    #[must_use]
    pub fn range<D>(&self, probe: Probe<D>) -> [Quantity<f64, D>; 2] {
        let start = [f64::INFINITY, f64::NEG_INFINITY];
        let ends = self
            .finite(probe)
            .fold(start, |[low, high], v| [low.min(v), high.max(v)]);
        ends.map(Quantity::from_base)
    }

    /// Type-7 linearly interpolated quantile over converged samples via Tyche's [`SortedSample`].
    /// `None` without converged samples or for a part outside `0..=1`.
    pub fn quantile<D>(&self, probe: Probe<D>, part: Dimensionless) -> Option<Quantity<f64, D>> {
        let part = part.into_base();
        let mut sorted: Vec<f64> = self.finite(probe).collect();
        if sorted.is_empty() || !(0. ..=1.).contains(&part) {
            return None;
        }
        sorted.sort_unstable_by(f64::total_cmp);
        let q = SortedSample::new(&sorted)
            .ok()?
            .linear_fraction(part)
            .ok()?;
        Some(Quantity::from_base(q))
    }

    /// Fraction of converged samples from `low` to `high`, both included. This is the yield of a
    /// specification.
    #[must_use]
    pub fn share<D>(&self, probe: Probe<D>, [low, high]: [Quantity<f64, D>; 2]) -> Dimensionless {
        let mut inside = 0usize;
        let mut count = 0usize;
        for v in self.finite(probe) {
            count += 1;
            if (*low.as_base()..=*high.as_base()).contains(&v) {
                inside += 1;
            }
        }
        Dimensionless::from_base(inside as f64 / count.max(1) as f64)
    }
}
