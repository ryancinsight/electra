//! Periodic and two-tone steady states by harmonic balance.
//!
//! The unknowns are the coefficients of `1`, `cos θ` and `sin θ` of every node and branch, for
//! `θ` of each tone `k₁ω₁t + k₂ω₂t`. Devices are evaluated on a grid over one turn of each
//! fundamental phase. A nonlinearity makes tones beyond the retained ones, and a coarse grid
//! folds these back, so the grid is refined until the equations hold on one of twice the density.
use super::circuit::{Open, Placed};
use super::device::Model;
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError};
use crate::analysis::mna::System;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::{
    Dimensionless, ElectricCurrent, ElectricPotential, Element, LinearSweep, SweepRange, Time,
};
use aequitas::systems::si::quantities::Angle;
use athena_core::LinearOperator;
use electra_ac::{Complex64, Frequency};
use std::collections::HashMap;
use std::f64::consts::TAU;

/// Independent source excitation for [`HarmonicBalanceSpec`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HbExcitation {
    /// Voltage source `dc + amplitude * cos(2πft + phase)`.
    Voltage {
        /// DC offset voltage.
        dc: ElectricPotential,
        /// Peak fundamental amplitude.
        amplitude: ElectricPotential,
        /// Initial phase angle.
        phase: Angle,
    },
    /// Current source `dc + amplitude * cos(2πft + phase)`.
    Current {
        /// DC offset current.
        dc: ElectricCurrent,
        /// Peak fundamental amplitude.
        amplitude: ElectricCurrent,
        /// Initial phase angle.
        phase: Angle,
    },
}

/// Configuration for a single-tone harmonic balance solve.
#[derive(Clone, Debug)]
pub struct HarmonicBalanceSpec {
    /// Fundamental frequency `f0` (must be finite and strictly positive).
    pub fundamental: Frequency,
    /// Number of positive harmonics `H >= 1` (`N = 2H + 1` real basis terms).
    pub harmonics: usize,
    /// Name of the driven independent voltage or current source (ASCII case-insensitive).
    pub source: String,
    /// DC + single-tone fundamental excitation applied to `source`.
    pub excitation: HbExcitation,
    /// Maximum Newton iterations per continuation stage.
    pub max_iterations: usize,
    /// Change of the solution, relative to its largest unknown, at which it is accepted.
    pub tolerance: Dimensionless,
}

/// Coefficients of all nodes for tones with `D` fundamentals.
#[derive(Clone, Debug)]
struct Spectrum<const D: usize> {
    /// Multiples of the fundamentals after the constant. The first that is not zero is positive.
    tones: Vec<[i32; D]>,
    /// Position of each node by its name in lower case.
    index: HashMap<String, usize>,
    /// For each node its constant, and then the cosine and sine of each tone.
    coefficients: Vec<Vec<f64>>,
    iterations: usize,
    aliasing: f64,
}

impl<const D: usize> Spectrum<D> {
    /// Phasor `V` with `Re(V exp(jθ))` at a tone.
    fn phasor(&self, node: &str, tone: [i32; D]) -> Option<ElectricPotential<Complex64>> {
        let lead = tone.into_iter().find(|k| *k != 0).unwrap_or(0);
        let at = if lead == 0 {
            None
        } else {
            let upper = tone.map(|k| k * lead.signum());
            Some(self.tones.iter().position(|known| *known == upper)?)
        };
        let node = node.to_ascii_lowercase();
        let value = if node == "0" || node == "gnd" {
            Complex64::new(0., 0.)
        } else {
            let of = &self.coefficients[*self.index.get(&node)?];
            at.map_or(Complex64::new(of[0], 0.), |at| {
                Complex64::new(of[2 * at + 1], -f64::from(lead.signum()) * of[2 * at + 2])
            })
        };
        Some(ElectricPotential::from_base(value))
    }

    fn peak(&self, node: &str, tone: [i32; D]) -> Option<f64> {
        let value = self.phasor(node, tone)?.into_base();
        Some(value.re.hypot(value.im))
    }
}

/// Converged periodic steady-state solution from harmonic balance.
#[derive(Clone, Debug)]
pub struct HarmonicBalancePoint {
    fundamental: Frequency,
    harmonics: usize,
    spectrum: Spectrum<1>,
}

impl HarmonicBalancePoint {
    /// Fundamental frequency `f0`.
    #[must_use]
    pub fn fundamental(&self) -> Frequency {
        self.fundamental
    }

    /// Number of harmonics `H`.
    #[must_use]
    pub fn harmonics(&self) -> usize {
        self.harmonics
    }

    /// Total Newton iterations executed across continuation stages.
    #[must_use]
    pub fn iterations(&self) -> usize {
        self.spectrum.iterations
    }

    /// Change of the solution, relative to its largest unknown, that a grid of twice the density
    /// asks for: the error of harmonics that the sampling folds back. It is within the tolerance
    /// except for nonlinearities with a corner.
    #[must_use]
    pub fn aliasing(&self) -> Dimensionless {
        Dimensionless::from_base(self.spectrum.aliasing)
    }

    /// Complex phasor of node `node` at harmonic `k` (`0..=harmonics`).
    ///
    /// Convention matches `Re(V_k * exp(j k ω t)) = c_k cos(kωt) + s_k sin(kωt)`, so
    /// `V_k = c_k - j s_k` for `k >= 1` and `V_0 = dc`.
    #[must_use]
    pub fn harmonic(&self, node: &str, k: usize) -> Option<ElectricPotential<Complex64>> {
        self.spectrum.phasor(node, [i32::try_from(k).ok()?])
    }

    /// Sample one full period `0..T` at `N = 2H + 1` evenly spaced points.
    #[must_use]
    pub fn waveform(&self, node: &str) -> Option<Vec<(Time, ElectricPotential)>> {
        let phasors: Option<Vec<Complex64>> = (0..=self.harmonics)
            .map(|k| Some(self.harmonic(node, k)?.into_base()))
            .collect();
        let phasors = phasors?;
        let count = 2 * self.harmonics + 1;
        let period = self.fundamental.into_base().recip();
        let sample = |at: usize| {
            let share = at as f64 / count as f64;
            let terms = phasors.iter().enumerate().map(|(k, v)| {
                // Whole turns are left out, which keeps the digits of high harmonics.
                let (sin, cos) = (TAU * ((k * at % count) as f64 / count as f64)).sin_cos();
                v.re * cos - v.im * sin
            });
            let volts = ElectricPotential::from_base(terms.sum());
            (Time::from_base(share * period), volts)
        };
        Some((0..count).map(sample).collect())
    }

    /// Total harmonic distortion `sqrt(Σ_{k=2}^H |V_k|^2) / |V_1|` (dimensionless ratio). The
    /// constant is no harmonic.
    #[must_use]
    pub fn thd(&self, node: &str) -> Option<Dimensionless> {
        let first = self.harmonic(node, 1)?.into_base().norm();
        let others = (2..=self.harmonics).map(|k| self.harmonic(node, k));
        let others = others.map(|v| v.map_or(0., |v| v.into_base().norm()));
        let rest = others.fold(0_f64, f64::hypot);
        (first > 0.).then(|| Dimensionless::from_base(rest / first))
    }
}

/// Configuration for a two-tone intermodulation harmonic balance solve (`f1`, `f2`).
#[derive(Clone, Debug)]
pub struct TwoToneHbSpec {
    /// First tone frequency `f1 > 0`.
    pub f1: Frequency,
    /// Second tone frequency `f2 > 0`.
    pub f2: Frequency,
    /// Maximum intermodulation diamond order `|k1| + |k2| <= max_order`.
    pub max_order: usize,
    /// Name of the driven independent voltage source (ASCII case-insensitive).
    pub source: String,
    /// DC offset voltage on `source`.
    pub dc: ElectricPotential,
    /// Peak amplitude of tone `f1`.
    pub amp1: ElectricPotential,
    /// Peak amplitude of tone `f2`.
    pub amp2: ElectricPotential,
    /// Maximum Newton iterations per continuation stage.
    pub max_iterations: usize,
    /// Change of the solution, relative to its largest unknown, at which it is accepted.
    pub tolerance: Dimensionless,
}

/// Converged two-tone intermodulation harmonic balance solution.
///
/// The intercept points are estimates from the levels of this one solution. They approach those
/// for small signals as the amplitudes fall. All levels are peak values of one tone, so 0 dBV is
/// a peak of 1 V, 3.01 dB below a level relative to 1 V RMS.
#[derive(Clone, Debug)]
pub struct TwoToneHbPoint {
    /// Peaks of both tones of the source.
    amplitudes: [f64; 2],
    spectrum: Spectrum<2>,
}

impl TwoToneHbPoint {
    /// Total Newton iterations executed across continuation stages.
    #[must_use]
    pub fn iterations(&self) -> usize {
        self.spectrum.iterations
    }

    /// Change of the solution, relative to its largest unknown, that a grid of twice the density
    /// asks for. See [`HarmonicBalancePoint::aliasing`].
    #[must_use]
    pub fn aliasing(&self) -> Dimensionless {
        Dimensionless::from_base(self.spectrum.aliasing)
    }

    /// Complex phasor of `node` at intermodulation tone `(k1, k2)` (`k1*f1 + k2*f2`).
    #[must_use]
    pub fn tone(&self, node: &str, k1: i32, k2: i32) -> Option<ElectricPotential<Complex64>> {
        self.spectrum.phasor(node, [k1, k2])
    }

    /// Peaks at `f1` and at `2 f1 - f2`, both present.
    fn levels(&self, node: &str) -> Option<[f64; 2]> {
        let levels = [
            self.spectrum.peak(node, [1, 0])?,
            self.spectrum.peak(node, [2, -1])?,
        ];
        levels.iter().all(|v| *v > 0.).then_some(levels)
    }

    /// Third-order intermodulation ratio `20 log10(|V(2,-1)| / |V(1,0)|)` in dBc.
    #[must_use]
    pub fn im3_db(&self, node: &str) -> Option<f64> {
        let [first, mixed] = self.levels(node)?;
        Some(20. * (mixed / first).log10())
    }

    /// Output third-order intercept point `OIP3` in dB relative to a peak of 1 V.
    #[must_use]
    pub fn oip3_dbv(&self, node: &str) -> Option<f64> {
        let [first, _] = self.levels(node)?;
        Some(self.iip3_dbv(node)? + 20. * (first / self.amplitudes[0].abs()).log10())
    }

    /// Input third-order intercept point `IIP3` in dB relative to a peak of 1 V.
    ///
    /// The product at `2 f1 - f2` grows with `amp1² amp2`, so the intercept amplitude is
    /// `√(amp1 amp2 |V(1,0)| / |V(2,-1)|)`, also for unequal tones.
    #[must_use]
    pub fn iip3_dbv(&self, node: &str) -> Option<f64> {
        let [first, mixed] = self.levels(node)?;
        let drive = (self.amplitudes[0] * self.amplitudes[1]).abs();
        (drive > 0.).then(|| 10. * (drive * first / mixed).log10())
    }
}

/// Execute single-tone harmonic balance around the converged DC operating point.
pub(super) fn run(
    net: &NonlinearCircuit<'_>,
    spec: &HarmonicBalanceSpec,
    options: NewtonOptions,
) -> Result<HarmonicBalancePoint, NonlinearError> {
    let highest = i32::try_from(spec.harmonics).ok().filter(|h| *h > 0);
    let highest = highest
        .ok_or_else(|| NonlinearError::Source("harmonic balance requires harmonics >= 1".into()))?;
    let (kind, dc, amplitude, phase) = match spec.excitation {
        HbExcitation::Voltage {
            dc,
            amplitude,
            phase,
        } => (Kind::Voltage, dc.into_base(), amplitude.into_base(), phase),
        HbExcitation::Current {
            dc,
            amplitude,
            phase,
        } => (Kind::Current, dc.into_base(), amplitude.into_base(), phase),
    };
    let drive = Drive {
        source: &spec.source,
        kind,
        dc,
        tones: [([1], amplitude, phase.into_base())],
    };
    let spectrum = Problem {
        tones: (1..=highest).map(|k| [k]).collect(),
        fundamentals: [spec.fundamental],
        order: spec.harmonics,
        max_iterations: spec.max_iterations,
        tolerance: spec.tolerance,
    }
    .solve(net, &drive, options)?;
    Ok(HarmonicBalancePoint {
        fundamental: spec.fundamental,
        harmonics: spec.harmonics,
        spectrum,
    })
}

/// Execute two-tone diamond-grid harmonic balance around the converged DC operating point.
pub(super) fn run_two_tone(
    net: &NonlinearCircuit<'_>,
    spec: &TwoToneHbSpec,
    options: NewtonOptions,
) -> Result<TwoToneHbPoint, NonlinearError> {
    let highest = i32::try_from(spec.max_order).ok().filter(|h| *h > 0);
    let highest = highest.ok_or_else(|| {
        NonlinearError::Source("two-tone harmonic balance requires max_order >= 1".into())
    })?;
    let mut tones = Vec::new();
    for k1 in 0..=highest {
        let rest = highest - k1;
        // The other half of the plane holds the conjugates.
        let from = if k1 == 0 { 1 } else { -rest };
        tones.extend((from..=rest).map(|k2| [k1, k2]));
    }
    let amplitudes = [spec.amp1, spec.amp2].map(ElectricPotential::into_base);
    let drive = Drive {
        source: &spec.source,
        kind: Kind::Voltage,
        dc: spec.dc.into_base(),
        tones: [([1, 0], amplitudes[0], 0.), ([0, 1], amplitudes[1], 0.)],
    };
    let spectrum = Problem {
        tones,
        fundamentals: [spec.f1, spec.f2],
        order: spec.max_order,
        max_iterations: spec.max_iterations,
        tolerance: spec.tolerance,
    }
    .solve(net, &drive, options)?;
    Ok(TwoToneHbPoint {
        amplitudes,
        spectrum,
    })
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Voltage,
    Current,
}

/// Constant and tones of one source, each with its amplitude and phase.
struct Drive<'s, const D: usize, const T: usize> {
    source: &'s str,
    kind: Kind,
    dc: f64,
    tones: [([i32; D], f64, f64); T],
}

struct Problem<const D: usize> {
    tones: Vec<[i32; D]>,
    fundamentals: [Frequency; D],
    /// Largest multiple of one fundamental.
    order: usize,
    max_iterations: usize,
    tolerance: Dimensionless,
}

/// Values of the functions `1`, `cos θ` and `sin θ` of all tones on a grid of phases.
struct Grid {
    samples: usize,
    /// Values of one function after the other.
    values: Vec<f64>,
}

impl Grid {
    /// Grid of `side` points for each fundamental. With `side > (q + 1) order`, products of `q`
    /// retained tones do not fold onto these.
    fn new<const D: usize>(tones: &[[i32; D]], side: usize) -> Self {
        let samples = side.pow(D as u32);
        let turn: Vec<(f64, f64)> = (0..side)
            .map(|at| (TAU * at as f64 / side as f64).sin_cos())
            .collect();
        let mut values = vec![1.; samples];
        for tone in tones {
            let phase = |sample: usize| {
                let mut rest = sample;
                let steps = tone.iter().map(|k| {
                    let at = (rest % side) as i64;
                    rest /= side;
                    i64::from(*k) * at
                });
                turn[steps.sum::<i64>().rem_euclid(side as i64) as usize]
            };
            values.extend((0..samples).map(|sample| phase(sample).1));
            values.extend((0..samples).map(|sample| phase(sample).0));
        }
        Self { samples, values }
    }

    fn function(&self, mode: usize) -> &[f64] {
        &self.values[mode * self.samples..][..self.samples]
    }

    /// Factor from the sum over the grid to a coefficient.
    fn weight(&self, mode: usize) -> f64 {
        (if mode == 0 { 1. } else { 2. }) / self.samples as f64
    }
}

/// Entries of the linear parts, whose rows are normalized.
struct Linear {
    row: usize,
    column: usize,
    steady: f64,
    moving: f64,
}

/// What the devices do on the grid, one node or pair of nodes after the other.
struct Sampled {
    volts: Vec<f64>,
    current: Vec<f64>,
    charge: Vec<f64>,
    /// Slopes of the current and of the charge for each pair.
    slopes: [Vec<f64>; 2],
}

/// Place of a slope that belongs to the reference.
const NOWHERE: usize = usize::MAX;

/// Equations of a circuit in the coefficients of its tones.
struct Equations<'a, 'm> {
    open: &'a Open<'m>,
    leakage: f64,
    nodes: usize,
    /// Nodes and branches without the reference.
    unknowns: usize,
    units: Vec<f64>,
    linear: Vec<Linear>,
    /// Pairs of nodes that devices couple, and the pair of each slope in the order in which
    /// the devices give them.
    pairs: Vec<[usize; 2]>,
    order: Vec<usize>,
    /// Angular frequency of each tone.
    speeds: Vec<f64>,
    modes: usize,
}

/// Node pairs of the slopes of devices, in the order of [`Equations::devices`].
fn couplings<M, const N: usize>(devices: &[Placed<M, N>]) -> impl Iterator<Item = [usize; 2]> {
    devices.iter().flat_map(|device| {
        let nodes = device.nodes;
        nodes
            .into_iter()
            .flat_map(move |row| nodes.into_iter().map(move |column| [row, column]))
    })
}

/// Collects the devices of one sample.
struct Collector<'s> {
    at: usize,
    samples: usize,
    volts: &'s [f64],
    leakage: f64,
    into: &'s mut Sampled,
    order: std::slice::Iter<'s, usize>,
}

impl Collector<'_> {
    fn slope(&mut self, values: [f64; 2]) {
        let Some(&pair) = self.order.next() else {
            return;
        };
        if pair != NOWHERE {
            for (slopes, value) in self.into.slopes.iter_mut().zip(values) {
                slopes[pair * self.samples + self.at] += value;
            }
        }
    }

    fn devices<M: Model<N>, const N: usize>(&mut self, devices: &[Placed<M, N>]) -> Option<()> {
        for device in devices {
            let last = self.volts[device.nodes[N - 1]];
            let across = device.nodes.map(|node| self.volts[node] - last);
            let load = device.model.shunted(&across, self.leakage)?;
            let stored = device.model.stored(&across)?;
            for (node, current) in device.nodes.iter().zip(load.current) {
                self.into.current[node * self.samples + self.at] += current;
            }
            for (ends, charge) in M::STORES.iter().zip(stored.charge) {
                let [from, to] = ends.map(|end| device.nodes[end] * self.samples + self.at);
                self.into.charge[from] += charge;
                self.into.charge[to] -= charge;
            }
            for (conductances, capacitances) in load.slope.iter().zip(&stored.slope) {
                for (g, c) in conductances.iter().zip(capacitances) {
                    self.slope([*g, *c]);
                }
            }
        }
        Some(())
    }
}

impl Equations<'_, '_> {
    /// Evaluate all devices on the grid. `None` where a model has no value.
    fn sample(&self, grid: &Grid, x: &[f64], into: &mut Sampled) -> Option<()> {
        let n = grid.samples;
        for values in [&mut into.volts, &mut into.current, &mut into.charge] {
            values.clear();
            values.resize(self.nodes * n, 0.);
        }
        for slopes in &mut into.slopes {
            slopes.clear();
            slopes.resize(self.pairs.len() * n, 0.);
        }
        for node in 1..self.nodes {
            let volts = &mut into.volts[node * n..][..n];
            for (mode, factor) in x[(node - 1) * self.modes..][..self.modes]
                .iter()
                .enumerate()
            {
                for (volts, value) in volts.iter_mut().zip(grid.function(mode)) {
                    *volts += factor * value;
                }
            }
        }
        let mut volts = vec![0.; self.nodes];
        for at in 0..n {
            for (node, volts) in volts.iter_mut().enumerate() {
                *volts = into.volts[node * n + at];
            }
            let mut collector = Collector {
                at,
                samples: n,
                volts: &volts,
                leakage: self.leakage,
                into,
                order: self.order.iter(),
            };
            collector.devices(&self.open.diodes)?;
            collector.devices(&self.open.bipolars)?;
            collector.devices(&self.open.mosfets)?;
            collector.devices(&self.open.power_mosfets)?;
            for source in &self.open.behaviorals {
                let controls: Vec<f64> = source.controls.iter().map(|node| volts[*node]).collect();
                let (current, gradient) = source.expr.eval_with_grad(&controls)?;
                for (node, sign) in [(source.plus, 1.), (source.minus, -1.)] {
                    collector.into.current[node * n + at] += sign * current;
                    for slope in &gradient {
                        collector.slope([sign * slope, 0.]);
                    }
                }
            }
        }
        Some(())
    }

    /// Unbalance of the equations with the devices of `sampled`.
    fn residual(&self, grid: &Grid, x: &[f64], rhs: &[f64], sampled: &Sampled) -> Vec<f64> {
        let modes = self.modes;
        let mut out: Vec<f64> = rhs.iter().map(|value| -value).collect();
        // The derivative of `C cos + S sin` is `ω S cos - ω C sin`.
        let moved = |out: &mut [f64], of: &[f64], factor: f64| {
            for (tone, speed) in self.speeds.iter().enumerate() {
                out[2 * tone + 1] += factor * speed * of[2 * tone + 2];
                out[2 * tone + 2] -= factor * speed * of[2 * tone + 1];
            }
        };
        for part in &self.linear {
            let from = &x[part.column * modes..][..modes];
            let to = &mut out[part.row * modes..][..modes];
            for (to, from) in to.iter_mut().zip(from) {
                *to += part.steady * from;
            }
            moved(to, from, part.moving);
        }
        let n = grid.samples;
        let mut charge = vec![0.; modes];
        for node in 1..self.nodes {
            let unit = self.units[node].recip();
            let [currents, charges] =
                [&sampled.current, &sampled.charge].map(|values| &values[node * n..][..n]);
            let to = &mut out[(node - 1) * modes..][..modes];
            for (mode, (to, charge)) in to.iter_mut().zip(&mut charge).enumerate() {
                let sum = |values: &[f64]| {
                    let products = values.iter().zip(grid.function(mode));
                    grid.weight(mode) * products.map(|(a, b)| a * b).sum::<f64>()
                };
                *to += unit * sum(currents);
                *charge = sum(charges);
            }
            moved(to, &charge, unit);
        }
        out
    }

    /// Places of all entries of the Jacobian matrix in the order of [`fill`](Self::fill).
    fn pattern(&self) -> Result<Pattern, MnaError> {
        let modes = self.modes;
        Pattern::new(self.unknowns * modes, |add| {
            for part in &self.linear {
                let (row, column) = (part.row * modes, part.column * modes);
                (0..modes).for_each(|mode| add(row + mode, column + mode));
                for tone in 0..self.speeds.len() {
                    let (cos, sin) = (2 * tone + 1, 2 * tone + 2);
                    add(row + cos, column + sin);
                    add(row + sin, column + cos);
                }
            }
            for [row, column] in &self.pairs {
                for first in 0..modes {
                    for second in 0..modes {
                        add((row - 1) * modes + first, (column - 1) * modes + second);
                    }
                }
            }
        })
    }

    fn fill(&self, grid: &Grid, sampled: &Sampled, matrix: &mut Pattern) {
        let modes = self.modes;
        matrix.clear();
        for part in &self.linear {
            (0..modes).for_each(|_| matrix.add(part.steady));
            for speed in &self.speeds {
                matrix.add(part.moving * speed);
                matrix.add(-part.moving * speed);
            }
        }
        let n = grid.samples;
        let mut blocks = [vec![0.; modes * modes], vec![0.; modes * modes]];
        let mut weighted = vec![0.; n];
        for (at, [row, _]) in self.pairs.iter().enumerate() {
            let unit = self.units[*row].recip();
            for (block, slopes) in blocks.iter_mut().zip(&sampled.slopes) {
                let slopes = &slopes[at * n..][..n];
                if slopes.iter().all(|slope| *slope == 0.) {
                    block.fill(0.);
                    continue;
                }
                for first in 0..modes {
                    let function = grid.function(first);
                    for ((to, slope), value) in weighted.iter_mut().zip(slopes).zip(function) {
                        *to = slope * value;
                    }
                    for second in first..modes {
                        let products = weighted.iter().zip(grid.function(second));
                        let sum: f64 = products.map(|(a, b)| a * b).sum();
                        block[first * modes + second] = sum;
                        block[second * modes + first] = sum;
                    }
                }
            }
            let [steady, moving] = &blocks;
            for first in 0..modes {
                // Row of the charge that the derivative brings here.
                let (from, speed) = match first.checked_sub(1) {
                    None => (0, 0.),
                    Some(at) if at % 2 == 0 => (first + 1, self.speeds[at / 2]),
                    Some(at) => (first - 1, -self.speeds[at / 2]),
                };
                let weight = unit * grid.weight(first);
                for second in 0..modes {
                    let value =
                        steady[first * modes + second] + speed * moving[from * modes + second];
                    matrix.add(weight * value);
                }
            }
        }
    }
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0_f64, |most, value| {
        if value.is_nan() {
            f64::INFINITY
        } else {
            most.max(value.abs())
        }
    })
}

impl<const D: usize> Problem<D> {
    fn solve<const T: usize>(
        &self,
        net: &NonlinearCircuit<'_>,
        drive: &Drive<'_, D, T>,
        options: NewtonOptions,
    ) -> Result<Spectrum<D>, NonlinearError> {
        let fundamentals = self.fundamentals.map(Frequency::into_base);
        let tolerance = self.tolerance.into_base();
        let positive = |v: &f64| v.is_finite() && *v > 0.;
        if !(fundamentals.iter().all(positive) && positive(&tolerance)) {
            return Err(MnaError::InvalidOptions.into());
        }
        let parts = &net.net.circuit.parts;
        let names = &net.net.circuit.part_names;
        let source = drive.source;
        let at = names
            .iter()
            .position(|name| name.eq_ignore_ascii_case(source))
            .ok_or_else(|| NonlinearError::Source(format!("{source}: no such source")))?;
        let kind = match parts[at].element {
            Element::Voltage { .. } => Some(Kind::Voltage),
            Element::Current { .. } => Some(Kind::Current),
            _ => None,
        };
        if kind != Some(drive.kind) {
            return Err(NonlinearError::Source(format!(
                "{source}: excitation kind does not match source element"
            )));
        }
        let other = |(k, part): &(usize, &crate::Part)| *k != at && part.waveform.is_some();
        if let Some((other, _)) = parts.iter().enumerate().find(other) {
            return Err(NonlinearError::Source(format!(
                "{}: harmonic balance drives {source} alone, and this source varies too",
                names.get(other)
            )));
        }

        // Start from the direct currents with the constant part of the excitation.
        let range = match drive.kind {
            Kind::Voltage => {
                let [start, stop, step] =
                    [drive.dc, drive.dc, 1.].map(ElectricPotential::from_base);
                SweepRange::Voltage(LinearSweep { start, stop, step })
            }
            Kind::Current => {
                let [start, stop, step] = [drive.dc, drive.dc, 1.].map(ElectricCurrent::from_base);
                SweepRange::Current(LinearSweep { start, stop, step })
            }
        };
        let mut sweep = net.sweep_source(source, range, options)?;
        let point = sweep.next_point()?.ok_or(MnaError::Arithmetic)?.result;
        let probes = &point.linear.probes;
        let volts: Vec<f64> = probes.volts.iter().map(|(_, v)| v.into_base()).collect();
        let (open, volts) = net.net.open(&volts).ok_or(MnaError::Arithmetic)?;
        let circuit = &open.circuit;
        let system = System::new(circuit, u32::MAX as usize, &open.paths())?;
        let nodes = system.node_count();
        let modes = 1 + 2 * self.tones.len();
        let unknowns = system.dimension() - 1;

        // Rows of nodes count currents in the unit of the node, those of branches volts.
        let mut units = vec![1.; unknowns + 1];
        for (node, unit) in units.iter_mut().enumerate().take(nodes).skip(1) {
            *unit = system.unit(node);
        }
        let mut linear = Vec::new();
        system.coefficients(|row, column, steady| {
            if row != 0 && column != 0 {
                linear.push(Linear {
                    row: row - 1,
                    column: column - 1,
                    steady,
                    moving: 0.,
                });
            }
        });
        let mut branch = nodes;
        let mut driven = None;
        for (k, part) in circuit.parts.iter().enumerate() {
            let own = circuit.voltage_output(part).then(|| {
                branch += 1;
                branch - 1
            });
            if k == at {
                driven = own;
            }
            let mut add = |row: usize, column: usize, moving: f64| {
                if row != 0 && column != 0 {
                    linear.push(Linear {
                        row: row - 1,
                        column: column - 1,
                        steady: 0.,
                        moving: moving / units[row],
                    });
                }
            };
            match (part.element, own) {
                (Element::Capacitor { farads }, _) => {
                    let c = farads.into_base();
                    let ends = [(part.positive, c), (part.negative, -c)];
                    for (row, c) in ends {
                        add(row, part.positive, c);
                        add(row, part.negative, -c);
                    }
                }
                (Element::Inductor { henries }, Some(own)) => {
                    let unit = system.sources[own - nodes].current_unit.into_base();
                    add(own, own, -henries.into_base() * unit);
                }
                _ => (),
            }
        }

        // Excitation: the constants of all sources, and the tones of one.
        let mut constant = vec![0.; unknowns + 1];
        let swept = match drive.kind {
            Kind::Voltage => crate::SourceValue::Voltage(ElectricPotential::from_base(drive.dc)),
            Kind::Current => crate::SourceValue::Current(ElectricCurrent::from_base(drive.dc)),
        };
        system
            .rhs(circuit, Some(at), &mut constant)?
            .update(swept, &mut constant)?;
        let mut still = vec![0.; unknowns * modes];
        for (row, value) in constant.iter().enumerate().skip(1) {
            still[(row - 1) * modes] = *value;
        }
        let mut tones = vec![0.; unknowns * modes];
        let part = &circuit.parts[at];
        let ends = match driven {
            Some(own) => [(own, 1.), (0, 0.)],
            None => [(part.positive, -1.), (part.negative, 1.)],
        };
        for (tone, amplitude, phase) in &drive.tones {
            let position = self.tones.iter().position(|known| known == tone);
            let position = position.ok_or(MnaError::InvalidOptions)?;
            let (sin, cos) = phase.sin_cos();
            for (row, sign) in ends.into_iter().filter(|(row, _)| *row != 0) {
                let to = &mut tones[(row - 1) * modes + 2 * position + 1..][..2];
                to[0] += sign * amplitude * cos / units[row];
                to[1] -= sign * amplitude * sin / units[row];
            }
        }

        let mut x = vec![0.; unknowns * modes];
        for (node, volts) in volts.iter().enumerate().take(nodes).skip(1) {
            x[(node - 1) * modes] = *volts;
        }
        for (own, source) in system.sources.iter().enumerate() {
            let name = circuit.part_names.get(source.part);
            let mut known = probes.amperes.iter();
            if let Some((_, i)) = known.find(|(known, _)| known.eq_ignore_ascii_case(name)) {
                let unit = source.current_unit.into_base();
                x[(nodes + own - 1) * modes] = i.into_base() / unit;
            }
        }

        let mut order: Vec<[usize; 2]> = couplings(&open.diodes)
            .chain(couplings(&open.bipolars))
            .chain(couplings(&open.mosfets))
            .chain(couplings(&open.power_mosfets))
            .collect();
        for source in &open.behaviorals {
            for row in [source.plus, source.minus] {
                order.extend(source.controls.iter().map(|column| [row, *column]));
            }
        }
        let mut pairs = Vec::new();
        let mut known = HashMap::new();
        let order = order.into_iter().map(|pair| {
            if pair.contains(&0) {
                return NOWHERE;
            }
            *known.entry(pair).or_insert_with(|| {
                pairs.push(pair);
                pairs.len() - 1
            })
        });
        let order = order.collect();
        let speed = |tone: &[i32; D]| {
            let parts = tone.iter().zip(fundamentals);
            TAU * parts.map(|(k, f)| f64::from(*k) * f).sum::<f64>()
        };
        let equations = Equations {
            open: &open,
            leakage: options.leakage.into_base(),
            nodes,
            unknowns,
            units,
            linear,
            pairs,
            order,
            speeds: self.tones.iter().map(speed).collect(),
            modes,
        };
        let (iterations, aliasing) = self.newton(&equations, [&still, &tones], &mut x)?;

        let index = (1..nodes).map(|node| (circuit.names.get(node).to_ascii_lowercase(), node - 1));
        Ok(Spectrum {
            tones: self.tones.clone(),
            index: index.filter(|(name, _)| !name.is_empty()).collect(),
            coefficients: x
                .chunks_exact(modes)
                .take(nodes - 1)
                .map(<[f64]>::to_vec)
                .collect(),
            iterations,
            aliasing,
        })
    }

    /// Raise the tones from zero, and then refine the grid. Returns the iterations and what
    /// folded tones leave.
    fn newton(
        &self,
        equations: &Equations<'_, '_>,
        [still, tones]: [&[f64]; 2],
        x: &mut Vec<f64>,
    ) -> Result<(usize, f64), NonlinearError> {
        let tolerance = self.tolerance.into_base();
        // Exact for cubic nonlinearities.
        let mut side = 4 * self.order + 1;
        let mut grid = Grid::new(&self.tones, side);
        let mut solver = Solver {
            equations,
            matrix: equations.pattern()?,
            factor: None,
            scales: [vec![1.; x.len()], vec![1.; x.len()]],
            sampled: Sampled {
                volts: Vec::new(),
                current: Vec::new(),
                charge: Vec::new(),
                slopes: [Vec::new(), Vec::new()],
            },
            iterations: 0,
        };
        let at = |level: f64| -> Vec<f64> {
            let parts = still.iter().zip(tones);
            parts.map(|(still, tone)| still + level * tone).collect()
        };
        let mut level = 0.;
        let mut step = 0.25_f64;
        while level < 1. {
            let next = (level + step).min(1.);
            let before = x.clone();
            if solver.settle(&grid, &at(next), x, self.max_iterations, tolerance)? {
                level = next;
                step = (1.5 * step).min(1.);
            } else {
                *x = before;
                step *= 0.5;
                if step < 1e-4 {
                    return Err(NonlinearError::Convergence {
                        iterations: solver.iterations,
                    });
                }
            }
        }
        let rhs = at(1.);
        let limit = if D == 1 { 8192 } else { 128 };
        let (mut least, mut stalls) = (f64::INFINITY, 0);
        loop {
            side *= 2;
            let finer = Grid::new(&self.tones, side);
            equations
                .sample(&finer, x, &mut solver.sampled)
                .ok_or(MnaError::Arithmetic)?;
            let folded = equations.residual(&finer, x, &rhs, &solver.sampled);
            // The change of the solution that the finer grid asks for.
            let mut change = vec![0.; x.len()];
            solver.correction(&folded, &mut change);
            let size = largest(x);
            let folded = if size > 0. {
                largest(&change) / size
            } else {
                0.
            };
            // What finer grids do not lower is rounding. One may fail to by a symmetry.
            stalls = if folded > 0.7 * least { stalls + 1 } else { 0 };
            let enough = folded <= tolerance || stalls == 2;
            if equations.pairs.is_empty() || enough || side > limit {
                return Ok((solver.iterations, folded));
            }
            least = least.min(folded);
            grid = finer;
            if !solver.settle(&grid, &rhs, x, self.max_iterations, tolerance)? {
                return Err(NonlinearError::Convergence {
                    iterations: solver.iterations,
                });
            }
        }
    }
}

/// Newton's method with the buffers that it keeps.
struct Solver<'a, 'm> {
    equations: &'a Equations<'a, 'm>,
    matrix: Pattern,
    factor: Option<Replay>,
    scales: [Vec<f64>; 2],
    sampled: Sampled,
    iterations: usize,
}

impl Solver<'_, '_> {
    /// Take the unbalance through the last factors into a change of the unknowns.
    fn correction(&mut self, residual: &[f64], change: &mut [f64]) {
        let [rows, columns] = &self.scales;
        let scaled = residual.iter().zip(rows).map(|(value, row)| -value * row);
        let scaled: Vec<f64> = scaled.collect();
        if let Some(factor) = &mut self.factor {
            factor.solve(&scaled, change);
        }
        for (value, column) in change.iter_mut().zip(columns) {
            *value *= column;
        }
    }

    /// Solve the equations from `x`. False if this does not converge.
    ///
    /// A step is taken if the change that would follow with the same matrix is smaller, and the
    /// last one is that within the tolerance. Neither depends on the units of the equations
    /// (Deuflhard).
    fn settle(
        &mut self,
        grid: &Grid,
        rhs: &[f64],
        x: &mut Vec<f64>,
        max_iterations: usize,
        tolerance: f64,
    ) -> Result<bool, NonlinearError> {
        let equations = self.equations;
        if equations.sample(grid, x, &mut self.sampled).is_none() {
            return Ok(false);
        }
        let mut residual = equations.residual(grid, x, rhs, &self.sampled);
        let mut step = vec![0.; x.len()];
        let mut following = step.clone();
        let mut share = 1_f64;
        for _ in 0..max_iterations.max(1) {
            self.iterations += 1;
            equations.fill(grid, &self.sampled, &mut self.matrix);
            let [rows, columns] = &mut self.scales;
            self.matrix.balance(rows, columns);
            let kept = |factor: &mut Replay| factor.refresh(&self.matrix);
            if !self.factor.as_mut().is_some_and(kept) {
                self.factor = Some(Replay::new(&self.matrix)?);
            }
            self.correction(&residual, &mut step);
            let size = largest(&step);
            if !size.is_finite() {
                return Ok(false);
            }
            share = (4. * share).min(1.);
            let taken = loop {
                let parts = x.iter().zip(&step);
                let next: Vec<f64> = parts.map(|(x, step)| x + share * step).collect();
                if equations.sample(grid, &next, &mut self.sampled).is_some() {
                    let found = equations.residual(grid, &next, rhs, &self.sampled);
                    self.correction(&found, &mut following);
                    // Rounding may keep the change from falling once it is this small.
                    let floor = share * size <= 16. * f64::EPSILON * largest(&next);
                    if floor || largest(&following) <= (1. - 0.25 * share) * size {
                        break Some((next, found));
                    }
                }
                share *= 0.5;
                if share < 1e-6 {
                    break None;
                }
            };
            let Some(taken) = taken else {
                return Ok(false);
            };
            (*x, residual) = taken;
            if size <= tolerance.max(16. * f64::EPSILON) * largest(x) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
