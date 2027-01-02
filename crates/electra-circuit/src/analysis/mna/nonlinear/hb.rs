//! Periodic and two-tone steady states by harmonic balance.
//!
//! The unknowns are the coefficients of `1`, `cos θ` and `sin θ` of every node and branch, for
//! `θ` of each tone `k₁ω₁t + k₂ω₂t`. Devices are evaluated on a grid over one turn of each
//! fundamental phase. A nonlinearity makes tones beyond the retained ones, and a coarse grid
//! folds these back, so the grid is refined until the equations hold on a denser one.
use super::circuit::{
    Open, Placed, PlacedPlugin, strip_nport_dc_placeholders, strip_tline_dc_placeholders,
};
use super::device::Model;
use super::ports::Ports;
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError};
use crate::analysis::mna::System;
use crate::analysis::mna::direct::sparse::{Pattern, Replay};
use crate::{Dimensionless, ElectricCurrent, ElectricPotential, Element, LinearSweep, SweepRange};
use crate::{Instant, Time};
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
    /// Number of positive harmonics from 1 to 2048 (`N = 2H + 1` real basis terms).
    pub harmonics: usize,
    /// Name of the driven independent voltage or current source (ASCII case-insensitive).
    pub source: String,
    /// DC + single-tone fundamental excitation applied to `source`.
    pub excitation: HbExcitation,
    /// Maximum Newton iterations per continuation stage.
    pub max_iterations: usize,
    /// Change of the node voltages, relative to the largest one, at which it is accepted. The
    /// largest one can be a supply far above the signals.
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

    /// Change of the node voltages, relative to the largest one, that a grid of twice the density
    /// asks for: the error of harmonics that the sampling folds back.
    ///
    /// The solve refines its grid until this is within the tolerance, but only up to a limit.
    /// So compare it with the accuracy that you need for hard drive of a device or for a
    /// nonlinearity with a corner. It says nothing about harmonics that were not retained.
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
    pub fn waveform(&self, node: &str) -> Option<Vec<(Instant, ElectricPotential)>> {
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
            (
                Instant::new(Time::from_base(share * period))
                    .expect("harmonic-balance sample times are finite and not negative"),
                volts,
            )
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
///
/// The phases of the tones count as independent, also if a multiple of one frequency is one of
/// the other. Products that then have the same frequency are given as separate tones.
#[derive(Clone, Debug)]
pub struct TwoToneHbSpec {
    /// First tone frequency `f1 > 0`.
    pub f1: Frequency,
    /// Second tone frequency `f2 > 0`.
    pub f2: Frequency,
    /// Maximum intermodulation diamond order `|k1| + |k2| <= max_order`, up to 32.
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
    /// Change of the node voltages, relative to the largest one, at which it is accepted. The
    /// largest one can be a supply far above the signals.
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

    /// Change of the node voltages, relative to the largest one, that a grid of twice the density
    /// asks for. Compare it with the accuracy that you need, as the refinement has a limit. See
    /// [`HarmonicBalancePoint::aliasing`].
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
    let highest = i32::try_from(spec.harmonics)
        .ok()
        .filter(|h| (1..=2048).contains(h));
    let highest = highest.ok_or_else(|| {
        NonlinearError::Source("harmonic balance requires 1 to 2048 harmonics".into())
    })?;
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
    let highest = i32::try_from(spec.max_order)
        .ok()
        .filter(|h| (1..=32).contains(h));
    let highest = highest.ok_or_else(|| {
        NonlinearError::Source("two-tone harmonic balance requires max_order from 1 to 32".into())
    })?;
    let (f1, f2) = (spec.f1.into_base(), spec.f2.into_base());
    if !(f1.is_finite() && f1 > 0. && f2.is_finite() && f2 > 0.) {
        return Err(MnaError::InvalidOptions.into());
    }
    let mut tones = Vec::new();
    for k1 in 0..=highest {
        let rest = highest - k1;
        // The other half of the plane holds the conjugates.
        let from = if k1 == 0 { 1 } else { -rest };
        tones.extend((from..=rest).map(|k2| [k1, k2]));
    }
    // Reject commensurate fundamentals where any intermodulation product collides with DC or another tone.
    let mut freqs: Vec<f64> = Vec::with_capacity(tones.len() + 1);
    freqs.push(0.);
    for &[k1, k2] in &tones {
        freqs.push((f64::from(k1) * f1 + f64::from(k2) * f2).abs());
    }
    freqs.sort_by(f64::total_cmp);
    let min_gap = 1e-12 * f1.max(f2);
    if freqs.windows(2).any(|w| (w[1] - w[0]) <= min_gap) {
        return Err(NonlinearError::Source(
            "two-tone harmonic balance requires incommensurate fundamentals".into(),
        ));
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

/// Grid of phases, and the transforms between its samples and tones.
///
/// Every transform goes along one phase after the other. The sample of the phases `n₁` and `n₂`
/// has the place `side n₁ + n₂`.
struct Grid {
    side: usize,
    samples: usize,
    /// `exp(2πi n / side)`.
    turns: Vec<Complex64>,
    /// Multiples of both fundamentals, or of one and zero.
    tones: Vec<[i64; 2]>,
    order: usize,
}

/// Sums of samples over the grid times `exp(-iθ)`, for the sums and differences of two tones.
///
/// A tone has the place `width k₁ + k₂`, so the places of a sum or a difference are those of
/// its tones added or subtracted. Below zero the conjugate has the value.
struct Sums(Vec<Complex64>);

impl Sums {
    fn at(&self, center: usize, place: i64) -> Complex64 {
        let value = self.0[center + place.unsigned_abs() as usize];
        if place < 0 { value.conj() } else { value }
    }
}

impl Grid {
    /// Grid of `side` points for each fundamental. With `side > (q + 1) order`, products of `q`
    /// retained tones do not fold onto these.
    fn new<const D: usize>(tones: &[[i32; D]], order: usize, side: usize) -> Self {
        let turn = |at: usize| Complex64::from_polar(1., TAU * at as f64 / side as f64);
        let both = |tone: &[i32; D]| [0, 1].map(|k| tone.get(k).map_or(0, |k| i64::from(*k)));
        Self {
            side,
            samples: side.pow(D as u32),
            turns: (0..side).map(turn).collect(),
            tones: tones.iter().map(both).collect(),
            order,
        }
    }

    /// Samples of the second phase, if there is one.
    fn rest(&self) -> usize {
        self.samples / self.side
    }

    /// Place of the constant in [`Sums`].
    fn center(&self) -> usize {
        if self.rest() == 1 { 0 } else { 2 * self.order }
    }

    fn place(&self, [k1, k2]: [i64; 2]) -> i64 {
        k1 * (2 * self.center() as i64 + 1) + k2
    }

    /// Factors `exp(ikθ)` along one phase.
    fn factors(&self, k: i64) -> impl Iterator<Item = Complex64> {
        let step = k.rem_euclid(self.side as i64) as usize;
        let next = move |at: &usize| Some((at + step) % self.side);
        std::iter::successors(Some(0), next)
            .take(self.side)
            .map(|at| self.turns[at])
    }

    /// Samples of the function with these coefficients of `1`, `cos θ` and `sin θ`.
    fn synthesize(&self, coefficients: &[f64], samples: &mut [f64]) {
        let rest = self.rest();
        samples.fill(coefficients[0]);
        let mut waves = vec![Complex64::default(); (self.order + 1) * rest];
        for ([k1, k2], parts) in self.tones.iter().zip(coefficients[1..].chunks_exact(2)) {
            let wave = &mut waves[*k1 as usize * rest..][..rest];
            let coefficient = Complex64::new(parts[0], -parts[1]);
            for (wave, factor) in wave.iter_mut().zip(self.factors(*k2)) {
                *wave += coefficient * factor;
            }
        }
        for (k, wave) in waves.chunks_exact(rest).enumerate() {
            for (to, factor) in samples.chunks_exact_mut(rest).zip(self.factors(k as i64)) {
                for (to, wave) in to.iter_mut().zip(wave) {
                    *to += wave.re * factor.re - wave.im * factor.im;
                }
            }
        }
    }

    /// Sums for the multiples up to `highest`, which is the order or twice that.
    fn analyze(&self, samples: &[f64], highest: usize, sums: &mut Sums) {
        let (rest, center) = (self.rest(), self.center());
        let width = 2 * center + 1;
        sums.0.clear();
        sums.0.resize((highest + 1) * width, Complex64::default());
        let mut wave = vec![Complex64::default(); rest];
        for (k, sums) in sums.0.chunks_exact_mut(width).enumerate() {
            wave.fill(Complex64::default());
            for (values, factor) in samples.chunks_exact(rest).zip(self.factors(k as i64)) {
                for (wave, value) in wave.iter_mut().zip(values) {
                    wave.re += value * factor.re;
                    wave.im -= value * factor.im;
                }
            }
            if rest == 1 {
                sums[0] = wave[0];
                continue;
            }
            let highest = highest as i64;
            for (at, sum) in sums.iter_mut().enumerate() {
                let k = at as i64 - center as i64;
                if k.abs() <= highest {
                    let products = wave.iter().zip(self.factors(-k));
                    *sum = products.map(|(wave, factor)| *wave * factor).sum();
                }
            }
        }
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

/// Coefficient of a line or n-port, which has a value of its own for each tone.
struct Spread {
    row: usize,
    column: usize,
    /// Value for direct currents.
    steady: f64,
    /// Value for each tone.
    values: Vec<Complex64>,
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
    spread: Vec<Spread>,
    /// Pairs of nodes that devices couple, and the pair of each slope in the order in which
    /// the devices give them.
    pairs: Vec<[usize; 2]>,
    order: Vec<usize>,
    /// Angular frequency of each tone.
    speeds: Vec<f64>,
    /// Fundamental period `1 / f0` for single-tone HB (`None` for multi-tone torus).
    period: Option<f64>,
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

/// Node pairs of the slopes of plugins, in the order of [`Collector::plugins`].
fn couplings_plugins(plugins: &[PlacedPlugin]) -> impl Iterator<Item = [usize; 2]> + '_ {
    plugins.iter().flat_map(|plugin| {
        plugin
            .nodes
            .iter()
            .flat_map(move |&row| plugin.nodes.iter().map(move |&column| [row, column]))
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

    fn plugins(&mut self, plugins: &[PlacedPlugin]) -> Option<()> {
        for device in plugins {
            let m = device.nodes.len();
            let last = self.volts[device.nodes[m - 1]];
            let across: Vec<f64> = device.nodes.iter().map(|&n| self.volts[n] - last).collect();
            let mut load = device.model.load(&across)?;
            if !load.is_valid(m) {
                return None;
            }
            if self.leakage != 0.0 {
                for &[a, b] in device.model.junctions() {
                    let i = self.leakage * (across[a] - across[b]);
                    load.currents[a] += i;
                    load.currents[b] -= i;
                    load.jacobian[a * m + a] += self.leakage;
                    load.jacobian[a * m + b] -= self.leakage;
                    load.jacobian[b * m + a] -= self.leakage;
                    load.jacobian[b * m + b] += self.leakage;
                }
            }
            let stores = device.model.stores();
            let stored = device.model.stored(&across)?;
            if !stored.is_valid(m, stores.len()) {
                return None;
            }
            for (&node, &current) in device.nodes.iter().zip(&load.currents) {
                self.into.current[node * self.samples + self.at] += current;
            }
            for (&[from_i, to_i], &charge) in stores.iter().zip(&stored.charges) {
                let from = device.nodes[from_i] * self.samples + self.at;
                let to = device.nodes[to_i] * self.samples + self.at;
                self.into.charge[from] += charge;
                self.into.charge[to] -= charge;
            }
            for (&g, &c) in load.jacobian.iter().zip(&stored.capacitance) {
                self.slope([g, c]);
            }
        }
        Some(())
    }
}

impl Equations<'_, '_> {
    /// Largest coefficient of a node voltage. These alone set the state of the devices, and the
    /// currents of branches follow from them, which can be far larger.
    fn volts(&self, x: &[f64]) -> f64 {
        x[..(self.nodes - 1) * self.modes]
            .iter()
            .fold(0_f64, |most, value| {
                if value.is_nan() {
                    f64::INFINITY
                } else {
                    most.max(value.abs())
                }
            })
    }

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
            grid.synthesize(&x[(node - 1) * self.modes..][..self.modes], volts);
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
            collector.devices(&self.open.ekv_mosfets)?;
            collector.devices(&self.open.psp103_mosfets)?;
            collector.devices(&self.open.power_mosfets)?;
            collector.plugins(&self.open.plugins)?;
            let sample_time = self.period.map_or(0.0, |p| p * (at as f64 / n as f64));
            for source in &self.open.behaviorals {
                let controls: Vec<f64> = source.controls.iter().map(|node| volts[*node]).collect();
                let (current, gradient) = source
                    .expr
                    .eval_with_grad_controls(&controls, sample_time)?;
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
        for part in &self.spread {
            let from = &x[part.column * modes..][..modes];
            let to = &mut out[part.row * modes..][..modes];
            to[0] += part.steady * from[0];
            let pairs = to[1..].chunks_exact_mut(2).zip(from[1..].chunks_exact(2));
            // The phasor of `C cos + S sin` is `C - iS`.
            for ((to, from), value) in pairs.zip(&part.values) {
                to[0] += value.re * from[0] + value.im * from[1];
                to[1] += value.re * from[1] - value.im * from[0];
            }
        }
        let n = grid.samples;
        let mut charge = vec![0.; modes];
        let mut sums = Sums(Vec::new());
        for node in 1..self.nodes {
            let unit = self.units[node].recip();
            let to = &mut out[(node - 1) * modes..][..modes];
            let mut coefficients = |values: &[f64], add: &mut dyn FnMut(usize, f64)| {
                let values = &values[node * n..][..n];
                if values.iter().all(|value| *value == 0.) {
                    return;
                }
                grid.analyze(values, grid.order, &mut sums);
                add(0, grid.weight(0) * sums.at(grid.center(), 0).re);
                for (at, tone) in grid.tones.iter().enumerate() {
                    let sum = sums.at(grid.center(), grid.place(*tone)) * grid.weight(1);
                    add(2 * at + 1, sum.re);
                    add(2 * at + 2, -sum.im);
                }
            };
            coefficients(&sampled.current, &mut |mode, value| {
                to[mode] += unit * value
            });
            charge.fill(0.);
            coefficients(&sampled.charge, &mut |mode, value| charge[mode] = value);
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
            for part in &self.spread {
                let (row, column) = (part.row * modes, part.column * modes);
                add(row, column);
                for cos in (1..modes).step_by(2) {
                    for (i, j) in [(0, 0), (1, 1), (0, 1), (1, 0)] {
                        add(row + cos + i, column + cos + j);
                    }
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
        for part in &self.spread {
            matrix.add(part.steady);
            for value in &part.values {
                for value in [value.re, value.re, value.im, -value.im] {
                    matrix.add(value);
                }
            }
        }
        let n = grid.samples;
        let center = grid.center();
        let places = grid.tones.iter().map(|tone| grid.place(*tone));
        let places: Vec<i64> = std::iter::once(0).chain(places).collect();
        // Sum of the slopes times the functions of two modes, which are products of
        // cosines and sines. These have the sum and the difference of the tones.
        let product = |sums: &Sums, first: usize, second: usize| {
            let [a, b] = [first, second].map(|mode| places[mode.div_ceil(2)]);
            let [plus, minus] = [sums.at(center, a + b), sums.at(center, a - b)];
            let sine = |mode: usize| mode > 0 && mode.is_multiple_of(2);
            0.5 * match (sine(first), sine(second)) {
                (false, false) => minus.re + plus.re,
                (true, true) => minus.re - plus.re,
                (true, false) => -plus.im - minus.im,
                (false, true) => minus.im - plus.im,
            }
        };
        let mut sums = [Sums(Vec::new()), Sums(Vec::new())];
        for (at, [row, _]) in self.pairs.iter().enumerate() {
            let unit = self.units[*row].recip();
            let mut present = [false; 2];
            for ((sums, slopes), present) in sums.iter_mut().zip(&sampled.slopes).zip(&mut present)
            {
                let slopes = &slopes[at * n..][..n];
                *present = slopes.iter().any(|slope| *slope != 0.);
                if *present {
                    grid.analyze(slopes, 2 * grid.order, sums);
                }
            }
            let [steady, moving] = &sums;
            for first in 0..modes {
                // Row of the charge that the derivative brings here.
                let (from, speed) = match first.checked_sub(1) {
                    None => (0, 0.),
                    Some(at) if at % 2 == 0 => (first + 1, self.speeds[at / 2]),
                    Some(at) => (first - 1, -self.speeds[at / 2]),
                };
                let weight = unit * grid.weight(first);
                for second in 0..modes {
                    let mut value = 0.;
                    if present[0] {
                        value += product(steady, first, second);
                    }
                    if present[1] && speed != 0. {
                        value += speed * product(moving, from, second);
                    }
                    matrix.add(weight * value);
                }
            }
        }
    }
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
        let finite_drive = drive.dc.is_finite()
            && drive
                .tones
                .iter()
                .all(|(_, amplitude, phase)| amplitude.is_finite() && phase.is_finite());
        if !(fundamentals.iter().all(positive) && positive(&tolerance) && finite_drive) {
            return Err(MnaError::InvalidOptions.into());
        }
        if self.tones.len() > 2048 {
            let message = "harmonic balance is limited to 2048 tones";
            return Err(NonlinearError::Source(message.into()));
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
        let (mut open, volts) = net.net.open(&volts).ok_or(MnaError::Arithmetic)?;
        strip_tline_dc_placeholders(&mut open.circuit, &open.tlines);
        strip_nport_dc_placeholders(&mut open.circuit, &open.nports);
        let circuit = &open.circuit;
        let system = System::new(circuit, u32::MAX as usize, &open.paths())?;
        let nodes = system.node_count();
        let modes = 1 + 2 * self.tones.len();
        let own = system.dimension();

        // Rows of nodes count currents in the unit of the node, those of branches volts.
        let mut units = vec![1.; own];
        for (node, unit) in units.iter_mut().enumerate().take(nodes).skip(1) {
            *unit = system.unit(node);
        }
        let mut linear = Vec::new();
        let mut columns = vec![1.; own];
        let ports = Ports::place(&open, [&mut units, &mut columns], |row, column, steady| {
            linear.push(Linear {
                row: row - 1,
                column: column - 1,
                steady,
                moving: 0.,
            });
        });
        let unknowns = units.len() - 1;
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
        let mut branches = Vec::with_capacity(circuit.parts.len());
        for (k, part) in circuit.parts.iter().enumerate() {
            let own = circuit.voltage_output(part).then(|| {
                branch += 1;
                branch - 1
            });
            branches.push(own);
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

        for (parts, henries) in circuit.mutuals() {
            let [a, b] = parts.map(|part| branches[part].expect("branch of an inductor"));
            for (own, other) in [(a, b), (b, a)] {
                let unit = system.sources[other - nodes].current_unit.into_base();
                linear.push(Linear {
                    row: own - 1,
                    column: other - 1,
                    steady: 0.,
                    moving: -henries * unit / units[own],
                });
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
            .chain(couplings(&open.ekv_mosfets))
            .chain(couplings(&open.psp103_mosfets))
            .chain(couplings(&open.power_mosfets))
            .chain(couplings_plugins(&open.plugins))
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
        if D > 1 && open.behaviorals.iter().any(|b| b.expr.uses_time()) {
            return Err(NonlinearError::Source(
                "two-tone harmonic balance does not support time-dependent behavioral sources"
                    .into(),
            ));
        }
        let period = (D == 1).then(|| 1.0 / fundamentals[0]);
        let speeds: Vec<f64> = self.tones.iter().map(speed).collect();
        let mut spread = Vec::new();
        if !ports.is_empty() {
            ports.waves(Some(&ports.steady()?), |row, column, value| {
                spread.push(Spread {
                    row: row - 1,
                    column: column - 1,
                    steady: value.re,
                    values: Vec::with_capacity(speeds.len()),
                });
            });
            for speed in &speeds {
                let at = ports.scattering(Frequency::from_base(speed / TAU))?;
                let mut parts = spread.iter_mut();
                ports.waves(Some(&at), |_, _, value| {
                    if let Some(part) = parts.next() {
                        part.values.push(value);
                    }
                });
            }
        }
        let equations = Equations {
            open: &open,
            leakage: options.leakage.into_base(),
            nodes,
            unknowns,
            units,
            linear,
            spread,
            pairs,
            order,
            speeds,
            period,
            modes,
        };
        let (iterations, aliasing) = self.newton(&equations, [&still, &tones], &mut x)?;
        if !x.iter().all(|v| v.is_finite()) || !aliasing.is_finite() {
            return Err(MnaError::Arithmetic.into());
        }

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
        // Exact for cubic nonlinearities, and dense enough to see short pulses of current.
        let mut side = (4 * self.order + 1).max(if D == 1 { 129 } else { 33 });
        let mut grid = Grid::new(&self.tones, self.order, side);
        let entries = equations.pairs.len() * equations.modes * equations.modes;
        if entries > 100_000_000 {
            let message = "harmonic balance: too many tones for a circuit of this size";
            return Err(NonlinearError::Source(message.into()));
        }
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
        let start = x.clone();
        self.raise(&mut solver, &grid, [still, tones], x)?;
        let rhs: Vec<f64> = still.iter().zip(tones).map(|(a, b)| a + b).collect();
        let limit = if D == 1 { 8192 } else { 256 };
        let (mut least, mut stalls) = (f64::INFINITY, 0);
        loop {
            // Not a multiple, so that a tone that folds onto another one moves elsewhere.
            side = 2 * side + 1;
            let finer = Grid::new(&self.tones, self.order, side);
            if equations.sample(&finer, x, &mut solver.sampled).is_none() {
                // Between the coarser samples the wave lies beyond the range of a device.
                if side > limit {
                    return Err(NonlinearError::Convergence {
                        iterations: solver.iterations,
                    });
                }
                grid = finer;
                x.clone_from(&start);
                self.raise(&mut solver, &grid, [still, tones], x)?;
                continue;
            }
            let folded = equations.residual(&finer, x, &rhs, &solver.sampled);
            // The change of the solution that the finer grid asks for.
            let mut change = vec![0.; x.len()];
            solver.correction(&folded, &mut change);
            let size = equations.volts(x);
            let folded = if size > 0. {
                equations.volts(&change) / size
            } else {
                0.
            };
            // Finer grids do not lower rounding. Before that, this can rise for a few of them.
            let stalled = folded < 1e-11 && folded > 0.7 * least;
            stalls = if stalled { stalls + 1 } else { 0 };
            let enough = folded <= tolerance || stalls == 2;
            if side > limit && folded > 0.1 {
                return Err(NonlinearError::Convergence {
                    iterations: solver.iterations,
                });
            }
            if equations.pairs.is_empty() || enough || side > limit {
                return Ok((solver.iterations, folded));
            }
            least = least.min(folded);
            grid = finer;
            if !solver.settle(&grid, &rhs, x, self.max_iterations, tolerance)? {
                // Between the coarser samples the wave can lie far inside a junction.
                x.clone_from(&start);
                self.raise(&mut solver, &grid, [still, tones], x)?;
            }
        }
    }

    /// Raise the tones from zero on one grid.
    fn raise(
        &self,
        solver: &mut Solver<'_, '_>,
        grid: &Grid,
        [still, tones]: [&[f64]; 2],
        x: &mut Vec<f64>,
    ) -> Result<(), NonlinearError> {
        let tolerance = self.tolerance.into_base();
        let mut level = 0.;
        let mut step = 0.25_f64;
        while level < 1. {
            let next = (level + step).min(1.);
            let parts = still.iter().zip(tones);
            let rhs: Vec<f64> = parts.map(|(still, tone)| still + next * tone).collect();
            let before = x.clone();
            if solver.settle(grid, &rhs, x, self.max_iterations, tolerance)? {
                level = next;
                step = (1.5 * step).min(1.);
            } else {
                *x = before;
                step *= 0.5;
                if step < 1e-6 {
                    return Err(NonlinearError::Convergence {
                        iterations: solver.iterations,
                    });
                }
            }
        }
        Ok(())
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
        let mut switch_steps = 0usize;
        for _ in 0..max_iterations.max(1) {
            self.iterations += 1;
            equations.fill(grid, &self.sampled, &mut self.matrix);
            let [rows, columns] = &mut self.scales;
            self.matrix.balance(rows, columns);
            let kept = |factor: &mut Replay| factor.refresh(&self.matrix);
            if !self.factor.as_mut().is_some_and(kept) {
                // A matrix without a solution comes from a step too far.
                let Ok(factor) = Replay::new(&self.matrix) else {
                    self.factor = None;
                    return Ok(false);
                };
                self.factor = Some(factor);
            }
            self.correction(&residual, &mut step);
            let size = equations.volts(&step);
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
                    let floor = share * size <= 16. * f64::EPSILON * equations.volts(&next);
                    if floor || equations.volts(&following) <= (1. - 0.25 * share) * size {
                        break Some((next, found));
                    }
                }
                share *= 0.5;
                if share < 1e-6 {
                    break None;
                }
            };
            let mut used_fallback = false;
            let taken = match taken {
                Some(pair) => Some(pair),
                None if switch_steps < 8 => {
                    // On C^0 piecewise-smooth kinks (e.g. HystereticCapacitor play operators
                    // whose slope jumps by ~10^9 across the threshold), the frozen-Jacobian
                    // Deuflhard test rejects active-set switching steps. Pick the damped step
                    // with the smallest row-scaled residual (bounded against runaway blowup) so
                    // the next iteration reassembles J(x_next) on the new active set, and never
                    // declare convergence on a fallback iteration.
                    let row_scaled_inf = |res: &[f64], rows: &[f64]| -> f64 {
                        res.iter()
                            .zip(rows)
                            .fold(0.0_f64, |acc, (v, r)| acc.max((v * r).abs()))
                    };
                    let max_volts = 1e3 * equations.volts(x).max(1.0);
                    let mut best: Option<(f64, f64, Vec<f64>, Vec<f64>)> = None;
                    for alpha in [0.5, 0.25, 0.125, 0.0625, 1.0] {
                        let next: Vec<f64> =
                            x.iter().zip(&step).map(|(x, s)| x + alpha * s).collect();
                        if equations.volts(&next) <= max_volts
                            && equations.sample(grid, &next, &mut self.sampled).is_some()
                        {
                            let found = equations.residual(grid, &next, rhs, &self.sampled);
                            if found.iter().all(|v| v.is_finite()) {
                                let cand_norm = row_scaled_inf(&found, &self.scales[0]);
                                if cand_norm.is_finite()
                                    && best.as_ref().is_none_or(|(bn, _, _, _)| cand_norm < *bn)
                                {
                                    best = Some((cand_norm, alpha, next, found));
                                }
                            }
                        }
                    }
                    if let Some((_, alpha, next, found)) = best
                        && equations.sample(grid, &next, &mut self.sampled).is_some()
                    {
                        switch_steps += 1;
                        share = alpha;
                        used_fallback = true;
                        Some((next, found))
                    } else {
                        None
                    }
                }
                None => None,
            };
            let Some(taken) = taken else {
                return Ok(false);
            };
            (*x, residual) = taken;
            let linear = equations.pairs.is_empty() && share == 1.;
            if !used_fallback
                && (linear || size <= tolerance.max(16. * f64::EPSILON) * equations.volts(x))
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
