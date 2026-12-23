//! Exact propagation and periodic steady state of switched linear networks.
//!
//! Between switching events a linear network obeys `dx/dt = A x + b` with
//! constant `A` and `b`. Its state after a duration `h` is the affine map
//! `x(h) = Phi x(0) + Gamma`, with `Phi = exp(A h)` and
//! `Gamma = integral of exp(A s) b ds` over `0..h`. A switching pattern is the
//! composition of such maps, and its periodic steady state is the fixed point
//! of the composed map. No time step is chosen, so the result does not depend
//! on how often a caller observes the state.
//!
//! The state may mix capacitor voltages and inductor currents. The buffers are
//! therefore plain `f64` in SI base units, and the caller owns the meaning of
//! each entry.
use super::{Time, step};
use std::fmt;

/// Invalid mode data, or a map without a representable answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModeError {
    /// A coefficient, source, weight or state entry is not finite.
    Input,
    /// The duration is negative, not finite or too long to resolve.
    Interval,
    /// The composed map has no unique fixed point.
    Singular,
    /// A result exceeds the finite range.
    Range,
}

impl fmt::Display for ModeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Input => "switched-mode data must be finite",
            Self::Interval => "switched-mode duration must be finite, nonnegative and resolvable",
            Self::Singular => "switching pattern has no unique periodic state",
            Self::Range => "switched-mode result exceeds the numeric range",
        })
    }
}
impl std::error::Error for ModeError {}

/// Symmetry that relates the end of a switching pattern to its start.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Periodicity {
    /// The pattern spans a full period: `x(T) = x(0)`.
    Full,
    /// The pattern spans half a period of a half-wave symmetric excitation:
    /// `x(T/2) = -x(0)`.
    HalfWave,
}

type Matrix<const N: usize> = [[f64; N]; N];

/// One switch configuration of a linear network, `dx/dt = A x + b`.
#[derive(Clone, Copy, Debug)]
pub struct LinearMode<const N: usize> {
    a: Matrix<N>,
    b: [f64; N],
    /// Power-of-two state scales. `a` and `b` are stored for `x[i] / scale[i]`.
    scale: [f64; N],
}

/// Affine map of the state across one or more consecutive modes.
#[derive(Clone, Copy, Debug)]
pub struct StateMap<const N: usize> {
    /// `Phi - I`. Keeping the identity separate preserves short-step accuracy.
    delta: Matrix<N>,
    gamma: [f64; N],
    /// Relative rounding level of `delta`. Each doubling also doubles the
    /// error along a conserved direction, so this grows with the duration.
    noise: f64,
}

/// Margin between the rounding level and the smallest accepted pivot.
const PIVOT_MARGIN: f64 = 4.;
const STEP_NORM: f64 = 0.25;
const TERMS: u32 = 14;
const MAX_DOUBLINGS: u32 = 64;
/// Largest number of steps that a crossing scan may take.
const MAX_SCAN: f64 = 1e8;

fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn apply<const N: usize>(m: &Matrix<N>, x: &[f64; N]) -> [f64; N] {
    std::array::from_fn(|i| dot(&m[i], x))
}
fn product<const N: usize>(a: &Matrix<N>, b: &Matrix<N>) -> Matrix<N> {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..N).map(|k| a[i][k] * b[k][j]).sum()))
}
fn finite<const N: usize>(m: &Matrix<N>, v: &[f64; N]) -> bool {
    m.iter().flatten().chain(v).all(|x| x.is_finite())
}
fn sum<const N: usize>(a: &[f64; N], b: &[f64; N]) -> [f64; N] {
    std::array::from_fn(|i| a[i] + b[i])
}

/// Osborne balancing with powers of two, so scaling adds no rounding error.
/// Circuit matrices mix 1/C and 1/L, which differ by many orders.
fn balance<const N: usize>(a: &mut Matrix<N>) -> [f64; N] {
    let mut scale = [1.; N];
    for _ in 0..32 {
        let mut changed = false;
        for i in 0..N {
            let others = || (0..N).filter(|&k| k != i);
            let row: f64 = others().map(|k| a[i][k].abs()).sum();
            let column: f64 = others().map(|k| a[k][i].abs()).sum();
            if row == 0. || column == 0. {
                continue;
            }
            let factor = (0.5 * (row / column).log2()).round().exp2();
            if factor != 1. && factor.is_normal() {
                changed = true;
                rescale(a, &mut scale, i, factor);
            }
        }
        if !changed {
            break;
        }
    }
    // A state that only drives others, or is only driven, has no balance point.
    // Its coupling shrinks to the largest rate of the rest of the network, so
    // that an integrator or a source-like state does not set the matrix norm.
    let coupling = |a: &Matrix<N>, i: usize| -> (f64, f64) {
        let others = || (0..N).filter(|&k| k != i);
        (
            others().map(|k| a[i][k].abs()).sum(),
            others().map(|k| a[k][i].abs()).sum(),
        )
    };
    let one_way: [bool; N] = std::array::from_fn(|i| {
        let (row, column) = coupling(a, i);
        row == 0. || column == 0.
    });
    let mut rate = 0_f64;
    for (i, row) in a.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            if i == j || !(one_way[i] || one_way[j]) {
                rate = rate.max(value.abs());
            }
        }
    }
    if rate > 0. {
        for i in (0..N).filter(|&i| one_way[i]) {
            let (row, column) = coupling(a, i);
            let factor = if row == 0. && column > rate {
                (rate / column).log2().floor().exp2()
            } else if column == 0. && row > rate {
                (row / rate).log2().ceil().exp2()
            } else {
                continue;
            };
            if factor.is_normal() {
                rescale(a, &mut scale, i, factor);
            }
        }
    }
    scale
}

/// Measure state `i` in units of `factor` times its present unit.
fn rescale<const N: usize>(a: &mut Matrix<N>, scale: &mut [f64; N], i: usize, factor: f64) {
    scale[i] *= factor;
    for (k, line) in a.iter_mut().enumerate() {
        if k == i {
            for (j, value) in line.iter_mut().enumerate() {
                if j != i {
                    *value /= factor;
                }
            }
        } else {
            line[i] *= factor;
        }
    }
}

impl<const N: usize> LinearMode<N> {
    /// Set the state matrix and constant source vector in SI base units.
    pub fn new(mut a: [[f64; N]; N], b: [f64; N]) -> Result<Self, ModeError> {
        if !finite(&a, &b) {
            return Err(ModeError::Input);
        }
        let scale = balance(&mut a);
        let b = std::array::from_fn(|i| b[i] / scale[i]);
        if !finite(&a, &b) {
            return Err(ModeError::Range);
        }
        Ok(Self { a, b, scale })
    }

    /// Largest absolute row sum of the balanced state matrix.
    fn norm(&self) -> f64 {
        self.a
            .iter()
            .map(|row| row.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0., f64::max)
    }

    /// Number of doublings and the base step whose norm is at most `STEP_NORM`.
    fn resolve(&self, dt: Time) -> Result<(u32, f64), ModeError> {
        let h = step::interval(dt).map_err(|_| ModeError::Interval)?;
        let ratio = self.norm() * h / STEP_NORM;
        if !ratio.is_finite() {
            return Err(ModeError::Interval);
        }
        let doublings = if ratio > 1. {
            ratio.log2().ceil() as u32
        } else {
            0
        };
        if doublings > MAX_DOUBLINGS {
            return Err(ModeError::Interval);
        }
        Ok((doublings, h * (-f64::from(doublings)).exp2()))
    }

    /// Taylor map over a step whose norm is at most `STEP_NORM`.
    fn short(&self, h: f64) -> StateMap<N> {
        let mut power: Matrix<N> =
            std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1. } else { 0. }));
        let mut source: [f64; N] = std::array::from_fn(|i| self.b[i] * h);
        let mut map = StateMap {
            delta: [[0.; N]; N],
            gamma: source,
            noise: f64::EPSILON * N as f64 * (self.norm() * h).max(1.),
        };
        for k in 1..=TERMS {
            let next = product(&self.a, &power);
            let factor = h / f64::from(k);
            power = next.map(|row| row.map(|v| v * factor));
            for (line, term) in map.delta.iter_mut().zip(&power) {
                *line = sum(line, term);
            }
            let factor = h / f64::from(k + 1);
            source = apply(&self.a, &source).map(|v| v * factor);
            map.gamma = sum(&map.gamma, &source);
        }
        map
    }

    /// State map over `dt` without a time-step error. Rounding is relative to
    /// the larger of the start and end states, so a state that decays by more
    /// than about sixteen digits returns as zero.
    pub fn over(&self, dt: Time) -> Result<StateMap<N>, ModeError> {
        let (doublings, h) = self.resolve(dt)?;
        let mut map = self.short(h);
        for _ in 0..doublings {
            map = map.then(&map);
        }
        let s = &self.scale;
        let map = StateMap {
            noise: f64::EPSILON * N as f64 * (self.norm() * dt.into_base()).max(1.),
            delta: std::array::from_fn(|i| {
                std::array::from_fn(|j| map.delta[i][j] * (s[i] / s[j]))
            }),
            gamma: std::array::from_fn(|i| map.gamma[i] * s[i]),
        };
        if finite(&map.delta, &map.gamma) {
            Ok(map)
        } else {
            Err(ModeError::Range)
        }
    }

    /// Instant in `[lo, hi]` of a step from `x` at which `test` stops holding,
    /// in balanced coordinates and to the resolution of the time.
    fn boundary(
        &self,
        x: &[f64; N],
        mut lo: f64,
        mut hi: f64,
        test: impl Fn(&[f64; N]) -> bool,
    ) -> f64 {
        loop {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                return hi;
            }
            if test(&self.short(mid).carry(x)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
    }

    /// First instant in `(0, within]` at which `weight . x(t) + offset` changes
    /// sign, starting from `state`. `None` means that it keeps its sign.
    ///
    /// Use it to end a mode at a diode or comparator event. An output that
    /// starts at zero has not crossed: it must first leave zero. The scan
    /// covers the interval in steps of a quarter of the inverse balanced norm
    /// and also follows an output that touches zero and returns inside a step.
    /// Two crossings inside one step are found when the slope changes sign once
    /// between them.
    pub fn crossing(
        &self,
        state: &[f64; N],
        weight: &[f64; N],
        offset: f64,
        within: Time,
    ) -> Result<Option<Time>, ModeError> {
        if !offset.is_finite() || !state.iter().chain(weight).all(|v| v.is_finite()) {
            return Err(ModeError::Input);
        }
        let total = step::interval(within).map_err(|_| ModeError::Interval)?;
        let count = (self.norm() * total / STEP_NORM).ceil().max(1.);
        if !count.is_finite() || count > MAX_SCAN {
            return Err(ModeError::Interval);
        }
        let h = total / count;
        let c: [f64; N] = std::array::from_fn(|i| weight[i] * self.scale[i]);
        let value = |x: &[f64; N]| dot(&c, x) + offset;
        let slope = |x: &[f64; N]| dot(&c, &sum(&apply(&self.a, x), &self.b));
        let map = self.short(h);
        let mut x: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let mut sign = value(&x);
        for k in 0..count as u64 {
            let next = map.carry(&x);
            if !next.iter().all(|v| v.is_finite()) {
                return Err(ModeError::Range);
            }
            if sign == 0. {
                // The output leaves zero with the sign of its slope.
                let start = slope(&x);
                sign = if start == 0. { value(&next) } else { start };
            }
            if sign != 0. {
                let side = sign.signum();
                let same = |x: &[f64; N]| side * value(x) > 0.;
                let begin = k as f64 * h;
                let (from, to) = (side * slope(&x), side * slope(&next));
                let turn = if from < 0. && to > 0. {
                    // A dip toward zero inside the step.
                    Some(self.boundary(&x, 0., h, |x| side * slope(x) < 0.))
                } else if value(&x) == 0. && from > 0. && !same(&next) {
                    // Leaves zero and returns within its first step.
                    Some(self.boundary(&x, 0., h, |x| side * slope(x) > 0.))
                } else {
                    None
                };
                if let Some(turn) = turn {
                    let inside = same(&self.short(turn).carry(&x));
                    if from < 0. && !inside {
                        return Ok(Some(Time::from_base(
                            begin + self.boundary(&x, 0., turn, same),
                        )));
                    }
                    if from > 0. && inside {
                        return Ok(Some(Time::from_base(
                            begin + self.boundary(&x, turn, h, same),
                        )));
                    }
                }
                if !same(&next) {
                    return Ok(Some(Time::from_base(
                        begin + self.boundary(&x, 0., h, same),
                    )));
                }
            }
            x = next;
        }
        Ok(None)
    }

    /// Integral of `(c . x(t) + d)^2` over `dt`, starting from `state`.
    ///
    /// With `c . x + d` equal to a branch current, the product with the branch
    /// resistance is the energy that the branch dissipates.
    pub fn square_integral(
        &self,
        state: &[f64; N],
        weight: &[f64; N],
        offset: f64,
        dt: Time,
    ) -> Result<f64, ModeError> {
        if !offset.is_finite() || !state.iter().chain(weight).all(|v| v.is_finite()) {
            return Err(ModeError::Input);
        }
        let (doublings, h) = self.resolve(dt)?;
        let start: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let c: [f64; N] = std::array::from_fn(|i| weight[i] * self.scale[i]);
        // Pieces [0, h], [h, 2h], [2h, 4h], ... each measured from its own start
        // state. A settled or nearly settled output then has no large terms to cancel.
        let mut total = 0.;
        let mut x = start;
        let mut map = self.short(h);
        for piece in 0..=doublings {
            let local = Self {
                b: sum(&apply(&self.a, &x), &self.b),
                ..*self
            };
            total += local.rest_integral(&c, dot(&c, &x) + offset, h, piece.saturating_sub(1));
            if piece > 0 {
                map = map.then(&map);
            }
            x = sum(&sum(&start, &map.gamma), &apply(&map.delta, &start));
        }
        if total.is_finite() {
            Ok(total)
        } else {
            Err(ModeError::Range)
        }
    }

    /// Integral of `(c . x(t) + d)^2` over `h * 2^doublings` from a zero state,
    /// in balanced coordinates.
    fn rest_integral(&self, c: &[f64; N], d: f64, h: f64, doublings: u32) -> f64 {
        // J(x) = x'Px + 2q'x + r over the base step, by five-point Gauss-Legendre.
        let root = 2. * (10_f64 / 7.).sqrt();
        let (near, far) = ((5. - root).sqrt() / 3., (5. + root).sqrt() / 3.);
        let tail = 13. * 70_f64.sqrt();
        let (heavy, light) = ((322. + tail) / 900., (322. - tail) / 900.);
        let mut p = [[0.; N]; N];
        let mut q = [0.; N];
        let mut r = 0.;
        for (node, gauss) in [
            (0., 128. / 225.),
            (-near, heavy),
            (near, heavy),
            (-far, light),
            (far, light),
        ] {
            let map = self.short(0.5 * h * (1. + node));
            let w = 0.5 * h * gauss;
            let row: [f64; N] =
                std::array::from_fn(|j| c[j] + (0..N).map(|i| c[i] * map.delta[i][j]).sum::<f64>());
            let constant = dot(c, &map.gamma) + d;
            for i in 0..N {
                for j in 0..N {
                    p[i][j] += w * row[i] * row[j];
                }
                q[i] += w * constant * row[i];
            }
            r += w * constant * constant;
        }
        // J over two steps is J at the start plus J at the midpoint state.
        let mut map = self.short(h);
        for _ in 0..doublings {
            let phi: Matrix<N> = std::array::from_fn(|i| {
                std::array::from_fn(|j| map.delta[i][j] + if i == j { 1. } else { 0. })
            });
            let transpose: Matrix<N> = std::array::from_fn(|i| std::array::from_fn(|j| phi[j][i]));
            let driven = sum(&apply(&p, &map.gamma), &q);
            r += r + dot(&map.gamma, &driven) + dot(&map.gamma, &q);
            q = sum(&q, &apply(&transpose, &driven));
            let moved = product(&transpose, &product(&p, &phi));
            for (line, extra) in p.iter_mut().zip(&moved) {
                *line = sum(line, extra);
            }
            map = map.then(&map);
        }
        r.max(0.)
    }
}

impl<const N: usize> StateMap<N> {
    /// End state without a range check.
    fn carry(&self, state: &[f64; N]) -> [f64; N] {
        sum(&sum(state, &self.gamma), &apply(&self.delta, state))
    }

    /// The map that applies `self` first and `next` second.
    pub fn then(&self, next: &Self) -> Self {
        let cross = product(&next.delta, &self.delta);
        Self {
            delta: std::array::from_fn(|i| {
                std::array::from_fn(|j| self.delta[i][j] + next.delta[i][j] + cross[i][j])
            }),
            gamma: sum(
                &sum(&self.gamma, &next.gamma),
                &apply(&next.delta, &self.gamma),
            ),
            noise: self.noise + next.noise,
        }
    }

    /// State at the end of the map for a given start.
    pub fn apply(&self, state: &[f64; N]) -> Result<[f64; N], ModeError> {
        if !state.iter().all(|v| v.is_finite()) {
            return Err(ModeError::Input);
        }
        let next = self.carry(state);
        if next.iter().all(|v| v.is_finite()) {
            Ok(next)
        } else {
            Err(ModeError::Range)
        }
    }

    /// Start state that the pattern reproduces under `periodicity`.
    ///
    /// A pattern with a conserved quantity, such as a lossless loop with no
    /// source, has no unique periodic state and returns [`ModeError::Singular`].
    /// So does a pattern whose slowest decay per period is below the rounding
    /// level, about 1e-15 times the duration over the fastest time constant.
    pub fn periodic_state(&self, periodicity: Periodicity) -> Result<[f64; N], ModeError> {
        // Full: -delta x = gamma. Half wave: (2I + delta) x = -gamma.
        let (shift, sign) = match periodicity {
            Periodicity::Full => (0., -1.),
            Periodicity::HalfWave => (2., 1.),
        };
        let mut m: Matrix<N> = std::array::from_fn(|i| {
            std::array::from_fn(|j| sign * self.delta[i][j] + if i == j { shift } else { 0. })
        });
        let mut rhs: [f64; N] = self.gamma.map(|v| -sign * v);
        let column = balance(&mut m);
        for (value, scale) in rhs.iter_mut().zip(&column) {
            *value /= scale;
        }
        let smallest = PIVOT_MARGIN * self.noise;
        let largest = m.iter().flatten().fold(0_f64, |a, v| a.max(v.abs()));
        for k in 0..N {
            let pivot = (k..N).fold(k, |best, i| {
                if m[i][k].abs() > m[best][k].abs() {
                    i
                } else {
                    best
                }
            });
            if m[pivot][k].is_nan() || m[pivot][k].abs() <= largest * smallest {
                return Err(ModeError::Singular);
            }
            m.swap(k, pivot);
            rhs.swap(k, pivot);
            let (upper, lower) = m.split_at_mut(k + 1);
            let lead = &upper[k];
            for (offset, line) in lower.iter_mut().enumerate() {
                let factor = line[k] / lead[k];
                for (value, above) in line.iter_mut().zip(lead).skip(k) {
                    *value -= factor * above;
                }
                rhs[k + 1 + offset] -= factor * rhs[k];
            }
        }
        for k in (0..N).rev() {
            let known: f64 = (k + 1..N).map(|j| m[k][j] * rhs[j]).sum();
            rhs[k] = (rhs[k] - known) / m[k][k];
        }
        let state: [f64; N] = std::array::from_fn(|i| rhs[i] * column[i]);
        if state.iter().all(|v| v.is_finite()) {
            Ok(state)
        } else {
            Err(ModeError::Range)
        }
    }
}
