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
/// Rounding level of a propagated output per state.
const NOISE: f64 = 128. * f64::EPSILON;
/// Growth of that level per scan step, for modes that keep their energy.
const DRIFT: f64 = 0.01;
/// Halvings of one scan step.
const SPLITS: u32 = 52;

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

/// Values of a polynomial on the unit interval in the Bernstein basis. The
/// polynomial stays between its smallest and largest coefficient.
type Bernstein = [f64; TERMS as usize + 1];

fn bernstein(terms: Bernstein) -> Bernstein {
    // b[i] = sum over j <= i of C(i, j) / C(n, j) a[j], by repeated sums.
    let n = TERMS as usize;
    let mut b = terms;
    let mut choose = 1.;
    for (j, value) in b.iter_mut().enumerate() {
        *value /= choose;
        choose *= (n - j) as f64 / (j + 1) as f64;
    }
    for j in 1..=n {
        for i in (j..=n).rev() {
            b[i] += b[i - 1];
        }
    }
    b
}

/// Root of the polynomial inside a bracket whose lower end has the sign `side`,
/// by Newton steps kept inside the bracket. A flat bracket returns its lower end.
fn root(terms: &Bernstein, side: f64, (mut low, mut high): (f64, f64)) -> f64 {
    let mut t = 0.5 * (low + high);
    for _ in 0..64 {
        let (mut value, mut slope) = (0., 0.);
        for term in terms.iter().rev() {
            slope = slope * t + value;
            value = value * t + term;
        }
        if side * value > 0. {
            low = t;
        } else {
            high = t;
        }
        let newton = t - value / slope;
        let next = if newton > low && newton < high {
            newton
        } else {
            0.5 * (low + high)
        };
        if (next - t).abs() <= f64::EPSILON * t || next <= low || next >= high {
            return next;
        }
        t = next;
    }
    t
}

/// Search for the first resolved sign change of an output.
#[derive(Default)]
struct Scan {
    /// Sign of the output since it left zero, or zero.
    side: f64,
    /// Magnitude below which the output counts as zero.
    floor: f64,
}

impl Scan {
    /// Bracket of the first sign change of `b` on `[from, from + size]`. Updates
    /// the side when the output leaves zero.
    fn first(&mut self, b: Bernstein, from: f64, size: f64, depth: u32) -> Option<(f64, f64)> {
        let low = b.iter().fold(f64::INFINITY, |a, v| a.min(*v));
        let high = b.iter().fold(f64::NEG_INFINITY, |a, v| a.max(*v));
        let (above, below) = (high > self.floor, low < -self.floor);
        if self.side == 0. {
            if !(above && below) {
                self.side = f64::from(u8::from(above)) - f64::from(u8::from(below));
                return None;
            }
        } else if !(if self.side > 0. { below } else { above }) {
            return None;
        }
        // Coefficients that only move toward the other side enclose one root.
        if self.side * b[0] > 0. && b.windows(2).all(|w| self.side * (w[1] - w[0]) <= 0.) {
            return Some((from, from + size));
        }
        // de Casteljau split at the midpoint.
        let (mut left, mut right) = (b, b);
        let n = b.len() - 1;
        for (j, value) in left.iter_mut().enumerate().skip(1) {
            for i in 0..=n - j {
                right[i] = 0.5 * (right[i] + right[i + 1]);
            }
            *value = right[0];
        }
        if depth == SPLITS {
            // The part is below the resolution of the time.
            return if self.side == 0. {
                self.side = b[n].signum();
                None
            } else {
                Some((from, from))
            };
        }
        let half = 0.5 * size;
        self.first(left, from, half, depth + 1)
            .or_else(|| self.first(right, from + half, half, depth + 1))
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

    /// First instant in `(0, within]` at which `weight . x(t) + offset` changes
    /// sign, starting from `state`. `None` means that no change is resolved.
    ///
    /// Use it to end a mode at a diode or comparator event. An output that
    /// starts at zero has not crossed: it must first leave zero. Values below
    /// the rounding level of the terms that add up in the output, about `1e-13` of
    /// their size, count as zero, so an output that rests on or settles to the level
    /// does not cross it. The level grows by a hundredth per scan step to cover
    /// drift in modes that keep their energy; a new call starts at zero again,
    /// so carry on from a returned event only when the modes in between damp.
    /// Within that resolution the first change is always
    /// found, however close the next one follows.
    ///
    /// The scan takes steps of a quarter of the inverse balanced norm and
    /// returns [`ModeError::Interval`] above `1e8` steps.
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
        if total == 0. {
            return Ok(None);
        }
        let h = total / count;
        let c: [f64; N] = std::array::from_fn(|i| weight[i] * self.scale[i]);
        let reach: f64 = c.iter().map(|v| v.abs()).sum();
        let map = self.short(h);
        let mut x: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let mut scan = Scan::default();
        for k in 0..count as u64 {
            let value = dot(&c, &x) + offset;
            let rate = sum(&apply(&self.a, &x), &self.b);
            let largest = |x: &[f64; N]| x.iter().fold(0_f64, |a, v| a.max(v.abs()));
            // |x(t) - x| <= t |Ax + b| (e^n - 1) / n with n = norm t <= 1/4.
            let travel = reach * largest(&rate) * h * 1.14;
            if !(value.is_finite() && travel.is_finite()) {
                return Err(ModeError::Range);
            }
            if scan.side == 0. || scan.side * value <= travel {
                // Largest terms that the step adds up in each state, seen by the output.
                let sums: f64 = (0..N)
                    .map(|i| {
                        let mixed: f64 = (0..N).map(|j| (map.delta[i][j] * x[j]).abs()).sum();
                        c[i].abs() * (x[i].abs() + mixed + map.gamma[i].abs())
                    })
                    .sum();
                scan.floor = NOISE * N as f64 * (sums + offset.abs()) * (1. + DRIFT * k as f64);
                // The output over this step as a polynomial of t / h.
                let mut terms = [0.; TERMS as usize + 1];
                terms[0] = value;
                let mut power = rate.map(|v| v * h);
                for (k, term) in terms.iter_mut().enumerate().skip(1) {
                    *term = dot(&c, &power);
                    let factor = h / (k + 1) as f64;
                    power = apply(&self.a, &power).map(|v| v * factor);
                }
                if let Some(bracket) = scan.first(bernstein(terms), 0., 1., 0) {
                    let instant = (k as f64 + root(&terms, scan.side, bracket)) * h;
                    return Ok(Some(Time::from_base(instant.clamp(0., total))));
                }
            }
            x = map.carry(&x);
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
    ///
    /// The test compares each pivot with an estimate of the rounding error, not
    /// with a bound. Close to that level, and most of all when the state scales
    /// span many decades, it can reject a solvable pattern or accept one that
    /// has no unique periodic state. To test a pattern that is that close, compose
    /// it again with each interval split into two unequal parts and compare the
    /// two periodic states. Applying the map to the result is not a test: the map
    /// carries the rounding error that produced the state.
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
