//! First sign change of a linear output during one mode.
use super::{
    Ladder, LinearMode, MAX_DOUBLINGS, Matrix, ModeError, STEP_NORM, TERMS, Time, apply, dot, step,
    sum,
};

use std::sync::OnceLock;

/// Halvings of one scan step.
const SPLITS: u32 = 52;
/// Growth of that level per scan step, for modes that keep their energy.
const DRIFT: f64 = 0.01;
/// Largest number of steps of a search in a passive network.
const MAX_STEPS: u64 = 10_000_000;
/// Rounding level of a propagated output per state.
pub(in crate::transient) const NOISE: f64 = 128. * f64::EPSILON;
/// Largest number of steps that a crossing scan may take.
const MAX_SCAN: f64 = 1e8;
/// Values of a polynomial on the unit interval in the Bernstein basis. The
/// polynomial stays between its smallest and largest coefficient.
type Bernstein = [f64; TERMS as usize + 1];

/// Binomial coefficients `C(TERMS, j)`.
const CHOOSE: Bernstein = {
    let n = TERMS as usize;
    let mut row = [1.; TERMS as usize + 1];
    let mut j = 0;
    while j < n {
        row[j + 1] = row[j] * ((n - j) as f64 / (j + 1) as f64);
        j += 1;
    }
    row
};

fn bernstein(terms: Bernstein) -> Bernstein {
    // b[i] = sum over j <= i of C(i, j) / C(n, j) a[j], by repeated sums.
    let mut b = terms;
    for (value, choose) in b.iter_mut().zip(CHOOSE) {
        *value /= choose;
    }
    for j in 1..b.len() {
        let mut below = b[j - 1];
        for value in &mut b[j..] {
            let old = *value;
            *value += below;
            below = old;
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

/// Quadratic storage of a passive network, `x' store x / 2`, in SI base units.
///
/// With constant sources the rate `r = dx/dt` obeys `dr/dt = A r`, and a passive
/// network cannot raise `r' store r`. That bounds how fast any output can move
/// from now on, whatever the time constants are.
#[derive(Clone, Debug)]
pub(in crate::transient) struct Metric<const N: usize> {
    pub(in crate::transient) store: Matrix<N>,
    pub(in crate::transient) inverse: Matrix<N>,
}

/// An output, its state and their rates at one instant of a search.
struct Here<const N: usize> {
    side: f64,
    floor: f64,
    value: f64,
    slope: f64,
    state: [f64; N],
    rate: [f64; N],
    /// Storage norm of the second derivative of the state.
    pace: f64,
    /// Time up to the end of the search.
    left: f64,
}

/// What a search needs to know about an output of one mode, whatever the state is.
#[derive(Clone, Debug)]
pub(in crate::transient) struct Probe<const N: usize> {
    /// Weights, and the sizes of the terms behind them, in balanced coordinates.
    weight: [f64; N],
    reach: [f64; N],
    offset: f64,
    size: f64,
    /// `|weight . v| <= gain |v|` in the norm of the storage.
    gain: f64,
    /// Scales of the states that act on the output, see [`LinearMode::acting`], and
    /// whether those are all states.
    acting: [f64; N],
    whole: bool,
    /// How the output depends on the state after each step of the flow, in groups of
    /// levels that are made when they are first needed.
    rows: [OnceLock<Box<[Row<N>; GROUP]>>; MAX_DOUBLINGS as usize / GROUP],
}
/// Start of an interval in balanced coordinates, shared by the searches of all outputs.
pub(in crate::transient) struct Departure<const N: usize> {
    state: [f64; N],
    rate: [f64; N],
    bend: [f64; N],
    /// Storage norms of the rate and of its derivative.
    speed: f64,
    pace: f64,
}
/// Levels that are prepared together.
const GROUP: usize = 4;

#[derive(Clone, Debug)]
struct Row<const N: usize> {
    /// `weight . (map - I)` and its constant part.
    change: ([f64; N], f64),
    /// Gain of `weight . map` in the norm of the storage. It falls as fast parts settle.
    gain: f64,
}

impl<const N: usize> Probe<N> {
    fn row(&self, ladder: &Ladder<'_, N>, metric: &Metric<N>, level: usize) -> &Row<N> {
        let group = level / GROUP;
        let rows = self.rows[group].get_or_init(|| {
            Box::new(std::array::from_fn(|k| {
                let map = ladder.map(group * GROUP + k);
                let c = &self.weight;
                let mut change = [0.; N];
                for (c, line) in c.iter().zip(&map.delta) {
                    for (total, value) in change.iter_mut().zip(line) {
                        *total += c * value;
                    }
                }
                let scale = ladder.scale();
                let weight = std::array::from_fn(|j| (c[j] + change[j]) / scale[j]);
                Row {
                    gain: quadratic(&metric.inverse, &weight),
                    change: (change, dot(c, &map.gamma)),
                }
            }))
        });
        &rows[level % GROUP]
    }

    /// Raise `level` as long as the output surely stays on its side up to that step
    /// of the ladder. It does so up to the first one.
    ///
    /// After the time `t` of a step the output is `weight . map` applied to what the
    /// state does from now on, so its second derivative stays below the gain of that
    /// row times the present `pace`. The value and the slope at `t` are exact.
    fn leap(
        &self,
        ladder: &Ladder<'_, N>,
        metric: &Metric<N>,
        mut level: usize,
        here: &Here<N>,
    ) -> usize {
        while here.side != 0. && level < ladder.doublings {
            let span = (1_u64 << level) as f64 * ladder.h;
            if span >= here.left {
                break;
            }
            let row = self.row(ladder, metric, level);
            let start = here.side * (here.value + dot(&row.change.0, &here.state) + row.change.1);
            let slope = here.side * (here.slope + dot(&row.change.0, &here.rate));
            let least = start.min(start + slope * span) - 0.5 * row.gain * here.pace * span * span;
            // Not a number stops here as well.
            if least.partial_cmp(&-here.floor).is_none_or(|o| o.is_lt()) {
                break;
            }
            level += 1;
        }
        level
    }
}

/// Largest `k` with `2^k <= ratio`, for a ratio of at least one.
pub(super) fn exponent(ratio: f64) -> usize {
    (ratio.to_bits() >> 52) as usize - 1023
}

fn quadratic<const N: usize>(m: &Matrix<N>, x: &[f64; N]) -> f64 {
    dot(x, &apply(m, x)).max(0.).sqrt()
}

impl<const N: usize> LinearMode<N> {
    /// Scales of the states that act on the output `weight . x`, directly or through
    /// others, and zero for the rest. The output stays the same without the others,
    /// and the network is just as passive from the state that is left.
    ///
    /// Each of `bonds` weighs states whose sum cannot change. The state must keep to
    /// it, so states then stay together with all that shares an equation, stored
    /// energy or a bond with them.
    fn acting(&self, weight: &[f64; N], metric: &Metric<N>, bonds: &[([f64; N], f64)]) -> [f64; N] {
        let mut scale: [f64; N] =
            std::array::from_fn(|i| if weight[i] == 0. { 0. } else { self.scale[i] });
        let tied = |i: usize, j: usize| {
            self.a[j][i] != 0.
                || metric.store[i][j] != 0.
                || bonds.iter().any(|(w, _)| w[i] != 0. && w[j] != 0.)
        };
        for _ in 1..N {
            for i in 0..N {
                if scale[i] != 0. {
                    for (j, (value, own)) in scale.iter_mut().zip(self.scale).enumerate() {
                        if self.a[i][j] != 0. || (!bonds.is_empty() && tied(i, j)) {
                            *value = own;
                        }
                    }
                }
            }
        }
        scale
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

    /// Sizes of the terms that add up in each state on the way through `within`.
    /// A state that swings out and returns to zero keeps the size of its swing.
    pub(in crate::transient) fn terms(
        &self,
        ladder: &Ladder<'_, N>,
        state: &[f64; N],
        within: Time,
    ) -> [f64; N] {
        let x: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let mut terms = x.map(f64::abs);
        let mut span = ladder.h;
        // The change over a short span grows in proportion to it.
        let more = if ladder.doublings == 0 {
            (within.into_base() / span).max(1.)
        } else {
            1.
        };
        for level in 0..=ladder.doublings {
            let map = ladder.map(level);
            for (i, term) in terms.iter_mut().enumerate() {
                let mixed: f64 = (0..N).map(|j| (map.delta[i][j] * x[j]).abs()).sum();
                *term = term.max(x[i].abs() + more * (mixed + map.gamma[i].abs()));
            }
            span *= 2.;
            if span > within.into_base() {
                break;
            }
        }
        std::array::from_fn(|i| terms[i] * self.scale[i])
    }

    /// Prepare the search for crossings of `weight . x + offset`. `size` holds the
    /// sizes of the terms behind `weight` and `offset`. `bonds` are the balances of
    /// inductor currents that bind the state.
    pub(in crate::transient) fn probe(
        &self,
        metric: &Metric<N>,
        (weight, offset): (&[f64; N], f64),
        size: &([f64; N], f64),
        bonds: &[([f64; N], f64)],
    ) -> Probe<N> {
        let c = std::array::from_fn(|i| weight[i] * self.scale[i]);
        let acting = self.acting(&c, metric, bonds);
        Probe {
            weight: c,
            reach: std::array::from_fn(|i| size.0[i] * self.scale[i]),
            offset,
            size: size.1,
            gain: quadratic(&metric.inverse, weight),
            acting,
            whole: acting == self.scale,
            rows: std::array::from_fn(|_| OnceLock::new()),
        }
    }

    /// Prepare the searches that start from `state`.
    pub(in crate::transient) fn depart(
        &self,
        metric: &Metric<N>,
        state: &[f64; N],
    ) -> Departure<N> {
        let state = std::array::from_fn(|i| state[i] / self.scale[i]);
        let rate = sum(&apply(&self.a, &state), &self.b);
        let bend = apply(&self.a, &rate);
        let norm = |v: &[f64; N]| {
            quadratic(
                &metric.store,
                &std::array::from_fn(|i| v[i] * self.scale[i]),
            )
        };
        Departure {
            state,
            rate,
            bend,
            speed: norm(&rate),
            pace: norm(&bend),
        }
    }

    /// Whether the output surely stays on its `side` for the whole of `within`, from the
    /// same bounds as [`Self::passive_crossing`]. No is not certain.
    pub(in crate::transient) fn stays(
        from: &Departure<N>,
        probe: &Probe<N>,
        side: f64,
        within: Time,
    ) -> bool {
        let room = side * (dot(&probe.weight, &from.state) + probe.offset);
        let slope = side * dot(&probe.weight, &from.rate);
        let time = within.into_base();
        let bent = slope * time - 0.5 * probe.gain * from.pace * time * time;
        room > 0. && room + bent.min(0.).max(-probe.gain * from.speed * time) > 0.
    }

    /// [`Self::crossing`] for a passive network. The storage bounds the output
    /// over any step, so the search passes over stretches in which the output
    /// cannot reach the level, also when a much faster part has settled.
    ///
    /// `side` is the sign that the output has before the start, or zero if it is not
    /// known. An output that starts on the other side then crosses at once, so a
    /// violated condition is never taken for its normal state. Returns the crossing and
    /// the side on which the output was last, up to there.
    pub(in crate::transient) fn passive_crossing(
        &self,
        ladder: &Ladder<'_, N>,
        metric: &Metric<N>,
        from: &Departure<N>,
        probe: &Probe<N>,
        side: f64,
        within: Time,
    ) -> Result<(Option<Time>, f64), ModeError> {
        let (total, h) = (within.into_base(), ladder.h);
        if total <= 0. || h == 0. {
            return Ok((None, side));
        }
        let &Probe {
            weight: c,
            reach,
            offset,
            size,
            gain,
            acting,
            whole,
            ..
        } = probe;
        let norm =
            |v: &[f64; N]| quadratic(&metric.store, &std::array::from_fn(|i| v[i] * acting[i]));
        let mut x = from.state;
        let mut before = x;
        let mut peak = [0_f64; N];
        let mut scan = Scan { side, floor: 0. };
        let (mut at, mut checked) = (0_u64, false);
        for count in 0..MAX_STEPS {
            let now = at as f64 * h;
            if now >= total {
                return Ok((None, scan.side));
            }
            let value = dot(&c, &x) + offset;
            let (rate, bend) = if count == 0 {
                (from.rate, from.bend)
            } else {
                let rate = sum(&apply(&self.a, &x), &self.b);
                (rate, apply(&self.a, &rate))
            };
            let (speed, pace) = if count == 0 && whole {
                (from.speed, from.pace)
            } else {
                (norm(&rate), norm(&bend))
            };
            let (speed, turn) = (gain * speed, gain * pace);
            if !(value.is_finite() && speed.is_finite()) {
                return Err(ModeError::Range);
            }
            let map = ladder.map(0);
            let sums: f64 = (0..N)
                .map(|i| {
                    let mixed: f64 = (0..N).map(|j| (map.delta[i][j] * x[j]).abs()).sum();
                    reach[i] * x[i].abs().max(before[i].abs())
                        + c[i].abs() * (mixed + map.gamma[i].abs())
                })
                .sum();
            // Rounding errors of the steps add up like a random walk, because a passive
            // network amplifies none of them. A level that grew with every step could
            // stay ahead of an output that has crossed.
            let drift = 1. + DRIFT * (count as f64).sqrt();
            // A state that has decayed keeps the rounding of its swing.
            let mut swing = size;
            for i in 0..N {
                peak[i] = peak[i].max(x[i].abs());
                swing += reach[i] * peak[i];
            }
            let level = (NOISE * (sums + size) * drift).max(f64::EPSILON * swing);
            scan.floor = N as f64 * level;
            // Time for which the output surely stays on its side, or at zero.
            let room = if scan.side == 0. {
                scan.floor - value.abs()
            } else {
                scan.side * value + scan.floor
            };
            let mut safe = if speed == 0. && room >= 0. {
                f64::INFINITY
            } else {
                room / speed
            };
            if scan.side != 0. && room > 0. && turn.is_finite() {
                // side y(t) >= side y + side y' t - turn t^2 / 2.
                let slope = scan.side * dot(&c, &rate);
                let root = (slope * slope + 2. * turn * room).sqrt();
                let reach = if slope > 0. {
                    (slope + root) / turn
                } else {
                    2. * room / (root - slope)
                };
                safe = safe.max(reach);
            }
            if now + safe >= total {
                return Ok((None, scan.side));
            }
            before = x;
            let here = |scan: &Scan| Here {
                side: scan.side,
                floor: scan.floor,
                value,
                slope: dot(&c, &rate),
                state: x,
                rate,
                pace,
                left: total - now,
            };
            if safe >= h && room > 0. {
                let k = exponent(safe / h).min(ladder.doublings);
                let k = probe.leap(ladder, metric, k, &here(&scan));
                x = ladder.map(k).carry(&x);
                at += 1 << k;
                continue;
            }
            // An output that the moving states do not reach never moves, so its first
            // `N` derivatives are zero. Likewise, if every acting state is already at
            // equilibrium (Ax + b = 0 within arithmetic rounding), the output stays put.
            if !checked && scan.side * value >= -scan.floor {
                let mut slope = rate;
                let still = (0..N).all(|_| {
                    let zero = dot(&c, &slope) == 0.;
                    slope = apply(&self.a, &slope);
                    zero
                });
                let equilibrium = (0..N).all(|i| {
                    if acting[i] == 0. {
                        return true;
                    }
                    let terms: f64 =
                        (0..N).map(|j| (self.a[i][j] * x[j]).abs()).sum::<f64>() + self.b[i].abs();
                    rate[i].abs() <= NOISE * terms
                });
                if still || equilibrium {
                    return Ok((None, scan.side));
                }
            }
            checked = true;
            // The output over the base step as a polynomial of t / h.
            let mut terms = [0.; TERMS as usize + 1];
            terms[0] = value;
            let mut power = rate.map(|v| v * h);
            for (k, term) in terms.iter_mut().enumerate().skip(1) {
                *term = dot(&c, &power);
                let factor = h / (k + 1) as f64;
                power = apply(&self.a, &power).map(|v| v * factor);
            }
            if let Some(bracket) = scan.first(bernstein(terms), 0., 1., 0) {
                let instant = (at as f64 + root(&terms, scan.side, bracket)) * h;
                let time = Time::from_base(instant.max(0.));
                return Ok(((instant <= total).then_some(time), scan.side));
            }
            let k = probe.leap(ladder, metric, 0, &here(&scan));
            x = ladder.map(k).carry(&x);
            at += 1 << k;
        }
        Err(ModeError::Interval)
    }
}
