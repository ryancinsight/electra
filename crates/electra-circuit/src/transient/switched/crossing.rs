//! First sign change of a linear output during one mode.
use super::{
    LinearMode, Matrix, ModeError, STEP_NORM, StateMap, TERMS, Time, apply, dot, step, sum,
};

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

/// Exact maps of one mode over `h`, `2 h`, `4 h`, ... up to a span, in balanced
/// coordinates. A map is made when it is first needed.
#[derive(Clone, Debug)]
pub(in crate::transient) struct Ladder<const N: usize> {
    h: f64,
    doublings: usize,
    maps: Vec<StateMap<N>>,
}

impl<const N: usize> Ladder<N> {
    fn map(&mut self, level: usize) -> &StateMap<N> {
        while self.maps.len() <= level {
            let last = &self.maps[self.maps.len() - 1];
            self.maps.push(last.then(last));
        }
        &self.maps[level]
    }
}

/// Largest `k` with `2^k <= ratio`, for a ratio of at least one.
fn exponent(ratio: f64) -> usize {
    (ratio.to_bits() >> 52) as usize - 1023
}

fn quadratic<const N: usize>(m: &Matrix<N>, x: &[f64; N]) -> f64 {
    dot(x, &apply(m, x)).max(0.).sqrt()
}

impl<const N: usize> LinearMode<N> {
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

    /// Maps that resolve every time constant of the mode, up to the span `total`.
    /// `storage` is any earlier ladder, whose memory is used again.
    pub(in crate::transient) fn ladder(
        &self,
        total: Time,
        storage: Option<Ladder<N>>,
    ) -> Result<Ladder<N>, ModeError> {
        let (doublings, h) = self.resolve(total)?;
        let mut maps = storage.map_or_else(Vec::new, |ladder| ladder.maps);
        maps.clear();
        maps.push(self.short(h));
        Ok(Ladder {
            h,
            doublings: doublings as usize,
            maps,
        })
    }

    /// [`Self::over`] for the whole span `total` that the ladder was made for.
    pub(in crate::transient) fn whole(
        &self,
        ladder: &mut Ladder<N>,
        total: Time,
    ) -> Result<StateMap<N>, ModeError> {
        self.unbalanced(ladder.map(ladder.doublings), total)
    }

    /// Sizes of the terms that add up in each state on the way through `within`.
    /// A state that swings out and returns to zero keeps the size of its swing.
    pub(in crate::transient) fn terms(
        &self,
        ladder: &mut Ladder<N>,
        state: &[f64; N],
        within: Time,
    ) -> [f64; N] {
        let x: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let mut terms = x.map(f64::abs);
        let mut span = ladder.h;
        for level in 0..=ladder.doublings {
            let map = ladder.map(level);
            for (i, term) in terms.iter_mut().enumerate() {
                let mixed: f64 = (0..N).map(|j| (map.delta[i][j] * x[j]).abs()).sum();
                *term = term.max(x[i].abs() + mixed + map.gamma[i].abs());
            }
            span *= 2.;
            if span > within.into_base() {
                break;
            }
        }
        std::array::from_fn(|i| terms[i] * self.scale[i])
    }

    /// [`Self::crossing`] for a passive network. The storage bounds the output
    /// over any step, so the search passes over stretches in which the output
    /// cannot reach the level, also when a much faster part has settled.
    ///
    /// `side` is the sign that the output has before the start, or zero if it is not
    /// known. An output that starts on the other side then crosses at once, so a
    /// violated condition is never taken for its normal state. `size` holds the
    /// sizes of the terms behind `weight` and `offset`. Returns the crossing and the
    /// side on which the output was last, up to there.
    #[allow(clippy::too_many_arguments)]
    pub(in crate::transient) fn passive_crossing(
        &self,
        ladder: &mut Ladder<N>,
        metric: &Metric<N>,
        state: &[f64; N],
        (weight, offset): (&[f64; N], f64),
        size: &([f64; N], f64),
        side: f64,
        within: Time,
    ) -> Result<(Option<Time>, f64), ModeError> {
        let (total, h) = (within.into_base(), ladder.h);
        if total <= 0. || h == 0. {
            return Ok((None, side));
        }
        let c: [f64; N] = std::array::from_fn(|i| weight[i] * self.scale[i]);
        let reach: [f64; N] = std::array::from_fn(|i| size.0[i] * self.scale[i]);
        // |weight . v| <= gain |v| in the norm of the storage.
        let gain = quadratic(&metric.inverse, weight);
        let norm = |v: &[f64; N]| {
            quadratic(
                &metric.store,
                &std::array::from_fn(|i| v[i] * self.scale[i]),
            )
        };
        let mut x: [f64; N] = std::array::from_fn(|i| state[i] / self.scale[i]);
        let mut before = x;
        let mut scan = Scan { side, floor: 0. };
        let (mut at, mut checked) = (0_u64, false);
        for count in 0..MAX_STEPS {
            let now = at as f64 * h;
            if now >= total {
                return Ok((None, scan.side));
            }
            let value = dot(&c, &x) + offset;
            let rate = sum(&apply(&self.a, &x), &self.b);
            let bend = apply(&self.a, &rate);
            let (speed, turn) = (gain * norm(&rate), gain * norm(&bend));
            if !(value.is_finite() && speed.is_finite()) {
                return Err(ModeError::Range);
            }
            let map = &ladder.maps[0];
            let sums: f64 = (0..N)
                .map(|i| {
                    let mixed: f64 = (0..N).map(|j| (map.delta[i][j] * x[j]).abs()).sum();
                    reach[i] * x[i].abs().max(before[i].abs())
                        + c[i].abs() * (mixed + map.gamma[i].abs())
                })
                .sum();
            scan.floor = NOISE * N as f64 * (sums + size.1) * (1. + DRIFT * count as f64);
            // Time for which the output surely stays on its side, or at zero.
            let room = if scan.side == 0. {
                scan.floor - value.abs()
            } else {
                scan.side * value + scan.floor
            };
            let mut safe = if speed == 0. {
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
            if safe >= h && room > 0. {
                let k = exponent(safe / h).min(ladder.doublings);
                x = ladder.map(k).carry(&x);
                at += 1 << k;
                continue;
            }
            // An output that the moving states do not reach never moves, so its first
            // `N` derivatives are zero. No bound sees that when it rests on the level.
            if !checked && scan.side * value >= 0. {
                let mut slope = rate;
                let still = (0..N).all(|_| {
                    let zero = dot(&c, &slope) == 0.;
                    slope = apply(&self.a, &slope);
                    zero
                });
                if still {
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
            x = ladder.maps[0].carry(&x);
            at += 1;
        }
        Err(ModeError::Interval)
    }
}
