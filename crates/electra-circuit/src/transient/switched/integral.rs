//! Charge, flux and energy of one mode without a time step.
//!
//! From a state with rate `r = A x + b` an output `c . x + d` moves by `c F(t) r`,
//! where `F(t)` is the integral of `exp(A s)` over `0..t`. The integrals of that
//! excursion and of its square are therefore `g . r` and `r' W r` with a vector
//! `g` and a matrix `W` that depend only on `c` and the span. One doubling takes
//! them from a span to twice the span, so a duration costs two matrix products
//! per doubling, however many pieces it is measured in.
use super::{LinearMode, Matrix, ModeError, TERMS, Time, apply, dot, product, sum};

/// Moments of the excursion of one output over a span, for a unit of each rate.
struct Moments<const N: usize> {
    span: f64,
    /// `c F(span)`: excursion at the end.
    end: [f64; N],
    /// Integral of `c F(t)`.
    area: [f64; N],
}

/// `v' m`.
fn left<const N: usize>(v: &[f64; N], m: &Matrix<N>) -> [f64; N] {
    let mut out = [0.; N];
    for (factor, row) in v.iter().zip(m) {
        for (value, entry) in out.iter_mut().zip(row) {
            *value += factor * entry;
        }
    }
    out
}

/// Taylor coefficients of `c F(s h) / h` in `s`: entry `k` belongs to `s^(k + 1)`.
fn series<const N: usize>(a: &Matrix<N>, c: &[f64; N], h: f64) -> [[f64; N]; TERMS as usize + 1] {
    let mut terms = [*c; TERMS as usize + 1];
    for k in 1..terms.len() {
        let factor = h / (k + 1) as f64;
        terms[k] = left(&terms[k - 1], a).map(|v| v * factor);
    }
    terms
}

impl<const N: usize> Moments<N> {
    /// Moments over a span whose norm is at most the step limit.
    fn short(terms: &[[f64; N]], h: f64) -> Self {
        let (mut end, mut area) = ([0.; N], [0.; N]);
        for (k, term) in terms.iter().enumerate().rev() {
            for ((end, area), v) in end.iter_mut().zip(&mut area).zip(term) {
                *end += v * h;
                *area += v * h * (h / (k + 2) as f64);
            }
        }
        Self { span: h, end, area }
    }

    /// Moments over twice the span, with `delta = exp(A span) - I`.
    fn double(&mut self, delta: &Matrix<N>) {
        let (end, area) = (left(&self.end, delta), left(&self.area, delta));
        for i in 0..N {
            self.area[i] = 2. * self.area[i] + self.span * self.end[i] + area[i];
            self.end[i] = 2. * self.end[i] + end[i];
        }
        self.span *= 2.;
    }
}

/// `W` over the base span, by five-point Gauss-Legendre.
fn square<const N: usize>(terms: &[[f64; N]], h: f64) -> Matrix<N> {
    let root = 2. * (10_f64 / 7.).sqrt();
    let (near, far) = ((5. - root).sqrt() / 3., (5. + root).sqrt() / 3.);
    let tail = 13. * 70_f64.sqrt();
    let (heavy, light) = ((322. + tail) / 900., (322. - tail) / 900.);
    let mut w = [[0.; N]; N];
    for (node, gauss) in [
        (0., 128. / 225.),
        (-near, heavy),
        (near, heavy),
        (-far, light),
        (far, light),
    ] {
        let s = 0.5 * (1. + node);
        let mut row = [0.; N];
        for term in terms.iter().rev() {
            for (value, v) in row.iter_mut().zip(term) {
                *value = (*value + v) * s;
            }
        }
        for (line, first) in w.iter_mut().zip(row) {
            for (value, second) in line.iter_mut().zip(row) {
                *value += (0.5 * h * gauss) * (first * h) * (second * h);
            }
        }
    }
    w
}

/// `W` over twice the span, with the moments and `delta` of the span.
fn double<const N: usize>(w: &mut Matrix<N>, moments: &Moments<N>, delta: &Matrix<N>) {
    // The second half starts from the excursion of the first:
    // c F(T + t) = c F(t) Phi + c F(T).
    let moved = product(w, delta);
    let half: Matrix<N> = std::array::from_fn(|i| std::array::from_fn(|j| w[i][j] + moved[i][j]));
    let turned: Matrix<N> = std::array::from_fn(|i| std::array::from_fn(|j| delta[j][i]));
    let rest = product(&turned, &half);
    let area = left(&moments.area, delta);
    let (g, u) = (sum(&moments.area, &area), &moments.end);
    for i in 0..N {
        for j in 0..N {
            w[i][j] +=
                half[i][j] + rest[i][j] + g[i] * u[j] + u[i] * g[j] + moments.span * u[i] * u[j];
        }
    }
}

impl<const N: usize> LinearMode<N> {
    /// Integral of `c . x(t) + d` over `dt`, starting from `state`: the charge of
    /// a current or the flux of a voltage.
    pub fn integral(
        &self,
        state: &[f64; N],
        weight: &[f64; N],
        offset: f64,
        dt: Time,
    ) -> Result<f64, ModeError> {
        self.accumulate::<false>(state, weight, offset, dt)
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
        self.accumulate::<true>(state, weight, offset, dt)
            .map(|total| total.max(0.))
    }

    fn accumulate<const SQUARE: bool>(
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
        let terms = series(&self.a, &c, h);
        let mut moments = Moments::short(&terms, h);
        let mut w = if SQUARE {
            square(&terms, h)
        } else {
            [[0.; N]; N]
        };
        let mut map = self.short(h);
        let (mut x, mut total) = (start, 0.);
        // Pieces [0, h], [h, 2h], [2h, 4h], ... each measured from its own start
        // state. An output that settles then has no large terms to cancel.
        for piece in 0..=doublings {
            if piece > 1 {
                if SQUARE {
                    double(&mut w, &moments, &map.delta);
                }
                moments.double(&map.delta);
                map = map.then(&map);
            }
            if piece > 0 {
                x = map.carry(&start);
            }
            let rate = sum(&apply(&self.a, &x), &self.b);
            let value = dot(&c, &x) + offset;
            let area = dot(&moments.area, &rate);
            total += if SQUARE {
                value * (value * moments.span + 2. * area) + dot(&rate, &apply(&w, &rate))
            } else {
                value * moments.span + area
            };
        }
        if total.is_finite() {
            Ok(total)
        } else {
            Err(ModeError::Range)
        }
    }
}
