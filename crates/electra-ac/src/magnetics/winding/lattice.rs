//! Field between round wires in regular layers.
//!
//! Every layer is a row of equal wires with the pitch `s` along the window, and
//! the mirror images in the core continue the row without end. Around each wire
//! the vector potential outside the metal is a series of multipoles. A wire of
//! order `n` answers the regular part of the field with `-chi_n` times it, where
//! `chi_n` follows from the Bessel functions of the wire alone. The other wires
//! enter through sums over the rows, which do not depend on frequency:
//!
//! ```text
//! d_n + chi_n (e_n + sum over n' and all other wires of T d) = 0
//! ```
//!
//! Lengths are in units of the wire radius and potentials in units of `mu0 I`.
use super::WindingError;
use crate::Complex64;
use std::f64::consts::{PI, TAU};

/// Coefficients that couple the multipoles of one row to the field of another, by
/// source order and then by field order.
type Table<const N: usize> = [[f64; N]; N];

/// Field or multipoles of one row, with split components for vector instructions.
#[derive(Clone, Copy)]
struct Row<const N: usize> {
    re: [f64; N],
    im: [f64; N],
}
impl<const N: usize> Row<N> {
    const ZERO: Self = Self {
        re: [0.; N],
        im: [0.; N],
    };

    fn get(&self, n: usize) -> Complex64 {
        Complex64::new(self.re[n], self.im[n])
    }

    /// Add the field of the multipoles `row` with the given signs of odd orders.
    fn add(&mut self, table: &Table<N>, row: &Self, sign: f64) {
        for (k, column) in table.iter().enumerate() {
            // Index zero holds the first order.
            let sign = if k.is_multiple_of(2) { sign } else { 1. };
            let (re, im) = (row.re[k] * sign, row.im[k] * sign);
            for (value, t) in self.re.iter_mut().zip(column) {
                *value += t * re;
            }
            for (value, t) in self.im.iter_mut().zip(column) {
                *value += t * im;
            }
        }
    }
}

/// Row sums and excitation of a winding for one ampere per wire.
#[derive(Clone, Debug)]
pub(super) struct Lattice<const N: usize> {
    /// Field of the other wires of the same row, by field order.
    own: Table<N>,
    /// Field of a row at one, two, ... layer pitches below. A row above has the
    /// opposite sign where the sum of the orders is odd.
    below: Vec<Table<N>>,
    /// Field of all currents at the wires of each layer.
    source: Vec<[f64; N]>,
    /// Inductance of the winding space without eddy currents outside the wires.
    space: f64,
}

/// Sum of `j^-m` over the positive integers for even `m`.
fn zeta(m: i32) -> f64 {
    match m {
        2 => PI * PI / 6.,
        4 => PI.powi(4) / 90.,
        6 => PI.powi(6) / 945.,
        8 => PI.powi(8) / 9450.,
        // Forty terms leave less than 40^-9.
        _ => (1..=40).rev().map(|j| f64::from(j).powi(-m)).sum(),
    }
}

/// Sum of `(w + i (j + shift) s)^-m` over the wires `j` of an endless row at the distance
/// `w > 0`, without the uniform part `pi / s` that remains far away for `m = 1`. The shift
/// is zero, or one half for a staggered row.
fn row_sum(m: usize, w: f64, s: f64, staggered: bool) -> f64 {
    let order = m as i32;
    if w > 0.5 * s {
        // Poisson summation: q^m / (m-1)! times the sum of l^(m-1) exp(-q l w).
        let q = TAU / s;
        let decay = (-q * w).exp();
        let decay = if staggered { -decay } else { decay };
        let (mut total, mut power) = (0., 1.);
        for l in 1_u32.. {
            power *= decay;
            let term = f64::from(l).powi(order - 1) * power;
            total += term;
            if term.abs() <= 1e-18 * total.abs() && f64::from(l) * q * w > m as f64 {
                break;
            }
        }
        return (1..m).fold(q * total, |value, i| value * q / i as f64);
    }
    // The nearest wires one by one, and the rest by the Euler-Maclaurin formula with the
    // Bernoulli numbers up to B10.
    let near = 12;
    let shift = if staggered { 0.5 } else { 0. };
    let term = |j: f64| {
        (Complex64::from(1.) / Complex64::new(w, j * s))
            .powi(order)
            .re
            * 2.
    };
    let mut total: f64 = (0..near).map(|j| term(f64::from(j) + shift)).sum();
    if !staggered {
        total -= w.powi(-order);
    }
    let from = f64::from(near) + shift;
    let edge = Complex64::from(1.) / Complex64::new(w, from * s);
    let integral = if m == 1 {
        // Both halves of the row, less the uniform part.
        -2. / s * (from * s / w).atan()
    } else {
        // Integral of z^-m dj with dz = i s dj.
        let z = edge.powi(order - 1);
        2. * z.im / (s * f64::from(order - 1))
    };
    let mut correction = 0.;
    // Odd derivatives of z^-m: -m (m+1) ... (i s)^n z^(-m-n).
    let ratio = edge * Complex64::new(0., s);
    let (mut derivative, mut rank) = (-(edge.powi(order) * ratio) * m as f64, m as f64);
    for factor in [
        1. / 12.,
        -1. / 720.,
        1. / 30240.,
        -1. / 1_209_600.,
        1. / 47_900_160.,
    ] {
        correction += 2. * derivative.re * factor;
        derivative = derivative * ratio * ratio * ((rank + 1.) * (rank + 2.));
        rank += 2.;
    }
    total + integral + 0.5 * term(from) - correction
}

/// `C(n + k - 1, n)` with the sign of the derivative of order `n` of `u^-k`.
fn binomial(n: usize, k: usize) -> f64 {
    let value: f64 = (1..=n).map(|i| (k - 1 + i) as f64 / i as f64).product();
    if n.is_multiple_of(2) { value } else { -value }
}

impl<const N: usize> Lattice<N> {
    /// `layers` rows with the turn pitch `s` and the layer pitch `h`. Staggered rows
    /// shift by half a turn pitch from one layer to the next.
    pub(super) fn new(layers: usize, s: f64, h: f64, staggered: bool) -> Self {
        // (i j s)^-(n + k) summed over the wires of the row, zero for odd orders.
        let own = std::array::from_fn(|n| {
            std::array::from_fn(|k| {
                let (n, k) = (n + 1, k + 1);
                if (n + k) % 2 == 1 {
                    return 0.;
                }
                let order = (n + k) as i32;
                let turn = if (n + k) % 4 == 0 { 2. } else { -2. };
                binomial(n, k) * turn * zeta(order) * s.powi(-order)
            })
        });
        let count = layers as f64;
        let mut lattice = Self {
            own,
            below: Vec::new(),
            source: vec![[0.; N]; layers],
            space: h / s * count * (count * count / 3. + 1. / 6.) - count / TAU * (TAU / s).ln(),
        };
        for (m, source) in lattice.source.iter_mut().enumerate() {
            // Uniform field of the currents below, half of the own row included.
            source[0] = -(m as f64 + 0.5) / s;
            for (n, value) in (1..=N).zip(source.iter_mut()).skip(1).step_by(2) {
                let sign = if n % 4 == 0 { 1. } else { -1. };
                *value = sign / PI / n as f64 * zeta(n as i32) * s.powi(-(n as i32));
            }
        }
        let mut quiet = false;
        let mut below_done = false;
        for distance in 1..layers {
            let w = distance as f64 * h;
            let shifted = staggered && distance % 2 == 1;
            let orders = if below_done { N } else { 2 * N };
            let sums: Vec<f64> = (1..=orders).map(|m| row_sum(m, w, s, shifted)).collect();
            if !below_done {
                let table: Table<N> = std::array::from_fn(|k| {
                    std::array::from_fn(|n| binomial(n + 1, k + 1) * sums[n + k + 1])
                });
                // The next layer but one of a staggered winding is closer than the next.
                let table_small = table.iter().flatten().all(|v| v.abs() < 1e-16);
                if table_small && (quiet || !staggered) {
                    below_done = true;
                } else {
                    quiet = table_small;
                    lattice.below.push(table);
                }
            }
            let pairs = (layers - distance) as f64;
            let decay = -TAU * w / s;
            let logarithm = if shifted {
                decay.exp().ln_1p()
            } else {
                (-decay.exp_m1()).ln()
            };
            let space_term = pairs / PI * logarithm;
            let source_small = sums[..N].iter().all(|v| v.abs() < 1e-16);
            let space_small = space_term.abs() < 1e-16;
            if below_done && source_small && space_small {
                break;
            }
            // Current of a row below: -ln(u) / (2 pi) over its wires.
            for m in 0..layers {
                for n in 1..=N {
                    let value = sums[n - 1] / (TAU * n as f64);
                    let from_below = if n % 2 == 0 { value } else { -value };
                    if m >= distance {
                        lattice.source[m][n - 1] += from_below;
                    }
                    if m + distance < layers {
                        lattice.source[m][n - 1] += value;
                    }
                }
            }
            lattice.space -= space_term;
        }
        lattice
    }

    /// Whether all precomputed lattice coefficients and free-space inductance are finite.
    pub(super) fn is_finite(&self) -> bool {
        self.space.is_finite()
            && self.own.iter().flatten().all(|v| v.is_finite())
            && self.source.iter().flatten().all(|v| v.is_finite())
            && self
                .below
                .iter()
                .flat_map(|t| t.iter().flatten())
                .all(|v| v.is_finite())
    }

    /// Complex inductance of the winding space over `mu0` and unit length of one
    /// wire column. `response` holds `chi_n`. Its imaginary part is the loss that
    /// the wires take from each other's field.
    pub(super) fn space(&self, response: &[Complex64; N]) -> Result<Complex64, WindingError> {
        let factor = self.factor(response);
        let mut field = vec![Row::<N>::ZERO; self.source.len()];
        // Each layer in turn answers the present field of the others. The coupling
        // decays like exp(-2 pi h / s), so a few sweeps settle a usual winding.
        for _ in 0..1000 {
            let (mut change, mut size) = (0., 0.);
            // Energy of each layer in the field of those above, before their update.
            let mut lag = Complex64::default();
            for m in 0..field.len() {
                let mut below = Row::ZERO;
                for (i, table) in self.below.iter().enumerate().take(m) {
                    below.add(table, &field[m - i - 1], 1.);
                }
                let above = self.above(&field, m);
                let incident = std::array::from_fn(|n| below.get(n) + above[n] + self.source[m][n]);
                let next = answer(&factor, response, incident);
                for (n, new) in next.into_iter().enumerate() {
                    let step = new - field[m].get(n);
                    change += step.re * step.re + step.im * step.im;
                    size += new.re * new.re + new.im * new.im;
                    lag += new * above[n] * (n + 1) as f64;
                    (field[m].re[n], field[m].im[n]) = (new.re, new.im);
                }
            }
            // The energy is stationary at the solution. With the residual of the last
            // sweep its relative error is the square of a change of 3e-8.
            if change <= 1e-15 * size || self.below.is_empty() {
                let mut energy = -lag;
                for (m, source) in self.source.iter().enumerate() {
                    let above = self.above(&field, m);
                    for (n, (e, above)) in source.iter().zip(above).enumerate() {
                        energy += field[m].get(n) * (above + *e) * (n + 1) as f64;
                    }
                }
                return Ok(energy * TAU + self.space);
            }
        }
        Err(WindingError::Convergence)
    }

    /// Field at layer `m` from the multipoles of the layers above it.
    fn above(&self, field: &[Row<N>], m: usize) -> [Complex64; N] {
        let mut sum = Row::ZERO;
        for (table, row) in self.below.iter().zip(&field[m + 1..]) {
            sum.add(table, row, -1.);
        }
        // Terms of a row above change sign with the sum of both orders.
        std::array::from_fn(|n| {
            let value = sum.get(n);
            if n.is_multiple_of(2) { -value } else { value }
        })
    }

    /// Triangular factors of `1 + chi T` for the wires of one row, without pivoting:
    /// the loss of the wires keeps every pivot away from zero.
    fn factor(&self, response: &[Complex64; N]) -> [[Complex64; N]; N] {
        let mut a: [[Complex64; N]; N] = std::array::from_fn(|n| {
            std::array::from_fn(|k| response[n] * self.own[n][k] + if n == k { 1. } else { 0. })
        });
        for pivot in 0..N {
            let inverse = Complex64::from(1.) / a[pivot][pivot];
            // Orders of different parity do not couple within a row.
            for n in (pivot + 2..N).step_by(2) {
                let scale = a[n][pivot] * inverse;
                a[n][pivot] = scale;
                for k in (pivot + 2..N).step_by(2) {
                    let step = scale * a[pivot][k];
                    a[n][k] -= step;
                }
            }
            a[pivot][pivot] = inverse;
        }
        a
    }
}

/// Multipoles of a row in a given field, from its factors.
fn answer<const N: usize>(
    factor: &[[Complex64; N]; N],
    response: &[Complex64; N],
    incident: [Complex64; N],
) -> [Complex64; N] {
    let mut d: [Complex64; N] = std::array::from_fn(|n| -(response[n] * incident[n]));
    for n in 0..N {
        for k in (n % 2..n).step_by(2) {
            let step = factor[n][k] * d[k];
            d[n] -= step;
        }
    }
    for n in (0..N).rev() {
        for k in (n + 2..N).step_by(2) {
            let step = factor[n][k] * d[k];
            d[n] -= step;
        }
        d[n] *= factor[n][n];
    }
    d
}

#[cfg(test)]
mod tests {
    use super::row_sum;

    /// Order, distance, pitch and staggering, then the sum from its polylogarithm with
    /// 60 digits, on both sides of the switch at a pitch of twice the distance.
    #[test]
    fn row_sums_match_polylogarithms() {
        for (m, w, s, staggered, expected) in [
            (1, 2.1, 4.4, false, 0.07491598460246178),
            (1, 2.1, 4.2, true, -0.061969908008277154),
            (2, 2.1, 4.1, true, -0.08690594727800624),
            (1, 2.1, 1000000.0, false, 0.47618733460473134),
            (5, 2.1, 1000000.0, false, 0.024485192702139346),
            (4, 2.1, 30.0, true, 3.283884039952022e-5),
            (16, 2.1, 4.3, false, 6.990241686348892e-6),
            (16, 2.1, 4.1, true, 6.484519213465946e-8),
        ] {
            let sum = row_sum(m, w, s, staggered);
            // The next wire sets the size of the terms that may cancel.
            let nearest = if staggered { w.hypot(0.5 * s) } else { w };
            let error = (sum - expected).abs() / nearest.powi(-(m as i32));
            assert!(error < 1e-14, "{m} {w} {s} {staggered}: {sum:e} {error:e}");
        }
    }
}
