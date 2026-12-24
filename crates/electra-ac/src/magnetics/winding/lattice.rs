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
        for distance in 1..layers {
            let q = TAU / s;
            let decay = (-q * distance as f64 * h).exp();
            let decay = if staggered && distance % 2 == 1 {
                -decay
            } else {
                decay
            };
            // Sum over the row of u^-m without its uniform part, by Poisson summation:
            // q^m / (m-1)! times the sum of l^(m-1) decay^l.
            let sum = |m: usize| {
                let (mut total, mut power) = (0., 1.);
                for l in 1_u32.. {
                    power *= decay;
                    let term = f64::from(l).powi(m as i32 - 1) * power;
                    total += term;
                    if term.abs() <= 1e-18 * total.abs() && f64::from(l) * q * h > m as f64 {
                        break;
                    }
                }
                (1..m).fold(q * total, |value, i| value * q / i as f64)
            };
            let sums: Vec<f64> = (1..=2 * N).map(sum).collect();
            let table: Table<N> = std::array::from_fn(|k| {
                std::array::from_fn(|n| binomial(n + 1, k + 1) * sums[n + k + 1])
            });
            if table.iter().flatten().all(|v| v.abs() < 1e-16) {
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
            let pairs = (layers - distance) as f64;
            lattice.space -= pairs / PI * (-decay).ln_1p();
            lattice.below.push(table);
        }
        lattice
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
