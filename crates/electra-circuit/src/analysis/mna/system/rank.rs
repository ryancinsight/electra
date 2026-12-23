//! A homogeneous right-hand side can satisfy every residual even at a singular feedback loop.
//! Prove numerical row independence once, before GMRES or the sweep predictor can accept zero.
//!
//! The computed factors satisfy `L U = A + E` with `|E|` of the order of `EPSILON |L| |U|`.
//! With `d = |L| |U| e` for columns of similar size, a singular `A` therefore gives factors
//! with `EPSILON * norm(inverse(L U) diag(d))` of order one or more. That norm is the test,
//! with `d` multiplied by the number of updates of each row. It depends on the circuit and
//! the growth of its factors, not on the number of pivots.
use super::System;
use crate::MnaError;
use crate::analysis::mna::direct::sparse::{Pivot, SparseLu, merge};
use athena_core::LinearOperator;

/// Rounding operations allowed for in one coefficient, besides two for each pivot that
/// updates its row.
const ROUNDINGS: f64 = 8.;
/// Limit on the row and column passes of the scaling. Chains of high gain need the most.
const SWEEPS: usize = 64;
/// Change of a column scale, in powers of two, at which the passes stop.
const SETTLED: f64 = 1. / 64.;
/// Steps of the norm estimate. It rarely changes after the second.
const STEPS: usize = 5;

pub(in crate::analysis::mna) fn verify(system: &System) -> Result<(), MnaError> {
    let mut rows = vec![Vec::new(); system.dimension() - 1];
    system.coefficients(|r, c, v| {
        rows[r - 1].push((c - 1, v));
    });
    independent(rows).map(drop)
}

/// Factors of a matrix whose rows are independent, with each column multiplied by `scale`.
pub(in crate::analysis::mna) struct Independent {
    pub rows: Vec<Vec<(usize, f64)>>,
    pub pivots: Vec<Pivot>,
    pub scale: Vec<f64>,
}

/// Powers of two that bring the columns to a common size, whatever the units of the rows.
///
/// Alternate row and column means of the logarithms approach the least-squares scaling,
/// which removes any product of a row factor and a column factor.
fn column_scale(rows: &[Vec<(usize, f64)>]) -> Vec<f64> {
    let logs: Vec<Vec<(usize, f64)>> = rows
        .iter()
        .map(|row| row.iter().map(|&(j, v)| (j, v.abs().log2())).collect())
        .collect();
    let mut shift = vec![0_f64; rows.len()];
    let mut sums = vec![(0_f64, 0_u32); rows.len()];
    for _ in 0..SWEEPS {
        sums.fill((0., 0));
        for row in &logs {
            let total: f64 = row.iter().map(|&(j, size)| size + shift[j]).sum();
            let mean = total / row.len() as f64;
            for &(j, size) in row {
                sums[j].0 += size - mean;
                sums[j].1 += 1;
            }
        }
        let mut change = 0_f64;
        for (to, &(sum, count)) in shift.iter_mut().zip(&sums) {
            let next = -sum / f64::from(count.max(1));
            change = change.max((next - *to).abs());
            *to = next;
        }
        if change < SETTLED {
            break;
        }
    }
    let middle = shift.iter().sum::<f64>() / shift.len().max(1) as f64;
    let power = |s: f64| 2_f64.powi((s - middle).round().clamp(-1000., 1000.) as i32);
    shift.into_iter().map(power).collect()
}

/// Factor additive coefficients, given by row, and test that the rows are independent.
pub(in crate::analysis::mna) fn independent(
    mut rows: Vec<Vec<(usize, f64)>>,
) -> Result<Independent, MnaError> {
    if rows.iter().flatten().any(|entry| !entry.1.is_finite()) {
        return Err(MnaError::Arithmetic);
    }
    // Scale the summed coefficients. A leak stamped beside a much larger link must not
    // shift its column.
    let stamps = rows.clone();
    rows.iter_mut().for_each(merge);
    let scale = column_scale(&rows);
    rows.iter_mut().flatten().for_each(|(j, v)| *v *= scale[*j]);
    // Start each bound with the stamps, so that it covers their cancellation too.
    let mut bound: Vec<f64> = stamps
        .iter()
        .map(|row| row.iter().map(|&(j, v)| v.abs() * scale[j]).sum())
        .collect();
    drop(stamps);
    let pivots = SparseLu::eliminate(&rows)?;
    let mut roundings = vec![ROUNDINGS; pivots.len()];
    for p in &pivots {
        let size = p.value.abs() + p.upper.iter().map(|entry| entry.1.abs()).sum::<f64>();
        bound[p.row] += size;
        for &(i, factor) in &p.lower {
            bound[i] += factor.abs() * size;
            roundings[i] += 2.;
        }
    }
    for (b, count) in bound.iter_mut().zip(&roundings) {
        *b *= count;
    }
    if !bound.iter().all(|b| b.is_finite()) {
        return Err(MnaError::Arithmetic);
    }
    let sensitivity = inverse_norm(&pivots, &bound);
    // A failed comparison also rejects an estimate that is not a number.
    if f64::EPSILON * sensitivity < 1. {
        Ok(Independent {
            rows,
            pivots,
            scale,
        })
    } else {
        Err(MnaError::RankDeficient)
    }
}

/// `x` with `L U x = b`. Overwrites `b`.
fn solve(pivots: &[Pivot], b: &mut [f64], x: &mut [f64]) {
    for p in pivots {
        let lead = b[p.row];
        for &(i, factor) in &p.lower {
            b[i] -= factor * lead;
        }
    }
    for p in pivots.iter().rev() {
        let known: f64 = p.upper.iter().map(|&(j, v)| v * x[j]).sum();
        x[p.column] = (b[p.row] - known) / p.value;
    }
}

/// `y` with `transpose(L U) y = c`. Overwrites `c`.
fn solve_transpose(pivots: &[Pivot], c: &mut [f64], y: &mut [f64]) {
    for p in pivots {
        let lead = c[p.column] / p.value;
        for &(j, v) in &p.upper {
            c[j] -= v * lead;
        }
        y[p.row] = lead;
    }
    for p in pivots.iter().rev() {
        let known: f64 = p.lower.iter().map(|&(i, factor)| factor * y[i]).sum();
        y[p.row] -= known;
    }
}

/// Estimate of the largest row sum of `inverse(L U) diag(d)`, after Hager and Higham.
/// It never exceeds the true norm.
fn inverse_norm(pivots: &[Pivot], d: &[f64]) -> f64 {
    let n = d.len();
    let (mut work, mut y, mut z) = (vec![0.; n], vec![0.; n], vec![0.; n]);
    // Uneven weights, so that a null vector of a symmetric circuit does not cancel in the sum.
    let mut x: Vec<f64> = (0..n)
        .map(|i| 1. + (i as f64 * 0.618_033_988_749_894_9).fract())
        .collect();
    let total: f64 = x.iter().sum();
    x.iter_mut().for_each(|v| *v /= total);
    let mut best = 0_f64;
    for _ in 0..STEPS {
        work.copy_from_slice(&x);
        solve_transpose(pivots, &mut work, &mut y);
        let norm: f64 = y.iter().zip(d).map(|(v, w)| v.abs() * w).sum();
        if !norm.is_finite() {
            return norm;
        }
        if norm <= best {
            break;
        }
        best = norm;
        for ((b, v), w) in work.iter_mut().zip(&y).zip(d) {
            *b = w.copysign(*v);
        }
        solve(pivots, &mut work, &mut z);
        let (at, top) =
            z.iter().enumerate().fold(
                (0, 0_f64),
                |a, (i, v)| if v.abs() > a.1 { (i, v.abs()) } else { a },
            );
        if !z.iter().all(|v| v.is_finite()) {
            return f64::INFINITY;
        }
        if top <= norm {
            break;
        }
        x.fill(0.);
        x[at] = 1.;
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Loads on one rail; each load pulls `gain` from the rail.
    fn rail(n: usize, feed: f64, gain: f64) -> Vec<Vec<(usize, f64)>> {
        let (g, h) = (0.5, 0.25);
        let mut rows = vec![vec![(0, feed + g * n as f64)]];
        rows[0].extend((1..=n).map(|leaf| (leaf, gain - g)));
        rows.extend((1..=n).map(|leaf| vec![(0, -g), (leaf, g + h)]));
        rows
    }

    #[test]
    fn loads_on_one_rail_stay_sparse_and_a_cancelled_rail_is_found() {
        independent(rail(20_000, 1., 0.125)).unwrap();
        // The rail row reduces to feed + n g - n g (g - gain) / (g + h), which
        // is zero for this gain.
        for n in [1, 64, 5000] {
            let half = 0.5 * n as f64;
            assert!(matches!(
                independent(rail(n, 1., 0.5 - 0.75 * (1. + half) / half)),
                Err(MnaError::RankDeficient)
            ));
        }
    }

    #[test]
    fn scaling_rows_or_columns_does_not_change_the_answer() {
        for (corner, regular) in [(3., true), (2., false)] {
            for (r, c) in [(0, 0), (60, 0), (0, 60), (-60, 45), (45, -60)] {
                let (r, c) = (2_f64.powi(r), 2_f64.powi(c));
                let rows = vec![
                    vec![(0, 1.), (1, c)],
                    vec![(0, 2. * r), (1, corner * r * c)],
                ];
                assert_eq!(independent(rows).is_ok(), regular);
            }
        }
    }

    #[test]
    fn norm_estimate_matches_the_inverse() {
        // Inverse of [[4, 1], [2, 3]] is [[3, -1], [-2, 4]] / 10.
        let pivots =
            SparseLu::eliminate(&[vec![(0, 4.), (1, 1.)], vec![(0, 2.), (1, 3.)]]).unwrap();
        assert!((inverse_norm(&pivots, &[1., 10.]) - 4.2).abs() < 1e-14);
    }
}
