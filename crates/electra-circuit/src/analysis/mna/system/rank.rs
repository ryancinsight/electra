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
use crate::analysis::mna::direct::sparse::{Factors, Rows, eliminate};
use electra_network::CompactEntry;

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
    independent(Rows::new(system)?).map(drop)
}

impl System {
    /// Test that the equations are independent.
    pub(in crate::analysis) fn verify(&self) -> Result<(), MnaError> {
        verify(self)
    }
}

/// Factors of a matrix whose rows are independent, with each column multiplied by `scale`.
pub(in crate::analysis::mna) struct Independent {
    pub factors: Factors,
    pub scale: Vec<f64>,
}

/// Powers of two that bring the columns to a common size, whatever the units of the rows.
///
/// Alternate row and column means of the logarithms approach the least-squares scaling,
/// which removes any product of a row factor and a column factor.
fn column_scale(rows: &Rows) -> Vec<f64> {
    let entries = rows.entries().iter();
    let logs: Vec<f64> = entries.map(|e| e.value().abs().log2()).collect();
    let mut shift = vec![0_f64; rows.len()];
    let mut sums = vec![(0_f64, 0_u32); rows.len()];
    for _ in 0..SWEEPS {
        sums.fill((0., 0));
        let mut rest = &logs[..];
        for row in rows.iter() {
            let sizes;
            (sizes, rest) = rest.split_at(row.len());
            let row = || row.iter().map(|e| e.index() as usize).zip(sizes);
            let total: f64 = row().map(|(j, size)| size + shift[j]).sum();
            let mean = total / sizes.len() as f64;
            for (j, size) in row() {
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

/// Infinity-norm (Ruiz) power-of-two column equilibration.
///
/// Immune to ultra-small off-diagonal conductances (e.g. `1e-70 S` reverse-biased junctions
/// beside `1 S` links) that can drag down geometric-mean column scales.
fn column_scale_ruiz(rows: &Rows) -> Vec<f64> {
    let entries = rows.entries().iter();
    let logs: Vec<f64> = entries.map(|e| e.value().abs().log2()).collect();
    let n = rows.len();
    let mut row_shift = vec![0_f64; n];
    let mut col_shift = vec![0_f64; n];
    let mut col_max = vec![f64::NEG_INFINITY; n];
    for _ in 0..SWEEPS {
        let mut change = 0_f64;
        let mut rest = &logs[..];
        for (i, row) in rows.iter().enumerate() {
            let sizes;
            (sizes, rest) = rest.split_at(row.len());
            let mut rmax = f64::NEG_INFINITY;
            for (entry, &size) in row.iter().zip(sizes) {
                rmax = rmax.max(size + col_shift[entry.index() as usize]);
            }
            if rmax.is_finite() {
                let next = -rmax;
                change = change.max((next - row_shift[i]).abs());
                row_shift[i] = next;
            }
        }
        col_max.fill(f64::NEG_INFINITY);
        let mut rest = &logs[..];
        for (i, row) in rows.iter().enumerate() {
            let sizes;
            (sizes, rest) = rest.split_at(row.len());
            let rs = row_shift[i];
            for (entry, &size) in row.iter().zip(sizes) {
                let j = entry.index() as usize;
                col_max[j] = col_max[j].max(size + rs);
            }
        }
        for (cs, &cm) in col_shift.iter_mut().zip(&col_max) {
            if cm.is_finite() {
                let delta = -0.5 * (cm + *cs);
                change = change.max(delta.abs());
                *cs += delta;
            }
        }
        if change < SETTLED {
            break;
        }
    }
    let middle = col_shift.iter().sum::<f64>() / col_shift.len().max(1) as f64;
    let power = |s: f64| 2_f64.powi((s - middle).round().clamp(-1000., 1000.) as i32);
    col_shift.into_iter().map(power).collect()
}

fn verify_scaled(stamps: &Rows, merged: &Rows, scale: Vec<f64>) -> Result<Independent, MnaError> {
    let mut rows = merged.clone();
    rows.scale(&scale);
    // Start each bound with the stamps, so that it covers their cancellation too.
    let size = |row: &[CompactEntry]| {
        let sizes = row
            .iter()
            .map(|e| e.value().abs() * scale[e.index() as usize]);
        sizes.sum::<f64>()
    };
    let mut bound: Vec<f64> = stamps.iter().map(size).collect();
    let factors = eliminate(rows)?;
    let mut roundings = vec![ROUNDINGS; bound.len()];
    for (p, upper, lower) in factors.steps() {
        let size = p.value.abs() + upper.iter().map(|entry| entry.1.abs()).sum::<f64>();
        bound[p.row as usize] += size;
        for (i, factor) in lower.iter() {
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
    let sensitivity = inverse_norm(&factors, &bound);
    // A failed comparison also rejects an estimate that is not a number.
    if f64::EPSILON * sensitivity < 1. {
        Ok(Independent { factors, scale })
    } else {
        Err(MnaError::RankDeficient)
    }
}

/// Factor additive coefficients, given by row, and test that the rows are independent.
pub(in crate::analysis::mna) fn independent(stamps: Rows) -> Result<Independent, MnaError> {
    if stamps.entries().iter().any(|e| !e.value().is_finite()) {
        return Err(MnaError::Arithmetic);
    }
    // Scale the summed coefficients. A leak stamped beside a much larger link must not
    // shift its column.
    let mut merged = stamps.clone();
    merged.merge();
    let scale = column_scale(&merged);
    match verify_scaled(&stamps, &merged, scale) {
        Ok(ok) => Ok(ok),
        Err(MnaError::RankDeficient | MnaError::Arithmetic) => {
            let ruiz = column_scale_ruiz(&merged);
            verify_scaled(&stamps, &merged, ruiz)
        }
        Err(other) => Err(other),
    }
}

/// Estimate of the largest row sum of `inverse(L U) diag(d)`, after Hager and Higham.
/// It never exceeds the true norm.
fn inverse_norm(factors: &Factors, d: &[f64]) -> f64 {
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
        factors.solve_transpose(&mut work, &mut y);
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
        factors.solve(&mut work, &mut z);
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
    fn rail(n: usize, feed: f64, gain: f64) -> Rows {
        let (g, h) = (0.5, 0.25);
        let mut rows = vec![vec![(0, feed + g * n as f64)]];
        rows[0].extend((1..=n).map(|leaf| (leaf, gain - g)));
        rows.extend((1..=n).map(|leaf| vec![(0, -g), (leaf, g + h)]));
        Rows::from_lists(&rows)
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
                let rows = Rows::from_lists(&[
                    vec![(0, 1.), (1, c)],
                    vec![(0, 2. * r), (1, corner * r * c)],
                ]);
                assert_eq!(independent(rows).is_ok(), regular);
            }
        }
    }

    #[test]
    fn norm_estimate_matches_the_inverse() {
        // Inverse of [[4, 1], [2, 3]] is [[3, -1], [-2, 4]] / 10.
        let rows = Rows::from_lists(&[vec![(0, 4.), (1, 1.)], vec![(0, 2.), (1, 3.)]]);
        let factors = eliminate(rows).unwrap();
        assert!((inverse_norm(&factors, &[1., 10.]) - 4.2).abs() < 1e-14);
    }

    #[test]
    fn ruiz_fallback_recovers_from_geometric_mean_overflow_and_rejects_singular() {
        // Upper-triangular nonsingular matrix with an ultra-small off-diagonal leak (1e-300)
        // beside 1e200 and 1e100: geometric-mean column_scale overflows bound (Arithmetic),
        // while Ruiz infinity-norm equilibration keeps all entries O(1) and proves full rank.
        let extreme = Rows::from_lists(&[
            vec![(0, 1e200), (1, 1e-300)],
            vec![(0, 1e200), (1, 1e-300), (2, 1e200)],
            vec![(1, 1e74), (2, 1e74)],
        ]);
        let mut merged = extreme.clone();
        merged.merge();
        let gm = column_scale(&merged);
        assert!(matches!(
            verify_scaled(&extreme, &merged, gm),
            Err(MnaError::Arithmetic)
        ));
        assert!(
            independent(extreme).is_ok(),
            "well-conditioned system must fall back to Ruiz when geometric-mean scaling overflows"
        );

        // Genuinely singular matrix with extreme scaling disparity must still be rejected.
        let singular =
            Rows::from_lists(&[vec![(0, 1e200), (1, 1e-70)], vec![(0, 2e200), (1, 2e-70)]]);
        assert!(matches!(
            independent(singular),
            Err(MnaError::RankDeficient)
        ));

        // Zero row / zero column must remain RankDeficient without NaN/panic in Ruiz.
        let zero_col = Rows::from_lists(&[vec![(0, 1.0)], vec![(0, 2.0)]]);
        assert!(matches!(
            independent(zero_col),
            Err(MnaError::RankDeficient)
        ));
    }
}
