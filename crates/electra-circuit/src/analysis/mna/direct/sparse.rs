//! Sparse LU with Markowitz ordering and threshold pivoting.
use super::{DirectFactor, Matrix, MnaError};
use std::{cmp::Reverse, collections::BinaryHeap};

/// A pivot must reach this fraction of the largest magnitude left in its row.
const THRESHOLD: f64 = 0.1;
/// Rows of least count compared before each elimination step.
const CANDIDATES: usize = 4;
/// A row this many times longer than the pivot row is searched, not merged.
const SHORT: usize = 16;
/// Refinement passes against the assembled coefficients.
const REFINEMENTS: usize = 2;

struct Pivot {
    row: usize,
    column: usize,
    value: f64,
    /// Entries of the pivot row in columns eliminated later.
    upper: Vec<(usize, f64)>,
    /// Rows updated by this pivot, with their multipliers.
    lower: Vec<(usize, f64)>,
}

/// Sparse factor for resistive networks with sources of any supported kind.
///
/// Networks close to a tree, such as rails, ladders and wire lattices, factor
/// with little fill. The iterative solvers can stall on the same circuits,
/// because their conditioning grows with the square of the rail length.
///
/// ```
/// use electra_circuit::{direct::SparseLu, parse};
/// let circuit = parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap();
/// let point = circuit.operating_point_direct::<SparseLu>(Default::default()).unwrap();
/// assert!((point.probes.volts[2].1.into_base() - 6.).abs() < 1e-12);
/// ```
pub struct SparseLu {
    rows: Vec<Vec<(usize, f64)>>,
    pivots: Vec<Pivot>,
    work: Vec<f64>,
    residual: Vec<f64>,
}

fn allocation<T>(_: T) -> MnaError {
    MnaError::Backend("sparse factor allocation failed")
}

fn zeros(n: usize) -> Result<Vec<f64>, MnaError> {
    let mut values = Vec::new();
    values.try_reserve_exact(n).map_err(allocation)?;
    values.resize(n, 0.);
    Ok(values)
}

/// Sum repeated coordinates and drop entries that cancel exactly.
fn merge(row: &mut Vec<(usize, f64)>) {
    row.sort_unstable_by_key(|entry| entry.0);
    row.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 += next.1;
        }
        same
    });
    row.retain(|entry| entry.1 != 0.);
}

fn magnitude(row: &[(usize, f64)]) -> f64 {
    row.iter().fold(0., |m, entry| m.max(entry.1.abs()))
}

impl SparseLu {
    fn eliminate(rows: &[Vec<(usize, f64)>]) -> Result<Vec<Pivot>, MnaError> {
        let n = rows.len();
        let mut active = rows.to_vec();
        let floor: Vec<f64> = rows
            .iter()
            .map(|row| 4. * f64::EPSILON * magnitude(row))
            .collect();
        // Removal is lazy, so that a hub joined to many leaves costs little work
        // per leaf: entries of eliminated columns stay in a row, and finished rows
        // stay in a column list, until the next merge. The counts are exact.
        let mut columns = vec![Vec::new(); n];
        let mut row_count: Vec<usize> = rows.iter().map(Vec::len).collect();
        let mut column_count = vec![0_usize; n];
        let mut gone = vec![false; n];
        for (i, row) in active.iter().enumerate() {
            for &(j, _) in row {
                columns[j].push(i);
                column_count[j] += 1;
            }
        }
        let mut queue: BinaryHeap<_> = active
            .iter()
            .enumerate()
            .map(|(i, row)| Reverse((row.len(), i)))
            .collect();
        let mut done = vec![false; n];
        let mut pivots = Vec::with_capacity(n);
        let mut kept = Vec::with_capacity(CANDIDATES);
        let mut merged = Vec::new();
        for _ in 0..n {
            kept.clear();
            let mut best: Option<(usize, f64, usize, usize)> = None;
            while kept.len() < CANDIDATES {
                let Some(Reverse((count, i))) = queue.pop() else {
                    break;
                };
                // Counts are updated by pushing a new record, so older ones are stale.
                if done[i] || count != row_count[i] || kept.contains(&(count, i)) {
                    continue;
                }
                kept.push((count, i));
                active[i].retain(|entry| !gone[entry.0]);
                let limit = THRESHOLD * magnitude(&active[i]);
                for &(j, value) in &active[i] {
                    let size = value.abs();
                    if size < limit || size <= floor[i] {
                        continue;
                    }
                    let cost = (count - 1) * (column_count[j] - 1);
                    if best.is_none_or(|(c, s, ..)| cost < c || (cost == c && size > s)) {
                        best = Some((cost, size, i, j));
                    }
                }
                if best.is_some_and(|(cost, ..)| cost == 0) {
                    break;
                }
            }
            let Some((_, _, row, column)) = best else {
                return Err(MnaError::RankDeficient);
            };
            for &(count, i) in kept.iter().filter(|(_, i)| *i != row) {
                queue.push(Reverse((count, i)));
            }
            done[row] = true;
            let mut upper = std::mem::take(&mut active[row]);
            let at = upper
                .iter()
                .position(|entry| entry.0 == column)
                .ok_or(MnaError::Backend("sparse pivot is missing"))?;
            let value = upper.remove(at).1;
            for &(j, _) in &upper {
                column_count[j] -= 1;
            }
            gone[column] = true;
            let mut lower = Vec::new();
            for i in std::mem::take(&mut columns[column]) {
                if done[i] {
                    continue;
                }
                let Ok(at) = active[i].binary_search_by_key(&column, |entry| entry.0) else {
                    continue;
                };
                let factor = active[i][at].1 / value;
                lower.push((i, factor));
                row_count[i] -= 1;
                let line = &mut active[i];
                let find =
                    |line: &[(usize, f64)], j| line.binary_search_by_key(&j, |entry| entry.0);
                if upper.len() * SHORT < line.len()
                    && upper.iter().all(|&(j, _)| find(line, j).is_ok())
                {
                    // Short pivot row and no fill: update the shared entries in place.
                    for &(j, y) in &upper {
                        if let Ok(at) = find(line, j) {
                            line[at].1 = (-factor).mul_add(y, line[at].1);
                        }
                    }
                    queue.push(Reverse((row_count[i], i)));
                    continue;
                }
                line.retain(|entry| !gone[entry.0]);
                merged.clear();
                let (mut old, mut new) = (active[i].iter().peekable(), upper.iter().peekable());
                loop {
                    match (old.peek(), new.peek()) {
                        (Some(&&(a, x)), Some(&&(b, y))) if a == b => {
                            merged.push((a, (-factor).mul_add(y, x)));
                            old.next();
                            new.next();
                        }
                        (Some(&&(a, x)), other) if other.is_none_or(|&&(b, _)| a < b) => {
                            merged.push((a, x));
                            old.next();
                        }
                        (_, Some(&&(b, y))) => {
                            merged.push((b, -factor * y));
                            columns[b].push(i);
                            column_count[b] += 1;
                            new.next();
                        }
                        _ => break,
                    }
                }
                std::mem::swap(&mut active[i], &mut merged);
                row_count[i] = active[i].len();
                queue.push(Reverse((row_count[i], i)));
            }
            pivots.push(Pivot {
                row,
                column,
                value,
                upper,
                lower,
            });
        }
        Ok(pivots)
    }

    /// Solve for the right-hand side held in `work`, adding the result to `solution`.
    fn substitute(&mut self, step: &mut [f64], solution: &mut [f64]) {
        for p in &self.pivots {
            let lead = self.work[p.row];
            for &(i, factor) in &p.lower {
                self.work[i] = (-factor).mul_add(lead, self.work[i]);
            }
        }
        for p in self.pivots.iter().rev() {
            let known: f64 = p.upper.iter().map(|&(j, v)| v * step[j]).sum();
            step[p.column] = (self.work[p.row] - known) / p.value;
        }
        for (x, dx) in solution.iter_mut().zip(step) {
            *x += *dx;
        }
    }
}

impl DirectFactor for SparseLu {
    const MAX_ORDER: usize = 1 << 20;

    fn factor(matrix: Matrix<'_>) -> Result<Self, MnaError> {
        let n = matrix.order();
        let mut rows = Vec::new();
        rows.try_reserve_exact(n).map_err(allocation)?;
        rows.resize_with(n, Vec::new);
        matrix.for_each_entry(|i, j, v| rows[i].push((j, v)));
        rows.iter_mut().for_each(merge);
        Ok(Self {
            pivots: Self::eliminate(&rows)?,
            rows,
            work: zeros(n)?,
            residual: zeros(n)?,
        })
    }

    fn solve_into(&mut self, rhs: &[f64], solution: &mut [f64]) -> Result<(), MnaError> {
        if rhs.len() != self.rows.len() || solution.len() != self.rows.len() {
            return Err(MnaError::Backend("sparse factor order mismatch"));
        }
        solution.fill(0.);
        let mut step = std::mem::take(&mut self.residual);
        for pass in 0..=REFINEMENTS {
            for ((value, row), &b) in self.work.iter_mut().zip(&self.rows).zip(rhs) {
                *value = if pass == 0 {
                    b
                } else {
                    b - row.iter().map(|&(j, v)| v * solution[j]).sum::<f64>()
                };
            }
            self.substitute(&mut step, solution);
        }
        self.residual = step;
        if solution.iter().all(|v| v.is_finite()) {
            Ok(())
        } else {
            Err(MnaError::Arithmetic)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic integers in -3..=3, about half of them zero.
    fn draw(seed: &mut u64) -> i64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        if *seed & 1 == 0 {
            0
        } else {
            ((*seed >> 20) % 7) as i64 - 3
        }
    }

    /// Integer determinant by cofactors.
    fn determinant(m: &[Vec<i64>]) -> i64 {
        if m.is_empty() {
            return 1;
        }
        (0..m.len())
            .filter(|&j| m[0][j] != 0)
            .map(|j| {
                let minor: Vec<Vec<i64>> = m[1..]
                    .iter()
                    .map(|row| [&row[..j], &row[j + 1..]].concat())
                    .collect();
                let sign = if j % 2 == 0 { 1 } else { -1 };
                sign * m[0][j] * determinant(&minor)
            })
            .sum()
    }

    #[test]
    fn random_matrices_match_exact_rank_and_solution() {
        let mut seed = 0x9e37_79b9_7f4a_7c15;
        let (mut singular, mut regular) = (0, 0);
        for case in 0..20_000 {
            let n = 2 + case % 5;
            let m: Vec<Vec<i64>> = (0..n)
                .map(|_| (0..n).map(|_| draw(&mut seed)).collect())
                .collect();
            let want: Vec<f64> = (0..n).map(|_| draw(&mut seed) as f64).collect();
            let mut rows: Vec<Vec<(usize, f64)>> = m
                .iter()
                .map(|row| row.iter().map(|&v| v as f64).enumerate().collect())
                .collect();
            rows.iter_mut().for_each(merge);
            let rhs: Vec<f64> = rows
                .iter()
                .map(|row| row.iter().map(|&(j, v)| v * want[j]).sum())
                .collect();
            match SparseLu::eliminate(&rows) {
                Err(error) => {
                    assert!(matches!(error, MnaError::RankDeficient));
                    assert_eq!(determinant(&m), 0, "{m:?}");
                    singular += 1;
                }
                Ok(pivots) => {
                    assert_ne!(determinant(&m), 0, "{m:?}");
                    let mut factor = SparseLu {
                        rows,
                        pivots,
                        work: vec![0.; n],
                        residual: vec![0.; n],
                    };
                    let mut got = vec![0.; n];
                    factor.solve_into(&rhs, &mut got).unwrap();
                    for (a, b) in got.iter().zip(&want) {
                        assert!((a - b).abs() < 1e-9, "{m:?}");
                    }
                    regular += 1;
                }
            }
        }
        assert!(singular > 1000 && regular > 1000);
    }
}
