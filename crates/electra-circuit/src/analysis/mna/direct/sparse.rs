//! Sparse LU with Markowitz ordering and threshold pivoting.
use super::{DirectFactor, Matrix, MnaError};
use std::{cmp::Reverse, collections::BinaryHeap};

/// A pivot must reach this fraction of the largest magnitude left in its row.
const THRESHOLD: f64 = 0.1;
/// Rows of least count compared before each elimination step.
const CANDIDATES: usize = 4;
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
        // Column patterns may keep rows whose entry has since cancelled.
        let mut columns = vec![Vec::new(); n];
        for (i, row) in active.iter().enumerate() {
            for &(j, _) in row {
                columns[j].push(i);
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
                if done[i] || count != active[i].len() || kept.contains(&(count, i)) {
                    continue;
                }
                kept.push((count, i));
                let limit = THRESHOLD * magnitude(&active[i]);
                for &(j, value) in &active[i] {
                    let size = value.abs();
                    if size < limit || size <= floor[i] {
                        continue;
                    }
                    let cost = (count - 1) * (columns[j].len() - 1);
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
                columns[j].retain(|&i| i != row);
            }
            let mut lower = Vec::new();
            for i in std::mem::take(&mut columns[column]) {
                if done[i] {
                    continue;
                }
                let Ok(at) = active[i].binary_search_by_key(&column, |entry| entry.0) else {
                    continue;
                };
                let factor = active[i].remove(at).1 / value;
                lower.push((i, factor));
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
                            new.next();
                        }
                        _ => break,
                    }
                }
                std::mem::swap(&mut active[i], &mut merged);
                queue.push(Reverse((active[i].len(), i)));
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
