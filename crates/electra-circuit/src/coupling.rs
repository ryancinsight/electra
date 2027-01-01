//! Mutual inductance between the inductors of a circuit.
mod passivity;

use crate::{Circuit, Element};
use std::sync::Arc;

/// Two inductors, by their places among the parts, and their coupling factor.
///
/// The mutual inductance is `k sqrt(L1 L2)`, so it follows a change of either inductance.
#[derive(Clone, Debug)]
pub(crate) struct Coupling {
    /// Name of the card, which several pairs can share.
    pub card: Arc<str>,
    pub parts: [usize; 2],
    pub factor: f64,
}

/// The companion solver needs a numerically invertible matrix. Its
/// existing conditioning limit is distinct from the energy test at parse time.
const PERFECT: f64 = 1e-13;

fn cholesky(matrix: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let count = matrix.len();
    let mut lower = vec![vec![0.; count]; count];
    for column in 0..count {
        let known: f64 = lower[column][..column].iter().map(|x| x * x).sum();
        let pivot = matrix[column][column] - known;
        if !pivot.is_finite() || pivot <= PERFECT {
            return None;
        }
        lower[column][column] = pivot.sqrt();
        for row in column + 1..count {
            let known: f64 = (0..column).map(|k| lower[row][k] * lower[column][k]).sum();
            lower[row][column] = (matrix[row][column] - known) / lower[column][column];
        }
    }
    Some(lower)
}

/// Inductors that couplings join, directly or through others, in the order of the parts.
fn groups(couplings: &[Coupling]) -> Vec<Vec<usize>> {
    let mut parts: Vec<usize> = couplings.iter().flat_map(|c| c.parts).collect();
    parts.sort_unstable();
    parts.dedup();
    // Each inductor points to an earlier one of its group, and the first one to itself.
    let mut heads: Vec<usize> = (0..parts.len()).collect();
    let find = |heads: &mut Vec<usize>, mut at: usize| {
        while heads[at] != at {
            heads[at] = heads[heads[at]];
            at = heads[at];
        }
        at
    };
    for coupling in couplings {
        let [a, b] = coupling
            .parts
            .map(|part| parts.partition_point(|p| *p < part));
        let (a, b) = (find(&mut heads, a), find(&mut heads, b));
        heads[a.max(b)] = a.min(b);
    }
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); parts.len()];
    for (at, part) in parts.iter().enumerate() {
        groups[find(&mut heads, at)].push(*part);
    }
    groups.retain(|group| !group.is_empty());
    groups
}

/// Coupling factors of a group, with ones on the diagonal.
fn factors(group: &[usize], couplings: &[Coupling]) -> Vec<Vec<f64>> {
    let mut matrix = vec![vec![0.; group.len()]; group.len()];
    for (at, row) in matrix.iter_mut().enumerate() {
        row[at] = 1.;
    }
    for coupling in couplings {
        let [a, b] = coupling.parts.map(|part| group.binary_search(&part));
        if let (Ok(a), Ok(b)) = (a, b) {
            matrix[a][b] = coupling.factor;
            matrix[b][a] = coupling.factor;
        }
    }
    matrix
}

/// First inductor of a group whose windings with these factors could give energy without end.
pub(crate) fn active(couplings: &[Coupling]) -> Option<usize> {
    let passive = |group: &[usize]| passivity::passive(&factors(group, couplings));
    let groups = groups(couplings);
    groups.iter().find(|group| !passive(group)).map(|g| g[0])
}

/// Coupled inductors with the dimensionless inverse of their coupling matrix and inductance roots.
pub(crate) struct Group {
    pub parts: Vec<usize>,
    /// Inductances in henry, by row and column.
    pub henries: Vec<Vec<f64>>,
    /// Dimensionless inverse `K^{-1}` of the coupling-factor matrix.
    pub inverse_factors: Vec<Vec<f64>>,
    /// Square roots `sqrt(L_i)` of each winding's self-inductance.
    pub roots: Vec<f64>,
}

impl Circuit {
    fn henries(&self, part: usize) -> f64 {
        match self.parts[part].element {
            Element::Inductor { henries } => henries.into_base(),
            _ => unreachable!("couplings join inductors"),
        }
    }

    /// Places of two coupled inductors, and their mutual inductance in henry.
    pub(crate) fn mutuals(&self) -> impl Iterator<Item = ([usize; 2], f64)> + '_ {
        self.couplings.iter().map(|coupling| {
            let [a, b] = coupling.parts.map(|part| self.henries(part).sqrt());
            (coupling.parts, coupling.factor * a * b)
        })
    }

    /// Places of two coupled inductors, their inductances in henry, and the coupling factor.
    pub(crate) fn windings(&self) -> impl Iterator<Item = ([usize; 2], ([f64; 2], f64))> + '_ {
        self.couplings.iter().map(|coupling| {
            let own = coupling.parts.map(|part| self.henries(part));
            (coupling.parts, (own, coupling.factor))
        })
    }

    /// Name of the card, places, and derivative of the mutual inductance with respect to the
    /// factor, for each pair.
    pub(crate) fn factors(&self) -> impl Iterator<Item = (&Arc<str>, [usize; 2], f64)> + '_ {
        self.couplings.iter().map(|coupling| {
            let [a, b] = coupling.parts.map(|part| self.henries(part).sqrt());
            (&coupling.card, coupling.parts, a * b)
        })
    }

    /// Inductors that are coupled to one, together with the numerator `k * sqrt(L_other)` and
    /// denominator `2 * sqrt(L_part)` of `dM / dL_part`. Returning numerator and denominator
    /// separately lets callers multiply an adjoint inner product by the numerator before dividing
    /// so extreme `L_other / L_part` ratios with finite `M` do not overflow prematurely.
    pub(crate) fn shared(&self, part: usize) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
        self.couplings.iter().filter_map(move |coupling| {
            let other = match coupling.parts {
                [a, b] if a == part => b,
                [a, b] if b == part => a,
                _ => return None,
            };
            let numerator = coupling.factor * self.henries(other).sqrt();
            let denominator = 2. * self.henries(part).sqrt();
            Some((other, numerator, denominator))
        })
    }

    /// The groups of coupled inductors, or the first inductor of a group in which some windings
    /// are perfectly coupled, so that fluxes do not fix the currents.
    pub(crate) fn coupled(&self) -> Result<Vec<Group>, usize> {
        let invert = |parts: Vec<usize>| {
            let factors = factors(&parts, &self.couplings);
            let lower = cholesky(&factors).ok_or(parts[0])?;
            let count = parts.len();
            let roots: Vec<f64> = parts.iter().map(|&p| self.henries(p).sqrt()).collect();
            let mut inverse_factors = vec![vec![0.; count]; count];
            for column in 0..count {
                let mut x = vec![0.; count];
                x[column] = 1.;
                for row in 0..count {
                    let known: f64 = (0..row).map(|k| lower[row][k] * x[k]).sum();
                    x[row] = (x[row] - known) / lower[row][row];
                }
                for row in (0..count).rev() {
                    let known: f64 = (row + 1..count).map(|k| lower[k][row] * x[k]).sum();
                    x[row] = (x[row] - known) / lower[row][row];
                }
                // Both triangles take the same value, which keeps the energy a function of state.
                for (row, &val) in x.iter().enumerate().skip(column) {
                    inverse_factors[row][column] = val;
                    inverse_factors[column][row] = val;
                }
            }
            let mut henries = factors;
            for (row, line) in henries.iter_mut().enumerate() {
                for (column, k) in line.iter_mut().enumerate() {
                    *k = if row == column {
                        self.henries(parts[row])
                    } else {
                        *k * roots[row] * roots[column]
                    };
                }
            }
            Ok(Group {
                parts,
                henries,
                inverse_factors,
                roots,
            })
        };
        groups(&self.couplings).into_iter().map(invert).collect()
    }
}
