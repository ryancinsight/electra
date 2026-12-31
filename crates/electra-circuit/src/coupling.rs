//! Mutual inductance between the inductors of a circuit.
use crate::{Circuit, Element};

/// Two inductors, by their places among the parts, and their coupling factor.
///
/// The mutual inductance is `k sqrt(L1 L2)`, so it follows a change of either inductance.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Coupling {
    pub parts: [usize; 2],
    pub factor: f64,
}

/// Pivot of a normalized coupling matrix below which windings count as perfectly coupled.
const PERFECT: f64 = 1e-13;

/// Lower triangle of a symmetric positive definite matrix `L` with `L L^T`, or `None`.
/// Pivots down to `-least` count as zero if `least` is given, with the rest of their column.
fn cholesky(matrix: &[Vec<f64>], least: Option<f64>) -> Option<Vec<Vec<f64>>> {
    let count = matrix.len();
    let mut lower = vec![vec![0.; count]; count];
    for column in 0..count {
        let known: f64 = lower[column][..column].iter().map(|x| x * x).sum();
        let pivot = matrix[column][column] - known;
        let zero = match least {
            Some(least) if pivot.abs() <= least => true,
            _ if pivot > PERFECT => false,
            _ => return None,
        };
        lower[column][column] = if zero { 0. } else { pivot.sqrt() };
        for row in column + 1..count {
            let known: f64 = (0..column).map(|k| lower[row][k] * lower[column][k]).sum();
            let rest = matrix[row][column] - known;
            lower[row][column] = if zero {
                // A winding without flux of its own leaves nothing for the others to share.
                if rest.abs() > least?.sqrt() {
                    return None;
                }
                0.
            } else {
                rest / lower[column][column]
            };
        }
    }
    Some(lower)
}

/// Inductors that couplings join, directly or through others, in the order of the parts.
fn groups(couplings: &[Coupling]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for coupling in couplings {
        let mut joined = coupling.parts.to_vec();
        groups.retain(|group| {
            let apart = !group.iter().any(|part| coupling.parts.contains(part));
            if !apart {
                joined.extend(group);
            }
            apart
        });
        joined.sort_unstable();
        joined.dedup();
        groups.push(joined);
    }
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

/// Whether windings with these factors store energy of one sign for all currents.
pub(crate) fn passive(couplings: &[Coupling]) -> bool {
    groups(couplings).iter().all(|group| {
        cholesky(
            &factors(group, couplings),
            Some(PERFECT * group.len() as f64),
        )
        .is_some()
    })
}

/// Coupled inductors with the inverse of their inductance matrix.
pub(crate) struct Group {
    pub parts: Vec<usize>,
    /// Inductances in henry, by row and column.
    pub henries: Vec<Vec<f64>>,
    /// Inverse of the inductances.
    pub inverse: Vec<Vec<f64>>,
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

    /// Inductors that are coupled to one, and the derivative of each mutual inductance with
    /// respect to the inductance of this one.
    pub(crate) fn shared(&self, part: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.couplings.iter().filter_map(move |coupling| {
            let other = match coupling.parts {
                [a, b] if a == part => b,
                [a, b] if b == part => a,
                _ => return None,
            };
            let ratio = self.henries(other) / self.henries(part);
            Some((other, 0.5 * coupling.factor * ratio.sqrt()))
        })
    }

    /// The groups of coupled inductors, or the first inductor of a group in which some windings
    /// are perfectly coupled, so that fluxes do not fix the currents.
    pub(crate) fn coupled(&self) -> Result<Vec<Group>, usize> {
        let invert = |parts: Vec<usize>| {
            let factors = factors(&parts, &self.couplings);
            let lower = cholesky(&factors, None).ok_or(parts[0])?;
            let count = parts.len();
            let roots: Vec<f64> = parts.iter().map(|&p| self.henries(p).sqrt()).collect();
            let mut inverse = vec![vec![0.; count]; count];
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
                for (row, x) in x.iter().enumerate().skip(column) {
                    let share = x / (roots[row] * roots[column]);
                    inverse[row][column] = share;
                    inverse[column][row] = share;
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
                inverse,
            })
        };
        groups(&self.couplings).into_iter().map(invert).collect()
    }
}
