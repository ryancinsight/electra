//! Mutual inductance between the inductors of a circuit.
mod passivity;

use crate::{Circuit, Dimensionless, Element, Inductance};

/// Passive pair coefficient. A method that inverts the matrix also needs leakage.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Factor(Dimensionless);

impl Factor {
    pub(crate) fn new(k: Dimensionless) -> Option<Self> {
        (k.into_base().abs() <= 1.).then_some(Self(k))
    }

    pub(crate) fn has_leakage(self) -> bool {
        self.value().abs() < 1.
    }

    fn value(self) -> f64 {
        self.0.into_base()
    }

    pub(crate) fn mutual(self, a: Inductance, b: Inductance) -> Inductance {
        scaled(self.value(), a.into_base().sqrt(), b.into_base().sqrt())
    }
}

// Multiply k by the larger root first so that swapping windings cannot
// lose a representable M through intermediate underflow.
fn scaled(k: f64, a: f64, b: f64) -> Inductance {
    Inductance::from_base(k * a.max(b) * a.min(b))
}

/// Two inductors, by their places among the parts, and their coupling factor.
///
/// The mutual inductance is `k sqrt(L1 L2)`, so it follows a change of either inductance.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Coupling {
    pub parts: [usize; 2],
    pub factor: Factor,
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
    if let [pair] = couplings {
        return vec![pair.parts.to_vec()];
    }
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
            matrix[a][b] = coupling.factor.value();
            matrix[b][a] = coupling.factor.value();
        }
    }
    matrix
}

/// First inductor of a group whose windings with these factors could give energy without end.
pub(crate) fn active(couplings: &[Coupling]) -> Option<usize> {
    // The eigenvalues of a single pair are 1 ± k, both nonnegative by construction.
    if couplings.len() <= 1 {
        return None;
    }
    let passive = |group: &[usize]| passivity::passive(&factors(group, couplings));
    let groups = groups(couplings);
    groups.iter().find(|group| !passive(group)).map(|g| g[0])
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
        self.inductance(part).into_base()
    }

    fn inductance(&self, part: usize) -> Inductance {
        match self.parts[part].element {
            Element::Inductor { henries } => henries,
            _ => unreachable!("couplings join inductors"),
        }
    }

    /// Places of two coupled inductors, and their mutual inductance in henry.
    pub(crate) fn mutuals(&self) -> impl Iterator<Item = ([usize; 2], f64)> + '_ {
        self.couplings.iter().map(|coupling| {
            let [a, b] = coupling.parts.map(|part| self.inductance(part));
            (coupling.parts, coupling.factor.mutual(a, b).into_base())
        })
    }

    /// Places of two coupled inductors, their inductances in henry, and the coupling factor.
    pub(crate) fn windings(&self) -> impl Iterator<Item = ([usize; 2], ([f64; 2], f64))> + '_ {
        self.couplings.iter().map(|coupling| {
            let own = coupling.parts.map(|part| self.henries(part));
            (coupling.parts, (own, coupling.factor.value()))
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
            // dM/dL = k sqrt(L_other)/(2 sqrt(L)). Dividing before
            // taking roots can overflow even with finite slopes. Multiply
            // by k on the larger factor when the root ratio would overflow.
            let numerator = self.henries(other).sqrt();
            let denominator = 2. * self.henries(part).sqrt();
            let slope = if numerator >= 1. {
                (coupling.factor.value() * numerator) / denominator
            } else {
                (numerator / denominator) * coupling.factor.value()
            };
            Some((other, slope))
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
            let mut inverse = vec![vec![0.; count]; count];
            let mut x = vec![0.; count];
            for column in 0..count {
                x.fill(0.);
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
                        scaled(*k, roots[row], roots[column]).into_base()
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

#[test]
fn mutual_is_independent_of_winding_order_at_extreme_scales() {
    let [a, b] = [-1000, 1000].map(|e| Inductance::from_base(2f64.powi(e)));
    for sign in [-1., 1.] {
        let k = sign * 2f64.powi(-900);
        let pair = Factor::new(Dimensionless::from_base(k)).unwrap();
        assert_eq!(pair.mutual(a, b), Inductance::from_base(k));
        assert_eq!(pair.mutual(b, a), pair.mutual(a, b));
    }
}
