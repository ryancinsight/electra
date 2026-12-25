//! Pole-zero analysis: the values of `s` where the determinant of `G + s C` is zero.
//!
//! Elimination tells how many there are, and a simultaneous Newton iteration on the equations of
//! the circuit gives each its own relative accuracy. No step compares values of different units.
use super::{MnaError, NonlinearError, SmallSignal, ac::position};
use crate::Element;
use electra_ac::Complex64;
use std::f64::consts::TAU;

/// Input/output transfer definition for [`SmallSignal::pole_zero`].
#[derive(Clone, Debug)]
pub struct PoleZeroSpec {
    /// Driven independent voltage or current source name (ASCII case-insensitive).
    pub input_source: String,
    /// Positive output node name.
    pub output_positive: String,
    /// Optional negative output node name (defaults to ground `"0"`).
    pub output_negative: Option<String>,
}

/// Finite poles, zeros, and DC gain of a linearized small-signal transfer function.
#[derive(Clone, Debug, PartialEq)]
pub struct PoleZeroResult {
    /// Finite poles in `rad/s`.
    pub poles: Vec<Complex64>,
    /// Finite zeros in `rad/s`.
    pub zeros: Vec<Complex64>,
    /// DC gain `H(0)` when the DC system matrix `G` is nonsingular.
    pub dc_gain: Option<f64>,
}

impl PoleZeroResult {
    /// True if all finite poles lie strictly in the open left half-plane (`Re(p) < 0`).
    #[must_use]
    pub fn is_stable(&self) -> bool {
        self.poles.iter().all(|p| p.re < 0.)
    }

    /// Finite poles converted to cyclic frequency `s / (2π)`.
    #[must_use]
    pub fn poles_hz(&self) -> Vec<Complex64> {
        self.poles.iter().map(|&p| p / TAU).collect()
    }

    /// Finite zeros converted to cyclic frequency `s / (2π)`.
    #[must_use]
    pub fn zeros_hz(&self) -> Vec<Complex64> {
        self.zeros.iter().map(|&z| z / TAU).collect()
    }
}

impl SmallSignal<'_, '_> {
    /// Compute finite poles, zeros, and DC gain for the transfer specified by `spec`.
    ///
    /// The poles are those of the whole circuit. One that the input does not reach or the output
    /// does not show is also a zero. The matrices are dense, which suits some hundred unknowns.
    ///
    /// Fails if the output does not depend on the input.
    pub fn pole_zero(&self, spec: &PoleZeroSpec) -> Result<PoleZeroResult, NonlinearError> {
        let circuit = &self.net.net.circuit;
        let m = self.units[0].len() - 1;
        if m == 0 {
            return Err(MnaError::RankDeficient.into());
        }
        let [columns, rows] = &self.units;

        let at = position(circuit.part_names.iter(), &spec.input_source).ok_or_else(|| {
            NonlinearError::Source(format!("{}: no such source", spec.input_source))
        })?;
        let part = &circuit.parts[at];
        // Row and value of the input, in the units of the rows.
        let input = match (part.element, self.branches[at]) {
            (Element::Voltage { .. }, Some(branch)) => [(self.nodes + branch, 1.), (0, 0.)],
            (Element::Current { .. }, _) => [(part.positive, -1.), (part.negative, 1.)],
            _ => {
                return Err(NonlinearError::Source(format!(
                    "{}: not an independent source",
                    spec.input_source
                )));
            }
        };
        let find_node = |name: &str| -> Result<usize, NonlinearError> {
            if name == "0" || name.eq_ignore_ascii_case("gnd") {
                return Ok(0);
            }
            position(circuit.names.iter(), name)
                .ok_or_else(|| NonlinearError::Source(format!("{name}: no such node")))
        };
        let output = [
            (find_node(&spec.output_positive)?, 1.),
            (
                spec.output_negative.as_deref().map_or(Ok(0), find_node)?,
                -1.,
            ),
        ];

        // The equations with a last row for the output and a last column for the input.
        let mut full = Pencil::new(m + 1);
        for st in &self.stamps {
            let place = (st.row as usize - 1, st.column as usize - 1);
            full.add(place, [st.steady, st.moving]);
        }
        for (row, value) in input.into_iter().filter(|(row, _)| *row != 0) {
            full.add((row - 1, m), [-value / rows[row], 0.]);
        }
        for (column, value) in output.into_iter().filter(|(column, _)| *column != 0) {
            full.add((m, column - 1), [value * columns[column], 0.]);
        }
        let network = full.leading(m);

        let sorted = |mut roots: Vec<Complex64>| {
            roots.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| b.im.total_cmp(&a.im)));
            roots
        };
        let poles = sorted(network.roots()?.ok_or(MnaError::RankDeficient)?);
        let zeros = sorted(full.roots()?.ok_or_else(|| {
            let (input, output) = (&spec.input_source, &spec.output_positive);
            NonlinearError::Source(format!("{output}: does not depend on {input}"))
        })?);
        // The gain is the ratio of the determinants.
        let dc_gain = if poles.contains(&ZERO) {
            None
        } else {
            let [[full, sign], [network, other]] =
                [&full, &network].map(|pencil| pencil.steady_determinant());
            let gain = sign * other * (full - network).exp();
            Some(if zeros.contains(&ZERO) { 0. } else { gain })
        };
        Ok(PoleZeroResult {
            poles,
            zeros,
            dc_gain,
        })
    }
}

const ZERO: Complex64 = Complex64::new(0., 0.);
const ONE: Complex64 = Complex64::new(1., 0.);

/// Square matrix by rows whose entries hold their value and the largest value that a sum on the
/// way to it had. A result below the rounding of this is zero, whatever the unit of its row
/// and column.
struct Tracked {
    entries: Vec<[f64; 2]>,
    n: usize,
}

impl Tracked {
    fn at(&self, row: usize, column: usize) -> f64 {
        self.entries[row * self.n + column][0]
    }

    /// Subtract a multiple of the value `by`.
    fn subtract(&mut self, row: usize, column: usize, share: [f64; 2], by: [f64; 2]) {
        let entry = &mut self.entries[row * self.n + column];
        let size = entry[1]
            .max((share[0] * by[1]).abs())
            .max((share[1] * by[0]).abs());
        let value = entry[0] - share[0] * by[0];
        let rounding = 16. * self.n as f64 * f64::EPSILON * size;
        *entry = [if value.abs() <= rounding { 0. } else { value }, size];
    }
}

/// Ratio of two values with their sizes.
fn ratio([a, size_a]: [f64; 2], [b, size_b]: [f64; 2]) -> [f64; 2] {
    let ratio = a / b;
    [ratio, (size_a / b).abs().max((ratio * size_b / b).abs())]
}

/// Matrices of `G + s C`.
struct Pencil {
    n: usize,
    /// Entries of `G` and `C` by rows.
    entries: Vec<[f64; 2]>,
}

impl Pencil {
    fn new(n: usize) -> Self {
        Self {
            n,
            entries: vec![[0.; 2]; n * n],
        }
    }

    fn add(&mut self, (row, column): (usize, usize), [steady, moving]: [f64; 2]) {
        let entry = &mut self.entries[row * self.n + column];
        entry[0] += steady;
        entry[1] += moving;
    }

    /// The first rows and columns.
    fn leading(&self, n: usize) -> Self {
        let rows = self.entries.chunks_exact(self.n).take(n);
        Self {
            n,
            entries: rows.flat_map(|row| row[..n].iter().copied()).collect(),
        }
    }

    /// Factors, powers of two, that bring the largest entry of each row and column close to
    /// one, with a unit of time that makes both matrices alike.
    fn scaled(&self) -> Option<(Self, f64)> {
        let mean = |k: usize| {
            let logs = self.entries.iter().map(|entry| entry[k].abs().log2());
            let (sum, count) = logs
                .filter(|log| log.is_finite())
                .fold((0., 0.), |(sum, count), log| (sum + log, count + 1.));
            if count > 0. { sum / count } else { 0. }
        };
        let rate = (mean(0) - mean(1)).round().exp2();
        let mut scaled = Self {
            n: self.n,
            entries: self.entries.iter().map(|[g, c]| [*g, c * rate]).collect(),
        };
        let n = self.n;
        for _ in 0..4 {
            for by_row in [true, false] {
                for line in 0..n {
                    let places = (0..n).map(|k| if by_row { line * n + k } else { k * n + line });
                    let largest = places.clone().fold(0_f64, |largest, at| {
                        let [g, c] = scaled.entries[at];
                        largest.max(g.abs()).max(c.abs())
                    });
                    if largest == 0. {
                        return None;
                    }
                    let factor = (-0.5 * largest.log2()).round().exp2();
                    for at in places {
                        scaled.entries[at] = scaled.entries[at].map(|v| v * factor);
                    }
                }
            }
        }
        Some((scaled, rate))
    }

    /// The matrix `A` whose eigenvalues are the finite roots, by elimination of what does not
    /// move. `None` if the determinant is zero for every `s`.
    fn standard(&self) -> Option<(usize, Vec<f64>)> {
        let mut n = self.n;
        let part = |k: usize| Tracked {
            entries: self.entries.iter().map(|e| [e[k], e[k].abs()]).collect(),
            n: self.n,
        };
        let [mut g, mut c] = [part(0), part(1)];
        // Rows and columns that are left, in any order.
        let mut rows: Vec<usize> = (0..n).collect();
        let mut columns = rows.clone();
        loop {
            // Rows of C become steps. The multipliers are at most one.
            let mut rank = 0;
            for &column in &columns {
                let pivot = (rank..n)
                    .max_by(|&a, &b| {
                        let size = |at: usize| c.at(rows[at], column).abs();
                        size(a).total_cmp(&size(b))
                    })
                    .filter(|&at| c.at(rows[at], column) != 0.);
                let Some(pivot) = pivot else { continue };
                rows.swap(rank, pivot);
                let top = rows[rank];
                for &row in &rows[rank + 1..] {
                    if c.at(row, column) == 0. {
                        continue;
                    }
                    let [below, above] = [row, top].map(|row| c.entries[row * self.n + column]);
                    let share = ratio(below, above);
                    for &k in &columns {
                        let by = c.entries[top * self.n + k];
                        c.subtract(row, k, share, by);
                        let by = g.entries[top * self.n + k];
                        g.subtract(row, k, share, by);
                    }
                    c.entries[row * self.n + column] = [0.; 2];
                }
                rank += 1;
            }
            if rank == n {
                break;
            }
            // A row without C ties one unknown to the others at every s.
            while n > rank {
                n -= 1;
                let row = rows.swap_remove(n);
                let at = (0..columns.len())
                    .max_by(|&a, &b| {
                        let size = |at: usize| g.at(row, columns[at]).abs();
                        size(a).total_cmp(&size(b))
                    })
                    .filter(|&at| g.at(row, columns[at]) != 0.)?;
                let gone = columns.swap_remove(at);
                let tie = g.entries[row * self.n..][..self.n].to_vec();
                for &other in &rows {
                    for matrix in [&mut g, &mut c] {
                        let share = ratio(matrix.entries[other * self.n + gone], tie[gone]);
                        if share[0] != 0. {
                            for &k in &columns {
                                matrix.subtract(other, k, share, tie[k]);
                            }
                        }
                    }
                }
            }
        }
        // C is upper triangular in this order of its rows.
        let mut a = vec![0.; n * n];
        for (column, &from) in columns.iter().enumerate() {
            for at in (0..n).rev() {
                let rest = (at + 1..n).map(|k| c.at(rows[at], columns[k]) * a[k * n + column]);
                let sum = g.at(rows[at], from) + rest.sum::<f64>();
                a[at * n + column] = -sum / c.at(rows[at], columns[at]);
            }
        }
        Some((n, a))
    }

    /// All finite values of `s` where the determinant is zero. `None` if it is zero for every
    /// `s`.
    fn roots(&self) -> Result<Option<Vec<Complex64>>, NonlinearError> {
        let Some((scaled, rate)) = self.scaled() else {
            return Ok(None);
        };
        let Some((n, mut a)) = scaled.standard() else {
            return Ok(None);
        };
        // The roots at zero are those that 1/s does not have.
        let swapped = Self {
            n: self.n,
            entries: scaled.entries.iter().map(|&[g, c]| [c, g]).collect(),
        };
        let reached = swapped.standard().ok_or(MnaError::Arithmetic)?.0;
        let origin = self.n - reached;
        let mut starts =
            electra_ac::vector_fit::real_eigenvalues(n, &mut a).ok_or(MnaError::Arithmetic)?;
        starts.sort_by(|a, b| a.norm().total_cmp(&b.norm()));
        let mut roots = scaled.refined(origin, starts.split_off(origin.min(n)))?;
        roots.extend(std::iter::repeat_n(ZERO, origin));
        Ok(Some(roots.into_iter().map(|root| root * rate).collect()))
    }

    /// Roots beside `origin` ones at zero, from first values, by Newton steps that leave out the
    /// other roots (Ehrlich and Aberth).
    fn refined(
        &self,
        origin: usize,
        mut roots: Vec<Complex64>,
    ) -> Result<Vec<Complex64>, NonlinearError> {
        for (at, root) in roots.iter_mut().enumerate() {
            if *root == ZERO {
                *root = -ONE;
            }
            // Equal values would never part, and real ones would never become a pair.
            *root *= Complex64::from_polar(1. + 1e-4 * at as f64, 1e-4 * (at + 1) as f64);
        }
        let mut last = vec![f64::INFINITY; roots.len()];
        for _ in 0..200 {
            let mut busy = false;
            for at in 0..roots.len() {
                if last[at] <= 4. * f64::EPSILON {
                    continue;
                }
                let root = roots[at];
                let Some(slope) = self.logarithmic_slope(root) else {
                    last[at] = 0.;
                    continue;
                };
                let others = roots.iter().enumerate().filter(|(other, _)| *other != at);
                let others: Complex64 = others.map(|(_, other)| ONE / (root - other)).sum();
                let step = ONE / (slope - ONE / root * origin as f64 - others);
                if !(step.re.is_finite() && step.im.is_finite()) {
                    last[at] = 0.;
                    continue;
                }
                roots[at] -= step;
                let size = step.norm() / root.norm().max(roots[at].norm());
                // Steps that do not shrink any more are the rounding of a close group.
                last[at] = if size < 1e-9 && size >= 0.5 * last[at] {
                    0.
                } else {
                    size
                };
                busy |= last[at] > 4. * f64::EPSILON;
            }
            if !busy {
                break;
            }
        }
        // Roots that coincide are only known to the square root of the rounding, or less.
        if last.iter().any(|&size| size > 1e-4) {
            return Err(MnaError::Arithmetic.into());
        }
        Ok(paired(roots))
    }

    /// Derivative of the logarithm of the determinant, `Σ 1 / (s - root)`. `None` at a root.
    fn logarithmic_slope(&self, s: Complex64) -> Option<Complex64> {
        let entries = self.entries.iter();
        let mut matrix: Vec<Dual> = entries
            .map(|&[g, c]| Dual([s * c + g, Complex64::from(c)]))
            .collect();
        let order = factor(self.n, &mut matrix, |v| v.0[0].norm())?.0;
        let pivots = order.iter().enumerate();
        let pivots = pivots.map(|(at, row)| matrix[row * self.n + at].0);
        Some(pivots.map(|[value, slope]| slope / value).sum())
    }

    /// Logarithm of the size of the determinant of `G`, and its sign.
    fn steady_determinant(&self) -> [f64; 2] {
        let n = self.n;
        let mut matrix: Vec<f64> = self.entries.iter().map(|entry| entry[0]).collect();
        let Some((order, odd)) = factor(n, &mut matrix, |v| v.abs()) else {
            return [f64::NEG_INFINITY, 1.];
        };
        let pivots = order
            .iter()
            .enumerate()
            .map(|(at, row)| matrix[row * n + at]);
        pivots.fold([0., if odd { -1. } else { 1. }], |[size, sign], pivot| {
            [size + pivot.abs().ln(), sign * pivot.signum()]
        })
    }
}

/// A value with its derivative by `s`.
#[derive(Clone, Copy, PartialEq)]
struct Dual([Complex64; 2]);

impl Default for Dual {
    fn default() -> Self {
        Self([ZERO; 2])
    }
}

impl std::ops::Div for Dual {
    type Output = Self;
    fn div(self, Self([b, db]): Self) -> Self {
        let Self([a, da]) = self;
        let ratio = a / b;
        Self([ratio, (da - ratio * db) / b])
    }
}

impl std::ops::Mul for Dual {
    type Output = Self;
    fn mul(self, Self([b, db]): Self) -> Self {
        let Self([a, da]) = self;
        Self([a * b, da * b + a * db])
    }
}

impl std::ops::SubAssign for Dual {
    fn sub_assign(&mut self, Self([b, db]): Self) {
        self.0[0] -= b;
        self.0[1] -= db;
    }
}

/// Upper triangular form in place, with the order of the rows and whether it is an odd one.
/// Each pivot is the largest against its own row. `None` for a singular matrix.
fn factor<T>(n: usize, a: &mut [T], size: impl Fn(T) -> f64) -> Option<(Vec<usize>, bool)>
where
    T: Copy
        + Default
        + PartialEq
        + std::ops::Div<Output = T>
        + std::ops::Mul<Output = T>
        + std::ops::SubAssign,
{
    let largest = |row: &[T]| row.iter().fold(0_f64, |most, v| most.max(size(*v)));
    let rows: Vec<f64> = a.chunks_exact(n).map(largest).collect();
    let mut order: Vec<usize> = (0..n).collect();
    let mut odd = false;
    let mut top = Vec::with_capacity(n);
    for k in 0..n {
        let weight = |at: usize| size(a[order[at] * n + k]) / rows[order[at]];
        let pivot = (k..n).max_by(|&a, &b| weight(a).total_cmp(&weight(b)))?;
        let found = weight(pivot);
        if !(found > 0. && found.is_finite()) {
            return None;
        }
        odd ^= pivot != k;
        order.swap(k, pivot);
        // Most entries of a circuit are zero.
        let row = &a[order[k] * n..][..n];
        let filled = (k + 1..n).map(|column| (column, row[column]));
        top.clear();
        top.extend(filled.filter(|(_, value)| *value != T::default()));
        let pivot = row[k];
        for row in &order[k + 1..] {
            let row = &mut a[row * n..][..n];
            if row[k] != T::default() {
                let share = row[k] / pivot;
                for &(column, value) in &top {
                    row[column] -= share * value;
                }
            }
        }
    }
    Some((order, odd))
}

/// Make the roots of a real polynomial exactly real or conjugate.
fn paired(mut left: Vec<Complex64>) -> Vec<Complex64> {
    let mut roots = Vec::with_capacity(left.len());
    while let Some(root) = left.pop() {
        let near = |other: &Complex64| (other.conj() - root).norm();
        let mate = (0..left.len()).min_by(|&a, &b| near(&left[a]).total_cmp(&near(&left[b])));
        // The mirror image of a real root is itself.
        match mate.filter(|&at| near(&left[at]) < near(&root)) {
            Some(at) => {
                let mate = left.swap_remove(at);
                let mean = (root + mate.conj()) * 0.5;
                roots.extend([mean, mean.conj()]);
            }
            None => roots.push(Complex64::new(root.re, 0.)),
        }
    }
    roots
}
