//! Pole-zero analysis: the values of `s` where the determinant of `G + s C` is zero.
//!
//! Elimination tells how many there are, and gives equations without what does not move. Their
//! eigenvalues are first values for a simultaneous Newton iteration. Both work with twice the
//! digits, and no step compares values of different units.
use super::{
    MnaError, NonlinearError, SmallSignal,
    ac::{position, two_sum},
};
use crate::{Dimensionless, ElectricalImpedance, Element};
use aequitas::systems::si::quantities::{AngularFrequency, Frequency};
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

/// DC transfer gain of [`PoleZeroResult`], typed by input source kind.
///
/// ```compile_fail
/// use electra_circuit::ElectricalImpedance;
/// use electra_circuit::nonlinear::DcGain;
/// use electra_circuit::Dimensionless;
/// let g = DcGain::VoltageGain(Dimensionless::from_base(1.0));
/// let _: ElectricalImpedance = g.voltage_gain().unwrap();
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DcGain {
    /// Dimensionless voltage-to-voltage gain (`V/V`) for an independent voltage source input.
    VoltageGain(Dimensionless),
    /// Transimpedance (`V/A` = `Ω`) for an independent current source input.
    Transimpedance(ElectricalImpedance),
}

impl DcGain {
    /// Dimensionless voltage gain when the input is a voltage source.
    #[must_use]
    pub fn voltage_gain(self) -> Option<Dimensionless> {
        match self {
            Self::VoltageGain(g) => Some(g),
            Self::Transimpedance(_) => None,
        }
    }

    /// Transimpedance when the input is a current source.
    #[must_use]
    pub fn transimpedance(self) -> Option<ElectricalImpedance> {
        match self {
            Self::Transimpedance(z) => Some(z),
            Self::VoltageGain(_) => None,
        }
    }
}

/// Finite poles, zeros, and DC gain of a linearized small-signal transfer function.
#[derive(Clone, Debug, PartialEq)]
pub struct PoleZeroResult {
    /// Finite poles in `rad/s`.
    pub poles: Vec<AngularFrequency<Complex64>>,
    /// Finite zeros in `rad/s`.
    pub zeros: Vec<AngularFrequency<Complex64>>,
    /// DC gain `H(0)` when the DC system matrix `G` is nonsingular, typed by input source kind.
    pub dc_gain: Option<DcGain>,
}

impl PoleZeroResult {
    /// True if all finite poles lie strictly in the open left half-plane (`Re(p) < 0`).
    #[must_use]
    pub fn is_stable(&self) -> bool {
        self.poles.iter().all(|p| p.into_base().re < 0.)
    }

    /// Finite poles converted to cyclic frequency `s / (2π)`.
    #[must_use]
    pub fn poles_hz(&self) -> Vec<Frequency<Complex64>> {
        self.poles
            .iter()
            .copied()
            .map(AngularFrequency::frequency)
            .collect()
    }

    /// Finite zeros converted to cyclic frequency `s / (2π)`.
    #[must_use]
    pub fn zeros_hz(&self) -> Vec<Frequency<Complex64>> {
        self.zeros
            .iter()
            .copied()
            .map(AngularFrequency::frequency)
            .collect()
    }
}

impl SmallSignal<'_, '_> {
    /// Compute finite poles, zeros, and DC gain for the transfer specified by `spec`.
    ///
    /// The poles are those of the whole circuit. One that the input does not reach or the output
    /// does not show is also a zero. The matrices are dense, which suits some hundred unknowns.
    ///
    /// Equal roots of a group of `k` are only known to the `k`-th root of the rounding. A zero that
    /// needs values of different parts to cancel, such as that of a balanced bridge, can remain as
    /// one at a very high frequency if their rounded values do not cancel.
    ///
    /// Fails if the output does not depend on the input, or if a root does not settle.
    pub fn pole_zero(&self, spec: &PoleZeroSpec) -> Result<PoleZeroResult, NonlinearError> {
        if !self.ports.lines.is_empty() {
            return Err(NonlinearError::Source(
                "pole-zero analysis does not support distributed transmission lines".into(),
            ));
        }
        if !self.ports.ports.is_empty() {
            return Err(NonlinearError::Source(
                "pole-zero analysis does not support tabulated Touchstone n-port elements".into(),
            ));
        }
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
        let is_voltage_input = matches!(part.element, Element::Voltage { .. });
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

        // Both ends at one node are no input or output.
        let apart = |ends: [(usize, f64); 2]| {
            let differ = ends[0].0 != ends[1].0;
            ends.into_iter().filter(move |(at, _)| differ && *at != 0)
        };

        // The equations with a last row for the output and a last column for the input.
        let mut full = Pencil::new(m + 1);
        for st in &self.stamps {
            let place = (st.row as usize - 1, st.column as usize - 1);
            let [steady, moving] =
                [(st.steady, st.rest[0]), (st.moving, st.rest[1])].map(|(v, r)| Tracked::new(v, r));
            full.set(place, steady, moving);
        }
        // Perfectly coupled windings share a flux only if their inductances cancel in all digits.
        let exact = |value: Wide, [row, column]: [usize; 2]| {
            let value = value.times(Wide(-columns[column], 0.));
            Tracked::from(value.over(Wide(rows[row], 0.)))
        };
        for (parts, (own, mutual)) in circuit.windings() {
            let at = |part: usize| self.branches[part].map(|branch| self.nodes + branch);
            let [Some(a), Some(b)] = parts.map(at) else {
                continue;
            };
            let [first, second] = own.map(|henries| Wide(henries, 0.));
            let (m1, e1) = normalize_even_pow2(own[0]);
            let (m2, e2) = normalize_even_pow2(own[1]);
            let shared = Wide(m1, 0.)
                .root()
                .times(Wide(m2, 0.).root())
                .times(Wide(mutual, 0.))
                .scale_pow2(e1 + e2);
            for (row, column, value) in [
                (a, a, first),
                (b, b, second),
                (a, b, shared),
                (b, a, shared),
            ] {
                let place = (row - 1, column - 1);
                full.set(place, Tracked::default(), exact(value, [row, column]));
            }
        }
        for (row, value) in apart(input) {
            full.set(
                (row - 1, m),
                Tracked::new(-value / rows[row], 0.),
                Tracked::default(),
            );
        }
        for (column, value) in apart(output) {
            full.set(
                (m, column - 1),
                Tracked::new(value * columns[column], 0.),
                Tracked::default(),
            );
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
            let raw = if zeros.contains(&ZERO) { 0. } else { gain };
            Some(if is_voltage_input {
                DcGain::VoltageGain(Dimensionless::from_base(raw))
            } else {
                DcGain::Transimpedance(ElectricalImpedance::from_base(raw))
            })
        };
        Ok(PoleZeroResult {
            poles: poles.into_iter().map(AngularFrequency::from_base).collect(),
            zeros: zeros.into_iter().map(AngularFrequency::from_base).collect(),
            dc_gain,
        })
    }
}

const ZERO: Complex64 = Complex64::new(0., 0.);
const ONE: Complex64 = Complex64::new(1., 0.);

/// Express a positive finite `x` as `m * 2^(2 * half_exp)` with `m` in `[1, 4)` exactly.
fn normalize_even_pow2(x: f64) -> (f64, i32) {
    let (normal, bias) = if x < f64::MIN_POSITIVE {
        (x * f64::from_bits((1023 + 64) << 52), -64)
    } else {
        (x, 0)
    };
    let bits = normal.to_bits();
    let raw_exp = ((bits >> 52) & 0x7ff) as i32 - 1023;
    let total_exp = raw_exp + bias;
    let rem = total_exp.rem_euclid(2);
    let half_exp = total_exp.div_euclid(2);
    let norm_bits = (bits & !(0x7ff_u64 << 52)) | (((1023 + rem) as u64) << 52);
    (f64::from_bits(norm_bits), half_exp)
}

/// Scale `x` by `2^exp` in safe steps so intermediate powers of two never overflow or underflow.
fn scale_pow2(mut x: f64, mut exp: i32) -> f64 {
    while exp > 1022 {
        x *= f64::from_bits((1023 + 1022) << 52);
        exp -= 1022;
    }
    while exp < -1022 {
        x *= f64::from_bits((1023 - 1022) << 52);
        exp += 1022;
    }
    if exp != 0 {
        x *= f64::from_bits(((1023 + exp) as u64) << 52);
    }
    x
}

/// Sum of two numbers whose second is below the rounding of the first.
#[derive(Clone, Copy, Default, PartialEq)]
struct Wide(f64, f64);

impl Wide {
    fn sum(a: f64, b: f64) -> Self {
        let (high, low) = two_sum(a, b);
        Self(high, low)
    }

    fn plus(self, by: Self) -> Self {
        self.minus(Self(-by.0, -by.1))
    }

    fn minus(self, by: Self) -> Self {
        let high = Self::sum(self.0, -by.0);
        let low = Self::sum(self.1, -by.1);
        let sum = Self::sum(high.0, high.1 + low.0);
        Self::sum(sum.0, sum.1 + low.1)
    }

    fn times(self, by: Self) -> Self {
        let high = self.0 * by.0;
        let low = self.0.mul_add(by.0, -high) + (self.0 * by.1 + self.1 * by.0);
        Self::sum(high, low)
    }

    /// Exact scaling by `2^exp` without rounding in the normal range.
    fn scale_pow2(self, exp: i32) -> Self {
        Self(scale_pow2(self.0, exp), scale_pow2(self.1, exp))
    }

    /// Square root of a positive number, normalized by an even power of two so extreme
    /// inductances (`1e-300` through `f64::MAX`) keep full double-double precision without overflow.
    fn root(self) -> Self {
        let (_, half_exp) = normalize_even_pow2(self.0);
        let norm = self.scale_pow2(-2 * half_exp);
        let first = norm.0.sqrt();
        let rest = norm.minus(Self(first, 0.).times(Self(first, 0.)));
        Self::sum(first, 0.5 * rest.0 / first).scale_pow2(half_exp)
    }

    fn over(self, by: Self) -> Self {
        let first = Self(self.0 / by.0, 0.);
        let rest = self.minus(by.times(first));
        let second = Self(rest.0 / by.0, 0.);
        let rest = rest.minus(by.times(second));
        let sum = Self::sum(first.0, second.0);
        Self::sum(sum.0, sum.1 + rest.0 / by.0)
    }
}

/// Complex number with twice the digits.
#[derive(Clone, Copy, Default, PartialEq)]
struct Point {
    re: Wide,
    im: Wide,
}

impl Point {
    /// `s c + g` for real matrices.
    fn at(s: Complex64, g: Wide, c: Wide) -> Self {
        let [re, im] = [s.re, s.im].map(|part| Wide(part, 0.).times(c));
        Self { re: re.plus(g), im }
    }

    fn real(re: Wide) -> Self {
        Self {
            re,
            im: Wide::default(),
        }
    }

    fn norm(self) -> f64 {
        self.re.0.hypot(self.im.0)
    }
}

impl std::ops::Sub for Point {
    type Output = Self;
    fn sub(self, by: Self) -> Self {
        Self {
            re: self.re.minus(by.re),
            im: self.im.minus(by.im),
        }
    }
}

impl std::ops::Mul for Point {
    type Output = Self;
    fn mul(self, by: Self) -> Self {
        Self {
            re: self.re.times(by.re).minus(self.im.times(by.im)),
            im: self.re.times(by.im).plus(self.im.times(by.re)),
        }
    }
}

impl std::ops::Div for Point {
    type Output = Self;
    fn div(self, by: Self) -> Self {
        let size = by.re.times(by.re).plus(by.im.times(by.im));
        let turned = Self {
            re: by.re,
            im: Wide::default().minus(by.im),
        };
        let product = std::ops::Mul::mul(self, turned);
        Self {
            re: product.re.over(size),
            im: product.im.over(size),
        }
    }
}

/// A value, and the largest value that a sum on the way to it had. A result below the rounding
/// of this is zero, whatever its unit.
///
/// The parts of a node cancel exactly in its row. Twice the digits tell this from a small part
/// beside a large one.
#[derive(Clone, Copy, Default)]
struct Tracked {
    value: Wide,
    size: f64,
}

impl From<Wide> for Tracked {
    fn from(value: Wide) -> Self {
        Self {
            value,
            size: value.0.abs(),
        }
    }
}

impl Tracked {
    fn new(value: f64, rest: f64) -> Self {
        Self {
            value: Wide::sum(value, rest),
            size: value.abs(),
        }
    }

    fn is_zero(self) -> bool {
        self.value.0 == 0.
    }

    /// Scale by a power of two.
    fn scaled(self, factor: f64) -> Self {
        Self {
            value: Wide(self.value.0 * factor, self.value.1 * factor),
            size: self.size * factor,
        }
    }

    fn over(self, by: Self) -> Self {
        let value = self.value.over(by.value);
        Self {
            value,
            size: (self.size.max(value.0.abs() * by.size) / by.value.0).abs(),
        }
    }

    /// Subtract a product in a matrix of `n` rows.
    fn subtract(&mut self, n: usize, a: Self, b: Self) {
        let value = self.value.minus(a.value.times(b.value));
        let products = (a.value.0.abs() * b.size).max(a.size * b.value.0.abs());
        let size = self.size.max(products);
        let rounding = 256. * n as f64 * f64::EPSILON * f64::EPSILON * size;
        // What is zero has no rounding that could hide a later small value.
        *self = if value.0.abs() <= rounding {
            Self::default()
        } else {
            Self { value, size }
        };
    }
}

/// Matrices of `G + s C`, by rows.
#[derive(Clone)]
struct Pencil {
    n: usize,
    steady: Vec<Tracked>,
    moving: Vec<Tracked>,
}

impl Pencil {
    fn new(n: usize) -> Self {
        Self {
            n,
            steady: vec![Tracked::default(); n * n],
            moving: vec![Tracked::default(); n * n],
        }
    }

    fn set(&mut self, (row, column): (usize, usize), steady: Tracked, moving: Tracked) {
        let at = row * self.n + column;
        (self.steady[at], self.moving[at]) = (steady, moving);
    }

    /// The first rows and columns.
    fn leading(&self, n: usize) -> Self {
        let every: Vec<usize> = (0..n).collect();
        self.part(&every, &every)
    }

    /// Some rows and columns, in this order.
    fn part(&self, rows: &[usize], columns: &[usize]) -> Self {
        let take = |matrix: &[Tracked]| {
            let places = rows
                .iter()
                .flat_map(|row| columns.iter().map(move |column| row * self.n + column));
            places.map(|at| matrix[at]).collect()
        };
        Self {
            n: rows.len(),
            steady: take(&self.steady),
            moving: take(&self.moving),
        }
    }

    /// The same equations for `1 / s`.
    fn turned(self) -> Self {
        Self {
            n: self.n,
            steady: self.moving,
            moving: self.steady,
        }
    }

    /// Equations with factors, powers of two, that bring the largest entry of each row and
    /// column close to one, and a unit of `s` that makes both matrices alike. `None` with an
    /// empty row or column.
    fn scaled(&self) -> Option<(Self, f64)> {
        let mean = |matrix: &[Tracked]| {
            let logs = matrix.iter().map(|entry| entry.value.0.abs().log2());
            let (sum, count) = logs
                .filter(|log| log.is_finite())
                .fold((0., 0.), |(sum, count), log| (sum + log, count + 1.));
            if count > 0. { sum / count } else { 0. }
        };
        let rate = (mean(&self.steady) - mean(&self.moving)).round().exp2();
        let mut scaled = self.clone();
        for entry in &mut scaled.moving {
            *entry = entry.scaled(rate);
        }
        let n = self.n;
        for _ in 0..4 {
            for by_row in [true, false] {
                for line in 0..n {
                    let places = (0..n).map(|k| if by_row { line * n + k } else { k * n + line });
                    let largest = places.clone().fold(0_f64, |largest, at| {
                        let [g, c] = [&scaled.steady, &scaled.moving].map(|m| m[at].value.0.abs());
                        largest.max(g).max(c)
                    });
                    if largest == 0. {
                        return None;
                    }
                    let factor = (-0.5 * largest.log2()).round().exp2();
                    for at in places {
                        for matrix in [&mut scaled.steady, &mut scaled.moving] {
                            matrix[at] = matrix[at].scaled(factor);
                        }
                    }
                }
            }
        }
        Some((scaled, rate))
    }

    /// Equations with the same finite roots whose `C` is triangular and not singular, by
    /// elimination of what does not move. `None` if the determinant is zero for every `s`.
    fn reduced(mut self) -> Option<Self> {
        let size = self.n;
        let [g, c] = [&mut self.steady, &mut self.moving];
        // Rows and columns that are left, in any order.
        let mut rows: Vec<usize> = (0..size).collect();
        let mut columns = rows.clone();
        loop {
            // Rows of C become steps. The multipliers are at most one.
            let mut rank = 0;
            for &column in &columns {
                let weight = |at: usize| c[rows[at] * size + column].value.0.abs();
                let pivot = (rank..rows.len())
                    .max_by(|&a, &b| weight(a).total_cmp(&weight(b)))
                    .filter(|&at| weight(at) != 0.);
                let Some(pivot) = pivot else { continue };
                rows.swap(rank, pivot);
                let top = rows[rank] * size;
                for row in rows[rank + 1..].iter().map(|row| row * size) {
                    if c[row + column].is_zero() {
                        continue;
                    }
                    let share = c[row + column].over(c[top + column]);
                    for &k in &columns {
                        for matrix in [&mut *g, &mut *c] {
                            let by = matrix[top + k];
                            matrix[row + k].subtract(size, share, by);
                        }
                    }
                    c[row + column] = Tracked::default();
                }
                rank += 1;
            }
            if rank == rows.len() {
                break;
            }
            // A row without C ties one unknown to the others at every s.
            for row in rows.split_off(rank) {
                let tie = g[row * size..][..size].to_vec();
                let weight = |at: usize| tie[columns[at]].value.0.abs();
                let at = (0..columns.len())
                    .max_by(|&a, &b| weight(a).total_cmp(&weight(b)))
                    .filter(|&at| weight(at) != 0.)?;
                let gone = columns.swap_remove(at);
                // The rows that wait for their turn are left out too.
                for other in (0..size)
                    .filter(|other| *other != row)
                    .map(|row| row * size)
                {
                    for matrix in [&mut *g, &mut *c] {
                        if !matrix[other + gone].is_zero() {
                            let share = matrix[other + gone].over(tie[gone]);
                            for &k in &columns {
                                matrix[other + k].subtract(size, share, tie[k]);
                            }
                        }
                    }
                }
            }
        }
        Some(self.part(&rows, &columns))
    }

    /// Eigenvalues of [`reduced`](Self::reduced) equations, from the smallest to the largest.
    fn eigenvalues(&self) -> Option<Vec<Complex64>> {
        let n = self.n;
        // A = -C⁻¹ G.
        let mut a = vec![0.; n * n];
        for column in 0..n {
            for row in (0..n).rev() {
                let c = &self.moving[row * n..][..n];
                let rest = (row + 1..n).map(|k| c[k].value.0 * a[k * n + column]);
                let sum = self.steady[row * n + column].value.0 + rest.sum::<f64>();
                a[row * n + column] = -sum / c[row].value.0;
            }
        }
        let mut found = electra_ac::vector_fit::real_eigenvalues(n, &mut a)?;
        found.sort_by(|a, b| a.norm().total_cmp(&b.norm()));
        Some(found)
    }

    /// All finite values of `s` where the determinant is zero. `None` if it is zero for every
    /// `s`.
    fn roots(&self) -> Result<Option<Vec<Complex64>>, NonlinearError> {
        let Some((scaled, rate)) = self.scaled() else {
            return Ok(None);
        };
        // Turned equations lose the roots at zero, and turned again only have the others.
        let Some(finite) = scaled.reduced() else {
            return Ok(None);
        };
        let with_origin = finite.n;
        let slow = finite.turned().reduced().ok_or(MnaError::Arithmetic)?;
        let fast = slow.clone().turned().reduced();
        let fast = fast
            .filter(|fast| fast.n == slow.n)
            .ok_or(MnaError::Arithmetic)?;
        let count = fast.n;
        let mut roots = vec![ZERO; with_origin - count];
        if count > 0 {
            let large = fast.eigenvalues().ok_or(MnaError::Arithmetic)?;
            let small = slow.eigenvalues().ok_or(MnaError::Arithmetic)?;
            let small: Vec<Complex64> = small.iter().rev().map(|&v| ONE / v).collect();
            // An error of the largest eigenvalue reaches all of its matrix, so each half of the
            // range has its own.
            let middle = (large[count - 1].norm() * small[0].norm()).sqrt();
            let mut split = small.iter().filter(|root| root.norm() <= middle).count();
            // Both of a pair come from one half.
            let cut = |at: usize| small[at] == small[at - 1].conj() && small[at].im != 0.;
            if split > 0 && split < count && cut(split) {
                split += 1;
            }
            let mut starts = [&small[..split], &large[split..]].concat();
            let usable = |root: &Complex64| root.norm() > 0. && root.norm().is_finite();
            if !starts.iter().all(usable) {
                // With 16 digits this matrix is singular. The product of the roots is that of
                // the determinants, and any places around zero do.
                let [product, by] = [&fast, &slow].map(|form| form.steady_determinant()[0]);
                let radius = ((product - by) / count as f64).exp();
                for (at, start) in starts.iter_mut().enumerate() {
                    *start = Complex64::from_polar(radius, 0.4 + TAU * at as f64 / count as f64);
                }
            }
            roots.extend(fast.refined(starts)?);
        }
        let roots: Vec<Complex64> = roots.into_iter().map(|root| root * rate).collect();
        let number = |root: &Complex64| root.re.is_finite() && root.im.is_finite();
        if !roots.iter().all(number) {
            return Err(MnaError::Arithmetic.into());
        }
        Ok(Some(roots))
    }

    /// All roots from first values, by Newton steps that leave out the other roots (Ehrlich and
    /// Aberth). Fails if one does not settle.
    fn refined(&self, mut roots: Vec<Complex64>) -> Result<Vec<Complex64>, NonlinearError> {
        for (at, root) in roots.iter_mut().enumerate() {
            // Equal values would never part, and real ones would never become a pair.
            *root *= Complex64::new(1. + 1e-5 * at as f64, 1e-5 * (at + 1) as f64);
        }
        let mut last = vec![f64::INFINITY; roots.len()];
        let mut left: Vec<usize> = (0..roots.len()).collect();
        for _ in 0..500 {
            left.retain(|&at| {
                let root = roots[at];
                let Some(slope) = self.logarithmic_slope(root) else {
                    // The determinant is zero here.
                    last[at] = 0.;
                    return false;
                };
                let others = roots.iter().enumerate().filter(|(other, _)| *other != at);
                let others: Complex64 = others.map(|(_, other)| ONE / (root - other)).sum();
                let next = root - ONE / (slope - others);
                let size = (next - root).norm() / root.norm().max(next.norm());
                if !size.is_finite() {
                    // The slope of the others alone. Any other place is better.
                    roots[at] = root * Complex64::new(1., 0.1);
                    last[at] = f64::INFINITY;
                    return true;
                }
                roots[at] = next;
                // Steps that do not shrink any more are the rounding.
                let settled = size <= 4. * f64::EPSILON || size < 1e-9 && size >= 0.5 * last[at];
                last[at] = size;
                !settled
            });
            if left.is_empty() {
                break;
            }
        }
        // The roots of a close group settle slowly, and only to a part of the digits.
        if last.iter().any(|&size| size > 1e-3) {
            return Err(MnaError::Arithmetic.into());
        }
        Ok(paired(roots))
    }

    /// Derivative of the logarithm of the determinant, `Σ 1 / (s - root)`. `None` at a root.
    fn logarithmic_slope(&self, s: Complex64) -> Option<Complex64> {
        let entries = self.steady.iter().zip(&self.moving);
        let mut matrix: Vec<Dual> = entries
            .map(|(g, c)| Dual([Point::at(s, g.value, c.value), Point::real(c.value)]))
            .collect();
        let order = factor(self.n, &mut matrix, |v| v.0[0].norm())?.0;
        let pivots = order.iter().enumerate();
        let pivots = pivots.map(|(at, row)| matrix[row * self.n + at].0);
        // Its sign turns with that of the sum.
        let sum = pivots.fold(Point::default(), |sum, [value, slope]| sum - slope / value);
        Some(Complex64::new(-sum.re.0, -sum.im.0))
    }

    /// Logarithm of the size of the determinant of `G`, and its sign.
    fn steady_determinant(&self) -> [f64; 2] {
        let n = self.n;
        let mut matrix: Vec<Point> = self
            .steady
            .iter()
            .map(|entry| Point::real(entry.value))
            .collect();
        let Some((order, odd)) = factor(n, &mut matrix, Point::norm) else {
            return [f64::NEG_INFINITY, 1.];
        };
        let pivots = order
            .iter()
            .enumerate()
            .map(|(at, row)| matrix[row * n + at].re.0);
        pivots.fold([0., if odd { -1. } else { 1. }], |[size, sign], pivot| {
            [size + pivot.abs().ln(), sign * pivot.signum()]
        })
    }
}

/// A value with its derivative by `s`.
#[derive(Clone, Copy, Default, PartialEq)]
struct Dual([Point; 2]);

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
        // The rule is d(ab) = da b + a db.
        Self([a * b, da * b - (Point::default() - a * db)])
    }
}

impl std::ops::Sub for Dual {
    type Output = Self;
    fn sub(self, Self([b, db]): Self) -> Self {
        Self([self.0[0] - b, self.0[1] - db])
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
        + std::ops::Sub<Output = T>,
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
                    row[column] = row[column] - share * value;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r18k_3_wide_root_and_normalized_mutual_handle_extremes_without_nan_or_precision_loss() {
        for x in [
            f64::MAX,
            1e300,
            1.0,
            1e-300,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE / 16.0,
        ] {
            let (m, e) = normalize_even_pow2(x);
            assert!((1.0..4.0).contains(&m), "m={m} for x={x:e}");
            assert_eq!(scale_pow2(m, 2 * e), x, "roundtrip failed for {x:e}");

            let r = Wide(x, 0.).root();
            assert!(
                r.0.is_finite() && r.1.is_finite(),
                "non-finite root for {x:e}"
            );
            // Normalized mutual product for L1 = L2 = x, k = 1.0 must recover x without NaN.
            let shared = Wide(m, 0.)
                .root()
                .times(Wide(m, 0.).root())
                .times(Wide(1.0, 0.))
                .scale_pow2(e + e);
            assert!(
                shared.0.is_finite() && shared.1.is_finite(),
                "shared non-finite for {x:e}: ({}, {})",
                shared.0,
                shared.1
            );
            let rel = (shared.0 - x).abs() / x;
            assert!(rel <= f64::EPSILON, "rel={rel:e} for {x:e}");
        }
    }
}
