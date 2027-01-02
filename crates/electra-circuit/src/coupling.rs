//! Mutual inductance between the inductors of a circuit.
mod passivity;

use crate::{Circuit, Dimensionless, Element, Inductance};
use electra_ac::Complex64;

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

    /// A single card has matrix (1-k)I + k 11ᵀ. The difference modes have
    /// eigenvalue 1-k ≥ 0. Only the common mode can be negative. The checked
    /// pair count fits usize, so n-1 is exact in binary64 even on 64-bit hosts.
    /// Fusing retains the sign when a rounded product alone would equal -1.
    pub(crate) fn passive_card(self, n: usize) -> bool {
        self.value().mul_add((n - 1) as f64, 1.) >= 0.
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

/// Express a non-zero finite `x` as `m * 2^exp` with `|m|` in `[1, 2)` exactly.
fn frexp_pow2(x: f64) -> (f64, i32) {
    let (normal, bias) = if x.abs() < f64::MIN_POSITIVE {
        (x * f64::from_bits((1023 + 64) << 52), -64)
    } else {
        (x, 0)
    };
    let bits = normal.to_bits();
    let raw_exp = ((bits >> 52) & 0x7ff) as i32 - 1023;
    let norm_bits = (bits & !(0x7ff_u64 << 52)) | (1023_u64 << 52);
    (f64::from_bits(norm_bits), raw_exp + bias)
}

/// Scale `x` by `2^exp` in safe steps so intermediate powers of two never overflow or underflow.
fn scale_pow2(mut x: f64, mut exp: i32) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    while exp > 1022 {
        x *= f64::from_bits((1023 + 1022) << 52);
        exp -= 1022;
        if !x.is_finite() {
            return x;
        }
    }
    while exp < -1022 {
        x *= f64::from_bits((1023 - 1022) << 52);
        exp += 1022;
        if x == 0.0 {
            return x;
        }
    }
    if exp != 0 {
        x *= f64::from_bits(((1023 + exp) as u64) << 52);
    }
    x
}

/// Evaluate `(∏ num) / (∏ den)` without intermediate overflow or catastrophic underflow
/// by combining exact base-2 exponents before final scaling.
#[cold]
pub(crate) fn scale_product_over(num: &[f64], den: &[f64]) -> f64 {
    if num.iter().chain(den.iter()).any(|v| !v.is_finite()) {
        return f64::NAN;
    }
    let has_zero_num = num.contains(&0.0);
    let has_zero_den = den.contains(&0.0);
    if has_zero_den {
        return if has_zero_num {
            f64::NAN
        } else {
            let neg = num
                .iter()
                .chain(den.iter())
                .filter(|v| v.is_sign_negative())
                .count()
                % 2
                == 1;
            if neg {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            }
        };
    }
    if has_zero_num {
        return 0.0;
    }
    let mut mantissa = 1.0_f64;
    let mut exp: i32 = 0;
    for &n in num {
        let (m, e) = frexp_pow2(n);
        mantissa *= m;
        exp += e;
    }
    for &d in den {
        let (m, e) = frexp_pow2(d);
        mantissa /= m;
        exp -= e;
    }
    scale_pow2(mantissa, exp)
}

/// Evaluate `pair * numerator / denominator` without intermediate overflow or silent underflow.
pub(crate) fn scale_complex_ratio(pair: Complex64, numerator: f64, denominator: f64) -> Complex64 {
    Complex64::new(
        scale_product_over(&[pair.re, numerator], &[denominator]),
        scale_product_over(&[pair.im, numerator], &[denominator]),
    )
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

/// Every pair is stored in ascending part order. When consecutive intervals
/// are disjoint and ascending the matrix is already block diagonal, with
/// two-by-two blocks in the required output order. Interleaved, overlapping
/// and out-of-order cards still use the full connected-component analysis.
fn ordered_pairs(couplings: &[Coupling]) -> bool {
    couplings
        .windows(2)
        .all(|pair| pair[0].parts[1] < pair[1].parts[0])
}

/// First inductor of a group whose windings with these factors could give energy without end.
pub(crate) fn active(couplings: &[Coupling]) -> Option<usize> {
    // The eigenvalues of a single pair are 1 ± k, both nonnegative by construction.
    if ordered_pairs(couplings) {
        return None;
    }
    // Each isolated pair already has a checked Factor, even in a bank of
    // transformers. Never use this shortcut for overlapping K cards.
    let passive =
        |group: &[usize]| group.len() == 2 || passivity::passive(&factors(group, couplings));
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

    /// Name of the card, places, and derivative of the mutual inductance with respect to the
    /// factor, for each pair.
    pub(crate) fn factors(&self) -> impl Iterator<Item = (&str, [usize; 2], f64)> + '_ {
        let mut cards = self.coupling_cards.iter().peekable();
        self.couplings
            .iter()
            .enumerate()
            .map(move |(at, coupling)| {
                while cards.next_if(|(_, end)| *end <= at).is_some() {}
                let (card, _) = cards.peek().expect("a card for each coupling");
                let [a, b] = coupling.parts.map(|part| self.henries(part).sqrt());
                (&**card, coupling.parts, a * b)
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
            let numerator = coupling.factor.value() * self.henries(other).sqrt();
            let denominator = 2. * self.henries(part).sqrt();
            Some((other, numerator, denominator))
        })
    }

    /// The leakage mode of an isolated pair must not depend on other transformers.
    fn coupled_pair(&self, parts: Vec<usize>, factor: Factor) -> Result<Group, usize> {
        let [a, b] = [parts[0], parts[1]].map(|part| self.inductance(part));
        let k = factor.value();
        // det of the normalized matrix, without cancellation near |k| = 1.
        // Retain the general Cholesky conditioning cutoff for current recovery.
        let det = (-k).mul_add(k, 1.);
        if det <= PERFECT {
            return Err(parts[0]);
        }
        let m = factor.mutual(a, b).into_base();
        let (a, b) = (a.into_base(), b.into_base());
        let cross = -k / det;
        let scale = det.recip();
        Ok(Group {
            parts,
            henries: vec![vec![a, m], vec![m, b]],
            inverse_factors: vec![vec![scale, cross], vec![cross, scale]],
            roots: vec![a.sqrt(), b.sqrt()],
        })
    }

    /// The groups of coupled inductors, or the first inductor of a group in which some windings
    /// are perfectly coupled, so that fluxes do not fix the currents.
    pub(crate) fn coupled(&self) -> Result<Vec<Group>, usize> {
        if ordered_pairs(&self.couplings) {
            // Collecting Result loses the exact lower size hint and reserves
            // four groups even for a single transformer. Each pair here is
            // exactly one group, including when the input is empty.
            let mut groups = Vec::with_capacity(self.couplings.len());
            for pair in &self.couplings {
                groups.push(self.coupled_pair(pair.parts.to_vec(), pair.factor)?);
            }
            return Ok(groups);
        }
        let invert = |parts: Vec<usize>| {
            let factors = factors(&parts, &self.couplings);
            let lower = cholesky(&factors).ok_or(parts[0])?;
            let count = parts.len();
            let roots: Vec<f64> = parts.iter().map(|&p| self.henries(p).sqrt()).collect();
            let mut inverse_factors = vec![vec![0.; count]; count];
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
                        scaled(*k, roots[row], roots[column]).into_base()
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
        let groups = groups(&self.couplings);
        if !groups.iter().any(|g| g.len() == 2) {
            return groups.into_iter().map(invert).collect();
        }
        // Groups are sorted by first part. Each pair is stored once with
        // ascending endpoints, independently of the order of the K cards.
        let mut pairs = vec![None; groups.len()];
        for coupling in &self.couplings {
            if let Ok(at) = groups.binary_search_by_key(&coupling.parts[0], |g| g[0])
                && groups[at].len() == 2
            {
                pairs[at] = Some(coupling.factor);
            }
        }
        groups
            .into_iter()
            .zip(pairs)
            .map(|(parts, factor)| match factor {
                Some(k) => self.coupled_pair(parts, k),
                None => invert(parts),
            })
            .collect()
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

#[test]
fn single_card_spectrum_matches_general_passivity_on_both_sides_of_zero() {
    for n in 2..=12 {
        let edge = -1.0 / ((n - 1) as f64);
        for k in [edge.next_down(), edge, edge.next_up(), 0., 0.9, 1.] {
            let Some(factor) = Factor::new(Dimensionless::from_base(k)) else {
                continue;
            };
            let mut matrix = vec![vec![k; n]; n];
            for (i, row) in matrix.iter_mut().enumerate() {
                row[i] = 1.;
            }
            assert_eq!(
                factor.passive_card(n),
                passivity::passive(&matrix),
                "{n} {k}"
            );
        }
    }
}

#[test]
fn inverse_preserves_the_small_leakage_mode_with_unequal_windings() {
    for sign in [-1., 1.] {
        let k = sign * (1. - 2f64.powi(-28));
        let deck = format!("L1 a 0 1\nL2 b 0 4\nR1 a 0 1\nR2 b 0 1\nK1 L1 L2 {k}\n");
        let groups = crate::parse(&deck).unwrap().coupled().unwrap();
        assert_eq!(groups[0].roots, [1., 2.]);
        let inv = &groups[0].inverse_factors;
        // Test the small eigenmode without subtraction.
        let lambda = 1. - k.abs();
        let row0 = inv[0][0] - sign * inv[0][1];
        let row1 = inv[1][1] - sign * inv[1][0];
        for value in [row0, row1] {
            assert!((lambda * value - 1.).abs() <= 4. * f64::EPSILON);
        }
    }
}

#[test]
fn independent_pairs_keep_their_small_leakage_mode() {
    for sign in [-1., 1.] {
        let k = sign * (1. - 2f64.powi(-28));
        // Interleave the two windings, reverse the K operands, and list K2 first.
        let deck =
            format!("L1 a 0 1\nL3 c 0 9\nL2 b 0 4\nL4 d 0 16\nK2 L4 L3 0.25\nK1 L2 L1 {k}\n");
        let groups = crate::parse(&deck).unwrap().coupled().unwrap();
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].roots, [1., 2.]);
        assert_eq!(groups[1].roots, [3., 4.]);
        assert_eq!(groups[1].henries[0][1], 3.);
        for row in &groups[0].inverse_factors {
            let error = ((1. - k.abs()) * (row[0].abs() + row[1].abs()) - 1.).abs();
            assert!(error <= 4. * f64::EPSILON, "k={k} relative error {error:e}");
        }
    }
}

#[test]
fn mixed_groups_preserve_passivity_and_local_leakage_diagnostics() {
    let deck = |pair, triple| {
        format!(
            "L1 a 0 1\nL3 c 0 9\nL2 b 0 4\nL4 d 0 16\nL5 e 0 25\nK3 L4 L3 L5 {triple}\nK1 L2 L1 {pair}\n"
        )
    };
    assert!(crate::parse(&deck(0.5, -0.6)).is_err());
    for (pair, triple, part) in [(1., 0.2, 0), (-1., 0.2, 0), (0.5, -0.5, 1)] {
        let parsed = crate::parse(&deck(pair, triple)).unwrap();
        assert_eq!(parsed.coupled().err(), Some(part));
    }
    let groups = crate::parse(&deck(-0.75, 0.25)).unwrap().coupled().unwrap();
    assert_eq!(groups[0].henries[0][1], -1.5);
    assert_eq!(groups[1].roots, [3., 4., 5.]);
    assert_eq!(groups[1].henries[1][2], 5.);
}
