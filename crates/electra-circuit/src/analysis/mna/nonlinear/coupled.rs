//! Mutual inductance coupling validation and connected-component inversion.
//!
//! Each connected component of mutually coupled linear inductors has a symmetric inductance
//! matrix `L` with positive diagonal entries `L_i` and off-diagonal entries
//! `M_ij = k_ij * sqrt(L_i * L_j)`. Scaling by `D = diag(sqrt(L_i))` yields the unit-diagonal
//! correlation matrix `C = D^{-1} L D^{-1}` (`C_ii = 1`, `C_ij = k_ij`). By Sylvester's law of
//! inertia, `L` is strictly positive definite iff `C` is strictly positive definite.
//!
//! Validating and inverting `C` via lower-triangular Cholesky (`C = U U^T`) keeps all pivots
//! dimensionless and scale-free even across extreme inductance ratios, and recovers the exact
//! symmetric positive-definite inverse inductance matrix `Gamma = L^{-1} = D^{-1} U^{-T} U^{-1} D^{-1}`.
use super::{MnaError, NonlinearError};
use crate::{Circuit, Element};
use std::collections::{HashMap, VecDeque};

/// Minimum acceptable Cholesky pivot on the unit-diagonal correlation matrix
/// (aligned with `crate::transient::circuit::dense::PIVOT`).
const CHOLESKY_PIVOT: f64 = 64.0 * f64::EPSILON;

/// Validated mutual inductance coupling `M = k * sqrt(L_first * L_second)` between two linear
/// inductors in `Circuit::parts`.
#[derive(Clone, Debug)]
pub(crate) struct MutualCoupling {
    /// SPICE element name (e.g. `"K1"`).
    pub name: String,
    /// Part index of the first inductor in `Circuit::parts`.
    pub first: usize,
    /// Part index of the second inductor in `Circuit::parts`.
    pub second: usize,
    /// Dimensionless coupling factor `k` (`|k| < 1`).
    pub k: f64,
    /// Mutual inductance `M = k * sqrt(L_first * L_second)` in Henries.
    pub mutual_henries: f64,
}

/// A connected component of mutually coupled linear inductors together with its dense `m x m`
/// inductance matrix `L` and inverse inductance matrix `Gamma = L^{-1}` (row-major).
#[derive(Clone, Debug)]
pub(crate) struct CoupledComponent {
    /// Sorted part indices of the inductors in this component.
    pub parts: Vec<usize>,
    /// Row-major `m x m` symmetric inductance matrix `L` (Henries).
    pub l_matrix: Vec<f64>,
    /// Row-major `m x m` symmetric inverse inductance matrix `Gamma = L^{-1}` (`H^{-1}`).
    pub gamma: Vec<f64>,
}

/// Compute the lower-triangular Cholesky factor `U` (`U * U^T = C`) of an `m x m` symmetric
/// unit-diagonal correlation matrix `C`. Returns `None` if `C` is not strictly positive definite.
fn cholesky_unit_diag(c: &[f64], m: usize) -> Option<Vec<f64>> {
    debug_assert_eq!(c.len(), m * m);
    let mut u = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut sum = 0.0;
            for p in 0..j {
                sum += u[i * m + p] * u[j * m + p];
            }
            let val = c[i * m + j] - sum;
            if i == j {
                if !val.is_finite() || val <= CHOLESKY_PIVOT {
                    return None;
                }
                u[i * m + i] = val.sqrt();
            } else {
                u[i * m + j] = val / u[j * m + j];
            }
        }
    }
    Some(u)
}

/// Invert a lower-triangular Cholesky factor `U` (`U * U^T = C`) into the exact symmetric
/// inverse `C^{-1} = U^{-T} * U^{-1}`.
fn invert_from_cholesky(u: &[f64], m: usize) -> Option<Vec<f64>> {
    // Solve `U * Y = I` where `Y` is lower triangular stored row-major.
    let mut y = vec![0.0; m * m];
    for col in 0..m {
        let diag = u[col * m + col];
        let inv_diag = diag.recip();
        if !inv_diag.is_finite() {
            return None;
        }
        y[col * m + col] = inv_diag;
        for row in (col + 1)..m {
            let mut sum = 0.0;
            for p in col..row {
                sum += u[row * m + p] * y[p * m + col];
            }
            let val = -sum / u[row * m + row];
            if !val.is_finite() {
                return None;
            }
            y[row * m + col] = val;
        }
    }
    // `C^{-1} = Y^T * Y`; computing `(i, j)` for `j <= i` and mirroring guarantees exact symmetry.
    let mut c_inv = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut sum = 0.0;
            for r in i..m {
                sum += y[r * m + i] * y[r * m + j];
            }
            if !sum.is_finite() {
                return None;
            }
            c_inv[i * m + j] = sum;
            c_inv[j * m + i] = sum;
        }
    }
    Some(c_inv)
}

/// Partition edges `(first, second, k)` into deterministic connected components.
///
/// Returns `(component_vertices, component_edge_indices)` where each component's vertex list is
/// sorted ascending.
fn connected_components(edges: &[(usize, usize, f64)]) -> Vec<(Vec<usize>, Vec<usize>)> {
    let mut adj: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    let mut vertices: Vec<usize> = Vec::new();
    for (edge_idx, &(a, b, _)) in edges.iter().enumerate() {
        adj.entry(a).or_default().push((b, edge_idx));
        adj.entry(b).or_default().push((a, edge_idx));
        vertices.push(a);
        vertices.push(b);
    }
    vertices.sort_unstable();
    vertices.dedup();

    let mut visited: HashMap<usize, bool> = vertices.iter().map(|&v| (v, false)).collect();
    let mut components = Vec::new();
    let mut queue = VecDeque::new();

    for start in vertices {
        if visited[&start] {
            continue;
        }
        visited.insert(start, true);
        queue.push_back(start);
        let mut comp_verts = Vec::new();
        let mut comp_edges = Vec::new();
        while let Some(u) = queue.pop_front() {
            comp_verts.push(u);
            if let Some(neighbors) = adj.get(&u) {
                for &(v, edge_idx) in neighbors {
                    if u < v {
                        comp_edges.push(edge_idx);
                    }
                    if !visited[&v] {
                        visited.insert(v, true);
                        queue.push_back(v);
                    }
                }
            }
        }
        comp_verts.sort_unstable();
        comp_edges.sort_unstable();
        comp_edges.dedup();
        components.push((comp_verts, comp_edges));
    }
    components
}

/// Validate that every connected component of the coupling graph `(first, second, k)` has a
/// strictly positive-definite correlation matrix.
///
/// On failure, returns `Err(last_edge_idx)` naming the highest-indexed edge in the first
/// non-positive-definite component (so deck parsers can report the line of the offending `K` card).
pub(crate) fn validate_correlation_spd(edges: &[(usize, usize, f64)]) -> Result<(), usize> {
    if edges.is_empty() {
        return Ok(());
    }
    for (verts, comp_edges) in connected_components(edges) {
        let m = verts.len();
        let local: HashMap<usize, usize> = verts
            .iter()
            .enumerate()
            .map(|(idx, &part)| (part, idx))
            .collect();
        let mut c = vec![0.0; m * m];
        for i in 0..m {
            c[i * m + i] = 1.0;
        }
        for &e_idx in &comp_edges {
            let (a, b, k) = edges[e_idx];
            let ia = local[&a];
            let ib = local[&b];
            c[ia * m + ib] = k;
            c[ib * m + ia] = k;
        }
        if cholesky_unit_diag(&c, m).is_none() {
            let offending = comp_edges.iter().copied().max().unwrap_or(0);
            return Err(offending);
        }
    }
    Ok(())
}

/// Validate that every connected component of `couplings` has a strictly positive-definite
/// inductance matrix.
pub(crate) fn validate_couplings(couplings: &[MutualCoupling]) -> Result<(), NonlinearError> {
    if couplings.is_empty() {
        return Ok(());
    }
    let edges: Vec<(usize, usize, f64)> =
        couplings.iter().map(|c| (c.first, c.second, c.k)).collect();
    if let Err(offending) = validate_correlation_spd(&edges) {
        return Err(NonlinearError::Source(format!(
            "{}: mutual inductance coupling matrix is not positive definite",
            couplings[offending].name
        )));
    }
    Ok(())
}

/// Build validated connected components with dense `L` and `Gamma = L^{-1}` matrices for all
/// coupled linear inductors in `circuit`.
pub(crate) fn build_coupled_components(
    circuit: &Circuit,
    couplings: &[MutualCoupling],
) -> Result<Vec<CoupledComponent>, NonlinearError> {
    if couplings.is_empty() {
        return Ok(Vec::new());
    }
    let edges: Vec<(usize, usize, f64)> =
        couplings.iter().map(|c| (c.first, c.second, c.k)).collect();
    let mut out = Vec::new();
    for (verts, comp_edges) in connected_components(&edges) {
        let m = verts.len();
        let local: HashMap<usize, usize> = verts
            .iter()
            .enumerate()
            .map(|(idx, &part)| (part, idx))
            .collect();
        let mut l_diag = Vec::with_capacity(m);
        let mut sqrt_l = Vec::with_capacity(m);
        for &part_idx in &verts {
            let l_val = match circuit.parts.get(part_idx).map(|p| p.element) {
                Some(Element::Inductor { henries }) => henries.into_base(),
                _ => {
                    return Err(NonlinearError::Source(format!(
                        "coupled part index {part_idx} is not a linear inductor"
                    )));
                }
            };
            if !(l_val.is_finite() && l_val > 0.0) {
                return Err(MnaError::Arithmetic.into());
            }
            l_diag.push(l_val);
            sqrt_l.push(l_val.sqrt());
        }
        let mut c = vec![0.0; m * m];
        let mut l_matrix = vec![0.0; m * m];
        for i in 0..m {
            c[i * m + i] = 1.0;
            l_matrix[i * m + i] = l_diag[i];
        }
        for &e_idx in &comp_edges {
            let edge = &couplings[e_idx];
            let ia = local[&edge.first];
            let ib = local[&edge.second];
            c[ia * m + ib] = edge.k;
            c[ib * m + ia] = edge.k;
            let mutual = edge.k * sqrt_l[ia] * sqrt_l[ib];
            l_matrix[ia * m + ib] = mutual;
            l_matrix[ib * m + ia] = mutual;
        }
        let u = cholesky_unit_diag(&c, m).ok_or_else(|| {
            let offending = comp_edges.iter().copied().max().unwrap_or(0);
            NonlinearError::Source(format!(
                "{}: mutual inductance coupling matrix is not positive definite",
                couplings[offending].name
            ))
        })?;
        let c_inv = invert_from_cholesky(&u, m).ok_or(MnaError::Arithmetic)?;
        let mut gamma = vec![0.0; m * m];
        for i in 0..m {
            for j in 0..=i {
                let val = c_inv[i * m + j] / (sqrt_l[i] * sqrt_l[j]);
                if !val.is_finite() {
                    return Err(MnaError::Arithmetic.into());
                }
                gamma[i * m + j] = val;
                gamma[j * m + i] = val;
            }
            if gamma[i * m + i] <= 0.0 {
                return Err(MnaError::Arithmetic.into());
            }
        }
        out.push(CoupledComponent {
            parts: verts,
            l_matrix,
            gamma,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triangle_non_pd_rejected_even_when_pairwise_valid() {
        // k12 = 0.8, k23 = 0.8, k13 = -0.8 -> det(C) = 1 - 3*(0.64) + 2*(0.8*0.8*-0.8) = -1.944 < 0
        let edges = [(0, 1, 0.8), (1, 2, 0.8), (0, 2, -0.8)];
        assert_eq!(validate_correlation_spd(&edges), Err(2));
    }

    #[test]
    fn triangle_pd_accepted_and_inverts_cleanly() {
        // k12 = k23 = k13 = 0.5 -> eigenvalues 2.0, 0.5, 0.5 (all positive)
        let c = [1.0, 0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 0.5, 1.0];
        let u = cholesky_unit_diag(&c, 3).expect("SPD");
        let inv = invert_from_cholesky(&u, 3).expect("invertible");
        for i in 0..3 {
            for j in 0..3 {
                let prod: f64 = (0..3).map(|p| c[i * 3 + p] * inv[p * 3 + j]).sum();
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((prod - want).abs() < 1e-14, "({i},{j}): {prod} vs {want}");
            }
        }
    }

    #[test]
    fn chain_inverse_has_nonzero_indirect_coupling() {
        // L1-L2 (k=0.5), L2-L3 (k=0.5), L1-L3 uncoupled -> C^{-1}_{02} = +0.5 != 0
        let c = [1.0, 0.5, 0.0, 0.5, 1.0, 0.5, 0.0, 0.5, 1.0];
        let u = cholesky_unit_diag(&c, 3).expect("SPD");
        let inv = invert_from_cholesky(&u, 3).expect("invertible");
        assert!((inv[2] - 0.5).abs() < 1e-14, "C^-1_02 = {}", inv[2]);
        assert_eq!(inv[2], inv[6], "exact symmetry");
    }

    #[test]
    fn boundary_coupling_near_unity_rejected() {
        assert!(validate_correlation_spd(&[(0, 1, 1.0)]).is_err());
        assert!(validate_correlation_spd(&[(0, 1, -1.0)]).is_err());
        assert!(validate_correlation_spd(&[(0, 1, 1.0 - 1e-16)]).is_err());
        assert!(validate_correlation_spd(&[(0, 1, 0.999_999)]).is_ok());
        assert!(validate_correlation_spd(&[(0, 1, 0.0)]).is_ok());
    }
}
