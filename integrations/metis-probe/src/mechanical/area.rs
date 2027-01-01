//! Exact vanishing of the three projected triangle areas for finite binary64 inputs.

use super::Triangle;
use gaia::domain::geometry::predicates::orient_2d_arr;

/// The cross product vanishes exactly when all three projected determinants
/// do. Use Gaia on the original coordinates: subtracting endpoints first can
/// overflow or round away a nonzero determinant. The parser rejects nonfinite
/// inputs before reaching this boundary.
pub(super) fn collinear(triangle: &Triangle) -> bool {
    let points = triangle
        .vertices
        .map(|p| [p.x, p.y, p.z].map(|x| x.millimetres()));
    [(0, 1), (1, 2), (2, 0)].into_iter().all(|(i, j)| {
        let [a, b, c] = points.map(|p| [p[i], p[j]]);
        orient_2d_arr(a, b, c).is_degenerate()
    })
}

#[cfg(test)]
mod tests {
    use super::super::FacetMesh;

    #[test]
    fn collinearity_survives_rounding_and_extreme_exponents() {
        for body in [
            "0 0 0 0.1 0.1 0.1 0.2 0.2 0.2",
            "0 0 0 1e200 1e200 1e200 2e200 2e200 2e200",
            "-1e308 -1e308 0 0 0 0 1e308 1e308 0",
        ] {
            let input = format!("mesh mm 1\nbody b\ntri {body}\nend");
            assert_eq!(FacetMesh::parse(&input).unwrap_err().line(), 3);
        }
        for side in ["1e-200", "5e-324", "1e308"] {
            let input = format!("mesh mm 1\nbody b\ntri 0 0 0 {side} 0 0 0 {side} 0\nend");
            assert_eq!(FacetMesh::parse(&input).unwrap().triangle_count(), 1);
        }
    }
}
