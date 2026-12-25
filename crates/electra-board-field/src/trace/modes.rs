//! Spectrum of a symmetric matrix, weighted by a few fixed vectors.

/// Eigenvalues of `matrix`, each with the components of `K` vectors along its eigenvector,
/// mapped directly into the caller's output element.
///
/// Householder reduction followed by implicit QL steps. Only the upper triangle (and diagonal)
/// of `matrix` is read or updated. The eigenvectors themselves are never formed, because the
/// caller needs only these components. `None` if QL does not converge.
pub(super) fn spectrum_map<const K: usize, T>(
    n: usize,
    matrix: &mut [f64],
    mut vectors: [Vec<f64>; K],
    mut map: impl FnMut(f64, [f64; K]) -> T,
) -> Option<Vec<T>> {
    let mut diagonal = vec![0.; n];
    let mut beside = vec![0.; n];
    let mut product = vec![0.; n];
    for k in 0..n.saturating_sub(1) {
        let (done, rest) = matrix.split_at_mut((k + 1) * n);
        let reflector = &mut done[k * n + k + 1..(k + 1) * n];
        let norm = dot(reflector, reflector).sqrt();
        if norm == 0. {
            continue;
        }
        let head = reflector[0];
        let image = if head > 0. { -norm } else { norm };
        beside[k] = image;
        reflector[0] = head - image;
        // 2 / |v|² for the unnormalized reflector v.
        let scale = 1. / (norm * (norm + head.abs()));
        let product = &mut product[k + 1..];
        product.fill(0.);
        // Read only the maintained upper triangle (col >= row) for p = scale * A_sym * v.
        for (i, row) in rest.chunks_exact(n).enumerate() {
            let upper = &row[k + 1 + i..];
            let v_i = reflector[i];
            let mut sum = upper[0] * v_i;
            for ((&a, &v_j), p_j) in upper[1..]
                .iter()
                .zip(&reflector[i + 1..])
                .zip(&mut product[i + 1..])
            {
                sum += a * v_j;
                *p_j += a * v_i;
            }
            product[i] += sum;
        }
        for p in product.iter_mut() {
            *p *= scale;
        }
        let half = 0.5 * scale * dot(product, reflector);
        for (p, &v) in product.iter_mut().zip(reflector.iter()) {
            *p -= half * v;
        }
        // Symmetric rank-2 update of the maintained upper triangle only.
        for (i, row) in rest.chunks_exact_mut(n).enumerate() {
            let (v_i, p_i) = (reflector[i], product[i]);
            for ((a, &q), &u) in row[k + 1 + i..]
                .iter_mut()
                .zip(&product[i..])
                .zip(&reflector[i..])
            {
                *a -= v_i * q + p_i * u;
            }
        }
        for vector in &mut vectors {
            let tail = &mut vector[k + 1..];
            let along = scale * dot(tail, reflector);
            for (x, v) in tail.iter_mut().zip(reflector.iter()) {
                *x -= along * v;
            }
        }
    }
    for (k, d) in diagonal.iter_mut().enumerate() {
        *d = matrix[k * n + k];
    }
    ql(&mut diagonal, &mut beside, &mut vectors)?;
    Some(
        diagonal
            .into_iter()
            .enumerate()
            .map(|(k, value)| map(value, std::array::from_fn(|v| vectors[v][k])))
            .collect(),
    )
}

#[cfg(test)]
pub(super) fn spectrum<const K: usize>(
    n: usize,
    matrix: &mut [f64],
    vectors: [Vec<f64>; K],
) -> Option<Vec<(f64, [f64; K])>> {
    spectrum_map(n, matrix, vectors, |value, parts| (value, parts))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Diagonalize a tridiagonal matrix. `e[i]` couples rows `i` and `i + 1`.
fn ql(d: &mut [f64], e: &mut [f64], vectors: &mut [Vec<f64>]) -> Option<()> {
    let n = d.len();
    for low in 0..n {
        for step in 0.. {
            let split = (low..n - 1)
                .find(|&m| e[m].abs() <= f64::EPSILON * (d[m].abs() + d[m + 1].abs()))
                .unwrap_or(n - 1);
            if split == low {
                break;
            }
            if step == 60 {
                return None;
            }
            // Wilkinson's shift from the leading 2 × 2 block.
            let g = (d[low + 1] - d[low]) / (2. * e[low]);
            let r = g.hypot(1.);
            let mut g = d[split] - d[low] + e[low] / (g + r.copysign(g));
            let (mut s, mut c, mut p) = (1., 1., 0.);
            let mut underflow = false;
            for i in (low..split).rev() {
                let (f, b) = (s * e[i], c * e[i]);
                let r = f.hypot(g);
                e[i + 1] = r;
                if r == 0. {
                    d[i + 1] -= p;
                    e[split] = 0.;
                    underflow = true;
                    break;
                }
                (s, c) = (f / r, g / r);
                g = d[i + 1] - p;
                let t = (d[i] - g) * s + 2. * c * b;
                p = s * t;
                d[i + 1] = g + p;
                g = c * t - b;
                for v in vectors.iter_mut() {
                    let (x, y) = (v[i], v[i + 1]);
                    v[i + 1] = s * x + c * y;
                    v[i] = c * x - s * y;
                }
            }
            if !underflow {
                d[low] -= p;
                e[low] = g;
                e[split] = 0.;
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_similarity_spectrum_check(n: usize) {
        let step = std::f64::consts::PI / (n + 1) as f64;
        let value = |k: usize| 2. - 2. * (k as f64 * step).cos();
        let mode =
            |i: usize, k: usize| (2. / (n + 1) as f64).sqrt() * ((i * k) as f64 * step).sin();
        // Reflect the matrix so that it is full, and poison the strictly lower triangle
        // with NaN to prove Householder reduction only reads/updates the upper triangle.
        let w: Vec<f64> = (0..n).map(|i| 1. + (i * i % 7) as f64).collect();
        let scale = 2. / dot(&w, &w);
        let turned: Vec<f64> = (0..n * n)
            .map(|at| {
                let (i, k) = (at / n, at % n + 1);
                let along: f64 = (0..n).map(|j| w[j] * mode(j + 1, k)).sum();
                mode(i + 1, k) - scale * along * w[i]
            })
            .collect();
        let mut matrix = vec![f64::NAN; n * n];
        for i in 0..n {
            for j in i..n {
                let entry: f64 = (0..n)
                    .map(|k| value(k + 1) * turned[i * n + k] * turned[j * n + k])
                    .sum();
                matrix[i * n + j] = entry;
            }
        }
        let probe: Vec<f64> = (0..n).map(|i| i as f64 - 3.5).collect();
        let mut found = spectrum(n, &mut matrix, [probe.clone()]).unwrap();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let probe_norm = dot(&probe, &probe).sqrt();
        for (k, (eigenvalue, [part])) in (1..).zip(found) {
            let diff = (eigenvalue - value(k)).abs();
            assert!(
                diff < 1e-12,
                "n={n} k={k} actual={eigenvalue} expected={} diff={diff:e}",
                value(k)
            );
            let expected: f64 = (0..n).map(|i| probe[i] * turned[i * n + (k - 1)]).sum();
            let pdiff = (part.abs() - expected.abs()).abs();
            assert!(
                pdiff < 1e-12 * probe_norm.max(1.),
                "n={n} k={k} part={} expected={expected} pdiff={pdiff:e}",
                part
            );
        }
    }

    /// A path graph: eigenvalues 2 − 2 cos(kπ/(n + 1)), eigenvectors sin(ikπ/(n + 1)).
    #[test]
    fn recovers_a_known_spectrum_after_a_dense_similarity() {
        dense_similarity_spectrum_check(23);
    }

    #[test]
    fn recovers_a_known_spectrum_at_large_n_upper_triangle_only() {
        dense_similarity_spectrum_check(400);
    }
}
