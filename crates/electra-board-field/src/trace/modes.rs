//! Spectrum of a symmetric matrix, weighted by a few fixed vectors.

/// Eigenvalues of `matrix`, each with the components of `K` vectors along its eigenvector.
///
/// Householder reduction followed by implicit QL steps. The eigenvectors themselves are never
/// formed, because the caller needs only these components. `None` if QL does not converge.
pub(super) fn spectrum<const K: usize>(
    n: usize,
    matrix: &mut [f64],
    mut vectors: [Vec<f64>; K],
) -> Option<Vec<(f64, [f64; K])>> {
    let mut diagonal = vec![0.; n];
    let mut beside = vec![0.; n];
    let mut product = vec![0.; n];
    for k in 0..n.saturating_sub(1) {
        let (done, rest) = matrix.split_at_mut((k + 1) * n);
        let reflector = &mut done[k * n + k + 1..(k + 1) * n];
        diagonal[k] = 0.;
        let norm = reflector.iter().map(|v| v * v).sum::<f64>().sqrt();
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
        for (p, row) in product.iter_mut().zip(rest.chunks_exact(n)) {
            *p = scale * dot(&row[k + 1..], reflector);
        }
        let half = 0.5 * scale * dot(product, reflector);
        for (p, v) in product.iter_mut().zip(reflector.iter()) {
            *p -= half * v;
        }
        for (i, row) in rest.chunks_exact_mut(n).enumerate() {
            let (v, p) = (reflector[i], product[i]);
            for ((a, &q), &u) in row[k + 1..]
                .iter_mut()
                .zip(product.iter())
                .zip(reflector.iter())
            {
                *a -= v * q + p * u;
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
            .map(|(k, value)| (value, std::array::from_fn(|v| vectors[v][k])))
            .collect(),
    )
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

    /// A path graph: eigenvalues 2 − 2 cos(kπ/(n + 1)), eigenvectors sin(ikπ/(n + 1)).
    #[test]
    fn recovers_a_known_spectrum_after_a_dense_similarity() {
        let n = 23;
        let step = std::f64::consts::PI / (n + 1) as f64;
        let value = |k: usize| 2. - 2. * (k as f64 * step).cos();
        let mode =
            |i: usize, k: usize| (2. / (n + 1) as f64).sqrt() * ((i * k) as f64 * step).sin();
        // Reflect the matrix so that it is full.
        let w: Vec<f64> = (0..n).map(|i| 1. + (i * i % 7) as f64).collect();
        let scale = 2. / dot(&w, &w);
        let turned = |i: usize, k: usize| {
            let along: f64 = (0..n).map(|j| w[j] * mode(j + 1, k)).sum();
            mode(i + 1, k) - scale * along * w[i]
        };
        let mut matrix: Vec<f64> = (0..n * n)
            .map(|at| {
                (1..=n)
                    .map(|k| value(k) * turned(at / n, k) * turned(at % n, k))
                    .sum()
            })
            .collect();
        let probe: Vec<f64> = (0..n).map(|i| i as f64 - 3.5).collect();
        let mut found = spectrum(n, &mut matrix, [probe.clone()]).unwrap();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (k, (eigenvalue, [part])) in (1..).zip(found) {
            assert!((eigenvalue - value(k)).abs() < 1e-13, "{k}");
            let expected: f64 = (0..n).map(|i| probe[i] * turned(i, k)).sum();
            assert!((part.abs() - expected.abs()).abs() < 1e-11, "{k}");
        }
    }
}
