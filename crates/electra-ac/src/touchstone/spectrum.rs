use super::{Complex64, finite};

/// Largest singular value `σ_max(S)` of an `n × n` complex matrix via maximum-pivot Jacobi
/// eigendecomposition of the real symmetric `2n × 2n` representation of `(S / scale)^H (S / scale)`.
pub(crate) fn matrix_max_singular_value(n: usize, s: &[Complex64]) -> f64 {
    if n == 0 || s.len() != n * n || !finite(s) {
        return f64::NAN;
    }
    let scale = s
        .iter()
        .map(|z| z.re.abs().max(z.im.abs()))
        .fold(0.0_f64, f64::max);
    if scale == 0.0 {
        return 0.0;
    }
    let m = 2 * n;
    let mut h = vec![0.; m * m];
    for i in 0..n {
        for j in 0..n {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..n {
                let sik = s[k * n + i];
                let skj = s[k * n + j];
                let sik_s = Complex64::new(sik.re / scale, -sik.im / scale);
                let skj_s = Complex64::new(skj.re / scale, skj.im / scale);
                sum += sik_s * skj_s;
            }
            h[i * m + j] = sum.re;
            h[(i + n) * m + (j + n)] = sum.re;
            h[i * m + (j + n)] = -sum.im;
            h[(i + n) * m + j] = sum.im;
        }
    }
    let max_ev = jacobi_max_eigenvalue(m, &mut h);
    if max_ev.is_nan() {
        return f64::NAN;
    }
    max_ev.max(0.0).sqrt() * scale
}

/// Maximum-pivot Jacobi eigensolver returning the largest eigenvalue of a real symmetric `n × n` matrix.
fn jacobi_max_eigenvalue(n: usize, a: &mut [f64]) -> f64 {
    let mut diag_scale = 0.0_f64;
    for i in 0..n {
        let d = a[i * n + i];
        if d.is_nan() {
            return f64::NAN;
        }
        diag_scale = diag_scale.max(d.abs());
    }
    // Gershgorin bounds each residual row sum by (n-1) max |a_ij|.
    // Stop only below one unit roundoff at the initial diagonal scale.
    let off_tol = (0.5 * f64::EPSILON / ((n - 1) as f64)) * diag_scale;
    let mut converged = false;
    for _ in 0..(12 * n * n).max(32) {
        let mut p = 0;
        let mut q = 1;
        let mut max_off = 0_f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let v = a[i * n + j].abs();
                if v.is_nan() {
                    return f64::NAN;
                }
                if v > max_off {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if max_off <= off_tol {
            converged = true;
            break;
        }
        let app = a[p * n + p];
        let aqq = a[q * n + q];
        let apq = a[p * n + q];
        let phi = 0.5 * (2. * apq).atan2(aqq - app);
        let (s, c) = phi.sin_cos();
        for i in 0..n {
            if i != p && i != q {
                let aip = a[i * n + p];
                let aiq = a[i * n + q];
                a[i * n + p] = c * aip - s * aiq;
                a[p * n + i] = a[i * n + p];
                a[i * n + q] = s * aip + c * aiq;
                a[q * n + i] = a[i * n + q];
            }
        }
        a[p * n + p] = c * c * app - 2. * s * c * apq + s * s * aqq;
        a[q * n + q] = s * s * app + 2. * s * c * apq + c * c * aqq;
        a[p * n + q] = 0.;
        a[q * n + p] = 0.;
    }
    if !converged {
        return f64::NAN;
    }
    let mut max_ev = f64::NEG_INFINITY;
    for i in 0..n {
        let v = a[i * n + i];
        if v.is_nan() {
            return f64::NAN;
        }
        if v > max_ev {
            max_ev = v;
        }
    }
    max_ev
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r8_1_jacobi_propagates_diagonal_nan_and_handles_mixed_scale_singular_values() {
        let mut mat = [f64::NAN, 0.0, 0.0, 1.0];
        assert!(jacobi_max_eigenvalue(2, &mut mat).is_nan());

        let mixed = [
            Complex64::new(1e150, 0.0),
            Complex64::new(1e-150, 0.0),
            Complex64::new(1e-150, 0.0),
            Complex64::new(1e-150, 0.0),
        ];
        let sv = matrix_max_singular_value(2, &mixed);
        assert!(
            sv.is_finite() && (sv - 1e150).abs() / 1e150 < 1e-12,
            "expected sigma_max = 1e150 for mixed-scale matrix, got {sv}"
        );
    }
}
