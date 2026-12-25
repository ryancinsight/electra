//! Pole-zero analysis of a linearized circuit pencil `(G + s C)` using staircase
//! Schur-complement deflation and `electra_ac::vector_fit::real_eigenvalues`.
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
    pub fn pole_zero(&self, spec: &PoleZeroSpec) -> Result<PoleZeroResult, NonlinearError> {
        let circuit = &self.net.net.circuit;
        let order = self.units[0].len();
        let m = order - 1;
        if m == 0 {
            return Err(MnaError::RankDeficient.into());
        }
        let cols = &self.units[0];
        let rows = &self.units[1];

        // Reconstruct un-normalized physical (G, C) matrices of size m x m.
        let mut g = vec![0.; m * m];
        let mut c = vec![0.; m * m];
        for st in &self.stamps {
            let r = st.row as usize;
            let col = st.column as usize;
            let scale = rows[r] / cols[col];
            g[(r - 1) * m + (col - 1)] += st.steady * scale;
            c[(r - 1) * m + (col - 1)] += st.moving * scale;
        }

        // Build input excitation vector b.
        let src_at = position(circuit.part_names.iter(), &spec.input_source).ok_or_else(|| {
            NonlinearError::Source(format!("{}: no such source", spec.input_source))
        })?;
        let part = &circuit.parts[src_at];
        let mut b = vec![0.; m];
        match (part.element, self.branches[src_at]) {
            (Element::Voltage { .. }, Some(br)) => {
                b[self.nodes + br - 1] = 1.;
            }
            (Element::Current { .. }, _) => {
                if part.positive != 0 {
                    b[part.positive - 1] = -1.;
                }
                if part.negative != 0 {
                    b[part.negative - 1] = 1.;
                }
            }
            _ => {
                return Err(NonlinearError::Source(format!(
                    "{}: not an independent source",
                    spec.input_source
                )));
            }
        }

        // Build output observation vector c_out.
        let find_node = |name: &str| -> Result<usize, NonlinearError> {
            if name == "0" || name.eq_ignore_ascii_case("gnd") {
                return Ok(0);
            }
            position(circuit.names.iter(), name)
                .ok_or_else(|| NonlinearError::Source(format!("{name}: no such node")))
        };
        let out_p = find_node(&spec.output_positive)?;
        let out_n = match spec.output_negative.as_deref() {
            Some(n) => find_node(n)?,
            None => 0,
        };
        let mut c_out = vec![0.; m];
        if out_p != 0 {
            c_out[out_p - 1] += 1.;
        }
        if out_n != 0 {
            c_out[out_n - 1] -= 1.;
        }

        // DC gain H(0) = c_out^T G^{-1} b.
        let dc_gain = {
            let mut g_lu = g.clone();
            let mut rhs = b.clone();
            solve_dense_vec(m, &mut g_lu, &mut rhs)
                .map(|x| c_out.iter().zip(&x).map(|(ci, xi)| ci * xi).sum())
        };

        let mut poles = finite_pencil_eigenvalues(m, &g, &c).ok_or(MnaError::Arithmetic)?;
        poles.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| b.im.total_cmp(&a.im)));

        // Rosenbrock system matrix for zeros: G_z = [[G, -b], [c_out^T, 0]], C_z = [[C, 0], [0, 0]].
        let mz = m + 1;
        let mut gz = vec![0.; mz * mz];
        let mut cz = vec![0.; mz * mz];
        for i in 0..m {
            for j in 0..m {
                gz[i * mz + j] = g[i * m + j];
                cz[i * mz + j] = c[i * m + j];
            }
            gz[i * mz + m] = -b[i];
            gz[m * mz + i] = c_out[i];
        }
        let mut zeros = finite_pencil_eigenvalues(mz, &gz, &cz).ok_or(MnaError::Arithmetic)?;
        zeros.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| b.im.total_cmp(&a.im)));

        Ok(PoleZeroResult {
            poles,
            zeros,
            dc_gain,
        })
    }
}

/// Finite generalized eigenvalues of `G + s C = 0` via iterative Van Dooren
/// row/column orthogonal compression followed by `electra_ac::vector_fit::real_eigenvalues`.
fn finite_pencil_eigenvalues(m: usize, g_in: &[f64], c_in: &[f64]) -> Option<Vec<Complex64>> {
    let mut cur = m;
    let mut g = g_in.to_vec();
    let mut c = c_in.to_vec();
    for _ in 0..=(2 * m) {
        if cur == 0 {
            return Some(Vec::new());
        }
        // Step 1: Compress rows of C so rows r..cur of Q^T C vanish.
        let (q, _, r) = qr_rect_left(cur, cur, &c, 0.);
        if r == 0 {
            return Some(Vec::new());
        }
        if r == cur {
            let mut c_lu = c;
            let mut rhs: Vec<f64> = g.iter().map(|v| -*v).collect();
            solve_dense_multi(cur, &mut c_lu, &mut rhs)?;
            return electra_ac::vector_fit::real_eigenvalues(cur, &mut rhs);
        }
        // Compute G_q = Q^T G and C_q = Q^T C.
        let gq = mul_qt_a(cur, &q, &g);
        let cq = mul_qt_a(cur, &q, &c);
        let g_scale = gq.iter().fold(0_f64, |mx, v| mx.max(v.abs()));

        // Step 2: Algebraic rows G2 = G_q[r..cur, 0..cur] satisfy G2 * x = 0.
        // Find orthonormal basis Z for ker(G2) via full QR on G2^T (cur x (cur - r)).
        let n_alg = cur - r;
        let mut g2_t = vec![0.; cur * n_alg];
        for i in 0..n_alg {
            for j in 0..cur {
                g2_t[j * n_alg + i] = gq[(r + i) * cur + j];
            }
        }
        let (z, _, r_g) = qr_rect_left(cur, n_alg, &g2_t, g_scale);
        let n_next = cur.saturating_sub(r_g);
        if n_next == 0 {
            return Some(Vec::new());
        }
        // Columns r_g..cur of Z span ker(G2). Project dynamic rows 0..r onto ker(G2).
        let mut g_dyn = vec![0.; r * n_next];
        let mut c_dyn = vec![0.; r * n_next];
        for i in 0..r {
            for j in 0..n_next {
                let mut gs = 0.;
                let mut cs = 0.;
                for k in 0..cur {
                    let zk = z[k * cur + (r_g + j)];
                    gs += gq[i * cur + k] * zk;
                    cs += cq[i * cur + k] * zk;
                }
                g_dyn[i * n_next + j] = gs;
                c_dyn[i * n_next + j] = cs;
            }
        }
        if r == n_next {
            g = g_dyn;
            c = c_dyn;
            cur = n_next;
        } else {
            let (g_sq, c_sq) = square_pencil(r, n_next, &g_dyn, &c_dyn)?;
            g = g_sq;
            c = c_sq;
            cur = n_next;
        }
    }
    None
}

fn mul_qt_a(n: usize, q: &[f64], a: &[f64]) -> Vec<f64> {
    let mut out = vec![0.; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.;
            for k in 0..n {
                s += q[k * n + i] * a[k * n + j];
            }
            out[i * n + j] = s;
        }
    }
    out
}

/// Full Householder QR on an `m x n` matrix (returns `m x m` orthogonal `Q` and numerical rank).
fn qr_rect_left(m: usize, n: usize, a: &[f64], min_scale: f64) -> (Vec<f64>, Vec<usize>, usize) {
    let mut r = a.to_vec();
    let mut q = vec![0.; m * m];
    for i in 0..m {
        q[i * m + i] = 1.;
    }
    let mut perm: Vec<usize> = (0..n).collect();
    let max_entry = a.iter().fold(0_f64, |mx, v| mx.max(v.abs()));
    if max_entry <= 1e-11 * min_scale || m == 0 || n == 0 {
        return (q, perm, 0);
    }
    let lim = m.min(n);
    let mut rank = 0usize;
    let mut max_diag = min_scale;
    for k in 0..lim {
        let mut best_col = k;
        let mut best_norm2 = 0.;
        for j in k..n {
            let mut s = 0.;
            for i in k..m {
                let v = r[i * n + j];
                s += v * v;
            }
            if s > best_norm2 {
                best_norm2 = s;
                best_col = j;
            }
        }
        let col_norm = best_norm2.sqrt();
        let ref_scale = if k == 0 {
            col_norm.max(min_scale)
        } else {
            max_diag
        };
        if col_norm <= 1e-11 * ref_scale.max(max_entry) {
            break;
        }
        if best_col != k {
            perm.swap(k, best_col);
            for i in 0..m {
                r.swap(i * n + k, i * n + best_col);
            }
        }
        let x0 = r[k * n + k];
        let alpha = if x0 >= 0. { -col_norm } else { col_norm };
        let len = m - k;
        let mut v = vec![0.; len];
        v[0] = x0 - alpha;
        for i in 1..len {
            v[i] = r[(k + i) * n + k];
        }
        let vn = v.iter().map(|t| t * t).sum::<f64>().sqrt();
        if vn > 0. {
            for t in &mut v {
                *t /= vn;
            }
            for j in k..n {
                let mut dot = 0.;
                for i in 0..len {
                    dot += v[i] * r[(k + i) * n + j];
                }
                let td = 2. * dot;
                for i in 0..len {
                    r[(k + i) * n + j] -= td * v[i];
                }
            }
            for i in 0..m {
                let mut dot = 0.;
                for j in 0..len {
                    dot += q[i * m + (k + j)] * v[j];
                }
                let td = 2. * dot;
                for j in 0..len {
                    q[i * m + (k + j)] -= td * v[j];
                }
            }
        }
        if k == 0 {
            max_diag = alpha.abs();
        }
        rank += 1;
    }
    (q, perm, rank)
}

/// Reduce a tall `m x n` (`m >= n`) pencil `(G, C)` to a square `n x n` pencil by selecting
/// `n` orthonormal rows spanning the active column space of `C` and `G`.
fn square_pencil(m: usize, n: usize, g: &[f64], c: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
    if m == n {
        return Some((g.to_vec(), c.to_vec()));
    }
    if m < n {
        return None;
    }
    // Concatenate [C, G] (m x 2n) and run column-pivoted QR on its transpose (2n x m)
    // to pick the n best-conditioned independent row indices of the pencil.
    let mut wide_t = vec![0.; 2 * n * m];
    for i in 0..m {
        for j in 0..n {
            wide_t[j * m + i] = c[i * n + j];
            wide_t[(n + j) * m + i] = g[i * n + j];
        }
    }
    let (_, perm, r) = qr_rect_left(2 * n, m, &wide_t, 0.);
    if r < n {
        return None;
    }
    let mut g_sq = vec![0.; n * n];
    let mut c_sq = vec![0.; n * n];
    for i in 0..n {
        let src_row = perm[i];
        for j in 0..n {
            g_sq[i * n + j] = g[src_row * n + j];
            c_sq[i * n + j] = c[src_row * n + j];
        }
    }
    Some((g_sq, c_sq))
}

fn solve_dense_vec(n: usize, a: &mut [f64], b: &mut [f64]) -> Option<Vec<f64>> {
    for k in 0..n {
        let mut pivot = k;
        let mut best = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > best {
                best = v;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= 1e-15 {
            return None;
        }
        if pivot != k {
            for j in k..n {
                a.swap(k * n + j, pivot * n + j);
            }
            b.swap(k, pivot);
        }
        let d = a[k * n + k];
        for i in (k + 1)..n {
            let f = a[i * n + k] / d;
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = vec![0.; n];
    for k in (0..n).rev() {
        let mut s = b[k];
        for j in (k + 1)..n {
            s -= a[k * n + j] * x[j];
        }
        x[k] = s / a[k * n + k];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn solve_dense_multi(n: usize, a: &mut [f64], b: &mut [f64]) -> Option<()> {
    solve_dense_rect(n, n, a, b).map(|sol| b.copy_from_slice(&sol))
}

fn solve_dense_rect(n: usize, rhs_cols: usize, a: &mut [f64], b: &mut [f64]) -> Option<Vec<f64>> {
    let max_a = a.iter().fold(0_f64, |m, v| m.max(v.abs()));
    if max_a == 0. {
        return None;
    }
    for k in 0..n {
        let mut pivot = k;
        let mut best = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > best {
                best = v;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= 1e-12 * max_a {
            return None;
        }
        if pivot != k {
            for j in k..n {
                a.swap(k * n + j, pivot * n + j);
            }
            for j in 0..rhs_cols {
                b.swap(k * rhs_cols + j, pivot * rhs_cols + j);
            }
        }
        let d = a[k * n + k];
        for i in (k + 1)..n {
            let f = a[i * n + k] / d;
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            for j in 0..rhs_cols {
                b[i * rhs_cols + j] -= f * b[k * rhs_cols + j];
            }
        }
    }
    let mut x = vec![0.; n * rhs_cols];
    for k in (0..n).rev() {
        let d = a[k * n + k];
        for col in 0..rhs_cols {
            let mut s = b[k * rhs_cols + col];
            for j in (k + 1)..n {
                s -= a[k * n + j] * x[j * rhs_cols + col];
            }
            x[k * rhs_cols + col] = s / d;
        }
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}
