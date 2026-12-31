//! Discrete-time cycle-by-cycle timing feedback loop analysis, synthesis, and robustness.
use electra_ac::{Complex64, vector_fit::real_eigenvalues};
use std::f64::consts::{FRAC_PI_2, PI};
use tyche_core::propagate_covariance;

/// Change of each reading (row) for a change of each time (column) in the real circuit, and the
/// change of each time (row) that the controller makes for an error of each reading (column).
///
/// A controller that divides each error by the slope of its own reading leaves out that a change
/// of one time moves the readings after it. The rest of one round is `1 - p K S` of the error
/// before, with the part `p` of the correction that is applied, and grows if that matrix has an
/// eigenvalue beyond one. A run from the right times does not show this, because its errors are
/// zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Correction<const N: usize> {
    /// `S`, from small changes of the times of a run.
    pub effect: [[f64; N]; N],
    /// `K`, of the controller.
    pub gain: [[f64; N]; N],
}

/// Minimax-optimal scalar damping factor `part` minimizing `rho(I - part * K * S)`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct OptimalDamping {
    /// Optimal damping factor `p* in (0, largest_part)`.
    pub part: f64,
    /// Minimum achievable spectral radius `rho* = rho(I - p* K S) < 1`.
    pub spectral_radius: f64,
    /// Stability ceiling `largest_part()` above which the undelayed loop diverges.
    pub largest_part: f64,
    /// Relative gain margin `largest_part / part > 1`.
    pub gain_margin_ratio: f64,
    /// Approximate cycles to decay error by `1/e`: `-1 / ln(spectral_radius)` (`0.0` for deadbeat).
    pub settling_cycles: f64,
}

/// Steady-state white reading-noise propagation through `e_{k+1} = (I - p K S) e_k - p K w_k`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct NoisePropagation<const N: usize> {
    /// Steady-state covariance matrix `P` satisfying `P = A P A^T + Q`.
    pub timing_covariance: [[f64; N]; N],
    /// Per-channel steady-state RMS timing jitter `sqrt(P_ii)`.
    pub timing_rms: [f64; N],
    /// Per-channel steady-state RMS residual reading error `sqrt((S P S^T)_ii)`.
    pub reading_rms: [f64; N],
    /// Maximum timing RMS across all `N` channels.
    pub max_timing_rms: f64,
    /// Worst-case reading RMS amplification `max_i (reading_rms[i] / reading_sigma[i])`.
    pub noise_amplification: f64,
}

/// Frequency-domain and multi-corner robustness margins of a delayed discrete-time timing loop.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct RobustMargin {
    /// Nominal delayed spectral radius `rest_delayed(part, delay)`.
    pub nominal_rest: f64,
    /// Worst-case delayed spectral radius across nominal and all supplied corner plants.
    pub worst_corner_rest: f64,
    /// Index into `corners` of the worst corner (if `corners` is non-empty).
    pub worst_corner_index: Option<usize>,
    /// Peak singular value `||G_d||_inf = sup_theta sigma_max((e^{jd theta}(e^{j theta}-1)I + pKS)^-1 (-pK))`.
    pub h_inf_gain: f64,
    /// Digital angular frequency `theta in [0, pi]` (rad/cycle) where `||G_d||_inf` peaks.
    pub peak_theta_rad: f64,
    /// Small-gain additive plant-perturbation stability margin `1 / ||G_d||_inf`.
    pub additive_margin: f64,
    /// Peak discrete-time sensitivity `M_s = sup_theta sigma_max(S_d(e^{j theta}))`.
    pub peak_sensitivity: f64,
    /// Peak complementary sensitivity `M_t = sup_theta sigma_max(T_d(e^{j theta}))`.
    pub peak_complementary_sensitivity: f64,
    /// True when nominal and every supplied corner plant satisfy `rest < 1.0`.
    pub all_corners_stable: bool,
}

/// Dimension-erased discrete-time timing-loop audit summary for design review.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct DiscreteLoopAudit {
    /// Loop dimension `N`.
    pub dimension: usize,
    /// Configured scalar damping factor `part`.
    pub part: f64,
    /// Configured pipeline/measurement cycle delay `d`.
    pub delay: usize,
    /// Delayed spectral radius `rest_delayed(part, delay)`.
    pub spectral_radius: f64,
    /// Delayed stability ceiling `largest_part_delayed(delay)`.
    pub largest_part_delayed: Option<f64>,
    /// Maximum stabilizing cycle delay at `part`.
    pub max_delay: Option<usize>,
    /// Undelayed minimax-optimal damping summary.
    pub optimal: Option<OptimalDamping>,
    /// Frequency-domain and multi-corner robustness margins.
    pub robust: Option<RobustMargin>,
    /// Maximum steady-state RMS timing jitter across channels (if `reading_sigma` supplied).
    pub max_timing_rms: Option<f64>,
    /// Worst-case reading noise amplification (if `reading_sigma` supplied).
    pub noise_amplification: Option<f64>,
}

/// Solve `A X = B` for `N x N` real matrices using partial-pivoted Gaussian elimination (LU).
fn solve_real_lu<const N: usize>(
    mut a: [[f64; N]; N],
    mut b: [[f64; N]; N],
) -> Option<[[f64; N]; N]> {
    let norm = a.iter().flatten().fold(0.0_f64, |acc, &v| {
        if v.is_finite() {
            acc.max(v.abs())
        } else {
            f64::NAN
        }
    });
    if !(norm.is_finite() && norm > 0.) {
        return None;
    }
    let tol = 1e-13 * norm;
    for k in 0..N {
        let mut piv = k;
        let mut best = a[k][k].abs();
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            let v = row[k].abs();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if !(best.is_finite() && best > tol) {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            b.swap(k, piv);
        }
        let diag = a[k][k];
        let (upper_a, lower_a) = a.split_at_mut(k + 1);
        let (upper_b, lower_b) = b.split_at_mut(k + 1);
        let piv_a = &upper_a[k];
        let piv_b = &upper_b[k];
        for (row_a, row_b) in lower_a.iter_mut().zip(lower_b.iter_mut()) {
            let f = row_a[k] / diag;
            row_a[k] = 0.;
            for (dst, &src) in row_a[k + 1..].iter_mut().zip(&piv_a[k + 1..]) {
                *dst -= f * src;
            }
            for (dst, &src) in row_b.iter_mut().zip(piv_b.iter()) {
                *dst -= f * src;
            }
        }
    }
    let mut x = [[0.; N]; N];
    for i in (0..N).rev() {
        let diag = a[i][i];
        for col in 0..N {
            let mut sum = b[i][col];
            for j in (i + 1)..N {
                sum -= a[i][j] * x[j][col];
            }
            let val = sum / diag;
            if !val.is_finite() {
                return None;
            }
            x[i][col] = val;
        }
    }
    Some(x)
}

/// Solve `A X = B` for symmetric positive-definite `N x N` matrix `A` via Cholesky `A = L L^T`.
fn solve_spd_cholesky<const N: usize>(a: [[f64; N]; N], b: [[f64; N]; N]) -> Option<[[f64; N]; N]> {
    let mut l = [[0.; N]; N];
    for i in 0..N {
        for j in 0..=i {
            let sum = a[i][j]
                - l[i][..j]
                    .iter()
                    .zip(&l[j][..j])
                    .map(|(x, y)| x * y)
                    .sum::<f64>();
            if i == j {
                if !(sum.is_finite() && sum > 0.) {
                    return None;
                }
                l[i][j] = sum.sqrt();
            } else {
                let val = sum / l[j][j];
                if !val.is_finite() {
                    return None;
                }
                l[i][j] = val;
            }
        }
    }
    // Forward substitution L Y = B.
    let mut y = [[0.; N]; N];
    for i in 0..N {
        for col in 0..N {
            let mut sum = b[i][col];
            for k in 0..i {
                sum -= l[i][k] * y[k][col];
            }
            let val = sum / l[i][i];
            if !val.is_finite() {
                return None;
            }
            y[i][col] = val;
        }
    }
    // Backward substitution L^T X = Y.
    let mut x = [[0.; N]; N];
    for i in (0..N).rev() {
        for col in 0..N {
            let mut sum = y[i][col];
            for k in (i + 1)..N {
                sum -= l[k][i] * x[k][col];
            }
            let val = sum / l[i][i];
            if !val.is_finite() {
                return None;
            }
            x[i][col] = val;
        }
    }
    Some(x)
}

/// Solve `A X = B` for `N x N` complex matrices via partial-pivoted Gaussian elimination.
fn solve_complex<const N: usize>(
    mut a: [[Complex64; N]; N],
    mut b: [[Complex64; N]; N],
) -> Option<[[Complex64; N]; N]> {
    let norm = a.iter().flatten().fold(0.0_f64, |acc, z| acc.max(z.norm()));
    if !(norm.is_finite() && norm > 0.) {
        return None;
    }
    let tol = 1e-14 * norm;
    for k in 0..N {
        let mut piv = k;
        let mut best = a[k][k].norm();
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            let v = row[k].norm();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if !(best.is_finite() && best > tol) {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            b.swap(k, piv);
        }
        let diag = a[k][k];
        let (upper_a, lower_a) = a.split_at_mut(k + 1);
        let (upper_b, lower_b) = b.split_at_mut(k + 1);
        let piv_a = &upper_a[k];
        let piv_b = &upper_b[k];
        for (row_a, row_b) in lower_a.iter_mut().zip(lower_b.iter_mut()) {
            let f = row_a[k] / diag;
            row_a[k] = Complex64::new(0., 0.);
            for (dst, &src) in row_a[k + 1..].iter_mut().zip(&piv_a[k + 1..]) {
                *dst -= f * src;
            }
            for (dst, &src) in row_b.iter_mut().zip(piv_b.iter()) {
                *dst -= f * src;
            }
        }
    }
    let mut x = [[Complex64::new(0., 0.); N]; N];
    for i in (0..N).rev() {
        let diag = a[i][i];
        for col in 0..N {
            let mut sum = b[i][col];
            for j in (i + 1)..N {
                sum -= a[i][j] * x[j][col];
            }
            let val = sum / diag;
            if !val.is_finite() {
                return None;
            }
            x[i][col] = val;
        }
    }
    Some(x)
}

/// Largest singular value `sigma_max(M) = sqrt(lambda_max(M^H M))` of an `N x N` complex matrix.
fn max_singular_value<const N: usize>(m: &[[Complex64; N]; N]) -> Option<f64> {
    if N == 0 {
        return None;
    }
    if N == 1 {
        let s = m[0][0].norm();
        return s.is_finite().then_some(s);
    }
    // Form Hermitian PSD H = M^H M and embed into 2N x 2N real symmetric block matrix
    // [[Re(H), -Im(H)], [Im(H), Re(H)]] whose eigenvalues are those of H (each doubled).
    let two_n = 2 * N;
    let mut block = vec![0.0_f64; two_n * two_n];
    for i in 0..N {
        for j in 0..N {
            let mut sum = Complex64::new(0., 0.);
            for row in m {
                sum += row[i].conj() * row[j];
            }
            if !sum.is_finite() {
                return None;
            }
            block[i * two_n + j] = sum.re;
            block[i * two_n + (N + j)] = -sum.im;
            block[(N + i) * two_n + j] = sum.im;
            block[(N + i) * two_n + (N + j)] = sum.re;
        }
    }
    let eigs = real_eigenvalues(two_n, &mut block)?;
    let lam_max = eigs.iter().map(|z| z.re).fold(0.0_f64, f64::max);
    lam_max.is_finite().then(|| lam_max.max(0.).sqrt())
}

fn mat_mul_real<const N: usize>(a: &[[f64; N]; N], b: &[[f64; N]; N]) -> [[f64; N]; N] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..N).map(|k| a[i][k] * b[k][j]).sum()))
}

fn mat_all_finite<const N: usize>(m: &[[f64; N]; N]) -> bool {
    m.iter().flatten().all(|v| v.is_finite())
}

fn solve_tikhonov<const N: usize>(s: [[f64; N]; N], lambda: f64) -> Option<[[f64; N]; N]> {
    if N == 0 || !mat_all_finite(&s) || !(lambda.is_finite() && lambda >= 0.) {
        return None;
    }
    if lambda == 0. {
        let eye: [[f64; N]; N] =
            std::array::from_fn(|i| std::array::from_fn(|j| f64::from(u8::from(i == j))));
        return solve_real_lu(s, eye);
    }
    let st: [[f64; N]; N] = std::array::from_fn(|i| std::array::from_fn(|j| s[j][i]));
    let mut a = mat_mul_real(&st, &s);
    for (i, row) in a.iter_mut().enumerate() {
        row[i] += lambda;
    }
    solve_spd_cholesky(a, st)
}

impl<const N: usize> Correction<N> {
    /// Eigenvalues of `K S` and its Frobenius norm. `None` if an entry is not finite or `N == 0`.
    fn roots(&self) -> Option<(Vec<Complex64>, f64)> {
        if N == 0 || !mat_all_finite(&self.effect) || !mat_all_finite(&self.gain) {
            return None;
        }
        let product =
            |i: usize, j: usize| (0..N).map(|k| self.gain[i][k] * self.effect[k][j]).sum();
        let mut m: Vec<f64> = (0..N * N).map(|n| product(n / N, n % N)).collect();
        let norm = m.iter().fold(0f64, |a, x| a.hypot(*x));
        if !norm.is_finite() {
            return None;
        }
        Some((real_eigenvalues(N, &mut m)?, norm))
    }

    /// Synthesize a Tikhonov-regularized decoupling controller `K = (S^T S + lambda I)^-1 S^T`.
    ///
    /// Uses direct partial-pivoted LU on `S K = I` when `lambda == 0` (avoiding squaring the
    /// condition number), and Cholesky factorization on `S^T S + lambda I` when `lambda > 0`.
    #[must_use]
    pub fn regularized(effect: [[f64; N]; N], lambda: f64) -> Option<Self> {
        let gain = solve_tikhonov(effect, lambda)?;
        Some(Self { effect, gain })
    }

    /// Synthesize a dimensionless noise- and step-weighted Tikhonov controller using
    /// `S_tilde[i][j] = S[i][j] * step_scale[j] / reading_sigma[i]`.
    ///
    /// Minimizes `||diag(1/sigma_y) (S du - dy)||_2^2 + lambda ||diag(1/tau) du||_2^2`, properly
    /// balancing mixed physical units (e.g. volts, amperes, nanoseconds) and noisy channels.
    #[must_use]
    pub fn noise_weighted(
        effect: [[f64; N]; N],
        reading_sigma: [f64; N],
        step_scale: [f64; N],
        lambda: f64,
    ) -> Option<Self> {
        if N == 0
            || !mat_all_finite(&effect)
            || !(lambda.is_finite() && lambda >= 0.)
            || !reading_sigma.iter().all(|v| v.is_finite() && *v > 0.)
            || !step_scale.iter().all(|v| v.is_finite() && *v > 0.)
        {
            return None;
        }
        let s_tilde: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| effect[i][j] * step_scale[j] / reading_sigma[i])
        });
        let k_tilde = solve_tikhonov(s_tilde, lambda)?;
        let gain: [[f64; N]; N] = std::array::from_fn(|j| {
            std::array::from_fn(|i| k_tilde[j][i] * step_scale[j] / reading_sigma[i])
        });
        mat_all_finite(&gain).then_some(Self { effect, gain })
    }

    /// Factor by which the error falls from round to round in the end, at the part `part`. One or
    /// more does not come to rest. It is the spectral radius of `1 - part K S`, and infinite if an
    /// entry is not finite.
    #[must_use]
    pub fn rest(&self, part: f64) -> f64 {
        let one = Complex64::new(1., 0.);
        match self.roots().filter(|_| part.is_finite()) {
            Some((roots, _)) => roots
                .iter()
                .map(|x| (one - *x * part).norm())
                .fold(0., f64::max),
            None => f64::INFINITY,
        }
    }

    /// Bound of the parts of the correction with which the loop comes to rest: every part above
    /// zero and below it does. `None` if no part does (including `N == 0`). Then the correction
    /// makes some error larger, or it leaves some combination of the times as it is. A combination
    /// that is left out twice over can hide in rounding, about 1e-8 of the largest correction.
    ///
    /// ```
    /// use electra_circuit::transient::circuit::qualify::Correction;
    /// // The second reading also follows the first time, and the first reading the second time.
    /// let effect = [[1., 1.5], [1.5, 1.]];
    /// let own = [[1., 0.], [0., 1.]];
    /// assert_eq!(Correction { effect, gain: own }.largest_part(), None);
    /// let gain = [[-0.8, 1.2], [1.2, -0.8]]; // the inverse
    /// let part = Correction { effect, gain }.largest_part().unwrap();
    /// assert!((part - 2.).abs() < 1e-9);
    /// ```
    #[must_use]
    pub fn largest_part(&self) -> Option<f64> {
        let (roots, norm) = self.roots()?;
        if roots.is_empty() || roots.iter().any(|x| x.re <= 1e-12 * norm) {
            return None;
        }
        Some(
            roots
                .iter()
                .map(|x| 2. * x.re / x.norm_sqr())
                .fold(f64::INFINITY, f64::min),
        )
    }

    /// Exact minimax-optimal damping factor `p* in (0, largest_part)` minimizing the spectral
    /// radius `max_i |1 - p * lambda_i|` via exact `O(N^2)` piecewise-quadratic convex
    /// minimization.
    ///
    /// Returns `None` if the loop cannot be stabilized by any positive scalar `p`.
    #[must_use]
    pub fn optimal_part(&self) -> Option<OptimalDamping> {
        let (roots, norm) = self.roots()?;
        if roots.is_empty() || roots.iter().any(|x| x.re <= 1e-12 * norm) {
            return None;
        }
        let largest = roots
            .iter()
            .map(|x| 2. * x.re / x.norm_sqr())
            .fold(f64::INFINITY, f64::min);
        if !(largest.is_finite() && largest > 0.) {
            return None;
        }

        // For each eigenvalue lambda_i, |1 - p lambda_i|^2 = c_i p^2 - 2 a_i p + 1.
        // The global minimum of max_i |1 - p lambda_i| lies at a parabola vertex a_i / c_i or a
        // pairwise intersection 2(a_i - a_j) / (c_i - c_j) inside (0, largest).
        let coeffs: Vec<(f64, f64)> = roots.iter().map(|z| (z.re, z.norm_sqr())).collect();
        let eval_rho = |p: f64| -> f64 {
            roots
                .iter()
                .map(|z| (1.0 - p * z.re).hypot(p * z.im))
                .fold(0.0_f64, f64::max)
        };

        let mut best_p = 0.5 * largest;
        let mut best_rho = eval_rho(best_p);
        let mut try_candidate = |p: f64| {
            if p.is_finite() && p > 0. && p < largest {
                let rho = eval_rho(p);
                if rho < best_rho {
                    best_rho = rho;
                    best_p = p;
                }
            }
        };

        for (i, &(ai, ci)) in coeffs.iter().enumerate() {
            try_candidate(ai / ci);
            for &(aj, cj) in &coeffs[i + 1..] {
                let dc = ci - cj;
                if dc.abs() > 1e-15 * ci.max(cj) {
                    try_candidate(2. * (ai - aj) / dc);
                }
            }
        }

        let rho = best_rho;
        let settling_cycles = if rho <= 1e-15 {
            0.0
        } else if rho < 1.0 {
            -rho.ln().recip()
        } else {
            f64::INFINITY
        };
        Some(OptimalDamping {
            part: best_p,
            spectral_radius: rho,
            largest_part: largest,
            gain_margin_ratio: largest / best_p,
            settling_cycles,
        })
    }

    /// Steady-state white reading-noise covariance and RMS jitter under
    /// `e_{k+1} = (I - part * K * S) e_k - part * K * w_k`.
    ///
    /// Uses [`tyche_core::propagate_covariance`] and up to 64 steps of Smith's quadratic
    /// Lyapunov doubling (`P = A P A^T + Q`). Returns `None` if the loop is unstable (`rest >= 1`),
    /// doubling fails to converge, `N == 0`, or any input is invalid.
    #[must_use]
    pub fn noise_rms(&self, part: f64, reading_sigma: [f64; N]) -> Option<NoisePropagation<N>> {
        if N == 0
            || !part.is_finite()
            || !reading_sigma.iter().all(|s| s.is_finite() && *s >= 0.)
            || self.rest(part) >= 1.0
        {
            return None;
        }
        let ks = mat_mul_real(&self.gain, &self.effect);
        let a: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| f64::from(u8::from(i == j)) - part * ks[i][j])
        });
        let b: [[f64; N]; N] =
            std::array::from_fn(|i| std::array::from_fn(|j| -part * self.gain[i][j]));
        let sigma_y: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == j {
                    reading_sigma[i] * reading_sigma[i]
                } else {
                    0.
                }
            })
        });

        let mut p = propagate_covariance::<f64, N, N>(&b, &sigma_y).ok()?;
        let mut a_pow = a;
        let mut converged = false;
        for _ in 0..64 {
            let term = propagate_covariance::<f64, N, N>(&a_pow, &p).ok()?;
            let mut max_diff = 0.0_f64;
            let mut max_val = 0.0_f64;
            for i in 0..N {
                for j in 0..N {
                    let next = p[i][j] + term[i][j];
                    if !next.is_finite() {
                        return None;
                    }
                    max_diff = max_diff.max(term[i][j].abs());
                    max_val = max_val.max(next.abs());
                    p[i][j] = next;
                }
            }
            // Enforce exact symmetry for tyche_core::validate_covariance on next doubling step.
            for i in 0..N {
                let (head, tail) = p.split_at_mut(i + 1);
                for (offset, row_j) in tail.iter_mut().enumerate() {
                    let j = i + 1 + offset;
                    let sym = 0.5 * (head[i][j] + row_j[i]);
                    head[i][j] = sym;
                    row_j[i] = sym;
                }
            }
            a_pow = mat_mul_real(&a_pow, &a_pow);
            let a_norm = a_pow
                .iter()
                .flatten()
                .fold(0.0_f64, |acc, v| acc.max(v.abs()));
            if !a_norm.is_finite() {
                return None;
            }
            if max_diff <= 1e-13 * max_val.max(1.0) && a_norm <= 1e-14 {
                converged = true;
                break;
            }
        }
        if !converged {
            return None;
        }

        let p_y = propagate_covariance::<f64, N, N>(&self.effect, &p).ok()?;
        let timing_rms: [f64; N] = std::array::from_fn(|i| p[i][i].max(0.).sqrt());
        let reading_rms: [f64; N] = std::array::from_fn(|i| p_y[i][i].max(0.).sqrt());
        let max_timing_rms = timing_rms.iter().copied().fold(0.0_f64, f64::max);
        let noise_amplification = reading_rms
            .iter()
            .zip(&reading_sigma)
            .filter_map(|(&r, &s)| (s > 0.).then_some(r / s))
            .fold(0.0_f64, f64::max);

        Some(NoisePropagation {
            timing_covariance: p,
            timing_rms,
            reading_rms,
            max_timing_rms,
            noise_amplification,
        })
    }

    /// Steady-state white reading-noise covariance and RMS jitter under the `delay`-cycle
    /// delayed loop `e_{k+1} = e_k - part * K * S * e_{k-d} - part * K * w_{k-d}`.
    ///
    /// For `delay == 0`, equals [`Self::noise_rms`]. For `delay > 0`, solves the augmented
    /// `N * (delay + 1)`-dimensional discrete Lyapunov equation via Smith's quadratic doubling
    /// and extracts the top-left `N x N` steady-state covariance block `E[e_k e_k^T]`.
    /// Returns `None` if `rest_delayed(part, delay) >= 1.0`, `N == 0`, or any input is invalid.
    #[must_use]
    pub fn noise_rms_delayed(
        &self,
        part: f64,
        delay: usize,
        reading_sigma: [f64; N],
    ) -> Option<NoisePropagation<N>> {
        if delay == 0 {
            return self.noise_rms(part, reading_sigma);
        }
        if N == 0 || !part.is_finite() || !reading_sigma.iter().all(|s| s.is_finite() && *s >= 0.) {
            return None;
        }
        let rho = self.rest_delayed(part, delay);
        if !(rho.is_finite() && rho < 1.0) {
            return None;
        }
        let dim = delay.checked_add(1)?.checked_mul(N)?;
        let entries = dim.checked_mul(dim)?;

        let ks = mat_mul_real(&self.gain, &self.effect);
        let mut a_pow = vec![0.0_f64; entries];
        for i in 0..N {
            a_pow[i * dim + i] = 1.0;
            for j in 0..N {
                let v = -part * ks[i][j];
                if !v.is_finite() {
                    return None;
                }
                a_pow[i * dim + (delay * N + j)] = v;
            }
        }
        for r in 1..=delay {
            let row_off = r * N;
            let col_off = (r - 1) * N;
            for i in 0..N {
                a_pow[(row_off + i) * dim + (col_off + i)] = 1.0;
            }
        }

        let b: [[f64; N]; N] =
            std::array::from_fn(|i| std::array::from_fn(|j| -part * self.gain[i][j]));
        let sigma_y: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == j {
                    reading_sigma[i] * reading_sigma[i]
                } else {
                    0.
                }
            })
        });
        let q0 = propagate_covariance::<f64, N, N>(&b, &sigma_y).ok()?;

        let mut p = vec![0.0_f64; entries];
        for i in 0..N {
            for j in 0..N {
                p[i * dim + j] = q0[i][j];
            }
        }

        let mut tmp = vec![0.0_f64; entries];
        let mut term = vec![0.0_f64; entries];
        let mut a_next = vec![0.0_f64; entries];
        let mut converged = false;
        for _ in 0..64 {
            // tmp = A_pow * P
            for i in 0..dim {
                for j in 0..dim {
                    let mut sum = 0.0_f64;
                    for k in 0..dim {
                        sum += a_pow[i * dim + k] * p[k * dim + j];
                    }
                    tmp[i * dim + j] = sum;
                }
            }
            // term = tmp * A_pow^T
            for i in 0..dim {
                for j in 0..dim {
                    let mut sum = 0.0_f64;
                    for k in 0..dim {
                        sum += tmp[i * dim + k] * a_pow[j * dim + k];
                    }
                    term[i * dim + j] = sum;
                }
            }
            let mut max_diff = 0.0_f64;
            let mut max_val = 0.0_f64;
            for idx in 0..entries {
                let next = p[idx] + term[idx];
                if !next.is_finite() {
                    return None;
                }
                max_diff = max_diff.max(term[idx].abs());
                max_val = max_val.max(next.abs());
                p[idx] = next;
            }
            for i in 0..dim {
                for j in (i + 1)..dim {
                    let sym = 0.5 * (p[i * dim + j] + p[j * dim + i]);
                    p[i * dim + j] = sym;
                    p[j * dim + i] = sym;
                }
            }
            // a_next = A_pow * A_pow
            let mut a_norm = 0.0_f64;
            for i in 0..dim {
                for j in 0..dim {
                    let mut sum = 0.0_f64;
                    for k in 0..dim {
                        sum += a_pow[i * dim + k] * a_pow[k * dim + j];
                    }
                    if !sum.is_finite() {
                        return None;
                    }
                    a_norm = a_norm.max(sum.abs());
                    a_next[i * dim + j] = sum;
                }
            }
            std::mem::swap(&mut a_pow, &mut a_next);
            if max_diff <= 1e-13 * max_val.max(1.0) && a_norm <= 1e-14 {
                converged = true;
                break;
            }
        }
        if !converged {
            return None;
        }

        let p_top: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let v = p[i * dim + j];
                if i == j { v.max(0.0) } else { v }
            })
        });
        let p_y = propagate_covariance::<f64, N, N>(&self.effect, &p_top).ok()?;
        let timing_rms: [f64; N] = std::array::from_fn(|i| p_top[i][i].max(0.).sqrt());
        let reading_rms: [f64; N] = std::array::from_fn(|i| p_y[i][i].max(0.).sqrt());
        let max_timing_rms = timing_rms.iter().copied().fold(0.0_f64, f64::max);
        let noise_amplification = reading_rms
            .iter()
            .zip(&reading_sigma)
            .filter_map(|(&r, &s)| (s > 0.).then_some(r / s))
            .fold(0.0_f64, f64::max);

        Some(NoisePropagation {
            timing_covariance: p_top,
            timing_rms,
            reading_rms,
            max_timing_rms,
            noise_amplification,
        })
    }

    /// Spectral radius of the delayed cycle-by-cycle loop `e_{k+1} = e_k - part * K * S * e_{k-d}`.
    ///
    /// For `delay == 0`, equals [`Self::rest`]. Returns `f64::INFINITY` on non-finite inputs or `N == 0`.
    #[must_use]
    pub fn rest_delayed(&self, part: f64, delay: usize) -> f64 {
        if delay == 0 {
            return self.rest(part);
        }
        if N == 0
            || !part.is_finite()
            || !mat_all_finite(&self.effect)
            || !mat_all_finite(&self.gain)
        {
            return f64::INFINITY;
        }
        let ks = mat_mul_real(&self.gain, &self.effect);
        // Augmented state [e_k; e_{k-1}; ...; e_{k-d}] of dimension M = N * (d + 1):
        // Row block 0:  e_{k+1} = I * e_k - part * K * S * e_{k-d}
        // Row block r:  e_{k+1-r} = I * e_{k-(r-1)}  for r = 1..=d
        let Some(dim) = delay.checked_add(1).and_then(|d1| N.checked_mul(d1)) else {
            return f64::INFINITY;
        };
        let Some(entries) = dim.checked_mul(dim) else {
            return f64::INFINITY;
        };
        let mut comp = vec![0.0_f64; entries];
        for i in 0..N {
            comp[i * dim + i] = 1.0;
            for j in 0..N {
                let v = -part * ks[i][j];
                if !v.is_finite() {
                    return f64::INFINITY;
                }
                comp[i * dim + (delay * N + j)] = v;
            }
        }
        for r in 1..=delay {
            let row_off = r * N;
            let col_off = (r - 1) * N;
            for i in 0..N {
                comp[(row_off + i) * dim + (col_off + i)] = 1.0;
            }
        }
        match real_eigenvalues(dim, &mut comp) {
            Some(eigs) => eigs.iter().map(|z| z.norm()).fold(0.0_f64, f64::max),
            None => f64::INFINITY,
        }
    }

    /// Exact stability ceiling on `part` for a `delay`-cycle delayed loop:
    /// every `0 < part < largest_part_delayed(delay)` stabilizes `e_{k+1} = e_k - part * K * S * e_{k-d}`.
    #[must_use]
    pub fn largest_part_delayed(&self, delay: usize) -> Option<f64> {
        let (roots, norm) = self.roots()?;
        if roots.is_empty() || roots.iter().any(|x| x.re <= 1e-12 * norm) {
            return None;
        }
        let denom = 2.0 * (delay as f64) + 1.0;
        Some(
            roots
                .iter()
                .map(|z| {
                    let phi = z.im.abs().atan2(z.re);
                    let angle = (FRAC_PI_2 - phi) / denom;
                    2.0 * angle.sin() / z.norm()
                })
                .fold(f64::INFINITY, f64::min),
        )
    }

    /// Maximum integer pipeline delay `d` (in cycles) for which `e_{k+1} = e_k - part * K * S * e_{k-d}`
    /// remains strictly stable (`rest_delayed(part, d) < 1`).
    ///
    /// Returns `None` if `part` is non-positive, non-finite, or already unstable at `delay == 0`.
    #[must_use]
    pub fn max_delay(&self, part: f64) -> Option<usize> {
        if !(part.is_finite() && part > 0.) {
            return None;
        }
        let (roots, norm) = self.roots()?;
        if roots.is_empty() || roots.iter().any(|x| x.re <= 1e-12 * norm) {
            return None;
        }
        let p0 = self.largest_part()?;
        if part >= p0 {
            return None;
        }
        const MAX_SAFE_DELAY: usize = usize::MAX / 2 - 1;
        let mut best: Option<usize> = None;
        for z in &roots {
            let r = z.norm();
            let phi = z.im.abs().atan2(z.re);
            let sin_arg = (0.5 * part * r).min(1.0);
            let alpha = sin_arg.asin();
            if !(alpha.is_finite() && alpha > 0.) {
                best = Some(best.map_or(MAX_SAFE_DELAY, |b| b.min(MAX_SAFE_DELAY)));
                continue;
            }
            let max_d_real = ((FRAC_PI_2 - phi) / alpha - 1.0) * 0.5;
            if max_d_real < 0.0 {
                return None;
            }
            let d = if !max_d_real.is_finite() || max_d_real >= MAX_SAFE_DELAY as f64 {
                MAX_SAFE_DELAY
            } else {
                let mut d = max_d_real.floor() as usize;
                // Guard exact unit-circle boundary where floor equals the marginal delay.
                let p_bound = 2.0 * ((FRAC_PI_2 - phi) / (2.0 * (d as f64) + 1.0)).sin() / r;
                if part >= p_bound * (1.0 - 1e-12) {
                    if d == 0 {
                        return None;
                    }
                    d -= 1;
                }
                d
            };
            best = Some(best.map_or(d, |b| b.min(d)));
        }
        best
    }

    /// Frequency-domain `H_infinity` and multi-corner robustness analysis of the delayed
    /// `N x N` timing loop.
    ///
    /// Evaluates the exact `N x N` additive-perturbation transfer matrix
    /// `G_d(e^{j theta}) = (e^{j d theta} (e^{j theta} - 1) I + p K S)^-1 (-p K)` across a
    /// delay-scaled grid of `max(128, 32 * (delay + 1))` frequencies in `[0, pi]` followed by
    /// golden-section refinement of the top 3 peaks.
    #[must_use]
    pub fn robust_margin(
        &self,
        part: f64,
        delay: usize,
        corners: &[[[f64; N]; N]],
    ) -> Option<RobustMargin> {
        if N == 0 || !(part.is_finite() && part > 0.) {
            return None;
        }
        let nominal_rest = self.rest_delayed(part, delay);
        if !nominal_rest.is_finite() {
            return None;
        }

        let mut worst_corner_rest = nominal_rest;
        let mut worst_only_corner_rest = f64::NEG_INFINITY;
        let mut worst_corner_index = None;
        let mut all_corners_stable = nominal_rest < 1.0;
        for (idx, &corner_s) in corners.iter().enumerate() {
            let c = Self {
                effect: corner_s,
                gain: self.gain,
            };
            let r = c.rest_delayed(part, delay);
            if !r.is_finite() {
                all_corners_stable = false;
                worst_corner_rest = f64::INFINITY;
                if worst_only_corner_rest < f64::INFINITY {
                    worst_only_corner_rest = f64::INFINITY;
                    worst_corner_index = Some(idx);
                }
            } else {
                if r >= 1.0 {
                    all_corners_stable = false;
                }
                if r > worst_only_corner_rest {
                    worst_only_corner_rest = r;
                    worst_corner_index = Some(idx);
                }
                worst_corner_rest = worst_corner_rest.max(r);
            }
        }

        if nominal_rest >= 1.0 {
            return Some(RobustMargin {
                nominal_rest,
                worst_corner_rest,
                worst_corner_index,
                h_inf_gain: f64::INFINITY,
                peak_theta_rad: 0.,
                additive_margin: 0.,
                peak_sensitivity: f64::INFINITY,
                peak_complementary_sensitivity: f64::INFINITY,
                all_corners_stable: false,
            });
        }

        let ks = mat_mul_real(&self.gain, &self.effect);
        let p_k: [[Complex64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| Complex64::new(-part * self.gain[i][j], 0.))
        });
        let p_ks: [[Complex64; N]; N] =
            std::array::from_fn(|i| std::array::from_fn(|j| Complex64::new(part * ks[i][j], 0.)));

        let eval_at = |theta: f64| -> Option<(f64, f64, f64)> {
            let z = Complex64::from_polar(1.0, theta);
            let z_d = Complex64::from_polar(1.0, delay as f64 * theta);
            let lead = z_d * (z - Complex64::new(1.0, 0.0));
            let a: [[Complex64; N]; N] = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let diag = if i == j { lead } else { Complex64::new(0., 0.) };
                    diag + p_ks[i][j]
                })
            });
            let g_d = solve_complex(a, p_k)?;
            let g_sv = max_singular_value(&g_d)?;
            let t_d = solve_complex(a, p_ks)?;
            let t_sv = max_singular_value(&t_d)?;
            let s_d: [[Complex64; N]; N] = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let eye = if i == j {
                        Complex64::new(1.0, 0.0)
                    } else {
                        Complex64::new(0.0, 0.0)
                    };
                    eye - t_d[i][j]
                })
            });
            let s_sv = max_singular_value(&s_d)?;
            Some((g_sv, s_sv, t_sv))
        };

        let n_grid = delay
            .checked_add(1)
            .and_then(|d1| d1.checked_mul(32))?
            .max(128);
        let grid_len = n_grid.checked_add(1)?;
        let mut grid_vals = Vec::with_capacity(grid_len);
        let mut peak_s = 0.0_f64;
        let mut peak_s_idx = 0usize;
        let mut peak_t = 0.0_f64;
        let mut peak_t_idx = 0usize;
        for k in 0..=n_grid {
            let theta = PI * (k as f64) / (n_grid as f64);
            let (g_sv, s_sv, t_sv) = eval_at(theta)?;
            grid_vals.push((theta, g_sv, s_sv, t_sv));
            if s_sv > peak_s {
                peak_s = s_sv;
                peak_s_idx = k;
            }
            if t_sv > peak_t {
                peak_t = t_sv;
                peak_t_idx = k;
            }
        }

        // Collect local maxima (plus endpoints) of ||G_d|| and golden-section refine the top 3 peaks.
        let mut candidates: Vec<(usize, f64)> = Vec::new();
        for k in 0..=n_grid {
            let v = grid_vals[k].1;
            let left_ok = k == 0 || v >= grid_vals[k - 1].1;
            let right_ok = k == n_grid || v >= grid_vals[k + 1].1;
            if left_ok && right_ok {
                candidates.push((k, v));
            }
        }
        candidates.sort_by(|a, b| b.1.total_cmp(&a.1));

        let phi_inv = 0.5 * (5.0_f64.sqrt() - 1.0);
        let refine_peak =
            |idx: usize, metric: fn((f64, f64, f64)) -> f64| -> Option<(f64, f64, f64, f64)> {
                let mut lo = if idx > 0 { grid_vals[idx - 1].0 } else { 0.0 };
                let mut hi = if idx < n_grid {
                    grid_vals[idx + 1].0
                } else {
                    PI
                };
                let mut x1 = hi - phi_inv * (hi - lo);
                let mut x2 = lo + phi_inv * (hi - lo);
                let mut v1 = eval_at(x1)?;
                let mut v2 = eval_at(x2)?;
                let mut max_s = v1.1.max(v2.1);
                let mut max_t = v1.2.max(v2.2);
                for _ in 0..24 {
                    if metric(v1) < metric(v2) {
                        lo = x1;
                        x1 = x2;
                        v1 = v2;
                        x2 = lo + phi_inv * (hi - lo);
                        v2 = eval_at(x2)?;
                        max_s = max_s.max(v2.1);
                        max_t = max_t.max(v2.2);
                    } else {
                        hi = x2;
                        x2 = x1;
                        v2 = v1;
                        x1 = hi - phi_inv * (hi - lo);
                        v1 = eval_at(x1)?;
                        max_s = max_s.max(v1.1);
                        max_t = max_t.max(v1.2);
                    }
                }
                let (cand_theta, cand_g) = if metric(v1) >= metric(v2) {
                    (x1, v1.0)
                } else {
                    (x2, v2.0)
                };
                Some((cand_theta, cand_g, max_s, max_t))
            };

        let mut best_g = 0.0_f64;
        let mut best_theta = 0.0_f64;
        for &(idx, val) in candidates.iter().take(3) {
            if val > best_g {
                best_g = val;
                best_theta = grid_vals[idx].0;
            }
            let (cand_theta, cand_g, s_ref, t_ref) = refine_peak(idx, |v| v.0)?;
            peak_s = peak_s.max(s_ref);
            peak_t = peak_t.max(t_ref);
            if cand_g > best_g {
                best_g = cand_g;
                best_theta = cand_theta;
            }
        }
        // Also refine the peaks of S_d and T_d independently for non-normal K S.
        for (idx, metric) in [
            (
                peak_s_idx,
                (|v: (f64, f64, f64)| v.1) as fn((f64, f64, f64)) -> f64,
            ),
            (
                peak_t_idx,
                (|v: (f64, f64, f64)| v.2) as fn((f64, f64, f64)) -> f64,
            ),
        ] {
            let (cand_theta, cand_g, s_ref, t_ref) = refine_peak(idx, metric)?;
            peak_s = peak_s.max(s_ref);
            peak_t = peak_t.max(t_ref);
            if cand_g > best_g {
                best_g = cand_g;
                best_theta = cand_theta;
            }
        }

        let additive_margin = if best_g > 0. {
            best_g.recip()
        } else {
            f64::INFINITY
        };
        Some(RobustMargin {
            nominal_rest,
            worst_corner_rest,
            worst_corner_index,
            h_inf_gain: best_g,
            peak_theta_rad: best_theta,
            additive_margin,
            peak_sensitivity: peak_s,
            peak_complementary_sensitivity: peak_t,
            all_corners_stable,
        })
    }

    /// Produce a dimension-erased [`DiscreteLoopAudit`] summarizing stability, delay margin,
    /// corner robustness, and optional noise amplification for design review.
    #[must_use]
    pub fn audit(
        &self,
        part: f64,
        delay: usize,
        corners: &[[[f64; N]; N]],
        reading_sigma: Option<[f64; N]>,
    ) -> DiscreteLoopAudit {
        let spectral_radius = self.rest_delayed(part, delay);
        let largest_part_delayed = self.largest_part_delayed(delay);
        let max_delay = self.max_delay(part);
        let optimal = self.optimal_part();
        let robust = self.robust_margin(part, delay, corners);
        let noise = reading_sigma.and_then(|sigma| self.noise_rms_delayed(part, delay, sigma));
        DiscreteLoopAudit {
            dimension: N,
            part,
            delay,
            spectral_radius,
            largest_part_delayed,
            max_delay,
            optimal,
            robust,
            max_timing_rms: noise.map(|n| n.max_timing_rms),
            noise_amplification: noise.map(|n| n.noise_amplification),
        }
    }
}
