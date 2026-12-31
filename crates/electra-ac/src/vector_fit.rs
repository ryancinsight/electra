//! Pure-Rust Relaxed Vector Fitting (Gustavsen & Semlyen 1999/2006) rational macromodeling.
//!
//! Fits a frequency response `f(j 2π f)` with a strictly proper + `d + s e` rational model
//! `Σ c_n / (s - a_n) + d + s e` using a real conjugate-pair basis, Householder QR least
//! squares, and a Francis double-shift QR eigensolver for pole relocation.
use crate::{Complex64, Frequency};
use std::error::Error;
use std::fmt::{self, Write as _};

/// Configuration for [`fit_rational`].
#[derive(Clone, Copy, Debug)]
pub struct VectorFitOptions {
    /// Number of poles `N >= 1`.
    pub order: usize,
    /// Number of pole-relocation iterations.
    pub iterations: usize,
    /// Enable relaxed normalization (Gustavsen 2006).
    pub relax: bool,
    /// Flip unstable poles (`Re(p) > 0`) into the open left half-plane.
    pub enforce_stability: bool,
    /// Include the constant term `d`.
    pub fit_constant: bool,
    /// Include the proportional term `s * e`.
    pub fit_proportional: bool,
}

impl Default for VectorFitOptions {
    fn default() -> Self {
        Self {
            order: 6,
            iterations: 8,
            relax: true,
            enforce_stability: true,
            fit_constant: true,
            fit_proportional: false,
        }
    }
}

/// Failure during rational vector fitting.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VectorFitError {
    /// Invalid order or options.
    InvalidOptions,
    /// Not enough frequency samples to identify the requested order.
    InsufficientSamples,
    /// Non-finite frequency or response sample.
    NonFiniteData,
    /// Least-squares solve or eigenvalue computation failed to converge.
    Convergence,
    /// Poles or residues without their conjugates, which no real circuit has.
    NotReal,
}

impl fmt::Display for VectorFitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidOptions => "invalid vector fitting options",
            Self::InsufficientSamples => "insufficient frequency samples for requested pole order",
            Self::NonFiniteData => "vector fitting input contains non-finite values",
            Self::Convergence => "vector fitting failed to converge",
            Self::NotReal => "poles and residues do not come in conjugate pairs",
        })
    }
}

impl Error for VectorFitError {}

/// Fitted rational transfer model `Σ c_n / (s - a_n) + d + s * e`.
#[derive(Clone, Debug, PartialEq)]
pub struct RationalModel {
    /// Poles `a_n` (conjugate pairs stored consecutively with positive imaginary part first).
    pub poles: Vec<Complex64>,
    /// Residues `c_n` matching `poles`.
    pub residues: Vec<Complex64>,
    /// Constant term `d`.
    pub constant: f64,
    /// Proportional term `e` (multiplies `s`).
    pub proportional: f64,
    /// Root-mean-square fitting error over input samples.
    pub rms_error: f64,
    /// Maximum pointwise error magnitude over input samples.
    pub max_error: f64,
}

impl RationalModel {
    /// Evaluate the rational model at arbitrary complex Laplace variable `s`.
    #[must_use]
    pub fn eval(&self, s: Complex64) -> Complex64 {
        let mut sum = Complex64::new(self.constant, 0.) + s * self.proportional;
        for (&p, &r) in self.poles.iter().zip(&self.residues) {
            sum += r / (s - p);
        }
        sum
    }

    /// Evaluate the rational model at physical frequency `freq` (`s = j 2π f`).
    #[must_use]
    pub fn at(&self, freq: Frequency) -> Complex64 {
        self.eval(Complex64::new(
            0.,
            crate::angular::angular(freq).into_base(),
        ))
    }

    /// True if every pole is finite and lies strictly in the open left half-plane (`Re(p) < 0`).
    #[must_use]
    pub fn is_stable(&self) -> bool {
        self.poles.iter().all(|p| p.is_finite() && p.re < 0.)
    }

    /// Write a SPICE `.subckt name in out ref` with this transfer function from the voltage at
    /// `in` to the one at `out`, which has no output impedance. The input takes no current.
    ///
    /// Each pole is a state on 1 / |p| farads driven by linear controlled sources, so voltages
    /// and conductances are near one for poles of any frequency. All elements are linear, and
    /// ngspice and `electra-circuit` read them. With a pole at zero the circuit is an
    /// integrator, which has no DC operating point.
    ///
    /// # Errors
    /// [`VectorFitError::NotReal`] if a complex pole is not followed by its conjugate, or if the
    /// residues are not conjugate, and [`VectorFitError::NonFiniteData`] for numbers that are not
    /// finite, or whose elements would not be.
    pub fn to_spice_subckt(&self, name: &str) -> Result<String, VectorFitError> {
        let real = [self.constant, self.proportional];
        let parts = self.poles.iter().chain(&self.residues);
        let mut parts = parts.flat_map(|z| [z.re, z.im]).chain(real);
        if self.poles.len() != self.residues.len() || !parts.all(f64::is_finite) {
            return Err(VectorFitError::NonFiniteData);
        }
        let mut out = format!(
            ".subckt {name} in out ref\n* order {} rms error {:.3e}\n",
            self.poles.len(),
            self.rms_error
        );
        // The parts of the output are currents into one ohm.
        let mut states = 0;
        // Not finite if one of the values below is not.
        let mut sizes = 0.;
        let mut poles = self.poles.iter().zip(&self.residues);
        while let Some((&p, &r)) = poles.next() {
            // The state x' = p x + in, times |p|.
            let size = if p.norm() > 0. { p.norm() } else { 1. };
            let [a, b] = [p.re / size, p.im / size];
            sizes += size.recip().abs() + (2. * r.re / size).abs() + (2. * r.im / size).abs();
            states += 1;
            let k = states;
            let _ = writeln!(out, "C{k} s{k} ref {:e}", 1. / size);
            let _ = writeln!(out, "Gi{k} ref s{k} in ref 1");
            let _ = writeln!(out, "Ga{k} ref s{k} s{k} ref {a:e}");
            if p.im == 0. {
                if r.im != 0. {
                    return Err(VectorFitError::NotReal);
                }
                let _ = writeln!(out, "Go{k} ref sum s{k} ref {:e}", r.re / size);
                continue;
            }
            if poles.next() != Some((&p.conj(), &r.conj())) {
                return Err(VectorFitError::NotReal);
            }
            // The pair gives twice the real part of r x.
            states += 1;
            let q = states;
            let _ = writeln!(out, "C{q} s{q} ref {:e}", 1. / size);
            let _ = writeln!(out, "Ga{q} ref s{q} s{q} ref {a:e}");
            let _ = writeln!(out, "Gb{k} ref s{k} s{q} ref {:e}", -b);
            let _ = writeln!(out, "Gb{q} ref s{q} s{k} ref {b:e}");
            let _ = writeln!(out, "Go{k} ref sum s{k} ref {:e}", 2. * r.re / size);
            let _ = writeln!(out, "Go{q} ref sum s{q} ref {:e}", -2. * r.im / size);
        }
        let _ = writeln!(out, "Gd ref sum in ref {:e}", self.constant);
        if self.proportional != 0. {
            // The current of a capacitor at the input voltage, mirrored into the sum.
            let _ = writeln!(out, "Ep p ref in ref 1");
            let _ = writeln!(out, "Cp p q {:e}", self.proportional.abs());
            let _ = writeln!(out, "Vp q ref 0");
            let _ = writeln!(out, "Fp ref sum Vp {}", self.proportional.signum());
        }
        let _ = writeln!(out, "Rsum sum ref 1\nEout out ref sum ref 1\n.ends {name}");
        if sizes.is_finite() {
            Ok(out)
        } else {
            Err(VectorFitError::NonFiniteData)
        }
    }
}

/// Pair of poles either real or complex-conjugate (stored with `beta > 0`).
#[derive(Clone, Copy, Debug)]
enum PoleKind {
    Real(f64),
    Pair { alpha: f64, beta: f64 },
}

fn group_poles(poles: &[Complex64]) -> Vec<PoleKind> {
    let mut used = vec![false; poles.len()];
    let mut out = Vec::new();
    for i in 0..poles.len() {
        if used[i] {
            continue;
        }
        let p = poles[i];
        if p.im.abs() <= 1e-12 * p.re.abs().max(1.) {
            used[i] = true;
            out.push(PoleKind::Real(p.re));
        } else {
            let mut match_idx = None;
            let mut best = f64::INFINITY;
            for j in (i + 1)..poles.len() {
                if !used[j] {
                    let d = (poles[j].re - p.re).hypot(poles[j].im + p.im);
                    if d < best {
                        best = d;
                        match_idx = Some(j);
                    }
                }
            }
            used[i] = true;
            if let Some(j) = match_idx
                && best <= 1e-6 * p.re.hypot(p.im).max(1.)
            {
                used[j] = true;
                let alpha = 0.5 * (p.re + poles[j].re);
                let beta = 0.5 * (p.im.abs() + poles[j].im.abs());
                out.push(PoleKind::Pair { alpha, beta });
            } else {
                out.push(PoleKind::Real(p.re));
            }
        }
    }
    out
}

fn basis_cols(s: Complex64, kinds: &[PoleKind]) -> Vec<Complex64> {
    let mut cols = Vec::new();
    for &k in kinds {
        match k {
            PoleKind::Real(a) => cols.push(Complex64::new(1., 0.) / (s - Complex64::new(a, 0.))),
            PoleKind::Pair { alpha, beta } => {
                let p1 = Complex64::new(alpha, beta);
                let p2 = Complex64::new(alpha, -beta);
                let d1 = Complex64::new(1., 0.) / (s - p1);
                let d2 = Complex64::new(1., 0.) / (s - p2);
                cols.push(d1 + d2);
                cols.push(Complex64::new(0., 1.) * (d1 - d2));
            }
        }
    }
    cols
}

fn initial_poles(freqs: &[f64], order: usize) -> Vec<Complex64> {
    let fmin = freqs
        .iter()
        .copied()
        .filter(|&f| f > 0.)
        .fold(f64::INFINITY, f64::min)
        .max(1e-12);
    let fmax = freqs.iter().copied().fold(0_f64, f64::max).max(fmin * 10.);
    let wmin = crate::angular::angular(Frequency::from_base(fmin)).into_base();
    let wmax = crate::angular::angular(Frequency::from_base(fmax)).into_base();
    let mut poles = Vec::with_capacity(order);
    let pairs = order / 2;
    let has_real = order % 2 == 1;
    if has_real {
        poles.push(Complex64::new(-(wmin.sqrt() * wmax.sqrt()), 0.));
    }
    for k in 0..pairs {
        let beta = if pairs == 1 {
            wmin.sqrt() * wmax.sqrt()
        } else {
            let t = k as f64 / (pairs - 1) as f64;
            wmin * (wmax / wmin).powf(t)
        };
        let alpha = -0.01 * beta;
        poles.push(Complex64::new(alpha, beta));
        poles.push(Complex64::new(alpha, -beta));
    }
    poles
}

/// Fit a scalar complex frequency response `(freq, H(j 2π f))` with Relaxed Vector Fitting.
pub fn fit_rational(
    samples: &[(Frequency, Complex64)],
    options: VectorFitOptions,
) -> Result<RationalModel, VectorFitError> {
    let parts = samples.iter().flat_map(|(_, value)| [value.re, value.im]);
    let largest = parts.fold(0_f64, |most, part| most.max(part.abs()));
    if largest == 0. || !largest.is_finite() {
        return fit_normalized(samples, options);
    }
    // A power of two takes the size away without rounding. Two steps keep it in range.
    let scale = |value: f64, exponent: f64| {
        let half = (0.5 * exponent).trunc();
        value * half.exp2() * (exponent - half).exp2()
    };
    let exponent = largest.log2().floor();
    let both = |z: Complex64, e: f64| Complex64::new(scale(z.re, e), scale(z.im, e));
    let samples: Vec<_> = samples
        .iter()
        .map(|&(frequency, value)| (frequency, both(value, -exponent)))
        .collect();
    let mut model = fit_normalized(&samples, options)?;
    for residue in &mut model.residues {
        *residue = both(*residue, exponent);
        if !residue.re.is_finite() || !residue.im.is_finite() {
            return Err(VectorFitError::Convergence);
        }
    }
    for value in [
        &mut model.constant,
        &mut model.proportional,
        &mut model.rms_error,
        &mut model.max_error,
    ] {
        *value = scale(*value, exponent);
        if !value.is_finite() {
            return Err(VectorFitError::Convergence);
        }
    }
    Ok(model)
}

fn fit_normalized(
    samples: &[(Frequency, Complex64)],
    options: VectorFitOptions,
) -> Result<RationalModel, VectorFitError> {
    let n = options.order;
    if n == 0 {
        return Err(VectorFitError::InvalidOptions);
    }
    if samples.len() < n + 2 {
        return Err(VectorFitError::InsufficientSamples);
    }
    let mut freqs = Vec::with_capacity(samples.len());
    let mut s_vals = Vec::with_capacity(samples.len());
    let mut f_vals = Vec::with_capacity(samples.len());
    for &(freq, val) in samples {
        let fh = freq.into_base();
        if !fh.is_finite() || fh < 0. || !val.re.is_finite() || !val.im.is_finite() {
            return Err(VectorFitError::NonFiniteData);
        }
        freqs.push(fh);
        s_vals.push(Complex64::new(
            0.,
            crate::angular::angular(freq).into_base(),
        ));
        f_vals.push(val);
    }
    let k_pts = s_vals.len();
    let f_scale = f_vals
        .iter()
        .map(|z| z.re.hypot(z.im))
        .fold(0_f64, f64::max);
    let f_scale = if f_scale > 0. { f_scale } else { 1. };

    // A sample at zero has no place on the logarithmic scale of the poles.
    let positive = || freqs.iter().copied().filter(|&f| f > 0.);
    let fmin = positive().fold(f64::INFINITY, f64::min);
    if fmin.is_infinite() {
        return Err(VectorFitError::InsufficientSamples);
    }
    let fmax = freqs.iter().copied().fold(0_f64, f64::max);
    // Normalize frequency variable s_hat = s / w_scale so |s_hat| ~ O(1) for optimal conditioning.
    // Use `fmin.sqrt() * fmax.sqrt()` to avoid underflow/overflow on extreme frequency sweeps.
    let f_mid = fmin.sqrt() * fmax.sqrt();
    let scale = crate::angular::angular(Frequency::from_base(f_mid));
    let w_scale = scale.into_base();
    if !(w_scale.is_finite() && w_scale > 0.) {
        return Err(VectorFitError::NonFiniteData);
    }
    let inv_w = 1. / w_scale;
    let s_norm: Vec<Complex64> = s_vals.iter().map(|&s| s * inv_w).collect();
    let freqs_norm: Vec<f64> = freqs
        .iter()
        .map(|&f| f / scale.frequency().into_base())
        .collect();

    let mut poles = initial_poles(&freqs_norm, n);
    let extra = usize::from(options.fit_constant) + usize::from(options.fit_proportional);
    let mut best_model: Option<RationalModel> = None;

    let solve_residues = |poles: &[Complex64]| -> Option<RationalModel> {
        let kinds = group_poles(poles);
        let n_basis: usize = kinds
            .iter()
            .map(|k| match k {
                PoleKind::Real(_) => 1,
                PoleKind::Pair { .. } => 2,
            })
            .sum();
        let n_cols = n_basis + extra;
        let n_rows = 2 * k_pts;
        let mut a_mat = vec![0.; n_rows * n_cols];
        let mut b_vec = vec![0.; n_rows];
        for (i, (&s, &fv)) in s_norm.iter().zip(&f_vals).enumerate() {
            let phi = basis_cols(s, &kinds);
            let r_re = 2 * i;
            let r_im = 2 * i + 1;
            let mut col = 0;
            for &ph in &phi {
                a_mat[r_re * n_cols + col] = ph.re;
                a_mat[r_im * n_cols + col] = ph.im;
                col += 1;
            }
            if options.fit_constant {
                a_mat[r_re * n_cols + col] = 1.;
                col += 1;
            }
            if options.fit_proportional {
                a_mat[r_re * n_cols + col] = s.re;
                a_mat[r_im * n_cols + col] = s.im;
            }
            b_vec[r_re] = fv.re;
            b_vec[r_im] = fv.im;
        }
        let mut col_scales = vec![0.; n_cols];
        for j in 0..n_cols {
            let mut norm2 = 0.;
            for i in 0..n_rows {
                let v = a_mat[i * n_cols + j];
                norm2 += v * v;
            }
            let sc = norm2.sqrt();
            col_scales[j] = if sc > 0. { sc } else { 1. };
            for i in 0..n_rows {
                a_mat[i * n_cols + j] /= col_scales[j];
            }
        }
        let mut sol = solve_least_squares(n_rows, n_cols, &mut a_mat, &mut b_vec)?;
        for (xj, &sc) in sol.iter_mut().zip(&col_scales) {
            *xj /= sc;
        }
        let mut out_poles = Vec::with_capacity(n_basis);
        let mut out_residues = Vec::with_capacity(n_basis);
        let mut col = 0usize;
        for &k in &kinds {
            match k {
                PoleKind::Real(a) => {
                    out_poles.push(Complex64::new(a * w_scale, 0.));
                    out_residues.push(Complex64::new(sol[col] * w_scale, 0.));
                    col += 1;
                }
                PoleKind::Pair { alpha, beta } => {
                    let cr = sol[col] * w_scale;
                    let ci = sol[col + 1] * w_scale;
                    out_poles.push(Complex64::new(alpha * w_scale, beta * w_scale));
                    out_residues.push(Complex64::new(cr, ci));
                    out_poles.push(Complex64::new(alpha * w_scale, -beta * w_scale));
                    out_residues.push(Complex64::new(cr, -ci));
                    col += 2;
                }
            }
        }
        let constant = if options.fit_constant {
            let v = sol[col];
            col += 1;
            v
        } else {
            0.
        };
        let proportional = if options.fit_proportional {
            sol[col] * inv_w
        } else {
            0.
        };
        let mut model = RationalModel {
            poles: out_poles,
            residues: out_residues,
            constant,
            proportional,
            rms_error: 0.,
            max_error: 0.,
        };
        let mut sum_sq = 0.;
        let mut max_err = 0_f64;
        for (&s, &fv) in s_vals.iter().zip(&f_vals) {
            let d = model.eval(s) - fv;
            let e = d.re.hypot(d.im);
            sum_sq += e * e;
            max_err = max_err.max(e);
        }
        model.rms_error = (sum_sq / k_pts as f64).sqrt();
        model.max_error = max_err;
        (model.rms_error.is_finite()).then_some(model)
    };

    // Pole relocation loop (Relaxed Vector Fitting).
    for _iter in 0..options.iterations {
        let kinds = group_poles(&poles);
        let n_basis: usize = kinds
            .iter()
            .map(|k| match k {
                PoleKind::Real(_) => 1,
                PoleKind::Pair { .. } => 2,
            })
            .sum();
        let n_sigma = n_basis + usize::from(options.relax); // c_tilde (n_basis) + optional d_tilde (1)
        let n_cols = n_basis + extra + n_sigma;
        let relax_row = usize::from(options.relax);
        let n_rows = 2 * k_pts + relax_row;

        let mut a_mat = vec![0.; n_rows * n_cols];
        let mut b_vec = vec![0.; n_rows];

        // Normalization row weight.
        let mut col_scales = vec![0.; n_cols];
        for (i, (&s, &fv)) in s_norm.iter().zip(&f_vals).enumerate() {
            let phi = basis_cols(s, &kinds);
            let r_re = 2 * i;
            let r_im = 2 * i + 1;
            let mut col = 0;
            for &ph in &phi {
                a_mat[r_re * n_cols + col] = ph.re;
                a_mat[r_im * n_cols + col] = ph.im;
                col += 1;
            }
            if options.fit_constant {
                a_mat[r_re * n_cols + col] = 1.;
                col += 1;
            }
            if options.fit_proportional {
                a_mat[r_re * n_cols + col] = s.re;
                a_mat[r_im * n_cols + col] = s.im;
                col += 1;
            }
            for &ph in &phi {
                let term = -fv * ph;
                a_mat[r_re * n_cols + col] = term.re;
                a_mat[r_im * n_cols + col] = term.im;
                col += 1;
            }
            if options.relax {
                a_mat[r_re * n_cols + col] = -fv.re;
                a_mat[r_im * n_cols + col] = -fv.im;
                b_vec[r_re] = 0.;
                b_vec[r_im] = 0.;
            } else {
                b_vec[r_re] = fv.re;
                b_vec[r_im] = fv.im;
            }
        }
        if options.relax {
            let r_norm = 2 * k_pts;
            let w = f_scale * (k_pts as f64).sqrt();
            let sigma_start = n_basis + extra;
            for &s in &s_norm {
                let phi = basis_cols(s, &kinds);
                for (j, &ph) in phi.iter().enumerate() {
                    a_mat[r_norm * n_cols + sigma_start + j] += w * ph.re;
                }
                a_mat[r_norm * n_cols + sigma_start + n_basis] += w;
            }
            b_vec[r_norm] = w * (k_pts as f64);
        }

        // Column scaling for numerical conditioning.
        for j in 0..n_cols {
            let mut norm2 = 0.;
            for i in 0..n_rows {
                let v = a_mat[i * n_cols + j];
                norm2 += v * v;
            }
            let sc = norm2.sqrt();
            col_scales[j] = if sc > 0. { sc } else { 1. };
            for i in 0..n_rows {
                a_mat[i * n_cols + j] /= col_scales[j];
            }
        }
        let mut x = solve_least_squares(n_rows, n_cols, &mut a_mat, &mut b_vec)
            .ok_or(VectorFitError::Convergence)?;
        for (xj, &sc) in x.iter_mut().zip(&col_scales) {
            *xj /= sc;
        }
        let sigma_start = n_basis + extra;
        let c_tilde = &x[sigma_start..sigma_start + n_basis];
        let mut d_tilde = if options.relax {
            x[sigma_start + n_basis]
        } else {
            1.
        };
        if d_tilde.abs() < 1e-8 {
            d_tilde = if d_tilde < 0. { -1e-8 } else { 1e-8 };
        }

        // Build companion matrix H = A - b c_tilde^T / d_tilde.
        let mut h = vec![0.; n_basis * n_basis];
        let mut idx = 0usize;
        for &k in &kinds {
            match k {
                PoleKind::Real(a) => {
                    h[idx * n_basis + idx] = a;
                    for j in 0..n_basis {
                        h[idx * n_basis + j] -= c_tilde[j] / d_tilde;
                    }
                    idx += 1;
                }
                PoleKind::Pair { alpha, beta } => {
                    h[idx * n_basis + idx] = alpha;
                    h[idx * n_basis + idx + 1] = beta;
                    h[(idx + 1) * n_basis + idx] = -beta;
                    h[(idx + 1) * n_basis + idx + 1] = alpha;
                    for j in 0..n_basis {
                        h[idx * n_basis + j] -= 2. * c_tilde[j] / d_tilde;
                    }
                    idx += 2;
                }
            }
        }

        let Some(mut next_poles) = real_eigenvalues(n_basis, &mut h) else {
            break;
        };
        if options.enforce_stability {
            for p in &mut next_poles {
                if p.re > 0. {
                    p.re = -p.re;
                } else if p.re == 0. {
                    p.re = -1e-6 * p.im.abs().max(1.);
                }
            }
        }
        next_poles.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| b.im.total_cmp(&a.im)));
        poles = next_poles;
        if let Some(cand) = solve_residues(&poles)
            && best_model
                .as_ref()
                .is_none_or(|b| cand.rms_error < b.rms_error)
        {
            best_model = Some(cand);
        }
    }

    best_model
        .or_else(|| solve_residues(&poles))
        .ok_or(VectorFitError::Convergence)
}

/// Householder QR least squares solver for `min ||A x - b||_2` (`m >= n`).
fn solve_least_squares(m: usize, n: usize, a: &mut [f64], b: &mut [f64]) -> Option<Vec<f64>> {
    if m < n {
        return None;
    }
    for k in 0..n {
        let mut norm_sq = 0.;
        for i in k..m {
            let v = a[i * n + k];
            norm_sq += v * v;
        }
        let norm = norm_sq.sqrt();
        if !norm.is_finite() || norm == 0. {
            continue;
        }
        let x0 = a[k * n + k];
        let alpha = if x0 >= 0. { -norm } else { norm };
        let r = (0.5 * (alpha * alpha - x0 * alpha)).sqrt();
        if r == 0. {
            continue;
        }
        let mut v = vec![0.; m - k];
        v[0] = (x0 - alpha) / (2. * r);
        for i in (k + 1)..m {
            v[i - k] = a[i * n + k] / (2. * r);
        }
        // Apply H = I - 2 v v^T to remaining columns of A and to b.
        for j in k..n {
            let mut dot = 0.;
            for i in k..m {
                dot += v[i - k] * a[i * n + j];
            }
            let two_dot = 2. * dot;
            for i in k..m {
                a[i * n + j] -= two_dot * v[i - k];
            }
        }
        let mut dot_b = 0.;
        for i in k..m {
            dot_b += v[i - k] * b[i];
        }
        let two_dot_b = 2. * dot_b;
        for i in k..m {
            b[i] -= two_dot_b * v[i - k];
        }
    }
    let mut x = vec![0.; n];
    for k in (0..n).rev() {
        let diag = a[k * n + k];
        if diag.abs() <= 1e-15 {
            x[k] = 0.;
            continue;
        }
        let mut sum = b[k];
        for j in (k + 1)..n {
            sum -= a[k * n + j] * x[j];
        }
        x[k] = sum / diag;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Compute all eigenvalues of a real `n × n` matrix via Hessenberg reduction and
/// Francis implicit double-shift QR iteration.
pub fn real_eigenvalues(n: usize, a: &mut [f64]) -> Option<Vec<Complex64>> {
    if n == 0 {
        return Some(Vec::new());
    }
    balance(n, a);
    // The iteration has fourth powers of the entries, which have to stay in the range.
    let largest = a.iter().fold(0_f64, |most, v| most.max(v.abs()));
    if !a.iter().all(|v| v.is_finite()) {
        return None;
    }
    if largest == 0. {
        return Some(vec![Complex64::default(); n]);
    }
    // A power of two leaves the digits as they are.
    let size = largest.log2().floor().min(1023.).exp2();
    a.iter_mut().for_each(|v| *v /= size);
    let mut found = scaled_eigenvalues(n, a)?;
    found.iter_mut().for_each(|v| *v *= size);
    Some(found)
}

/// Eigenvalues of a balanced matrix whose largest entry is between one and two.
fn scaled_eigenvalues(n: usize, a: &mut [f64]) -> Option<Vec<Complex64>> {
    // 1. Reduce A to upper Hessenberg form using Householder reflections.
    for k in 0..n.saturating_sub(2) {
        let mut norm_sq = 0.;
        for i in (k + 1)..n {
            let v = a[i * n + k];
            norm_sq += v * v;
        }
        let norm = norm_sq.sqrt();
        if norm == 0. {
            continue;
        }
        let alpha = if a[(k + 1) * n + k] >= 0. {
            -norm
        } else {
            norm
        };
        let len = n - (k + 1);
        let mut u = vec![0.; len];
        u[0] = a[(k + 1) * n + k] - alpha;
        for i in 1..len {
            u[i] = a[(k + 1 + i) * n + k];
        }
        let u_norm = u.iter().map(|v| v * v).sum::<f64>().sqrt();
        if u_norm == 0. {
            continue;
        }
        for v in &mut u {
            *v /= u_norm;
        }
        // Left multiply: A[k+1..n, k..n] -= 2 u (u^T A[k+1..n, k..n])
        for j in k..n {
            let mut dot = 0.;
            for i in 0..len {
                dot += u[i] * a[(k + 1 + i) * n + j];
            }
            let td = 2. * dot;
            for i in 0..len {
                a[(k + 1 + i) * n + j] -= td * u[i];
            }
        }
        // Right multiply: A[0..n, k+1..n] -= 2 (A[0..n, k+1..n] u) u^T
        for i in 0..n {
            let mut dot = 0.;
            for j in 0..len {
                dot += a[i * n + (k + 1 + j)] * u[j];
            }
            let td = 2. * dot;
            for j in 0..len {
                a[i * n + (k + 1 + j)] -= td * u[j];
            }
        }
    }

    // 2. Francis implicit double-shift QR iteration.
    let mut eigs = Vec::with_capacity(n);
    let mut high = n;
    let mut iter = 0usize;
    let eps = 1e-13;
    let norm = a.iter().map(|v| v * v).sum::<f64>().sqrt();
    while high > 0 {
        if iter > 200 * n {
            return None;
        }
        if high == 1 {
            eigs.push(Complex64::new(a[0], 0.));
            break;
        }
        // Deflate negligible subdiagonal entries.
        let mut l = high - 1;
        while l > 0 {
            let s = a[(l - 1) * n + (l - 1)].abs() + a[l * n + l].abs();
            let s = if s == 0. { norm } else { s };
            // An entry that stays is below the rounding of the largest ones.
            let floor = if iter > 30 { f64::EPSILON * norm } else { 0. };
            if a[l * n + (l - 1)].abs() <= (eps * s).max(floor) {
                a[l * n + (l - 1)] = 0.;
                break;
            }
            l -= 1;
        }
        if l == high - 1 {
            eigs.push(Complex64::new(a[(high - 1) * n + (high - 1)], 0.));
            high -= 1;
            iter = 0;
            continue;
        }
        if l == high - 2 {
            let [r1, r2] = eig_2x2(
                a[l * n + l],
                a[l * n + l + 1],
                a[(l + 1) * n + l],
                a[(l + 1) * n + l + 1],
            );
            eigs.push(r1);
            eigs.push(r2);
            high -= 2;
            iter = 0;
            continue;
        }
        iter += 1;
        // Shift from trailing 2x2 (exceptional shift every 10 iters to escape cycles).
        let (tr, det) = if iter.is_multiple_of(10) {
            let w = a[(high - 1) * n + (high - 2)].abs() + a[(high - 2) * n + (high - 3)].abs();
            (1.5 * w, 0.4375 * w * w)
        } else {
            let m = high - 1;
            let t = a[(m - 1) * n + (m - 1)] + a[m * n + m];
            let d =
                a[(m - 1) * n + (m - 1)] * a[m * n + m] - a[(m - 1) * n + m] * a[m * n + (m - 1)];
            (t, d)
        };
        // First column of (H - s1 I)(H - s2 I) = H^2 - tr*H + det*I.
        let h00 = a[l * n + l];
        let h10 = a[(l + 1) * n + l];
        let h01 = a[l * n + l + 1];
        let h11 = a[(l + 1) * n + l + 1];
        let h21 = a[(l + 2) * n + l + 1];
        let mut x = h00 * h00 + h01 * h10 - tr * h00 + det;
        let mut y = h10 * (h00 + h11 - tr);
        let mut z = h10 * h21;

        for k in l..(high - 1) {
            let nr = (high - k).min(3);
            let mut v = [x, y, z];
            let mut norm_sq = 0.;
            for &vi in &v[..nr] {
                norm_sq += vi * vi;
            }
            let norm = norm_sq.sqrt();
            if norm > 0. {
                let sgn = if v[0] >= 0. { norm } else { -norm };
                v[0] += sgn;
                let vn = v[..nr].iter().map(|t| t * t).sum::<f64>().sqrt();
                if vn > 0. {
                    for vi in &mut v[..nr] {
                        *vi /= vn;
                    }
                    let col_start = k.saturating_sub(1).max(l);
                    for j in col_start..high {
                        let mut dot = 0.;
                        for i in 0..nr {
                            dot += v[i] * a[(k + i) * n + j];
                        }
                        let td = 2. * dot;
                        for i in 0..nr {
                            a[(k + i) * n + j] -= td * v[i];
                        }
                    }
                    let row_end = (k + nr + 1).min(high);
                    for i in l..row_end {
                        let mut dot = 0.;
                        for j in 0..nr {
                            dot += a[i * n + (k + j)] * v[j];
                        }
                        let td = 2. * dot;
                        for j in 0..nr {
                            a[i * n + (k + j)] -= td * v[j];
                        }
                    }
                }
            }
            if k + 1 < high - 1 {
                x = a[(k + 1) * n + k];
                y = a[(k + 2) * n + k];
                z = if k + 3 < high { a[(k + 3) * n + k] } else { 0. };
            }
        }
    }
    eigs.iter()
        .all(|z| z.re.is_finite() && z.im.is_finite())
        .then_some(eigs)
}

/// Bring the norms of each row and its column together by powers of two, which keeps the
/// eigenvalues exactly (Parlett and Reinsch).
fn balance(n: usize, a: &mut [f64]) {
    for _ in 0..100 {
        let mut changed = false;
        for i in 0..n {
            let others = || (0..n).filter(|&j| j != i);
            let row: f64 = others().map(|j| a[i * n + j].abs()).sum();
            let column: f64 = others().map(|j| a[j * n + i].abs()).sum();
            if row == 0. || column == 0. {
                continue;
            }
            let factor = (0.5 * (row / column).log2()).round().exp2();
            if !(factor.is_normal() && column * factor + row / factor < 0.95 * (column + row)) {
                continue;
            }
            changed = true;
            for j in 0..n {
                a[i * n + j] /= factor;
            }
            for j in 0..n {
                a[j * n + i] *= factor;
            }
        }
        if !changed {
            break;
        }
    }
}

fn eig_2x2(a11: f64, a12: f64, a21: f64, a22: f64) -> [Complex64; 2] {
    let tr = 0.5 * (a11 + a22);
    let diff = 0.5 * (a11 - a22);
    let disc = diff * diff + a12 * a21;
    if disc >= 0. {
        let s = disc.sqrt();
        [Complex64::new(tr + s, 0.), Complex64::new(tr - s, 0.)]
    } else {
        let s = (-disc).sqrt();
        [Complex64::new(tr, s), Complex64::new(tr, -s)]
    }
}

/// Passivity assessment of a rational scattering matrix model `S(j 2π f)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PassivityReport {
    /// True if `σ_max(S(j 2π f)) <= 1 + tol` across all tested frequencies (including DC and ∞).
    pub is_passive: bool,
    /// Largest singular value `σ_max(S(j 2π f))` observed across all tested frequencies.
    pub max_singular_value: f64,
    /// Frequency at which `max_singular_value` was observed (`0` for DC, `f64::INFINITY` for `s -> ∞`).
    pub worst_frequency: Frequency,
}

/// Common-pole matrix rational transfer model
/// `H(s) = D + s E + Σ_k R_k / (s - p_k)` for a `rows × cols` multi-port network.
#[derive(Clone, Debug, PartialEq)]
pub struct RationalMatrixModel {
    /// Number of output rows `M >= 1`.
    pub rows: usize,
    /// Number of input columns `N >= 1`.
    pub cols: usize,
    /// Shared poles `p_k` in `rad/s` (conjugate pairs stored consecutively with positive imaginary part first).
    pub poles: Vec<crate::AngularFrequency<Complex64>>,
    /// Row-major `rows × cols` residue matrix `R_k` for each pole in `poles`.
    pub residues: Vec<Vec<Complex64>>,
    /// Row-major `rows × cols` real constant feedthrough matrix `D`.
    pub constant: Vec<f64>,
    /// Row-major `rows × cols` real proportional matrix `E` (multiplies `s`).
    pub proportional: Vec<f64>,
    /// Root-mean-square Frobenius fitting error across all input frequencies and entries.
    pub rms_error: f64,
    /// Maximum pointwise entry error magnitude across all input frequencies.
    pub max_error: f64,
}

impl RationalMatrixModel {
    /// Evaluate the `rows × cols` rational matrix at complex Laplace variable `s` (`rad/s`).
    #[must_use]
    pub fn eval(&self, s: crate::AngularFrequency<Complex64>) -> Vec<Complex64> {
        let s = s.into_base();
        let m = self.rows * self.cols;
        let mut out = Vec::with_capacity(m);
        for idx in 0..m {
            out.push(Complex64::new(self.constant[idx], 0.) + s * self.proportional[idx]);
        }
        for (&p, rmat) in self.poles.iter().zip(&self.residues) {
            let inv = Complex64::new(1., 0.) / (s - p.into_base());
            for (acc, &r) in out.iter_mut().zip(rmat) {
                *acc += r * inv;
            }
        }
        out
    }

    /// Evaluate the rational matrix at physical frequency `freq` (`s = j 2π f`).
    #[must_use]
    pub fn at(&self, freq: Frequency) -> Vec<Complex64> {
        self.eval(crate::AngularFrequency::from_base(Complex64::new(
            0.,
            crate::angular::angular(freq).into_base(),
        )))
    }

    /// True if every shared pole is finite and lies strictly in the open left half-plane (`Re(p) < 0`).
    #[must_use]
    pub fn is_stable(&self) -> bool {
        self.poles.iter().all(|p| {
            let p = p.into_base();
            p.is_finite() && p.re < 0.
        })
    }

    /// Assess scattering passivity (`σ_max(S(jω)) <= 1 + tol`) for a square `N × N` model
    /// across `freqs`, DC (`0 Hz`), and the `s -> ∞` asymptote `D` (requiring `E == 0`).
    #[must_use]
    pub fn passivity_report(&self, freqs: &[Frequency], tol: f64) -> PassivityReport {
        if self.rows != self.cols || self.rows == 0 || !self.is_stable() {
            return PassivityReport {
                is_passive: false,
                max_singular_value: f64::INFINITY,
                worst_frequency: Frequency::from_base(0.),
            };
        }
        if self.proportional.iter().any(|&e| e != 0.) {
            return PassivityReport {
                is_passive: false,
                max_singular_value: f64::INFINITY,
                worst_frequency: Frequency::from_base(f64::INFINITY),
            };
        }
        let n = self.rows;
        let d_complex: Vec<Complex64> = self
            .constant
            .iter()
            .map(|&v| Complex64::new(v, 0.))
            .collect();
        let mut worst_sv = crate::touchstone::matrix_max_singular_value(n, &d_complex);
        let mut worst_w = f64::INFINITY;

        let mut consider = |w: f64| {
            let s = self.eval(crate::AngularFrequency::from_base(Complex64::new(0., w)));
            let sv = crate::touchstone::matrix_max_singular_value(n, &s);
            if sv.is_nan() || sv > worst_sv {
                worst_sv = sv;
                worst_w = w;
            }
        };

        consider(0.);
        for &f in freqs {
            let fh = f.into_base();
            if fh.is_finite() && fh >= 0. {
                consider(crate::angular::angular(f).into_base());
            }
        }
        // Probe around every pole's resonance frequency and damping bandwidth so narrow high-Q
        // or out-of-band passivity violations sitting between grid samples cannot evade detection.
        for &p in &self.poles {
            let p = p.into_base();
            if p.im < 0. {
                continue;
            }
            let sigma = p.re.abs();
            let omega0 = p.im;
            if omega0 > 0. {
                let mag = p.re.hypot(omega0);
                consider(mag);
                for c in [-4., -2., -1., -0.5, -0.25, 0., 0.25, 0.5, 1., 2., 4.] {
                    let w = omega0 + c * sigma;
                    if w > 0. && w.is_finite() {
                        consider(w);
                    }
                }
            } else if sigma > 0. {
                for c in [0.25, 0.5, 1., 2., 4.] {
                    let w = c * sigma;
                    if w.is_finite() {
                        consider(w);
                    }
                }
            }
        }

        // Local golden-section peak refinement around the worst finite angular frequency when
        // near or above the passivity boundary.
        if worst_w.is_finite() && worst_w > 0. && worst_sv.is_finite() && worst_sv > 0.95 {
            let mut half_span = 0.05 * worst_w;
            for &p in &self.poles {
                let p = p.into_base();
                if p.im >= 0. && (p.im - worst_w).abs() <= 4. * p.re.abs() {
                    half_span = half_span.min(p.re.abs());
                }
            }
            if half_span > 0. && half_span.is_finite() {
                let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
                let mut a = (worst_w - half_span).max(0.);
                let mut b = worst_w + half_span;
                let mut c = b - phi * (b - a);
                let mut d = a + phi * (b - a);
                let eval_sv = |w: f64| {
                    crate::touchstone::matrix_max_singular_value(
                        n,
                        &self.eval(crate::AngularFrequency::from_base(Complex64::new(0., w))),
                    )
                };
                let mut fc = eval_sv(c);
                let mut fd = eval_sv(d);
                for _ in 0..14 {
                    if fc > fd {
                        if fc > worst_sv {
                            worst_sv = fc;
                            worst_w = c;
                        }
                        b = d;
                        d = c;
                        fd = fc;
                        c = b - phi * (b - a);
                        fc = eval_sv(c);
                    } else {
                        if fd > worst_sv {
                            worst_sv = fd;
                            worst_w = d;
                        }
                        a = c;
                        c = d;
                        fc = fd;
                        d = a + phi * (b - a);
                        fd = eval_sv(d);
                    }
                }
            }
        }

        let worst_freq = if worst_w.is_infinite() {
            Frequency::from_base(f64::INFINITY)
        } else {
            Frequency::from_base(worst_w / std::f64::consts::TAU)
        };
        let limit = 1. + tol.max(0.);
        PassivityReport {
            is_passive: worst_sv.is_finite() && worst_sv <= limit,
            max_singular_value: worst_sv,
            worst_frequency: worst_freq,
        }
    }

    /// Enforce global scattering passivity (`σ_max(S(jω)) <= 1`) on a stable, proper square
    /// model (`E == 0`) by uniformly contracting `(D, R_k)` whenever the peak singular value
    /// across `freqs`, DC, and `s -> ∞` exceeds `1 + tol`.
    ///
    /// Because poles are unchanged and `σ_max(α S(jω)) = α σ_max(S(jω))`, this preserves
    /// stability, causality, and reciprocity while guaranteeing bounded-real passivity.
    pub fn enforce_scattering_passivity(
        &mut self,
        freqs: &[Frequency],
        tol: f64,
    ) -> PassivityReport {
        let mut report = self.passivity_report(freqs, tol);
        if report.is_passive || !report.max_singular_value.is_finite() {
            return report;
        }
        let scale = 1. / (report.max_singular_value * (1. + 1e-9));
        for d in &mut self.constant {
            *d *= scale;
        }
        for rmat in &mut self.residues {
            for r in rmat {
                *r *= scale;
            }
        }
        report = self.passivity_report(freqs, tol);
        report
    }

    /// Enforce global scattering passivity while preserving in-band accuracy against `data`
    /// using iterative constrained residue least squares: each passivity violation at
    /// `ω_*` (including out-of-band spikes and `s -> ∞`) is pulled inside the unit ball
    /// via a weighted residue re-solve on the fixed stable poles, followed by a final
    /// global contraction guard if any residual overshoot remains.
    pub fn enforce_scattering_passivity_with_data(
        &mut self,
        data: &[(Frequency, Vec<Complex64>)],
        check_freqs: &[Frequency],
        tol: f64,
    ) -> PassivityReport {
        let refresh_errors = |model: &mut Self, data: &[(Frequency, Vec<Complex64>)]| {
            let m_ch = model.rows * model.cols;
            if data.is_empty()
                || m_ch == 0
                || data.iter().any(|(f, orig)| {
                    !f.into_base().is_finite()
                        || f.into_base() < 0.
                        || orig.len() != m_ch
                        || orig.iter().any(|z| !z.re.is_finite() || !z.im.is_finite())
                })
            {
                return;
            }
            let mut sum_sq = 0.;
            let mut max_err = 0_f64;
            for (freq, orig) in data {
                let est = model.at(*freq);
                for (z_est, &z_orig) in est.iter().zip(orig) {
                    let d = *z_est - z_orig;
                    let e = d.re.hypot(d.im);
                    sum_sq += e * e;
                    max_err = max_err.max(e);
                }
            }
            model.rms_error = (sum_sq / (data.len() * m_ch) as f64).sqrt();
            model.max_error = max_err;
        };

        let mut report = self.passivity_report(check_freqs, tol);
        if report.is_passive {
            return report;
        }
        let m_ch = self.rows.saturating_mul(self.cols);
        let data_valid = !data.is_empty()
            && self.constant.len() == m_ch
            && self.residues.iter().all(|r| r.len() == m_ch)
            && data.iter().all(|(f, mat)| {
                let hz = f.into_base();
                hz.is_finite()
                    && hz >= 0.
                    && mat.len() == m_ch
                    && mat.iter().all(|z| z.re.is_finite() && z.im.is_finite())
            });
        if !report.max_singular_value.is_finite()
            || self.rows != self.cols
            || self.rows == 0
            || !self.is_stable()
            || self.proportional.iter().any(|&e| e != 0.)
            || !data_valid
        {
            let fallback = self.enforce_scattering_passivity(check_freqs, tol);
            refresh_errors(self, data);
            return fallback;
        }

        let n = self.rows;
        let k_pts = data.len();
        let positive_min = data
            .iter()
            .map(|(f, _)| f.into_base())
            .filter(|&f| f > 0.)
            .fold(f64::INFINITY, f64::min);
        let f_max = data
            .iter()
            .map(|(f, _)| f.into_base())
            .fold(0_f64, f64::max);
        if !positive_min.is_finite() || f_max <= 0. {
            let fallback = self.enforce_scattering_passivity(check_freqs, tol);
            refresh_errors(self, data);
            return fallback;
        }
        let f_mid = positive_min.sqrt() * f_max.sqrt();
        let w_scale = crate::angular::angular(Frequency::from_base(f_mid)).into_base();
        if !(w_scale.is_finite() && w_scale > 0.) {
            let fallback = self.enforce_scattering_passivity(check_freqs, tol);
            refresh_errors(self, data);
            return fallback;
        }
        let inv_w = 1. / w_scale;

        let norm_poles: Vec<Complex64> =
            self.poles.iter().map(|&p| p.into_base() * inv_w).collect();
        let kinds = group_poles(&norm_poles);
        let n_basis: usize = kinds
            .iter()
            .map(|k| match k {
                PoleKind::Real(_) => 1,
                PoleKind::Pair { .. } => 2,
            })
            .sum();
        let mut grouped_poles = Vec::with_capacity(n_basis);
        for &k in &kinds {
            match k {
                PoleKind::Real(a) => grouped_poles.push(crate::AngularFrequency::from_base(
                    Complex64::new(a * w_scale, 0.),
                )),
                PoleKind::Pair { alpha, beta } => {
                    grouped_poles.push(crate::AngularFrequency::from_base(Complex64::new(
                        alpha * w_scale,
                        beta * w_scale,
                    )));
                    grouped_poles.push(crate::AngularFrequency::from_base(Complex64::new(
                        alpha * w_scale,
                        -beta * w_scale,
                    )));
                }
            }
        }
        if !grouped_poles
            .iter()
            .all(|p| p.into_base().re.is_finite() && p.into_base().im.is_finite())
        {
            let fallback = self.enforce_scattering_passivity(check_freqs, tol);
            refresh_errors(self, data);
            return fallback;
        }
        let n_cols = n_basis + 1; // residues + constant D

        let d_scale = self
            .constant
            .iter()
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        let data_scale = data
            .iter()
            .flat_map(|(_, mat)| mat.iter())
            .map(|z| z.re.hypot(z.im))
            .fold(0.0_f64, f64::max);
        let symmetric = (0..n).all(|i| {
            ((i + 1)..n).all(|j| {
                let u = i * n + j;
                let l = j * n + i;
                let d_sym = (self.constant[u] - self.constant[l]).abs() <= 1e-12 * d_scale;
                let r_sym = self.residues.iter().all(|rmat| {
                    let r_scale = rmat
                        .iter()
                        .map(|z| z.re.hypot(z.im))
                        .fold(0.0_f64, f64::max);
                    let d = rmat[u] - rmat[l];
                    d.re.hypot(d.im) <= 1e-12 * r_scale
                });
                let data_sym = data.iter().all(|(_, mat)| {
                    let d = mat[u] - mat[l];
                    d.re.hypot(d.im) <= 1e-12 * data_scale
                });
                d_sym && r_sym && data_sym
            })
        });
        let active_channels: Vec<usize> = if symmetric {
            let mut idx = Vec::with_capacity(n * (n + 1) / 2);
            for i in 0..n {
                for j in i..n {
                    idx.push(i * n + j);
                }
            }
            idx
        } else {
            (0..m_ch).collect()
        };

        // Constraints: `(s_norm_opt, weight, target_matrix)` where `None` means `s -> ∞` (D).
        let mut constraints: Vec<(Option<Complex64>, f64, Vec<Complex64>)> = Vec::new();
        let base_weight = (k_pts as f64).sqrt().max(2.0);

        for iter in 0..10 {
            if report.is_passive {
                break;
            }
            if !(report.max_singular_value.is_finite() && report.max_singular_value > 0.) {
                break;
            }
            let wf = report.worst_frequency.into_base();
            let target_scale = 0.99 / report.max_singular_value;
            let weight = base_weight * (1.5_f64).powi(iter / 2);
            if wf.is_infinite() {
                let target: Vec<Complex64> = self
                    .constant
                    .iter()
                    .map(|&d| Complex64::new(d * target_scale, 0.))
                    .collect();
                constraints.push((None, weight, target));
            } else {
                let w_val = crate::angular::angular(report.worst_frequency).into_base();
                let s_cur = self.at(report.worst_frequency);
                let target: Vec<Complex64> = s_cur.into_iter().map(|z| z * target_scale).collect();
                constraints.push((Some(Complex64::new(0., w_val * inv_w)), weight, target));
            }

            let n_rows = 2 * k_pts + 2 * constraints.len();
            let mut a_base = vec![0.; n_rows * n_cols];
            for (i, (freq, _)) in data.iter().enumerate() {
                let s = Complex64::new(0., crate::angular::angular(*freq).into_base() * inv_w);
                let phi = basis_cols(s, &kinds);
                let r_re = 2 * i;
                let r_im = 2 * i + 1;
                for (col, &ph) in phi.iter().enumerate() {
                    a_base[r_re * n_cols + col] = ph.re;
                    a_base[r_im * n_cols + col] = ph.im;
                }
                a_base[r_re * n_cols + n_basis] = 1.;
            }
            for (ci, (s_opt, weight, _)) in constraints.iter().enumerate() {
                let r_re = 2 * (k_pts + ci);
                let r_im = r_re + 1;
                if let Some(s) = *s_opt {
                    let phi = basis_cols(s, &kinds);
                    for (col, &ph) in phi.iter().enumerate() {
                        a_base[r_re * n_cols + col] = weight * ph.re;
                        a_base[r_im * n_cols + col] = weight * ph.im;
                    }
                    a_base[r_re * n_cols + n_basis] = *weight;
                } else {
                    // s -> ∞ constrains D only.
                    a_base[r_re * n_cols + n_basis] = *weight;
                }
            }

            let mut col_scales = vec![0.; n_cols];
            for j in 0..n_cols {
                let mut norm2 = 0.;
                for i in 0..n_rows {
                    let v = a_base[i * n_cols + j];
                    norm2 += v * v;
                }
                let sc = norm2.sqrt();
                col_scales[j] = if sc > 0. { sc } else { 1. };
                for i in 0..n_rows {
                    a_base[i * n_cols + j] /= col_scales[j];
                }
            }

            let mut new_residues = vec![vec![Complex64::new(0., 0.); m_ch]; n_basis];
            let mut new_constant = vec![0.; m_ch];
            let mut ok = true;

            for &ch in &active_channels {
                let mut a_work = a_base.clone();
                let mut b_vec = vec![0.; n_rows];
                for (i, (_, mat)) in data.iter().enumerate() {
                    let fv = mat[ch];
                    b_vec[2 * i] = fv.re;
                    b_vec[2 * i + 1] = fv.im;
                }
                for (ci, (_, weight, target)) in constraints.iter().enumerate() {
                    let r_re = 2 * (k_pts + ci);
                    let fv = target[ch];
                    b_vec[r_re] = weight * fv.re;
                    b_vec[r_re + 1] = weight * fv.im;
                }
                let Some(mut sol) = solve_least_squares(n_rows, n_cols, &mut a_work, &mut b_vec)
                else {
                    ok = false;
                    break;
                };
                for (xj, &sc) in sol.iter_mut().zip(&col_scales) {
                    *xj /= sc;
                }
                let mut col = 0usize;
                let mut p_idx = 0usize;
                for &k in &kinds {
                    match k {
                        PoleKind::Real(_) => {
                            let r = sol[col] * w_scale;
                            if !r.is_finite() {
                                ok = false;
                                break;
                            }
                            new_residues[p_idx][ch] = Complex64::new(r, 0.);
                            col += 1;
                            p_idx += 1;
                        }
                        PoleKind::Pair { .. } => {
                            let cr = sol[col] * w_scale;
                            let ci = sol[col + 1] * w_scale;
                            if !(cr.is_finite() && ci.is_finite()) {
                                ok = false;
                                break;
                            }
                            new_residues[p_idx][ch] = Complex64::new(cr, ci);
                            new_residues[p_idx + 1][ch] = Complex64::new(cr, -ci);
                            col += 2;
                            p_idx += 2;
                        }
                    }
                }
                if !ok || !sol[col].is_finite() {
                    ok = false;
                    break;
                }
                new_constant[ch] = sol[col];
            }
            if !ok {
                break;
            }
            if symmetric {
                for i in 0..n {
                    for j in (i + 1)..n {
                        let upper = i * n + j;
                        let lower = j * n + i;
                        new_constant[lower] = new_constant[upper];
                        for rmat in &mut new_residues {
                            rmat[lower] = rmat[upper];
                        }
                    }
                }
            }
            let prev_poles = std::mem::replace(&mut self.poles, grouped_poles.clone());
            let prev_residues = std::mem::replace(&mut self.residues, new_residues);
            let prev_constant = std::mem::replace(&mut self.constant, new_constant);
            let next_report = self.passivity_report(check_freqs, tol);
            if !next_report.max_singular_value.is_finite() {
                self.poles = prev_poles;
                self.residues = prev_residues;
                self.constant = prev_constant;
                break;
            }
            report = next_report;
        }

        // Guarantee strict passivity even if a tiny overshoot remains.
        if !report.is_passive {
            report = self.enforce_scattering_passivity(check_freqs, tol);
        }

        // Refresh fit error statistics against the original data.
        refresh_errors(self, data);
        report
    }
}

/// Householder QR reduction of an `m × n` matrix (`m >= n`) returning its upper-triangular
/// `n × n` factor `R` (row-major).
fn qr_upper(m: usize, n: usize, a: &mut [f64]) -> Vec<f64> {
    let mut v = vec![0.; m];
    for k in 0..n {
        let mut norm_sq = 0.;
        for i in k..m {
            let val = a[i * n + k];
            norm_sq += val * val;
        }
        let norm = norm_sq.sqrt();
        if !norm.is_finite() || norm == 0. {
            continue;
        }
        let x0 = a[k * n + k];
        let alpha = if x0 >= 0. { -norm } else { norm };
        let r = (0.5 * (alpha * alpha - x0 * alpha)).sqrt();
        if r == 0. {
            continue;
        }
        v[0] = (x0 - alpha) / (2. * r);
        for i in (k + 1)..m {
            v[i - k] = a[i * n + k] / (2. * r);
        }
        for j in k..n {
            let mut dot = 0.;
            for i in k..m {
                dot += v[i - k] * a[i * n + j];
            }
            let two_dot = 2. * dot;
            for i in k..m {
                a[i * n + j] -= two_dot * v[i - k];
            }
        }
    }
    let mut r_mat = vec![0.; n * n];
    for i in 0..n {
        for j in i..n {
            r_mat[i * n + j] = a[i * n + j];
        }
    }
    r_mat
}

/// Fit a common-pole `rows × cols` matrix rational model to complex frequency-response
/// samples `(freq, H(j 2π f))` using Fast-QR Relaxed Vector Fitting (Gustavsen 2006).
///
/// Each sample slice must have length `rows * cols` in row-major order. When `rows == cols`
/// and the input matrices are symmetric within `1e-12`, the fitted residue and constant
/// matrices are symmetrized so reciprocal networks remain exactly reciprocal.
pub fn fit_rational_matrix(
    rows: usize,
    cols: usize,
    samples: &[(Frequency, Vec<Complex64>)],
    options: VectorFitOptions,
) -> Result<RationalMatrixModel, VectorFitError> {
    let n = options.order;
    let m_ch = rows
        .checked_mul(cols)
        .ok_or(VectorFitError::InvalidOptions)?;
    if n == 0 || m_ch == 0 {
        return Err(VectorFitError::InvalidOptions);
    }
    if samples.len() < n + 2 {
        return Err(VectorFitError::InsufficientSamples);
    }
    let mut freqs = Vec::with_capacity(samples.len());
    let mut s_vals = Vec::with_capacity(samples.len());
    let mut largest = 0_f64;
    for (freq, mat) in samples {
        let fh = freq.into_base();
        if !fh.is_finite() || fh < 0. || mat.len() != m_ch {
            return Err(VectorFitError::NonFiniteData);
        }
        for z in mat {
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(VectorFitError::NonFiniteData);
            }
            largest = largest.max(z.re.abs()).max(z.im.abs());
        }
        freqs.push(fh);
        s_vals.push(Complex64::new(
            0.,
            crate::angular::angular(*freq).into_base(),
        ));
    }

    let k_pts = s_vals.len();
    let positive = || freqs.iter().copied().filter(|&f| f > 0.);
    let fmin = positive().fold(f64::INFINITY, f64::min);
    if fmin.is_infinite() {
        return Err(VectorFitError::InsufficientSamples);
    }
    let fmax = freqs.iter().copied().fold(0_f64, f64::max);
    let f_mid = fmin.sqrt() * fmax.sqrt();
    let scale = crate::angular::angular(Frequency::from_base(f_mid));
    let w_scale = scale.into_base();
    if !(w_scale.is_finite() && w_scale > 0.) {
        return Err(VectorFitError::NonFiniteData);
    }
    let inv_w = 1. / w_scale;
    let s_norm: Vec<Complex64> = s_vals.iter().map(|&s| s * inv_w).collect();
    let freqs_norm: Vec<f64> = freqs
        .iter()
        .map(|&f| f / scale.frequency().into_base())
        .collect();

    let exponent = if largest > 0. {
        largest.log2().floor()
    } else {
        0.
    };
    let pow2_scale = |val: f64, exp: f64| {
        let half = (0.5 * exp).trunc();
        val * half.exp2() * (exp - half).exp2()
    };
    let scaled_channels: Vec<Vec<Complex64>> = (0..m_ch)
        .map(|ch| {
            samples
                .iter()
                .map(|(_, mat)| {
                    let z = mat[ch];
                    Complex64::new(pow2_scale(z.re, -exponent), pow2_scale(z.im, -exponent))
                })
                .collect()
        })
        .collect();

    let symmetric = rows == cols
        && samples.iter().all(|(_, mat)| {
            (0..rows).all(|i| {
                ((i + 1)..rows).all(|j| {
                    let d = mat[i * cols + j] - mat[j * cols + i];
                    d.re.hypot(d.im) <= 1e-12 * largest
                })
            })
        });

    let active_channels: Vec<usize> = if symmetric {
        let mut idx = Vec::with_capacity(rows * (rows + 1) / 2);
        for i in 0..rows {
            for j in i..cols {
                idx.push(i * cols + j);
            }
        }
        idx
    } else {
        (0..m_ch).collect()
    };

    let f_scale = scaled_channels
        .iter()
        .flat_map(|ch| ch.iter())
        .map(|z| z.re.hypot(z.im))
        .fold(0_f64, f64::max);
    let f_scale = if f_scale > 0. { f_scale } else { 1. };

    let mut poles = initial_poles(&freqs_norm, n);
    let extra = usize::from(options.fit_constant) + usize::from(options.fit_proportional);
    let mut best_model: Option<RationalMatrixModel> = None;

    let solve_all_residues = |poles: &[Complex64]| -> Option<RationalMatrixModel> {
        let kinds = group_poles(poles);
        let n_basis: usize = kinds
            .iter()
            .map(|k| match k {
                PoleKind::Real(_) => 1,
                PoleKind::Pair { .. } => 2,
            })
            .sum();
        let n_cols = n_basis + extra;
        let n_rows = 2 * k_pts;
        let mut a_base = vec![0.; n_rows * n_cols];
        for (i, &s) in s_norm.iter().enumerate() {
            let phi = basis_cols(s, &kinds);
            let r_re = 2 * i;
            let r_im = 2 * i + 1;
            let mut col = 0;
            for &ph in &phi {
                a_base[r_re * n_cols + col] = ph.re;
                a_base[r_im * n_cols + col] = ph.im;
                col += 1;
            }
            if options.fit_constant {
                a_base[r_re * n_cols + col] = 1.;
                col += 1;
            }
            if options.fit_proportional {
                a_base[r_re * n_cols + col] = s.re;
                a_base[r_im * n_cols + col] = s.im;
            }
        }
        let mut col_scales = vec![0.; n_cols];
        for j in 0..n_cols {
            let mut norm2 = 0.;
            for i in 0..n_rows {
                let v = a_base[i * n_cols + j];
                norm2 += v * v;
            }
            let sc = norm2.sqrt();
            col_scales[j] = if sc > 0. { sc } else { 1. };
            for i in 0..n_rows {
                a_base[i * n_cols + j] /= col_scales[j];
            }
        }

        let mut out_poles = Vec::with_capacity(n_basis);
        for &k in &kinds {
            match k {
                PoleKind::Real(a) => out_poles.push(crate::AngularFrequency::from_base(
                    Complex64::new(a * w_scale, 0.),
                )),
                PoleKind::Pair { alpha, beta } => {
                    out_poles.push(crate::AngularFrequency::from_base(Complex64::new(
                        alpha * w_scale,
                        beta * w_scale,
                    )));
                    out_poles.push(crate::AngularFrequency::from_base(Complex64::new(
                        alpha * w_scale,
                        -beta * w_scale,
                    )));
                }
            }
        }
        let mut residues = vec![vec![Complex64::new(0., 0.); m_ch]; out_poles.len()];
        let mut constant = vec![0.; m_ch];
        let mut proportional = vec![0.; m_ch];

        for &ch in &active_channels {
            let mut a_work = a_base.clone();
            let mut b_vec = vec![0.; n_rows];
            for (i, &fv) in scaled_channels[ch].iter().enumerate() {
                b_vec[2 * i] = fv.re;
                b_vec[2 * i + 1] = fv.im;
            }
            let mut sol = solve_least_squares(n_rows, n_cols, &mut a_work, &mut b_vec)?;
            for (xj, &sc) in sol.iter_mut().zip(&col_scales) {
                *xj /= sc;
            }
            let mut col = 0usize;
            let mut p_idx = 0usize;
            for &k in &kinds {
                match k {
                    PoleKind::Real(_) => {
                        let r = pow2_scale(sol[col] * w_scale, exponent);
                        residues[p_idx][ch] = Complex64::new(r, 0.);
                        col += 1;
                        p_idx += 1;
                    }
                    PoleKind::Pair { .. } => {
                        let cr = pow2_scale(sol[col] * w_scale, exponent);
                        let ci = pow2_scale(sol[col + 1] * w_scale, exponent);
                        residues[p_idx][ch] = Complex64::new(cr, ci);
                        residues[p_idx + 1][ch] = Complex64::new(cr, -ci);
                        col += 2;
                        p_idx += 2;
                    }
                }
            }
            if options.fit_constant {
                constant[ch] = pow2_scale(sol[col], exponent);
                col += 1;
            }
            if options.fit_proportional {
                proportional[ch] = pow2_scale(sol[col] * inv_w, exponent);
            }
        }
        if symmetric {
            for i in 0..rows {
                for j in (i + 1)..cols {
                    let upper = i * cols + j;
                    let lower = j * cols + i;
                    constant[lower] = constant[upper];
                    proportional[lower] = proportional[upper];
                    for rmat in &mut residues {
                        rmat[lower] = rmat[upper];
                    }
                }
            }
        }

        let mut model = RationalMatrixModel {
            rows,
            cols,
            poles: out_poles,
            residues,
            constant,
            proportional,
            rms_error: 0.,
            max_error: 0.,
        };
        let mut sum_sq = 0.;
        let mut max_err = 0_f64;
        for (&s, (_, orig)) in s_vals.iter().zip(samples) {
            let est = model.eval(crate::AngularFrequency::from_base(s));
            for (z_est, &z_orig) in est.iter().zip(orig) {
                let d = *z_est - z_orig;
                let e = d.re.hypot(d.im);
                sum_sq += e * e;
                max_err = max_err.max(e);
            }
        }
        model.rms_error = (sum_sq / (k_pts * m_ch) as f64).sqrt();
        model.max_error = max_err;
        let all_finite = model.rms_error.is_finite()
            && model.max_error.is_finite()
            && model.constant.iter().all(|v| v.is_finite())
            && model.proportional.iter().all(|v| v.is_finite())
            && model
                .residues
                .iter()
                .all(|rm| rm.iter().all(|z| z.re.is_finite() && z.im.is_finite()));
        all_finite.then_some(model)
    };

    // Fast-QR multi-channel pole relocation loop.
    for _iter in 0..options.iterations {
        let kinds = group_poles(&poles);
        let n_basis: usize = kinds
            .iter()
            .map(|k| match k {
                PoleKind::Real(_) => 1,
                PoleKind::Pair { .. } => 2,
            })
            .sum();
        let n_res = n_basis + extra;
        let n_sigma = n_basis + usize::from(options.relax);
        let n_ch_cols = n_res + n_sigma;
        let n_ch_rows = 2 * k_pts;
        let relax_row = usize::from(options.relax);
        let n_stack_rows = active_channels.len() * n_sigma + relax_row;

        let mut stacked_a = vec![0.; n_stack_rows * n_sigma];
        let mut stacked_b = vec![0.; n_stack_rows];

        for (ch_pos, &ch) in active_channels.iter().enumerate() {
            let f_vals = &scaled_channels[ch];
            let mut ch_mat = vec![0.; n_ch_rows * (n_ch_cols + usize::from(!options.relax))];
            let stride = n_ch_cols + usize::from(!options.relax);
            for (i, (&s, &fv)) in s_norm.iter().zip(f_vals).enumerate() {
                let phi = basis_cols(s, &kinds);
                let r_re = 2 * i;
                let r_im = 2 * i + 1;
                let mut col = 0;
                for &ph in &phi {
                    ch_mat[r_re * stride + col] = ph.re;
                    ch_mat[r_im * stride + col] = ph.im;
                    col += 1;
                }
                if options.fit_constant {
                    ch_mat[r_re * stride + col] = 1.;
                    col += 1;
                }
                if options.fit_proportional {
                    ch_mat[r_re * stride + col] = s.re;
                    ch_mat[r_im * stride + col] = s.im;
                    col += 1;
                }
                for &ph in &phi {
                    let term = -fv * ph;
                    ch_mat[r_re * stride + col] = term.re;
                    ch_mat[r_im * stride + col] = term.im;
                    col += 1;
                }
                if options.relax {
                    ch_mat[r_re * stride + col] = -fv.re;
                    ch_mat[r_im * stride + col] = -fv.im;
                } else {
                    ch_mat[r_re * stride + col] = fv.re;
                    ch_mat[r_im * stride + col] = fv.im;
                }
            }
            let r_upper = qr_upper(n_ch_rows, stride, &mut ch_mat);
            let row_offset = ch_pos * n_sigma;
            for r in 0..n_sigma {
                for c in 0..n_sigma {
                    stacked_a[(row_offset + r) * n_sigma + c] =
                        r_upper[(n_res + r) * stride + (n_res + c)];
                }
                if !options.relax {
                    stacked_b[row_offset + r] = r_upper[(n_res + r) * stride + n_ch_cols];
                }
            }
        }

        if options.relax {
            let r_norm = active_channels.len() * n_sigma;
            let w = f_scale * ((k_pts * active_channels.len()) as f64).sqrt();
            for &s in &s_norm {
                let phi = basis_cols(s, &kinds);
                for (j, &ph) in phi.iter().enumerate() {
                    stacked_a[r_norm * n_sigma + j] += w * ph.re;
                }
                stacked_a[r_norm * n_sigma + n_basis] += w;
            }
            stacked_b[r_norm] = w * (k_pts as f64);
        }

        let mut col_scales = vec![0.; n_sigma];
        for j in 0..n_sigma {
            let mut norm2 = 0.;
            for i in 0..n_stack_rows {
                let v = stacked_a[i * n_sigma + j];
                norm2 += v * v;
            }
            let sc = norm2.sqrt();
            col_scales[j] = if sc > 0. { sc } else { 1. };
            for i in 0..n_stack_rows {
                stacked_a[i * n_sigma + j] /= col_scales[j];
            }
        }

        let Some(mut x) =
            solve_least_squares(n_stack_rows, n_sigma, &mut stacked_a, &mut stacked_b)
        else {
            break;
        };
        for (xj, &sc) in x.iter_mut().zip(&col_scales) {
            *xj /= sc;
        }
        let c_tilde = &x[..n_basis];
        let mut d_tilde = if options.relax { x[n_basis] } else { 1. };
        if d_tilde.abs() < 1e-8 {
            d_tilde = if d_tilde < 0. { -1e-8 } else { 1e-8 };
        }

        let mut h = vec![0.; n_basis * n_basis];
        let mut idx = 0usize;
        for &k in &kinds {
            match k {
                PoleKind::Real(a) => {
                    h[idx * n_basis + idx] = a;
                    for j in 0..n_basis {
                        h[idx * n_basis + j] -= c_tilde[j] / d_tilde;
                    }
                    idx += 1;
                }
                PoleKind::Pair { alpha, beta } => {
                    h[idx * n_basis + idx] = alpha;
                    h[idx * n_basis + idx + 1] = beta;
                    h[(idx + 1) * n_basis + idx] = -beta;
                    h[(idx + 1) * n_basis + idx + 1] = alpha;
                    for j in 0..n_basis {
                        h[idx * n_basis + j] -= 2. * c_tilde[j] / d_tilde;
                    }
                    idx += 2;
                }
            }
        }

        let Some(mut next_poles) = real_eigenvalues(n_basis, &mut h) else {
            break;
        };
        if options.enforce_stability {
            for p in &mut next_poles {
                if p.re > 0. {
                    p.re = -p.re;
                } else if p.re == 0. {
                    p.re = -1e-6 * p.im.abs().max(1.);
                }
            }
        }
        next_poles.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| b.im.total_cmp(&a.im)));
        poles = next_poles;
        if let Some(cand) = solve_all_residues(&poles)
            && best_model
                .as_ref()
                .is_none_or(|b| cand.rms_error < b.rms_error)
        {
            best_model = Some(cand);
        }
    }

    best_model
        .or_else(|| solve_all_residues(&poles))
        .ok_or(VectorFitError::Convergence)
}
