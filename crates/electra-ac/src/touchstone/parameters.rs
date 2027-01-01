use super::{Complex64, DataFormat, ElectricalImpedance, Frequency, TouchstoneNP, finite};

use crate::ElectricConductance;

/// Coefficients of a real power-wave reference change. Store the distance
/// to the nearer endpoint independently so that even when Γ rounds to ±1
/// an open or short still maps to itself.
pub(super) struct ReferenceChange {
    gamma: f64,
    complement: f64,
    scale: f64,
}

impl ReferenceChange {
    pub(super) fn new(old: ElectricalImpedance, new: ElectricalImpedance) -> Option<Self> {
        let old = super::check_reference(old).ok()?;
        let new = super::check_reference(new).ok()?;
        // Preserve adjacent references. Halve before adding only on overflow.
        let sum = new + old;
        let gamma = if sum.is_finite() {
            (new - old) / sum
        } else {
            ((new - old) * 0.5) / (new * 0.5 + old * 0.5)
        };
        let t = old.min(new) / old.max(new);
        // 1-|Γ| = 2t/(1+t), sqrt(1-Γ²) = 2sqrt(t)/(1+t).
        (t > 0.).then(|| Self {
            gamma,
            complement: 2. * t / (1. + t),
            scale: 2. * t.sqrt() / (1. + t),
        })
    }

    /// Diagonal of (I-ΓS, S-Γ). In the endpoint half of the interval,
    /// subtract the exact endpoint first (Sterbenz for nearby samples).
    /// If an active termination cancels the denominator within the four
    /// rounded operations forming ΓS, the pole cannot be resolved.
    pub(super) fn diagonal(&self, s: Complex64) -> (Complex64, Complex64) {
        let one = Complex64::from(1.);
        let (left, right) = if self.gamma.abs() >= 0.5 {
            let h = self.gamma.signum();
            let delta = h * self.complement;
            (
                one - s * h + s * delta,
                s - Complex64::from(h) + Complex64::from(delta),
            )
        } else {
            (one - s * self.gamma, s - Complex64::from(self.gamma))
        };
        let left = if s.re.abs() > 1. && left.re.hypot(left.im) <= 4. * f64::EPSILON {
            Complex64::from(0.)
        } else {
            left
        };
        (left, right)
    }
}

impl TouchstoneNP {
    /// Convert scattering parameters to impedance parameters `Z = R^{1/2} (I+S)(I-S)^{-1} R^{1/2}`.
    #[must_use]
    pub fn to_z_parameters(&self) -> Option<Vec<(Frequency, Vec<ElectricalImpedance<Complex64>>)>> {
        self.immittance(1., f64::sqrt, ElectricalImpedance::from_base)
    }

    /// Convert scattering parameters to admittance parameters `Y = R^{-1/2} (I-S)(I+S)^{-1} R^{-1/2}`.
    #[must_use]
    pub fn to_y_parameters(&self) -> Option<Vec<(Frequency, Vec<ElectricConductance<Complex64>>)>> {
        self.immittance(-1., |r| r.sqrt().recip(), ElectricConductance::from_base)
    }

    /// Renormalize port reference impedances via the exact Kurokawa power-wave transform
    /// `S' = A^{-1} (S - Γ)(I - Γ S)^{-1} A`.
    #[must_use]
    pub fn renormalize(&self, new_refs: &[ElectricalImpedance]) -> Option<Self> {
        self.validate(DataFormat::Ri).ok()?;
        let n = self.ports;
        if new_refs.len() != n {
            return None;
        }
        let changes = self
            .references
            .iter()
            .zip(new_refs)
            .map(|(&old, &new)| ReferenceChange::new(old, new))
            .collect::<Option<Vec<_>>>()?;
        let mut points = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut left = vec![Complex64::new(0., 0.); n * n];
            let mut right = vec![Complex64::new(0., 0.); n * n];
            for (i, change) in changes.iter().enumerate() {
                for j in 0..n {
                    let index = i * n + j;
                    let value = s[index];
                    (left[index], right[index]) = if i == j {
                        change.diagonal(value)
                    } else {
                        (-value * change.gamma, value)
                    };
                }
            }
            let mut lt = transpose_c(n, &left);
            let mut rt = transpose_c(n, &right);
            solve_complex_multi(n, &mut lt, &mut rt)?;
            let mut s_new = transpose_c(n, &rt);
            for i in 0..n {
                for j in 0..n {
                    s_new[i * n + j] *= changes[j].scale / changes[i].scale;
                }
            }
            if !finite(&s_new) {
                return None;
            }
            points.push((*freq, s_new));
        }
        Some(Self {
            ports: n,
            references: new_refs.to_vec(),
            points,
        })
    }

    /// `D (I + sign S)(I - sign S)^{-1} D` with the diagonal `D` from the references.
    fn immittance<Q>(
        &self,
        sign: f64,
        scale: fn(f64) -> f64,
        wrap: fn(Complex64) -> Q,
    ) -> Option<Vec<(Frequency, Vec<Q>)>> {
        self.validate(DataFormat::Ri).ok()?;
        let n = self.ports;
        let scales = self.references.iter().map(|r| scale(r.into_base()));
        let scales: Vec<f64> = scales.collect();
        let convert = |(frequency, s): &(Frequency, Vec<Complex64>)| {
            let sum = |sign: f64| {
                let mut sum: Vec<_> = s.iter().map(|z| *z * sign).collect();
                for port in 0..n {
                    sum[port * (n + 1)] += Complex64::new(1., 0.);
                }
                // X (I - S) = I + S is solved in its transposed form.
                transpose_c(n, &sum)
            };
            let (mut left, mut right) = (sum(-sign), sum(sign));
            solve_complex_multi(n, &mut left, &mut right)?;
            let mut result = transpose_c(n, &right);
            for (row, values) in result.chunks_exact_mut(n).enumerate() {
                for (value, column) in values.iter_mut().zip(&scales) {
                    *value *= scales[row] * column;
                }
            }
            finite(&result).then(|| (*frequency, result.into_iter().map(wrap).collect()))
        };
        self.points.iter().map(convert).collect()
    }
}

fn transpose_c(n: usize, m: &[Complex64]) -> Vec<Complex64> {
    let mut out = vec![Complex64::new(0., 0.); n * n];
    for i in 0..n {
        for j in 0..n {
            out[j * n + i] = m[i * n + j];
        }
    }
    out
}

fn solve_complex_multi(n: usize, a: &mut [Complex64], b: &mut [Complex64]) -> Option<()> {
    // An elimination step performs a complex division, multiplication and
    // subtraction. Allow 16 unit roundoffs per step on the column scale
    // including element growth. A small isolated diagonal scales itself.
    let mut scales = vec![0_f64; n];
    for row in a.chunks_exact(n) {
        for (scale, z) in scales.iter_mut().zip(row) {
            *scale = scale.max(z.re.hypot(z.im));
        }
    }
    for k in 0..n {
        let mut pivot = k;
        let mut best = a[k * n + k].re.hypot(a[k * n + k].im);
        for i in (k + 1)..n {
            let v = a[i * n + k].re.hypot(a[i * n + k].im);
            if v > best {
                best = v;
                pivot = i;
            }
        }
        if !best.is_finite() || best <= (8. * f64::EPSILON * k as f64) * scales[k] {
            return None;
        }
        if pivot != k {
            for j in 0..n {
                a.swap(k * n + j, pivot * n + j);
                b.swap(k * n + j, pivot * n + j);
            }
        }
        let diag = a[k * n + k];
        for i in (k + 1)..n {
            let factor = a[i * n + k] / diag;
            a[i * n + k] = Complex64::new(0., 0.);
            for j in (k + 1)..n {
                let v = a[k * n + j];
                a[i * n + j] -= factor * v;
                let z = a[i * n + j];
                scales[j] = scales[j].max(z.re.hypot(z.im));
            }
            for j in 0..n {
                let v = b[k * n + j];
                b[i * n + j] -= factor * v;
            }
        }
    }
    for k in (0..n).rev() {
        let diag = a[k * n + k];
        for col in 0..n {
            let mut sum = b[k * n + col];
            for j in (k + 1)..n {
                sum -= a[k * n + j] * b[j * n + col];
            }
            b[k * n + col] = sum / diag;
        }
    }
    Some(())
}
