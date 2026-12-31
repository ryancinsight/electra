use super::{Complex64, ElectricalImpedance, Frequency, TouchstoneNP};

use crate::ElectricConductance;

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
        let n = self.ports;
        if new_refs.len() != n || self.references.len() != n {
            return None;
        }
        let mut gamma = Vec::with_capacity(n);
        let mut a_scale = Vec::with_capacity(n);
        for (old, new) in self.references.iter().zip(new_refs) {
            let z0 = old.into_base();
            let z1 = new.into_base();
            if !(z0.is_finite() && z0 > 0. && z1.is_finite() && z1 > 0.) {
                return None;
            }
            let g = (z1 - z0) / (z1 + z0);
            let a = (1. - g * g).sqrt();
            if !(a.is_finite() && a > 0.) {
                return None;
            }
            gamma.push(g);
            a_scale.push(a);
        }
        let mut points = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut left = vec![Complex64::new(0., 0.); n * n];
            let mut right = vec![Complex64::new(0., 0.); n * n];
            for i in 0..n {
                for j in 0..n {
                    let delta = if i == j { 1. } else { 0. };
                    left[i * n + j] = Complex64::new(delta, 0.) - s[i * n + j] * gamma[i];
                    right[i * n + j] = s[i * n + j] - Complex64::new(delta * gamma[i], 0.);
                }
            }
            let mut lt = transpose_c(n, &left);
            let mut rt = transpose_c(n, &right);
            solve_complex_multi(n, &mut lt, &mut rt)?;
            let mut s_new = transpose_c(n, &rt);
            for i in 0..n {
                for j in 0..n {
                    s_new[i * n + j] *= a_scale[j] / a_scale[i];
                }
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
            Some((*frequency, result.into_iter().map(wrap).collect()))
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
        if !best.is_finite() || best <= 1e-15 {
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
