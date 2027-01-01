use super::{
    Complex64, ElectricalImpedance, MixedMode4P, MixedModePoint, Touchstone2P, TouchstoneError,
    TouchstoneNP, check_reference,
};
use super::{DataFormat, Frequency, check_freq, finite};

use crate::{AmplitudeLevel, Dimensionless, Neper};

impl MixedMode4P {
    /// Transform back to a single-ended 4-port [`TouchstoneNP`] with port pairing `(pair1, pair2)`.
    pub fn to_single_ended(
        &self,
        pair1: (usize, usize),
        pair2: (usize, usize),
    ) -> Result<TouchstoneNP, TouchstoneError> {
        let perm = validate_port_pairs(pair1, pair2)?;
        let z0 = ElectricalImpedance::from_base(0.5 * self.differential_reference.into_base());
        // For the orthogonal transform, Zd = 2 Z0 and Zc = Z0/2.
        // Multiplication by powers of two is exact for representable values.
        if check_reference(self.differential_reference)?
            != 4. * check_reference(self.common_reference)?
        {
            return Err(TouchstoneError::InvalidReference);
        }
        if self.points.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let mut previous = None;
        let mut points = Vec::with_capacity(self.points.len());
        for pt in &self.points {
            let hz = pt.frequency.into_base();
            check_freq(hz, previous)?;
            previous = Some(hz);
            let mut smm = [Complex64::new(0., 0.); 16];
            for r in 0..2 {
                for c in 0..2 {
                    smm[r * 4 + c] = pt.sdd[r][c];
                    smm[r * 4 + (c + 2)] = pt.sdc[r][c];
                    smm[(r + 2) * 4 + c] = pt.scd[r][c];
                    smm[(r + 2) * 4 + (c + 2)] = pt.scc[r][c];
                }
            }
            // Inverse Bockelman-Eisenstadt transform: S_perm = M^T * S_mm * M.
            let m = mixed_mode_matrix();
            let mt = transpose_4x4(m);
            let s_perm = mul_4x4(mt, mul_4x4_right(smm, m));
            if !finite(&s_perm) {
                return Err(TouchstoneError::MalformedData);
            }
            let mut s = vec![Complex64::new(0., 0.); 16];
            for i in 0..4 {
                for j in 0..4 {
                    s[perm[i] * 4 + perm[j]] = s_perm[i * 4 + j];
                }
            }
            points.push((pt.frequency, s));
        }
        Ok(TouchstoneNP {
            ports: 4,
            references: vec![z0; 4],
            points,
        })
    }

    /// Extract the differential-mode 2-port network (`SDD`) referenced to `2 * Z0`.
    #[must_use]
    pub fn to_differential_2p(&self) -> Touchstone2P {
        Touchstone2P {
            reference: self.differential_reference,
            points: self
                .points
                .iter()
                .map(|pt| (pt.frequency, pt.sdd))
                .collect(),
        }
    }

    /// Extract the common-mode 2-port network (`SCC`) referenced to `Z0 / 2`.
    #[must_use]
    pub fn to_common_2p(&self) -> Touchstone2P {
        Touchstone2P {
            reference: self.common_reference,
            points: self
                .points
                .iter()
                .map(|pt| (pt.frequency, pt.scc))
                .collect(),
        }
    }

    /// Differential insertion loss (`-20 log10 |SDD21|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn differential_insertion_loss(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.sdd[1][0].re.hypot(pt.sdd[1][0].im);
                let level = -AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }

    /// Differential return loss (`-20 log10 |SDD11|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn differential_return_loss(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.sdd[0][0].re.hypot(pt.sdd[0][0].im);
                let level = -AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }

    /// Differential-to-common mode conversion (`20 log10 |SCD21|`) as an [`AmplitudeLevel`].
    #[must_use]
    pub fn mode_conversion(&self) -> Vec<(Frequency, AmplitudeLevel)> {
        self.points
            .iter()
            .map(|pt| {
                let mag = pt.scd[1][0].re.hypot(pt.scd[1][0].im);
                let level = AmplitudeLevel::from_ratio(
                    Dimensionless::from_base(mag),
                    Dimensionless::from_base(1.),
                )
                .unwrap_or_else(|| AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
                (pt.frequency, level)
            })
            .collect()
    }
}

fn validate_port_pairs(
    pair1: (usize, usize),
    pair2: (usize, usize),
) -> Result<[usize; 4], TouchstoneError> {
    let perm = [pair1.0, pair1.1, pair2.0, pair2.1];
    let mut seen = [false; 4];
    for &p in &perm {
        if p >= 4 || seen[p] {
            return Err(TouchstoneError::InvalidOption);
        }
        seen[p] = true;
    }
    Ok(perm)
}

fn mixed_mode_matrix() -> [f64; 16] {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    [
        s, -s, 0., 0., // D1
        0., 0., s, -s, // D2
        s, s, 0., 0., // C1
        0., 0., s, s, // C2
    ]
}

fn transpose_4x4(m: [f64; 16]) -> [f64; 16] {
    let mut out = [0.; 16];
    for r in 0..4 {
        for c in 0..4 {
            out[c * 4 + r] = m[r * 4 + c];
        }
    }
    out
}

fn mul_4x4(a: [f64; 16], b: [Complex64; 16]) -> [Complex64; 16] {
    let mut out = [Complex64::new(0., 0.); 16];
    for r in 0..4 {
        for c in 0..4 {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..4 {
                sum += b[k * 4 + c] * a[r * 4 + k];
            }
            out[r * 4 + c] = sum;
        }
    }
    out
}

fn mul_4x4_right(a: [Complex64; 16], b: [f64; 16]) -> [Complex64; 16] {
    let mut out = [Complex64::new(0., 0.); 16];
    for r in 0..4 {
        for c in 0..4 {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..4 {
                sum += a[r * 4 + k] * b[k * 4 + c];
            }
            out[r * 4 + c] = sum;
        }
    }
    out
}

impl TouchstoneNP {
    /// Transform a single-ended 4-port network into mixed-mode `[[SDD, SDC], [SCD, SCC]]` form
    /// using the orthogonal Bockelman-Eisenstadt transform.
    pub fn to_mixed_mode(
        &self,
        pair1: (usize, usize),
        pair2: (usize, usize),
    ) -> Result<MixedMode4P, TouchstoneError> {
        if self.ports != 4 || self.references.len() != 4 {
            return Err(TouchstoneError::InvalidOption);
        }
        let perm = validate_port_pairs(pair1, pair2)?;
        self.validate(DataFormat::Ri)?;
        let z0 = self.references[0].into_base();
        let differential_reference = ElectricalImpedance::from_base(2. * z0);
        let common_reference = ElectricalImpedance::from_base(0.5 * z0);
        check_reference(differential_reference)?;
        if 2. * check_reference(common_reference)? != z0
            || self.references.iter().any(|r| r.into_base() != z0)
        {
            return Err(TouchstoneError::InvalidReference);
        }
        let m = mixed_mode_matrix();
        let mt = transpose_4x4(m);
        let mut points = Vec::with_capacity(self.points.len());
        for (freq, s) in &self.points {
            let mut s_perm = [Complex64::new(0., 0.); 16];
            for i in 0..4 {
                for j in 0..4 {
                    s_perm[i * 4 + j] = s[perm[i] * 4 + perm[j]];
                }
            }
            let smm = mul_4x4(m, mul_4x4_right(s_perm, mt));
            if !finite(&smm) {
                return Err(TouchstoneError::MalformedData);
            }
            let block = |r0: usize, c0: usize| {
                [
                    [smm[r0 * 4 + c0], smm[r0 * 4 + c0 + 1]],
                    [smm[(r0 + 1) * 4 + c0], smm[(r0 + 1) * 4 + c0 + 1]],
                ]
            };
            points.push(MixedModePoint {
                frequency: *freq,
                sdd: block(0, 0),
                sdc: block(0, 2),
                scd: block(2, 0),
                scc: block(2, 2),
            });
        }
        Ok(MixedMode4P {
            differential_reference,
            common_reference,
            points,
        })
    }
}
