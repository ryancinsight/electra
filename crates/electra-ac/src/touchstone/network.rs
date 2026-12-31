use super::{
    Complex64, DataFormat, ElectricalImpedance, FreqUnit, Frequency, Touchstone1P, Touchstone2P,
    TouchstoneError, TouchstoneNP, check_freq, check_reference, check_table, finite,
    matrix_max_singular_value,
};

use super::codec::parse_v1;
use super::writer::{write_options, write_record};
use crate::interconnect::Line;
use std::io::{self, Write};

impl Touchstone1P {
    /// Parse a Touchstone v1 `.s1p` document.
    pub fn parse(source: &str) -> Result<Self, TouchstoneError> {
        let (reference, points) = parse_v1(source, 1)?;
        Ok(Self {
            reference,
            points: points.into_iter().map(|(f, s)| (f, s[0])).collect(),
        })
    }

    /// Build a `.s1p` table from complex driving-point impedances `Z(f)` via
    /// `S11 = (Z - Z0) / (Z + Z0)`.
    pub fn from_impedances(
        reference: ElectricalImpedance,
        samples: &[(Frequency, ElectricalImpedance<Complex64>)],
    ) -> Result<Self, TouchstoneError> {
        let z0 = check_reference(reference)?;
        if samples.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let z0c = Complex64::from(z0);
        let mut points = Vec::with_capacity(samples.len());
        let mut prev = None;
        for &(freq, z_qty) in samples {
            let f_hz = freq.into_base();
            let f = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let z = z_qty.into_base();
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(TouchstoneError::MalformedData);
            }
            let s11 = (z - z0c) / (z + z0c);
            if !s11.re.is_finite() || !s11.im.is_finite() {
                return Err(TouchstoneError::MalformedData);
            }
            points.push((f, s11));
        }
        Ok(Self { reference, points })
    }

    /// True if `|S11| <= 1 + tol` at every frequency point.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points
            .iter()
            .all(|&(_, s11)| s11.re.hypot(s11.im) <= limit)
    }

    /// Renormalize `S11` to a new real positive port reference impedance `new_reference`.
    #[must_use]
    pub fn renormalize(&self, new_reference: ElectricalImpedance) -> Option<Self> {
        let z0 = self.reference.into_base();
        let z1 = new_reference.into_base();
        if !(z0.is_finite() && z0 > 0. && z1.is_finite() && z1 > 0.) {
            return None;
        }
        let gamma = (z1 - z0) / (z1 + z0);
        let one = Complex64::new(1., 0.);
        let mut points = Vec::with_capacity(self.points.len());
        for &(f, s) in &self.points {
            let denom = one - s * gamma;
            if denom.re.hypot(denom.im) <= 1e-15 {
                return None;
            }
            let s_new = (s - Complex64::new(gamma, 0.)) / denom;
            if !(s_new.re.is_finite() && s_new.im.is_finite()) {
                return None;
            }
            points.push((f, s_new));
        }
        Some(Self {
            reference: new_reference,
            points,
        })
    }

    /// Write a Touchstone v1 `.s1p` document.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let points = self.points.iter();
        let points = points.map(|(f, z)| (*f, std::slice::from_ref(z)));
        check_table([self.reference], 1, points, format)?;
        write_options(out, freq_unit, format, self.reference)?;
        for (freq, s11) in &self.points {
            write_record(out, *freq, freq_unit, format, [s11])?;
        }
        Ok(())
    }
}

impl Touchstone2P {
    /// Parse a Touchstone v1 `.s2p` document.
    ///
    /// Follows the Touchstone v1 column order: `freq S11 S21 S12 S22`.
    pub fn parse(source: &str) -> Result<Self, TouchstoneError> {
        let (reference, points) = parse_v1(source, 2)?;
        let square = |s: Vec<Complex64>| [[s[0], s[1]], [s[2], s[3]]];
        Ok(Self {
            reference,
            points: points.into_iter().map(|(f, s)| (f, square(s))).collect(),
        })
    }

    /// Evaluate uniform distributed [`Line`] models across their frequencies into a `.s2p` table.
    pub fn from_lines(
        reference: ElectricalImpedance,
        samples: &[(Frequency, Line)],
    ) -> Result<Self, TouchstoneError> {
        check_reference(reference)?;
        if samples.is_empty() {
            return Err(TouchstoneError::Empty);
        }
        let mut points = Vec::with_capacity(samples.len());
        let mut prev = None;
        for &(freq, line) in samples {
            let f_hz = freq.into_base();
            let f = check_freq(f_hz, prev)?;
            prev = Some(f_hz);
            let tp = line
                .at(f, reference)
                .ok_or(TouchstoneError::MalformedData)?;
            points.push((
                f,
                [
                    [tp.reflection, tp.transmission],
                    [tp.transmission, tp.reflection],
                ],
            ));
        }
        Ok(Self { reference, points })
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every point.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points.iter().all(|(_, [[s11, s12], [s21, s22]])| {
            // Larger eigenvalue of the Hermitian matrix of S. Its form loses no digits where
            // both are equal, as for a network without losses.
            let square = |z: &Complex64| z.re * z.re + z.im * z.im;
            let (a, d) = (square(s11) + square(s21), square(s12) + square(s22));
            let c = s11.conj() * *s12 + s21.conj() * *s22;
            let spread = (0.5 * (a - d)).hypot(c.re.hypot(c.im));
            (0.5 * (a + d) + spread).sqrt() <= limit
        })
    }

    /// Maximum reciprocity mismatch `|S12 - S21|` across all frequency points. Not a number
    /// if a parameter is none.
    #[must_use]
    pub fn max_reciprocity_error(&self) -> f64 {
        largest(self.points.iter().map(|(_, s)| s[0][1] - s[1][0]))
    }

    /// Write a Touchstone v1 `.s2p` document using the standard `freq S11 S21 S12 S22` ordering.
    pub fn write(
        &self,
        freq_unit: FreqUnit,
        format: DataFormat,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let points = self.points.iter();
        check_table(
            [self.reference; 2],
            2,
            points.map(|(f, z)| (*f, z.as_flattened())),
            format,
        )?;
        write_options(out, freq_unit, format, self.reference)?;
        for (freq, [[s11, s12], [s21, s22]]) in &self.points {
            write_record(out, *freq, freq_unit, format, [s11, s21, s12, s22])?;
        }
        Ok(())
    }

    /// Cascade `self` followed by `rhs` using the exact Redheffer star product.
    pub fn cascade(&self, rhs: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, rhs)?;
        let one = Complex64::new(1., 0.);
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, a), &(_, b)) in self.points.iter().zip(&rhs.points) {
            let d = one - a[1][1] * b[0][0];
            if d.re.hypot(d.im) <= 1e-15 {
                return Err(TouchstoneError::MalformedData);
            }
            let s11 = a[0][0] + a[0][1] * b[0][0] * a[1][0] / d;
            let s21 = b[1][0] * a[1][0] / d;
            let s12 = a[0][1] * b[0][1] / d;
            let s22 = b[1][1] + b[1][0] * a[1][1] * b[0][1] / d;
            points.push((f, [[s11, s12], [s21, s22]]));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Remove `fixture` from the left (port 1) side of `self` via transfer-matrix inversion
    /// `T_dut = T_fixture^{-1} T_meas`.
    pub fn deembed_left(&self, fixture: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, fixture)?;
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, meas), &(_, fix)) in self.points.iter().zip(&fixture.points) {
            let t_meas = s_to_t(meas).ok_or(TouchstoneError::MalformedData)?;
            let t_fix = s_to_t(fix).ok_or(TouchstoneError::MalformedData)?;
            let t_inv = inv_2x2(t_fix).ok_or(TouchstoneError::MalformedData)?;
            let t_dut = mul_2x2(t_inv, t_meas);
            let s_dut = t_to_s(t_dut).ok_or(TouchstoneError::MalformedData)?;
            points.push((f, s_dut));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Remove `fixture` from the right (port 2) side of `self` via transfer-matrix inversion
    /// `T_dut = T_meas T_fixture^{-1}`.
    pub fn deembed_right(&self, fixture: &Self) -> Result<Self, TouchstoneError> {
        check_pair_compat(self, fixture)?;
        let mut points = Vec::with_capacity(self.points.len());
        for (&(f, meas), &(_, fix)) in self.points.iter().zip(&fixture.points) {
            let t_meas = s_to_t(meas).ok_or(TouchstoneError::MalformedData)?;
            let t_fix = s_to_t(fix).ok_or(TouchstoneError::MalformedData)?;
            let t_inv = inv_2x2(t_fix).ok_or(TouchstoneError::MalformedData)?;
            let t_dut = mul_2x2(t_meas, t_inv);
            let s_dut = t_to_s(t_dut).ok_or(TouchstoneError::MalformedData)?;
            points.push((f, s_dut));
        }
        Ok(Self {
            reference: self.reference,
            points,
        })
    }

    /// Renormalize both ports to `new_reference` using the exact Kurokawa power-wave transform.
    #[must_use]
    pub fn renormalize(&self, new_reference: ElectricalImpedance) -> Option<Self> {
        let np = TouchstoneNP::from(self.clone()).renormalize(&[new_reference, new_reference])?;
        let points = np
            .points
            .into_iter()
            .map(|(f, m)| (f, [[m[0], m[1]], [m[2], m[3]]]))
            .collect();
        Some(Self {
            reference: new_reference,
            points,
        })
    }
}

fn check_pair_compat(a: &Touchstone2P, b: &Touchstone2P) -> Result<(), TouchstoneError> {
    check_reference(a.reference)?;
    check_reference(b.reference)?;
    let za = a.reference.into_base();
    let zb = b.reference.into_base();
    if (za - zb).abs() > 1e-12 * za.max(zb) {
        return Err(TouchstoneError::InvalidReference);
    }
    if a.points.len() != b.points.len() {
        return Err(TouchstoneError::MalformedData);
    }
    for ((fa, _), (fb, _)) in a.points.iter().zip(&b.points) {
        let ha = fa.into_base();
        let hb = fb.into_base();
        if (ha - hb).abs() > 1e-12 * ha.max(hb) {
            return Err(TouchstoneError::MalformedData);
        }
    }
    Ok(())
}

fn s_to_t(s: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let s21 = s[1][0];
    if s21.re.hypot(s21.im) <= 1e-15 {
        return None;
    }
    let det = s[0][0] * s[1][1] - s[0][1] * s21;
    Some([
        [-det / s21, s[0][0] / s21],
        [-s[1][1] / s21, Complex64::new(1., 0.) / s21],
    ])
}

fn t_to_s(t: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let t22 = t[1][1];
    if t22.re.hypot(t22.im) <= 1e-15 {
        return None;
    }
    let det = t[0][0] * t22 - t[0][1] * t[1][0];
    Some([
        [t[0][1] / t22, det / t22],
        [Complex64::new(1., 0.) / t22, -t[1][0] / t22],
    ])
}

fn mul_2x2(a: [[Complex64; 2]; 2], b: [[Complex64; 2]; 2]) -> [[Complex64; 2]; 2] {
    [
        [
            a[0][0] * b[0][0] + a[0][1] * b[1][0],
            a[0][0] * b[0][1] + a[0][1] * b[1][1],
        ],
        [
            a[1][0] * b[0][0] + a[1][1] * b[1][0],
            a[1][0] * b[0][1] + a[1][1] * b[1][1],
        ],
    ]
}

fn inv_2x2(a: [[Complex64; 2]; 2]) -> Option<[[Complex64; 2]; 2]> {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if det.re.hypot(det.im) <= 1e-15 {
        return None;
    }
    Some([
        [a[1][1] / det, -a[0][1] / det],
        [-a[1][0] / det, a[0][0] / det],
    ])
}

impl TouchstoneNP {
    /// Largest singular value of `S(f)` across all tabulated frequencies and the frequency
    /// where it occurs (`None` if empty or non-finite).
    #[must_use]
    pub fn max_singular_value(&self) -> Option<(f64, Frequency)> {
        let n = self.ports;
        let mut worst: Option<(f64, Frequency)> = None;
        for &(freq, ref s) in &self.points {
            if !finite(s) {
                return None;
            }
            let sv = matrix_max_singular_value(n, s);
            if !sv.is_finite() {
                return None;
            }
            if worst.is_none_or(|(best, _)| sv > best) {
                worst = Some((sv, freq));
            }
        }
        worst
    }

    /// True if the largest singular value of `S(f)` is at most `1 + tol` at every frequency.
    #[must_use]
    pub fn is_passive(&self, tol: f64) -> bool {
        let limit = 1. + tol.max(0.);
        self.points.is_empty() || self.max_singular_value().is_some_and(|(sv, _)| sv <= limit)
    }

    /// Maximum reciprocity mismatch `|S_ij - S_ji|` across all `i < j` and all frequencies.
    #[must_use]
    pub fn max_reciprocity_error(&self) -> f64 {
        let n = self.ports;
        let pairs = move |i: usize| (i + 1..n).map(move |j| (i * n + j, j * n + i));
        largest(self.points.iter().flat_map(|(_, s)| {
            let pairs = (0..n).flat_map(pairs);
            pairs.map(|(upper, lower)| s[upper] - s[lower])
        }))
    }
}
/// Largest magnitude, which is not a number if one of them is none.
fn largest(values: impl Iterator<Item = Complex64>) -> f64 {
    values.map(|z| z.re.hypot(z.im)).fold(0., |worst, size| {
        if size.is_nan() || worst.is_nan() {
            f64::NAN
        } else {
            worst.max(size)
        }
    })
}
