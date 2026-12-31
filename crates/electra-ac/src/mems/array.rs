//! `N x N` mutual-radiation acoustic array port model for CMUT/PMUT transducer arrays.
//!
//! Computes the coupled electrical multi-port admittance `Y_elec(w)`, impedance `Z_elec(w)`,
//! and scattering matrix `S(w)` (exportable as [`TouchstoneNP`]) for an array of `N`
//! electromechanical transducer elements radiating into a shared fluid half-space:
//! - Diagonal self-radiation impedance (baffled circular radiator of radius `a`):
//!   `Z_ii(w) = rho_f c_f A [R_1(2 k a) + j X_1(2 k a)]`.
//! - Off-diagonal mutual radiation impedance (Pritchard 1960):
//!   `Z_ij(w) = rho_f c_f A_eff [2 J_1(k a_i)/(k a_i)] [2 J_1(k a_j)/(k a_j)] (k^2 a_i a_j / 2)
//!              * (sin(k d_ij) + j cos(k d_ij)) / (k d_ij)`.
//! - Coupled electrical admittance matrix:
//!   `Y_elec(w) = diag(j w C_{0,i}) + diag(eta_i) (diag(Z_{m,i}(w)) + Z_rad(w))^{-1} diag(eta_i)`.
//!
//! Boundary of responsibility (Atlas SSOT): acoustic field propagation and spatial
//! beamforming belong in `kwavers`; this module provides the terminal electrical multi-port
//! representation needed by front-end TX/RX electronics and impedance matching networks.
//!
//! Reference: R. L. Pritchard, "Mutual acoustic impedance between radiators in an infinite
//! rigid plane," *J. Acoust. Soc. Am.* 32(6):730–737 (1960).
use super::special::{bessel_j1, piston_r1, piston_x1};
use crate::{
    Capacitance, Complex64, ElectricalImpedance, Frequency, Length, touchstone::TouchstoneNP,
};
use aequitas::systems::si::quantities::{
    DampingCoefficient, Mass, MassDensity, SpringStiffness, Velocity,
};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

/// Invalid array specification or singular port matrix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ArrayError {
    /// Array has zero elements, overlapping centers, or non-finite/non-positive parameters.
    InvalidGeometry,
    /// Fluid density, sound speed, or frequency is invalid.
    InvalidFluid,
    /// Complex linear solve for `Y_elec`, `Z_elec`, or `S` encountered a singular matrix.
    Singular,
}

impl fmt::Display for ArrayError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidGeometry => "array must have valid non-overlapping elements",
            Self::InvalidFluid => {
                "fluid properties, frequency, and reference impedance must be valid"
            }
            Self::Singular => "coupled array port matrix is singular",
        })
    }
}

impl Error for ArrayError {}

/// One transducer element in a 2D planar array: a rigid piston of the given radius.
///
/// Mass, stiffness and transformer ratio refer to the velocity of the whole face. The values of a
/// clamped plate refer to its centre, which moves about three times as far as its mean; for
/// clamped plates use [`super::PlateArray`].
#[derive(Clone, Copy, Debug)]
pub struct ArrayElement {
    /// Center x-coordinate on the baffle plane.
    pub x: Length,
    /// Center y-coordinate on the baffle plane.
    pub y: Length,
    /// Effective circular radiator radius `a_i`.
    pub radius: Length,
    /// Clamped electrical capacitance `C_{0,i}`.
    pub clamped_capacitance: Capacitance,
    /// Electromechanical transformer ratio `eta_i` in `N/V` (`C/m`).
    pub transformer_ratio_n_per_v: f64,
    /// Effective in-vacuum modal mass `m_i`.
    pub mechanical_mass: Mass,
    /// Effective short-circuit modal stiffness `k_i`.
    pub mechanical_stiffness: SpringStiffness,
    /// Intrinsic mechanical damping `b_i` (`N·s/m`).
    pub mechanical_damping: DampingCoefficient,
}

/// Shared acoustic fluid medium above the rigid baffle.
#[derive(Clone, Copy, Debug)]
pub struct AcousticMedium {
    /// Fluid mass density `rho_f`.
    pub density: MassDensity,
    /// Fluid sound speed `c_f`.
    pub sound_speed: Velocity,
}

impl AcousticMedium {
    /// Water at 20 °C (`rho = 998 kg/m^3`, `c = 1482 m/s`).
    #[must_use]
    pub fn water() -> Self {
        Self {
            density: MassDensity::from_base(998.0),
            sound_speed: Velocity::from_base(1482.0),
        }
    }
}

/// Evaluated `N x N` coupled electrical and acoustic port matrices at one frequency.
#[derive(Clone, Debug)]
pub struct ArrayPortMatrix {
    /// Number of ports `N`.
    pub ports: usize,
    /// Evaluation frequency.
    pub frequency: Frequency,
    /// Row-major `N x N` acoustic mutual radiation impedance matrix (`N·s/m`).
    pub z_rad_mech: Vec<Complex64>,
    /// Row-major `N x N` coupled electrical admittance matrix (`S`).
    pub y_elec: Vec<Complex64>,
}

impl ArrayPortMatrix {
    /// Index `(row, col)` entry of the electrical admittance matrix (`S`).
    #[must_use]
    pub fn y(&self, row: usize, col: usize) -> Complex64 {
        self.y_elec[row * self.ports + col]
    }

    /// Index `(row, col)` entry of the mutual radiation mechanical impedance (`N·s/m`).
    #[must_use]
    pub fn z_rad(&self, row: usize, col: usize) -> Complex64 {
        self.z_rad_mech[row * self.ports + col]
    }

    /// Active driving-point electrical admittance seen at port `index` when all ports are
    /// driven with complex voltage weights `drive_voltages` (e.g. steered beamforming).
    pub fn active_admittance(
        &self,
        index: usize,
        drive_voltages: &[Complex64],
    ) -> Option<Complex64> {
        if index >= self.ports || drive_voltages.len() != self.ports {
            return None;
        }
        let v_i = drive_voltages[index];
        if v_i.norm_sqr() == 0.0 {
            return None;
        }
        let mut i_i = Complex64::new(0.0, 0.0);
        for (j, &v_j) in drive_voltages.iter().enumerate() {
            i_i += self.y(index, j) * v_j;
        }
        Some(i_i / v_i)
    }

    /// Convert `Y_elec` to an `N x N` scattering matrix `S = (I - Z0 Y)(I + Z0 Y)^{-1}`
    /// referenced to uniform real impedance `z0`.
    pub fn scattering_matrix(&self, z0: ElectricalImpedance) -> Result<Vec<Complex64>, ArrayError> {
        let r0 = z0.into_base();
        if !(r0.is_finite() && r0 > 0.0) {
            return Err(ArrayError::InvalidFluid);
        }
        let n = self.ports;
        let mut aug = vec![Complex64::new(0.0, 0.0); n * (2 * n)];
        for i in 0..n {
            for j in 0..n {
                let zy = self.y_elec[i * n + j] * r0;
                let eye = if i == j { 1.0 } else { 0.0 };
                // Solve (I + Z0 Y)^T S^T = (I - Z0 Y)^T directly without matrix inversion,
                // giving S = (I - Z0 Y) (I + Z0 Y)^{-1} for general (including non-symmetric) Y.
                aug[j * (2 * n) + i] = Complex64::new(eye, 0.0) + zy;
                aug[j * (2 * n) + n + i] = Complex64::new(eye, 0.0) - zy;
            }
        }
        solve_complex(&mut aug, n, 2 * n)?;
        let mut s = vec![Complex64::new(0.0, 0.0); n * n];
        for i in 0..n {
            for j in 0..n {
                s[i * n + j] = aug[j * (2 * n) + n + i];
            }
        }
        Ok(s)
    }
}

/// Validated `N`-element planar electromechanical transducer array.
#[derive(Clone, Debug)]
pub struct TransducerArray {
    elements: Vec<ArrayElement>,
    medium: AcousticMedium,
}

impl TransducerArray {
    /// Construct an array after validating all elements and checking that no two centers coincide.
    pub fn new(elements: Vec<ArrayElement>, medium: AcousticMedium) -> Result<Self, ArrayError> {
        if elements.is_empty() {
            return Err(ArrayError::InvalidGeometry);
        }
        let rho = medium.density.into_base();
        let c = medium.sound_speed.into_base();
        if !(rho.is_finite() && rho > 0.0 && c.is_finite() && c > 0.0) {
            return Err(ArrayError::InvalidFluid);
        }
        for e in &elements {
            let finite_ok = [
                e.x.into_base(),
                e.y.into_base(),
                e.radius.into_base(),
                e.clamped_capacitance.into_base(),
                e.transformer_ratio_n_per_v,
                e.mechanical_mass.into_base(),
                e.mechanical_stiffness.into_base(),
                e.mechanical_damping.into_base(),
            ]
            .iter()
            .all(|v| v.is_finite());
            if !finite_ok
                || e.radius.into_base() <= 0.0
                || e.clamped_capacitance.into_base() <= 0.0
                || e.mechanical_mass.into_base() <= 0.0
                || e.mechanical_stiffness.into_base() <= 0.0
                || e.mechanical_damping.into_base() < 0.0
            {
                return Err(ArrayError::InvalidGeometry);
            }
        }
        for i in 0..elements.len() {
            for j in (i + 1)..elements.len() {
                let dx = elements[i].x.into_base() - elements[j].x.into_base();
                let dy = elements[i].y.into_base() - elements[j].y.into_base();
                let min_dist = elements[i].radius.into_base() + elements[j].radius.into_base();
                let d_ij = dx.hypot(dy);
                if d_ij <= 1e-12 || d_ij < min_dist * (1.0 - 1e-12) {
                    return Err(ArrayError::InvalidGeometry);
                }
            }
        }
        Ok(Self { elements, medium })
    }

    /// Number of array elements (electrical ports).
    #[must_use]
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    /// Always false for a validated array.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// Evaluate the `N x N` mutual radiation and coupled electrical admittance matrices at `frequency`.
    pub fn evaluate(&self, frequency: Frequency) -> Result<ArrayPortMatrix, ArrayError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0) {
            return Err(ArrayError::InvalidFluid);
        }
        let n = self.elements.len();
        let omega = TAU * f;
        let rho = self.medium.density.into_base();
        let c = self.medium.sound_speed.into_base();
        let k = omega / c;

        let mut z_rad = vec![Complex64::new(0.0, 0.0); n * n];
        let mut z_tot = vec![Complex64::new(0.0, 0.0); n * n];

        for i in 0..n {
            let ei = &self.elements[i];
            let ai = ei.radius.into_base();
            let area_i = PI * ai * ai;
            let ka_i = k * ai;
            let z_self = Complex64::new(
                rho * c * area_i * piston_r1(2.0 * ka_i),
                rho * c * area_i * piston_x1(2.0 * ka_i),
            );
            z_rad[i * n + i] = z_self;

            let z_mech_i = Complex64::new(
                ei.mechanical_damping.into_base(),
                omega * ei.mechanical_mass.into_base()
                    - ei.mechanical_stiffness.into_base() / omega,
            );
            z_tot[i * n + i] = z_mech_i + z_self;

            for j in (i + 1)..n {
                let ej = &self.elements[j];
                let aj = ej.radius.into_base();
                let dx = ei.x.into_base() - ej.x.into_base();
                let dy = ei.y.into_base() - ej.y.into_base();
                let d_ij = dx.hypot(dy);
                let kd = k * d_ij;
                let ka_j = k * aj;
                let dir_i = if ka_i < 1e-6 {
                    1.0 - ka_i * ka_i / 8.0
                } else {
                    2.0 * bessel_j1(ka_i) / ka_i
                };
                let dir_j = if ka_j < 1e-6 {
                    1.0 - ka_j * ka_j / 8.0
                } else {
                    2.0 * bessel_j1(ka_j) / ka_j
                };
                // Pritchard (1960): Z_ij = rho * c * pi * (a_i a_j) * dir_i * dir_j * (k^2 a_i a_j / 2)
                //                         * (sin(kd) + j cos(kd)) / (kd)
                // Cancelling one factor of `k` between `(k a_i)(k a_j)` and `k d_ij` avoids `0/0`
                // underflow as `k d_ij -> 0` while preserving exact small-`ka` Green's function limits.
                let pref = rho * c * PI * (ai * aj) * dir_i * dir_j * (0.5 * k * ai * aj) / d_ij;
                let z_ij = Complex64::new(pref * kd.sin(), pref * kd.cos());
                z_rad[i * n + j] = z_ij;
                z_rad[j * n + i] = z_ij;
                z_tot[i * n + j] = z_ij;
                z_tot[j * n + i] = z_ij;
            }
        }

        // Solve Z_tot * X = diag(eta_0, ..., eta_{n-1}) directly without inverting Z_tot.
        let mut aug = vec![Complex64::new(0.0, 0.0); n * (2 * n)];
        for i in 0..n {
            for j in 0..n {
                aug[i * (2 * n) + j] = z_tot[i * n + j];
            }
            aug[i * (2 * n) + n + i] =
                Complex64::new(self.elements[i].transformer_ratio_n_per_v, 0.0);
        }
        solve_complex(&mut aug, n, 2 * n)?;
        let mut y_elec = vec![Complex64::new(0.0, 0.0); n * n];
        for i in 0..n {
            let eta_i = self.elements[i].transformer_ratio_n_per_v;
            let c0_i = self.elements[i].clamped_capacitance.into_base();
            for j in 0..n {
                let mut val = aug[i * (2 * n) + n + j] * eta_i;
                if i == j {
                    val += Complex64::new(0.0, omega * c0_i);
                }
                y_elec[i * n + j] = val;
            }
        }

        Ok(ArrayPortMatrix {
            ports: n,
            frequency,
            z_rad_mech: z_rad,
            y_elec,
        })
    }

    /// Sweep `frequencies` and build a multi-port [`TouchstoneNP`] scattering-parameter network
    /// referenced to uniform impedance `z0`.
    pub fn to_touchstone_np(
        &self,
        frequencies: &[Frequency],
        z0: ElectricalImpedance,
    ) -> Result<TouchstoneNP, ArrayError> {
        let r0 = z0.into_base();
        if !(r0.is_finite() && r0 > 0.0) || frequencies.is_empty() {
            return Err(ArrayError::InvalidFluid);
        }
        let mut prev_f = 0.0_f64;
        for &freq in frequencies {
            let f = freq.into_base();
            if !(f.is_finite() && f > prev_f) {
                return Err(ArrayError::InvalidFluid);
            }
            prev_f = f;
        }
        let mut points = Vec::with_capacity(frequencies.len());
        for &freq in frequencies {
            let mat = self.evaluate(freq)?;
            let s = mat.scattering_matrix(z0)?;
            points.push((freq, s));
        }
        Ok(TouchstoneNP {
            ports: self.elements.len(),
            references: vec![z0; self.elements.len()],
            points,
        })
    }
}

/// Dense complex Gaussian elimination with scaled partial pivoting (`size` equations, row stride
/// `width`).
///
/// The left `size x size` block holds `A` and columns `size..width` hold the right-hand sides `B`.
/// On return, columns `size..width` contain the solution `X` satisfying `A X = B` without forming
/// `A^{-1}`.
pub(crate) fn solve_complex(
    m: &mut [Complex64],
    size: usize,
    width: usize,
) -> Result<(), ArrayError> {
    if size == 0 {
        return Ok(());
    }
    let mut row_scale = vec![0.0_f64; size];
    for (row, scale) in row_scale.iter_mut().enumerate() {
        let mut max_norm = 0.0_f64;
        for col in 0..size {
            let n = m[row * width + col].norm();
            if !n.is_finite() {
                return Err(ArrayError::Singular);
            }
            if n > max_norm {
                max_norm = n;
            }
        }
        if max_norm == 0.0 {
            return Err(ArrayError::Singular);
        }
        *scale = max_norm;
    }
    let mut pivot_row = vec![Complex64::new(0.0, 0.0); width];
    for column in 0..size {
        let mut pivot = column;
        let mut best_scaled = -1.0_f64;
        let mut best_log_ratio = f64::NEG_INFINITY;
        for row in column..size {
            let n = m[row * width + column].norm();
            let scale = row_scale[row];
            if !(n.is_finite() && scale.is_finite() && scale > 0.0) {
                return Err(ArrayError::Singular);
            }
            let scaled = n / scale;
            let better = if scaled.is_infinite() && best_scaled.is_infinite() {
                (n.ln() - scale.ln()) > best_log_ratio
            } else {
                scaled > best_scaled
            };
            if better {
                best_scaled = scaled;
                if scaled.is_infinite() {
                    best_log_ratio = n.ln() - scale.ln();
                }
                pivot = row;
            }
        }
        let value = m[pivot * width + column];
        let pivot_norm = value.norm();
        if !(pivot_norm.is_finite() && pivot_norm > 0.0 && best_scaled > 1e-14) {
            return Err(ArrayError::Singular);
        }
        if pivot != column {
            row_scale.swap(pivot, column);
            for j in column..width {
                m.swap(pivot * width + j, column * width + j);
            }
        }
        m[column * width + column] = Complex64::new(1.0, 0.0);
        for j in (column + 1)..width {
            m[column * width + j] /= value;
        }
        pivot_row[column..width].copy_from_slice(&m[column * width + column..(column + 1) * width]);
        for row in (column + 1)..size {
            let factor = m[row * width + column];
            if factor.re == 0.0 && factor.im == 0.0 {
                continue;
            }
            for (cell, &l) in m[row * width + column..(row + 1) * width]
                .iter_mut()
                .zip(&pivot_row[column..width])
            {
                *cell -= factor * l;
            }
        }
    }
    for column in (0..size).rev() {
        pivot_row[size..width].copy_from_slice(&m[column * width + size..(column + 1) * width]);
        for row in 0..column {
            let factor = m[row * width + column];
            if factor.re == 0.0 && factor.im == 0.0 {
                continue;
            }
            for (cell, &l) in m[row * width + size..(row + 1) * width]
                .iter_mut()
                .zip(&pivot_row[size..width])
            {
                *cell -= factor * l;
            }
        }
    }
    for row in 0..size {
        for col in size..width {
            let val = m[row * width + col];
            if !(val.re.is_finite() && val.im.is_finite()) {
                return Err(ArrayError::Singular);
            }
        }
    }
    Ok(())
}
