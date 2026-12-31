//! Arrays of clamped circular piezoelectric plates in a fluid, from the layers alone.
//!
//! No coupling factor, quality factor or added-mass constant is put in. Each plate keeps its
//! first [`MODES`] axisymmetric clamped shapes with residual stress,
//! `W(r) = J0(x1 r/a) - J0(x1)/I0(x2) I0(x2 r/a)`, `W(0) = 1`, and the fluid acts through the
//! radiation integral of these shapes on a rigid baffle:
//!
//! ```text
//! Z_mn = 2 pi rho w int_0^inf W^_m(q) W^_n(q) q / sqrt(k^2 - q^2) dq,   W^(q) = int_0^a W J0(q r) r dr
//! ```
//!
//! Two plates act on each other through `j w rho exp(-jkR) / (2 pi R)`, integrated over both
//! faces up to [`NEAR`] radii between centres and with the far-field directivity beyond.
//!
//! # What limits the coupling
//!
//! With force per volt `eta = M int_S lap W dS` (`M` the piezoelectric moment per volt, `S` the
//! electrode, whose parts may carry either sign) and `C = c S` its capacitance, Cauchy–Schwarz
//! gives `eta^2 / C <= (M^2 / c) int (lap W)^2 dS`, and a clamped plate without stress stores
//! `K = D int (lap W)^2 dS`. So for every mode, radius and electrode
//!
//! ```text
//! eta^2 / (C K) <= M^2 / (c D)            (PmutMembrane::stack_limit)
//! ```
//!
//! The right side holds only the layers. Tension adds to `K` and keeps the limit valid. With
//! compression `tau = N_r a^2 / D < 0`, `int |grad W|^2 <= (a^2 / buckling) int (lap W)^2` raises
//! the limit by `1 / (1 + tau / buckling)`; for a circular plate with soft elastic edge
//! `kappa < 1 - nu`, the negative Gaussian-curvature boundary energy lowers uniform-curvature
//! bending stiffness by `min(1, (1 + nu + kappa) / 2)`, dividing the denominator by that factor.
//! `stack_limit` holds both factors.
//!
//! In the first mode without stress one central electrode reaches 0.37 of the limit at 0.70 radii
//! and at most 0.50, at 0.53 radii. Two electrodes of opposite sign without a gap reach 0.73 at
//! 0.70 radii and at most 0.74, at 0.67. Capacitance that moves nothing divides the ratio again by
//! `C_total / C`.
//!
//! # Range
//!
//! For `k a <= 1` both faces are integrated on a 6 × 12 rule up to [`NEAR`] radii between centres.
//! Above `k a = 1`, the pair near-field cutoff grows as `NEAR * (k a)^2` (and above `k a = 2` the
//! radial and azimuthal face quadrature grow with `k a`), while the far-field branch includes the
//! exact `O(1 / d^2)` grazing-angle Fresnel moment so single- and multi-mode (`N = 1..4`) mutual
//! impedances stay well within 2 % across the near/far boundary through `k a = 6`.
//!
//! References: H. Lamb, *Proc. R. Soc. A* 98:205 (1921); M. K. Kwak, *J. Appl. Mech.* 58:480
//! (1991); M. Greenspan, *J. Acoust. Soc. Am.* 65:608 (1979); P. Muralt et al., *IEEE Trans.
//! UFFC* 52:2276 (2005); A. W. Leissa, *Vibration of Plates*, NASA SP-160 (1969).
use super::array::{AcousticMedium, ArrayError, solve_complex};
use super::pmut::{PmutError, PmutGeometry, PmutMembrane};
use super::special::{bessel_i0_scaled, bessel_i1_scaled, bessel_j0, bessel_j1};
use crate::{Capacitance, Complex64, ElectricConductance, Frequency, Length};
use aequitas::systems::si::quantities::{Mass, PressurePerElectricPotential, SpringStiffness};
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

/// Default number of axisymmetric shapes kept for each plate.
pub const MODES: usize = 3;
/// Base distance between centres, in radii, up to which both faces are integrated (`k a <= 1`).
pub const NEAR: f64 = 16.0;

/// Effective plate-pair near-field cutoff in radii; grows quadratically as `NEAR * (k a)^2` above
/// `k a = 1` so single- and multi-mode (`N = 1, 2, 3`) grazing-angle Fresnel handoffs stay
/// within 2 % across `k a = 2..6`.
fn near_radii(ka: f64) -> f64 {
    let scale = ka.max(1.0);
    NEAR * scale * scale
}

/// Minimum single-plate far-field distance in radii for [`PlateArray::pressure_per_volt`].
fn field_near_radii(ka: f64) -> f64 {
    NEAR * (ka / 2.0).max(1.0)
}

/// Radial and azimuthal face quadrature counts; grow with `k a` above `k a = 2` and with mode count `N`.
fn face_rule_sizes(ka: f64, modes: usize) -> (usize, usize) {
    let base_radial = RADIAL.max(2 * modes + 2);
    if ka <= 2.0 {
        (base_radial, RING)
    } else {
        let radial = (base_radial as f64 + 2.0 * (ka - 2.0)).ceil() as usize;
        let ring = (RING as f64 * (ka / 2.0)).ceil() as usize;
        (radial, ring)
    }
}

/// One Gauss–Legendre node and weight on `[0, 1]` for an `n`-point rule.
fn gauss_node(n: usize, i: usize) -> (f64, f64) {
    let nf = n as f64;
    let mut x = (PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
    let mut slope = 1.0;
    for _ in 0..100 {
        let (mut p, mut q) = (1.0, 0.0);
        for j in 0..n {
            let jf = j as f64;
            (p, q) = (((2.0 * jf + 1.0) * x * p - jf * q) / (jf + 1.0), p);
        }
        slope = nf * (x * p - q) / (x * x - 1.0);
        let step = p / slope;
        x -= step;
        if step.abs() < 1e-15 {
            break;
        }
    }
    (0.5 * (1.0 - x), 1.0 / ((1.0 - x * x) * slope * slope))
}

/// Nodes and weights of the Gauss–Legendre rule on `[0, 1]`.
fn gauss<const N: usize>() -> [(f64, f64); N] {
    std::array::from_fn(|i| gauss_node(N, i))
}

/// Dynamic Gauss–Legendre rule on `[0, 1]` for runtime quadrature orders (`k a > 2`).
fn gauss_vec(n: usize) -> Vec<(f64, f64)> {
    (0..n).map(|i| gauss_node(n, i)).collect()
}

/// Cached [`FACE`]-point Gauss–Legendre rule on `[0, 1]`, computed once per process.
fn gauss_face() -> &'static [(f64, f64); FACE] {
    static NODES: OnceLock<[(f64, f64); FACE]> = OnceLock::new();
    NODES.get_or_init(gauss::<FACE>)
}

/// Cached 48-point Gauss–Legendre rule on `[0, 1]`, computed once per process.
fn gauss_48() -> &'static [(f64, f64); 48] {
    static NODES: OnceLock<[(f64, f64); 48]> = OnceLock::new();
    NODES.get_or_init(gauss::<48>)
}

/// `-N_r a^2 / D` at which a rigidly clamped circular plate buckles, the square of the first
/// zero of `J1`.
pub(crate) const BUCKLING: f64 = 14.681_970_642_123_893;

/// Axisymmetric buckling load `-N_r a^2 / D` of a circular plate with dimensionless rotational
/// edge stiffness `kappa = K_theta a / D` (`+inf` = rigid clamping, `0` = simply supported) and
/// effective Poisson ratio `nu`.
pub(crate) fn buckling_load(kappa: f64, nu: f64) -> f64 {
    if kappa.is_infinite() {
        return BUCKLING;
    }
    let edge = BUCKLING.sqrt();
    let inv = 1.0 / (1.0 + kappa);
    let c_j1 = (kappa + nu - 1.0) * inv;
    let fb = |x: f64| c_j1 * bessel_j1(x) + inv * x * bessel_j0(x);
    let (mut lo, mut hi) = (1e-9, edge);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if fb(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let xb = 0.5 * (lo + hi);
    xb * xb
}

/// One axisymmetric circular-plate shape (`W(0) = 1`, `W(1) = 0`, radius 1) with rigid or elastic
/// rotational edge restraint.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Shape {
    x1: f64,
    x2: f64,
    ratio: f64,
    centre: f64,
}

impl Shape {
    /// The first `N` rigidly clamped shapes under `tau = N_r a^2 / D`.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn first<const N: usize>(tau: f64) -> Result<[Self; N], PmutError> {
        Self::first_with_edge::<N>(tau, f64::INFINITY, 0.0)
    }

    /// The first `N` axisymmetric shapes under `tau = N_r a^2 / D` with dimensionless rotational
    /// edge stiffness `kappa = K_theta a / D` (`+inf` = rigid clamping, `0` = simply supported)
    /// and effective Poisson ratio `nu`.
    pub(crate) fn first_with_edge<const N: usize>(
        tau: f64,
        kappa: f64,
        nu: f64,
    ) -> Result<[Self; N], PmutError> {
        if kappa.is_nan() || kappa < 0.0 || !nu.is_finite() || !(0.0..0.5).contains(&nu) {
            return Err(PmutError::InvalidGeometry);
        }
        let buckle = buckling_load(kappa, nu);
        if !tau.is_finite() || tau <= -buckle {
            return Err(PmutError::Buckled);
        }
        let second = |x: f64| (x * x + tau).max(0.0).sqrt();
        let rigid = kappa.is_infinite();
        let inv = if rigid { 0.0 } else { 1.0 / (1.0 + kappa) };
        let c_clamped = if rigid { 1.0 } else { (kappa + nu - 1.0) * inv };
        let f = |x1: f64| {
            let x2 = second(x1);
            let clamped = x1 * bessel_j1(x1) * bessel_i0_scaled(x2)
                + x2 * bessel_j0(x1) * bessel_i1_scaled(x2);
            if rigid {
                clamped
            } else {
                c_clamped * clamped
                    + inv * (x1 * x1 + x2 * x2) * bessel_j0(x1) * bessel_i0_scaled(x2)
            }
        };
        // Between sqrt((-tau).max(0)) and the first zero of J1 lies the unique first root for
        // every kappa >= 0, nu in [0, 0.5), and tau > -buckling_load(kappa, nu).
        let edge = BUCKLING.sqrt();
        let mut x = (-tau).max(0.0).sqrt();
        let mut out = [None; N];
        for (index, slot) in out.iter_mut().enumerate() {
            // Roots lie about pi apart.
            let step = 0.02;
            let (mut lo, mut hi) = if index == 0 {
                (x, edge)
            } else {
                while f(x).signum() == f(x + step).signum() {
                    x += step;
                }
                (x, x + step)
            };
            // At x1 = sqrt(-tau) itself x2 is zero and f has the positive sign it keeps to the root.
            let sign = if index == 0 { 1.0 } else { f(lo).signum() };
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if f(mid).signum() == sign {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let x1 = 0.5 * (lo + hi);
            let x2 = second(x1);
            let ratio = bessel_j0(x1) / bessel_i0_scaled(x2);
            *slot = Some(Self {
                x1,
                x2,
                ratio,
                centre: 1.0 - ratio * (-x2).exp(),
            });
            // Step cleanly past the converged root so `f(x)` cannot land on +/-0.0 rounding noise.
            x = hi + 1e-4;
        }
        let mut shapes = [Self {
            x1: 0.0,
            x2: 0.0,
            ratio: 0.0,
            centre: 1.0,
        }; N];
        for (shape, found) in shapes.iter_mut().zip(out) {
            *shape = found.ok_or(PmutError::Buckled)?;
        }
        Ok(shapes)
    }

    fn at(&self, r: f64) -> f64 {
        let grow = bessel_i0_scaled(self.x2 * r) * (self.x2 * (r - 1.0)).exp();
        (bessel_j0(self.x1 * r) - self.ratio * grow) / self.centre
    }

    /// `int lap W dS` over the disc of radius `g`.
    pub(crate) fn curvature(&self, g: f64) -> f64 {
        let grow = bessel_i1_scaled(self.x2 * g) * (self.x2 * (g - 1.0)).exp();
        let slope = -self.x1 * bessel_j1(self.x1 * g) - self.ratio * self.x2 * grow;
        TAU * g * slope / self.centre
    }

    /// `int W^2 dS / pi`.
    pub(crate) fn mass(&self) -> f64 {
        gauss_48()
            .iter()
            .map(|&(r, w)| 2.0 * w * r * self.at(r).powi(2))
            .sum()
    }

    /// `int W dS / pi`.
    pub(crate) fn volume(&self) -> f64 {
        gauss_48()
            .iter()
            .map(|&(r, w)| 2.0 * w * r * self.at(r))
            .sum()
    }

    /// Mass of an incompressible fluid on one face over `rho pi a^3 mass()`: the added-mass
    /// factor of Lamb and Kwak, `2 int_0^inf W^(q)^2 dq / mass()` for this shape.
    pub(crate) fn added_mass(&self) -> f64 {
        let nodes = gauss_48();
        let face = nodes.map(|(r, w)| (r, w * r * self.at(r)));
        // The transform of a clamped/elastically supported shape falls at least as q^-2.5;
        // integrate to q = 60 across 15 panels of 48 Gauss-Legendre points.
        let sum: f64 = (0..15)
            .flat_map(|panel| nodes.map(|(t, w)| (4.0 * (f64::from(panel) + t), 4.0 * w)))
            .map(|(q, w)| {
                let hat: f64 = face.iter().map(|&(r, f)| f * bessel_j0(q * r)).sum();
                w * hat * hat
            })
            .sum();
        2.0 * sum / self.mass()
    }

    /// `w^2 mu a^4 / D`.
    pub(crate) fn eigenvalue(&self) -> f64 {
        (self.x1 * self.x2).powi(2)
    }
}

/// One mode of a plate, referred to the deflection of its centre.
#[derive(Clone, Copy, Debug)]
pub struct PlateMode {
    /// Mass without fluid.
    pub mass: Mass,
    /// Stiffness at constant voltage.
    pub stiffness: SpringStiffness,
    /// Electromechanical force per volt (`N/V`; `aequitas` does not yet define a force-per-volt quantity).
    pub force_n_per_v: f64,
}

/// Place of one plate and the channel that drives it.
#[derive(Clone, Copy, Debug)]
pub struct PlatePlace {
    /// Centre along x.
    pub x: Length,
    /// Centre along y.
    pub y: Length,
    /// Index of the channel.
    pub channel: usize,
}

/// Equal plates side by side in a rigid baffle, wired to channels, keeping `N` axisymmetric
/// modes per plate (default [`MODES`] = 3).
#[derive(Clone, Debug)]
pub struct PlateArray<const N: usize = MODES> {
    radius: f64,
    loss: f64,
    shapes: [Shape; N],
    modes: [PlateMode; N],
    capacitance: f64,
    medium: AcousticMedium,
    channels: usize,
    /// Places of all plates, ordered by class.
    xy: Vec<(f64, f64)>,
    /// First plate and number of plates of each class of the symmetry, and its channel.
    classes: Vec<(usize, usize, usize)>,
    face: [[f64; N]; FACE],
}

const FACE: usize = 48;
const RING: usize = 12;
const RADIAL: usize = 6;

/// Motion and terminal admittance of a [`PlateArray`] at one frequency.
#[derive(Clone, Debug)]
pub struct PlateResponse {
    frequency: f64,
    modes: usize,
    channels: usize,
    /// Velocity for each volt, `[class][mode][channel]` flattened.
    velocity: Vec<Complex64>,
    admittance: Vec<Complex64>,
}

impl PlateResponse {
    /// Admittance from channel `column` to channel `row` through the motion of the plates only,
    /// or `None` if the array has no such channel.
    #[must_use]
    pub fn motional(&self, row: usize, column: usize) -> Option<ElectricConductance<Complex64>> {
        (row < self.channels && column < self.channels)
            .then(|| ElectricConductance::from_base(self.admittance[row * self.channels + column]))
    }
}

impl PlateArray<MODES> {
    /// Build an array keeping the default [`MODES`] (3) axisymmetric shapes per plate.
    ///
    /// `fold` is the order of its symmetry (rotations by `360/fold` degrees and the mirror about
    /// the x axis): 1 for none, 6 for a hexagonal lattice in rings. Plates that the symmetry maps
    /// onto each other move alike, so the solve shrinks up to `2 fold` times.
    ///
    /// # Errors
    ///
    /// Overlapping plates, channels that do not count from zero without gaps, a place without its
    /// mirror image or its rotated image on the same channel, a square plate, or a fluid without
    /// density.
    pub fn new(
        plate: &PmutMembrane,
        places: &[PlatePlace],
        medium: AcousticMedium,
        fold: usize,
    ) -> Result<Self, PmutError> {
        Self::with_modes(plate, places, medium, fold)
    }
}

impl<const N: usize> PlateArray<N> {
    /// Build an array keeping `N` axisymmetric shapes per plate (`N >= 1`).
    ///
    /// # Errors
    ///
    /// `N == 0`, overlapping plates, channels that do not count from zero without gaps, a place
    /// without its mirror image or its rotated image on the same channel, a square plate, or a
    /// fluid without density.
    pub fn with_modes(
        plate: &PmutMembrane,
        places: &[PlatePlace],
        medium: AcousticMedium,
        fold: usize,
    ) -> Result<Self, PmutError> {
        if N == 0 {
            return Err(PmutError::InvalidGeometry);
        }
        let PmutGeometry::Circular { radius } = plate.geometry() else {
            return Err(PmutError::InvalidGeometry);
        };
        let radius = radius.into_base();
        let (rho, c) = (medium.density.into_base(), medium.sound_speed.into_base());
        if !(rho > 0.0 && rho.is_finite() && c > 0.0 && c.is_finite()) {
            return Err(PmutError::InvalidFluid);
        }
        let (shapes, modes) = plate.modes::<N>()?;
        let at: Vec<(f64, f64, usize)> = places
            .iter()
            .map(|p| (p.x.into_base(), p.y.into_base(), p.channel))
            .collect();
        if at.is_empty() || fold == 0 || at.iter().any(|p| !(p.0.is_finite() && p.1.is_finite())) {
            return Err(PmutError::InvalidGeometry);
        }
        for (i, p) in at.iter().enumerate() {
            if at[i + 1..].iter().any(|q| {
                let d = (p.0 - q.0).hypot(p.1 - q.1);
                !d.is_finite() || d < 2.0 * radius * (1.0 - 1e-9)
            }) {
                return Err(PmutError::InvalidGeometry);
            }
        }
        let channels = at.iter().map(|p| p.2).max().unwrap_or(0).saturating_add(1);
        if channels > at.len() || (0..channels).any(|c| at.iter().all(|p| p.2 != c)) {
            return Err(PmutError::InvalidGeometry);
        }
        // The rotated image of a place given in double precision.
        let near = 1e-6 * radius;
        let mut used = vec![false; at.len()];
        let mut xy = Vec::with_capacity(at.len());
        let mut classes = Vec::new();
        for i in 0..at.len() {
            if used[i] {
                continue;
            }
            let start = xy.len();
            for turn in 0..fold {
                let (s, c) = (TAU * turn as f64 / fold as f64).sin_cos();
                let sides: &[f64] = if fold == 1 { &[1.0] } else { &[1.0, -1.0] };
                for side in sides {
                    let y = side * at[i].1;
                    let image = (c * at[i].0 - s * y, s * at[i].0 + c * y);
                    let j = at
                        .iter()
                        .position(|q| (q.0 - image.0).hypot(q.1 - image.1) < near)
                        .filter(|&j| at[j].2 == at[i].2)
                        .ok_or(PmutError::InvalidGeometry)?;
                    if !used[j] {
                        used[j] = true;
                        xy.push((at[j].0, at[j].1));
                    }
                }
            }
            classes.push((start, xy.len() - start, at[i].2));
        }
        let nodes = gauss_face();
        Ok(Self {
            radius,
            loss: plate.loss_factor(),
            shapes,
            modes,
            capacitance: plate.clamped_capacitance().into_base(),
            medium,
            channels,
            xy,
            classes,
            face: nodes.map(|(r, w)| shapes.map(|s| s.at(r) * r * w)),
        })
    }

    /// Plates on a channel.
    #[must_use]
    pub fn plates(&self, channel: usize) -> usize {
        self.classes
            .iter()
            .filter(|c| c.2 == channel)
            .map(|c| c.1)
            .sum()
    }

    /// Capacitance of the electrodes that move plates on a channel, without wiring.
    #[must_use]
    pub fn active_capacitance(&self, channel: usize) -> Capacitance {
        Capacitance::from_base(self.capacitance * self.plates(channel) as f64)
    }

    /// `int W dS` weighted with `J0(q r)`.
    fn transform(&self, q: f64, nodes: &[(f64, f64); FACE]) -> [f64; N] {
        let mut out = [0.0; N];
        for (&(r, _), face) in nodes.iter().zip(&self.face) {
            let j = bessel_j0(q * self.radius * r);
            for (o, w) in out.iter_mut().zip(face) {
                *o += j * w * self.radius * self.radius;
            }
        }
        out
    }

    /// First grazing-angle Fresnel moment `int W r J1(q r) dS` (units `m^3`).
    fn transform_fresnel(&self, q: f64, nodes: &[(f64, f64); FACE]) -> [f64; N] {
        let mut out = [0.0; N];
        let a = self.radius;
        for (&(r, _), face) in nodes.iter().zip(&self.face) {
            let ar = a * r;
            let j = bessel_j1(q * ar) * ar;
            for (o, w) in out.iter_mut().zip(face) {
                *o += j * w * a * a;
            }
        }
        out
    }

    /// Radiation impedance of one plate alone between its modes.
    fn alone(&self, omega: f64, nodes: &[(f64, f64); FACE]) -> [[Complex64; N]; N] {
        let k = omega / self.medium.sound_speed.into_base();
        let ka = k * self.radius;
        let scale = TAU * self.medium.density.into_base() * omega;
        let rule = gauss_48();
        let mut z = [[Complex64::new(0.0, 0.0); N]; N];
        let mut add = |q: f64, weight: Complex64| {
            let u = self.transform(q, nodes);
            for (row, a) in z.iter_mut().zip(u) {
                for (cell, b) in row.iter_mut().zip(u) {
                    *cell += weight * (scale * a * b);
                }
            }
        };
        for &(t, w) in rule {
            let (s, _) = (0.5 * PI * t).sin_cos();
            add(k * s, Complex64::new(0.5 * PI * w * k * s, 0.0));
        }
        // Beyond k the wave does not leave: q = k cosh(s), in steps that grow with q.
        let far = (60.0_f64.max(2.0 * ka + 40.0)) / ka;
        let mut a = 0.0_f64;
        for step in 0..=24 {
            let b = (1.0 + 0.05 * (far / 0.05).powf(f64::from(step) / 24.0)).acosh();
            for &(t, w) in rule {
                let q = k * (a + (b - a) * t).cosh();
                add(q, Complex64::new(0.0, (b - a) * w * q));
            }
            a = b;
        }
        z
    }

    /// Solve the motion of all plates for one volt on each channel in turn.
    ///
    /// # Errors
    ///
    /// A frequency that is not positive, or a singular system.
    pub fn respond(&self, frequency: Frequency) -> Result<PlateResponse, ArrayError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0) {
            return Err(ArrayError::InvalidFluid);
        }
        let omega = TAU * f;
        let k = omega / self.medium.sound_speed.into_base();
        let ka = k * self.radius;
        let rho = self.medium.density.into_base();
        let nodes = gauss_face();
        let alone = self.alone(omega, nodes);
        let open = self.transform(k, nodes).map(|v| TAU * v);
        let fresnel = self.transform_fresnel(k, nodes).map(|v| TAU * v);
        let green = |d: f64| {
            let (s, c) = (k * d).sin_cos();
            Complex64::new(s, c) * (omega * rho / (TAU * d))
        };
        let near_cutoff = near_radii(ka) * self.radius;
        let (radial_n, ring_n) = face_rule_sizes(ka, N);
        let radial = gauss_vec(radial_n);
        let mut points = Vec::with_capacity(radial_n * ring_n);
        for &(r, w) in &radial {
            let shape = self.shapes.map(|s| s.at(r));
            for n in 0..ring_n {
                let (s, c) = (TAU * (n as f64 + 0.5) / ring_n as f64).sin_cos();
                let area = w * r * TAU / ring_n as f64 * self.radius * self.radius;
                points.push((
                    self.radius * r * c,
                    self.radius * r * s,
                    shape.map(|v| v * area),
                ));
            }
        }
        let pair = |d: f64| {
            let mut z = [[Complex64::new(0.0, 0.0); N]; N];
            for p in &points {
                let mut sum = [Complex64::new(0.0, 0.0); N];
                for q in &points {
                    let g = green((d + p.0 - q.0).hypot(p.1 - q.1));
                    for (s, w) in sum.iter_mut().zip(q.2) {
                        *s += g * w;
                    }
                }
                for (row, w) in z.iter_mut().zip(p.2) {
                    for (cell, s) in row.iter_mut().zip(sum) {
                        *cell += s * w;
                    }
                }
            }
            z
        };
        let mut known: Vec<(f64, [[Complex64; N]; N])> = Vec::new();
        let size = N * self.classes.len();
        let width = size + self.channels;
        let mut m = vec![Complex64::new(0.0, 0.0); size * width];
        for (row, &(first, _, channel)) in self.classes.iter().enumerate() {
            let here = self.xy[first];
            for (column, &(start, count, _)) in self.classes.iter().enumerate() {
                for (index, there) in self.xy[start..start + count].iter().enumerate() {
                    let d = (here.0 - there.0).hypot(here.1 - there.1);
                    let z = if start + index == first {
                        alone
                    } else if !(d.is_finite() && (k * d).is_finite()) {
                        return Err(ArrayError::InvalidGeometry);
                    } else if d < near_cutoff {
                        let same = |e: &&(f64, _)| (e.0 - d).abs() < 1e-6 * d;
                        match known.iter().find(same) {
                            Some(e) => e.1,
                            None => {
                                let z = pair(d);
                                known.push((d, z));
                                z
                            }
                        }
                    } else {
                        let g = green(d);
                        let inv_2d = 0.5 / d;
                        std::array::from_fn(|a| {
                            std::array::from_fn(|b| {
                                g * Complex64::new(
                                    open[a] * open[b],
                                    (open[a] * fresnel[b] + fresnel[a] * open[b]) * inv_2d,
                                )
                            })
                        })
                    };
                    for (a, line) in z.iter().enumerate() {
                        for (b, value) in line.iter().enumerate() {
                            m[(row * N + a) * width + column * N + b] += *value;
                        }
                    }
                }
            }
            for (a, mode) in self.modes.iter().enumerate() {
                let line = row * N + a;
                let (mass, stiff) = (mode.mass.into_base(), mode.stiffness.into_base());
                m[line * width + line] += Complex64::new(
                    self.loss * (mass * stiff).sqrt(),
                    omega * mass - stiff / omega,
                );
                m[line * width + size + channel] = Complex64::new(mode.force_n_per_v, 0.0);
            }
        }
        solve_complex(&mut m, size, width)?;
        let mut velocity = Vec::with_capacity(size * self.channels);
        for line in 0..size {
            velocity.extend_from_slice(&m[line * width + size..(line + 1) * width]);
        }
        let mut admittance = vec![Complex64::new(0.0, 0.0); self.channels * self.channels];
        for (row, &(_, count, channel)) in self.classes.iter().enumerate() {
            for (a, mode) in self.modes.iter().enumerate() {
                for other in 0..self.channels {
                    admittance[channel * self.channels + other] += velocity
                        [(row * N + a) * self.channels + other]
                        * (mode.force_n_per_v * count as f64);
                }
            }
        }
        Ok(PlateResponse {
            frequency: f,
            modes: N,
            channels: self.channels,
            velocity,
            admittance,
        })
    }

    /// Pressure amplitude in the fluid per volt on `channel`, at `(x, y, z)` in front of the face.
    ///
    /// Each plate acts with its far-field directivity, so the point must lie at least
    /// `NEAR * (k a / 2).max(1)` radii and `2 k a^2` from every plate (the array itself may be
    /// near).
    ///
    /// # Errors
    ///
    /// A point closer than that, a channel that does not exist, or a response whose size or mode
    /// count does not fit.
    pub fn pressure_per_volt(
        &self,
        response: &PlateResponse,
        channel: usize,
        x: Length,
        y: Length,
        z: Length,
    ) -> Result<PressurePerElectricPotential<Complex64>, ArrayError> {
        if channel >= self.channels
            || response.channels != self.channels
            || response.modes != N
            || response.velocity.len() != self.classes.len() * N * self.channels
        {
            return Err(ArrayError::InvalidGeometry);
        }
        let omega = TAU * response.frequency;
        let k = omega / self.medium.sound_speed.into_base();
        let rho = self.medium.density.into_base();
        let (x, y, z) = (x.into_base(), y.into_base(), z.into_base());
        if !(x.is_finite() && y.is_finite() && z.is_finite()) {
            return Err(ArrayError::InvalidGeometry);
        }
        let nodes = gauss_face();
        let least = (field_near_radii(k * self.radius) * self.radius)
            .max(2.0 * k * self.radius * self.radius);
        let mut sum = Complex64::new(0.0, 0.0);
        for (row, &(start, count, _)) in self.classes.iter().enumerate() {
            for p in &self.xy[start..start + count] {
                let aside = (x - p.0).hypot(y - p.1);
                let d = aside.hypot(z);
                let kd = k * d;
                if !(d.is_finite() && kd.is_finite()) || d < least {
                    return Err(ArrayError::InvalidGeometry);
                }
                let open = self.transform(k * aside / d, nodes);
                let (s, c) = kd.sin_cos();
                let g = Complex64::new(s, c) * (omega * rho / d);
                for (a, w) in open.iter().enumerate() {
                    sum += g * *w * response.velocity[(row * N + a) * response.channels + channel];
                }
            }
        }
        if !(sum.re.is_finite() && sum.im.is_finite()) {
            return Err(ArrayError::InvalidGeometry);
        }
        Ok(PressurePerElectricPotential::from_base(sum))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_first_shape_stays_the_first_up_to_the_buckling_load() {
        for left in [1e-1, 1e-3, 1e-5, 1e-8] {
            let [shape] = Shape::first::<1>(-BUCKLING + left).unwrap();
            // There W = J0(b r) - J0(b) with J1(b) = 0, and Rayleigh's quotient gives b^2 / 2.
            let ratio = shape.eigenvalue() / left;
            assert!(
                (ratio / (0.5 * BUCKLING) - 1.0).abs() < 1e-3,
                "{left} {ratio}"
            );
        }
        for tau in [-BUCKLING, -20.0, f64::INFINITY, f64::NAN] {
            assert!(Shape::first::<1>(tau).is_err());
        }
    }

    #[test]
    fn high_ka_pair_quadrature_matches_reference_within_one_percent() {
        // Direct verification that the grown face rule at k a = 6 matches a converged 24x72
        // reference within 1 % (fixed 6x12 was ~20 % off at k a = 6).
        let [shape] = Shape::first::<1>(0.0).unwrap();
        let a = 50e-6;
        let ka = 6.0;
        let k = ka / a;
        let green = |d: f64| {
            let (s, c) = (k * d).sin_cos();
            Complex64::new(s, c) / (TAU * d)
        };
        let eval_pair = |d: f64, nr: usize, nt: usize| -> Complex64 {
            let radial = gauss_vec(nr);
            let mut pts = Vec::with_capacity(nr * nt);
            for &(r, w) in &radial {
                let s_val = shape.at(r);
                for n in 0..nt {
                    let (s, c) = (TAU * (n as f64 + 0.5) / nt as f64).sin_cos();
                    let area = w * r * TAU / nt as f64 * a * a;
                    pts.push((a * r * c, a * r * s, s_val * area));
                }
            }
            let mut z = Complex64::new(0.0, 0.0);
            for &(px, py, pw) in &pts {
                let mut sum = Complex64::new(0.0, 0.0);
                for &(qx, qy, qw) in &pts {
                    sum += green((d + px - qx).hypot(py - qy)) * qw;
                }
                z += sum * pw;
            }
            z
        };
        let (nr, nt) = face_rule_sizes(ka, 1);
        assert!(near_radii(ka) >= 144.0);
        for d_radii in [2.86, 20.0, near_radii(ka)] {
            let d = d_radii * a;
            let got = eval_pair(d, nr, nt);
            let want = eval_pair(d, 24, 72);
            let rel = (got - want).norm() / want.norm();
            assert!(
                rel < 1e-2,
                "k a = 6 pair at {d_radii} radii: got={got:?} want={want:?} rel={rel:.3e}"
            );
        }
        // Check far-field handoff discontinuity at d = near_radii(ka) * a stays below 2 %.
        let d_hand = near_radii(ka) * a;
        let near_z = eval_pair(d_hand, 24, 72);
        let open = TAU
            * gauss_face()
                .iter()
                .map(|&(r, w)| shape.at(r) * r * w * bessel_j0(ka * r))
                .sum::<f64>()
            * a
            * a;
        let far_z = green(d_hand) * (open * open);
        let handoff_rel = (far_z - near_z).norm() / near_z.norm();
        assert!(
            handoff_rel < 0.02,
            "k a = 6 near/far handoff at {} radii exceeded 2 %: {handoff_rel:.3e}",
            near_radii(ka)
        );
    }

    #[test]
    fn solve_complex_is_scale_invariant_and_rejects_singular() {
        // Well-conditioned 2x2 scaled down to 1e-40 (norm_sqr = 1e-80 < old 1e-60 floor!).
        let s = 1e-40;
        let mut aug = [
            Complex64::new(2.0 * s, s),
            Complex64::new(s, -s),
            Complex64::new(3.0 * s, 0.0),
            Complex64::new(-s, s),
            Complex64::new(3.0 * s, 2.0 * s),
            Complex64::new(2.0 * s, 3.0 * s),
        ];
        solve_complex(&mut aug, 2, 3).expect("well-conditioned tiny-scale matrix must solve");
        assert!((aug[2] - Complex64::new(1.0, 0.0)).norm() < 1e-12);
        assert!((aug[5] - Complex64::new(1.0, 0.0)).norm() < 1e-12);

        // Rank-deficient 2x2 must still be rejected as Singular.
        let mut sing = [
            Complex64::new(1.0, 1.0),
            Complex64::new(2.0, 2.0),
            Complex64::new(1.0, 0.0),
            Complex64::new(2.0, 2.0),
            Complex64::new(4.0, 4.0),
            Complex64::new(2.0, 0.0),
        ];
        assert!(matches!(
            solve_complex(&mut sing, 2, 3),
            Err(ArrayError::Singular)
        ));
    }

    #[test]
    fn solve_complex_scaled_pivoting_is_row_order_invariant_and_rejects_non_finite() {
        // Row 0 has small scale (~1e-10); row 1 has huge scale (~1e8) with a larger unscaled
        // entry in col 0 (1e-8 > 1e-10) whose scaled ratio (1e-32 < 1e-28) fails singularity
        // under unscaled partial pivoting. Scaled partial pivoting must pick row 0 and solve
        // identically in either row order.
        let mut small_first = [
            Complex64::new(1e-10, 0.0),
            Complex64::new(1e-12, 0.0),
            Complex64::new(1.01e-10, 0.0),
            Complex64::new(1e-8, 0.0),
            Complex64::new(1e8, 0.0),
            Complex64::new(1e8 + 1e-8, 0.0),
        ];
        let mut large_first = [
            Complex64::new(1e-8, 0.0),
            Complex64::new(1e8, 0.0),
            Complex64::new(1e8 + 1e-8, 0.0),
            Complex64::new(1e-10, 0.0),
            Complex64::new(1e-12, 0.0),
            Complex64::new(1.01e-10, 0.0),
        ];
        solve_complex(&mut small_first, 2, 3)
            .expect("scaled partial pivoting must solve [small_row, large_row]");
        solve_complex(&mut large_first, 2, 3)
            .expect("scaled partial pivoting must solve [large_row, small_row]");
        assert!((small_first[2] - Complex64::new(1.0, 0.0)).norm() < 1e-10);
        assert!((small_first[5] - Complex64::new(1.0, 0.0)).norm() < 1e-10);
        assert!((small_first[2] - large_first[2]).norm() < 1e-12);
        assert!((small_first[5] - large_first[5]).norm() < 1e-12);

        // Non-finite entries in matrix or RHS must be rejected as Singular.
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut m_bad = [
                Complex64::new(bad, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(1.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(1.0, 0.0),
                Complex64::new(1.0, 0.0),
            ];
            assert!(matches!(
                solve_complex(&mut m_bad, 2, 3),
                Err(ArrayError::Singular)
            ));
        }

        // Extreme magnitudes (< 1e-154 and > 1e154) must not underflow/overflow norm_sqr().
        for scale in [1e-200_f64, 1e200_f64] {
            let mut diag = [
                Complex64::new(scale, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(scale, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, scale),
                Complex64::new(0.0, 2.0 * scale),
            ];
            solve_complex(&mut diag, 2, 3)
                .expect("norm()-based scaling must solve extreme-magnitude systems");
            assert!((diag[2] - Complex64::new(1.0, 0.0)).norm() < 1e-12);
            assert!((diag[5] - Complex64::new(2.0, 0.0)).norm() < 1e-12);
        }

        // Tiny nonzero elimination factor (|factor| = 1e-164 < sqrt(f64::MIN_POSITIVE)) must NOT
        // be skipped by a norm_sqr() == 0 check: both non-singular solve and exact rank-1
        // singularity detection depend on executing the elimination step.
        let mut tiny_factor = [
            Complex64::new(1e144, 0.0),
            Complex64::new(1e154, 0.0),
            Complex64::new(1e144 + 1e154, 0.0),
            Complex64::new(1e-164, 0.0),
            Complex64::new(2e-154, 0.0),
            Complex64::new(1e-164 + 2e-154, 0.0),
        ];
        solve_complex(&mut tiny_factor, 2, 3)
            .expect("mixed-scale system with |factor| = 1e-164 must solve");
        assert!(
            (tiny_factor[2] - Complex64::new(1.0, 0.0)).norm() < 1e-10,
            "x0 = {:?}",
            tiny_factor[2]
        );
        assert!(
            (tiny_factor[5] - Complex64::new(1.0, 0.0)).norm() < 1e-10,
            "x1 = {:?}",
            tiny_factor[5]
        );

        let mut tiny_factor_singular = [
            Complex64::new(1e144, 0.0),
            Complex64::new(1e154, 0.0),
            Complex64::new(1e144, 0.0),
            Complex64::new(1e-164, 0.0),
            Complex64::new(1e-154, 0.0),
            Complex64::new(1e-164, 0.0),
        ];
        assert!(matches!(
            solve_complex(&mut tiny_factor_singular, 2, 3),
            Err(ArrayError::Singular)
        ));
    }

    #[test]
    fn multi_mode_near_far_handoff_stays_below_two_percent_and_rejects_non_finite_coords() {
        use super::super::pmut::{BimorphWiring, PiezoLayerSpec, PmutGeometry, PmutLayer};
        use crate::{Dimensionless, ElasticModulus, Permittivity};
        use aequitas::systems::si::quantities::{MassDensity, Stress, Velocity};

        let a = 50e-6;
        let e0 = 8.854_187_812_8e-12;
        let si = PmutLayer {
            thickness: Length::from_base(1.7e-6),
            youngs_modulus: ElasticModulus::from_base(170e9),
            poisson_ratio: Dimensionless::from_base(0.064),
            density: MassDensity::from_base(2329.0),
            residual_stress: Stress::from_base(0.0),
            piezo: None,
        };
        let aln = PmutLayer {
            thickness: Length::from_base(0.5e-6),
            youngs_modulus: ElasticModulus::from_base(330e9),
            poisson_ratio: Dimensionless::from_base(0.30),
            density: MassDensity::from_base(3300.0),
            residual_stress: Stress::from_base(0.0),
            piezo: Some(PiezoLayerSpec {
                e31_f_c_per_m2: -1.05,
                permittivity: Permittivity::from_base(10.5 * e0),
            }),
        };
        let plate = PmutMembrane::new(
            PmutGeometry::Circular {
                radius: Length::from_base(a),
            },
            &[si, aln],
            Dimensionless::from_base(0.7),
            Dimensionless::from_base(1e12),
            BimorphWiring::Parallel,
        )
        .unwrap();
        let med = AcousticMedium {
            density: MassDensity::from_base(1000.0),
            sound_speed: Velocity::from_base(1500.0),
        };

        // Check N = 1, 2, 3, 4 mutual admittance handoff across near_cutoff for ka = 1.5..=6.0,
        // plus stressed (compressive / tensile) and soft-edge (simply supported / kappa = 5)
        // plates across ka = 2.0..=6.0.
        for ka in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0] {
            let f = Frequency::from_base(ka * 1500.0 / (TAU * a));
            let d0 = near_radii(ka) * a;
            let p_lo = [
                PlatePlace {
                    x: Length::from_base(0.0),
                    y: Length::from_base(0.0),
                    channel: 0,
                },
                PlatePlace {
                    x: Length::from_base(d0 * (1.0 - 1e-9)),
                    y: Length::from_base(0.0),
                    channel: 1,
                },
            ];
            let p_hi = [
                PlatePlace {
                    x: Length::from_base(0.0),
                    y: Length::from_base(0.0),
                    channel: 0,
                },
                PlatePlace {
                    x: Length::from_base(d0 * (1.0 + 1e-9)),
                    y: Length::from_base(0.0),
                    channel: 1,
                },
            ];
            let check = |label: &str, y_lo: Complex64, y_hi: Complex64| {
                let rel = (y_hi - y_lo).norm() / y_lo.norm();
                assert!(
                    rel < 0.02,
                    "{label} near/far handoff at ka={ka} ({}a) exceeded 2%: {rel:.4}",
                    near_radii(ka)
                );
            };
            let a1_lo = PlateArray::<1>::with_modes(&plate, &p_lo, med, 1).unwrap();
            let a1_hi = PlateArray::<1>::with_modes(&plate, &p_hi, med, 1).unwrap();
            check(
                "N=1",
                a1_lo
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
                a1_hi
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
            );
            let a2_lo = PlateArray::<2>::with_modes(&plate, &p_lo, med, 1).unwrap();
            let a2_hi = PlateArray::<2>::with_modes(&plate, &p_hi, med, 1).unwrap();
            check(
                "N=2",
                a2_lo
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
                a2_hi
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
            );
            let a3_lo = PlateArray::<3>::with_modes(&plate, &p_lo, med, 1).unwrap();
            let a3_hi = PlateArray::<3>::with_modes(&plate, &p_hi, med, 1).unwrap();
            check(
                "N=3",
                a3_lo
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
                a3_hi
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
            );
            let a4_lo = PlateArray::<4>::with_modes(&plate, &p_lo, med, 1).unwrap();
            let a4_hi = PlateArray::<4>::with_modes(&plate, &p_hi, med, 1).unwrap();
            check(
                "N=4",
                a4_lo
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
                a4_hi
                    .respond(f)
                    .unwrap()
                    .motional(0, 1)
                    .unwrap()
                    .into_base(),
            );
        }

        // Verify stressed (+200 MPa tensile) and soft-edge (kappa = 5) plates also stay < 2%
        // across ka = 2.0..=6.0 (previously exceeded 2% without the Fresnel far-field term).
        let mut si_tens = si;
        si_tens.residual_stress = Stress::from_base(200e6);
        let mut aln_tens = aln;
        aln_tens.residual_stress = Stress::from_base(200e6);
        let tensile_plate = PmutMembrane::new(
            PmutGeometry::Circular {
                radius: Length::from_base(a),
            },
            &[si_tens, aln_tens],
            Dimensionless::from_base(0.7),
            Dimensionless::from_base(1e12),
            BimorphWiring::Parallel,
        )
        .unwrap();
        let soft_plate = plate
            .clone()
            .with_edge_stiffness(Dimensionless::from_base(5.0))
            .unwrap();
        for (tag, plt, ka) in [
            ("tensile+200MPa", &tensile_plate, 2.0),
            ("soft_edge_k5", &soft_plate, 6.0),
        ] {
            let f = Frequency::from_base(ka * 1500.0 / (TAU * a));
            let d0 = near_radii(ka) * a;
            let p_lo = [
                PlatePlace {
                    x: Length::from_base(0.0),
                    y: Length::from_base(0.0),
                    channel: 0,
                },
                PlatePlace {
                    x: Length::from_base(d0 * (1.0 - 1e-9)),
                    y: Length::from_base(0.0),
                    channel: 1,
                },
            ];
            let p_hi = [
                PlatePlace {
                    x: Length::from_base(0.0),
                    y: Length::from_base(0.0),
                    channel: 0,
                },
                PlatePlace {
                    x: Length::from_base(d0 * (1.0 + 1e-9)),
                    y: Length::from_base(0.0),
                    channel: 1,
                },
            ];
            let y1_lo = PlateArray::<1>::with_modes(plt, &p_lo, med, 1)
                .unwrap()
                .respond(f)
                .unwrap()
                .motional(0, 1)
                .unwrap()
                .into_base();
            let y1_hi = PlateArray::<1>::with_modes(plt, &p_hi, med, 1)
                .unwrap()
                .respond(f)
                .unwrap()
                .motional(0, 1)
                .unwrap()
                .into_base();
            let rel1 = (y1_hi - y1_lo).norm() / y1_lo.norm();
            assert!(rel1 < 0.02, "{tag} N=1 ka={ka}: {rel1:.4}");
            let y3_lo = PlateArray::<3>::with_modes(plt, &p_lo, med, 1)
                .unwrap()
                .respond(f)
                .unwrap()
                .motional(0, 1)
                .unwrap()
                .into_base();
            let y3_hi = PlateArray::<3>::with_modes(plt, &p_hi, med, 1)
                .unwrap()
                .respond(f)
                .unwrap()
                .motional(0, 1)
                .unwrap()
                .into_base();
            let rel3 = (y3_hi - y3_lo).norm() / y3_lo.norm();
            assert!(rel3 < 0.02, "{tag} N=3 ka={ka}: {rel3:.4}");
        }

        // Check pressure_per_volt rejects NaN, +Inf, -Inf, hypot overflow, and k*d phase overflow.
        let single = PlateArray::new(
            &plate,
            &[PlatePlace {
                x: Length::from_base(0.0),
                y: Length::from_base(0.0),
                channel: 0,
            }],
            med,
            1,
        )
        .unwrap();
        let resp = single.respond(Frequency::from_base(2.5e6)).unwrap();
        let ok_z = Length::from_base(15e-3);
        let zero = Length::from_base(0.0);
        assert!(single.pressure_per_volt(&resp, 0, zero, zero, ok_z).is_ok());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let bl = Length::from_base(bad);
            assert!(matches!(
                single.pressure_per_volt(&resp, 0, bl, zero, ok_z),
                Err(ArrayError::InvalidGeometry)
            ));
            assert!(matches!(
                single.pressure_per_volt(&resp, 0, zero, bl, ok_z),
                Err(ArrayError::InvalidGeometry)
            ));
            assert!(matches!(
                single.pressure_per_volt(&resp, 0, zero, zero, bl),
                Err(ArrayError::InvalidGeometry)
            ));
        }
        // Finite coordinates whose hypot overflows to +Inf or whose k*d phase overflows to +Inf
        // must return Err(InvalidGeometry) rather than Ok(NaN).
        let huge = Length::from_base(f64::MAX);
        assert!(matches!(
            single.pressure_per_volt(&resp, 0, huge, huge, huge),
            Err(ArrayError::InvalidGeometry)
        ));
        let phase_overflow = Length::from_base(1e307);
        assert!(matches!(
            single.pressure_per_volt(&resp, 0, phase_overflow, zero, zero),
            Err(ArrayError::InvalidGeometry)
        ));
        // Pair separation overflow in with_modes and k*d overflow in respond must return Err.
        assert!(matches!(
            PlateArray::<1>::with_modes(
                &plate,
                &[
                    PlatePlace {
                        x: Length::from_base(-1e308),
                        y: zero,
                        channel: 0,
                    },
                    PlatePlace {
                        x: Length::from_base(1e308),
                        y: zero,
                        channel: 1,
                    },
                ],
                med,
                1,
            ),
            Err(PmutError::InvalidGeometry)
        ));
        let kd_overflow_arr = PlateArray::<1>::with_modes(
            &plate,
            &[
                PlatePlace {
                    x: zero,
                    y: zero,
                    channel: 0,
                },
                PlatePlace {
                    x: phase_overflow,
                    y: zero,
                    channel: 1,
                },
            ],
            med,
            1,
        )
        .unwrap();
        assert!(matches!(
            kd_overflow_arr.respond(Frequency::from_base(2.5e6)),
            Err(ArrayError::InvalidGeometry)
        ));
    }
}
