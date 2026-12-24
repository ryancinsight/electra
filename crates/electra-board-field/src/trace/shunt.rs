//! Capacitance and external inductance of a track between or above wide planes.
use super::{
    Bar, MU, SeriesLoop, TraceError,
    mesh::{Rect, divide},
    positive,
};
use electra_ac::{
    Capacitance, Dimensionless, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    Length, MagneticPermeability, Permittivity, Time, interconnect::Line,
};
use std::f64::consts::{PI, TAU};

const EPSILON: f64 = *aequitas::systems::si::constants::VACUUM_PERMITTIVITY.as_base();

/// Quasi-static field of a rectangular track with ideal planes much wider than the track.
///
/// The surface charge solves the integral equation of the thick conductor. The planes and the
/// substrate enter through their exact image charges, so only the track surface is divided.
/// Dispersion is not included.
#[derive(Clone, Copy, Debug)]
pub struct ShuntSection {
    /// Capacitance between the track and the planes per route length.
    pub capacitance_per_length: Permittivity,
    /// Inductance of the field outside the copper per route length.
    pub external_inductance_per_length: MagneticPermeability,
    /// Share of the electric energy in the dielectric, which scales its loss tangent.
    pub filling: Dimensionless,
}

impl ShuntSection {
    /// Track on a substrate of the given relative permittivity over a wide plane, with air
    /// above. The substrate fills the gap between the bars.
    pub fn microstrip(
        track: Bar,
        plane: Bar,
        relative_permittivity: Dimensionless,
    ) -> Result<Self, TraceError> {
        let (rect, plane) = (track.rect(), plane.rect());
        let relative = relative_permittivity.into_base();
        let [height] = Self::gaps([(plane, rect)], relative)?;
        let at = |relative: f64| {
            let reflection = (1. - relative) / (1. + relative);
            let images = Microstrip { height, reflection };
            charge(rect.width, rect.thickness, height, &images).ok_or(TraceError::DynamicRange)
        };
        let (vacuum, filled) = (at(1.)?, at(relative)?);
        // The energy in the dielectric is the relative sensitivity to its permittivity.
        let step = 1e-4;
        let slope = (at(relative * (1. + step))? - at(relative * (1. - step))?) / (2. * step);
        Self::assemble(vacuum, filled, slope / filled)
    }

    /// Track inside a homogeneous dielectric between two wide planes.
    pub fn stripline(
        track: Bar,
        lower: Bar,
        upper: Bar,
        relative_permittivity: Dimensionless,
    ) -> Result<Self, TraceError> {
        let [rect, lower, upper] = [track.rect(), lower.rect(), upper.rect()];
        let relative = relative_permittivity.into_base();
        let [below, above] = Self::gaps([(lower, rect), (rect, upper)], relative)?;
        let spacing = below + rect.thickness + above;
        let vacuum = charge(rect.width, rect.thickness, below, &Stripline { spacing })
            .ok_or(TraceError::DynamicRange)?;
        Self::assemble(vacuum, vacuum * relative, 1.)
    }

    /// Clear height of each pair, given as the lower and the upper bar.
    fn gaps<const N: usize>(
        pairs: [(Rect, Rect); N],
        relative: f64,
    ) -> Result<[f64; N], TraceError> {
        let valid = |(a, b): &(Rect, Rect)| a.is_valid() && b.is_valid();
        if !pairs.iter().all(valid) || !relative.is_finite() || relative < 1. {
            return Err(TraceError::Geometry);
        }
        let gaps = pairs.map(|(low, high)| low.gap(&high).filter(|_| high.bottom > low.bottom));
        if gaps.contains(&None) {
            return Err(TraceError::Overlap);
        }
        Ok(gaps.map(Option::unwrap_or_default))
    }

    fn assemble(vacuum: f64, filled: f64, filling: f64) -> Result<Self, TraceError> {
        let (capacitance, inductance) = (EPSILON * filled, MU / vacuum);
        if !positive(capacitance) || !positive(inductance) || !filling.is_finite() {
            return Err(TraceError::DynamicRange);
        }
        Ok(Self {
            capacitance_per_length: Permittivity::from_base(capacitance),
            external_inductance_per_length: MagneticPermeability::from_base(inductance),
            filling: Dimensionless::from_base(filling),
        })
    }

    /// Characteristic impedance without losses or field inside the copper.
    pub fn characteristic_impedance(&self) -> ElectricalImpedance {
        let ratio = self.external_inductance_per_length.into_base()
            / self.capacitance_per_length.into_base();
        ElectricalImpedance::from_base(ratio.sqrt())
    }

    /// One-way delay over a route without losses or field inside the copper.
    pub fn delay(&self, length: Length) -> Time {
        let product = self.external_inductance_per_length.into_base()
            * self.capacitance_per_length.into_base();
        Time::from_base(product.sqrt() * length.into_base())
    }

    /// Lossy line of the route at one frequency, with the series part of `series`.
    ///
    /// The dielectric loss is of first order in the loss tangent. `None` for a frequency
    /// that `series` does not resolve, or a value outside its physical range.
    pub fn line(
        &self,
        series: &SeriesLoop,
        loss_tangent: Dimensionless,
        length: Length,
        frequency: Frequency,
    ) -> Option<Line> {
        let point = series.at(frequency)?;
        let (length, omega) = (length.into_base(), TAU * frequency.into_base());
        let capacitance = self.capacitance_per_length.into_base() * length;
        let loss = omega * loss_tangent.into_base() * self.filling.into_base();
        Line::new(
            ElectricalImpedance::from_base(point.resistance.into_base() * length),
            Inductance::from_base(point.inductance.into_base() * length),
            ElectricConductance::from_base(loss * capacitance),
            Capacitance::from_base(capacitance),
        )
    }
}

/// Potential of a line charge `1` with all its images, as `-Σ weight ln r`.
trait Images {
    /// Visit the height and weight of every image of a charge at height `y`.
    fn visit(&self, y: f64, image: impl FnMut(f64, f64));

    /// Smooth part that the visited images leave out.
    fn remainder(&self, _offset: f64, _observer: f64, _source: f64) -> f64 {
        0.
    }
}

/// Plane at height zero under a substrate, with observer and charge in the air above it.
struct Microstrip {
    height: f64,
    /// (1 − ε)/(1 + ε)
    reflection: f64,
}

impl Images for Microstrip {
    fn visit(&self, y: f64, mut image: impl FnMut(f64, f64)) {
        let (h, k) = (self.height, self.reflection);
        image(y, 1.);
        image(2. * h - y, k);
        // Expand the reflection (k − u)/(1 − k u) of the slab in u, the round trip through it.
        let mut weight = k * k - 1.;
        let mut depth = 0.;
        while weight.abs() > 1e-10 {
            image(depth - y, weight);
            weight *= k;
            depth -= 2. * h;
        }
    }
}

/// Homogeneous dielectric between planes at heights zero and `spacing`.
struct Stripline {
    spacing: f64,
}

impl Stripline {
    const NEAR: [f64; 5] = [0., 1., -1., 2., -2.];
}

impl Images for Stripline {
    fn visit(&self, y: f64, mut image: impl FnMut(f64, f64)) {
        for turn in Self::NEAR {
            let shift = 2. * turn * self.spacing;
            image(shift + y, 1.);
            image(shift - y, -1.);
        }
    }

    fn remainder(&self, offset: f64, observer: f64, source: f64) -> f64 {
        let decay = (-PI * offset.abs() / self.spacing).exp();
        // Closed form of the full image series, with the growing factor cancelled.
        let term = |height: f64| {
            let turn = (0.5 * PI * height / self.spacing).sin();
            (1. - decay).powi(2) + 4. * decay * turn * turn
        };
        let near = |height: f64| {
            let square = |turn: f64| offset.powi(2) + (height - 2. * turn * self.spacing).powi(2);
            Self::NEAR.iter().map(|&turn| square(turn)).product::<f64>()
        };
        let (like, unlike) = (observer - source, observer + source);
        // At the charge itself, both quotients keep their finite limit.
        let ratio = |height: f64| {
            let near = near(height);
            if near < (1e-9 * self.spacing).powi(10) {
                let others: f64 = Self::NEAR[1..]
                    .iter()
                    .map(|turn| (2. * turn * self.spacing).powi(2))
                    .product();
                (PI / self.spacing).powi(2) / others
            } else {
                term(height) / near
            }
        };
        -0.5 * (ratio(like) / ratio(unlike)).ln()
    }
}

/// A straight piece of the track surface with uniform charge.
#[derive(Clone, Copy)]
struct Panel {
    centre: [f64; 2],
    half: f64,
    upright: bool,
}

impl Panel {
    /// Integral of `ln r` over the panel, shifted to an image height.
    fn log_integral(&self, x: f64, y: f64) -> f64 {
        let [cx, cy] = self.centre;
        let (along, across) = if self.upright {
            (cy - y, cx - x)
        } else {
            (cx - x, cy - y)
        };
        let end = |u: f64| {
            let square = u * u + across * across;
            if square == 0. {
                return 0.;
            }
            let angle = if across == 0. {
                0.
            } else {
                across * (u / across).atan()
            };
            u * (0.5 * square.ln() - 1.) + angle
        };
        end(along + self.half) - end(along - self.half)
    }
}

/// Charge per volt over the full track, in units of the permittivity.
fn charge(width: f64, thickness: f64, bottom: f64, images: &impl Images) -> Option<f64> {
    // Charge gathers at the corners. Geometric panels follow it.
    let corner = 1e-3 * width.min(thickness);
    let across = divide(0.5 * width, &[(0.5 * width, corner)]);
    let upward = divide(thickness, &[(0., corner), (thickness, corner)]);
    let middle = |pair: &[f64]| (0.5 * (pair[0] + pair[1]), 0.5 * (pair[1] - pair[0]));
    let mut panels = Vec::with_capacity(2 * across.len() + upward.len());
    for pair in across.windows(2) {
        let (x, half) = middle(pair);
        for y in [bottom, bottom + thickness] {
            panels.push(Panel {
                centre: [x, y],
                half,
                upright: false,
            });
        }
    }
    for pair in upward.windows(2) {
        let (y, half) = middle(pair);
        panels.push(Panel {
            centre: [0.5 * width, bottom + y],
            half,
            upright: true,
        });
    }
    let n = panels.len();
    // Potential of each panel and its mirror at every panel centre, equal to one volt.
    let mut rows = vec![0.; n * (n + 1)];
    for (i, row) in rows.chunks_exact_mut(n + 1).enumerate() {
        let [x, y] = panels[i].centre;
        for (entry, panel) in row.iter_mut().zip(&panels) {
            let [px, py] = panel.centre;
            for side in [1., -1.] {
                let mut sum = 0.;
                images.visit(y, |height, weight| {
                    // Moving the observer to its images is the same as moving the charge.
                    sum -= weight * panel.log_integral(side * x, height);
                });
                sum += 2. * panel.half * images.remainder(px - side * x, y, py);
                *entry += sum / TAU;
            }
        }
        row[n] = 1.;
    }
    let density = solve(n, &mut rows)?;
    Some(
        panels
            .iter()
            .zip(density)
            .map(|(panel, q)| 4. * panel.half * q)
            .sum(),
    )
}

/// Gaussian elimination with partial pivoting on rows that end with the right-hand side.
fn solve(n: usize, rows: &mut [f64]) -> Option<Vec<f64>> {
    let stride = n + 1;
    for k in 0..n {
        let pivot = (k..n).max_by(|&a, &b| {
            let size = |row: usize| rows[row * stride + k].abs();
            size(a).total_cmp(&size(b))
        })?;
        if !positive(rows[pivot * stride + k].abs()) {
            return None;
        }
        for column in k..stride {
            rows.swap(k * stride + column, pivot * stride + column);
        }
        let (top, rest) = rows.split_at_mut((k + 1) * stride);
        let top = &top[k * stride..];
        for row in rest.chunks_exact_mut(stride) {
            let factor = row[k] / top[k];
            for (value, above) in row[k + 1..].iter_mut().zip(&top[k + 1..]) {
                *value -= factor * above;
            }
        }
    }
    let mut solution = vec![0.; n];
    for k in (0..n).rev() {
        let row = &rows[k * stride..][..stride];
        let known: f64 = (k + 1..n).map(|j| row[j] * solution[j]).sum();
        solution[k] = (row[n] - known) / row[k];
    }
    Some(solution)
}
