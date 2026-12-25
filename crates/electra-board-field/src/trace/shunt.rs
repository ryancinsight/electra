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

pub(super) const EPSILON: f64 = *aequitas::systems::si::constants::VACUUM_PERMITTIVITY.as_base();

/// Relative step of the permittivity. The energy in the dielectric is the relative sensitivity to
/// it. The image series needs a permittivity that is not below 1, so the difference of second
/// order takes both of its steps upwards.
const STEP: f64 = 1e-4;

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
        let [half] = Self::over_plane(rect, height, relative, [1.])?;
        Self::on_substrate(half.map(|charge| 2. * charge))
    }

    /// Charges per volt on the part of a track right of the axis, for each sign of the charge
    /// of its mirror image.
    pub(super) fn over_plane<const M: usize>(
        rect: Rect,
        height: f64,
        relative: f64,
        signs: [f64; M],
    ) -> Result<[[f64; 4]; M], TraceError> {
        let raised = [1., 2.].map(|steps| relative * (1. + steps * STEP));
        let images = Microstrip::new(height, [1., relative, raised[0], raised[1]]);
        charges(rect, height, &images, signs).ok_or(TraceError::DynamicRange)
    }

    /// Section with the charges in vacuum, on the substrate, and with its permittivity raised by
    /// one and two steps.
    pub(super) fn on_substrate(
        [vacuum, filled, once, twice]: [f64; 4],
    ) -> Result<Self, TraceError> {
        let rise = 4. * (once - filled) - (twice - filled);
        Self::assemble(vacuum, filled, rise / (2. * STEP * filled))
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
        let [[half]] =
            charges(rect, below, &Stripline { spacing }, [1.]).ok_or(TraceError::DynamicRange)?;
        Self::assemble(2. * half, 2. * half * relative, 1.)
    }

    /// Clear height of each pair, given as the lower and the upper bar.
    pub(super) fn gaps<const N: usize>(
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

    pub(super) fn assemble(vacuum: f64, filled: f64, filling: f64) -> Result<Self, TraceError> {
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

    /// Lossy line of the route at one frequency, with the series part of `series`, which must
    /// describe the same track and planes. For a pair, use [`CoupledShunt::line`].
    ///
    /// [`CoupledShunt::line`]: super::CoupledShunt::line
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
///
/// `N` problems that differ in the weights only share the integrals over the images.
pub(super) trait Images<const N: usize> {
    /// Visit the height and the weights of every image of a charge at height `y`.
    fn visit(&self, y: f64, image: impl FnMut(f64, [f64; N]));

    /// Smooth part that the visited images leave out, for a charge at a horizontal offset.
    fn remainder(&self, _offset: f64, _observer: f64, _source: f64) -> f64 {
        0.
    }

    /// Distance over which the remainder changes. `None` if there is no remainder.
    fn scale(&self) -> Option<f64> {
        None
    }
}

/// Plane at height zero under a substrate, with observer and charge in the air above it.
struct Microstrip<const N: usize> {
    height: f64,
    /// `(1 − ε)/(1 + ε)` for each permittivity.
    reflection: [f64; N],
    /// Weights of the images at depths zero, two heights, four heights and so on.
    series: [[f64; N]; IMAGES],
}

/// Images that represent all round trips through the substrate.
const IMAGES: usize = 18;

impl<const N: usize> Microstrip<N> {
    /// The reflection `(k − u)/(1 − k u)` of the slab, expanded in the round trip `u`, gives the
    /// image `n` a weight `(k² − 1) kⁿ`. These weights alternate, so the acceleration by Cohen,
    /// Rodriguez Villegas and Zagier (Experimental Mathematics 9, 2000, algorithm 1) sums the
    /// series from its first terms, with an error near `(3 + √8)` to the power of their number.
    fn new(height: f64, relative_permittivity: [f64; N]) -> Self {
        let reflection = relative_permittivity.map(|e| (1. - e) / (1. + e));
        let growth = (3. + 8_f64.sqrt()).powi(IMAGES as i32);
        let whole = 0.5 * (growth + growth.recip());
        let (mut b, mut c) = (-1., -whole);
        let series = std::array::from_fn(|n| {
            c = b - c;
            let (order, count) = (n as f64, IMAGES as f64);
            b *= (order + count) * (order - count) / ((order + 0.5) * (order + 1.));
            reflection.map(|k: f64| c / whole * (k * k - 1.) * k.abs().powi(n as i32))
        });
        Self {
            height,
            reflection,
            series,
        }
    }
}

impl<const N: usize> Images<N> for Microstrip<N> {
    fn visit(&self, y: f64, mut image: impl FnMut(f64, [f64; N])) {
        image(y, [1.; N]);
        image(2. * self.height - y, self.reflection);
        for (n, &weights) in self.series.iter().enumerate() {
            image(-2. * n as f64 * self.height - y, weights);
        }
    }
}

/// Homogeneous dielectric between planes at heights zero and `spacing`.
pub(super) struct Stripline {
    pub(super) spacing: f64,
}

impl Stripline {
    const NEAR: [f64; 5] = [0., 1., -1., 2., -2.];
}

impl Images<1> for Stripline {
    fn visit(&self, y: f64, mut image: impl FnMut(f64, [f64; 1])) {
        for turn in Self::NEAR {
            let shift = 2. * turn * self.spacing;
            image(shift + y, [1.]);
            image(shift - y, [-1.]);
        }
    }

    fn scale(&self) -> Option<f64> {
        Some(self.spacing)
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

/// Planes on both sides screen a charge by `exp(-π)` for each spacing of the planes. Nothing of
/// it is left at this many.
const REACH: f64 = 12.;

impl Panel {
    /// The part of the panel within a horizontal distance of an observer.
    fn within(self, reach: f64, x: f64) -> Option<Self> {
        let offset = self.centre[0] - x;
        let half = if self.upright { 0. } else { self.half };
        if offset.abs() + half <= reach {
            return Some(self);
        }
        let (low, high) = ((offset - half).max(-reach), (offset + half).min(reach));
        (high > low).then(|| Self {
            centre: [x + 0.5 * (low + high), self.centre[1]],
            half: 0.5 * (high - low),
            ..self
        })
    }

    /// Integral of the remainder over the panel, by the three-point Gauss rule on pieces no
    /// longer than half of its scale, or by its middle where the panel is short.
    fn remainder<const N: usize>(&self, images: &impl Images<N>, scale: f64, at: [f64; 2]) -> f64 {
        // The rest hardly bends over a hundredth of its scale.
        if self.half < 5e-3 * scale {
            let offset = self.centre[0] - at[0];
            return 2. * self.half * images.remainder(offset, at[1], self.centre[1]);
        }
        let pieces = (4. * self.half / scale).ceil().max(1.);
        let half = self.half / pieces;
        let far = 0.6_f64.sqrt();
        let mut sum = 0.;
        for piece in 0..pieces as usize {
            let middle = (2. * piece as f64 + 1.) * half - self.half;
            for (node, weight) in [(-far, 5. / 9.), (0., 8. / 9.), (far, 5. / 9.)] {
                let mut source = self.centre;
                source[usize::from(self.upright)] += middle + node * half;
                sum += weight * images.remainder(source[0] - at[0], at[1], source[1]);
            }
        }
        half * sum
    }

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

/// Charge per volt on the part of a track right of the axis, in units of the permittivity.
///
/// One row for each sign of the charge of the mirror image.
pub(super) fn charges<const N: usize, const M: usize>(
    track: Rect,
    bottom: f64,
    images: &impl Images<N>,
    signs: [f64; M],
) -> Option<[[f64; N]; M]> {
    // Charge gathers at the corners. Geometric panels follow it.
    let thickness = track.thickness;
    let corner = 1e-3 * track.width().min(thickness);
    let edges: Vec<_> = track.edges().map(|x| (x - track.left, corner)).collect();
    let across = divide(track.right - track.left, 0.4, &edges);
    let upward = divide(thickness, 0.4, &[(0., corner), (thickness, corner)]);
    let middle = |pair: &[f64]| (0.5 * (pair[0] + pair[1]), 0.5 * (pair[1] - pair[0]));
    let mut panels = Vec::with_capacity(2 * (across.len() + upward.len()));
    for pair in across.windows(2) {
        let (x, half) = middle(pair);
        for y in [bottom, bottom + thickness] {
            panels.push(Panel {
                centre: [track.left + x, y],
                half,
                upright: false,
            });
        }
    }
    for pair in upward.windows(2) {
        let (y, half) = middle(pair);
        for x in track.edges() {
            panels.push(Panel {
                centre: [x, bottom + y],
                half,
                upright: true,
            });
        }
    }
    let n = panels.len();
    let scale = images.scale();
    let reach = scale.map_or(f64::INFINITY, |scale| REACH * scale);
    // Potential of a panel at a point, for each problem.
    let potential = |panel: &Panel, x: f64, y: f64| {
        let mut sums = [0.; N];
        let Some(panel) = panel.within(reach, x) else {
            return sums;
        };
        images.visit(y, |height, weights| {
            // Moving the observer to its images is the same as moving the charge.
            let integral = panel.log_integral(x, height);
            for (sum, weight) in sums.iter_mut().zip(weights) {
                *sum -= weight * integral;
            }
        });
        if let Some(scale) = scale {
            let rest = panel.remainder(images, scale, [x, y]);
            sums = sums.map(|sum| sum + rest);
        }
        sums
    };
    // Potential of each panel and its mirror at every panel centre, equal to one volt.
    let mut systems = [[(); N]; M].map(|row| row.map(|()| vec![0.; n * (n + 1)]));
    for i in 0..n {
        let [x, y] = panels[i].centre;
        for (j, panel) in panels.iter().enumerate() {
            let direct = potential(panel, x, y);
            let mirrored = potential(panel, -x, y);
            for (systems, sign) in systems.iter_mut().zip(signs) {
                for (k, rows) in systems.iter_mut().enumerate() {
                    rows[i * (n + 1) + j] = (direct[k] + sign * mirrored[k]) / TAU;
                }
            }
        }
        for rows in systems.iter_mut().flatten() {
            rows[i * (n + 1) + n] = 1.;
        }
    }
    let mut charges = [[0.; N]; M];
    let targets = charges.iter_mut().flatten();
    for (charge, rows) in targets.zip(systems.iter_mut().flatten()) {
        let density = solve(n, rows)?;
        let shares = panels.iter().zip(density);
        *charge = shares.map(|(panel, q)| 2. * panel.half * q).sum();
    }
    Some(charges)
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

#[cfg(test)]
mod tests {
    use super::*;

    /// The accelerated weights must reproduce the plain series for any distance of the images.
    #[test]
    fn few_images_sum_every_round_trip() {
        for relative in [1., 2.2, 4.3, 80., 1_000.] {
            let images = Microstrip::new(1., [relative]);
            let k: f64 = (1. - relative) / (1. + relative);
            for offset in [0., 0.3, 5., 60.] {
                let term = |n: f64| f64::hypot(offset, 2. * n + 0.1).ln();
                let (mut plain, mut weight, mut n) = (0., k * k - 1., 0.);
                while weight.abs() > 1e-16 {
                    plain += weight * term(n);
                    (weight, n) = (weight * k, n + 1.);
                }
                let weights = images.series.iter().enumerate();
                let fast: f64 = weights.map(|(n, w)| w[0] * term(n as f64)).sum();
                assert!(
                    (fast - plain).abs() < 1e-11,
                    "{relative} {offset} {fast} {plain}"
                );
            }
        }
    }
}
