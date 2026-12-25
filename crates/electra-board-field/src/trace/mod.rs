//! Series impedance of a track with its return copper, from direct current to the skin limit.
//!
//! The current distribution follows from the volume integral equation of a uniform route:
//! `ρ J + jω A = E` in every conductor, with the logarithmic vector potential of all of the
//! current. Skin effect, proximity effect and the spreading of the return current in a finite
//! plane are therefore one solution, without an assumed current profile.
mod coupled;
mod kernel;
mod mesh;
mod modes;
mod shunt;

use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
pub use coupled::{CoupledLine, CoupledSeries, CoupledShunt};
use electra_ac::{
    Complex64, ElectricalImpedance, Frequency, Length, MagneticPermeability, conductor::Metal,
};
use kernel::coupling;
use mesh::{Rect, cells};
pub use shunt::ShuntSection;
use std::f64::consts::{PI, TAU};

/// Filaments in half of a cross section. This many need 32 MB while the model is set up.
const MOST_CELLS: usize = 2_000;

/// Vacuum permeability in H/m.
const MU: f64 = *VACUUM_PERMEABILITY.as_base();

/// Resistance per route length in Ω/m.
pub type ResistancePerLength = <ElectricalImpedance as std::ops::Div<Length>>::Output;

/// One rectangular conductor. All bars of a cross section are centred on one vertical axis.
#[derive(Clone, Copy, Debug)]
pub struct Bar {
    /// Height of the lower face above a common origin.
    pub bottom: Length,
    /// Copper width.
    pub width: Length,
    /// Copper thickness.
    pub thickness: Length,
}

impl Bar {
    fn rect(&self) -> Rect {
        Rect {
            bottom: self.bottom.into_base(),
            left: 0.,
            right: 0.5 * self.width.into_base(),
            thickness: self.thickness.into_base(),
        }
    }
}

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.
}

/// Invalid cross section or unrepresentable result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraceError {
    /// Every dimension and material value must be finite and in its physical range, and a
    /// loop needs one return at least.
    Geometry,
    /// The permeability of the metal must be that of vacuum to within 0.01 %, as for copper.
    Magnetic,
    /// Two bars touch or share a height.
    Overlap,
    /// The highest frequency needs more filaments than one solve can hold.
    Resolution,
    /// A derived value exceeds the numeric range.
    DynamicRange,
}

impl std::fmt::Display for TraceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Geometry => "cross-section dimensions or material values are out of range",
            Self::Magnetic => "the cross-section model needs a nonmagnetic metal",
            Self::Overlap => "conductors must be separated vertically",
            Self::Resolution => "the highest frequency is too high for this cross section",
            Self::DynamicRange => "trace impedance calculation exceeded the numeric range",
        })
    }
}

impl std::error::Error for TraceError {}

/// Series resistance and inductance of the loop per route length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeriesPoint {
    /// Resistance of the track and its return.
    pub resistance: ResistancePerLength,
    /// Loop inductance, with the field inside the copper.
    pub inductance: MagneticPermeability,
}

/// A decaying current pattern: its time constant and its share in the admittance matrix.
#[derive(Clone, Copy, Debug)]
struct Mode {
    decay: f64,
    /// Entries signal–signal, signal–return and return–return.
    weight: [f64; 3],
}

/// Loop impedance of one track over its return bars, prepared for any number of frequencies.
///
/// The filament equations are diagonalized once. Each frequency then sums the current
/// patterns, all of which decay. A filament misses the change of the current inside itself,
/// which is an error of second order in its size. The solution on filaments joined in fours
/// comes from the same integrals and shows how large it is, so [`at`](Self::at) removes it.
///
/// ```
/// use electra_ac::{Frequency, Length, ThermodynamicTemperature, conductor::Metal};
/// use electra_board_field::trace::{Bar, SeriesLoop};
///
/// let bar = |bottom, width| Bar {
///     bottom: Length::from_base(bottom),
///     width: Length::from_base(width),
///     thickness: Length::from_base(35e-6),
/// };
/// // A 0.5 mm track 0.2 mm above a 10 mm wide plane.
/// let (track, plane) = (bar(235e-6, 0.5e-3), bar(0., 10e-3));
/// let copper = Metal::annealed_copper(ThermodynamicTemperature::from_base(293.15))?;
/// let route = SeriesLoop::new(track, &[plane], copper, Frequency::from_base(10e6))?;
/// let direct = route.at(Frequency::default()).unwrap().resistance;
/// let pulsed = route.at(Frequency::from_base(2e6)).unwrap().resistance;
/// assert!(pulsed.into_base() > 1.3 * direct.into_base());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct SeriesLoop {
    fine: Modes,
    coarse: Modes,
    highest: f64,
    /// The returns carry no net current, as in the odd mode of a pair.
    balanced: bool,
}

impl SeriesLoop {
    /// Solve the cross section. The return bars are joined at both ends of the route.
    /// `highest` is the largest frequency that the current distribution must resolve.
    pub fn new(
        signal: Bar,
        returns: &[Bar],
        metal: Metal,
        highest: Frequency,
    ) -> Result<Self, TraceError> {
        let rects: Vec<_> = std::iter::once(&signal)
            .chain(returns)
            .map(Bar::rect)
            .collect();
        let [route] = Self::solve(&rects, [1.], metal, highest)?;
        Ok(route)
    }

    /// Solve the conductors to the right of the axis, the first of which is the signal. `signs`
    /// are the currents of the mirror images, relative to those of the conductors.
    fn solve<const M: usize>(
        rects: &[Rect],
        signs: [f64; M],
        metal: Metal,
        highest: Frequency,
    ) -> Result<[Self; M], TraceError> {
        // Copper differs by 6e-6, and the rounded vacuum value of older data by less.
        if (metal.permeability().into_base() / MU - 1.).abs() > 1e-4 {
            return Err(TraceError::Magnetic);
        }
        let highest = highest.into_base();
        let rho = metal.conductivity().into_base().recip();
        if rects.len() < 2
            || !positive(rho)
            || !positive(highest)
            || !rects.iter().all(Rect::is_valid)
        {
            return Err(TraceError::Geometry);
        }
        for (i, a) in rects.iter().enumerate() {
            if rects[..i].iter().any(|b| a.gap(b).is_none()) {
                return Err(TraceError::Overlap);
            }
        }
        let skin = (rho / (PI * highest * MU)).sqrt();
        if !positive(skin) {
            return Err(TraceError::DynamicRange);
        }
        let mut filaments = cells(rects, 0, skin);
        let split = filaments.len();
        for index in 1..rects.len() {
            filaments.extend(cells(rects, index, skin));
        }
        if filaments.len() > MOST_CELLS {
            return Err(TraceError::Resolution);
        }
        // A loop carries no net current, so the reference distance cancels. One beyond the
        // cross section keeps the inductance matrix positive definite.
        let span = |f: fn(&Rect) -> f64| rects.iter().map(f).fold(f64::MIN, f64::max);
        let height = span(Rect::top) + span(|r| -r.bottom);
        let reference = (2. * span(|r| 2. * r.right).hypot(height)).ln();
        let mut return_group: Vec<_> = filaments.iter().map(|c| (c.area() / rho).sqrt()).collect();
        let n = filaments.len();
        let mut matrices = [(); M].map(|()| vec![0.; n * n]);
        for i in 0..n {
            let g_i = return_group[i];
            let cell_i = &filaments[i];
            for j in i..n {
                let direct = coupling(cell_i, &filaments[j]);
                let mirrored = coupling(cell_i, &filaments[j].mirrored());
                for (matrix, sign) in matrices.iter_mut().zip(signs) {
                    let value = MU / TAU * ((1. + sign) * reference - direct - sign * mirrored);
                    matrix[i * n + j] = value * g_i * return_group[j];
                }
            }
        }
        drop(filaments);
        let mut signal_group = vec![0.; n];
        signal_group[..split].copy_from_slice(&return_group[..split]);
        return_group[..split].fill(0.);
        let groups = [signal_group, return_group];
        // A signal that crosses the axis carries as much current on its left half.
        let halves_of_signal = if rects[0].left > 0. { 1. } else { 2. };
        let mut routes = Vec::with_capacity(M);
        for (matrix, sign) in matrices.into_iter().zip(signs) {
            let coarse = groups.each_ref().map(|g| halves(g));
            routes.push(Self {
                coarse: Modes::new(n / 4, merged(n, &matrix), coarse, halves_of_signal)?,
                fine: Modes::new(n, matrix, groups.clone(), halves_of_signal)?,
                highest,
                balanced: sign < 0.,
            });
        }
        routes.try_into().map_err(|_| TraceError::DynamicRange)
    }

    /// Impedance at zero or any frequency up to the highest one resolved.
    pub fn at(&self, frequency: Frequency) -> Option<SeriesPoint> {
        let frequency = frequency.into_base();
        if !(0. ..=self.highest).contains(&frequency) {
            return None;
        }
        let omega = TAU * frequency;
        let [fine, coarse] =
            [&self.fine, &self.coarse].map(|modes| modes.loop_impedance(omega, self.balanced));
        // The error is of second order in the cell size.
        let limit = |fine: f64, coarse: f64| fine + (fine - coarse) / 3.;
        let (resistance, inductance) = (limit(fine.0, coarse.0), limit(fine.1, coarse.1));
        (resistance.is_finite() && inductance.is_finite()).then(|| SeriesPoint {
            resistance: ResistancePerLength::from_base(resistance),
            inductance: MagneticPermeability::from_base(inductance),
        })
    }
}

/// Upper-triangle matrix of the mesh that joins each run of four equal cells, in the same scaling.
fn merged(n: usize, matrix: &[f64]) -> Vec<f64> {
    let m = n / 4;
    let mut coarse = vec![0.; m * m];
    for (r, row) in matrix.chunks_exact(n).enumerate() {
        let bi = r / 4;
        let coarse_row = &mut coarse[bi * m..];
        let mut diag_sum = row[r];
        for &v in &row[r + 1..((bi + 1) * 4).min(n)] {
            diag_sum += 2. * v;
        }
        coarse_row[bi] += 0.25 * diag_sum;
        for (bj, run) in row[(bi + 1) * 4..].chunks_exact(4).enumerate() {
            coarse_row[bi + 1 + bj] += 0.25 * run.iter().sum::<f64>();
        }
    }
    coarse
}

fn halves(vector: &[f64]) -> Vec<f64> {
    vector
        .chunks_exact(4)
        .map(|run| 0.5 * run.iter().sum::<f64>())
        .collect()
}

/// Decaying current patterns of one mesh.
#[derive(Clone, Debug)]
struct Modes(Vec<Mode>);

impl Modes {
    /// Diagonalize the scaled inductance matrix for the current of the signal and of the return.
    /// The conductors carry `sides` times the current of their modelled part.
    fn new(
        n: usize,
        mut matrix: Vec<f64>,
        groups: [Vec<f64>; 2],
        sides: f64,
    ) -> Result<Self, TraceError> {
        let modes = modes::spectrum_map(n, &mut matrix, groups, |decay, [s, r]| Mode {
            decay,
            weight: [sides * s * s, sides * s * r, sides * r * r],
        })
        .ok_or(TraceError::DynamicRange)?;
        let valid = |m: &Mode| positive(m.decay) && m.weight.iter().all(|w| w.is_finite());
        if modes.iter().all(valid) {
            Ok(Self(modes))
        } else {
            Err(TraceError::DynamicRange)
        }
    }

    /// Resistance and inductance of the loop per route length.
    ///
    /// Balanced returns have no voltage along them, and carry the currents that this needs.
    fn loop_impedance(&self, omega: f64, balanced: bool) -> (f64, f64) {
        // Real parts, and imaginary parts divided by −ω, which stay finite at zero frequency.
        let (mut conductance, mut lag) = ([0.; 3], [0.; 3]);
        for mode in &self.0 {
            let turn = omega * mode.decay;
            let share = 1. / (1. + turn * turn);
            for ((g, b), weight) in conductance.iter_mut().zip(&mut lag).zip(mode.weight) {
                *g += weight * share;
                *b += weight * share * mode.decay;
            }
        }
        let y = |k: usize| Complex64::new(conductance[k], -omega * lag[k]);
        if balanced {
            let size = conductance[0].powi(2) + (omega * lag[0]).powi(2);
            return (conductance[0] / size, lag[0] / size);
        }
        let sum = y(0) + y(1) * 2. + y(2);
        let impedance = sum / (y(0) * y(2) - y(1) * y(1));
        let inductance = if omega > 0. {
            impedance.im / omega
        } else {
            // Uniform current density: the lag weighted with the current of each group.
            let share = [1. / conductance[0], -1. / conductance[2]];
            lag[0] * share[0] * share[0]
                + 2. * lag[1] * share[0] * share[1]
                + lag[2] * share[1] * share[1]
        };
        (impedance.re, inductance)
    }
}
