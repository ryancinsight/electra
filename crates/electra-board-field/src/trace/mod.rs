//! Series impedance of a track with its return copper, from direct current to the skin limit.
//!
//! The current distribution follows from the volume integral equation of a uniform route:
//! `ρ J + jω A = E` in every conductor, with the logarithmic vector potential of all of the
//! current. Skin effect, proximity effect and the spreading of the return current in a finite
//! plane are therefore one solution, without an assumed current profile.
mod kernel;
mod mesh;
mod modes;
mod shunt;

use crate::rail::Resistivity;
use electra_ac::{Complex64, ElectricalImpedance, Frequency, Length, MagneticPermeability};
use kernel::coupling;
use mesh::{Rect, half_cells};
pub use shunt::ShuntSection;
use std::f64::consts::{PI, TAU};

/// Filaments in half of a cross section. This many need 32 MB while the model is set up.
const MOST_CELLS: usize = 2_000;

/// Vacuum permeability in H/m.
const MU: f64 = *aequitas::systems::si::constants::VACUUM_PERMEABILITY.as_base();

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
            width: self.width.into_base(),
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
/// patterns, all of which decay, so the model is passive and has no poles to fit.
///
/// ```
/// use electra_ac::{Frequency, Length};
/// use electra_board_field::{copper::Material, trace::{Bar, SeriesLoop}};
///
/// let bar = |bottom, width| Bar {
///     bottom: Length::from_base(bottom),
///     width: Length::from_base(width),
///     thickness: Length::from_base(35e-6),
/// };
/// // A 0.5 mm track 0.2 mm above a 10 mm wide plane.
/// let (track, plane) = (bar(235e-6, 0.5e-3), bar(0., 10e-3));
/// let (rho, _) = Material::ANNEALED_COPPER.at(electra_ac::ThermodynamicTemperature::from_base(293.15)).unwrap();
/// let route = SeriesLoop::new(track, &[plane], rho, Frequency::from_base(10e6))?;
/// let direct = route.at(Frequency::default()).unwrap().resistance;
/// let pulsed = route.at(Frequency::from_base(2e6)).unwrap().resistance;
/// assert!(pulsed.into_base() > 1.3 * direct.into_base());
/// # Ok::<(), electra_board_field::trace::TraceError>(())
/// ```
#[derive(Clone, Debug)]
pub struct SeriesLoop {
    modes: Vec<Mode>,
    highest: f64,
}

impl SeriesLoop {
    /// Solve the cross section. The return bars are joined at both ends of the route.
    /// `highest` is the largest frequency that the current distribution must resolve.
    pub fn new(
        signal: Bar,
        returns: &[Bar],
        resistivity: Resistivity,
        highest: Frequency,
    ) -> Result<Self, TraceError> {
        let (rho, highest) = (resistivity.into_base(), highest.into_base());
        let rects: Vec<_> = std::iter::once(&signal)
            .chain(returns)
            .map(Bar::rect)
            .collect();
        if returns.is_empty()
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
        let signal_cells = half_cells(&rects, 0, skin);
        let split = signal_cells.len();
        let mut cells = signal_cells;
        for index in 1..rects.len() {
            cells.extend(half_cells(&rects, index, skin));
        }
        if cells.len() > MOST_CELLS {
            return Err(TraceError::Resolution);
        }
        // A loop carries no net current, so the reference distance cancels. One beyond the
        // cross section keeps the inductance matrix positive definite.
        let span = |f: fn(&Rect) -> f64| rects.iter().map(f).fold(f64::MIN, f64::max);
        let height = span(Rect::top) + span(|r| -r.bottom);
        let reference = (2. * span(|r| r.width).hypot(height)).ln();
        let conductance: Vec<_> = cells.iter().map(|c| (c.area() / rho).sqrt()).collect();
        let n = cells.len();
        let mut matrix = vec![0.; n * n];
        for i in 0..n {
            for j in 0..=i {
                let direct = coupling(&cells[i], &cells[j]);
                let mirrored = coupling(&cells[i], &cells[j].mirrored());
                let value = MU / TAU * (2. * reference - direct - mirrored);
                let value = value * conductance[i] * conductance[j];
                matrix[i * n + j] = value;
                matrix[j * n + i] = value;
            }
        }
        let part = |signal: bool| {
            let own = |(i, &g): (usize, &f64)| if (i < split) == signal { g } else { 0. };
            conductance.iter().enumerate().map(own).collect::<Vec<_>>()
        };
        let modes: Vec<_> = modes::spectrum(n, &mut matrix, [part(true), part(false)])
            .ok_or(TraceError::DynamicRange)?
            .into_iter()
            // The left half carries the same current as the right half.
            .map(|(decay, [s, r])| Mode {
                decay,
                weight: [2. * s * s, 2. * s * r, 2. * r * r],
            })
            .collect();
        if !modes
            .iter()
            .all(|m| positive(m.decay) && m.weight.iter().all(|w| w.is_finite()))
        {
            return Err(TraceError::DynamicRange);
        }
        Ok(Self { modes, highest })
    }

    /// Impedance at zero or any frequency up to the highest one resolved.
    pub fn at(&self, frequency: Frequency) -> Option<SeriesPoint> {
        let frequency = frequency.into_base();
        if !(0. ..=self.highest).contains(&frequency) {
            return None;
        }
        let omega = TAU * frequency;
        // Real parts, and imaginary parts divided by −ω, which stay finite at zero frequency.
        let (mut conductance, mut lag) = ([0.; 3], [0.; 3]);
        for mode in &self.modes {
            let turn = omega * mode.decay;
            let share = 1. / (1. + turn * turn);
            for ((g, b), weight) in conductance.iter_mut().zip(&mut lag).zip(mode.weight) {
                *g += weight * share;
                *b += weight * share * mode.decay;
            }
        }
        let y = |k: usize| Complex64::new(conductance[k], -omega * lag[k]);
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
        (impedance.re.is_finite() && inductance.is_finite()).then(|| SeriesPoint {
            resistance: ResistancePerLength::from_base(impedance.re),
            inductance: MagneticPermeability::from_base(inductance),
        })
    }
}
