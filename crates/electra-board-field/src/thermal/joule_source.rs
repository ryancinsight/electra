//! Joule-heating volumetric source term from routed tracks.

use crate::ampacity::CopperWeight;
use aequitas::systems::si::quantities::{ElectricCurrent, Length, VolumetricPowerDensity};
use electra_ac::conductor::Resistivity;
use electra_board::board::{Board, NetId};
use electra_board::geom::GridSpec;

use crate::ampacity::track_resistance;

/// Volumetric Joule-heating source `q` (`W/m³`) from routed tracks: each track dissipates `I²R`
/// over its two endpoint grid cells.
#[must_use]
pub fn joule_source(
    spec: GridSpec,
    board: &Board<GridSpec>,
    current: impl Fn(NetId) -> ElectricCurrent,
    copper: CopperWeight,
    resistivity: Resistivity,
    thickness: Length,
) -> Vec<VolumetricPowerDensity> {
    if spec.nx == 0 || spec.ny == 0 || spec.pitch.0 <= 0 {
        return Vec::new();
    }
    let mut q = vec![0.0_f64; spec.nx * spec.ny];
    let cell_area = spec.pitch.length().into_base().powi(2);
    let vol = cell_area * thickness.into_base();
    if !(vol.is_finite() && vol > 0.0) {
        return q
            .into_iter()
            .map(VolumetricPowerDensity::from_base)
            .collect();
    }

    for t in &board.tracks {
        let i = current(t.net).into_base();
        if !(i.is_finite() && i != 0.0) {
            continue;
        }
        let len = t.start.euclid(t.end);
        if len.into_base() <= 0.0 {
            continue;
        }
        let r = track_resistance(len, t.width.length(), copper, resistivity).into_base();
        let power = i * i * r;
        if !(power.is_finite() && power > 0.0) {
            continue;
        }
        let half_q = (power / 2.0) / vol;
        for end in [t.start, t.end] {
            let (ix, iy) = spec.cell_of(end);
            q[iy * spec.nx + ix] += half_q;
        }
    }

    q.into_iter()
        .map(VolumetricPowerDensity::from_base)
        .collect()
}
