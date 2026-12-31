//! Board mechanical features (fiducials and mounting holes) and their copper keepouts.

use aequitas::systems::si::{quantities::Length, units::Millimeter};

use super::{Nm, Point};

/// Kind of board mechanical feature (drives its emitted footprint and copper keepout radius).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MechKind {
    /// Pick-and-place vision target (small SMD copper dot, soldermask opening).
    Fiducial,
    /// Non-plated mounting hole (3.2 mm drill) for screw fixing.
    MountingHole,
}

/// A board mechanical feature at exact nanometre board coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MechFeature {
    /// Feature centre in exact nanometre board coordinates.
    pub pos: Point,
    /// Feature kind.
    pub kind: MechKind,
}

impl MechFeature {
    /// Copper-keepout radius the router must hold clear around the feature: the fiducial pad
    /// plus clearance (`1.5 mm`), or the mounting-hole barrel plus a washer-class annulus
    /// (`2.8 mm`).
    #[must_use]
    pub fn keepout(&self) -> Length {
        match self.kind {
            MechKind::Fiducial => Length::from_unit::<Millimeter>(1.5),
            MechKind::MountingHole => Length::from_unit::<Millimeter>(2.8),
        }
    }
}

/// The board's mechanical features (3 fiducials in an L for unambiguous orientation + 4 corner
/// mounting holes), positioned relative to the board size `(width, height)` so they scale with
/// the board.
#[must_use]
pub fn mechanical_features(width: Nm, height: Nm) -> Vec<MechFeature> {
    let w_mm = width.to_mm();
    let h_mm = height.to_mm();
    let min_dim = w_mm.min(h_mm);
    if min_dim <= 0.0 {
        return Vec::new();
    }
    let mi = (min_dim * 0.09).clamp(3.0, 8.0).min(min_dim * 0.2);
    let fi = (mi + 3.0).min(min_dim * 0.35);
    let f = |x_mm: f64, y_mm: f64, kind| MechFeature {
        pos: Point::new(Nm::from_mm(x_mm), Nm::from_mm(y_mm)),
        kind,
    };
    vec![
        f(mi, mi, MechKind::MountingHole),
        f(w_mm - mi, mi, MechKind::MountingHole),
        f(mi, h_mm - mi, MechKind::MountingHole),
        f(w_mm - mi, h_mm - mi, MechKind::MountingHole),
        f(fi, fi, MechKind::Fiducial),
        f(w_mm - fi, fi, MechKind::Fiducial),
        f(fi, h_mm - fi, MechKind::Fiducial),
    ]
}
