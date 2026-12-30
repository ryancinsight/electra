//! Design-for-manufacturing (DFM) post-processing passes over [`Board<S>`](crate::board::Board).
//!
//! These passes consolidate, clean up, reinforce, and balance routed copper in
//! integer nanometre coordinates without assuming a specific routing grid type:
//!
//! - [`merge_collinear`] folds abutting or overlapping axis-aligned segments on
//!   the same `(net, layer, width)`.
//! - [`split_track_body_junctions`] splits same-net, same-layer segments where
//!   another track endpoint meets the interior of the segment body.
//! - [`trim_dangling_stubs`] peels back floating degree-1 track ends that do not
//!   anchor to a same-net pad or via on the same layer.
//! - [`dedup_vias`] merges coincident same-net vias into a single resolved span.
//! - [`teardrops`] emits solid trapezoidal copper transitions at drilled vias
//!   and through-hole pads.
//! - [`plane_distribute_net`] replaces routed tracks/vias of a plane-backed net
//!   with stitching vias to the nearest poured layer.
//! - [`miter_right_angle_corners`] replaces 90° H+V junctions with 135°–45°–135°
//!   chamfered bends guarded against foreign pad clearance.
//! - [`widen_tracks`] fattens tracks toward a caller-supplied target width
//!   (such as an IPC-2221 ampacity requirement) without violating track, via,
//!   pad, or board-edge clearance.
//! - [`quietest_layer`] selects the copper layer carrying the least routed
//!   track length.
//! - [`ground_pour`] adds a thermal-relief copper zone over the inset board
//!   outline (inner layers) or the inflated convex hull of ground features
//!   (outer layers).

mod copper;
pub mod diagonal;
mod miter;
pub mod tracks;
mod vias;

use crate::board::{LayerId, NetId, Pad, Via, ViaKind};
use crate::geom::{Nm, Point};

pub use copper::{ground_pour, quietest_layer, widen_tracks};
pub use diagonal::{
    chamfer_diagonal_traps, resolve_diagonal_via_clearance,
    resolve_diagonal_via_clearance_with_obstacles,
};
pub use miter::miter_right_angle_corners;
pub use tracks::{
    PadEntryAnchor, merge_collinear, pad_entry_stubs, remove_orphan_copper,
    split_track_body_junctions, trim_dangling_stubs,
};
pub use vias::{dedup_vias, default_resolve_via, plane_distribute_net, teardrops};

/// Axis-aligned copper bounding box of the board outline in integer nanometres.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BoardBounds {
    /// Minimum `(x, y)` corner of the board outline.
    pub min: Point,
    /// Maximum `(x, y)` corner of the board outline.
    pub max: Point,
}

/// Conservative circular pad obstacle used by clearance-guarded DFM passes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PadObstacle {
    /// Pad centre in integer nanometres.
    pub pos: Point,
    /// Conservative copper radius (for example, half-diagonal of a rectangular pad).
    pub radius: Nm,
    /// Net assigned to the pad, or `None` for unconnected/mechanical pads.
    pub net: Option<NetId>,
}

/// Resolved via stack geometry produced by a caller-supplied via policy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedVia {
    /// Lower inclusive copper layer index.
    pub from: LayerId,
    /// Upper inclusive copper layer index.
    pub to: LayerId,
    /// Construction class (through, blind, buried, or micro).
    pub kind: ViaKind,
    /// Finished drill diameter.
    pub drill: Nm,
    /// Outer annular pad diameter.
    pub diameter: Nm,
}

/// Whether `pad` is accessible on `layer`.
///
/// Multi-layer pads treat their minimum-to-maximum layer span as inclusive so
/// both full layer lists and `[L0, L_last]` through-hole shorthand match.
pub(crate) fn pad_touches_layer(pad: &Pad, layer: LayerId) -> bool {
    match pad.layers.len() {
        0 => false,
        1 => pad.layers[0] == layer,
        _ => {
            let mut lo = u16::MAX;
            let mut hi = u16::MIN;
            for l in &pad.layers {
                lo = lo.min(l.0);
                hi = hi.max(l.0);
            }
            layer.0 >= lo && layer.0 <= hi
        }
    }
}

/// Whether `via`'s barrel spans `layer`.
pub(crate) fn via_touches_layer(via: &Via, layer: LayerId) -> bool {
    let lo = via.from.0.min(via.to.0);
    let hi = via.from.0.max(via.to.0);
    layer.0 >= lo && layer.0 <= hi
}
