//! Negotiated-congestion routing (PathFinder) and routed copper measurements.
//!
//! # Module layout
//!
//! * `grid` — the 3D grid resource model (per-node capacity, occupancy, history).
//! * `search` — the A\* per-net grow-loop (state machine + cost-driven expansion).
//! * `search_guards` — diagonal-routing geometry guards (foreign-edge crossing, via-column
//!   clearance).
//! * `pathfinder` — the iterative PathFinder negotiation loop (`Router`, `RouteOutcome`).
//! * `tree` — Prim-style (power/ground) + chain-tip (signal/HV) `route_one` growth.
//! * `emission` — `apply_to_board` track/via emission + via-column shadow helpers.

use crate::{
    board::{LayerId, Track},
    geom::{Nm, Point, length_from_nm},
};
use aequitas::systems::si::quantities::Length;
use std::collections::BTreeMap;

pub mod diff_pair;
pub mod emission;
pub mod grid;
pub mod meander;
pub mod pathfinder;
pub mod search;
pub(crate) mod search_guards;
mod tree;

pub use diff_pair::{DiffPairError, DiffPairRouteSpec, RoutedDiffPair, route_diff_pair};
pub use grid::{Grid, NodeId};
pub use meander::{
    BendStyle, MeanderError, MeanderSide, MeanderSpec, SynthesizedMeander, polyline_length,
    synthesize_cpw_resonator, synthesize_meander, synthesize_meander_sided,
};
pub use pathfinder::{NetRoute, NetTerminals, PadObstacle, PathFinderParams, RouteOutcome, Router};

/// Midpoint of a track segment.
pub fn track_midpoint(track: &Track) -> Point {
    Point::new(
        Nm(((i128::from(track.start.x.0) + i128::from(track.end.x.0)) / 2) as i64),
        Nm(((i128::from(track.start.y.0) + i128::from(track.end.y.0)) / 2) as i64),
    )
}

/// Cumulative routed length per layer for a set of tracks.
pub fn diff_pair_layer_segment_lengths(
    tracks: &[&Track],
) -> BTreeMap<LayerId, (Length, Option<Point>)> {
    let mut lengths = BTreeMap::new();
    for track in tracks {
        let entry = lengths
            .entry(track.layer)
            .or_insert_with(|| (0.0, Some(track_midpoint(track))));
        entry.0 += track.start.euclid_nm(track.end);
    }
    lengths
        .into_iter()
        .map(|(layer, (nm, midpoint))| (layer, (length_from_nm(nm), midpoint)))
        .collect()
}
