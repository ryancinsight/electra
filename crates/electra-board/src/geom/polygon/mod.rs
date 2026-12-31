//! Closed polygon edges and strict even-odd containment.

mod containment;
mod edges;
mod intersection;

pub use containment::{point_in_polygon, segment_in_polygon};
pub use edges::distance_to_polygon_boundary;
pub(crate) use intersection::{Bounds, meets};
