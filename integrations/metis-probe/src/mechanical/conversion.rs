//! Representation-bound conversions used by the rasterizer.

#![expect(
    clippy::as_conversions,
    clippy::cast_possible_truncation,
    reason = "raster coordinates require saturating float conversion"
)]

/// Converts a finite coordinate already clamped to the `i32` range.
pub(super) fn pixel(value: f64) -> i32 {
    value as i32
}
