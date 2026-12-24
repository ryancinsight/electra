//! Manufacturing-package export and independent KiCad output readback.
mod assembly;
mod error;
mod excellon;
mod export;
mod gerber;
mod nearby;
mod snapshot;
mod verify;

pub use assembly::{PlacementSummary, inspect_placement};
pub use error::FabricationError;
pub use excellon::{DrillSummary, inspect_excellon};
pub use export::export_package;
pub use gerber::{GerberSummary, inspect_gerber};
pub use snapshot::{BoardSnapshot, Component, CopperFeature, Hole, Pad, Plating, Side};
pub use verify::{PackageSummary, inspect_package, verify_package};

use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Point {
    x_nm: i64,
    y_nm: i64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Segment {
    start: Point,
    end: Point,
}

impl Segment {
    fn new(start: Point, end: Point) -> Self {
        if start <= end {
            Self { start, end }
        } else {
            Self {
                start: end,
                end: start,
            }
        }
    }

    fn near(self, other: Self, tick_nm: i64) -> bool {
        (self.start.near(other.start, tick_nm) && self.end.near(other.end, tick_nm))
            || (self.start.near(other.end, tick_nm) && self.end.near(other.start, tick_nm))
    }
}

impl Point {
    const fn new(x_nm: i64, y_nm: i64) -> Self {
        Self { x_nm, y_nm }
    }

    fn near(self, other: Self, tick_nm: i64) -> bool {
        self.x_nm.abs_diff(other.x_nm) <= tick_nm.unsigned_abs()
            && self.y_nm.abs_diff(other.y_nm) <= tick_nm.unsigned_abs()
    }
}

fn invalid(artifact: impl std::fmt::Display, reason: impl Into<String>) -> FabricationError {
    FabricationError::Invalid {
        artifact: artifact.to_string(),
        reason: reason.into(),
    }
}

fn read_text(path: &Path) -> Result<String, FabricationError> {
    std::fs::read_to_string(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })
}

fn decimal_scaled(text: &str, scale: i64, artifact: &str) -> Result<i64, FabricationError> {
    let (negative, unsigned) = text
        .strip_prefix('-')
        .map_or((false, text), |rest| (true, rest));
    let unsigned = unsigned.strip_prefix('+').unwrap_or(unsigned);
    let (whole, fraction) = unsigned.split_once('.').unwrap_or((unsigned, ""));
    if whole.is_empty()
        || !whole.bytes().all(|byte| byte.is_ascii_digit())
        || !fraction.bytes().all(|byte| byte.is_ascii_digit())
    {
        return Err(invalid(artifact, format!("invalid decimal `{text}`")));
    }
    let whole = whole
        .parse::<i64>()
        .map_err(|_| invalid(artifact, format!("decimal out of range `{text}`")))?;
    let digits = u32::try_from(fraction.len())
        .map_err(|_| invalid(artifact, "decimal precision is too large"))?;
    let divisor = 10_i64
        .checked_pow(digits)
        .ok_or_else(|| invalid(artifact, "decimal precision is too large"))?;
    let fraction = if fraction.is_empty() {
        0
    } else {
        fraction
            .parse::<i64>()
            .map_err(|_| invalid(artifact, format!("decimal out of range `{text}`")))?
    };
    let numerator = whole
        .checked_mul(divisor)
        .and_then(|value| value.checked_add(fraction))
        .and_then(|value| value.checked_mul(scale))
        .ok_or_else(|| invalid(artifact, format!("decimal out of range `{text}`")))?;
    if numerator % divisor != 0 {
        return Err(invalid(
            artifact,
            format!("`{text}` is below the one-nanometre representation"),
        ));
    }
    let value = numerator / divisor;
    Ok(if negative { -value } else { value })
}
