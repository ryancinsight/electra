//! Manufacturing-package format parsing.
mod error;
mod gerber;
mod snapshot;

pub use error::FabricationError;
pub use gerber::{GerberSummary, inspect_gerber};
pub use snapshot::{BoardSnapshot, Component, CopperFeature, Hole, Pad, Plating, Side};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Point {
    x_nm: i64,
    y_nm: i64,
}

impl Point {
    const fn new(x_nm: i64, y_nm: i64) -> Self {
        Self { x_nm, y_nm }
    }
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
}

fn invalid(artifact: impl Into<String>, reason: impl Into<String>) -> FabricationError {
    FabricationError::Invalid {
        artifact: artifact.into(),
        reason: reason.into(),
    }
}
