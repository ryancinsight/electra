//! Triangulated mechanical assembly preview on the Iris/Metis render seam.

use std::fmt;

mod area;
mod parser;
pub mod projection;

#[cfg(test)]
mod tests;

/// One point in the source assembly, measured in millimetres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point3 {
    /// X coordinate in millimetres.
    pub x: f64,
    /// Y coordinate in millimetres.
    pub y: f64,
    /// Z coordinate in millimetres.
    pub z: f64,
}

/// One nondegenerate surface facet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Triangle {
    /// Triangle vertices in source order.
    pub vertices: [Point3; 3],
}

/// Named facets belonging to one assembly body.
#[derive(Debug, Clone, PartialEq)]
pub struct MeshBody {
    /// Stable STEP assembly body name.
    pub name: String,
    /// Surface facets for this body.
    pub triangles: Vec<Triangle>,
}

/// A millimetre-space triangle mesh grouped by assembly body.
#[derive(Debug, Clone, PartialEq)]
pub struct FacetMesh {
    /// Bodies in source order.
    pub bodies: Vec<MeshBody>,
}

impl FacetMesh {
    /// Parses the line-oriented Electra facet exchange format.
    ///
    /// The header is `mesh mm 1`. A body starts with `body NAME`, contains
    /// one or more `tri` records with nine finite coordinates, and ends with
    /// `end`. Blank lines and full-line `#` comments are ignored.
    ///
    /// # Errors
    ///
    /// Returns a line-addressed error for malformed, duplicate, empty, or
    /// degenerate body data.
    pub fn parse(source: &str) -> Result<Self, MeshError> {
        parser::parse(source)
    }

    /// Total number of surface facets across all bodies.
    #[must_use]
    pub fn triangle_count(&self) -> usize {
        self.bodies.iter().map(|body| body.triangles.len()).sum()
    }
}

fn is_copper(name: &str) -> bool {
    name.get(..7)
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case("copper_"))
}

/// A malformed facet exchange record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MeshError {
    line: usize,
    message: &'static str,
}

impl MeshError {
    pub(crate) const fn new(line: usize, message: &'static str) -> Self {
        Self { line, message }
    }

    /// One-based source line, or zero for a missing whole-file requirement.
    #[must_use]
    pub const fn line(&self) -> usize {
        self.line
    }
}

impl fmt::Display for MeshError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.line == 0 {
            formatter.write_str(self.message)
        } else {
            write!(formatter, "line {}: {}", self.line, self.message)
        }
    }
}

impl std::error::Error for MeshError {}

/// Failure to produce a mechanical preview.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RenderError {
    /// No facets were supplied.
    EmptyMesh,
    /// A body name or geometry value changed after validation.
    InvalidMesh,
}

impl fmt::Display for RenderError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::EmptyMesh => "mechanical mesh contains no facets",
            Self::InvalidMesh => "mechanical mesh contains invalid geometry",
        })
    }
}

impl std::error::Error for RenderError {}
