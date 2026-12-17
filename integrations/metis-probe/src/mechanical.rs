//! Triangulated mechanical assembly preview on the Iris/Metis render seam.

use std::{
    fmt, io,
    ops::{Add, Mul, Sub},
    path::Path,
};

use aequitas::systems::si::units::Millimeter;
use electra_ac::Length;
use metis_platform::Framebuffer;

mod annotation;
mod area;
mod conversion;
mod output;
mod parser;
pub mod projection;
mod render;

#[cfg(test)]
mod tests;

/// One assembly coordinate stored in millimetres, the facet-file unit.
///
/// Projection kernels read [`Millimetre::millimetres`](Self::millimetres) and
/// do not rescale each vertex. [`Millimetre::length`](Self::length) is the
/// conversion into metres.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Millimetre(f64);

impl Millimetre {
    /// A coordinate that is already expressed in millimetres.
    #[inline]
    #[must_use]
    pub const fn from_millimetres(millimetres: f64) -> Self {
        Self(millimetres)
    }

    /// The stored millimetre count, unchanged from the facet file.
    #[inline]
    #[must_use]
    pub const fn millimetres(self) -> f64 {
        self.0
    }

    /// This coordinate as an SI length.
    #[inline]
    #[must_use]
    pub fn length(self) -> Length {
        Length::from_unit::<Millimeter>(self.0)
    }

    /// Whether the stored value is finite.
    #[inline]
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.0.is_finite()
    }

    /// The smaller coordinate. `NaN` follows `f64::min`.
    #[inline]
    #[must_use]
    pub fn min(self, other: Self) -> Self {
        Self(self.0.min(other.0))
    }

    /// The larger coordinate. `NaN` follows `f64::max`.
    #[inline]
    #[must_use]
    pub fn max(self, other: Self) -> Self {
        Self(self.0.max(other.0))
    }
}

impl Add for Millimetre {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}

impl Sub for Millimetre {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl Mul<f64> for Millimetre {
    type Output = Self;
    #[inline]
    fn mul(self, rhs: f64) -> Self {
        Self(self.0 * rhs)
    }
}

impl fmt::Display for Millimetre {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, formatter)
    }
}

/// One point in the source assembly, measured in millimetres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point3 {
    /// X coordinate in millimetres.
    pub x: Millimetre,
    /// Y coordinate in millimetres.
    pub y: Millimetre,
    /// Z coordinate in millimetres.
    pub z: Millimetre,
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

    /// Reads and parses a facet mesh.
    ///
    /// # Errors
    ///
    /// Returns an I/O error or a line-addressed mesh error.
    pub fn read(path: &Path) -> Result<Self, MeshReadError> {
        let source = std::fs::read_to_string(path).map_err(MeshReadError::Io)?;
        Self::parse(&source).map_err(MeshReadError::Mesh)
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

/// Failure while loading a facet mesh from disk.
#[derive(Debug)]
pub enum MeshReadError {
    /// File-system read failure.
    Io(io::Error),
    /// Facet schema or geometry failure.
    Mesh(MeshError),
}

impl fmt::Display for MeshReadError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(formatter, "cannot read facet mesh: {error}"),
            Self::Mesh(error) => write!(formatter, "invalid facet mesh: {error}"),
        }
    }
}

impl std::error::Error for MeshReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Mesh(error) => Some(error),
        }
    }
}

/// Summary of geometry projected into the preview.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PreviewStats {
    /// Number of bodies presented.
    pub bodies: usize,
    /// Number of triangulated facets presented.
    pub triangles: usize,
    /// Assembly extent along X.
    pub width: Length,
    /// Assembly extent along Y.
    pub height: Length,
    /// Assembly extent along Z.
    pub depth: Length,
    /// Pixels whose depth buffer accepted a mesh fragment.
    pub mesh_pixels: usize,
}

/// One completed preview borrowing the renderer-owned Metis framebuffer.
pub struct MechanicalFrame<'frame> {
    framebuffer: &'frame Framebuffer,
    stats: PreviewStats,
}

impl<'frame> MechanicalFrame<'frame> {
    /// Rendered Metis framebuffer.
    #[must_use]
    pub const fn framebuffer(&self) -> &'frame Framebuffer {
        self.framebuffer
    }

    /// Projection and coverage measurements for this frame.
    #[must_use]
    pub const fn stats(&self) -> PreviewStats {
        self.stats
    }

    /// Writes the framebuffer as a binary RGB PPM image.
    ///
    /// # Errors
    ///
    /// Returns the underlying file creation, write, or flush error.
    pub fn write_ppm(&self, path: &Path) -> io::Result<()> {
        output::write_ppm(self.framebuffer, path)
    }
}

/// Bounded software renderer for dimensioned top and oblique views.
pub struct MechanicalRenderer {
    framebuffer: Framebuffer,
    depth: Vec<f64>,
}

impl MechanicalRenderer {
    /// Standard inspectable preview width in pixels.
    pub const WIDTH: u32 = 1400;
    /// Standard inspectable preview height in pixels.
    pub const HEIGHT: u32 = 820;

    /// Allocates the standard Metis framebuffer and its depth buffer.
    ///
    /// # Errors
    ///
    /// Returns the Metis bounded-allocation error if the frame cannot be
    /// allocated.
    pub fn new() -> Result<Self, metis_core::error::MetisError> {
        let framebuffer = Framebuffer::new(Self::WIDTH, Self::HEIGHT)?;
        let depth = vec![f64::NEG_INFINITY; framebuffer.pixels().len()];
        Ok(Self { framebuffer, depth })
    }
}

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
