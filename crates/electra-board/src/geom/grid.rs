//! Discrete integer-nanometre routing grid lattice.

use std::fmt;

use super::{Nm, Point};

/// Error returned when constructing an invalid or empty [`GridSpec`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GridError {
    /// Grid pitch was non-positive, layer count was zero, or an axis collapsed to zero cells.
    EmptyGrid,
}

impl fmt::Display for GridError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GridError::EmptyGrid => {
                write!(
                    f,
                    "routing grid must have positive pitch, layers, and extent"
                )
            }
        }
    }
}

impl std::error::Error for GridError {}

/// The discrete routing grid: a uniform lattice of square cells stacked over `nlayers` copper
/// layers. It is the shared vocabulary mapping exact [`Point`]s to flat node indices, used by
/// both the routing grid and the cost field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GridSpec {
    /// Number of cells along X.
    pub nx: usize,
    /// Number of cells along Y.
    pub ny: usize,
    /// Number of copper layers.
    pub nlayers: usize,
    /// Cell pitch (cell side length).
    pub pitch: Nm,
    /// Board-space coordinate of cell `(0, 0)`'s centre.
    pub origin: Point,
}

impl GridSpec {
    /// Build a grid spec covering `[0, width] x [0, height]` with the given pitch and layer count.
    ///
    /// # Errors
    ///
    /// Returns [`GridError::EmptyGrid`] when `width < 0`, `height < 0`, `pitch <= 0`,
    /// `nlayers == 0`, or the computed cell count overflows.
    pub fn cover(width: Nm, height: Nm, pitch: Nm, nlayers: usize) -> Result<Self, GridError> {
        if width.0 < 0 || height.0 < 0 || pitch.0 <= 0 || nlayers == 0 {
            return Err(GridError::EmptyGrid);
        }
        let steps = |extent: i64| -> Option<usize> {
            let q = (i128::from(extent) + i128::from(pitch.0) - 1) / i128::from(pitch.0);
            let count = usize::try_from(q).ok()?.checked_add(1)?;
            i64::try_from(count).ok()?;
            Some(count)
        };
        let (Some(nx), Some(ny)) = (steps(width.0), steps(height.0)) else {
            return Err(GridError::EmptyGrid);
        };
        if nx
            .checked_mul(ny)
            .and_then(|n| n.checked_mul(nlayers))
            .is_none()
        {
            return Err(GridError::EmptyGrid);
        }
        Ok(GridSpec {
            nx,
            ny,
            nlayers,
            pitch,
            origin: Point::new(Nm(0), Nm(0)),
        })
    }

    /// Total number of grid nodes (`nx * ny * nlayers`).
    #[must_use]
    pub fn len(&self) -> usize {
        self.nx * self.ny * self.nlayers
    }

    /// Whether the grid has no nodes.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Nearest in-plane cell `(ix, iy)` to a board point, clamped to grid bounds.
    ///
    /// Returns `(0, 0)` on degenerate grids (`nx == 0`, `ny == 0`, or non-positive `pitch`).
    #[inline]
    #[must_use]
    pub fn cell_of(&self, p: Point) -> (usize, usize) {
        if self.nx == 0 || self.ny == 0 || self.pitch.0 <= 0 {
            return (0, 0);
        }
        let rel_x = (p.x - self.origin.x).0;
        let rel_y = (p.y - self.origin.y).0;
        let ix = ((rel_x + self.pitch.0 / 2) / self.pitch.0).clamp(0, self.nx as i64 - 1);
        let iy = ((rel_y + self.pitch.0 / 2) / self.pitch.0).clamp(0, self.ny as i64 - 1);
        (ix as usize, iy as usize)
    }

    /// Board-space centre of a cell.
    #[inline]
    #[must_use]
    pub fn point_of(&self, ix: usize, iy: usize) -> Point {
        Point::new(
            self.origin.x + Nm(self.pitch.0 * ix as i64),
            self.origin.y + Nm(self.pitch.0 * iy as i64),
        )
    }

    /// Flatten `(ix, iy, layer)` to a node index. Layout is layer-major so that all nodes of a
    /// layer are contiguous (cache-friendly plane sweeps).
    #[inline]
    #[must_use]
    pub fn node_index(&self, ix: usize, iy: usize, layer: usize) -> usize {
        (layer * self.ny + iy) * self.nx + ix
    }

    /// In-plane cells `(ix, iy)` whose centre lies within the axis-aligned rectangle centred at
    /// `center` with half-extents `(half_w, half_h)`. Used to inflate a pad into a clearance halo.
    #[must_use]
    pub fn cells_in_rect(&self, center: Point, half_w: Nm, half_h: Nm) -> Vec<(usize, usize)> {
        if self.nx == 0
            || self.ny == 0
            || self.nlayers == 0
            || self.pitch.0 <= 0
            || half_w.0 < 0
            || half_h.0 < 0
        {
            return Vec::new();
        }
        let lo = self.cell_of(Point::new(center.x - half_w, center.y - half_h));
        let hi = self.cell_of(Point::new(center.x + half_w, center.y + half_h));
        let mut out = Vec::new();
        for iy in lo.1..=hi.1 {
            for ix in lo.0..=hi.0 {
                let p = self.point_of(ix, iy);
                if (p.x - center.x).abs() <= half_w && (p.y - center.y).abs() <= half_h {
                    out.push((ix, iy));
                }
            }
        }
        out
    }

    /// Inverse of [`GridSpec::node_index`].
    #[inline]
    #[must_use]
    pub fn node_coords(&self, node: usize) -> (usize, usize, usize) {
        let layer = node / (self.nx * self.ny);
        let rem = node % (self.nx * self.ny);
        (rem % self.nx, rem / self.nx, layer)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cover_rejects_invalid_inputs() {
        assert_eq!(
            GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm(0), 2),
            Err(GridError::EmptyGrid)
        );
        assert_eq!(
            GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(10.0), Nm::from_mm(0.5), 0),
            Err(GridError::EmptyGrid)
        );
    }

    #[test]
    fn cell_index_roundtrip() {
        let g = GridSpec::cover(Nm::from_mm(10.0), Nm::from_mm(5.0), Nm::from_mm(0.5), 4).unwrap();
        for layer in 0..g.nlayers {
            for iy in 0..g.ny {
                for ix in 0..g.nx {
                    let n = g.node_index(ix, iy, layer);
                    assert_eq!(g.node_coords(n), (ix, iy, layer));
                    assert_eq!(g.cell_of(g.point_of(ix, iy)), (ix, iy));
                }
            }
        }
        assert_eq!(g.len(), g.nx * g.ny * g.nlayers);
    }

    #[test]
    fn cell_of_clamps_out_of_bounds() {
        let g = GridSpec::cover(Nm::from_mm(2.0), Nm::from_mm(2.0), Nm::from_mm(1.0), 1).unwrap();
        let far = Point::new(Nm::from_mm(99.0), Nm::from_mm(-99.0));
        let (ix, iy) = g.cell_of(far);
        assert!(ix < g.nx && iy < g.ny);
        assert_eq!((ix, iy), (g.nx - 1, 0));
    }
}
