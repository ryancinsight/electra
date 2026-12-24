//! Filaments graded towards the surfaces where the current gathers.
use super::{kernel::Cell, positive};

/// Growth of the cell size per unit of distance from a surface.
const GROWTH: f64 = 0.4;

/// A rectangle centred on the vertical axis, in metres.
#[derive(Clone, Copy)]
pub(super) struct Rect {
    pub(super) bottom: f64,
    pub(super) width: f64,
    pub(super) thickness: f64,
}

impl Rect {
    pub(super) fn is_valid(&self) -> bool {
        self.bottom.is_finite() && positive(self.width) && positive(self.thickness)
    }

    pub(super) fn top(&self) -> f64 {
        self.bottom + self.thickness
    }

    /// Clear height between two rectangles. `None` if they share a height, or touch up to the
    /// rounding of their coordinates.
    pub(super) fn gap(&self, other: &Self) -> Option<f64> {
        let gap = (other.bottom - self.top()).max(self.bottom - other.top());
        let scale = self.top().abs() + other.top().abs() + self.thickness + other.thickness;
        (gap > 1e-9 * scale).then_some(gap)
    }
}

/// Divide `[0, end]`. A cell at distance `r` from a listed point spans about `size + GROWTH r`,
/// and no cell is smaller than a millionth of the interval.
pub(super) fn divide(end: f64, points: &[(f64, f64)]) -> Vec<f64> {
    let size = |x: f64| {
        let local = |&(at, size): &(f64, f64)| size + GROWTH * (x - at).abs();
        points.iter().map(local).fold(end, f64::min).max(1e-6 * end)
    };
    let mut faces = vec![0.];
    let mut x = 0.;
    while x < end {
        // The size at the middle of the cell treats both directions alike.
        x += size(x + 0.5 * size(x));
        faces.push(x);
    }
    for face in &mut faces {
        *face *= end / x;
    }
    faces
}

/// Cells of the right half of one rectangle. `skin` is the least depth to resolve.
pub(super) fn half_cells(rects: &[Rect], index: usize, skin: f64) -> Vec<Cell> {
    let rect = rects[index];
    let surface = 0.3 * skin;
    let mut across = vec![(0.5 * rect.width, surface)];
    for facing in rects {
        if let Some(gap) = rect.gap(facing) {
            across.push((0.5 * facing.width, 0.25 * gap));
        }
    }
    let columns = divide(0.5 * rect.width, &across);
    let rows = divide(rect.thickness, &[(0., surface), (rect.thickness, surface)]);
    let mut cells = Vec::with_capacity((columns.len() - 1) * (rows.len() - 1));
    for y in rows.windows(2) {
        for x in columns.windows(2) {
            cells.push(Cell {
                centre: [0.5 * (x[0] + x[1]), rect.bottom + 0.5 * (y[0] + y[1])],
                half: [0.5 * (x[1] - x[0]), 0.5 * (y[1] - y[0])],
            });
        }
    }
    cells
}
