//! Filaments graded towards the surfaces where the current gathers.
use super::{kernel::Cell, positive};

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

/// Divide `[0, end]`. A cell at distance `r` from a listed point spans about `size + growth r`,
/// there are two cells at least,
/// and none is smaller than a millionth of the interval.
pub(super) fn divide(end: f64, growth: f64, points: &[(f64, f64)]) -> Vec<f64> {
    let size = |x: f64| {
        let local = |&(at, size): &(f64, f64)| size + growth * (x - at).abs();
        points
            .iter()
            .map(local)
            .fold(0.5 * end, f64::min)
            .max(1e-6 * end)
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

/// Size of a joined cell at a surface, in skin depths.
const SURFACE: f64 = 0.8;

/// Growth of a joined cell for each unit of distance from the surface.
const GROWTH: f64 = 0.8;

/// Cells of the right half of one rectangle. `skin` is the least depth to resolve.
///
/// Each run of four equal cells makes up one joined cell of twice the size.
pub(super) fn half_cells(rects: &[Rect], index: usize, skin: f64) -> Vec<Cell> {
    let rect = rects[index];
    let surface = SURFACE * skin;
    let mut across = vec![(0.5 * rect.width, surface)];
    for facing in rects {
        if let Some(gap) = rect.gap(facing) {
            across.push((0.5 * facing.width, 0.25 * gap));
        }
    }
    let columns = divide(0.5 * rect.width, GROWTH, &across);
    let rows = divide(
        rect.thickness,
        GROWTH,
        &[(0., surface), (rect.thickness, surface)],
    );
    let mut cells = Vec::with_capacity(4 * (columns.len() - 1) * (rows.len() - 1));
    for y in rows.windows(2) {
        for x in columns.windows(2) {
            let centre = [0.5 * (x[0] + x[1]), rect.bottom + 0.5 * (y[0] + y[1])];
            let half = [0.25 * (x[1] - x[0]), 0.25 * (y[1] - y[0])];
            for [right, up] in [[-1., -1.], [1., -1.], [-1., 1.], [1., 1.]] {
                cells.push(Cell {
                    centre: [centre[0] + right * half[0], centre[1] + up * half[1]],
                    half,
                });
            }
        }
    }
    cells
}
