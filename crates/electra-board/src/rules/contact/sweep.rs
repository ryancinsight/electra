use super::{Conductor, Index, Nm, Point};

// The checker validates every coordinate as i32. After doubling, any two endpoint
// projections are separated by at most this distance. Capping a width or an
// expansion at this distance preserves every overlap comparison.
const MAX_REACH: i64 = 2 * (i32::MAX as i64 - i32::MIN as i64);

/// Inclusive copper extents in doubled nanometres preserve half-nanometre radii.
#[derive(Clone, Copy)]
pub(super) struct Span {
    low: i64,
    high: i64,
}

impl Span {
    fn project(item: &Conductor, axis: impl Fn(Point) -> Nm) -> Self {
        let [a, b] = item.axis.map(axis);
        let width = item.width.0.min(MAX_REACH);
        Self {
            low: 2 * a.0.min(b.0) - width,
            high: 2 * a.0.max(b.0) + width,
        }
    }

    fn x(item: &Conductor) -> Self {
        Self::project(item, |p| p.x)
    }

    pub(super) fn y(item: &Conductor) -> Self {
        Self::project(item, |p| p.y)
    }

    pub(super) fn expand(self, clearance: Nm) -> Self {
        let margin = 2 * clearance.0.min(MAX_REACH / 2);
        Self {
            low: self.low - margin,
            high: self.high + margin,
        }
    }

    pub(super) fn overlaps(self, other: Self) -> bool {
        self.low <= other.high && other.low <= self.high
    }
}

pub(super) struct Sweep<'a, I> {
    items: &'a [Conductor],
    clearance: Nm,
    order: Vec<I>,
    cursor: usize,
    active_len: usize,
}

impl<'a, I: Index> Sweep<'a, I> {
    pub(super) fn new(items: &'a [Conductor], clearance: Nm, mut order: Vec<I>) -> Self {
        order.sort_unstable_by_key(|&i| {
            let item = &items[i.position()];
            // Offset the signed left edge into u64 without capping it. Sorting
            // must distinguish even the widest objects to preserve finding order.
            let x = item.axis[0].x.0.min(item.axis[1].x.0);
            let offset = 2 * (x - i32::MIN as i64) as u64;
            (offset + (i64::MAX - item.width.0) as u64, i)
        });
        Self {
            items,
            clearance,
            order,
            cursor: 0,
            active_len: 0,
        }
    }

    pub(super) fn next(&mut self) -> Option<I> {
        let index = *self.order.get(self.cursor)?;
        self.cursor += 1;
        Some(index)
    }

    pub(super) fn visit_active(&mut self, index: I, mut visit: impl FnMut(I, &Conductor)) {
        let left = Span::x(&self.items[index.position()])
            .expand(self.clearance)
            .low;
        let active = &mut self.order[..self.active_len];
        let mut kept = 0;
        for read in 0..active.len() {
            let previous = active[read];
            let item = &self.items[previous.position()];
            if Span::x(item).high >= left {
                active[kept] = previous;
                kept += 1;
                visit(previous, item);
            }
        }

        // Every active index is already consumed, so this prefix can share the sorted storage.
        // Compact in order to preserve the public finding sequence, including ties.
        self.order[kept] = index;
        self.active_len = kept + 1;
    }
}
