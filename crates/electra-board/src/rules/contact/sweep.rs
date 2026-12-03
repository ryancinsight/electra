use super::{Conductor, Nm, Point};

/// Inclusive copper extents in doubled nanometres preserve half-nanometre radii.
#[derive(Clone, Copy)]
pub(super) struct Span {
    low: i128,
    high: i128,
}

impl Span {
    fn project(item: &Conductor, axis: impl Fn(Point) -> Nm) -> Self {
        let [a, b] = item.axis.map(axis);
        let width = i128::from(item.width.0);
        Self {
            low: 2 * i128::from(a.0.min(b.0)) - width,
            high: 2 * i128::from(a.0.max(b.0)) + width,
        }
    }

    fn x(item: &Conductor) -> Self {
        Self::project(item, |p| p.x)
    }

    pub(super) fn y(item: &Conductor) -> Self {
        Self::project(item, |p| p.y)
    }

    pub(super) fn expand(self, clearance: Nm) -> Self {
        let margin = 2 * i128::from(clearance.0);
        Self {
            low: self.low - margin,
            high: self.high + margin,
        }
    }

    pub(super) fn overlaps(self, other: Self) -> bool {
        self.low <= other.high && other.low <= self.high
    }
}

pub(super) struct Sweep<'a> {
    items: &'a [Conductor],
    clearance: Nm,
    order: Vec<usize>,
    cursor: usize,
    active_len: usize,
}

impl<'a> Sweep<'a> {
    pub(super) fn new(items: &'a [Conductor], clearance: Nm) -> Self {
        let mut order: Vec<_> = (0..items.len()).collect();
        order.sort_unstable_by_key(|&i| (Span::x(&items[i]).low, i));
        Self {
            items,
            clearance,
            order,
            cursor: 0,
            active_len: 0,
        }
    }

    pub(super) fn next(&mut self) -> Option<(usize, &[usize])> {
        let &index = self.order.get(self.cursor)?;
        let left = Span::x(&self.items[index]).expand(self.clearance).low;
        let active = &mut self.order[..self.active_len];
        let mut kept = 0;
        for read in 0..active.len() {
            let previous = active[read];
            if Span::x(&self.items[previous]).high >= left {
                active[kept] = previous;
                kept += 1;
            }
        }

        // Every active index is already consumed, so this prefix can share the sorted storage.
        // Compact in order to preserve the public finding sequence, including ties.
        self.order[kept] = index;
        self.active_len = kept + 1;
        self.cursor += 1;
        Some((index, &self.order[..kept]))
    }
}
