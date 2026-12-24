use super::{Conductor, Index, Nm, Point};

// The checker validates every coordinate as i32. After doubling, any two endpoint
// projections are separated by at most this distance. Capping a width or an
// expansion at this distance preserves every overlap comparison.
const MAX_REACH: i64 = 2 * (i32::MAX as i64 - i32::MIN as i64);

/// Inclusive copper extents in doubled nanometres preserve half-nanometre radii.
#[derive(Clone, Copy)]
struct Span {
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

    fn y(item: &Conductor) -> Self {
        Self::project(item, |p| p.y)
    }

    fn expand(self, clearance: Nm) -> Self {
        let margin = 2 * clearance.0.min(MAX_REACH / 2);
        Self {
            low: self.low - margin,
            high: self.high + margin,
        }
    }

    fn overlaps(self, other: Self) -> bool {
        self.low <= other.high && other.low <= self.high
    }
}

/// An object the sweep line still meets, with the bounds that reject most pairs.
struct Active<I> {
    right: i64,
    y: Span,
    layers: [u16; 2],
    /// Position in the sweep order.
    rank: I,
}

/// Horizontal strips of the board, each with the active objects that reach into it.
///
/// A strip is at least as high as the mean object with its clearance, so an object
/// lies in about two strips and meets only neighbours above and below.
struct Strips<I> {
    origin: i64,
    /// Strip height as a power of two.
    shift: u32,
    active: Vec<Vec<Active<I>>>,
}

impl<I> Strips<I> {
    fn new(items: &[Conductor], clearance: Nm) -> Self {
        let (mut low, mut high, mut total) = (i64::MAX, i64::MIN, 0_i128);
        for item in items {
            let y = Span::y(item);
            let reach = y.expand(clearance);
            (low, high) = (low.min(y.low), high.max(y.high));
            total += i128::from(reach.high - reach.low);
        }
        if items.is_empty() {
            (low, high) = (0, 0);
        }
        // A quarter as many strips as objects keeps the empty ones cheap.
        let most = items.len() as i128 / 4 + 1;
        let mean = total / items.len().max(1) as i128;
        let height = mean.max(i128::from(high - low) / most) as u64 + 1;
        let shift = height.next_power_of_two().trailing_zeros();
        let count = ((high - low) >> shift) as usize + 1;
        Self {
            origin: low,
            shift,
            active: std::iter::repeat_with(Vec::new).take(count).collect(),
        }
    }

    fn across(&mut self, y: Span) -> &mut [Vec<Active<I>>] {
        let last = self.active.len() - 1;
        let strip = |v: i64| ((v - self.origin).max(0) >> self.shift).min(last as i64) as usize;
        let (first, last) = (strip(y.low), strip(y.high));
        &mut self.active[first..=last]
    }
}

pub(super) struct Sweep<'a, I> {
    items: &'a [Conductor],
    clearance: Nm,
    order: Vec<I>,
    cursor: usize,
    strips: Strips<I>,
    near: Vec<I>,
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
            strips: Strips::new(items, clearance),
            near: Vec::new(),
        }
    }

    /// Advance to the next object by left edge.
    pub(super) fn next(&mut self) -> Option<I> {
        let index = *self.order.get(self.cursor)?;
        self.cursor += 1;
        Some(index)
    }

    /// Visit the earlier objects on a common layer whose bounds lie within the clearance
    /// of the object just reached, in sweep order. Then make that object active.
    pub(super) fn visit_near(&mut self, index: I, mut visit: impl FnMut(I, &Conductor)) {
        let item = &self.items[index.position()];
        let left = Span::x(item).expand(self.clearance).low;
        let y = Span::y(item);
        let reach = y.expand(self.clearance);
        let layers = item.layers;
        for strip in self.strips.across(reach) {
            let mut at = 0;
            while let Some(other) = strip.get(at) {
                // Left edges only move right, so an object left behind stays behind.
                if other.right < left {
                    strip.swap_remove(at);
                    continue;
                }
                if layers[0] <= other.layers[1]
                    && other.layers[0] <= layers[1]
                    && reach.overlaps(other.y)
                {
                    self.near.push(other.rank);
                }
                at += 1;
            }
        }
        // Tall objects appear in several strips.
        self.near.sort_unstable();
        self.near.dedup();
        for rank in self.near.drain(..) {
            let previous = self.order[rank.position()];
            visit(previous, &self.items[previous.position()]);
        }
        let right = Span::x(item).high;
        for strip in self.strips.across(y) {
            strip.push(Active {
                right,
                y,
                layers,
                rank: I::encode(self.cursor - 1),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::board::NetId;

    #[test]
    fn parallel_tracks_meet_only_a_few_objects_each() {
        // Every track overlaps every other in x, so all stay active to the end.
        let tracks: Vec<_> = (0..4_000)
            .map(|row| Conductor {
                net: NetId(row),
                axis: [0, 100_000_000].map(|x| Point::new(Nm(x), Nm(i64::from(row) * 200_000))),
                width: Nm(100_000),
                layers: [0, 0],
                terminal: false,
                drill: None,
            })
            .collect();
        let mut sweep = Sweep::new(&tracks, Nm(100_000), (0..4_000_u32).collect());
        while let Some(index) = sweep.next() {
            sweep.visit_near(index, |_, _| {});
        }
        let strips = &sweep.strips.active;
        assert!(strips.iter().map(Vec::len).sum::<usize>() >= tracks.len());
        assert!(strips.iter().all(|strip| strip.len() <= 16));
    }
}
