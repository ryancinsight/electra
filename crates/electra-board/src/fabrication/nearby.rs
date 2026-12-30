//! Find records by position within a coordinate tolerance.
use super::Point;

/// Record indices grouped into square cells one tolerance window wide.
///
/// A window touches at most two cells on each axis, so a lookup costs two binary
/// searches and the few records beside the point.
pub(super) struct Nearby {
    window: i64,
    cells: Vec<([i64; 2], usize)>,
}

impl Nearby {
    /// Index positions with their record. A record can have several positions.
    pub(super) fn new(points: impl Iterator<Item = (usize, Point)>, tick_nm: i64) -> Self {
        let window = 2 * tick_nm + 1;
        let mut cells: Vec<_> = points
            .map(|(record, point)| {
                (
                    [point.x_nm, point.y_nm].map(|v| v.div_euclid(window)),
                    record,
                )
            })
            .collect();
        cells.sort_unstable();
        Self { window, cells }
    }

    /// Lowest record that `accept` takes, among all records within the tolerance of a
    /// point. `accept` also sees records just outside it and must check the distance.
    pub(super) fn first(&self, point: Point, accept: impl Fn(usize) -> bool) -> Option<usize> {
        let mut found = None;
        self.visit(point, |record| {
            if found.is_none_or(|best| record < best) && accept(record) {
                found = Some(record);
            }
        });
        found
    }

    /// All distinct records accepted by `accept` within the tolerance window of `point`, sorted.
    pub(super) fn candidates(&self, point: Point, accept: impl Fn(usize) -> bool) -> Vec<usize> {
        let mut out = Vec::new();
        self.visit(point, |record| {
            if accept(record) {
                out.push(record);
            }
        });
        out.sort_unstable();
        out.dedup();
        out
    }

    fn visit(&self, point: Point, mut f: impl FnMut(usize)) {
        let tick = self.window / 2;
        let span = |v: i64| {
            [v.saturating_sub(tick), v.saturating_add(tick)].map(|v| v.div_euclid(self.window))
        };
        let ([left, right], [low, high]) = (span(point.x_nm), span(point.y_nm));
        for column in left..=right {
            let start = self
                .cells
                .partition_point(|(cell, _)| *cell < [column, low]);
            for &(_, record) in self.cells[start..]
                .iter()
                .take_while(|(cell, _)| *cell <= [column, high])
            {
                f(record);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_a_linear_scan_across_cell_borders_and_extremes() {
        let extremes = [i64::MIN, i64::MIN + 1, i64::MAX - 1, i64::MAX];
        for tick in [1, 2, 100] {
            let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
            let mut draw = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                (seed >> 20) as i64 % (8 * tick) - 4 * tick
            };
            let mut points: Vec<_> = (0..400).map(|_| Point::new(draw(), draw())).collect();
            points.extend(extremes.map(|v| Point::new(v, v)));
            let index = Nearby::new(points.iter().copied().enumerate(), tick);
            for &want in &points {
                // Hide some records, as records matched earlier are.
                let accept = |i: usize| !i.is_multiple_of(3) && points[i].near(want, tick);
                assert_eq!(
                    index.first(want, accept),
                    (0..points.len()).find(|&i| accept(i))
                );
            }
        }
    }

    #[test]
    fn a_lookup_tests_only_the_records_beside_the_point() {
        // One net can own thousands of positions, so the search must not depend on it.
        let points = |i: usize| Point::new((i % 100) as i64 * 5_000, (i / 100) as i64 * 5_000);
        let index = Nearby::new((0..10_000).map(|i| (i, points(i))), 1_000);
        let tested = std::cell::Cell::new(0);
        for i in 0..10_000 {
            let accept = |found| {
                tested.set(tested.get() + 1);
                found == i
            };
            assert_eq!(index.first(points(i), accept), Some(i));
        }
        assert_eq!(tested.get(), 10_000);
    }
}
