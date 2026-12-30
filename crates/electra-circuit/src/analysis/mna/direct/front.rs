//! Multifrontal elimination: each group of nodes leaves through a small dense block.
use super::dense::Block;
use super::order::{self, Front};
use super::sparse::{Factors, Line, Part, THRESHOLD, filled};
use crate::analysis::mna::MnaError;
use electra_network::CompactEntry;
use std::{num::NonZero, sync::Mutex, thread};

/// Arithmetic below which one thread eliminates the whole tree.
const PARALLEL: usize = 20_000_000;
/// Independent branches made for each thread, so that uneven ones balance.
const BRANCHES: usize = 8;
/// A row this many times longer than the square root of the order belongs to a hub. The
/// sparse elimination handles these at less cost.
const HUB: usize = 10;
/// Rows without a pivot in their own column may be one in this many.
const LOOSE: usize = 2;

/// Remaining equations with row `k` paired to unknown `k`.
struct Tree<'a> {
    rows: &'a [usize],
    columns: &'a [usize],
    floor: &'a [f64],
    fronts: &'a [Front],
    /// Coefficients as row, column and value, grouped by the front that takes them.
    entries: &'a [(u32, u32, f64)],
    /// Start of the entries of each front.
    starts: &'a [usize],
}

/// What a front leaves for its parent: a square block with its matrix indices. The pivots
/// that the front could not use come first.
struct Rest {
    delayed: usize,
    rows: Vec<usize>,
    columns: Vec<usize>,
    values: Vec<f64>,
}

/// Pair every remaining row with a column whose entry can be its pivot.
///
/// Rows of nodes keep their own column as a rule. Rows whose column went to a source or is
/// too small move to another one, and may push its row on in turn.
fn pair(active: &[Line], rows: &[usize], gone: &[bool]) -> Option<Vec<usize>> {
    let usable = |at: usize, share: f64| {
        let live = || {
            let entries = active[rows[at]].entries.iter();
            entries.filter(|entry| !gone[entry.index() as usize])
        };
        let largest = live().fold(0_f64, |m, entry| {
            let v = entry.value();
            if !m.is_finite() || !v.is_finite() {
                f64::NAN
            } else {
                m.max(v.abs())
            }
        });
        let limit = share * largest;
        live()
            .filter(move |entry| {
                let v = entry.value();
                v.is_finite() && limit.is_finite() && v != 0. && v.abs() >= limit
            })
            .map(|entry| entry.index() as usize)
    };
    let mut columns = vec![usize::MAX; rows.len()];
    let mut owner = vec![usize::MAX; gone.len()];
    let mut loose = Vec::new();
    for (at, &i) in rows.iter().enumerate() {
        if !gone[i] && usable(at, THRESHOLD).any(|j| j == i) {
            columns[at] = i;
            owner[i] = at;
        } else {
            loose.push(at);
        }
    }
    if loose.len() > rows.len() / LOOSE {
        return None;
    }
    // Breadth first from each loose row to the nearest free column.
    let mut seen = vec![usize::MAX; gone.len()];
    let mut from = vec![usize::MAX; gone.len()];
    let mut queue = Vec::new();
    for start in loose {
        queue.clear();
        queue.push(start);
        let mut next = 0;
        let mut free = loop {
            let at = *queue.get(next)?;
            next += 1;
            let mut found = None;
            // Any entry will do here. The front checks the pivot that it makes.
            for j in usable(at, 0.) {
                if seen[j] != start {
                    seen[j] = start;
                    from[j] = at;
                    if owner[j] == usize::MAX {
                        found = Some(j);
                        break;
                    }
                    queue.push(owner[j]);
                }
            }
            if let Some(j) = found {
                break j;
            }
        };
        // Move every row on the way to its new column.
        loop {
            let at = from[free];
            owner[free] = at;
            let old = std::mem::replace(&mut columns[at], free);
            if at == start {
                break;
            }
            free = old;
        }
    }
    Some(columns)
}

/// Eliminate the rows in `rows` and append their pivots.
///
/// A pivot below the threshold of its row moves to the parent of its front. Returns `false`,
/// with nothing changed, when the equations do not suit this method: a hub, rows that cannot
/// be paired, a root without a pivot, or fronts too large for the memory. The sparse elimination then takes over.
pub(super) fn eliminate(
    active: &[Line],
    rows: &[usize],
    gone: &[bool],
    floor: &[f64],
    factors: &mut Factors,
) -> bool {
    let n = rows.len();
    let Some(columns) = pair(active, rows, gone) else {
        return false;
    };
    if u32::try_from(n).is_err() {
        return false;
    }
    let mut place = vec![0_u32; gone.len()];
    for (at, &j) in (0_u32..).zip(&columns) {
        place[j] = at;
    }
    let mut edges = vec![Vec::new(); n];
    let mut count = 0;
    for (at, &i) in (0_u32..).zip(rows) {
        let live = |entry: &&CompactEntry| !gone[entry.index() as usize];
        for entry in active[i].entries.iter().filter(live) {
            let j = place[entry.index() as usize];
            count += 1;
            if j != at {
                edges[at as usize].push(j);
                edges[j as usize].push(at);
            }
        }
    }
    let hub = (HUB * n.isqrt()).max(2 * HUB);
    for near in &mut edges {
        near.sort_unstable();
        near.dedup();
        if near.len() > hub {
            return false;
        }
    }
    let fronts = order::fronts(edges);
    // Each coefficient enters at the first front that holds its row or its column.
    let mut home = vec![0_u32; n];
    for (at, front) in (0_u32..).zip(&fronts) {
        for &v in &front.pivots {
            home[v as usize] = at;
        }
    }
    let live = || {
        (0_u32..).zip(rows).flat_map(|(at, &i)| {
            let (home, place) = (&home, &place);
            active[i]
                .entries
                .iter()
                .filter(|entry| !gone[entry.index() as usize])
                .map(move |entry| {
                    let j = place[entry.index() as usize];
                    let front = home[at as usize].min(home[j as usize]) as usize;
                    (front, (at, j, entry.value()))
                })
        })
    };
    let mut starts = vec![0_usize; fronts.len() + 1];
    for (front, _) in live() {
        starts[front + 1] += 1;
    }
    for at in 0..fronts.len() {
        starts[at + 1] += starts[at];
    }
    let mut next = starts.clone();
    let mut entries = vec![(0, 0, 0.); count];
    for (front, entry) in live() {
        entries[next[front]] = entry;
        next[front] += 1;
    }
    drop((next, home, place));
    let tree = Tree {
        rows,
        columns: &columns,
        floor,
        fronts: &fronts,
        entries: &entries,
        starts: &starts,
    };
    let work = tree.work();
    let threads = if work.iter().sum::<usize>() < PARALLEL {
        1
    } else {
        thread::available_parallelism().map_or(1, NonZero::get)
    };
    // The only error is a lack of memory. The sparse elimination can need less.
    let Ok(Some(mut parts)) = tree.run(&work, threads) else {
        return false;
    };
    factors.parts.append(&mut parts);
    true
}

/// Buffers that one thread uses again for each front.
struct Worker {
    /// Position of each row and column of the matrix in the current front.
    row_place: Vec<u32>,
    column_place: Vec<u32>,
    values: Vec<f64>,
}

impl Tree<'_> {
    /// Rough count of products for each front.
    fn work(&self) -> Vec<usize> {
        let one = |front: &Front| front.pivots.len() * front.order() * front.order();
        self.fronts.iter().map(one).collect()
    }

    /// Parts of all fronts, children first, or nothing when a pivot fails.
    fn run(&self, work: &[usize], threads: usize) -> Result<Option<Vec<Part>>, MnaError> {
        let mut rests: Vec<Option<Rest>> = Vec::new();
        rests.resize_with(self.fronts.len(), || None);
        if threads == 1 {
            let all = 0..self.fronts.len();
            return self.branch(all, &mut rests, &mut self.worker(), false);
        }
        let branches = self.branches(work, threads);
        // Large branches first, each with the parts and the rest that it returns.
        let mut order: Vec<usize> = (0..branches.len()).collect();
        let size = |range: &std::ops::Range<usize>| work[range.clone()].iter().sum::<usize>();
        order.sort_by_key(|&at| std::cmp::Reverse(size(&branches[at])));
        type Outcome = Result<Option<(Vec<Part>, Option<Rest>)>, MnaError>;
        let results: Vec<Mutex<Option<Outcome>>> =
            branches.iter().map(|_| Mutex::new(None)).collect();
        let queue = Mutex::new(order.into_iter());
        let job = || {
            let mut worker = self.worker();
            let mut rests: Vec<Option<Rest>> = Vec::new();
            loop {
                let next = queue.lock().map_or(None, |mut queue| queue.next());
                let Some(at) = next else { break };
                let range = branches[at].clone();
                rests.resize_with(range.len(), || None);
                let outcome = self
                    .branch(range, &mut rests, &mut worker, false)
                    .map(|parts| parts.map(|parts| (parts, rests.pop().flatten())));
                rests.clear();
                let failed = !matches!(outcome, Ok(Some(_)));
                if let Ok(mut slot) = results[at].lock() {
                    *slot = Some(outcome);
                }
                if failed {
                    // Nothing else is worth doing.
                    if let Ok(mut queue) = queue.lock() {
                        queue.by_ref().for_each(drop);
                    }
                }
            }
        };
        thread::scope(|scope| {
            for _ in 1..threads {
                // This thread takes what no helper takes, so a failed start is harmless.
                let _ = thread::Builder::new().spawn_scoped(scope, job);
            }
            job();
        });
        let mut parts = Vec::new();
        let mut worker = self.worker();
        let mut at = 0;
        let mut done = Vec::with_capacity(branches.len());
        for slot in results {
            done.push(slot.into_inner().ok().flatten());
        }
        // An error counts before a refusal, whatever the order of the threads.
        if let Some(at) = done.iter().position(|o| matches!(o, Some(Err(_))))
            && let Some(Err(error)) = done.swap_remove(at)
        {
            return Err(error);
        }
        for (range, outcome) in branches.into_iter().zip(done) {
            // Fronts between two branches belong to the top of the tree.
            let Some(mut top) = self.branch(at..range.start, &mut rests, &mut worker, true)? else {
                return Ok(None);
            };
            let Some(Ok(Some((mut branch, rest)))) = outcome else {
                return Ok(None);
            };
            at = range.end;
            rests[at - 1] = rest;
            parts.append(&mut top);
            parts.append(&mut branch);
        }
        let Some(mut top) = self.branch(at..self.fronts.len(), &mut rests, &mut worker, true)?
        else {
            return Ok(None);
        };
        parts.append(&mut top);
        Ok(Some(parts))
    }

    /// Ranges of fronts that are whole branches of the tree, in order. Split the largest
    /// until none holds more than a small share of the work.
    fn branches(&self, work: &[usize], threads: usize) -> Vec<std::ops::Range<usize>> {
        // Postorder puts a branch in one range that ends at its root.
        let mut total = work.to_vec();
        let mut first: Vec<usize> = (0..work.len()).collect();
        for (at, front) in self.fronts.iter().enumerate() {
            if let Some(parent) = front.parent {
                let parent = parent as usize;
                total[parent] += total[at];
                first[parent] = first[parent].min(first[at]);
            }
        }
        let share = work.iter().sum::<usize>() / (threads * BRANCHES);
        let mut stack: Vec<usize> = (0..work.len())
            .filter(|&at| self.fronts[at].parent.is_none())
            .collect();
        let mut ranges = Vec::new();
        while let Some(at) = stack.pop() {
            if total[at] > share {
                stack.extend(self.fronts[at].children.iter().map(|&c| c as usize));
            } else {
                ranges.push(first[at]..at + 1);
            }
        }
        ranges.sort_unstable_by_key(|range| range.start);
        ranges
    }

    fn worker(&self) -> Worker {
        Worker {
            row_place: vec![0; self.floor.len()],
            column_place: vec![0; self.floor.len()],
            values: Vec::new(),
        }
    }

    /// Eliminate the fronts of a range. `rests` ends with the slots of these fronts.
    fn branch(
        &self,
        range: std::ops::Range<usize>,
        rests: &mut [Option<Rest>],
        worker: &mut Worker,
        parallel: bool,
    ) -> Result<Option<Vec<Part>>, MnaError> {
        // `rests` covers either the whole tree or only this range.
        let base = if rests.len() == self.fronts.len() {
            0
        } else {
            range.start
        };
        let mut parts = Vec::new();
        for at in range {
            let front = &self.fronts[at];
            let lower: Vec<Rest> = front
                .children
                .iter()
                .filter_map(|&c| rests[c as usize - base].take())
                .collect();
            let delayed: usize = lower.iter().map(|rest| rest.delayed).sum();
            let order = front.order() + delayed;
            let own = front.pivots.len() + delayed;
            // Own pivots, pivots delayed by the children, then the border.
            let names = |of: &[usize], late: fn(&Rest) -> &[usize], place: &mut [u32]| {
                let mut names = Vec::with_capacity(order);
                names.extend(front.pivots.iter().map(|&v| of[v as usize]));
                names.extend(lower.iter().flat_map(|rest| &late(rest)[..rest.delayed]));
                names.extend(front.border.iter().map(|&v| of[v as usize]));
                for (k, &name) in (0_u32..).zip(&names) {
                    place[name] = k;
                }
                names
            };
            let rows = names(self.rows, |rest| &rest.rows, &mut worker.row_place);
            let columns = names(self.columns, |rest| &rest.columns, &mut worker.column_place);
            let mut values = std::mem::take(&mut worker.values);
            values.clear();
            let size = order
                .checked_mul(order)
                .ok_or(MnaError::Backend("sparse factor allocation failed"))?;
            if values.capacity() < size {
                values = filled(size, 0.)?;
            } else {
                values.resize(size, 0.);
            }
            let (row_place, column_place) = (&worker.row_place, &worker.column_place);
            for &(i, j, value) in &self.entries[self.starts[at]..self.starts[at + 1]] {
                let row = row_place[self.rows[i as usize]] as usize;
                values[row * order + column_place[self.columns[j as usize]] as usize] += value;
            }
            for rest in lower {
                let rows = rest.values.chunks_exact(rest.columns.len());
                for (&i, row) in rest.rows.iter().zip(rows) {
                    let target = &mut values[row_place[i] as usize * order..][..order];
                    for (&j, value) in rest.columns.iter().zip(row) {
                        target[column_place[j] as usize] += value;
                    }
                }
            }
            let mut block = Block {
                order,
                pivots: own,
                values,
                rows,
                columns,
            };
            block.eliminate(self.floor, parallel)?;
            if front.parent.is_none() && block.pivots < order {
                return Ok(None);
            }
            let used = block.pivots;
            if used > 0 {
                block.collect(&mut parts)?;
            }
            if order > used {
                let mut values = Vec::new();
                values
                    .try_reserve_exact((order - used) * (order - used))
                    .map_err(|_| MnaError::Backend("sparse factor allocation failed"))?;
                for row in block.values.chunks_exact(order).skip(used) {
                    values.extend_from_slice(&row[used..]);
                }
                rests[at - base] = Some(Rest {
                    delayed: own - used,
                    rows: block.rows[used..].to_vec(),
                    columns: block.columns[used..].to_vec(),
                    values,
                });
            }
            worker.values = block.values;
        }
        // Many branches wait here for the others.
        parts.last_mut().into_iter().for_each(Part::shrink_to_fit);
        Ok(Some(parts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    /// Largest error of the solution through `factors` against `want`.
    fn error(rows: &[BTreeMap<usize, f64>], factors: &Factors, want: &[f64]) -> f64 {
        let mut b: Vec<f64> = rows
            .iter()
            .map(|row| row.iter().map(|(&j, v)| v * want[j]).sum())
            .collect();
        let mut x = vec![0.; b.len()];
        factors.solve(&mut b, &mut x);
        x.iter()
            .zip(want)
            .fold(0_f64, |m, (x, w)| m.max((x - w).abs()))
    }

    fn line(row: &BTreeMap<usize, f64>) -> Line {
        let entries = row.iter().map(|(&j, &v)| CompactEntry::new(j as u32, v));
        Line::new(entries.collect())
    }

    /// Mesh with skewed couplings. One diagonal in `weak` is too small for a pivot.
    fn mesh(side: usize, weak: usize) -> Vec<BTreeMap<usize, f64>> {
        let n = side * side;
        let mut rows = vec![BTreeMap::new(); n];
        for k in 0..n {
            for (inside, next) in [(k % side + 1 < side, k + 1), (k + side < n, k + side)] {
                if inside {
                    let g = 1. + ((7 * k + 3 * next) % 11) as f64;
                    let skew = ((5 * k + next) % 7) as f64 / 10.;
                    *rows[k].entry(k).or_insert(0.) += g;
                    *rows[next].entry(next).or_insert(0.) += g;
                    rows[k].insert(next, -g - skew);
                    rows[next].insert(k, -g + skew);
                }
            }
            *rows[k].entry(k).or_insert(0.) += 0.1;
        }
        for k in (weak / 2..n).step_by(weak) {
            rows[k].insert(k, 1e-6);
        }
        rows
    }

    #[test]
    fn meshes_with_weak_diagonals_solve() {
        for (side, weak) in [
            (16, usize::MAX),
            (40, usize::MAX),
            (40, 9),
            (40, 40),
            (17, 5),
        ] {
            let rows = mesh(side, weak);
            let n = rows.len();
            let active: Vec<Line> = rows.iter().map(line).collect();
            let all: Vec<usize> = (0..n).collect();
            let mut factors = Factors::default();
            let used = eliminate(
                &active,
                &all,
                &vec![false; n],
                &vec![1e-15; n],
                &mut factors,
            );
            assert!(used, "{side} {weak}");
            assert_eq!(factors.order(), n);
            let want: Vec<f64> = (0..n).map(|k| ((3 * k) % 17) as f64 - 8.).collect();
            let error = error(&rows, &factors, &want);
            assert!(error < 1e-9, "{side} {weak} {error}");
        }
    }

    #[test]
    fn branches_cover_disjoint_ranges() {
        let side = 120;
        let edges: Vec<Vec<u32>> = mesh(side, usize::MAX)
            .iter()
            .enumerate()
            .map(|(k, row)| row.keys().filter(|&&j| j != k).map(|&j| j as u32).collect())
            .collect();
        let fronts = order::fronts(edges);
        let tree = Tree {
            rows: &[],
            columns: &[],
            floor: &[],
            fronts: &fronts,
            entries: &[],
            starts: &[],
        };
        let work = tree.work();
        let ranges = tree.branches(&work, 4);
        assert!(ranges.len() > 4);
        assert!(ranges.windows(2).all(|pair| pair[0].end <= pair[1].start));
        for range in ranges {
            // Only the root of a branch has a parent outside.
            for front in &fronts[range.start..range.end - 1] {
                assert!(range.contains(&(front.parent.unwrap() as usize)));
            }
            for front in &fronts[range.clone()] {
                assert!(
                    front
                        .children
                        .iter()
                        .all(|&c| range.contains(&(c as usize)))
                );
            }
        }
    }

    #[test]
    fn a_dependent_row_is_refused() {
        let mut rows = mesh(16, usize::MAX);
        rows[40] = rows[41].clone();
        let active: Vec<Line> = rows.iter().map(line).collect();
        let all: Vec<usize> = (0..rows.len()).collect();
        let mut factors = Factors::default();
        let free = vec![false; rows.len()];
        let floor = vec![1e-14; rows.len()];
        assert!(!eliminate(&active, &all, &free, &floor, &mut factors));
        assert!(factors.parts.is_empty());
    }

    /// One node joined to all others stays in the sparse elimination.
    #[test]
    fn a_hub_is_refused() {
        let mut rows = mesh(20, usize::MAX);
        let n = rows.len();
        for k in 1..n {
            rows[0].insert(k, -0.01);
            rows[k].insert(0, -0.01);
        }
        let active: Vec<Line> = rows.iter().map(line).collect();
        let all: Vec<usize> = (0..n).collect();
        let mut factors = Factors::default();
        let used = eliminate(&active, &all, &vec![false; n], &vec![0.; n], &mut factors);
        assert!(!used && factors.parts.is_empty());
    }

    /// Every bit of the factor is the same for any number of threads.
    #[test]
    fn the_factor_does_not_depend_on_the_threads() {
        let rows = mesh(60, 31);
        let n = rows.len();
        let edges = (0..n)
            .map(|k| {
                rows[k]
                    .keys()
                    .filter(|&&j| j != k)
                    .map(|&j| j as u32)
                    .collect()
            })
            .collect();
        let fronts = order::fronts(edges);
        let mut home = vec![0; n];
        for (at, front) in fronts.iter().enumerate() {
            front.pivots.iter().for_each(|&v| home[v as usize] = at);
        }
        let mut entries: Vec<(usize, (u32, u32, f64))> = Vec::new();
        for (i, row) in rows.iter().enumerate() {
            entries.extend(
                row.iter()
                    .map(|(&j, &v)| (home[i].min(home[j]), (i as u32, j as u32, v))),
            );
        }
        entries.sort_by_key(|entry| entry.0);
        let starts: Vec<usize> = (0..=fronts.len())
            .map(|at| entries.partition_point(|entry| entry.0 < at))
            .collect();
        let entries: Vec<_> = entries.into_iter().map(|entry| entry.1).collect();
        let names: Vec<usize> = (0..n).collect();
        let tree = Tree {
            rows: &names,
            columns: &names,
            floor: &vec![0.; n],
            fronts: &fronts,
            entries: &entries,
            starts: &starts,
        };
        let work = tree.work();
        let factor = |threads| {
            let parts = tree.run(&work, threads).unwrap().unwrap();
            let bits = |entry: (usize, f64)| (entry.0, entry.1.to_bits());
            // The order of independent branches may differ, not what they hold.
            let factors = Factors { parts };
            let mut pivots: Vec<_> = factors
                .steps()
                .map(|(p, upper, lower)| {
                    (
                        p.row,
                        p.column,
                        p.value.to_bits(),
                        upper.iter().map(bits).collect::<Vec<_>>(),
                        lower.iter().map(bits).collect::<Vec<_>>(),
                    )
                })
                .collect();
            pivots.sort_unstable();
            pivots
        };
        let one = factor(1);
        assert_eq!(one.len(), n);
        for threads in [2, 3, 8] {
            assert!(factor(threads) == one, "{threads}");
        }
    }
}
