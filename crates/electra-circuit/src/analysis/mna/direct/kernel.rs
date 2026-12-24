//! Product update of a dense block, tiled for the registers and the cache.
//!
//! Every entry takes the same operations in the same order for any number of threads and
//! any split of the rows, so the result does not depend on the machine.
use std::{collections::TryReserveError, num::NonZero, sync::Mutex, thread};

/// Rows and columns of the block that stays in registers.
const TILE: usize = 4;
/// Columns taken together, so that their packed panel stays in the second-level cache.
const WIDTH: usize = 384;
/// Rows that a thread takes at a time. A multiple of `TILE`.
const BATCH: usize = 64;
/// Products below which one thread does the update. Starting a thread costs about as much.
const PARALLEL: usize = 4_000_000;

type Lane = [f64; TILE];

/// Pivot rows with their columns regrouped, ready for repeated products.
#[derive(Default)]
pub(super) struct Packed {
    pivots: usize,
    /// First column that takes the update.
    from: usize,
    /// Groups of `TILE` columns, padded with zeros. Each has one lane per pivot.
    lanes: Vec<Lane>,
}

impl Packed {
    /// Take the columns `from..order` of the rows in `panel`.
    pub fn load(
        &mut self,
        panel: &[f64],
        order: usize,
        from: usize,
    ) -> Result<(), TryReserveError> {
        self.pivots = panel.len() / order;
        self.from = from;
        self.lanes.clear();
        self.lanes
            .try_reserve(self.pivots * (order - from).div_ceil(TILE))?;
        for left in (from..order).step_by(TILE) {
            let right = (left + TILE).min(order);
            self.lanes.extend(panel.chunks_exact(order).map(|row| {
                let mut lane = [0.; TILE];
                lane[..right - left].copy_from_slice(&row[left..right]);
                lane
            }));
        }
        Ok(())
    }
}

/// Turn the entries at the pivots of a row into multipliers. `panel` holds the pivot rows,
/// and `start` is the column of the first pivot.
pub(super) fn multipliers(row: &mut [f64], panel: &[f64], start: usize) {
    let order = row.len();
    let end = start + panel.len() / order;
    for (k, pivot) in (start..).zip(panel.chunks_exact(order)) {
        let factor = row[k] / pivot[k];
        row[k] = factor;
        for (x, y) in row[k + 1..end].iter_mut().zip(&pivot[k + 1..end]) {
            *x -= factor * y;
        }
    }
}

/// Sum over the pivots of `factors` times `columns`, for `TILE` rows and columns.
#[inline]
fn product(factors: &[Lane], columns: &[Lane]) -> [Lane; TILE] {
    let mut sum = [[0.; TILE]; TILE];
    for (f, c) in factors.iter().zip(columns) {
        for (line, f) in sum.iter_mut().zip(f) {
            for (s, c) in line.iter_mut().zip(c) {
                *s += f * c;
            }
        }
    }
    sum
}

/// Finish some rows below the panel: multipliers first, then the rest of each row.
fn update_rows(rows: &mut [f64], order: usize, panel: &[f64], packed: &Packed, start: usize) {
    for row in rows.chunks_exact_mut(order) {
        multipliers(row, panel, start);
    }
    // Multipliers of `TILE` rows by pivot. Missing rows stay zero.
    let mut factors = vec![[0.; TILE]; packed.pivots * rows.len().div_ceil(TILE * order)];
    for (group, factors) in rows
        .chunks(TILE * order)
        .zip(factors.chunks_exact_mut(packed.pivots))
    {
        for (at, row) in group.chunks_exact(order).enumerate() {
            for (lane, &f) in factors.iter_mut().zip(&row[start..]) {
                lane[at] = f;
            }
        }
    }
    let per_block = packed.pivots * WIDTH / TILE;
    for (block, columns) in packed.lanes.chunks(per_block).enumerate() {
        let left = packed.from + block * WIDTH;
        for (group, factors) in rows
            .chunks_mut(TILE * order)
            .zip(factors.chunks_exact(packed.pivots))
        {
            for (tile, columns) in columns.chunks_exact(packed.pivots).enumerate() {
                let sum = product(factors, columns);
                let left = left + tile * TILE;
                let right = (left + TILE).min(order);
                for (row, sum) in group.chunks_exact_mut(order).zip(&sum) {
                    for (x, s) in row[left..right].iter_mut().zip(sum) {
                        *x -= s;
                    }
                }
            }
        }
    }
}

/// Subtract the finished pivot rows in `panel` from all rows below them. The first pivot
/// is at column `start`. `packed` holds the same rows. With `parallel`, large updates use
/// every available processor.
pub(super) fn update(
    below: &mut [f64],
    order: usize,
    panel: &[f64],
    packed: &Packed,
    start: usize,
    parallel: bool,
) {
    if packed.lanes.is_empty() {
        return;
    }
    let helpers =
        if !parallel || below.len() / order * (order - packed.from) * packed.pivots < PARALLEL {
            0
        } else {
            thread::available_parallelism().map_or(1, NonZero::get) - 1
        };
    if helpers == 0 {
        return update_rows(below, order, panel, packed, start);
    }
    let batches = Mutex::new(below.chunks_mut(BATCH * order));
    let work = || {
        loop {
            // The guard is released before the work starts.
            let next = batches.lock().map_or(None, |mut batches| batches.next());
            let Some(rows) = next else { break };
            update_rows(rows, order, panel, packed, start);
        }
    };
    thread::scope(|scope| {
        for _ in 0..helpers {
            // This thread takes every batch that no helper takes, so a failed start is harmless.
            let _ = thread::Builder::new().spawn_scoped(scope, work);
        }
        work();
    });
}
