//! Grid-free connectivity and edge-clearance checks for round pads, linear tracks and round vias.
mod index;
mod sweep;
#[cfg(test)]
mod tests;

use crate::{
    board::NetId,
    geom::{Nm, Point, dist_seg_seg},
};
use index::Index;
use std::collections::{BTreeMap, BTreeSet};
use sweep::{Span, Sweep};
/// A capsule of copper spanning a continuous range of layer indices.
/// Coincident endpoints describe a disk.
#[derive(Clone, Copy, Debug)]
pub struct Conductor {
    /// Logical net.
    pub net: NetId,
    /// Segment endpoints.
    pub axis: [Point; 2],
    /// Full width, in nanometres.
    pub width: Nm,
    /// Inclusive low and high copper layer indices.
    pub layers: [u16; 2],
    /// True for a component pad.
    pub terminal: bool,
    /// Finished via hole, if present.
    pub drill: Option<Nm>,
}
/// A finding names input object indices or the open net.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Finding {
    /// Two different nets touch.
    Short(usize, usize),
    /// The copper edges are closer than the minimum clearance.
    Clearance(usize, usize),
    /// Pads of this net lie on distinct as-built islands.
    Open(NetId),
    /// Finished drill is too small.
    Drill(usize),
    /// Radial annular ring is too small.
    Ring(usize),
}
/// Sweep by left copper edge. Auxiliary storage scales with objects and terminal nets.
/// A caller can defer open checks for nets using copper shapes outside the capsule model.
pub fn check(
    items: &[Conductor],
    clearance: Nm,
    min_drill: Nm,
    ring: Nm,
    deferred: &BTreeSet<NetId>,
    report: impl FnMut(Finding),
) -> Result<(), &'static str> {
    if [clearance, min_drill, ring].iter().any(|n| n.0 < 0) {
        return Err("negative rule");
    }
    for item in items {
        if item.width.0 <= 0
            || item.layers[0] > item.layers[1]
            || item.drill.is_some_and(|d| d.0 <= 0)
            || item
                .axis
                .iter()
                .any(|p| i32::try_from(p.x.0).is_err() || i32::try_from(p.y.0).is_err())
        {
            return Err("invalid copper dimension, coordinate or span");
        }
    }
    if let Ok(count) = u32::try_from(items.len()) {
        check_sweep(
            items,
            clearance,
            min_drill,
            ring,
            deferred,
            0..count,
            report,
        );
    } else {
        check_sweep(
            items,
            clearance,
            min_drill,
            ring,
            deferred,
            0..items.len(),
            report,
        );
    }
    Ok(())
}

fn check_sweep<I: Index>(
    items: &[Conductor],
    clearance: Nm,
    min_drill: Nm,
    ring: Nm,
    deferred: &BTreeSet<NetId>,
    indices: impl ExactSizeIterator<Item = I> + Clone,
    mut report: impl FnMut(Finding),
) {
    let mut parents: Vec<_> = indices.clone().collect();
    let mut sweep = Sweep::new(items, clearance, indices.clone().collect());
    while let Some(index) = sweep.next() {
        let i = index.position();
        let a = &items[i];
        if let Some(d) = a.drill {
            if d < min_drill {
                report(Finding::Drill(i));
            }
            if i128::from(a.width.0) - i128::from(d.0) < 2 * i128::from(ring.0) {
                report(Finding::Ring(i));
            }
        }
        let y = Span::y(a).expand(clearance);
        sweep.visit_active(index, |previous, b| {
            if a.layers[0] > b.layers[1] || b.layers[0] > a.layers[1] || !y.overlaps(Span::y(b)) {
                return;
            }
            // Half-widths stay in the nanometre kernel. `NmF64` does not scale by a
            // bare factor, so the clearance comparison cannot pick up a unit conversion.
            let gap = dist_seg_seg(a.axis[0], a.axis[1], b.axis[0], b.axis[1]).nanometres()
                - (a.width.0 as f64 + b.width.0 as f64) * 0.5;
            if a.net == b.net {
                if gap <= 0. {
                    let r = index::root(&mut parents, index);
                    let s = index::root(&mut parents, previous);
                    parents[r.position()] = s;
                }
            } else if gap <= 0. {
                report(Finding::Short(previous.position(), i));
            } else if gap < (clearance.0 as f64) {
                report(Finding::Clearance(previous.position(), i));
            }
        });
    }
    drop(sweep);
    let mut terminal_roots = BTreeMap::new();
    for (t, index) in items
        .iter()
        .zip(indices)
        .filter(|(t, _)| t.terminal && !deferred.contains(&t.net))
    {
        let representative = index::root(&mut parents, index);
        let first = terminal_roots.entry(t.net).or_insert(representative);
        if *first != I::OPEN_REPORTED && *first != representative {
            *first = I::OPEN_REPORTED;
            report(Finding::Open(t.net));
        }
    }
}
