//! Degree-limited Schur reduction with a cached, bounded, pivoted dense/banded remainder.
mod constraint;
mod core;
mod recovery;
mod row_pivot;
use super::{
    pivot, residual,
    scaling::{quotient, row_scale, scaled},
};
use core::CoreBlock;
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use electra_circuit::AcSystem;
use recovery::{Recovery, Step};
use std::{
    collections::{BTreeMap, VecDeque},
    error::Error,
};

#[derive(Default)]
struct Row {
    diagonal: PhasorSum,
    edges: BTreeMap<usize, PhasorSum>,
}

pub(super) enum ForwardOp {
    Scalar {
        slot: usize,
        updates: [Option<(usize, Complex64)>; 2],
    },
    Constraint {
        leaf: usize,
        parent: usize,
        to_parent: Complex64,
        parent_diag: Complex64,
        neighbors: Vec<(usize, Complex64)>,
    },
    PivotedLeaf {
        leaf: usize,
        parent: usize,
        multiplier: Complex64,
    },
}

impl ForwardOp {
    fn apply(
        &self,
        free: &[usize],
        rhs_buf: &mut [PhasorSum],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        match self {
            Self::Scalar { slot, updates } => {
                let rhs = rhs_buf[*slot].total();
                for &(j, multiplier) in updates.iter().flatten() {
                    rhs_buf[j].add(-multiplier * rhs);
                }
                Ok(())
            }
            Self::Constraint {
                leaf,
                parent,
                to_parent,
                parent_diag,
                neighbors,
            } => {
                let known = quotient(rhs_buf[*leaf].total(), *to_parent)?;
                volts[free[*parent]] = ElectricPotential::from_base(known);
                rhs_buf[*parent].add(-*parent_diag * known);
                for &(k, incoming) in neighbors {
                    rhs_buf[k].add(-incoming * known);
                }
                Ok(())
            }
            Self::PivotedLeaf {
                leaf,
                parent,
                multiplier,
            } => {
                let leaf_rhs = rhs_buf[*leaf].total();
                let parent_rhs = rhs_buf[*parent].total();
                let mut saved_parent = PhasorSum::default();
                saved_parent.add(parent_rhs);
                rhs_buf[*leaf] = saved_parent;
                let mut reduced = PhasorSum::default();
                reduced.add(leaf_rhs);
                reduced.add(-*multiplier * parent_rhs);
                rhs_buf[*parent] = reduced;
                Ok(())
            }
        }
    }
}

pub(super) struct ReductionFactor {
    free: Vec<usize>,
    scales: Vec<f64>,
    forward: Vec<ForwardOp>,
    core: Vec<CoreBlock>,
    recovery: Vec<Recovery>,
    max_dense_order: usize,
    max_band_order: usize,
}

impl ReductionFactor {
    pub(super) fn free_len(&self) -> usize {
        self.free.len()
    }

    pub(super) fn free(&self) -> &[usize] {
        &self.free
    }

    /// Size in real numbers, without the edges of the few rows that changed places.
    pub(super) fn size(&self) -> usize {
        let core: usize = self.core.iter().map(CoreBlock::size).sum();
        let row = 2 + (size_of::<ForwardOp>() + size_of::<Recovery>()) / size_of::<f64>();
        core + self.free.len() * row
    }

    pub(super) fn max_dense_order(&self) -> usize {
        self.max_dense_order
    }

    pub(super) fn max_band_order(&self) -> usize {
        self.max_band_order
    }

    /// Whether the rounding of the voltages can matter for a node.
    pub(super) fn in_doubt(
        &self,
        system: &AcSystem,
        volts: &[ElectricPotential<Complex64>],
    ) -> bool {
        let changed = self.recovery.iter().filter_map(Recovery::changed).flatten();
        let core = self.core.iter().flat_map(CoreBlock::nodes).copied();
        let others = changed.chain(core).map(|slot| self.free[slot]);
        self.recovery
            .iter()
            .any(|step| step.in_doubt(&self.free, &self.scales, volts))
            || residual::in_doubt(system, others, volts)
    }

    pub(super) fn prepare(
        system: &AcSystem,
        free: &[usize],
        slots: &[usize],
        limit: usize,
    ) -> Result<Self, Box<dyn Error>> {
        let mut rows = Vec::with_capacity(free.len());
        let mut scales = Vec::with_capacity(free.len());
        let mut queue = VecDeque::new();
        for (slot, &node) in free.iter().enumerate() {
            let mut row = Row::default();
            let scale = row_scale(system, node)?;
            scales.push(scale);
            let normalize = |z: Complex64| -> Result<Complex64, Box<dyn Error>> {
                Ok(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?))
            };
            for (other, y) in system.row(node) {
                let value = normalize(y.into_base())?;
                if node == other {
                    row.diagonal.add(value);
                } else {
                    row.edges.entry(slots[other]).or_default().add(value);
                }
            }
            if row.edges.len() <= 2 {
                queue.push_back(slot);
            }
            rows.push(Some(row));
        }
        // Process exact one-neighbor voltage constraints before scalar pivots can
        // erase them through subtraction of nearly equal floating-point values.
        for (i, row) in rows.iter().enumerate() {
            let row = row.as_ref().unwrap();
            if row.edges.len() == 1 && row.diagonal.total() == Complex64::default() {
                queue.push_front(i);
            }
        }
        let mut remaining = rows.len();
        let mut forward = Vec::new();
        let mut recovery = Vec::new();
        while let Some(i) = queue.pop_front() {
            if remaining <= 1 {
                break;
            }
            let Some(row) = &rows[i] else { continue };
            if row.edges.len() > 2 {
                continue;
            }
            let pivot = row.diagonal.total();
            if pivot == Complex64::default()
                && row.edges.len() == 1
                && row.edges.first_key_value().is_some_and(|(&j, y)| {
                    y.total() != Complex64::default()
                        && rows[j].as_ref().unwrap().edges[&i].total() != Complex64::default()
                })
            {
                let (fwd, rec) = constraint::eliminate(i, &mut rows, &mut queue);
                forward.push(fwd);
                recovery.push(rec);
                remaining -= 2;
                continue;
            }
            // Leave zero or weak column pivots for the pivoted core. Only a neighbor
            // update can change their eligibility, and that update requeues the row.
            if !pivot::accepts(
                pivot,
                row.edges
                    .keys()
                    .map(|&j| rows[j].as_ref().unwrap().edges[&i].total()),
            ) {
                if let Some((fwd, rec)) = row_pivot::try_eliminate(i, &mut rows, &mut queue) {
                    forward.push(fwd);
                    recovery.push(rec);
                    remaining -= 1;
                }
                continue;
            }
            let row = rows[i].take().unwrap();
            let mut edges = [None; 2];
            for (dst, (&j, y)) in edges.iter_mut().zip(&row.edges) {
                *dst = Some((j, y.total()));
            }
            let mut updates = [None; 2];
            for (dst, &(j, _)) in updates.iter_mut().zip(edges.iter().flatten()) {
                let neighbor = rows[j].as_mut().unwrap();
                let incoming = neighbor.edges.remove(&i).unwrap().total();
                let multiplier = quotient(incoming, pivot)?;
                *dst = Some((j, multiplier));
                for &(k, y) in edges.iter().flatten() {
                    let target = if j == k {
                        &mut neighbor.diagonal
                    } else {
                        neighbor.edges.entry(k).or_default()
                    };
                    target.add(-multiplier * y);
                }
                requeue(j, neighbor, &mut queue);
            }
            remaining -= 1;
            forward.push(ForwardOp::Scalar { slot: i, updates });
            recovery.push(Recovery::Scalar(Step {
                slot: i,
                diagonal: pivot,
                rhs_slot: i,
                edges,
            }));
        }
        let core = if remaining > 0 {
            core::prepare(&rows, limit)?
        } else {
            Vec::new()
        };
        let max_dense_order = core.iter().map(CoreBlock::dense_order).max().unwrap_or(0);
        let max_band_order = core.iter().map(CoreBlock::band_order).max().unwrap_or(0);
        Ok(Self {
            free: free.to_vec(),
            scales,
            forward,
            core,
            recovery,
            max_dense_order,
            max_band_order,
        })
    }

    pub(super) fn solve_into(
        &self,
        currents: impl Fn(usize) -> Complex64,
        volts: &mut [ElectricPotential<Complex64>],
        rhs_buf: &mut [PhasorSum],
        dense_rhs: &mut [f64],
        dense_x: &mut [f64],
        band_rhs: &mut [Complex64],
    ) -> Result<(), Box<dyn Error>> {
        let n = self.free.len();
        debug_assert!(rhs_buf.len() >= n);
        let rhs_buf = &mut rhs_buf[..n];
        for ((dst, &node), &scale) in rhs_buf.iter_mut().zip(&self.free).zip(&self.scales) {
            *dst = PhasorSum::default();
            let z = currents(node);
            dst.add(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?));
        }
        for op in &self.forward {
            op.apply(&self.free, rhs_buf, volts)?;
        }
        for block in &self.core {
            block.solve_into(&self.free, rhs_buf, volts, dense_rhs, dense_x, band_rhs)?;
        }
        for step in self.recovery.iter().rev() {
            step.apply(&self.free, rhs_buf, volts)?;
        }
        Ok(())
    }
}

// A bounded-degree neighbor may now admit a stable leaf row interchange.
// Reconsider its incident rows too; the work per successful reduction is
// bounded, even when a high-degree articulation is being pruned.
fn requeue(i: usize, row: &Row, queue: &mut VecDeque<usize>) {
    if row.edges.len() <= 2 {
        queue.push_back(i);
    }
    if row.edges.len() <= row_pivot::MAX_NEIGHBOR_DEGREE {
        queue.extend(row.edges.keys().copied());
    }
}
