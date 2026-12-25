//! Degree-limited Schur reduction with a bounded, pivoted dense remainder.
mod constraint;
mod core;
mod recovery;
mod row_pivot;
use super::{
    pivot,
    scaling::{quotient, row_scale, scaled},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use electra_circuit::AcSystem;
use recovery::{Link, Step};
use std::{
    collections::{BTreeMap, VecDeque},
    error::Error,
};

#[derive(Default)]
struct Row {
    diagonal: PhasorSum,
    edges: BTreeMap<usize, PhasorSum>,
}

pub(super) struct Factor {
    scales: Vec<f64>,
    steps: Vec<Step>,
    cores: Vec<core::Block>,
}

impl Factor {
    pub(super) fn solve(
        &self,
        currents: &[Complex64],
        free: &[usize],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        let currents = forward(&self.scales, &self.steps, currents, free, volts)?;
        for core in &self.cores {
            core.solve(&currents, free, volts)?;
        }
        recover(&self.steps, &currents, free, volts)
    }
}

/// Scale the currents of the rows and take them through the elimination.
fn forward(
    scales: &[f64],
    steps: &[Step],
    currents: &[Complex64],
    free: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
) -> Result<Vec<PhasorSum>, Box<dyn Error>> {
    let mut sums = vec![PhasorSum::default(); free.len()];
    for ((sum, &scale), &node) in sums.iter_mut().zip(scales).zip(free) {
        let z = currents[node];
        sum.add(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?));
    }
    for step in steps {
        step.forward(&mut sums, free, volts)?;
    }
    Ok(sums)
}

fn recover(
    steps: &[Step],
    currents: &[PhasorSum],
    free: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
) -> Result<(), Box<dyn Error>> {
    for step in steps.iter().rev() {
        step.recover(currents, free, volts)?;
    }
    Ok(())
}

/// Factor and solve one component. `kept` counts the numbers in the dense and band cores that
/// stay in memory. Returns `None` if they reach their bound.
pub(super) fn solve(
    system: &AcSystem,
    currents: &[Complex64],
    free: &[usize],
    slots: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
    limit: usize,
    kept: &mut usize,
) -> Result<Option<Factor>, Box<dyn Error>> {
    let mut rows = Vec::with_capacity(free.len());
    let mut scales = Vec::with_capacity(free.len());
    let mut queue = VecDeque::new();
    for (slot, &node) in free.iter().enumerate() {
        let mut row = Row::default();
        let scale = row_scale(system, node)?;
        let normalize = |z: Complex64| -> Result<Complex64, Box<dyn Error>> {
            Ok(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?))
        };
        scales.push(scale);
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
    let mut steps = Vec::new();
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
            steps.push(constraint::eliminate(i, &mut rows, &mut queue));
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
            if let Some(step) = row_pivot::try_eliminate(i, &mut rows, &mut queue) {
                steps.push(step);
                remaining -= 1;
            }
            continue;
        }
        let row = rows[i].take().unwrap();
        let mut links = [None; 2];
        for (link, (&j, y)) in links.iter_mut().zip(&row.edges) {
            let incoming = rows[j].as_mut().unwrap().edges.remove(&i).unwrap().total();
            *link = Some(Link {
                slot: j,
                out: y.total(),
                factor: quotient(incoming, pivot)?,
            });
        }
        for &Link {
            slot: j, factor, ..
        } in links.iter().flatten()
        {
            let neighbor = rows[j].as_mut().unwrap();
            for &Link { slot: k, out, .. } in links.iter().flatten() {
                let target = if j == k {
                    &mut neighbor.diagonal
                } else {
                    neighbor.edges.entry(k).or_default()
                };
                target.add(-factor * out);
            }
            requeue(j, neighbor, &mut queue);
        }
        remaining -= 1;
        steps.push(Step::Scalar {
            slot: i,
            pivot,
            links,
        });
    }
    let sums = forward(&scales, &steps, currents, free, volts)?;
    let cores = if remaining > 0 {
        core::solve(&rows, &sums, free, volts, limit, kept)?
    } else {
        Some(Vec::new())
    };
    recover(&steps, &sums, free, volts)?;
    Ok(cores.map(|cores| Factor {
        scales,
        steps,
        cores,
    }))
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
