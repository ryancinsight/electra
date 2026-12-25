//! Map the remaining sparse rows into Leto's bounded real pivoted LU or a complex band.
mod band;
mod ordering;
use super::Row;
use crate::{
    PivotedLu,
    ac::{MOST_KEPT, block},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use std::error::Error;

/// Factor of one connected part of the remaining rows.
pub(super) struct Block {
    /// Rows in the order of the factor.
    nodes: Vec<usize>,
    factor: Factor,
}

enum Factor {
    Dense(PivotedLu),
    Band(band::Factor),
}

/// Factor and solve each part. The parts are returned while `kept`, the count of their numbers,
/// is below its bound.
pub(super) fn solve(
    rows: &[Option<Row>],
    currents: &[PhasorSum],
    free: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
    limit: usize,
    kept: &mut usize,
) -> Result<Option<Vec<Block>>, Box<dyn Error>> {
    let mut slots = vec![usize::MAX; rows.len()];
    let mut nodes = Vec::new();
    let mut blocks = Some(Vec::new());
    for start in 0..rows.len() {
        if rows[start].is_none() || slots[start] != usize::MAX {
            continue;
        }
        ordering::visit(rows, start, &mut slots, &mut nodes);
        let (factor, size) = if nodes.len() <= limit {
            let order = 2 * nodes.len();
            (Factor::Dense(dense(rows, &slots, &nodes)?), order * order)
        } else {
            let band = band::Factor::new(rows, &mut slots, &mut nodes)?;
            let size = band.size();
            (Factor::Band(band), size)
        };
        let block = Block {
            nodes: std::mem::take(&mut nodes),
            factor,
        };
        block.solve(currents, free, volts)?;
        if *kept >= MOST_KEPT {
            blocks = None;
        }
        if let Some(blocks) = &mut blocks {
            *kept += size;
            blocks.push(block);
        }
    }
    Ok(blocks)
}

impl Block {
    pub(super) fn solve(
        &self,
        currents: &[PhasorSum],
        free: &[usize],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        let totals = self.nodes.iter().map(|&node| currents[node].total());
        match &self.factor {
            Factor::Dense(lu) => {
                let rhs: Vec<_> = totals.flat_map(|z| [z.re, z.im]).collect();
                block::solve_pairs(lu, &rhs, |slot| free[self.nodes[slot]], volts)
            }
            Factor::Band(band) => {
                let mut x: Vec<_> = totals.collect();
                band.solve(&mut x)?;
                for (&node, value) in self.nodes.iter().zip(x) {
                    volts[free[node]] = ElectricPotential::from_base(value);
                }
                Ok(())
            }
        }
    }
}

fn dense(
    rows: &[Option<Row>],
    slots: &[usize],
    nodes: &[usize],
) -> Result<PivotedLu, Box<dyn Error>> {
    let order = nodes.len() * 2;
    let mut matrix = vec![0.; order * order];
    for (i, &node) in nodes.iter().enumerate() {
        let row = rows[node].as_ref().unwrap();
        let d = row.diagonal.total();
        block::put(&mut matrix, order, i, i, d.re, d.im);
        for (&j, entry) in &row.edges {
            let z = entry.total();
            block::put(&mut matrix, order, i, slots[j], z.re, z.im);
        }
    }
    Ok(PivotedLu::from_values(order, matrix)?)
}
