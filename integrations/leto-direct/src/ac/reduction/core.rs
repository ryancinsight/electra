//! Map the remaining sparse rows into Leto's bounded real pivoted LU or banded LU.
mod band;
mod ordering;
use super::Row;
use crate::{PivotedLu, ac::block};
use band::BandFactor;
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use std::error::Error;

pub(super) enum CoreBlock {
    Dense {
        nodes: Vec<usize>,
        factor: PivotedLu,
    },
    Band(BandFactor),
}

impl CoreBlock {
    pub(super) fn nodes(&self) -> &[usize] {
        match self {
            Self::Dense { nodes, .. } => nodes,
            Self::Band(band) => band.nodes(),
        }
    }

    /// Size in real numbers.
    pub(super) fn size(&self) -> usize {
        match self {
            Self::Dense { .. } => self.dense_order().pow(2),
            Self::Band(band) => band.size(),
        }
    }

    pub(super) fn dense_order(&self) -> usize {
        match self {
            Self::Dense { nodes, .. } => nodes.len() * 2,
            Self::Band(_) => 0,
        }
    }

    pub(super) fn band_order(&self) -> usize {
        match self {
            Self::Dense { .. } => 0,
            Self::Band(band) => band.order(),
        }
    }

    pub(super) fn solve_into(
        &self,
        free: &[usize],
        rhs_buf: &[PhasorSum],
        volts: &mut [ElectricPotential<Complex64>],
        dense_rhs: &mut [f64],
        dense_x: &mut [f64],
        band_rhs: &mut [Complex64],
    ) -> Result<(), Box<dyn Error>> {
        match self {
            Self::Dense { nodes, factor } => {
                let order = nodes.len() * 2;
                debug_assert!(dense_rhs.len() >= order && dense_x.len() >= order);
                let rhs = &mut dense_rhs[..order];
                let x = &mut dense_x[..order];
                for (i, &node) in nodes.iter().enumerate() {
                    let b = rhs_buf[node].total();
                    rhs[2 * i] = b.re;
                    rhs[2 * i + 1] = b.im;
                }
                factor.solve(rhs, x)?;
                for (i, &node) in nodes.iter().enumerate() {
                    let idx = 2 * i;
                    if !x[idx].is_finite() || !x[idx + 1].is_finite() {
                        return Err("nonfinite AC core solution".into());
                    }
                    volts[free[node]] =
                        ElectricPotential::from_base(Complex64::new(x[idx], x[idx + 1]));
                }
                Ok(())
            }
            Self::Band(band) => band.solve_into(free, rhs_buf, volts, band_rhs),
        }
    }
}

pub(super) fn prepare(
    rows: &[Option<Row>],
    limit: usize,
) -> Result<Vec<CoreBlock>, Box<dyn Error>> {
    let mut slots = vec![usize::MAX; rows.len()];
    let mut nodes = Vec::new();
    let mut blocks = Vec::new();
    for start in 0..rows.len() {
        if rows[start].is_none() || slots[start] != usize::MAX {
            continue;
        }
        ordering::visit(rows, start, &mut slots, &mut nodes);
        if nodes.len() <= limit {
            blocks.push(prepare_block(rows, &slots, &nodes)?);
        } else {
            blocks.push(CoreBlock::Band(BandFactor::prepare(
                rows, &mut slots, &mut nodes,
            )?));
        }
    }
    Ok(blocks)
}

fn prepare_block(
    rows: &[Option<Row>],
    slots: &[usize],
    nodes: &[usize],
) -> Result<CoreBlock, Box<dyn Error>> {
    let count = nodes.len();
    let order = count * 2;
    let mut matrix = vec![0.; order * order];
    for &node in nodes {
        let row = rows[node].as_ref().unwrap();
        let i = slots[node];
        let d = row.diagonal.total();
        block::put(&mut matrix, order, i, i, d.re, d.im);
        for (&j, entry) in &row.edges {
            let z = entry.total();
            block::put(&mut matrix, order, i, slots[j], z.re, z.im);
        }
    }
    let factor = PivotedLu::from_values(order, matrix)?;
    Ok(CoreBlock::Dense {
        nodes: nodes.to_vec(),
        factor,
    })
}
