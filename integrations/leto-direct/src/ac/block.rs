//! Dense factor of the real representation of row-equilibrated complex admittances.
use super::scaling::{row_scale, scaled};
use crate::PivotedLu;
use electra_ac::{Complex64, ElectricPotential};
use electra_circuit::AcSystem;
use std::error::Error;

pub(super) struct Factor {
    lu: PivotedLu,
    scales: Vec<f64>,
}

impl Factor {
    pub(super) fn new(
        system: &AcSystem,
        free: &[usize],
        slots: &[usize],
    ) -> Result<Self, Box<dyn Error>> {
        let order = 2 * free.len();
        let mut matrix = vec![0.; order * order];
        let mut scales = Vec::with_capacity(free.len());
        for (r, &i) in free.iter().enumerate() {
            let scale = row_scale(system, i)?;
            for (j, y) in system.row(i) {
                let c = slots[j];
                let z = y.into_base();
                let a = scaled(z.re, scale)?;
                let b = scaled(z.im, scale)?;
                put(&mut matrix, order, r, c, a, b);
            }
            scales.push(scale);
        }
        let lu = PivotedLu::from_values(order, matrix)?;
        Ok(Self { lu, scales })
    }

    pub(super) fn solve(
        &self,
        currents: &[Complex64],
        free: &[usize],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        let mut rhs = Vec::with_capacity(2 * free.len());
        for (&i, &scale) in free.iter().zip(&self.scales) {
            rhs.push(scaled(currents[i].re, scale)?);
            rhs.push(scaled(currents[i].im, scale)?);
        }
        solve_pairs(&self.lu, &rhs, |slot| free[slot], volts)
    }
}

/// Solve for one voltage from each pair of unknowns.
pub(super) fn solve_pairs(
    lu: &PivotedLu,
    rhs: &[f64],
    node: impl Fn(usize) -> usize,
    volts: &mut [ElectricPotential<Complex64>],
) -> Result<(), Box<dyn Error>> {
    let mut x = vec![0.; rhs.len()];
    lu.solve(rhs, &mut x)?;
    for (slot, pair) in x.chunks_exact(2).enumerate() {
        if !pair[0].is_finite() || !pair[1].is_finite() {
            return Err("nonfinite AC voltage".into());
        }
        volts[node(slot)] = ElectricPotential::from_base(Complex64::new(pair[0], pair[1]));
    }
    Ok(())
}

pub(super) fn put(matrix: &mut [f64], order: usize, r: usize, c: usize, a: f64, b: f64) {
    let k = 2 * r * order + 2 * c;
    matrix[k] = a;
    matrix[k + 1] = -b;
    matrix[k + order] = b;
    matrix[k + order + 1] = a;
}
