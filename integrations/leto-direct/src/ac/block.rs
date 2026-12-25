//! Row equilibration and cached dense real LU blocks for complex admittance components.
use super::{
    residual::{self, loses_digits, size},
    scaling::{row_scale, scaled},
};
use crate::PivotedLu;
use electra_ac::{Complex64, ElectricPotential};
use electra_circuit::AcSystem;
use std::error::Error;

pub(super) struct DenseBlock {
    free: Vec<usize>,
    scales: Vec<f64>,
    factor: PivotedLu,
}

impl DenseBlock {
    pub fn prepare(
        system: &AcSystem,
        free: Vec<usize>,
        slots: &[usize],
    ) -> Result<Self, Box<dyn Error>> {
        let order = 2 * free.len();
        let mut matrix = vec![0.; order * order];
        let mut scales = Vec::with_capacity(free.len());
        for (r, &i) in free.iter().enumerate() {
            let scale = row_scale(system, i)?;
            scales.push(scale);
            for (j, y) in system.row(i) {
                let c = slots[j];
                let z = y.into_base();
                let a = scaled(z.re, scale)?;
                let b = scaled(z.im, scale)?;
                put(&mut matrix, order, r, c, a, b);
            }
        }
        let factor = PivotedLu::from_values(order, matrix)?;
        Ok(Self {
            free,
            scales,
            factor,
        })
    }

    pub fn order(&self) -> usize {
        2 * self.free.len()
    }

    /// Size in real numbers.
    pub fn size(&self) -> usize {
        self.order() * (self.order() + 2)
    }

    /// Whether the rounding of the voltages can matter for a node. The largest coefficient of a
    /// scaled row is one, so the voltage alone rules most nodes out before a look at their rows.
    pub fn in_doubt(&self, system: &AcSystem, volts: &[ElectricPotential<Complex64>]) -> bool {
        let nodes = self.free.iter().zip(&self.scales);
        let open = nodes.filter(|&(&node, &scale)| {
            loses_digits(4. * scale * size(volts[node].into_base()), 0.)
        });
        residual::in_doubt(system, open.map(|(&node, _)| node), volts)
    }

    pub fn free(&self) -> &[usize] {
        &self.free
    }

    pub fn solve_into(
        &self,
        currents: impl Fn(usize) -> Complex64,
        volts: &mut [ElectricPotential<Complex64>],
        rhs: &mut [f64],
        x: &mut [f64],
    ) -> Result<(), Box<dyn Error>> {
        let order = self.order();
        debug_assert!(rhs.len() >= order && x.len() >= order);
        let rhs = &mut rhs[..order];
        let x = &mut x[..order];
        for (r, (&i, &scale)) in self.free.iter().zip(&self.scales).enumerate() {
            let z = currents(i);
            rhs[2 * r] = scaled(z.re, scale)?;
            rhs[2 * r + 1] = scaled(z.im, scale)?;
        }
        self.factor.solve(rhs, x)?;
        for (pair, &node) in x.chunks_exact(2).zip(&self.free) {
            if !pair[0].is_finite() || !pair[1].is_finite() {
                return Err("nonfinite AC voltage".into());
            }
            volts[node] = ElectricPotential::from_base(Complex64::new(pair[0], pair[1]));
        }
        Ok(())
    }
}

pub(super) fn put(matrix: &mut [f64], order: usize, r: usize, c: usize, a: f64, b: f64) {
    let k = 2 * r * order + 2 * c;
    matrix[k] = a;
    matrix[k + 1] = -b;
    matrix[k + order] = b;
    matrix[k + order + 1] = a;
}
