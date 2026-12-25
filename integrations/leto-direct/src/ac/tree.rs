//! Leaf-to-root Schur elimination on a breadth-first ordered admittance tree.
use super::{
    pivot,
    scaling::{quotient, row_scale, scaled},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use electra_circuit::AcSystem;
use std::error::Error;

#[derive(Default, Clone, Copy)]
struct Row {
    parent: Option<usize>,
    to_parent: Complex64,
    /// Coefficient of this node in the row of its parent, then the multiplier that removes it.
    from_parent: Complex64,
    diagonal: PhasorSum,
    scale: f64,
}

/// Eliminated rows. Each one depends on its parent only.
pub(super) struct Factor(Vec<Row>);

impl Factor {
    /// `None` if the component is no tree or a pivot is too small for this order.
    pub(super) fn new(
        system: &AcSystem,
        free: &[usize],
        slots: &[usize],
    ) -> Result<Option<Self>, Box<dyn Error>> {
        let mut rows = vec![Row::default(); free.len()];
        for (r, &i) in free.iter().enumerate() {
            let scale = row_scale(system, i)?;
            rows[r].scale = scale;
            for (j, y) in system.row(i) {
                let c = slots[j];
                let z = y.into_base();
                let value = Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?);
                match c.cmp(&r) {
                    std::cmp::Ordering::Equal => rows[r].diagonal.add(value),
                    std::cmp::Ordering::Less => {
                        if rows[r].parent.replace(c).is_some() {
                            return Ok(None);
                        }
                        rows[r].to_parent = value;
                    }
                    std::cmp::Ordering::Greater => rows[c].from_parent = value,
                }
            }
        }
        for r in (1..rows.len()).rev() {
            let row = rows[r];
            let p = row
                .parent
                .expect("each non-root traversal node has an earlier neighbor");
            let diagonal = row.diagonal.total();
            if !pivot::accepts(diagonal, [row.from_parent]) {
                return Ok(None);
            }
            let Ok(multiplier) = quotient(row.from_parent, diagonal) else {
                return Ok(None);
            };
            rows[r].from_parent = multiplier;
            rows[p].diagonal.add(-multiplier * row.to_parent);
        }
        // A zero/nonfinite reduced root cannot be back-substituted.
        Ok(pivot::accepts(rows[0].diagonal.total(), []).then_some(Self(rows)))
    }

    /// An error leaves some voltages changed. Recovery can fail for this order of the rows only.
    pub(super) fn solve(
        &self,
        currents: &[Complex64],
        free: &[usize],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        let mut sums = vec![PhasorSum::default(); free.len()];
        for ((sum, row), &i) in sums.iter_mut().zip(&self.0).zip(free) {
            let z = currents[i];
            sum.add(Complex64::new(
                scaled(z.re, row.scale)?,
                scaled(z.im, row.scale)?,
            ));
        }
        for (r, row) in self.0.iter().enumerate().rev() {
            if let Some(p) = row.parent {
                let share = -row.from_parent * sums[r].total();
                sums[p].add(share);
            }
        }
        for ((row, mut rhs), &i) in self.0.iter().zip(sums).zip(free) {
            if let Some(p) = row.parent {
                rhs.add(-row.to_parent * volts[free[p]].into_base());
            }
            let voltage = quotient(rhs.total(), row.diagonal.total())?;
            volts[i] = ElectricPotential::from_base(voltage);
        }
        Ok(())
    }
}
