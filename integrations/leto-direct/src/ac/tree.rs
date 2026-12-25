//! Leaf-to-root Schur elimination on a breadth-first ordered admittance tree.
use super::{
    pivot,
    scaling::{quotient, row_scale, scaled},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use electra_circuit::AcSystem;
use std::error::Error;

#[derive(Default, Clone, Copy)]
struct BuildRow {
    parent: Option<usize>,
    to_parent: Complex64,
    from_parent: Complex64,
    diagonal: PhasorSum,
}

#[derive(Clone, Copy)]
struct CachedRow {
    parent: Option<usize>,
    to_parent: Complex64,
    multiplier: Complex64,
    diagonal: Complex64,
}

pub(super) struct TreeFactor {
    free: Vec<usize>,
    scales: Vec<f64>,
    rows: Vec<CachedRow>,
}

impl TreeFactor {
    pub fn len(&self) -> usize {
        self.free.len()
    }

    pub fn free(&self) -> &[usize] {
        &self.free
    }

    pub fn try_prepare(
        system: &AcSystem,
        free: &[usize],
        slots: &[usize],
    ) -> Result<Option<Self>, Box<dyn Error>> {
        let n = free.len();
        let mut build = vec![BuildRow::default(); n];
        let mut scales = Vec::with_capacity(n);
        for (r, &i) in free.iter().enumerate() {
            let scale = row_scale(system, i)?;
            scales.push(scale);
            let normalize = |z: Complex64| -> Result<Complex64, Box<dyn Error>> {
                Ok(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?))
            };
            for (j, y) in system.row(i) {
                let c = slots[j];
                let value = normalize(y.into_base())?;
                match c.cmp(&r) {
                    std::cmp::Ordering::Equal => build[r].diagonal.add(value),
                    std::cmp::Ordering::Less => {
                        if build[r].parent.replace(c).is_some() {
                            return Ok(None);
                        }
                        build[r].to_parent = value;
                    }
                    std::cmp::Ordering::Greater => build[c].from_parent = value,
                }
            }
        }
        let mut multipliers = vec![Complex64::default(); n];
        let mut diagonals = vec![Complex64::default(); n];
        for r in (1..n).rev() {
            let row = build[r];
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
            build[p].diagonal.add(-multiplier * row.to_parent);
            multipliers[r] = multiplier;
            diagonals[r] = diagonal;
        }
        let root_diagonal = build[0].diagonal.total();
        if !pivot::accepts(root_diagonal, []) {
            return Ok(None);
        }
        diagonals[0] = root_diagonal;

        let rows = build
            .into_iter()
            .zip(multipliers)
            .zip(diagonals)
            .map(|((row, multiplier), diagonal)| CachedRow {
                parent: row.parent,
                to_parent: row.to_parent,
                multiplier,
                diagonal,
            })
            .collect();

        Ok(Some(Self {
            free: free.to_vec(),
            scales,
            rows,
        }))
    }

    pub fn solve_into(
        &self,
        currents: &[Complex64],
        volts: &mut [ElectricPotential<Complex64>],
        rhs_scratch: &mut [PhasorSum],
    ) -> Result<bool, Box<dyn Error>> {
        let n = self.rows.len();
        debug_assert!(rhs_scratch.len() >= n);
        let rhs_buf = &mut rhs_scratch[..n];
        for ((dst, &i), &scale) in rhs_buf.iter_mut().zip(&self.free).zip(&self.scales) {
            *dst = PhasorSum::default();
            let z = currents[i];
            dst.add(Complex64::new(scaled(z.re, scale)?, scaled(z.im, scale)?));
        }
        for r in (1..n).rev() {
            let row = self.rows[r];
            let p = row.parent.unwrap();
            let value = rhs_buf[r].total();
            rhs_buf[p].add(-row.multiplier * value);
        }
        for (r, row) in self.rows.iter().enumerate() {
            let mut rhs = rhs_buf[r];
            if let Some(p) = row.parent {
                rhs.add(-row.to_parent * volts[self.free[p]].into_base());
            }
            let Ok(voltage) = quotient(rhs.total(), row.diagonal) else {
                return Ok(false);
            };
            volts[self.free[r]] = ElectricPotential::from_base(voltage);
        }
        Ok(true)
    }
}
