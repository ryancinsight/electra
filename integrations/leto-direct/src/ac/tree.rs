//! Leaf-to-root Schur elimination on a breadth-first ordered admittance tree.
use super::{
    pivot,
    residual::{loses_digits, size},
    scaling::{quotient, row_scale, scaled},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use electra_circuit::AcSystem;
use std::error::Error;

#[derive(Default, Clone, Copy)]
struct BuildRow {
    parent: Option<usize>,
    to_parent: Complex64,
    /// Coefficient of this node in the row of its parent, then the multiplier that removes it.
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

    /// Size in real numbers.
    pub fn size(&self) -> usize {
        self.rows.len() * (size_of::<CachedRow>() / size_of::<f64>() + 2)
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
            build[r].from_parent = multiplier;
        }
        if !pivot::accepts(build[0].diagonal.total(), []) {
            return Ok(None);
        }
        // The shorter rows take the place of the others in memory.
        let rows = build
            .into_iter()
            .map(|row| CachedRow {
                parent: row.parent,
                to_parent: row.to_parent,
                multiplier: row.from_parent,
                diagonal: row.diagonal.total(),
            })
            .collect();

        Ok(Some(Self {
            free: free.to_vec(),
            scales,
            rows,
        }))
    }

    /// Whether the rounding of the voltages can matter for a node. The largest coefficient of a
    /// scaled row is one, and a node carries at least twice the current of one branch.
    pub fn in_doubt(&self, volts: &[ElectricPotential<Complex64>]) -> bool {
        let at = |r: usize| volts[self.free[r]].into_base();
        let mut root = 0.;
        for ((r, row), &scale) in self.rows.iter().enumerate().zip(&self.scales) {
            if let Some(p) = row.parent {
                let flow = scale * size(row.to_parent * (at(r) - at(p)));
                if p == 0 {
                    root += flow;
                }
                if loses_digits(2. * scale * size(at(r)), 2. * flow) {
                    return true;
                }
            }
        }
        loses_digits(2. * self.scales[0] * size(at(0)), 2. * root)
    }

    pub fn solve_into(
        &self,
        currents: impl Fn(usize) -> Complex64,
        volts: &mut [ElectricPotential<Complex64>],
        rhs_scratch: &mut [PhasorSum],
    ) -> Result<bool, Box<dyn Error>> {
        let n = self.rows.len();
        debug_assert!(rhs_scratch.len() >= n);
        let rhs_buf = &mut rhs_scratch[..n];
        for ((dst, &i), &scale) in rhs_buf.iter_mut().zip(&self.free).zip(&self.scales) {
            *dst = PhasorSum::default();
            let z = currents(i);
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
