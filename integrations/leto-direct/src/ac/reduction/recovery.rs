//! Recover eliminated voltages in reverse elimination order.
use super::{
    quotient,
    residual::{loses_digits, size},
};
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use std::error::Error;

pub(super) struct Step<E> {
    pub(super) slot: usize,
    pub(super) diagonal: Complex64,
    pub(super) rhs_slot: usize,
    pub(super) edges: E,
}

pub(super) enum Recovery {
    Scalar(Step<[Option<(usize, Complex64)>; 2]>),
    Constraint(Step<Vec<(usize, Complex64)>>),
    PivotedLeaf(Step<Vec<(usize, Complex64)>>),
}

fn recover(
    slot: usize,
    diagonal: Complex64,
    value: Complex64,
    edges: impl Iterator<Item = (usize, Complex64)>,
    free: &[usize],
    volts: &mut [ElectricPotential<Complex64>],
) -> Result<(), Box<dyn Error>> {
    let mut rhs = PhasorSum::default();
    rhs.add(value);
    for (j, y) in edges {
        rhs.add(-y * volts[free[j]].into_base());
    }
    volts[free[slot]] = ElectricPotential::from_base(quotient(rhs.total(), diagonal)?);
    Ok(())
}

impl Recovery {
    /// Nodes of a step that changed two rows. Their own rows are gone.
    pub(super) fn changed(&self) -> Option<[usize; 2]> {
        match self {
            Self::Scalar(_) => None,
            Self::Constraint(step) | Self::PivotedLeaf(step) => Some([step.slot, step.rhs_slot]),
        }
    }

    /// Whether the rounding of the voltages can matter for the node of a scalar step. The
    /// largest coefficient of a scaled row is one, and a node carries at least twice the
    /// current of one branch.
    pub(super) fn in_doubt(
        &self,
        free: &[usize],
        scales: &[f64],
        volts: &[ElectricPotential<Complex64>],
    ) -> bool {
        let Self::Scalar(step) = self else {
            return false;
        };
        let own = volts[free[step.slot]].into_base();
        let edges = step.edges.iter().flatten();
        let flow = edges
            .map(|&(j, y)| size(y * (own - volts[free[j]].into_base())))
            .fold(0., f64::max);
        let scale = 2. * scales[step.slot];
        loses_digits(scale * size(own), scale * flow)
    }

    pub(super) fn apply(
        &self,
        free: &[usize],
        rhs_buf: &[PhasorSum],
        volts: &mut [ElectricPotential<Complex64>],
    ) -> Result<(), Box<dyn Error>> {
        match self {
            Self::Scalar(s) => recover(
                s.slot,
                s.diagonal,
                rhs_buf[s.rhs_slot].total(),
                s.edges.iter().flatten().copied(),
                free,
                volts,
            ),
            Self::Constraint(s) | Self::PivotedLeaf(s) => recover(
                s.slot,
                s.diagonal,
                rhs_buf[s.rhs_slot].total(),
                s.edges.iter().copied(),
                free,
                volts,
            ),
        }
    }
}
