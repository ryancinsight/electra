//! Eliminated rows, replayed on the currents and then on the voltages in reverse order.
use super::quotient;
use electra_ac::{Complex64, ElectricPotential, PhasorSum};
use std::error::Error;

/// Another row that an elimination changes.
#[derive(Clone, Copy)]
pub(super) struct Link {
    pub(super) slot: usize,
    /// Coefficient of the other node in the eliminated row.
    pub(super) out: Complex64,
    /// Share of the eliminated current, or of the known voltage, that the other row takes.
    pub(super) factor: Complex64,
}

pub(super) enum Step {
    /// The row of `slot` gives its own voltage.
    Scalar {
        slot: usize,
        pivot: Complex64,
        links: [Option<Link>; 2],
    },
    /// The row of `leaf` gives the voltage of `parent`, whose row gives the one of `leaf`.
    Constraint {
        leaf: usize,
        parent: usize,
        to_parent: Complex64,
        parent_diagonal: Complex64,
        pivot: Complex64,
        links: Vec<Link>,
    },
    /// The row of `parent` gives the voltage of `leaf`, and the two rows change places.
    PivotedLeaf {
        leaf: usize,
        parent: usize,
        pivot: Complex64,
        multiplier: Complex64,
        edges: Vec<(usize, Complex64)>,
    },
}

type Volts = [ElectricPotential<Complex64>];

impl Step {
    /// Carry the current of the eliminated rows into the others.
    pub(super) fn forward(
        &self,
        currents: &mut [PhasorSum],
        free: &[usize],
        volts: &mut Volts,
    ) -> Result<(), Box<dyn Error>> {
        match self {
            Self::Scalar { slot, links, .. } => {
                let own = currents[*slot].total();
                for link in links.iter().flatten() {
                    currents[link.slot].add(-link.factor * own);
                }
            }
            Self::Constraint {
                leaf,
                parent,
                to_parent,
                parent_diagonal,
                links,
                ..
            } => {
                let known = quotient(currents[*leaf].total(), *to_parent)?;
                volts[free[*parent]] = ElectricPotential::from_base(known);
                currents[*parent].add(-*parent_diagonal * known);
                for link in links {
                    currents[link.slot].add(-link.factor * known);
                }
            }
            Self::PivotedLeaf {
                leaf,
                parent,
                multiplier,
                ..
            } => {
                let (weak, strong) = (currents[*leaf].total(), currents[*parent].total());
                let (mut kept, mut reduced) = (PhasorSum::default(), PhasorSum::default());
                kept.add(strong);
                reduced.add(weak);
                reduced.add(-*multiplier * strong);
                (currents[*leaf], currents[*parent]) = (kept, reduced);
            }
        }
        Ok(())
    }

    /// Find the voltage of the eliminated row from its neighbours.
    pub(super) fn recover(
        &self,
        currents: &[PhasorSum],
        free: &[usize],
        volts: &mut Volts,
    ) -> Result<(), Box<dyn Error>> {
        let pairs = |link: &Link| (link.slot, link.out);
        let (slot, pivot, value) = match self {
            Self::Scalar { slot, pivot, links } => {
                let edges = links.iter().flatten().map(pairs);
                (slot, pivot, rest(currents[*slot], edges, free, volts))
            }
            Self::Constraint {
                leaf,
                parent,
                pivot,
                links,
                ..
            } => {
                let edges = links.iter().map(pairs);
                (leaf, pivot, rest(currents[*parent], edges, free, volts))
            }
            Self::PivotedLeaf {
                leaf, pivot, edges, ..
            } => {
                let edges = edges.iter().copied();
                (leaf, pivot, rest(currents[*leaf], edges, free, volts))
            }
        };
        volts[free[*slot]] = ElectricPotential::from_base(quotient(value, *pivot)?);
        Ok(())
    }
}

/// Current of a row that its other nodes leave to the eliminated one.
fn rest(
    current: PhasorSum,
    edges: impl Iterator<Item = (usize, Complex64)>,
    free: &[usize],
    volts: &Volts,
) -> Complex64 {
    let mut sum = PhasorSum::default();
    sum.add(current.total());
    for (slot, y) in edges {
        sum.add(-y * volts[free[slot]].into_base());
    }
    sum.total()
}
