//! Compile independent voltage constraints once, retaining original node and part identities.
mod connectivity;
pub(crate) use connectivity::{Groups, Islands, Loose, floating_node};
mod cycles;
mod error;
pub(crate) use error::VoltageError;
mod forest;

use crate::{ElectricPotential, Element, Part, Resistor};
pub(crate) use forest::Forest;

#[derive(Debug)]
pub(crate) enum Constraints {
    Grounded(Vec<Option<ElectricPotential>>),
    Coupled(Forest),
    General,
}

pub(super) fn ideal_volts(element: Element) -> Option<ElectricPotential> {
    match element {
        Element::Voltage { volts } => Some(volts),
        Element::Inductor { .. } => Some(ElectricPotential::default()),
        _ => None,
    }
}

impl Constraints {
    /// Only independent ideal-source loops need a parse-time diagnostic on the MNA path.
    /// Keep the reduced topology out of controlled-source decks. A loop with an inductor has
    /// currents over time, but no unique ones at DC, where `shorts` counts it as a fault.
    pub fn general(nodes: usize, parts: &[Part], shorts: bool) -> Result<Self, VoltageError> {
        let mut links: Vec<_> = (0..nodes).collect();
        for p in parts {
            let short = shorts && matches!(p.element, Element::Inductor { .. });
            if (short || matches!(p.element, Element::Voltage { .. }))
                && !connectivity::join(&mut links, p.positive, p.negative)
            {
                return Forest::compile(nodes, parts, &[]).map(|_| Self::General);
            }
        }
        Ok(Self::General)
    }
    pub fn compile(
        nodes: usize,
        parts: &[Part],
        branches: &[Resistor],
    ) -> Result<Self, VoltageError> {
        let mut fixed = vec![None; nodes];
        fixed[0] = Some(ElectricPotential::default());
        for part in parts {
            if let Element::Voltage { volts, .. } = part.element {
                let node = part.positive.max(part.negative);
                if (part.positive != 0 && part.negative != 0)
                    || fixed[node].replace(part.step_to(node, volts)).is_some()
                {
                    drop(fixed);
                    return Forest::compile(nodes, parts, branches).map(Self::Coupled);
                }
            }
        }
        Ok(Self::Grounded(fixed))
    }
}

impl Part {
    /// Signed voltage increment on walking from the other terminal to this node.
    pub(crate) fn step_to(&self, node: usize, voltage: ElectricPotential) -> ElectricPotential {
        if node == self.positive {
            voltage
        } else {
            -voltage
        }
    }
}
