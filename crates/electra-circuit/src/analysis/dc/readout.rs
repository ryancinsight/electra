use super::{Excitation, NetworkSolution};
use crate::{Circuit, DcResult, ElectricCurrent, ElectricPotential, Element, Part, SourceValue};

impl Part {
    pub(in crate::analysis) fn passive_current(
        &self,
        c: &Circuit,
        drop: impl Fn(usize, usize) -> ElectricPotential,
        index: usize,
        excitation: Excitation,
    ) -> Option<ElectricCurrent> {
        match self.element {
            Element::Resistor { branch } => {
                Some(c.branches[branch].conductance * drop(self.positive, self.negative))
            }
            Element::Current { amperes } => Some(match excitation {
                Some((swept, SourceValue::Current(value))) if swept == index => value,
                _ => amperes,
            }),
            // At DC a capacitor is an open circuit and carries no current.
            Element::Capacitor { .. } => Some(ElectricCurrent::default()),
            Element::Voltage { .. } | Element::Controlled(_) | Element::Inductor { .. } => None,
        }
    }
}

impl DcResult<'_> {
    pub(super) fn grounded(
        &mut self,
        c: &Circuit,
        solution: &NetworkSolution<'_>,
        excitation: Excitation,
    ) {
        let point = solution.point;
        for ((_, out), &v) in self.volts.iter_mut().zip(&point.potentials) {
            *out = v;
        }
        for (index, ((_, out), part)) in self.amperes.iter_mut().zip(&c.parts).enumerate() {
            *out = part
                .passive_current(c, |a, b| solution.drop(a, b), index, None)
                .unwrap_or_else(|| {
                    if part.negative == 0 {
                        -point.reactions[part.positive]
                    } else {
                        point.reactions[part.negative]
                    }
                });
        }
        if let Some((index, SourceValue::Current(current))) = excitation {
            self.amperes[index].1 = current;
        }
        self.residual_amperes = point.max_residual;
        self.sweeps = point.sweeps;
    }
}
