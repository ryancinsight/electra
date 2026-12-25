mod offsets;
mod projection;
mod sweep;

use super::{Excitation, voltage};
use crate::analysis::excitation::{CurrentSum, stamp_currents};
use crate::{
    Circuit, ElectricCurrent, ElectricPotential, Element, SolveError, constraints::Forest,
};
use offsets::Offsets;

/// Root potential plus a tree offset recovers every original node voltage.
pub(super) struct Supernodes<'a> {
    pub forest: &'a Forest,
    offsets: Offsets,
    voltage_sweep: Option<sweep::VoltageSweep<'a>>,
    imbalance: Vec<CurrentSum>,
    /// What the rounding of each original node voltage leaves out. Valid after `start`.
    low: Vec<ElectricPotential>,
    /// Current into each group that would balance its root after a refused projection.
    pub missing: Vec<ElectricCurrent>,
}

impl<'a> Supernodes<'a> {
    pub fn prepare(
        c: &'a Circuit,
        forest: &'a Forest,
        swept: Option<usize>,
        mut rhs: Vec<CurrentSum>,
    ) -> Result<(Self, Vec<CurrentSum>), SolveError> {
        let voltage_sweep = swept
            .filter(|&i| matches!(c.parts[i].element, Element::Voltage { .. }))
            .map(|source| sweep::VoltageSweep::new(c, forest, source));
        let n = c.names.len();
        let mut state = Self {
            forest,
            offsets: Offsets::new(n),
            voltage_sweep,
            imbalance: vec![CurrentSum::default(); n],
            low: vec![ElectricPotential::default(); n],
            missing: vec![ElectricCurrent::default(); forest.roots.len()],
        };
        if state.voltage_sweep.is_none() {
            state
                .offsets
                .update(forest, c, None, 0..forest.tree.len())?;
            state.offsets.stamp(forest, &c.branches, &mut rhs);
            if rhs.iter().any(|i| !i.value().as_base().is_finite()) {
                return Err(SolveError::Arithmetic);
            }
        }
        Ok((state, rhs))
    }

    pub fn set_voltage(
        &mut self,
        c: &Circuit,
        excitation: Excitation,
        rhs: &mut [ElectricCurrent],
    ) -> Result<(), SolveError> {
        self.voltage_sweep
            .as_mut()
            .ok_or(SolveError::InvalidInput)?
            .apply(
                c,
                self.forest,
                &mut self.offsets,
                excitation,
                &mut self.imbalance[..rhs.len()],
                rhs,
            )
    }
}
