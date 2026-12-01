//! Reuse the invariant prefix of the original ordered RHS assembly across voltage samples.
use super::{CurrentSum, Excitation, Forest, Offsets, stamp_currents};
use crate::{Circuit, ElectricCurrent, Element, Part, SolveError};
mod plan;
use plan::Plan;

pub(super) struct VoltageSweep<'a> {
    sources: &'a [Part],
    plan: Plan,
    initialized: bool,
}

impl<'a> VoltageSweep<'a> {
    pub(super) fn new(c: &'a Circuit, forest: &Forest, source: usize) -> Self {
        let mut currents = c
            .parts
            .iter()
            .enumerate()
            .filter_map(|(i, p)| matches!(p.element, Element::Current { .. }).then_some(i));
        let sources = match currents.next() {
            Some(first) => &c.parts[first..=currents.next_back().unwrap_or(first)],
            None => &[],
        };
        Self {
            sources,
            plan: Plan::new(c, forest, source),
            initialized: false,
        }
    }

    pub(super) fn apply(
        &mut self,
        c: &Circuit,
        forest: &Forest,
        offsets: &mut Offsets,
        excitation: Excitation,
        sums: &mut [CurrentSum],
        rhs: &mut [ElectricCurrent],
    ) -> Result<(), SolveError> {
        let first = !self.initialized;
        let tree = if first {
            0..forest.tree.len()
        } else {
            self.plan.changed_tree.clone()
        };
        offsets.update(forest, c, excitation, tree)?;
        let full = first || self.plan.prefix == 0;
        if full {
            sums.fill(CurrentSum::default());
            stamp_currents(self.sources, None, |n| forest.group[n], sums);
            offsets.stamp(forest, &c.branches[..self.plan.prefix], sums);
            for (&row, bias) in self.plan.rows.iter().zip(&mut self.plan.bias) {
                *bias = sums[row];
            }
        } else {
            let (seeded, zero) = self.plan.rows.split_at(self.plan.bias.len());
            for (&row, &bias) in seeded.iter().zip(&self.plan.bias) {
                sums[row] = bias;
            }
            for &row in zero {
                sums[row] = CurrentSum::default();
            }
        }
        offsets.stamp(forest, &c.branches[self.plan.prefix..], sums);
        if full {
            for (out, sum) in rhs.iter_mut().zip(sums) {
                *out = sum.checked()?;
            }
        } else {
            for &row in &self.plan.rows {
                rhs[row] = sums[row].checked()?;
            }
        }
        self.initialized = true;
        Ok(())
    }
}
