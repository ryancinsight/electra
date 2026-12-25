use super::Supernodes;
use crate::analysis::dc::{Excitation, NetworkSolution, voltage};
use crate::analysis::excitation::{CurrentSum, PotentialSum};
use crate::{Circuit, DcResult, ElectricCurrent, ElectricPotential, SolveError, SolveOptions};

impl Supernodes<'_> {
    /// Set each original node voltage from the potential of its group, with one rounding.
    pub(in crate::analysis::dc) fn round(
        &self,
        solution: &NetworkSolution<'_>,
        output: &mut DcResult<'_>,
    ) {
        let nodes = self.forest.group.iter().zip(&self.offsets.values);
        for ((_, v), (&group, &offset)) in output.volts.iter_mut().zip(nodes) {
            *v = solution.point.potentials[group] + offset;
        }
    }

    /// Set each original node to its offset from a root at zero, without loss.
    pub(in crate::analysis::dc) fn start(&mut self, output: &mut DcResult<'_>) {
        for ((_, v), &offset) in output.volts.iter_mut().zip(&self.offsets.values) {
            *v = offset;
        }
        self.low.fill(ElectricPotential::default());
    }

    /// Add the potential of each group to its nodes, and keep what the rounding leaves out.
    pub(in crate::analysis::dc) fn add(
        &mut self,
        solution: &NetworkSolution<'_>,
        output: &mut DcResult<'_>,
    ) {
        let nodes = self.forest.group.iter().zip(&mut self.low);
        for ((_, v), (&group, low)) in output.volts.iter_mut().zip(nodes) {
            let mut sum = PotentialSum::from(*v);
            for part in solution.potential(group) {
                sum.add(part);
            }
            sum.add(*low);
            [*v, *low] = sum.parts();
        }
    }

    /// Find the original currents. `SPLIT` adds the second parts of the voltages to the drops.
    /// Returns whether every root conserves current. If not, `missing` holds the difference.
    pub(in crate::analysis::dc) fn balance<const SPLIT: bool>(
        &mut self,
        c: &Circuit,
        excitation: Excitation,
        options: SolveOptions,
        output: &mut DcResult<'_>,
    ) -> Result<bool, SolveError> {
        if output.volts.iter().any(|(_, v)| !v.as_base().is_finite()) {
            return Err(SolveError::Arithmetic);
        }
        self.imbalance.fill(CurrentSum::default());
        for (index, ((_, out), p)) in output.amperes.iter_mut().zip(&c.parts).enumerate() {
            if let Some(current) = p.passive_current(
                c,
                |a, b| {
                    let drop = output.volts[a].1 - output.volts[b].1;
                    if SPLIT {
                        drop + (self.low[a] - self.low[b])
                    } else {
                        drop
                    }
                },
                index,
                excitation,
            ) {
                *out = current;
                self.imbalance[p.positive].add(current);
                self.imbalance[p.negative].add(-current);
            }
        }
        for edge in self.forest.tree.iter().rev() {
            let p = &c.parts[edge.source];
            let applied = voltage(p, edge.source, excitation);
            let readback = output.volts[p.positive].1 - output.volts[p.negative].1;
            if !readback.as_base().is_finite()
                || (applied != ElectricPotential::default()
                    && readback == ElectricPotential::default())
                || (readback - applied).abs()
                    > ElectricPotential::from_base(1e-12) + applied.abs() * 1e-9
            {
                return Err(SolveError::Arithmetic);
            }
            let leaving = self.imbalance[edge.child].value();
            if !leaving.as_base().is_finite() {
                return Err(SolveError::Arithmetic);
            }
            output.amperes[edge.source].1 = if p.positive == edge.child {
                -leaving
            } else {
                leaving
            };
            self.imbalance[edge.parent].add(leaving);
        }
        // After leaf-to-root reaction recovery only the tree roots can have a
        // nonzero KCL residual. Most well-conditioned points pass the absolute
        // check alone, so incident-current scales are needed only on demand.
        let mut max = ElectricCurrent::default();
        for &root in &self.forest.roots {
            let r = self.imbalance[root].value();
            if !r.as_base().is_finite() {
                return Err(SolveError::Arithmetic);
            }
            if root != 0 {
                max = max.max(r.abs());
            }
        }
        output.residual_amperes = max;
        if max <= options.absolute {
            return Ok(true);
        }
        // Collect the scales in the same storage first.
        self.missing.fill(ElectricCurrent::default());
        for (p, &(_, current)) in c.parts.iter().zip(&output.amperes) {
            for node in [p.positive, p.negative] {
                let group = self.forest.group[node];
                if self.forest.roots[group] == node {
                    self.missing[group] += current.abs();
                }
            }
        }
        let mut accepted = true;
        for (group, &root) in self.forest.roots.iter().enumerate().skip(1) {
            let (scale, leaving) = (self.missing[group], self.imbalance[root].value());
            if !scale.as_base().is_finite() {
                return Err(SolveError::Arithmetic);
            }
            accepted &= leaving.abs() <= options.absolute + scale * options.relative;
            self.missing[group] = -leaving;
        }
        Ok(accepted)
    }
}
