//! Sums of the equations of islands, the sets of nodes that only loose parts connect to the rest.
//!
//! In a short step the conductance of an inductor is far below those of a small resistance or of
//! the charge of a diode. Where only inductors lead away from a set of nodes, elimination
//! subtracts the large ones from each other, and what should be left are those of the inductors.
//! One node of each island therefore has the sum of the equations of all its nodes in place of its
//! own. Everything inside cancels in that sum and is never added to it.
use super::{Refined, Signal, Stamp, System, normalized, operator::Equations, residual::Remainder};
use crate::analysis::excitation::CurrentSum;
use crate::{Circuit, Element, MnaError, constraints::Islands};

/// Takes the currents of the parts that leave an island, by the number of the island and not of the
/// node, in units of ampere.
struct Leaving<'a, F> {
    system: &'a System,
    /// Gets the island, the signal and the current for one unit of it.
    take: F,
}

impl<F: FnMut(usize, Signal, f64)> Equations for Leaving<'_, F> {
    #[inline]
    fn inject(&mut self, stamp: &Stamp, signal: Signal) {
        let Self { system, take } = self;
        let [a, b] = [stamp.a, stamp.b].map(|node| system.islands.of(node));
        if a != b {
            // Units are powers of two.
            if a != 0 {
                take(a, signal, stamp.at_a * system.unit(stamp.a));
            }
            if b != 0 {
                take(b, signal, -stamp.at_b * system.unit(stamp.b));
            }
        }
    }
    fn voltage(&mut self, _: usize, _: Signal, _: f64) {}
}

impl System {
    /// Islands of the circuit, if it was asked for them.
    pub(in crate::analysis::mna) fn islands(&self) -> &Islands {
        &self.islands
    }

    /// Coefficients of the sums by row and column, in an order that does not change.
    pub(in crate::analysis::mna) fn island_coefficients(
        &self,
        mut visit: impl FnMut(usize, usize, f64),
    ) {
        if self.islands.is_empty() {
            return;
        }
        let take = |island: usize, signal: Signal, weight: f64| {
            let row = self.islands.nodes[island - 1];
            let weight = weight / self.unit(row);
            signal.coefficients(|column, sign| {
                if column != 0 {
                    visit(row, column, sign * weight);
                }
            });
        };
        self.stamp(&mut Leaving { system: self, take });
    }

    /// Put the sums of the sources that leave the islands in place of those of their nodes.
    pub(super) fn sum_injections(
        &self,
        c: &Circuit,
        rhs: &mut [f64],
        injections: &mut [CurrentSum],
    ) -> Result<(), MnaError> {
        if self.islands.is_empty() {
            return Ok(());
        }
        for &row in &self.islands.nodes {
            injections[row] = CurrentSum::default();
        }
        for part in &c.parts {
            if let Element::Current { amperes } = part.element {
                self.inject_island([part.positive, part.negative], amperes, injections);
            }
        }
        for &row in &self.islands.nodes {
            rhs[row] = normalized(injections[row].value(), self.units[row])?;
        }
        Ok(())
    }

    /// Add a current through a part to the sums of the islands that it leaves.
    fn inject_island(
        &self,
        [from, to]: [usize; 2],
        amperes: crate::ElectricCurrent,
        injections: &mut [CurrentSum],
    ) {
        let [a, b] = [from, to].map(|node| self.islands.of(node));
        if a != b {
            for (island, amperes) in [(a, -amperes), (b, amperes)] {
                if island != 0 {
                    injections[self.islands.nodes[island - 1]].add(amperes);
                }
            }
        }
    }

    /// Add a current through a part to the sums for the right-hand sides of its nodes, or of the
    /// islands that stand for them.
    #[inline]
    pub(in crate::analysis::mna) fn inject(
        &self,
        ends: [usize; 2],
        amperes: crate::ElectricCurrent,
        injections: &mut [CurrentSum],
    ) {
        if self.islands.is_empty() {
            injections[ends[0]].add(-amperes);
            injections[ends[1]].add(amperes);
            return;
        }
        for (node, amperes) in ends.into_iter().zip([-amperes, amperes]) {
            let island = self.islands.of(node);
            if island == 0 || self.islands.nodes[island - 1] != node {
                injections[node].add(amperes);
            }
        }
        self.inject_island(ends, amperes, injections);
    }

    /// Put the remainders of the sums in place of those of their nodes.
    pub(super) fn island_residual(
        &self,
        x: &Refined,
        rhs: &[f64],
        out: &mut [f64],
        carry: &mut [f64],
    ) {
        for &row in &self.islands.nodes {
            (out[row], carry[row]) = (rhs[row], 0.);
        }
        let mut remainder = Remainder { x, out, carry };
        let take = |island: usize, signal: Signal, weight: f64| {
            let row = self.islands.nodes[island - 1];
            remainder.subtract(row, signal, weight / self.unit(row));
        };
        self.stamp(&mut Leaving { system: self, take });
    }

    /// Put the sums of the values of the nodes of each island, each in the unit of its row, in
    /// place of that of its first one.
    pub(in crate::analysis::mna) fn sum_islands(&self, values: &mut [f64]) {
        if self.islands.is_empty() {
            return;
        }
        for &row in &self.islands.nodes {
            values[row] *= self.unit(row);
        }
        for node in 1..self.node_count() {
            let island = self.islands.of(node);
            if island != 0 && self.islands.nodes[island - 1] != node {
                values[self.islands.nodes[island - 1]] += values[node] * self.unit(node);
            }
        }
        for &row in &self.islands.nodes {
            values[row] /= self.unit(row);
        }
    }
}
