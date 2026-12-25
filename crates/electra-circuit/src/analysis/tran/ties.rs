//! Nodes that capacitors join to each other and not to the reference.
//!
//! In a short step the capacitors tie such nodes together. The conductances that fix their
//! common potential are then small beside the storage and get lost in its rounding. The
//! factors therefore put, in each group, the sum of all current balances in place of the
//! balance of one node, the lead. The potential of the lead stands for that of the group, and
//! those of the others are taken from it. This leaves no storage in the row and the column of
//! the lead, so the conductances stay as they are at any step.
use super::super::excitation::Sum;
use crate::{Circuit, Dimensionless, Element, analysis::mna::System, constraints::Groups};

pub(super) struct Ties {
    /// Lead of the group of each unknown that belongs to one.
    leads: Vec<Option<usize>>,
    /// The nodes besides the leads, with their lead and the unit of their row over that of it.
    nodes: Vec<(usize, usize, f64)>,
}

impl Ties {
    pub fn new(circuit: &Circuit, system: &System, order: usize) -> Self {
        let mut groups = Groups::new(circuit, |e| matches!(e, Element::Capacitor { .. }));
        let ground = groups.of(0);
        let (mut leads, mut nodes) = (vec![None; order], Vec::new());
        for node in 1..system.node_count() {
            let lead = groups.of(node);
            if lead != ground && lead != node {
                // Units are powers of two, so the quotient is exact.
                let unit = system.unit(node) / system.unit(lead);
                nodes.push((node - 1, lead - 1, unit));
                leads[node - 1] = Some(lead - 1);
                leads[lead - 1] = Some(lead - 1);
            }
        }
        Self { leads, nodes }
    }

    /// Whether the storage stays in the row or the column of an unknown.
    pub fn keeps(&self, unknown: usize) -> bool {
        self.leads[unknown] != Some(unknown)
    }

    /// Entries of `G` in the new rows and columns, each position once.
    pub fn conduction(&self, system: &System) -> Vec<(usize, usize, f64)> {
        let lead = |unknown: usize| self.leads[unknown].filter(|&lead| lead != unknown);
        let mut all = Vec::new();
        system.coefficients(|row, column, value| {
            let (row, column) = (row - 1, column - 1);
            let mut add = |row, value| {
                all.push((row, column, value));
                all.extend(lead(column).map(|to| (row, to, value)));
            };
            add(row, value);
            if let Some(to) = lead(row) {
                add(to, value * (system.unit(row + 1) / system.unit(to + 1)));
            }
        });
        all.sort_by_key(|&(row, column, _)| (row, column));
        // What lies between two nodes of a group leaves its sum, without a trace of rounding.
        let sums = all.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)).map(|same| {
            let mut sum = Sum::default();
            for &(.., value) in same {
                sum.add(Dimensionless::from_base(value));
            }
            (same[0].0, same[0].1, sum.value().into_base())
        });
        sums.filter(|entry| entry.2 != 0.).collect()
    }

    /// Add the balances of each group to that of its lead.
    pub fn gather(&self, rows: &mut [f64]) {
        for &(node, lead, unit) in &self.nodes {
            rows[lead] += unit * rows[node];
        }
    }

    /// Set the potentials from those of the leads and the differences.
    pub fn spread(&self, x: &mut [f64]) {
        for &(node, lead, _) in &self.nodes {
            x[node] += x[lead];
        }
    }
}
