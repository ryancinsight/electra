//! Normalize KCL rows and branch-current unknowns at the numerical boundary.
mod coefficients;
mod control;
mod islands;
mod operator;
pub(super) mod rank;
mod residual;
mod rhs;
use super::{MnaError, linear::Host};
use crate::{Circuit, ElectricCurrent, ElectricPotential, constraints};
use control::{Couplings, Signal};
pub(super) use residual::{Refined, two_product};
pub(super) use rhs::Drive;
pub(super) const VOLT: ElectricPotential = ElectricPotential::from_base(1.);

/// Largest power of two that does not exceed a positive size. Smaller sizes than the
/// normal range come back unchanged.
///
/// Rows are divided by powers of two only. The division is then exact, and a part puts
/// the same current into both of its nodes. With any other unit the two rows round it
/// differently, and the difference leaks into nodes of high impedance.
pub(in crate::analysis) fn power_of_two(size: f64) -> f64 {
    if size.is_normal() {
        f64::from_bits(size.to_bits() & f64::INFINITY.to_bits())
    } else {
        size
    }
}

fn unit_for(current: ElectricCurrent) -> ElectricCurrent {
    ElectricCurrent::from_base(power_of_two(current.abs().into_base()))
}

fn normalized(current: ElectricCurrent, unit: ElectricCurrent) -> Result<f64, MnaError> {
    let value = (current / unit).into_base();
    if !value.is_finite() || (value == 0. && current != ElectricCurrent::default()) {
        return Err(MnaError::Arithmetic);
    }
    Ok(value)
}

struct Stamp {
    a: usize,
    b: usize,
    at_a: f64,
    at_b: f64,
}
impl Stamp {
    fn new(
        a: usize,
        b: usize,
        current: ElectricCurrent,
        units: &[ElectricCurrent],
    ) -> Result<Self, MnaError> {
        let coefficient = |n: usize| {
            if n == 0 {
                Ok(0.)
            } else {
                normalized(current, units[n])
            }
        };
        Ok(Self {
            a,
            b,
            at_a: coefficient(a)?,
            at_b: coefficient(b)?,
        })
    }
}

pub(in crate::analysis) struct Source {
    pub part: usize,
    pub current_unit: ElectricCurrent,
    stamp: Stamp,
}

pub(in crate::analysis) struct System {
    resistors: Vec<Stamp>,
    pub sources: Vec<Source>,
    units: Vec<ElectricCurrent>,
    controls: Couplings,
    /// Controlled sources can make the equations dependent.
    pub controlled: bool,
    islands: constraints::Islands,
}

impl System {
    /// Normalize the parts of a circuit. `links` are pairs of nodes that further devices
    /// connect; they count as paths to the reference.
    pub fn new(c: &Circuit, max_order: usize, links: &[[usize; 2]]) -> Result<Self, MnaError> {
        Self::with_loose(c, max_order, links, None)
    }

    /// The same with the sums of the islands that the branches for which `loose` holds connect to
    /// the rest.
    pub fn with_loose(
        c: &Circuit,
        max_order: usize,
        links: &[[usize; 2]],
        loose: Option<&dyn Fn(usize) -> bool>,
    ) -> Result<Self, MnaError> {
        let count = c.parts.iter().filter(|p| c.voltage_output(p)).count();
        let order = c.names.len() - 1 + count;
        if order > max_order {
            return Err(MnaError::DirectOrder {
                order,
                limit: max_order,
            });
        }
        // A controlled source can fix the voltage of a node without a path to it.
        let mut islands = constraints::Islands::default();
        if c.controlled.is_empty() || loose.is_some() {
            let (floating, found) = constraints::floating_node(c, links, loose);
            if let (Some(node), true) = (floating, c.controlled.is_empty()) {
                return Err(MnaError::Floating(node));
            }
            islands = found;
        }
        let mut units = vec![ElectricCurrent::default(); c.names.len()];
        for r in &c.branches {
            let amps = unit_for(r.conductance * VOLT);
            for n in [r.from, r.to] {
                if n != 0 {
                    units[n] = units[n].max(amps);
                }
            }
        }
        // Choose all branch units from the passive network before changing any row units.
        let mut source_units = Vec::with_capacity(count);
        for (index, p) in c.parts.iter().enumerate() {
            if c.voltage_output(p) {
                let mut scale = units[p.positive].max(units[p.negative]);
                if scale == ElectricCurrent::default() {
                    scale = ElectricCurrent::from_base(1.);
                }
                source_units.push((index, scale));
            }
        }
        for &(index, scale) in &source_units {
            let p = &c.parts[index];
            for n in [p.positive, p.negative] {
                if n != 0 {
                    units[n] = units[n].max(scale);
                }
            }
        }
        let controls = Couplings::prepare(c, &mut units, &source_units)?;
        if !links.is_empty() {
            // Only devices meet at such a node.
            for unit in &mut units[1..] {
                if *unit == ElectricCurrent::default() {
                    *unit = ElectricCurrent::from_base(1.);
                }
            }
        }
        let mut resistors = Vec::with_capacity(c.branches.len());
        for r in &c.branches {
            resistors.push(Stamp::new(r.from, r.to, r.conductance * VOLT, &units)?);
        }
        let mut sources = Vec::with_capacity(count);
        for (part, current_unit) in source_units {
            let p = &c.parts[part];
            sources.push(Source {
                part,
                current_unit,
                stamp: Stamp::new(p.positive, p.negative, current_unit, &units)?,
            });
        }
        Ok(Self {
            controls,
            controlled: c.requires_mna(),
            resistors,
            sources,
            units,
            islands,
        })
    }

    /// Take new values of the same parts. Rows and branches keep their units.
    pub fn refresh(&mut self, c: &Circuit) -> Result<(), MnaError> {
        for (stamp, r) in self.resistors.iter_mut().zip(&c.branches) {
            *stamp = Stamp::new(r.from, r.to, r.conductance * VOLT, &self.units)?;
        }
        let sources = &self.sources;
        self.controls
            .fill(c, &self.units, |s| sources[s].current_unit)
    }

    /// Weight of the output voltage in the row of a voltage-defined branch, which is not one
    /// for a controlled source of high gain.
    pub fn output_weight(&self, branch: usize) -> f64 {
        let row = self.node_count() + branch;
        let controls = &self.controls.voltages;
        controls
            .binary_search_by_key(&row, |v| v.row)
            .map_or(1., |at| controls[at].output_weight)
    }

    pub fn node_count(&self) -> usize {
        self.units.len()
    }

    /// Current that one unit in the row of a node stands for.
    pub fn unit(&self, node: usize) -> f64 {
        self.units[node].into_base()
    }
}
