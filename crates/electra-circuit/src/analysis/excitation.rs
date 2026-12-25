//! Physical source orientation and prescribed nodal injections shared by both DC solvers.
use crate::{Circuit, ElectricCurrent, ElectricPotential, Element, Part, SourceValue};
use aequitas::Quantity;
use std::ops::{Add, AddAssign, Sub};

/// A sum and the rounding error of its additions.
#[derive(Default, Clone, Copy)]
pub(super) struct Sum<Q> {
    sum: Q,
    correction: Q,
}
pub(super) type CurrentSum = Sum<ElectricCurrent>;
pub(super) type PotentialSum = Sum<ElectricPotential>;

impl<D> Sum<Quantity<f64, D>>
where
    Quantity<f64, D>: Add<Output = Quantity<f64, D>> + AddAssign + Sub<Output = Quantity<f64, D>>,
{
    // Neumaier compensation preserves small currents between cancelling sources.
    pub fn add(&mut self, x: Quantity<f64, D>) {
        let next = self.sum + x;
        self.correction += if self.sum.abs() >= x.abs() {
            (self.sum - next) + x
        } else {
            (x - next) + self.sum
        };
        self.sum = next;
    }
    pub fn value(self) -> Quantity<f64, D> {
        self.sum + self.correction
    }
    /// The rounded sum and the part that its rounding leaves out.
    pub fn parts(self) -> [Quantity<f64, D>; 2] {
        let mut rounded = Self::from(self.sum);
        rounded.add(self.correction);
        [rounded.sum, rounded.correction]
    }
}

impl<D> From<Quantity<f64, D>> for Sum<Quantity<f64, D>> {
    fn from(sum: Quantity<f64, D>) -> Self {
        Self {
            sum,
            correction: Quantity::default(),
        }
    }
}

impl CurrentSum {
    pub fn checked(self) -> Result<ElectricCurrent, crate::SolveError> {
        let current = self.value();
        if current.as_base().is_finite() {
            Ok(current)
        } else {
            Err(crate::SolveError::Arithmetic)
        }
    }
    pub fn with(mut self, delta: ElectricCurrent) -> ElectricCurrent {
        self.add(delta);
        self.value()
    }
}

pub(super) type Excitation = Option<(usize, SourceValue)>;

pub(super) fn voltage(part: &Part, index: usize, excitation: Excitation) -> ElectricPotential {
    if let Some((swept, SourceValue::Voltage(applied))) = excitation
        && swept == index
    {
        return applied;
    }
    match part.element {
        Element::Voltage { volts, .. } => volts,
        // At DC an inductor is an ideal short: a zero-volt constraint whose
        // branch current the solver reports.
        Element::Inductor { .. } => ElectricPotential::default(),
        _ => unreachable!(),
    }
}

pub(super) fn injections(
    c: &Circuit,
    count: usize,
    swept: Option<usize>,
    group: impl Fn(usize) -> usize,
) -> Vec<CurrentSum> {
    let mut rhs = vec![CurrentSum::default(); count];
    stamp_currents(&c.parts, swept, group, &mut rhs);
    rhs
}

pub(super) fn stamp_currents(
    parts: &[Part],
    swept: Option<usize>,
    group: impl Fn(usize) -> usize,
    rhs: &mut [CurrentSum],
) {
    for (i, p) in parts.iter().enumerate() {
        if Some(i) != swept
            && let Element::Current { amperes } = p.element
        {
            let (a, b) = (group(p.positive), group(p.negative));
            if a != b {
                rhs[a].add(-amperes);
                rhs[b].add(amperes);
            }
        }
    }
}
