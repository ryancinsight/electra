//! Conjugate gradients on the free nodes, preconditioned by a symmetric Gauss–Seidel sweep.
use super::{Si, flush, topology::Topology};
use std::ops::{Add, Div, Mul};

/// Fall of the error energy after which rounding dominates the recurrence. Its square root
/// is the fall of the residual, about fifteen digits.
const SPENT: f64 = 1e-30;

/// Largest flux for which its products with the potentials stay in the number range, together
/// with its reciprocal as the smallest.
const PLAIN: std::ops::Range<f64> = 1e-100..1e100;

/// Work vectors with one entry for each node. Entries of prescribed nodes stay zero.
pub(super) struct Krylov<P, F> {
    /// Flux that is still missing at each free node.
    pub(super) residual: Vec<Si<F>>,
    /// Second part of each potential, below the rounding of the first.
    pub(super) low: Vec<Si<P>>,
    direction: Vec<Si<P>>,
    relaxed: Vec<Si<P>>,
}

impl<P, F> Krylov<P, F> {
    pub(super) fn new(n: usize) -> Self {
        Self {
            residual: vec![Si::default(); n],
            low: vec![Si::default(); n],
            direction: vec![Si::default(); n],
            relaxed: vec![Si::default(); n],
        }
    }

    /// Reduce the residual until `done` accepts it or its digits are spent, and add the
    /// correction to `low`.
    ///
    /// Returns the number of sweeps, at most `budget`. The recurrence of the residual drifts
    /// from the physical one by rounding, so the caller checks the branches afterwards.
    /// `flux` is scratch storage. `done` gets the residual in multiples of a unit, and the unit.
    pub(super) fn correct<G>(
        &mut self,
        graph: &Topology<'_, G>,
        flux: &mut [Si<F>],
        budget: usize,
        mut done: impl FnMut(&[Si<F>], f64) -> bool,
    ) -> usize
    where
        Si<G>: Mul<Si<P>, Output = Si<F>>,
        Si<F>: Add<Output = Si<F>> + Div<Si<G>, Output = Si<P>>,
    {
        let magnitude = |r: &Si<F>| r.as_base().abs();
        let largest = self.residual.iter().map(magnitude).fold(0., f64::max);
        let unit = if largest == 0. || PLAIN.contains(&largest) {
            1.
        } else {
            for r in &mut self.residual {
                *r = Si::from_base(r.as_base() / largest);
            }
            largest
        };
        let (mut previous, mut first) = (f64::INFINITY, None);
        self.direction.fill(Si::default());
        // The rows write their own nodes only, so prescribed nodes stay zero.
        flux.fill(Si::default());
        for count in 1..=budget {
            // From a zero start, one sweep in each direction is a symmetric positive operator.
            self.relaxed.fill(Si::default());
            graph.sweep(&mut self.relaxed, &self.residual);
            graph.sweep_back(&mut self.relaxed, &self.residual);
            let energy = dot(&self.residual, &self.relaxed);
            let first = *first.get_or_insert(energy);
            if first > 0. && first.is_finite() && energy <= SPENT * first {
                return count;
            }
            for (p, z) in self.direction.iter_mut().zip(&self.relaxed) {
                *p = flush(Si::from_base(z.as_base() + energy / previous * p.as_base()));
            }
            previous = energy;
            graph.outflow(&self.direction, flux);
            let step = energy / dot(&self.direction, flux);
            if !(step.is_finite() && step > 0.) {
                // The products left the number range. A plain relaxation still helps.
                add_scaled(&mut self.low, unit, &self.relaxed);
                return count;
            }
            add_scaled(&mut self.low, step * unit, &self.direction);
            add_scaled(&mut self.residual, -step, flux);
            if done(&self.residual, unit) {
                return count;
            }
        }
        budget
    }
}

/// Sum of the products in base units.
fn dot<A, B>(a: &[Si<A>], b: &[Si<B>]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| a.as_base() * b.as_base())
        .sum()
}

fn add_scaled<D>(sum: &mut [Si<D>], factor: f64, term: &[Si<D>]) {
    for (sum, term) in sum.iter_mut().zip(term) {
        *sum = Si::from_base(sum.as_base() + factor * term.as_base());
    }
}
