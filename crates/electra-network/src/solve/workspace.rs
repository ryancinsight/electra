use super::{Error, OperatingPoint, Si, SolveOptions, krylov::Krylov, topology::Topology};
use crate::Branch;
use aequitas::systems::si::quantities::Dimensionless;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// A compiled passive network and reusable buffers for a series of independent solves.
/// Branches are borrowed. Fixed-node membership stays constant while prescribed
/// values and nodal injections can change. Each solve starts at the same initial
/// guess as the one-shot API, including after a failed solve.
pub struct PreparedNetwork<'a, P, G, F> {
    topology: Topology<'a, G>,
    point: OperatingPoint<P, F>,
    /// Sum of the flux magnitudes at each node. Independent rows first use it for their RHS.
    scales: Vec<Si<F>>,
    /// Present if a branch connects two free nodes. Independent rows make it once, when their
    /// rounded potentials do not meet a tolerance.
    krylov: Option<Krylov<P, F>>,
    /// Whether the last solution needs the second part of each potential.
    split: bool,
}

/// A solution with the digits that its rounded potentials leave out.
///
/// A small drop between two nodes at a high potential can lie below the rounding of both. The
/// drops and fluxes from here keep it. A difference of two entries of `point.potentials` meets
/// the tolerance only if [`is_rounded`](Self::is_rounded) returns true.
pub struct Solution<'s, P, F> {
    /// Rounded potentials, reactions and the residual of the solution.
    pub point: &'s OperatingPoint<P, F>,
    /// Second part of each potential. Empty if the rounded potentials meet the tolerance.
    low: &'s [Si<P>],
}

impl<P, F> Solution<'_, P, F>
where
    Si<P>: Sub<Output = Si<P>>,
{
    /// Potential of one node minus that of another.
    pub fn drop(&self, from: usize, to: usize) -> Si<P> {
        let (a, b) = (self.potential(from), self.potential(to));
        Si::from_base((a[0] - b[0]).as_base() + (a[1] - b[1]).as_base())
    }

    /// Potential of a node as its rounded value and the part that the rounding leaves out.
    pub fn potential(&self, node: usize) -> [Si<P>; 2] {
        let low = self.low.get(node).copied().unwrap_or_default();
        [self.point.potentials[node], low]
    }

    /// Whether the rounded potentials alone meet the tolerance.
    pub fn is_rounded(&self) -> bool {
        self.low.is_empty()
    }
}

impl<'a, P, G, F> PreparedNetwork<'a, P, G, F>
where
    Si<G>: AddAssign + Mul<Si<P>, Output = Si<F>>,
    Si<P>: Sub<Output = Si<P>>,
    Si<F>: Add<Output = Si<F>>
        + Neg<Output = Si<F>>
        + AddAssign
        + SubAssign
        + Div<Si<G>, Output = Si<P>>
        + Mul<Dimensionless, Output = Si<F>>,
{
    /// Compile the connectivity, check anchoring, and allocate the solution buffers.
    pub fn new(fixed: &[Option<Si<P>>], branches: &'a [Branch<G>]) -> Result<Self, Error<F>> {
        let topology = Topology::new(fixed, branches)?;
        let n = fixed.len();
        let krylov = (!topology.is_independent()).then(|| Krylov::new(n));
        Ok(Self {
            topology,
            point: OperatingPoint {
                potentials: vec![Si::default(); n],
                reactions: vec![Si::default(); n],
                max_residual: Si::default(),
                sweeps: 0,
            },
            scales: vec![Si::default(); n],
            krylov,
            split: false,
        })
    }

    /// The last solution, with the full digits of its potential drops.
    pub fn solution(&self) -> Solution<'_, P, F> {
        let low = self.krylov.as_ref().filter(|_| self.split);
        Solution {
            point: &self.point,
            low: low.map_or(&[], |krylov| &krylov.low),
        }
    }

    pub(super) fn into_point(self) -> OperatingPoint<P, F> {
        self.point
    }

    /// Solve in the present buffers. The returned point borrows them until the next mutable
    /// use. An invalid input or exhausted budget is retryable.
    ///
    /// Only a network without a branch between two free nodes can allocate here, and only once:
    /// when its rounded potentials do not meet the tolerance. [`solution`](Self::solution)
    /// then has the digits that the returned potentials leave out.
    pub fn solve(
        &mut self,
        fixed: &[Option<Si<P>>],
        injections: &[Si<F>],
        options: SolveOptions<F>,
    ) -> Result<&OperatingPoint<P, F>, Error<F>> {
        self.solve_checked(fixed, injections, options, |_| Ok(None))
    }

    /// Solve with a statically dispatched check of each conservative candidate.
    /// A reduced-system adapter can inspect the reconstructed physical equations.
    /// Return `Ok(None)` to accept or `Ok(Some(residual))` to continue iterating.
    /// An error aborts the solve. The reported residual must be finite and nonnegative.
    /// The check sees rounded potentials. If it needs small drops between high potentials, use
    /// [`solution`](Self::solution) after the solve instead.
    /// Independent rows reuse the same physical candidate across sweeps. The check
    /// still sees each conservative candidate with its own sweep number.
    pub fn solve_checked(
        &mut self,
        fixed: &[Option<Si<P>>],
        injections: &[Si<F>],
        options: SolveOptions<F>,
        check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
    ) -> Result<&OperatingPoint<P, F>, Error<F>> {
        super::validate_inputs(fixed, injections, &options)?;
        if fixed.len() != self.topology.fixed.len()
            || fixed
                .iter()
                .zip(&self.topology.fixed)
                .any(|(q, &prescribed)| q.is_some() != prescribed)
        {
            return Err(Error::InvalidInput);
        }
        self.solve_validated(fixed, injections, options, check)
    }

    pub(super) fn solve_validated(
        &mut self,
        fixed: &[Option<Si<P>>],
        injections: &[Si<F>],
        options: SolveOptions<F>,
        check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
    ) -> Result<&OperatingPoint<P, F>, Error<F>> {
        for (out, &value) in self.point.potentials.iter_mut().zip(fixed) {
            *out = value.unwrap_or_default();
        }
        self.split = false;
        if self.topology.is_independent() {
            self.solve_independent(injections, options, check)
        } else {
            self.iterate(injections, options, 0, check)
        }
    }

    /// Every row reads prescribed potentials only, so one sweep solves it up to rounding.
    fn solve_independent(
        &mut self,
        injections: &[Si<F>],
        options: SolveOptions<F>,
        mut check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
    ) -> Result<&OperatingPoint<P, F>, Error<F>> {
        let (graph, point) = (&self.topology, &mut self.point);
        // An overflowing RHS produces a nonfinite potential and flux. Every row has a
        // prescribed neighbour, so the conservation scan detects the nonfinite scale.
        self.scales.copy_from_slice(injections);
        graph.apply_boundary(&point.potentials, &mut self.scales);
        graph.sweep(&mut point.potentials, &self.scales);
        balance(graph, point, None, injections, &mut self.scales);
        let (converged, residual) = assess(point, &self.scales, &graph.fixed, &options, |_, _| {})?;
        point.max_residual = residual;
        if !converged {
            return self.iterate(injections, options, 1, check);
        }
        // Later sweeps give the same physical result, but the caller's check can change.
        for count in 1..=options.max_sweeps {
            point.max_residual = residual;
            if check_candidate(point, count, &mut check)? {
                return Ok(&self.point);
            }
        }
        Err(Error::NoConvergence {
            sweeps: options.max_sweeps,
            max_residual: point.max_residual,
        })
    }

    /// Solve from zero, and correct the solution until every node conserves its flux.
    fn iterate(
        &mut self,
        injections: &[Si<F>],
        options: SolveOptions<F>,
        mut sweeps: usize,
        mut check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
    ) -> Result<&OperatingPoint<P, F>, Error<F>> {
        let (graph, point, scales) = (&self.topology, &mut self.point, &mut self.scales);
        let nodes = point.potentials.len();
        let krylov = self.krylov.get_or_insert_with(|| Krylov::new(nodes));
        krylov.low.fill(Si::default());
        // From zero, each free node misses its injection and the flux from prescribed nodes.
        krylov.residual.copy_from_slice(injections);
        graph.apply_boundary(&point.potentials, &mut krylov.residual);
        let mut largest = Si::default();
        let nodes = point.potentials.iter_mut().zip(&mut krylov.residual);
        for ((potential, missing), &prescribed) in nodes.zip(&graph.fixed) {
            if prescribed {
                *missing = Si::default();
            } else {
                *potential = Si::default();
                largest = missing.abs().max(largest);
            }
        }
        // The flux through the free nodes is not known yet. The largest one that enters gives
        // the first round a goal, and the check after it finds the scale of each node.
        scales.fill(largest);
        // Compare the branches with the potentials, and keep the flux that each node misses.
        let verify = |point: &mut _, krylov: &mut Krylov<P, F>, scales: &mut [_], split| {
            let Krylov { residual, low, .. } = krylov;
            let low = if split { Some(low.as_slice()) } else { None };
            balance(graph, point, low, injections, scales);
            assess(point, scales, &graph.fixed, &options, |node, flux| {
                residual[node] = flux;
            })
        };
        let mut progress = Progress::default();
        let mut margin = MARGIN;
        while sweeps < options.max_sweeps {
            let done = |residual: &[Si<F>], unit: f64| {
                residual.iter().zip(scales.iter()).all(|(r, &scale)| {
                    let limit = options.absolute + scale * options.relative;
                    r.as_base().abs() * unit <= margin * limit.as_base()
                })
            };
            let budget = options.max_sweeps - sweeps;
            sweeps += krylov.correct(graph, &mut point.reactions, budget, done);
            for (high, low) in point.potentials.iter_mut().zip(&mut krylov.low) {
                (*high, *low) = two_sum(*high, *low);
            }
            // Rounding is exact at a node without current, so try the rounded potentials first.
            self.split = false;
            let (mut converged, mut residual) = verify(point, krylov, scales, false)?;
            if !converged {
                self.split = true;
                (converged, residual) = verify(point, krylov, scales, true)?;
            }
            point.max_residual = residual;
            if converged {
                if check_candidate(point, sweeps, &mut check)? {
                    return Ok(&self.point);
                }
                // The caller needs a smaller residual than its own tolerance.
                margin = (margin * 0.01).max(1e-8);
                if !self.split {
                    let refused = point.max_residual;
                    verify(point, krylov, scales, true)?;
                    point.max_residual = refused;
                }
            }
            if progress.stalls(converged, point.max_residual) {
                break;
            }
        }
        Err(Error::NoConvergence {
            sweeps,
            max_residual: point.max_residual,
        })
    }
}

/// Part of the limit at which the iteration stops for a check of the branches. The residual
/// of the recurrence drifts from the physical one.
const MARGIN: f64 = 0.25;

/// Notices when rounding keeps the residual from falling.
struct Progress {
    converged: bool,
    best: f64,
    stalled: u32,
}

impl Default for Progress {
    fn default() -> Self {
        Self {
            converged: false,
            best: f64::INFINITY,
            stalled: 0,
        }
    }
}

impl Progress {
    fn stalls<F>(&mut self, converged: bool, residual: Si<F>) -> bool {
        let residual = residual.into_base();
        // The caller reports another residual than the conservation check.
        if converged != self.converged || residual < self.best {
            (self.converged, self.best, self.stalled) = (converged, residual, 0);
        } else {
            self.stalled += 1;
        }
        self.stalled == 3
    }
}

/// The rounded sum and its rounding error. A small drop below a large supply keeps its digits.
fn two_sum<P>(a: Si<P>, b: Si<P>) -> (Si<P>, Si<P>) {
    let (a, b) = (a.into_base(), b.into_base());
    let sum = a + b;
    let part = sum - a;
    let error = (a - (sum - part)) + (b - part);
    (Si::from_base(sum), Si::from_base(error))
}

/// Physical flux balance of every node, and the sum of the magnitudes it comes from.
fn balance<P, G, F>(
    graph: &Topology<'_, G>,
    point: &mut OperatingPoint<P, F>,
    low: Option<&[Si<P>]>,
    injections: &[Si<F>],
    scales: &mut [Si<F>],
) where
    Si<G>: Mul<Si<P>, Output = Si<F>>,
    Si<P>: Sub<Output = Si<P>>,
    Si<F>: Neg<Output = Si<F>> + AddAssign + SubAssign,
{
    for ((reaction, scale), &q) in point.reactions.iter_mut().zip(&mut *scales).zip(injections) {
        *reaction = -q;
        *scale = q.abs();
    }
    for edge in graph.branches {
        let mut drop = point.potentials[edge.from] - point.potentials[edge.to];
        if let Some(low) = low {
            drop = Si::from_base(drop.as_base() + (low[edge.from] - low[edge.to]).as_base());
        }
        let flux = edge.conductance * drop;
        point.reactions[edge.from] += flux;
        point.reactions[edge.to] -= flux;
        scales[edge.from] += flux.abs();
        scales[edge.to] += flux.abs();
    }
}

/// Compare each free node with its tolerance and clear its reaction. `missing` receives the
/// flux that would balance it. Returns the verdict and the largest imbalance.
fn assess<P, F>(
    point: &mut OperatingPoint<P, F>,
    scales: &[Si<F>],
    fixed: &[bool],
    options: &SolveOptions<F>,
    mut missing: impl FnMut(usize, Si<F>),
) -> Result<(bool, Si<F>), Error<F>>
where
    Si<F>: Add<Output = Si<F>> + Neg<Output = Si<F>> + Mul<Dimensionless, Output = Si<F>>,
{
    let (mut converged, mut worst) = (true, Si::default());
    let nodes = point.reactions.iter_mut().zip(scales).zip(fixed);
    for (node, ((reaction, scale), &prescribed)) in nodes.enumerate() {
        // A nonfinite branch flux also makes the sum of magnitudes nonfinite.
        if !scale.as_base().is_finite() {
            return Err(Error::Arithmetic);
        }
        if !prescribed {
            let residual = reaction.abs();
            converged &= residual <= options.absolute + *scale * options.relative;
            worst = worst.max(residual);
            missing(node, -*reaction);
            *reaction = Si::default();
        }
    }
    Ok((converged, worst))
}

fn check_candidate<P, F>(
    point: &mut OperatingPoint<P, F>,
    count: usize,
    check: &mut impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
) -> Result<bool, Error<F>> {
    point.sweeps = count;
    match check(point)? {
        None => Ok(true),
        Some(residual) if residual.as_base().is_finite() && residual >= Si::default() => {
            point.max_residual = residual;
            Ok(false)
        }
        Some(_) => Err(Error::Arithmetic),
    }
}
