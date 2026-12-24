use super::{Error, OperatingPoint, Si, SolveOptions, topology::Topology};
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
    rhs: Vec<Si<F>>,
    /// Coupled rows need the RHS again after the conservation scan.
    coupled_scale: Option<Vec<Si<F>>>,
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
        let coupled_scale = (!topology.is_independent()).then(|| vec![Si::default(); n]);
        Ok(Self {
            topology,
            point: OperatingPoint {
                potentials: vec![Si::default(); n],
                reactions: vec![Si::default(); n],
                max_residual: Si::default(),
                sweeps: 0,
            },
            rhs: vec![Si::default(); n],
            coupled_scale,
        })
    }

    pub(super) fn into_point(self) -> OperatingPoint<P, F> {
        self.point
    }

    /// Solve without further allocation. The returned point borrows these buffers
    /// until the next mutable use. An invalid input or exhausted budget is retryable.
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
        self.rhs.copy_from_slice(injections);
        self.topology
            .apply_boundary(&self.point.potentials, &mut self.rhs);
        if let Some(scales) = self.coupled_scale.as_deref_mut() {
            if self.rhs.iter().any(|q| !q.as_base().is_finite()) {
                return Err(Error::Arithmetic);
            }
            Self::solve_rows::<false>(
                &self.topology,
                &mut self.point,
                &mut self.rhs,
                scales,
                injections,
                options,
                check,
            )
        } else {
            // An overflowing RHS produces a nonfinite potential and flux.
            // Every independent row has a prescribed neighbour, so the
            // conservation scan detects the resulting nonfinite scale.
            Self::solve_rows::<true>(
                &self.topology,
                &mut self.point,
                &mut self.rhs,
                &mut [],
                injections,
                options,
                check,
            )
        }
    }

    fn solve_rows<'b, const INDEPENDENT: bool>(
        graph: &Topology<'_, G>,
        point: &'b mut OperatingPoint<P, F>,
        rhs: &mut [Si<F>],
        coupled_scale: &mut [Si<F>],
        injections: &[Si<F>],
        options: SolveOptions<F>,
        mut check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
    ) -> Result<&'b OperatingPoint<P, F>, Error<F>> {
        for count in 1..=options.max_sweeps {
            graph.sweep(&mut point.potentials, rhs);
            // Independent rows perform one physical sweep. The next solve
            // always refills the RHS before reading it.
            let scales = if INDEPENDENT {
                &mut *rhs
            } else {
                &mut *coupled_scale
            };
            for ((residual, scale), &q) in
                point.reactions.iter_mut().zip(&mut *scales).zip(injections)
            {
                *residual = -q;
                *scale = q.abs();
            }
            for edge in graph.branches {
                let current =
                    edge.conductance * (point.potentials[edge.from] - point.potentials[edge.to]);
                point.reactions[edge.from] += current;
                point.reactions[edge.to] -= current;
                scales[edge.from] += current.abs();
                scales[edge.to] += current.abs();
            }
            let record = INDEPENDENT || count == options.max_sweeps;
            let (converged, residual) = if record {
                assess::<true, _>(&mut point.reactions, scales, &graph.fixed, &options)?
            } else {
                assess::<false, _>(&mut point.reactions, scales, &graph.fixed, &options)?
            };
            if converged {
                let physical_residual = if record {
                    residual
                } else {
                    finish_reactions(&mut point.reactions, &graph.fixed)
                };
                point.max_residual = physical_residual;
                if check_candidate(point, count, &mut check)? {
                    return Ok(point);
                }
                if count < options.max_sweeps && INDEPENDENT {
                    // No row reads another free potential. Later sweeps give the
                    // same physical result, but the caller's check can change.
                    return replay_checks(
                        point,
                        physical_residual,
                        count + 1,
                        options.max_sweeps,
                        check,
                    );
                }
            } else if record {
                point.max_residual = residual;
                break;
            }
        }
        Err(Error::NoConvergence {
            sweeps: options.max_sweeps,
            max_residual: point.max_residual,
        })
    }
}

fn assess<const RECORD: bool, F>(
    reactions: &mut [Si<F>],
    scales: &[Si<F>],
    fixed: &[bool],
    options: &SolveOptions<F>,
) -> Result<(bool, Si<F>), Error<F>>
where
    Si<F>: Add<Output = Si<F>> + Mul<Dimensionless, Output = Si<F>>,
{
    let mut converged = true;
    let mut worst = Si::default();
    for ((reaction, scale), &prescribed) in reactions.iter_mut().zip(scales).zip(fixed) {
        // A nonfinite branch flux also makes the sum of magnitudes nonfinite.
        if !scale.as_base().is_finite() {
            return Err(Error::Arithmetic);
        }
        if (RECORD || converged) && !prescribed {
            let residual = reaction.abs();
            if converged {
                converged = residual <= options.absolute + *scale * options.relative;
            }
            if RECORD {
                worst = worst.max(residual);
                *reaction = Si::default();
            }
        }
    }
    Ok((converged, worst))
}

#[cold]
fn replay_checks<P, F>(
    point: &mut OperatingPoint<P, F>,
    physical_residual: Si<F>,
    start: usize,
    end: usize,
    mut check: impl FnMut(&OperatingPoint<P, F>) -> Result<Option<Si<F>>, Error<F>>,
) -> Result<&OperatingPoint<P, F>, Error<F>> {
    for count in start..=end {
        point.max_residual = physical_residual;
        if check_candidate(point, count, &mut check)? {
            return Ok(point);
        }
    }
    Err(Error::NoConvergence {
        sweeps: end,
        max_residual: point.max_residual,
    })
}

fn finish_reactions<F>(reactions: &mut [Si<F>], fixed: &[bool]) -> Si<F> {
    let mut max_residual = Si::default();
    for (reaction, &prescribed) in reactions.iter_mut().zip(fixed) {
        if !prescribed {
            max_residual = max_residual.max(reaction.abs());
            *reaction = Si::default();
        }
    }
    max_residual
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
