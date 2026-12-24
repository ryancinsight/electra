//! Athena owns the recurrence. The scaled circuit operator borrows host slice views.
mod vectors;
mod workspace;
use super::MnaError;
use athena_core::{
    AbsoluteTolerance, ConvergencePolicy, LinearOperator, RelativeTolerance, SolveReport,
};
pub(super) use vectors::Host;

use workspace::Workspace;

pub(super) struct Krylov {
    workspace: Workspace,
    refinement: Option<(Vec<f64>, Vec<f64>)>,
    pub x: Vec<f64>,
    pub rhs: Vec<f64>,
}
impl Krylov {
    pub fn new(n: usize, max_iterations: usize) -> Result<Self, MnaError> {
        Ok(Self {
            workspace: Workspace::new(n, max_iterations)?,
            refinement: None,
            x: vec![0.; n],
            rhs: vec![0.; n],
        })
    }
    pub fn solve(
        &mut self,
        op: &impl LinearOperator<Host>,
        budget: usize,
        target: f64,
        refine: bool,
    ) -> Result<SolveReport<f64>, MnaError> {
        let policy = ConvergencePolicy::new(
            AbsoluteTolerance::from_residual_units(0.),
            RelativeTolerance::from_ratio(target),
            budget,
        )
        .map_err(|_| MnaError::InvalidOptions)?;
        let (b, x) = if refine {
            let (residual, correction) = self
                .refinement
                .get_or_insert_with(|| (vec![0.; self.x.len()], vec![0.; self.x.len()]));
            op.apply(&Host, &self.x, residual)
                .map_err(MnaError::Backend)?;
            for (r, &b) in residual.iter_mut().zip(&self.rhs) {
                *r = b - *r;
            }
            correction.fill(0.);
            (&*residual, correction)
        } else {
            (&self.rhs, &mut self.x)
        };
        let report = self.workspace.solve(op, b, x, policy)?;
        if refine && report.converged() {
            let (_, correction) = self.refinement.as_ref().expect("correction allocated");
            for (v, &delta) in self.x.iter_mut().zip(correction) {
                *v += delta;
            }
        }
        Ok(report)
    }
}
