use super::{Host, MnaError};
use athena_core::{
    ConvergencePolicy, Gmres, GmresWorkspace, Identity, LinearOperator, SolveReport,
};

const RESTART: usize = 16;

pub(super) enum Workspace {
    One(GmresWorkspace<Host, 1>),
    Two(GmresWorkspace<Host, 2>),
    Four(GmresWorkspace<Host, 4>),
    Eight(GmresWorkspace<Host, 8>),
    Standard(GmresWorkspace<Host, RESTART>),
}

impl Workspace {
    pub(super) fn new(n: usize, max_iterations: usize) -> Result<Self, MnaError> {
        // Smaller bases cover the entire point budget and cannot force an
        // earlier restart. Retries and corrections use the remaining budget.
        let workspace = match max_iterations {
            1 => GmresWorkspace::new_unpreconditioned(&Host, n).map(Self::One),
            2 => GmresWorkspace::new_unpreconditioned(&Host, n).map(Self::Two),
            3..=4 => GmresWorkspace::new_unpreconditioned(&Host, n).map(Self::Four),
            5..=8 => GmresWorkspace::new_unpreconditioned(&Host, n).map(Self::Eight),
            _ => GmresWorkspace::new_unpreconditioned(&Host, n).map(Self::Standard),
        };
        workspace.map_err(MnaError::Backend)
    }

    pub(super) fn solve(
        &mut self,
        op: &impl LinearOperator<Host>,
        rhs: &Vec<f64>,
        x: &mut Vec<f64>,
        policy: ConvergencePolicy<f64>,
    ) -> Result<SolveReport<f64>, MnaError> {
        match self {
            Self::One(workspace) => solve(workspace, op, rhs, x, policy),
            Self::Two(workspace) => solve(workspace, op, rhs, x, policy),
            Self::Four(workspace) => solve(workspace, op, rhs, x, policy),
            Self::Eight(workspace) => solve(workspace, op, rhs, x, policy),
            Self::Standard(workspace) => solve(workspace, op, rhs, x, policy),
        }
    }
}

fn solve<const WIDTH: usize>(
    workspace: &mut GmresWorkspace<Host, WIDTH>,
    op: &impl LinearOperator<Host>,
    rhs: &Vec<f64>,
    x: &mut Vec<f64>,
    policy: ConvergencePolicy<f64>,
) -> Result<SolveReport<f64>, MnaError> {
    debug_assert!(WIDTH == RESTART || policy.max_iterations() <= WIDTH);
    Gmres::<Host, WIDTH>::solve_into(&Host, op, &Identity, rhs, x, workspace, policy).map_err(|e| {
        match e {
            athena_core::SolveError::Backend(reason) => MnaError::Backend(reason),
            _ => MnaError::Backend("inconsistent Krylov dimensions"),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::{Host, LinearOperator, RESTART, Workspace, solve};
    use athena_core::{AbsoluteTolerance, ConvergencePolicy, GmresWorkspace, RelativeTolerance};

    struct Diagonal([f64; 20]);

    impl LinearOperator<Host> for Diagonal {
        fn dimension(&self) -> usize {
            self.0.len()
        }

        fn apply(&self, _: &Host, x: &[f64], y: &mut [f64]) -> Result<(), &'static str> {
            for ((y, x), diagonal) in y.iter_mut().zip(x).zip(self.0) {
                *y = x * diagonal;
            }
            Ok(())
        }
    }

    #[test]
    fn sized_bases_match_standard_solver_with_full_and_remaining_budgets() {
        let op = Diagonal(core::array::from_fn(|i| (i + 1) as f64));
        let dimension = op.dimension();
        let rhs = vec![1.; dimension];
        let mut standard = GmresWorkspace::<Host, RESTART>::new(&Host, dimension).unwrap();

        for budget in 1..=17 {
            let mut workspace = Workspace::new(dimension, budget).unwrap();
            let mut expected = vec![0.; dimension];
            let mut actual = expected.clone();
            // Tight tolerance exhausts the initial budget. The warm re-solve
            // exercises reuse with shorter budgets and different tolerances.
            for remaining in (1..=budget).rev() {
                let tolerance = if remaining == budget { 1e-16 } else { 1e-5 };
                let policy = ConvergencePolicy::new(
                    AbsoluteTolerance::from_residual_units(0.),
                    RelativeTolerance::from_ratio(tolerance),
                    remaining,
                )
                .unwrap();
                let reference = solve(&mut standard, &op, &rhs, &mut expected, policy).unwrap();
                let result = workspace.solve(&op, &rhs, &mut actual, policy).unwrap();
                assert_eq!(result, reference, "budget {budget}, remaining {remaining}");
                for (actual, expected) in actual.iter().zip(&expected) {
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "budget {budget}, remaining {remaining}"
                    );
                }
            }
        }
    }
}
