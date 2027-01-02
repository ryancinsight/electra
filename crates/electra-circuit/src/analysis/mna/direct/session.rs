use super::{DirectFactor, Matrix};
use crate::Circuit;
use crate::analysis::excitation::Excitation;
use crate::analysis::mna::system::{Refined, rank};
use crate::analysis::mna::{Balance, Drive, MnaError, MnaOptions, MnaPoint, System};
use athena_core::LinearOperator;

/// Largest number of corrections for one operating point. Most circuits settle after one or two.
const REFINEMENTS: usize = 20;

pub(super) struct Session<'a, F> {
    circuit: &'a Circuit,
    system: System,
    factor: F,
    rhs: Vec<f64>,
    solution: Refined,
    residual: Vec<f64>,
    work: Vec<f64>,
    drive: Drive,
    balance: Vec<Balance>,
    limits: MnaOptions,
    pub point: MnaPoint<'a>,
}
impl<'a, F: DirectFactor> Session<'a, F> {
    pub fn new(c: &'a Circuit, limits: MnaOptions, swept: Option<usize>) -> Result<Self, MnaError> {
        limits.validate()?;
        let system = System::new(c, F::MAX_ORDER, &[])?;
        if system.controlled && !F::PROVES_RANK {
            rank::verify(&system)?;
        }
        let factor = F::factor(Matrix(&system))?;
        let mut rhs = vec![0.; system.dimension()];
        let drive = system.rhs(c, swept, &mut rhs)?;
        Ok(Self {
            circuit: c,
            factor,
            drive,
            limits,
            solution: Refined::new(rhs.len()),
            residual: vec![0.; rhs.len()],
            work: vec![0.; rhs.len()],
            rhs,
            balance: vec![Balance::default(); c.names.len()],
            point: MnaPoint::new(c),
            system,
        })
    }
    pub fn run(&mut self, excitation: Excitation) -> Result<(), MnaError> {
        if let Some((_, value)) = excitation {
            self.drive.update(value, &mut self.rhs)?;
        }
        self.factor
            .solve_into(&self.rhs[1..], &mut self.solution.head[1..])?;
        self.solution.restart();
        // Substitution errors grow with the spread of the conductances. A few
        // corrections from an accurate residual remove them. The physical checks alone
        // would accept an error whose current is below their tolerance.
        let mut result = Ok(());
        let mut previous = f64::INFINITY;
        for _ in 0..REFINEMENTS {
            let remains = self.system.residual(
                &self.solution,
                &self.rhs,
                &mut self.residual,
                &mut self.work,
                |_| (),
                |_| (),
            );
            let mut settled = !remains;
            let corrected = remains && {
                self.work[0] = 0.;
                self.factor
                    .solve_into(&self.residual[1..], &mut self.work[1..])?;
                // An unknown that is exactly zero keeps a correction of its own size.
                // Corrections that stop shrinking are rounding noise.
                let size = Refined::size(&self.work);
                settled = self.solution.settled(&self.work) || size > 0.5 * previous;
                previous = size;
                self.solution.correct(&self.work)
            };
            result = self.point.project(
                self.circuit,
                &self.system,
                &self.solution.head,
                |a, b| self.solution.difference(a, b),
                excitation,
                self.limits,
                &mut self.balance,
                |_| (),
            );
            if !corrected || (settled && result.is_ok()) {
                break;
            }
        }
        result
    }
}
