//! State before t = 0.
//!
//! The circuit rests at the values that its sources have there. The DC equations can leave
//! quantities open, such as the charge of nodes that only capacitors join to the rest, or
//! the flux of a loop of inductors and voltage sources. These have the values to which the
//! circuit comes from zero when the sources rise. ngspice comes to the same state when it
//! raises the sources from zero.
use super::{TranError, system::Equations};
use crate::{Circuit, MnaError, MnaOptions, analysis::mna::System};

/// Growth of the steps from zero.
const GROWTH: f64 = 8.;
/// Largest number of steps. The last one is 1e19 times the first.
const STEPS: usize = 22;
/// Steps after which the equations have to hold in a row. The last ones remove what is left
/// of slow modes and of rounding.
const HOLD: usize = 3;

/// Unknowns that satisfy the equations with the sources in `sources` and no slope.
///
/// Implicit steps from zero keep every sum of charges and fluxes that no conduction acts on.
/// All other modes die out in a few steps that grow beyond their time constants. A circuit
/// whose DC equations are independent needs no such path: its step is infinitely long.
pub(super) fn rest(
    circuit: &Circuit,
    system: &System,
    equations: &mut Equations,
    sources: &[f64],
    first: f64,
    checks: MnaOptions,
) -> Result<Vec<f64>, TranError> {
    let mut step = match system.verify() {
        Ok(()) => f64::INFINITY,
        Err(MnaError::RankDeficient) => first,
        Err(error) => return Err(error.into()),
    };
    let order = sources.len();
    let [mut x, mut state, mut rest, mut sizes] = std::array::from_fn(|_| vec![0.; order]);
    let mut held = 0;
    for count in 0..STEPS {
        let (lu, _) = match equations.prepare(step) {
            // The storage no longer counts beside the conduction.
            Err(TranError::Singular) if count > 0 => break,
            result => result?,
        };
        rest.copy_from_slice(sources);
        equations.conduction.subtract(&state, &mut rest);
        equations.solve_closely(lu, &rest, &mut x);
        x.iter_mut().zip(&state).for_each(|(x, state)| *x += state);
        if x.iter().any(|v| !v.is_finite()) {
            return Err(TranError::NonFinite { step: 0 });
        }
        equations.take_stored(&mut state, 1., &x);
        rest.copy_from_slice(sources);
        if equations.balance(&x, None, &mut rest, &mut sizes, checks).1 {
            held += 1;
            if held == HOLD {
                return Ok(x);
            }
        } else {
            held = 0;
        }
        step *= GROWTH;
    }
    if step.is_infinite() {
        return Err(TranError::Residual { step: 0 });
    }
    // A charge or flux that still grows leaves its equation open.
    let open = rest
        .iter()
        .zip(&sizes)
        .map(|(rest, size)| rest.abs() / size);
    let worst = open.enumerate().max_by(|a, b| a.1.total_cmp(&b.1));
    let row = worst.map_or(0, |(row, _)| row);
    Err(TranError::Unsteady(
        match row.checked_sub(equations.nodes) {
            None => circuit.names.get(row + 1).into(),
            Some(branch) => circuit.part_names.get(system.sources[branch].part).into(),
        },
    ))
}
