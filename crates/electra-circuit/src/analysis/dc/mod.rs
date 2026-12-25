//! Prepare electrical excitations once, then solve and project into original circuit coordinates.
mod readout;
mod supernode;

use super::excitation::{CurrentSum, Excitation, injections, voltage};
use crate::{
    Circuit, DcResult, ElectricCurrent, ElectricPotential, Element, SolveError, SolveOptions,
    SourceValue, constraints::Constraints,
};
use aequitas::systems::si::dimensions;
use electra_network::{PreparedNetwork, Solution};
use supernode::Supernodes;

type ElectricalNetwork<'a> = PreparedNetwork<
    'a,
    dimensions::ElectricPotential,
    dimensions::ElectricConductance,
    dimensions::ElectricCurrent,
>;
type NetworkSolution<'s> = Solution<'s, dimensions::ElectricPotential, dimensions::ElectricCurrent>;
struct CurrentPorts {
    a: usize,
    b: usize,
    base_a: CurrentSum,
    base_b: CurrentSum,
}

pub(super) struct Session<'a> {
    circuit: &'a Circuit,
    network: ElectricalNetwork<'a>,
    fixed: Vec<Option<ElectricPotential>>,
    rhs: Vec<ElectricCurrent>,
    ports: Option<CurrentPorts>,
    coupled: Option<Supernodes<'a>>,
    pub output: DcResult<'a>,
}

impl<'a> Session<'a> {
    pub fn new(c: &'a Circuit, swept: Option<usize>) -> Result<Self, SolveError> {
        // The reduced solver has no branch unknown for an inductor's ideal
        // short; fail closed instead of dropping it (see Circuit::requires_mna).
        if c.parts
            .iter()
            .any(|p| matches!(p.element, Element::Inductor { .. }))
        {
            return Err(SolveError::InvalidInput);
        }
        let (fixed, branches, rhs, coupled) = match &c.constraints {
            Constraints::General => return Err(SolveError::InvalidInput),
            Constraints::Grounded(fixed) => (
                fixed.clone(),
                &c.branches,
                injections(c, fixed.len(), swept, |n| n),
                None,
            ),
            Constraints::Coupled(forest) => {
                let mut fixed = vec![None; forest.roots.len()];
                fixed[0] = Some(ElectricPotential::default());
                let rhs = injections(c, fixed.len(), swept, |n| forest.group[n]);
                let (solver, rhs) = Supernodes::prepare(c, forest, swept, rhs)?;
                (fixed, &forest.branches, rhs, Some(solver))
            }
        };
        let group = |node: usize| coupled.as_ref().map_or(node, |s| s.forest.group[node]);
        let ports = swept.and_then(|index| {
            let p = &c.parts[index];
            let (a, b) = (group(p.positive), group(p.negative));
            (matches!(p.element, Element::Current { .. }) && a != b).then(|| CurrentPorts {
                a,
                b,
                base_a: rhs[a],
                base_b: rhs[b],
            })
        });
        let rhs = rhs.into_iter().map(CurrentSum::value).collect();
        let network =
            ElectricalNetwork::new(&fixed, branches).map_err(|err| match (&coupled, err) {
                (Some(s), SolveError::Floating(group)) => {
                    SolveError::Floating(s.forest.roots[group])
                }
                (_, other) => other,
            })?;
        Ok(Self {
            circuit: c,
            fixed,
            rhs,
            network,
            coupled,
            ports,
            output: DcResult::new(c),
        })
    }

    pub fn run(&mut self, excitation: Excitation, options: SolveOptions) -> Result<(), SolveError> {
        if let Some((index, applied)) = excitation {
            let p = &self.circuit.parts[index];
            match applied {
                SourceValue::Voltage(v) => {
                    if let Some(s) = &mut self.coupled {
                        s.set_voltage(self.circuit, excitation, &mut self.rhs)?;
                    } else {
                        let node = p.positive.max(p.negative);
                        self.fixed[node] = Some(p.step_to(node, v));
                    }
                }
                SourceValue::Current(i) => {
                    if let Some(ports) = &self.ports {
                        self.rhs[ports.a] = ports.base_a.with(-i);
                        self.rhs[ports.b] = ports.base_b.with(i);
                    }
                }
            }
        }
        if self.coupled.is_some() {
            return self.reduced(excitation, options);
        }
        self.network.solve(&self.fixed, &self.rhs, options)?;
        self.output
            .grounded(self.circuit, &self.network.solution(), excitation);
        Ok(())
    }

    /// Solve the network of the source groups, and correct it until every node of the original
    /// circuit conserves current.
    ///
    /// The equivalent excitations are products of a conductance and a source voltage. Next to a
    /// stiff resistor their rounding alone can exceed the tolerance of the original currents.
    /// The currents that are then missing at the groups excite a correction.
    fn reduced(&mut self, excitation: Excitation, options: SolveOptions) -> Result<(), SolveError> {
        let (Some(groups), output) = (&mut self.coupled, &mut self.output) else {
            return Err(SolveError::InvalidInput);
        };
        output.sweeps = 0;
        let mut best = ElectricCurrent::from_base(f64::INFINITY);
        let mut stalled = 0;
        loop {
            let used = output.sweeps;
            let remaining = SolveOptions {
                max_sweeps: options.max_sweeps - used,
                ..options
            };
            let excited = if used == 0 {
                &self.rhs
            } else {
                &groups.missing
            };
            let solved = self.network.solve(&self.fixed, excited, remaining);
            output.sweeps += solved.map_err(|error| after(used, error))?.sweeps;
            let solution = self.network.solution();
            if used == 0 {
                // Most circuits pass with rounded voltages, which take less work.
                if solution.is_rounded() {
                    groups.round(&solution, output);
                    if groups.balance::<false>(self.circuit, excitation, options, output)? {
                        return Ok(());
                    }
                }
                groups.start(output);
            }
            groups.add(&solution, output);
            if groups.balance::<true>(self.circuit, excitation, options, output)? {
                return Ok(());
            }
            let imbalance = output.residual_amperes;
            stalled = if imbalance < best { 0 } else { stalled + 1 };
            best = best.min(imbalance);
            // Two rounds without a gain show that rounding keeps the rest.
            if stalled == 2 || output.sweeps == options.max_sweeps {
                return Err(SolveError::NoConvergence {
                    sweeps: output.sweeps,
                    max_residual: imbalance,
                });
            }
        }
    }
}

/// Count the sweeps of earlier rounds in an error.
fn after(used: usize, error: SolveError) -> SolveError {
    match error {
        SolveError::NoConvergence {
            sweeps,
            max_residual,
        } => SolveError::NoConvergence {
            sweeps: used + sweeps,
            max_residual,
        },
        other => other,
    }
}
