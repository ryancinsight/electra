//! Solutions of one circuit with other values of its linear parts.
use super::circuit::Closed;
use super::solve::{Iterate, Session};
use super::{MnaError, NewtonOptions, NonlinearCircuit, NonlinearError, NonlinearPoint};
use crate::analysis::excitation::CurrentSum;
use crate::analysis::mna::direct::sparse::Replay;
use crate::device::Controlled;
use crate::semiconductor::{DiodeModel, PowerMosfet};
use crate::{Circuit, ElectricCurrent, ElectricPotential, Element};
use athena_core::LinearOperator;

/// Quantity that a tolerance analysis watches.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Output {
    /// Potential of a node.
    Voltage(usize),
    /// Current through a linear part.
    Current(usize),
}

/// Derivatives of an output by the value of one part.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Slope {
    /// Change of the output for a change of the value by its nominal size.
    pub relative: f64,
    /// Change of the output for a change of a source by one unit.
    pub absolute: f64,
}

/// Solver that starts every variation from the nominal solution, so that its result does
/// not depend on the variations before it.
pub(crate) struct Varied<'c, 'm> {
    net: &'c Closed<'m>,
    session: Session<'c, 'm, &'m DiodeModel, &'m PowerMosfet>,
    start: Iterate,
    nominal_factor: Option<Replay>,
    /// Voltage-defined branch of each part that has one.
    branches: Vec<Option<usize>>,
    /// Present factor on the nominal value of each part.
    factors: Vec<f64>,
    /// Unit vector of an output and the solution of the transposed equations.
    adjoint: [Vec<f64>; 2],
}

impl<'c, 'm> Varied<'c, 'm> {
    pub fn new(
        net: &'c NonlinearCircuit<'m>,
        options: NewtonOptions,
    ) -> Result<Self, NonlinearError> {
        let net = &net.net;
        let circuit = &net.circuit;
        let mut session = Session::new(net, options, None)?;
        let sums = vec![CurrentSum::default(); circuit.names.len()];
        session.values = Some((circuit.values(), sums));
        session.run(None)?;
        let mut next = 0;
        let branches = circuit.parts.iter().map(|part| {
            circuit.voltage_output(part).then(|| {
                next += 1;
                next - 1
            })
        });
        let order = session.system.dimension() - 1;
        let mut varied = Self {
            net,
            branches: branches.collect(),
            factors: vec![1.; circuit.parts.len()],
            start: session.now.clone(),
            nominal_factor: None,
            adjoint: [vec![0.; order], vec![0.; order]],
            session,
        };
        varied.reorder()?;
        varied.nominal_factor = varied.session.factor.clone();
        Ok(varied)
    }

    /// Solve the nominal circuit from its solution, with the pivot order that suits it there.
    ///
    /// The first solution came from the resting devices and can have another order. The bits
    /// of a variation follow from this order, so it has to be the same one every time.
    fn reorder(&mut self) -> Result<(), NonlinearError> {
        self.set((0..self.net.circuit.parts.len()).map(|part| (part, [1., 0.])))?;
        self.session.factor = None;
        self.session.now.clone_from(&self.start);
        self.session.run(None)?;
        self.session.reordered = false;
        Ok(())
    }

    /// The last solution.
    pub fn point(&self) -> &NonlinearPoint<'c> {
        &self.session.point
    }

    pub fn read(&self, output: Output) -> f64 {
        let probes = &self.point().linear.probes;
        match output {
            Output::Voltage(node) => probes.volts[node].1.into_base(),
            Output::Current(part) => probes.amperes[part].1.into_base(),
        }
    }

    /// Solve with `change` applied to the listed parts: a factor on the nominal value and
    /// then a sum in SI units.
    pub fn solve(
        &mut self,
        changes: impl Iterator<Item = (usize, [f64; 2])>,
    ) -> Result<(), NonlinearError> {
        if self.session.reordered || self.session.factor.is_none() {
            // Restore the pivot order of the nominal circuit without re-solving nominal.
            match (&mut self.session.factor, &self.nominal_factor) {
                (Some(dst), Some(src)) => dst.clone_from(src),
                (dst, Some(src)) => *dst = Some(src.clone()),
                _ => self.reorder()?,
            }
            self.session.reordered = false;
        }
        self.set(changes)?;
        self.session.now.clone_from(&self.start);
        let Err(lost) = self.session.run(None) else {
            return Ok(());
        };
        // The solution can lie closer to the resting devices than to the nominal solution.
        self.session.rest();
        self.session.reordered = true;
        self.session.run(None).map_err(|_| lost)
    }

    /// Take the changes into the equations.
    fn set(&mut self, changes: impl Iterator<Item = (usize, [f64; 2])>) -> Result<(), MnaError> {
        let Some((values, _)) = &mut self.session.values else {
            return Ok(());
        };
        let nominal = &self.net.circuit;
        let mut sources_changed = false;
        for (at, [factor, sum]) in changes {
            self.factors[at] = factor;
            let part = &mut values.parts[at];
            match (&mut part.element, &nominal.parts[at].element) {
                (Element::Resistor { branch }, _) => {
                    let to = &mut values.branches[*branch].conductance;
                    *to = nominal.branches[*branch].conductance / factor;
                }
                (Element::Voltage { volts }, Element::Voltage { volts: from }) => {
                    *volts = *from * factor + ElectricPotential::from_base(sum);
                    sources_changed = true;
                }
                (Element::Current { amperes }, Element::Current { amperes: from }) => {
                    *amperes = *from * factor + ElectricCurrent::from_base(sum);
                    sources_changed = true;
                }
                (Element::Controlled(law), _) => {
                    values.controlled[*law] = nominal.controlled[*law].scaled(factor);
                }
                (Element::Capacitor { .. }, Element::Capacitor { .. })
                | (Element::Inductor { .. }, Element::Inductor { .. }) => {}
                _ => unreachable!("values keep the kind of each part"),
            }
        }
        self.session.refresh_matrix()?;
        if sources_changed {
            self.session.refresh_sources()?;
        }
        Ok(())
    }

    /// Derivatives of an output at the last solution, by one solution of the transposed
    /// equations (Tellegen's theorem).
    pub fn slopes(&mut self, output: Output, slopes: &mut Vec<Slope>) -> Result<(), MnaError> {
        let nodes = self.session.system.node_count();
        let circuit: &Circuit = match &self.session.values {
            Some((values, _)) => values,
            None => &self.net.circuit,
        };
        let system = &self.session.system;
        let x = &self.session.now.x;
        let probes = &self.session.point.linear.probes;
        let [unit, answer] = &mut self.adjoint;
        unit.fill(0.);
        // An output that contains the value of a part also depends on it directly.
        let mut direct = None;
        let mut seed = |at: usize, value: f64| {
            if at != 0 {
                unit[at - 1] += value;
            }
        };
        let branch_unit = |branch: usize| system.sources[branch].current_unit.into_base();
        match output {
            Output::Voltage(node) => seed(node, 1.),
            Output::Current(at) => {
                let part = &circuit.parts[at];
                let current = probes.amperes[at].1.into_base();
                match part.element {
                    Element::Resistor { branch } => {
                        let g = circuit.branches[branch].conductance.into_base();
                        seed(part.positive, g);
                        seed(part.negative, -g);
                        direct = Some((
                            at,
                            Slope {
                                relative: -current,
                                absolute: 0.,
                            },
                        ));
                    }
                    Element::Current { .. } => {
                        direct = Some((
                            at,
                            Slope {
                                relative: 0.,
                                absolute: 1.,
                            },
                        ));
                    }
                    Element::Controlled(law) => match circuit.controlled[law] {
                        Controlled::Transconductance([a, b], g) => {
                            seed(a, g.into_base());
                            seed(b, -g.into_base());
                            direct = Some((
                                at,
                                Slope {
                                    relative: current,
                                    absolute: 0.,
                                },
                            ));
                        }
                        Controlled::CurrentGain(sense, gain) => {
                            seed(nodes + sense, gain.into_base() * branch_unit(sense));
                            direct = Some((
                                at,
                                Slope {
                                    relative: current,
                                    absolute: 0.,
                                },
                            ));
                        }
                        _ => (),
                    },
                    Element::Voltage { .. }
                    | Element::Capacitor { .. }
                    | Element::Inductor { .. } => (),
                }
                if let Some(branch) = self.branches[at] {
                    seed(nodes + branch, branch_unit(branch));
                }
            }
        }
        let Some(factor) = &mut self.session.factor else {
            return Err(MnaError::Backend("no factor of the solved circuit"));
        };
        factor.solve_transpose(unit, answer);
        if !answer.iter().all(|v| v.is_finite()) {
            return Err(MnaError::Arithmetic);
        }
        // Effect of a current that leaves the node.
        let leak = |node: usize| match node {
            0 => 0.,
            n => answer[n - 1] / system.unit(n),
        };
        slopes.clear();
        for (at, part) in circuit.parts.iter().enumerate() {
            // The slope by the logarithm of a value becomes that by its factor.
            let factor = self.factors[at];
            let through = leak(part.positive) - leak(part.negative);
            let current = probes.amperes[at].1.into_base();
            let mut slope = match (part.element, self.branches[at]) {
                (Element::Resistor { .. }, _) => Slope {
                    relative: through * current,
                    absolute: 0.,
                },
                (Element::Voltage { .. }, Some(branch)) => Slope {
                    relative: 0.,
                    absolute: answer[nodes + branch - 1],
                },
                (Element::Controlled(_), Some(branch)) => {
                    let drop = x.difference(part.positive, part.negative);
                    let weight = system.output_weight(branch);
                    Slope {
                        relative: answer[nodes + branch - 1] * weight * drop,
                        absolute: 0.,
                    }
                }
                (Element::Current { .. }, _) => Slope {
                    relative: 0.,
                    absolute: -through,
                },
                (Element::Capacitor { .. }, _) | (Element::Inductor { .. }, _) => Slope::default(),
                _ => Slope {
                    relative: -through * current,
                    absolute: 0.,
                },
            };
            if let Some((_, extra)) = direct.filter(|(to, _)| *to == at) {
                slope.relative += extra.relative;
                slope.absolute += extra.absolute;
            }
            slope.relative = match self.net.circuit.parts[at].element {
                Element::Voltage { volts } => slope.absolute * volts.into_base(),
                Element::Current { amperes } => slope.absolute * amperes.into_base(),
                _ => slope.relative / factor,
            };
            slopes.push(slope);
        }
        Ok(())
    }
}
