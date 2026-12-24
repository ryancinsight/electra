//! Fixed-step trapezoidal transient integration of a parsed circuit.
//!
//! The circuit's `.tran` spec ([`super::TranSpec`]) is stepped at an internal
//! step no larger than the spec's maximum (or print) step and dividing
//! the print step, so reported samples land exactly on solver steps; the
//! step actually taken is reported in the result. Capacitors and
//! inductors enter through their trapezoidal companion models — a
//! capacitor as a conductance with a history current source, an inductor
//! as a branch relation — so the system matrix is constant at a fixed
//! step and is factored once. Independent sources follow their waveform
//! specification, or their DC value when they carry none.
//!
//! The initial state is the DC operating point at the sources' t = 0
//! values (capacitor voltages and inductor currents taken from it), not
//! the sources' DC qualifiers: a `DC 5 SIN(...)` source starts its
//! transient at the waveform's t = 0 value. The regime is linear
//! circuits; a singular system (for example a node tied only to a
//! capacitor) fails closed rather than gmin-stepping. As in SPICE, a
//! source that steps discontinuously at t = 0 shows the trapezoidal
//! first-step artifact (the first step integrates from the pre-step
//! companion current); ramped and sinusoidal starts are unaffected.

use super::{
    lu::Lu,
    system::{State, System, assemble, excite},
};
use crate::{
    Circuit, ElectricCurrent, ElectricPotential, Element, Part, netlist::waveform::Defaults,
};
use aequitas::systems::si::quantities::Time;
use std::{error::Error, fmt};

/// One reported instant of a transient run.
#[derive(Debug)]
pub struct TranSample {
    /// The instant, measured from t = 0.
    pub time: Time,
    /// Every named node voltage, reference first.
    pub volts: Vec<(Box<str>, ElectricPotential)>,
    /// Every voltage-defined branch current (V, L, E and H parts), in
    /// deck order: the current from the part's first terminal to its
    /// second through the part.
    pub amperes: Vec<(Box<str>, ElectricCurrent)>,
}

/// A completed transient run.
#[derive(Debug)]
pub struct Transient {
    /// The internal step the solver actually took.
    pub step: Time,
    /// Samples from the spec's start time through its stop time.
    pub samples: Vec<TranSample>,
}

/// Why a transient run could not be produced.
#[derive(Debug)]
pub enum TranError {
    /// The deck carries no `.tran` directive or `tran` control command.
    MissingDirective,
    /// The (initial or companion) system has no unique solution.
    Singular,
    /// A step produced a non-finite value.
    NonFinite {
        /// The failing step index, counted from t = 0.
        step: u64,
    },
}

impl fmt::Display for TranError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDirective => {
                write!(f, "deck carries no .tran directive or tran control command")
            }
            Self::Singular => write!(f, "transient system is singular"),
            Self::NonFinite { step } => write!(f, "step {step} produced a non-finite value"),
        }
    }
}

impl Error for TranError {}

fn sample(circuit: &Circuit, system: &System, t: f64, x: &[f64]) -> TranSample {
    let volts = circuit
        .names
        .iter()
        .enumerate()
        .map(|(id, name)| {
            let value = if id == 0 { 0. } else { x[id - 1] };
            (
                name.clone().into_boxed_str(),
                ElectricPotential::from_base(value),
            )
        })
        .collect();
    let amperes = system
        .branches
        .iter()
        .map(|&index| {
            (
                circuit.parts[index].name.clone().into_boxed_str(),
                ElectricCurrent::from_base(x[system.branch(index)]),
            )
        })
        .collect();
    TranSample {
        time: Time::from_base(t),
        volts,
        amperes,
    }
}

impl Circuit {
    /// Run the deck's `.tran` request by fixed-step trapezoidal
    /// integration. See the module documentation for the regime.
    pub fn transient(&self) -> Result<Transient, TranError> {
        let spec = self.tran.ok_or(TranError::MissingDirective)?;
        let system = System::new(self);
        let defaults = Defaults {
            edge: spec.step,
            span: spec.stop,
        };
        let mut states = vec![State::default(); self.parts.len()];
        // Initial state: the DC operating point at the t = 0 source
        // values, with capacitor voltages and inductor currents read
        // from it.
        let dc = Lu::factor(assemble(self, &system, None))?;
        let x = dc.solve(excite(self, &system, None, 0., &states, defaults));
        if x.iter().any(|v| !v.is_finite()) {
            return Err(TranError::NonFinite { step: 0 });
        }
        for (index, part) in self.parts.iter().enumerate() {
            match part.element {
                Element::Capacitor { .. } => {
                    states[index].volts = drop_of(&x, part);
                }
                Element::Inductor { .. } => {
                    states[index].amperes = x[system.branch(index)];
                }
                _ => {}
            }
        }
        let mut samples = Vec::new();
        if spec.start == 0. {
            samples.push(sample(self, &system, 0., &x));
        }
        // The internal step: no larger than the spec's bound and an
        // exact divisor of the print step, so samples land on steps.
        // The ratio is shrunk by a relative epsilon first so a divisor
        // that is integral in decimal (1 ms / 1 us) is not rounded up
        // by binary representation error.
        let ratio = spec.step / spec.internal_step();
        let per = (ratio - ratio * 1e-12).ceil().max(1.);
        let h = spec.step / per;
        let lu = Lu::factor(assemble(self, &system, Some(h)))?;
        let full = (spec.stop / h).floor() as u64;
        let mut x = x;
        let step_to = |lu: &Lu,
                       h: f64,
                       t: f64,
                       index: u64,
                       states: &mut [State],
                       x: &mut Vec<f64>|
         -> Result<(), TranError> {
            let rhs = excite(self, &system, Some(h), t, states, defaults);
            let next = lu.solve(rhs);
            if next.iter().any(|v| !v.is_finite()) {
                return Err(TranError::NonFinite { step: index });
            }
            for (index, part) in self.parts.iter().enumerate() {
                let across = drop_of(&next, part);
                match part.element {
                    Element::Capacitor { farads } => {
                        let g = 2. * farads.into_base() / h;
                        states[index].amperes =
                            g * across - (g * states[index].volts + states[index].amperes);
                        states[index].volts = across;
                    }
                    Element::Inductor { .. } => {
                        states[index].amperes = next[system.branch(index)];
                        states[index].volts = across;
                    }
                    _ => {}
                }
            }
            *x = next;
            Ok(())
        };
        for k in 1..=full {
            let t = k as f64 * h;
            step_to(&lu, h, t, k, &mut states, &mut x)?;
            if k % (per as u64) == 0 && t >= spec.start {
                samples.push(sample(self, &system, t, &x));
            }
        }
        // A stop time that is not a whole number of steps gets one
        // shorter final step, factored at its own step size.
        let remainder = spec.stop - full as f64 * h;
        if remainder > 1e-9 * h {
            let lu = Lu::factor(assemble(self, &system, Some(remainder)))?;
            step_to(&lu, remainder, spec.stop, full + 1, &mut states, &mut x)?;
            if spec.stop >= spec.start {
                samples.push(sample(self, &system, spec.stop, &x));
            }
        }
        Ok(Transient {
            step: Time::from_base(h),
            samples,
        })
    }
}

fn drop_of(x: &[f64], part: &Part) -> f64 {
    let at = |node: usize| if node == 0 { 0. } else { x[node - 1] };
    at(part.positive) - at(part.negative)
}
