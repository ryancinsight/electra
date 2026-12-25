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
    system::{Method, State, Step, System, excite_into, pattern, residual_into, stamp_values},
};
use crate::{
    Circuit, ElectricCurrent, ElectricPotential, Element, MnaOptions, Part,
    netlist::waveform::{Defaults, Waveform},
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
    /// Largest physical KCL nodal current residual across all solved instants.
    pub residual_amperes: ElectricCurrent,
    /// Largest physical branch-equation voltage residual across all solved instants.
    pub residual_volts: ElectricPotential,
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
    /// A step failed physical KCL or branch-voltage acceptance checks.
    Residual {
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
            Self::Residual { step } => {
                write!(
                    f,
                    "step {step} failed physical KCL or branch-voltage residual check"
                )
            }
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
            (name.into(), ElectricPotential::from_base(value))
        })
        .collect();
    let amperes = system
        .branches
        .iter()
        .map(|&index| {
            (
                circuit.part_names.get(index).into(),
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

/// Collect sorted, deduplicated waveform corners `(time, discontinuous)` strictly inside `(0, stop)`.
pub(crate) fn collect_breakpoints(
    circuit: &Circuit,
    stop: f64,
    defaults: Defaults,
    tol: f64,
) -> Vec<(f64, bool)> {
    const MAX_PULSE_PERIODS: usize = 50_000;
    let mut raw: Vec<(f64, bool)> = Vec::new();
    for wf in &circuit.waveforms {
        match wf {
            Waveform::Sin { delay, phase, .. } => {
                if *delay > 0. && *delay < stop {
                    raw.push((*delay, *phase != 0.));
                }
            }
            Waveform::Pulse {
                delay,
                rise,
                fall,
                width,
                period,
                ..
            } => {
                let r = rise.unwrap_or(defaults.edge).max(0.);
                let f = fall.unwrap_or(defaults.edge).max(0.);
                let w = width.unwrap_or(defaults.span).max(0.);
                let p = period.unwrap_or(defaults.span).max(0.);
                let push_edge = |list: &mut Vec<(f64, bool)>, t0: f64| {
                    list.push((t0, r == 0.));
                    list.push((t0 + r, false));
                    list.push((t0 + r + w, f == 0.));
                    list.push((t0 + r + w + f, false));
                };
                if p == 0. {
                    push_edge(&mut raw, *delay);
                } else {
                    let count = if *delay < stop {
                        (((stop - *delay) / p).ceil() as usize).saturating_add(1)
                    } else {
                        0
                    };
                    for k in 0..count.min(MAX_PULSE_PERIODS) {
                        let t0 = *delay + (k as f64) * p;
                        if t0 >= stop {
                            break;
                        }
                        push_edge(&mut raw, t0);
                    }
                }
            }
            Waveform::Pwl { points } => {
                for pair in points.windows(2) {
                    let (t0, v0) = pair[0];
                    let (t1, v1) = pair[1];
                    if t1 == t0 {
                        if v1 != v0 {
                            raw.push((t1, true));
                        }
                    } else {
                        raw.push((t0, false));
                        raw.push((t1, false));
                    }
                }
            }
        }
    }
    raw.retain(|&(t, _)| t > tol && t < stop - tol);
    raw.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, bool)> = Vec::with_capacity(raw.len());
    for (t, disc) in raw {
        if let Some(last) = merged.last_mut()
            && (t - last.0).abs() <= tol
        {
            last.1 |= disc;
        } else {
            merged.push((t, disc));
        }
    }
    merged
}

struct Workspace {
    rhs: Vec<f64>,
    x: Vec<f64>,
    next: Vec<f64>,
    kcl: Vec<f64>,
    incident: Vec<f64>,
}

impl Workspace {
    fn new(dim: usize, nodes: usize) -> Self {
        Self {
            rhs: vec![0.; dim],
            x: vec![0.; dim],
            next: vec![0.; dim],
            kcl: vec![0.; nodes],
            incident: vec![0.; nodes],
        }
    }
}

impl Circuit {
    /// Run the deck's `.tran` request by trapezoidal (with Backward-Euler
    /// discontinuity alignment) integration. See the module documentation for the regime.
    pub fn transient(&self) -> Result<Transient, TranError> {
        let spec = self.tran.ok_or(TranError::MissingDirective)?;
        let spec_step = spec.step.into_base();
        let spec_stop = spec.stop.into_base();
        let spec_start = spec.start.into_base();
        let spec_internal = spec.internal_step().into_base();
        let system = System::new(self);
        let defaults = Defaults {
            edge: spec_step,
            span: spec_stop,
        };
        let limits = MnaOptions::default();
        let i_abs = limits.current_absolute.into_base();
        let v_abs = limits.voltage_absolute.into_base();
        let rel = limits.relative.into_base();

        let dim = system.dim();
        let mut states = vec![State::default(); self.parts.len()];
        let mut ws = Workspace::new(dim, system.nodes);
        let mut sparse_pattern = pattern(self, &system)?;
        stamp_values(self, &system, None, &mut sparse_pattern);
        // Initial state: the DC operating point at the t = 0 source
        // values, with capacitor voltages and inductor currents read
        // from it.
        let mut dc = Lu::factor(dim, &sparse_pattern)?;
        excite_into(self, &system, None, 0., &states, defaults, &mut ws.rhs);
        dc.solve_into(&ws.rhs, &mut ws.x);
        if ws.x.iter().any(|v| !v.is_finite()) {
            return Err(TranError::NonFinite { step: 0 });
        }
        let (mut worst_i, mut worst_v, dc_ok) = residual_into(
            self,
            &system,
            None,
            0.,
            &states,
            defaults,
            &ws.x,
            i_abs,
            v_abs,
            rel,
            &mut ws.kcl,
            &mut ws.incident,
        );
        if !dc_ok {
            return Err(TranError::Residual { step: 0 });
        }
        for (index, part) in self.parts.iter().enumerate() {
            match part.element {
                Element::Capacitor { .. } => {
                    states[index].volts = drop_of(&ws.x, part);
                }
                Element::Inductor { .. } => {
                    states[index].amperes = ws.x[system.branch(index)];
                }
                _ => {}
            }
        }
        let mut samples = Vec::new();
        if spec_start == 0. {
            samples.push(sample(self, &system, 0., &ws.x));
        }

        let ratio = spec_step / spec_internal;
        let per = (ratio - ratio * 1e-12).ceil().max(1.) as u64;
        let h = spec_step / (per as f64);
        let trap_step = Step {
            h,
            method: Method::Trapezoidal,
        };
        stamp_values(self, &system, Some(trap_step), &mut sparse_pattern);
        let mut lu = Lu::factor(dim, &sparse_pattern)?;
        let mut sub_lu: Option<(Step, Lu)> = None;
        let full = (spec_stop / h).floor() as u64;
        let tol = 1e-12 * h;
        let breakpoints = collect_breakpoints(self, spec_stop, defaults, tol);
        let mut bp_idx = 0usize;
        let mut step_index = 0u64;

        let step_to = |factor: &mut Lu,
                       step: Step,
                       t: f64,
                       idx: u64,
                       states: &mut [State],
                       ws: &mut Workspace,
                       worst_i: &mut f64,
                       worst_v: &mut f64|
         -> Result<(), TranError> {
            excite_into(self, &system, Some(step), t, states, defaults, &mut ws.rhs);
            factor.solve_into(&ws.rhs, &mut ws.next);
            if ws.next.iter().any(|v| !v.is_finite()) {
                return Err(TranError::NonFinite { step: idx });
            }
            let (ri, rv, ok) = residual_into(
                self,
                &system,
                Some(step),
                t,
                states,
                defaults,
                &ws.next,
                i_abs,
                v_abs,
                rel,
                &mut ws.kcl,
                &mut ws.incident,
            );
            *worst_i = worst_i.max(ri);
            *worst_v = worst_v.max(rv);
            if !ok {
                return Err(TranError::Residual { step: idx });
            }
            for (index, part) in self.parts.iter().enumerate() {
                let across = drop_of(&ws.next, part);
                match part.element {
                    Element::Capacitor { farads } => {
                        let g = match step.method {
                            Method::Trapezoidal => 2. * farads.into_base() / step.h,
                            Method::BackwardEuler => farads.into_base() / step.h,
                        };
                        states[index].amperes = match step.method {
                            Method::Trapezoidal => {
                                g * across - (g * states[index].volts + states[index].amperes)
                            }
                            Method::BackwardEuler => g * (across - states[index].volts),
                        };
                        states[index].volts = across;
                    }
                    Element::Inductor { .. } => {
                        states[index].amperes = ws.next[system.branch(index)];
                        states[index].volts = across;
                    }
                    _ => {}
                }
            }
            std::mem::swap(&mut ws.x, &mut ws.next);
            Ok(())
        };

        let mut step_sub = |step: Step,
                            t: f64,
                            idx: u64,
                            states: &mut [State],
                            ws: &mut Workspace,
                            worst_i: &mut f64,
                            worst_v: &mut f64|
         -> Result<(), TranError> {
            let factor = match &mut sub_lu {
                Some((cached, factor))
                    if cached.method == step.method && (cached.h - step.h).abs() <= tol =>
                {
                    factor
                }
                Some((cached, factor)) => {
                    stamp_values(self, &system, Some(step), &mut sparse_pattern);
                    factor.refresh_or_refactor(&sparse_pattern)?;
                    *cached = step;
                    factor
                }
                None => {
                    stamp_values(self, &system, Some(step), &mut sparse_pattern);
                    let factor = Lu::factor(dim, &sparse_pattern)?;
                    &mut sub_lu.insert((step, factor)).1
                }
            };
            step_to(factor, step, t, idx, states, ws, worst_i, worst_v)
        };

        let mut t_curr = 0_f64;
        let mut advance_to = |t_target: f64, record: bool| -> Result<(), TranError> {
            while bp_idx < breakpoints.len() && breakpoints[bp_idx].0 <= t_target + tol {
                let (t_bp, disc) = breakpoints[bp_idx];
                bp_idx += 1;
                if t_bp <= t_curr + tol {
                    continue;
                }
                let dt = t_bp - t_curr;
                step_index += 1;
                if !disc && (dt - h).abs() <= tol {
                    step_to(
                        &mut lu,
                        trap_step,
                        t_bp,
                        step_index,
                        &mut states,
                        &mut ws,
                        &mut worst_i,
                        &mut worst_v,
                    )?;
                } else {
                    let step = Step {
                        h: dt,
                        method: if disc {
                            Method::BackwardEuler
                        } else {
                            Method::Trapezoidal
                        },
                    };
                    step_sub(
                        step,
                        t_bp,
                        step_index,
                        &mut states,
                        &mut ws,
                        &mut worst_i,
                        &mut worst_v,
                    )?;
                }
                t_curr = t_bp;
            }
            let dt = t_target - t_curr;
            if dt > tol {
                step_index += 1;
                if (dt - h).abs() <= tol {
                    step_to(
                        &mut lu,
                        trap_step,
                        t_target,
                        step_index,
                        &mut states,
                        &mut ws,
                        &mut worst_i,
                        &mut worst_v,
                    )?;
                } else {
                    let step = Step {
                        h: dt,
                        method: Method::Trapezoidal,
                    };
                    step_sub(
                        step,
                        t_target,
                        step_index,
                        &mut states,
                        &mut ws,
                        &mut worst_i,
                        &mut worst_v,
                    )?;
                }
                t_curr = t_target;
            }
            if record && t_target >= spec_start {
                samples.push(sample(self, &system, t_target, &ws.x));
            }
            Ok(())
        };

        for k in 1..=full {
            let t = k as f64 * h;
            advance_to(t, k % per == 0)?;
        }
        let remainder = spec_stop - full as f64 * h;
        if remainder > 1e-9 * h {
            advance_to(spec_stop, true)?;
        }
        Ok(Transient {
            step: Time::from_base(h),
            samples,
            residual_amperes: ElectricCurrent::from_base(worst_i),
            residual_volts: ElectricPotential::from_base(worst_v),
        })
    }
}

fn drop_of(x: &[f64], part: &Part) -> f64 {
    let at = |node: usize| if node == 0 { 0. } else { x[node - 1] };
    at(part.positive) - at(part.negative)
}
