//! Array-level piezoelectric transducer assembly (`#165`) binding per-element drive waveforms,
//! a shared immutable [`ModalTable`], per-element modal states, and a pure-data
//! [`AcousticLoadChannel`] for two-way acoustic coupling (e.g., `kwavers`).

use super::modal::{ModalElement, ModalError, ModalStepOutput, ModalTable, ModalTransducerState};
use crate::analysis::tran::Transient;
use aequitas::systems::si::quantities::{
    Acceleration, Angle, ElectricCurrent, ElectricPotential, ElectricalImpedance, Force, Frequency,
    Mass, Pressure, Time, Velocity,
};
use std::f64::consts::TAU;
use std::sync::Arc;

/// Electrical drive binding for one element in a [`ModalPiezoArray`].
#[derive(Clone, Debug, PartialEq)]
pub enum ElementDrive {
    /// Shorted / receive-only element (`V_src = 0 V`).
    Shorted,
    /// Constant DC bias voltage.
    Constant(ElectricPotential),
    /// Windowed sinusoidal tone burst with programmable focal delay (phased-array TX).
    ToneBurst {
        /// Peak drive voltage amplitude.
        amplitude: ElectricPotential,
        /// Carrier frequency `f_0`.
        frequency: Frequency,
        /// Number of carrier cycles in the burst (`> 0`).
        cycles: f64,
        /// Transmit firing delay `t_delay >= 0`.
        delay: Time,
        /// Carrier phase offset.
        phase: Angle,
        /// Optional series source impedance `R_s >= 0` (exact Norton-coupled terminal voltage).
        source_impedance: ElectricalImpedance,
    },
    /// Piecewise-linear voltage waveform sampled from an `electra-circuit` transient run or
    /// arbitrary DAC buffer, with optional series source impedance `R_s >= 0`.
    Sampled {
        /// Strictly non-decreasing sample instants (`s`).
        times: Vec<Time>,
        /// Voltage samples (`V`) matching `times`.
        voltages: Vec<ElectricPotential>,
        /// Optional series source impedance `R_s >= 0`.
        source_impedance: ElectricalImpedance,
    },
}

impl ElementDrive {
    /// Bind an element drive directly to a node voltage trace from a solved [`Transient`] netlist
    /// run (ASCII case-insensitive node lookup).
    #[must_use]
    pub fn from_transient(
        transient: &Transient,
        node: &str,
        source_impedance: ElectricalImpedance,
    ) -> Option<Self> {
        let mut times = Vec::with_capacity(transient.samples.len());
        let mut voltages = Vec::with_capacity(transient.samples.len());
        for sample in &transient.samples {
            let v = if node == "0" || node.eq_ignore_ascii_case("gnd") {
                ElectricPotential::default()
            } else {
                sample
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(node))?
                    .1
            };
            times.push(sample.time);
            voltages.push(v);
        }
        (!times.is_empty()).then_some(Self::Sampled {
            times,
            voltages,
            source_impedance,
        })
    }

    /// Bind an element drive directly to a differential node voltage `V(pos) - V(neg)` from a
    /// solved [`Transient`] netlist run.
    #[must_use]
    pub fn from_transient_diff(
        transient: &Transient,
        pos: &str,
        neg: &str,
        source_impedance: ElectricalImpedance,
    ) -> Option<Self> {
        let lookup = |sample: &crate::TranSample, name: &str| -> Option<f64> {
            if name == "0" || name.eq_ignore_ascii_case("gnd") {
                Some(0.0)
            } else {
                sample
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(name))
                    .map(|(_, v)| v.into_base())
            }
        };
        let mut times = Vec::with_capacity(transient.samples.len());
        let mut voltages = Vec::with_capacity(transient.samples.len());
        for sample in &transient.samples {
            let vp = lookup(sample, pos)?;
            let vn = lookup(sample, neg)?;
            times.push(sample.time);
            voltages.push(ElectricPotential::from_base(vp - vn));
        }
        (!times.is_empty()).then_some(Self::Sampled {
            times,
            voltages,
            source_impedance,
        })
    }

    /// Evaluate the open-circuit drive voltage `V_src(time)` and series source resistance (`Ω`).
    #[must_use]
    pub fn sample(&self, time: Time) -> (ElectricPotential, f64) {
        let t = time.into_base();
        if !t.is_finite() {
            return (ElectricPotential::from_base(f64::NAN), 0.0);
        }
        match self {
            Self::Shorted => (ElectricPotential::default(), 0.0),
            Self::Constant(v) => (*v, 0.0),
            Self::ToneBurst {
                amplitude,
                frequency,
                cycles,
                delay,
                phase,
                source_impedance,
            } => {
                let f = frequency.into_base();
                let t0 = delay.into_base();
                let r_s = source_impedance.into_base();
                if !(f.is_finite()
                    && f > 0.0
                    && cycles.is_finite()
                    && *cycles > 0.0
                    && t0.is_finite())
                    || t < t0
                {
                    return (ElectricPotential::default(), r_s);
                }
                let local = t - t0;
                let duration = *cycles / f;
                if local > duration {
                    return (ElectricPotential::default(), r_s);
                }
                let v = amplitude.into_base() * (TAU * f * local + phase.into_base()).sin();
                (ElectricPotential::from_base(v), r_s)
            }
            Self::Sampled {
                times,
                voltages,
                source_impedance,
            } => {
                let r_s = source_impedance.into_base();
                if times.is_empty() || voltages.is_empty() {
                    return (ElectricPotential::default(), r_s);
                }
                let n = times.len().min(voltages.len());
                if t <= times[0].into_base() {
                    return (voltages[0], r_s);
                }
                if t >= times[n - 1].into_base() {
                    return (voltages[n - 1], r_s);
                }
                let idx = times[..n].partition_point(|ti| ti.into_base() <= t);
                let i1 = idx.min(n - 1);
                let i0 = i1.saturating_sub(1);
                let t0 = times[i0].into_base();
                let t1 = times[i1].into_base();
                let alpha = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
                let v0 = voltages[i0].into_base();
                let v1 = voltages[i1].into_base();
                (ElectricPotential::from_base(v0 + alpha * (v1 - v0)), r_s)
            }
        }
    }
}

/// Surface kinematic readout (modal velocities and accelerations) for one array element
/// exported to an [`AcousticLoadChannel`].
#[derive(Clone, Debug, PartialEq)]
pub struct ElementAcceleration {
    /// Zero-based element index in the array.
    pub element: usize,
    /// Per-mode exact Duhamel velocities `q_m'` (`m/s`).
    pub modal_velocities: Vec<Velocity>,
    /// Net surface velocity `Σ_m q_m'` (`m/s`).
    pub surface_velocity: Velocity,
    /// Per-mode accelerations `q_m''` (`m/s²`).
    pub modal_accelerations: Vec<Acceleration>,
    /// Net surface acceleration `Σ_m q_m''` (`m/s²`).
    pub surface_acceleration: Acceleration,
}

/// External acoustic load returned by an [`AcousticLoadChannel`] for one array element.
///
/// The total opposing modal load force applied to mode `m` is
/// `F_load,m = A_eff,m * modal_pressures[m] + modal_forces[m]`.
#[derive(Clone, Debug, PartialEq)]
pub struct ElementModalForce {
    /// Zero-based element index in the array.
    pub element: usize,
    /// Per-mode projected acoustic surface pressure `p_m` (`Pa`), multiplied by `A_eff,m`.
    pub modal_pressures: Vec<Pressure>,
    /// Per-mode direct opposing modal force `F_m` (`N`).
    pub modal_forces: Vec<Force>,
}

impl ElementModalForce {
    /// Construct a zero-load buffer for `element` with `mode_count` modes.
    #[must_use]
    pub fn zero(element: usize, mode_count: usize) -> Self {
        Self {
            element,
            modal_pressures: vec![Pressure::default(); mode_count],
            modal_forces: vec![Force::default(); mode_count],
        }
    }

    /// Clear all pressures and forces back to zero.
    pub fn clear(&mut self) {
        self.modal_pressures.fill(Pressure::default());
        self.modal_forces.fill(Force::default());
    }
}

/// Pure-data coupling boundary between Electra's [`ModalPiezoArray`] and an external acoustic
/// field solver (such as `kwavers` FDTD / k-space / BEM).
///
/// Electra supplies per-element modal accelerations `&[ElementAcceleration]` and receives
/// per-element modal surface pressures / forces in `&mut [ElementModalForce]`.
///
/// To prevent explicit added-mass instability in water-loaded PMUTs (`m_rad >> m_mech`),
/// implementations may report their diagonal added fluid mass via [`Self::added_fluid_mass`],
/// which [`ModalPiezoArray`] automatically splits onto the mechanical LHS (`m_eff = m_mech + m_rad`),
/// leaving only the residual/mutual radiation force on the RHS.
pub trait AcousticLoadChannel {
    /// Evaluate per-element opposing acoustic loads at `time` over step `dt` from the elements'
    /// current modal accelerations.
    fn evaluate_loads(
        &mut self,
        time: Time,
        dt: Time,
        accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    );

    /// Optional per-element, per-mode diagonal added fluid mass `m_rad >= 0` (`kg`) moved onto
    /// the mechanical LHS (`m_eff = m_m + m_rad`) to ensure unconditional stability under heavy
    /// fluid loading. Defaults to `0 kg`.
    fn added_fluid_mass(&self, _element: usize, _mode: usize) -> Mass {
        Mass::from_base(0.0)
    }

    /// Notify the channel that the current time step ending at `time` (width `dt`) has converged
    /// and been committed by [`ModalPiezoArray`]. Defaults to a no-op.
    fn commit_step(&mut self, _time: Time, _dt: Time) {}

    /// Notify the channel that the current trial time step failed or diverged and will not be
    /// committed, allowing stateful channels to discard trial state before an adaptive retry.
    /// Defaults to a no-op.
    fn rollback_step(&mut self) {}
}

/// Vacuum / unloaded [`AcousticLoadChannel`] returning zero pressure and force on all elements.
#[derive(Clone, Copy, Debug, Default)]
pub struct UnloadedChannel;

impl AcousticLoadChannel for UnloadedChannel {
    fn evaluate_loads(
        &mut self,
        _time: Time,
        _dt: Time,
        _accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    ) {
        for load in out_loads {
            load.clear();
        }
    }
}

/// Pure-data lumped self-and-mutual acoustic radiation channel (`R_rad` damping + optional
/// diagonal `m_rad` added mass and off-diagonal mutual fluid inertia `M_mutual`) for verifying
/// multi-element crosstalk, reciprocity, and water-loaded stability inside Electra without
/// pulling any 3D PDE solver into the electrical crate.
///
/// Computes `F_load[i, m] = Σ_j R_rad[i, j] * v_est[j, m] + Σ_{j != i} M_mut[i, j] * a[j, m]`
/// (with diagonal `M_diag[i]` reported via [`AcousticLoadChannel::added_fluid_mass`] so it is
/// integrated implicitly on the LHS!).
#[derive(Clone, Debug)]
pub struct RadiationImpedanceChannel {
    elements: usize,
    /// Diagonal added fluid mass `m_rad[i]` (`kg`, placed on LHS).
    pub diagonal_added_mass: Vec<Mass>,
    /// Row-major `N x N` mutual radiation resistance matrix (`N·s/m`), driven by integrated velocity.
    pub resistance_matrix_n_s_per_m: Vec<f64>,
    /// Row-major `N x N` off-diagonal mutual added-mass matrix (`kg`, `i != j` entries applied on RHS).
    pub mutual_mass_matrix_kg: Vec<f64>,
    /// Committed velocity & acceleration from the previous completed time step.
    vel_est: Vec<Vec<f64>>,
    prev_accel: Vec<Vec<f64>>,
    /// Latest trial velocity & acceleration from the current time step's sub-iterations.
    last_trial_vel: Vec<Vec<f64>>,
    last_trial_accel: Vec<Vec<f64>>,
    has_uncommitted_trial: bool,
    committed_time: f64,
    trial_time: f64,
}

impl RadiationImpedanceChannel {
    /// Create a symmetric lumped radiation channel for `elements` elements with `modes` modes.
    pub fn new(
        elements: usize,
        modes: usize,
        diagonal_added_mass: Vec<Mass>,
        resistance_matrix_n_s_per_m: Vec<f64>,
        mutual_mass_matrix_kg: Vec<f64>,
    ) -> Result<Self, ModalError> {
        if diagonal_added_mass.len() != elements {
            return Err(ModalError::DimensionMismatch {
                expected: elements,
                got: diagonal_added_mass.len(),
            });
        }
        if resistance_matrix_n_s_per_m.len() != elements * elements {
            return Err(ModalError::DimensionMismatch {
                expected: elements * elements,
                got: resistance_matrix_n_s_per_m.len(),
            });
        }
        if mutual_mass_matrix_kg.len() != elements * elements {
            return Err(ModalError::DimensionMismatch {
                expected: elements * elements,
                got: mutual_mass_matrix_kg.len(),
            });
        }
        if !diagonal_added_mass
            .iter()
            .all(|m| m.into_base().is_finite() && m.into_base() >= 0.0)
        {
            return Err(ModalError::InvalidParameter(
                "diagonal_added_mass entries must be finite and >= 0",
            ));
        }
        if !resistance_matrix_n_s_per_m.iter().all(|r| r.is_finite())
            || !mutual_mass_matrix_kg.iter().all(|m| m.is_finite())
        {
            return Err(ModalError::InvalidParameter(
                "radiation resistance and mutual mass matrices must be finite",
            ));
        }
        Ok(Self {
            elements,
            diagonal_added_mass,
            resistance_matrix_n_s_per_m,
            mutual_mass_matrix_kg,
            vel_est: vec![vec![0.0; modes]; elements],
            prev_accel: vec![vec![0.0; modes]; elements],
            last_trial_vel: vec![vec![0.0; modes]; elements],
            last_trial_accel: vec![vec![0.0; modes]; elements],
            has_uncommitted_trial: false,
            committed_time: f64::NEG_INFINITY,
            trial_time: f64::NEG_INFINITY,
        })
    }

    /// Last committed simulation time, if any step has been committed.
    #[must_use]
    pub fn committed_time(&self) -> Option<Time> {
        self.committed_time
            .is_finite()
            .then(|| Time::from_base(self.committed_time))
    }

    /// Reset all integrated velocity/acceleration state back to rest so the channel can be reused
    /// across fresh simulation runs starting from `t = 0`.
    pub fn reset(&mut self) {
        for v in &mut self.vel_est {
            v.fill(0.0);
        }
        for a in &mut self.prev_accel {
            a.fill(0.0);
        }
        for v in &mut self.last_trial_vel {
            v.fill(0.0);
        }
        for a in &mut self.last_trial_accel {
            a.fill(0.0);
        }
        self.has_uncommitted_trial = false;
        self.committed_time = f64::NEG_INFINITY;
        self.trial_time = f64::NEG_INFINITY;
    }
}

impl AcousticLoadChannel for RadiationImpedanceChannel {
    fn evaluate_loads(
        &mut self,
        time: Time,
        dt: Time,
        accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    ) {
        let t = time.into_base();
        let dt_s = dt.into_base();
        let n = self.elements.min(accelerations.len()).min(out_loads.len());
        // Support standalone callers that invoke `evaluate_loads` directly without `commit_step`:
        // auto-commit the previous step's trial state only when time strictly advances past it.
        if self.has_uncommitted_trial && t > self.trial_time + 1e-18 {
            self.vel_est.clone_from(&self.last_trial_vel);
            self.prev_accel.clone_from(&self.last_trial_accel);
            self.committed_time = self.trial_time;
        }
        self.trial_time = t;
        for (i, acc) in accelerations.iter().enumerate().take(n) {
            let nm = acc
                .modal_accelerations
                .len()
                .max(acc.modal_velocities.len());
            if self.vel_est[i].len() < nm {
                self.vel_est[i].resize(nm, 0.0);
                self.prev_accel[i].resize(nm, 0.0);
                self.last_trial_vel[i].resize(nm, 0.0);
                self.last_trial_accel[i].resize(nm, 0.0);
            }
            for m in 0..nm {
                let a_now = acc
                    .modal_accelerations
                    .get(m)
                    .map_or(0.0, |a| a.into_base());
                self.last_trial_accel[i][m] = a_now;
                // Prefer exact Duhamel modal velocities when supplied; fall back to trapezoidal
                // integration of acceleration only for callers that omit modal velocities.
                self.last_trial_vel[i][m] = acc.modal_velocities.get(m).map_or_else(
                    || self.vel_est[i][m] + 0.5 * dt_s * (self.prev_accel[i][m] + a_now),
                    |v| v.into_base(),
                );
            }
        }
        self.has_uncommitted_trial = true;
        for (i, load) in out_loads.iter_mut().enumerate().take(n) {
            load.clear();
            for (m, force_slot) in load.modal_forces.iter_mut().enumerate() {
                let mut f = 0.0_f64;
                for (j, acc_j) in accelerations.iter().enumerate().take(n) {
                    let r_ij = self.resistance_matrix_n_s_per_m[i * self.elements + j];
                    if let Some(&vel_jm) = self.last_trial_vel[j].get(m) {
                        f += r_ij * vel_jm;
                    }
                    if i != j
                        && let Some(acc_jm) = acc_j.modal_accelerations.get(m)
                    {
                        let m_ij = self.mutual_mass_matrix_kg[i * self.elements + j];
                        f += m_ij * acc_jm.into_base();
                    }
                }
                *force_slot = Force::from_base(f);
            }
        }
    }

    fn added_fluid_mass(&self, element: usize, _mode: usize) -> Mass {
        self.diagonal_added_mass
            .get(element)
            .copied()
            .unwrap_or_default()
    }

    fn commit_step(&mut self, time: Time, _dt: Time) {
        if self.has_uncommitted_trial {
            self.vel_est.clone_from(&self.last_trial_vel);
            self.prev_accel.clone_from(&self.last_trial_accel);
            self.has_uncommitted_trial = false;
        }
        self.committed_time = time.into_base();
        self.trial_time = self.committed_time;
    }

    fn rollback_step(&mut self) {
        self.last_trial_vel.clone_from(&self.vel_est);
        self.last_trial_accel.clone_from(&self.prev_accel);
        self.trial_time = self.committed_time;
        self.has_uncommitted_trial = false;
    }
}

/// Configuration for implicit two-way acoustic coupling sub-iterations inside
/// [`ModalPiezoArray::step`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CouplingConfig {
    /// Maximum sub-iterations per time step (`>= 1`; `1` = explicit staggered step with LHS
    /// diagonal added-mass splitting, `> 1` = under-relaxed fixed-point implicit coupling).
    pub max_subiterations: usize,
    /// Relative load convergence tolerance (`||F^{k+1} - F^k|| / max(||F^{k+1}||, abs_tol)`).
    pub relative_tolerance: f64,
    /// Absolute force convergence floor (`N`).
    pub absolute_tolerance_n: f64,
    /// Under-relaxation factor `ω ∈ (0, 1]` (`1.0` = undamped Picard, `0.5` = half-damped).
    pub relaxation: f64,
}

impl Default for CouplingConfig {
    fn default() -> Self {
        Self {
            max_subiterations: 8,
            relative_tolerance: 1e-6,
            absolute_tolerance_n: 1e-12,
            relaxation: 0.7,
        }
    }
}

/// Per-step telemetry snapshot returned by [`ModalPiezoArray::step`].
#[derive(Clone, Debug, PartialEq)]
pub struct ArrayStepSnapshot {
    /// Time `t + dt` of this step.
    pub time: Time,
    /// Number of coupling sub-iterations executed on this step.
    pub subiterations: usize,
    /// Per-element electrical & modal step outputs.
    pub elements: Vec<ModalStepOutput>,
    /// Per-element modal accelerations sent to the acoustic channel.
    pub accelerations: Vec<ElementAcceleration>,
    /// Per-element acoustic loads returned by the channel and applied to the elements.
    pub loads: Vec<ElementModalForce>,
}

impl ArrayStepSnapshot {
    /// Total electrical current summed across all array elements.
    #[must_use]
    pub fn total_current(&self) -> ElectricCurrent {
        let sum: f64 = self
            .elements
            .iter()
            .map(|e| e.terminal_current.into_base())
            .sum();
        ElectricCurrent::from_base(sum)
    }
}

/// Array-level piezoelectric transducer assembly sharing one immutable `Arc<ModalTable>` across
/// `N` elements with independent per-element drives, per-element modal states, LHS added fluid
/// mass splitting, and optional sub-iterated implicit coupling over an [`AcousticLoadChannel`].
#[derive(Clone, Debug)]
pub struct ModalPiezoArray {
    table: Arc<ModalTable>,
    elements: Vec<ModalElement>,
    drives: Vec<ElementDrive>,
    coupling: CouplingConfig,
    last_loads: Vec<ElementModalForce>,
}

impl ModalPiezoArray {
    /// Construct an array of `drives.len()` elements sharing `table`.
    pub fn new(table: Arc<ModalTable>, drives: Vec<ElementDrive>) -> Result<Self, ModalError> {
        if drives.is_empty() {
            return Err(ModalError::InvalidParameter(
                "piezo array must contain at least one element",
            ));
        }
        let n = drives.len();
        let nm = table.mode_count();
        let elements = (0..n)
            .map(|_| ModalElement::new(Arc::clone(&table)))
            .collect();
        let last_loads = (0..n).map(|i| ElementModalForce::zero(i, nm)).collect();
        Ok(Self {
            table,
            elements,
            drives,
            coupling: CouplingConfig::default(),
            last_loads,
        })
    }

    /// Configure implicit coupling sub-iteration parameters.
    pub fn with_coupling(mut self, coupling: CouplingConfig) -> Result<Self, ModalError> {
        if coupling.max_subiterations == 0
            || !(coupling.relative_tolerance.is_finite() && coupling.relative_tolerance >= 0.0)
            || !(coupling.absolute_tolerance_n.is_finite() && coupling.absolute_tolerance_n >= 0.0)
            || !(coupling.relaxation.is_finite()
                && coupling.relaxation > 0.0
                && coupling.relaxation <= 1.0)
        {
            return Err(ModalError::InvalidParameter(
                "invalid implicit coupling configuration",
            ));
        }
        self.coupling = coupling;
        Ok(self)
    }

    /// Shared immutable mode table.
    #[must_use]
    pub fn table(&self) -> &Arc<ModalTable> {
        &self.table
    }

    /// Number of transducer elements `N`.
    #[must_use]
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    /// Always false for a validated array.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// Read-only access to all element states.
    #[must_use]
    pub fn elements(&self) -> &[ModalElement] {
        &self.elements
    }

    /// Mutable access to per-element drives (e.g., for dynamic beamforming updates).
    pub fn drives_mut(&mut self) -> &mut [ElementDrive] {
        &mut self.drives
    }

    /// Reset all elements and cached loads back to rest at `t = 0`.
    pub fn reset(&mut self) {
        for el in &mut self.elements {
            el.reset();
        }
        for load in &mut self.last_loads {
            load.clear();
        }
    }

    /// Advance the entire `N`-element array by `dt` coupled to `channel`.
    pub fn step(
        &mut self,
        dt: Time,
        channel: &mut dyn AcousticLoadChannel,
    ) -> Result<ArrayStepSnapshot, ModalError> {
        let dt_s = dt.into_base();
        if !(dt_s.is_finite() && dt_s > 0.0) {
            return Err(ModalError::InvalidStep("dt must be finite and > 0"));
        }
        let n = self.elements.len();
        let nm = self.table.mode_count();
        let t_next = Time::from_base(self.elements[0].state().time + dt_s);

        // Collect per-element diagonal added fluid mass onto the mechanical LHS.
        let added_masses: Vec<Vec<Mass>> = (0..n)
            .map(|i| {
                (0..nm)
                    .map(|m| channel.added_fluid_mass(i, m))
                    .collect::<Vec<_>>()
            })
            .collect();

        // Start fixed-point sub-iteration from previous step's converged loads.
        let mut iter_loads = self.last_loads.clone();
        let mut eval_loads: Vec<ElementModalForce> =
            (0..n).map(|i| ElementModalForce::zero(i, nm)).collect();
        let mut trial_states: Vec<ModalTransducerState> = Vec::with_capacity(n);
        let mut trial_outputs: Vec<ModalStepOutput> = Vec::with_capacity(n);
        let mut accels: Vec<ElementAcceleration> = Vec::with_capacity(n);

        let mut total_forces = vec![vec![Force::default(); nm]; n];
        let mut prev_res: Vec<f64> = Vec::new();
        let mut cur_res: Vec<f64> = vec![0.0; n * nm];
        let mut omega = self.coupling.relaxation;
        let mut subiters = 0usize;
        let mut converged = false;

        for iter in 0..self.coupling.max_subiterations {
            subiters = iter + 1;
            trial_states.clear();
            trial_outputs.clear();
            accels.clear();

            for i in 0..n {
                for (m, force_slot) in total_forces[i].iter_mut().enumerate().take(nm) {
                    let area = self.table.modes()[m].effective_area.into_base();
                    let p_m = iter_loads[i].modal_pressures[m].into_base();
                    let f_m = iter_loads[i].modal_forces[m].into_base();
                    *force_slot = Force::from_base(area * p_m + f_m);
                }
                let (v_src, r_s) = self.drives[i].sample(t_next);
                if !(r_s.is_finite() && r_s >= 0.0) {
                    channel.rollback_step();
                    return Err(ModalError::InvalidStep(
                        "element drive source_impedance must be finite and >= 0",
                    ));
                }
                let v_term = if r_s > 0.0 {
                    let norton = match self.elements[i].norton_companion(
                        dt,
                        &total_forces[i],
                        Some(&added_masses[i]),
                    ) {
                        Ok(norton) => norton,
                        Err(e) => {
                            channel.rollback_step();
                            return Err(e);
                        }
                    };
                    norton.solve_terminal_voltage(v_src, r_s)
                } else {
                    v_src
                };
                let (next_state, out) = match self.elements[i].trial_step(
                    dt,
                    v_term,
                    &total_forces[i],
                    Some(&added_masses[i]),
                ) {
                    Ok(pair) => pair,
                    Err(e) => {
                        channel.rollback_step();
                        return Err(e);
                    }
                };
                accels.push(ElementAcceleration {
                    element: i,
                    modal_velocities: out.modal_velocities.clone(),
                    surface_velocity: out.surface_velocity,
                    modal_accelerations: out.modal_accelerations.clone(),
                    surface_acceleration: out.surface_acceleration,
                });
                trial_states.push(next_state);
                trial_outputs.push(out);
            }

            channel.evaluate_loads(t_next, dt, &accels, &mut eval_loads);

            // Validate channel load dimensions and finiteness unconditionally (including
            // `max_subiterations == 1`) before accepting or computing residuals.
            let mut diff_sq = 0.0_f64;
            let mut norm_sq = 0.0_f64;
            for i in 0..n {
                if eval_loads[i].modal_pressures.len() != nm {
                    channel.rollback_step();
                    return Err(ModalError::DimensionMismatch {
                        expected: nm,
                        got: eval_loads[i].modal_pressures.len(),
                    });
                }
                if eval_loads[i].modal_forces.len() != nm {
                    channel.rollback_step();
                    return Err(ModalError::DimensionMismatch {
                        expected: nm,
                        got: eval_loads[i].modal_forces.len(),
                    });
                }
                for m in 0..nm {
                    let area = self.table.modes()[m].effective_area.into_base();
                    let p_new = eval_loads[i].modal_pressures[m].into_base();
                    let fm_new = eval_loads[i].modal_forces[m].into_base();
                    let f_new = area * p_new + fm_new;
                    if !(p_new.is_finite() && fm_new.is_finite() && f_new.is_finite()) {
                        channel.rollback_step();
                        return Err(ModalError::InvalidStep(
                            "acoustic load channel returned non-finite load",
                        ));
                    }
                    let f_old = area * iter_loads[i].modal_pressures[m].into_base()
                        + iter_loads[i].modal_forces[m].into_base();
                    let d = f_new - f_old;
                    cur_res[i * nm + m] = d;
                    diff_sq += d * d;
                    norm_sq += f_new * f_new;
                }
            }

            if self.coupling.max_subiterations == 1 {
                iter_loads.clone_from(&eval_loads);
                converged = true;
                break;
            }

            let diff = diff_sq.sqrt();
            let scale = norm_sq.sqrt().max(self.coupling.absolute_tolerance_n);
            if diff <= self.coupling.relative_tolerance * scale
                || diff <= self.coupling.absolute_tolerance_n
            {
                iter_loads.clone_from(&eval_loads);
                converged = true;
                break;
            }
            // Dynamic Aitken Δ² relaxation (Küttler & Wall 2008) for partitioned FSI stability.
            if !prev_res.is_empty() {
                let mut dot = 0.0_f64;
                let mut dr_sq = 0.0_f64;
                for (&r_prev, &r_cur) in prev_res.iter().zip(&cur_res) {
                    let dr = r_cur - r_prev;
                    dot += r_prev * dr;
                    dr_sq += dr * dr;
                }
                if dr_sq > 1e-30 {
                    omega = (-omega * dot / dr_sq).clamp(0.05, 1.0);
                }
            }
            prev_res.clone_from(&cur_res);
            for i in 0..n {
                for m in 0..nm {
                    let p_blend = (1.0 - omega) * iter_loads[i].modal_pressures[m].into_base()
                        + omega * eval_loads[i].modal_pressures[m].into_base();
                    let fm_blend = (1.0 - omega) * iter_loads[i].modal_forces[m].into_base()
                        + omega * eval_loads[i].modal_forces[m].into_base();
                    iter_loads[i].modal_pressures[m] = Pressure::from_base(p_blend);
                    iter_loads[i].modal_forces[m] = Force::from_base(fm_blend);
                }
            }
        }

        if !converged {
            channel.rollback_step();
            return Err(ModalError::CouplingDiverged {
                iterations: subiters,
            });
        }

        for (el, next) in self.elements.iter_mut().zip(trial_states) {
            el.commit(next);
        }
        channel.commit_step(t_next, dt);
        self.last_loads = iter_loads.clone();

        Ok(ArrayStepSnapshot {
            time: t_next,
            subiterations: subiters,
            elements: trial_outputs,
            accelerations: accels,
            loads: iter_loads,
        })
    }

    /// Run `steps` fixed steps of size `dt`, returning the snapshot at each step.
    pub fn run(
        &mut self,
        steps: usize,
        dt: Time,
        channel: &mut dyn AcousticLoadChannel,
    ) -> Result<Vec<ArrayStepSnapshot>, ModalError> {
        let mut out = Vec::with_capacity(steps);
        for _ in 0..steps {
            out.push(self.step(dt, channel)?);
        }
        Ok(out)
    }
}
