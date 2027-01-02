//! Array-level piezoelectric transducer assembly (`#165`) binding per-element drive waveforms,
//! a shared immutable [`ModalTable`], per-element modal states, and a pure-data
//! [`AcousticLoadChannel`] for two-way acoustic coupling (e.g., `kwavers`).

use super::modal::{
    ModalElement, ModalError, ModalNortonCompanion, ModalStepOutput, ModalTable, Response,
};
use super::{SampledDriveView, WaveformBoundary};
use crate::Instant;
use crate::analysis::tran::Transient;
use aequitas::systems::si::quantities::{
    Acceleration, Angle, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Force, Frequency, Length, Mass, Pressure, Time, Velocity,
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
        /// Strictly increasing sample instants.
        times: Vec<Instant>,
        /// Voltage samples (`V`) matching `times`.
        voltages: Vec<ElectricPotential>,
        /// Optional series source impedance `R_s >= 0`.
        source_impedance: ElectricalImpedance,
    },
}

impl ElementDrive {
    /// Validate a sampled drive once at binding or replacement.
    fn validate_record(&self) -> Result<(), ModalError> {
        if let Self::Sampled {
            times,
            voltages,
            source_impedance,
        } = self
        {
            SampledDriveView::new(times, voltages, *source_impedance)?;
        }
        Ok(())
    }

    /// Check data integrity before sampling an externally constructed drive.
    /// Use [SampledDriveView] for repeated borrowed lookups.
    pub fn try_sample(
        &self,
        time: Instant,
    ) -> Result<(ElectricPotential, ElectricalImpedance), ModalError> {
        self.validate_record()?;
        self.sample_validated(time)
    }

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
            times.push(Instant::new(sample.time).ok()?);
            voltages.push(v);
        }
        let drive = Self::Sampled {
            times,
            voltages,
            source_impedance,
        };
        drive.validate_record().ok()?;
        Some(drive)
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
            times.push(Instant::new(sample.time).ok()?);
            voltages.push(ElectricPotential::from_base(vp - vn));
        }
        let drive = Self::Sampled {
            times,
            voltages,
            source_impedance,
        };
        drive.validate_record().ok()?;
        Some(drive)
    }

    /// Evaluate the open-circuit drive voltage and resistance. Invalid waveforms
    /// return NaN for both channels. Prefer [Self::try_sample] to retain the error.
    #[must_use]
    pub fn sample(&self, time: Instant) -> (ElectricPotential, ElectricalImpedance) {
        self.try_sample(time).unwrap_or_else(|_| {
            (
                ElectricPotential::from_base(f64::NAN),
                ElectricalImpedance::from_base(f64::NAN),
            )
        })
    }

    fn sample_validated(
        &self,
        time: Instant,
    ) -> Result<(ElectricPotential, ElectricalImpedance), ModalError> {
        let t = time.into_time().into_base();
        Ok(match self {
            Self::Shorted => (ElectricPotential::default(), ElectricalImpedance::default()),
            Self::Constant(v) => (*v, ElectricalImpedance::default()),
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
                if !(f.is_finite()
                    && f > 0.0
                    && cycles.is_finite()
                    && *cycles > 0.0
                    && t0.is_finite())
                    || t < t0
                {
                    return Ok((ElectricPotential::default(), *source_impedance));
                }
                let local = t - t0;
                let duration = *cycles / f;
                if local > duration {
                    return Ok((ElectricPotential::default(), *source_impedance));
                }
                let v = amplitude.into_base() * (TAU * f * local + phase.into_base()).sin();
                (ElectricPotential::from_base(v), *source_impedance)
            }
            Self::Sampled {
                times,
                voltages,
                source_impedance,
            } => {
                return SampledDriveView {
                    times,
                    voltages,
                    source_impedance: *source_impedance,
                }
                .sample(time, WaveformBoundary::Hold);
            }
        })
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
        time: Instant,
        dt: Time,
        accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    );

    /// Zero-copy, contiguous SoA load evaluation exchanging flat row-major slices indexed as
    /// `[element * modes + mode]` via `aequitas` slice views (`from_base_slice` / `as_base_slice`).
    ///
    /// Implementations that override this method (such as [`UnloadedChannel`] and
    /// [`RadiationImpedanceChannel`]) execute with **zero heap allocations** inside
    /// [`ModalPiezoArray::step_into`]. The default implementation adapts to
    /// [`Self::evaluate_loads`] for custom channels.
    #[allow(clippy::too_many_arguments)]
    fn evaluate_loads_contiguous(
        &mut self,
        time: Instant,
        dt: Time,
        elements: usize,
        modes: usize,
        velocities: &[Velocity],
        accelerations: &[Acceleration],
        out_pressures: &mut [Pressure],
        out_forces: &mut [Force],
    ) {
        let mut acc_buf = Vec::with_capacity(elements);
        let mut load_buf = Vec::with_capacity(elements);
        for i in 0..elements {
            let base = i * modes;
            let v_slice = &velocities[base..base + modes];
            let surf_v: f64 = v_slice.iter().map(|v| v.into_base()).sum();
            let slice = &accelerations[base..base + modes];
            let surf: f64 = slice.iter().map(|a| a.into_base()).sum();
            acc_buf.push(ElementAcceleration {
                element: i,
                modal_velocities: v_slice.to_vec(),
                surface_velocity: Velocity::from_base(surf_v),
                modal_accelerations: slice.to_vec(),
                surface_acceleration: Acceleration::from_base(surf),
            });
            load_buf.push(ElementModalForce::zero(i, modes));
        }
        self.evaluate_loads(time, dt, &acc_buf, &mut load_buf);
        for (i, load) in load_buf.iter().enumerate() {
            let base = i * modes;
            for m in 0..modes {
                if let Some(&p) = load.modal_pressures.get(m) {
                    out_pressures[base + m] = p;
                }
                if let Some(&f) = load.modal_forces.get(m) {
                    out_forces[base + m] = f;
                }
            }
        }
    }

    /// Optional per-element, per-mode diagonal added fluid mass `m_rad >= 0` (`kg`) moved onto
    /// the mechanical LHS (`m_eff = m_m + m_rad`) to ensure unconditional stability under heavy
    /// fluid loading. Defaults to `0 kg`.
    fn added_fluid_mass(&self, _element: usize, _mode: usize) -> Mass {
        Mass::from_base(0.0)
    }

    /// Notify the channel that the current time step ending at `time` (width `dt`) has converged
    /// and been committed by [`ModalPiezoArray`]. Defaults to a no-op.
    fn commit_step(&mut self, _time: Instant, _dt: Time) {}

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
        _time: Instant,
        _dt: Time,
        _accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    ) {
        for load in out_loads {
            load.clear();
        }
    }

    fn evaluate_loads_contiguous(
        &mut self,
        _time: Instant,
        _dt: Time,
        _elements: usize,
        _modes: usize,
        _velocities: &[Velocity],
        _accelerations: &[Acceleration],
        out_pressures: &mut [Pressure],
        out_forces: &mut [Force],
    ) {
        out_pressures.fill(Pressure::default());
        out_forces.fill(Force::default());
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

    /// Last committed simulation instant, if any step has been committed.
    #[must_use]
    pub fn committed_time(&self) -> Option<Instant> {
        self.committed_time
            .is_finite()
            .then(|| Instant::new(Time::from_base(self.committed_time)).ok())
            .flatten()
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
        time: Instant,
        dt: Time,
        accelerations: &[ElementAcceleration],
        out_loads: &mut [ElementModalForce],
    ) {
        let t = time.into_time().into_base();
        let dt_s = dt.into_base();
        let n = self.elements.min(accelerations.len()).min(out_loads.len());
        // Support standalone callers that invoke `evaluate_loads` directly without `commit_step`:
        // auto-commit the previous step's trial state only when time strictly advances past it.
        if self.has_uncommitted_trial && t > self.trial_time {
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

    fn evaluate_loads_contiguous(
        &mut self,
        time: Instant,
        _dt: Time,
        elements: usize,
        modes: usize,
        velocities: &[Velocity],
        accelerations: &[Acceleration],
        out_pressures: &mut [Pressure],
        out_forces: &mut [Force],
    ) {
        out_pressures.fill(Pressure::default());
        out_forces.fill(Force::default());
        let n = self.elements.min(elements);
        let t = time.into_time().into_base();
        if self.has_uncommitted_trial && t > self.trial_time {
            self.vel_est.clone_from(&self.last_trial_vel);
            self.prev_accel.clone_from(&self.last_trial_accel);
            self.committed_time = self.trial_time;
        }
        self.trial_time = t;
        let vel_raw = Velocity::as_base_slice(velocities);
        let acc_raw = Acceleration::as_base_slice(accelerations);
        let force_raw = Force::as_base_slice_mut(out_forces);
        for i in 0..n {
            let base = i * modes;
            let nm_store = modes
                .min(self.last_trial_vel[i].len())
                .min(self.last_trial_accel[i].len());
            for m in 0..nm_store {
                if let Some(&v_im) = vel_raw.get(base + m) {
                    self.last_trial_vel[i][m] = v_im;
                }
                if let Some(&a_im) = acc_raw.get(base + m) {
                    self.last_trial_accel[i][m] = a_im;
                }
            }
        }
        self.has_uncommitted_trial = true;
        for i in 0..n {
            let row = i * self.elements;
            let out_base = i * modes;
            for m in 0..modes {
                let mut f = 0.0_f64;
                for j in 0..n {
                    let idx = j * modes + m;
                    let r_ij = self.resistance_matrix_n_s_per_m[row + j];
                    if let Some(&v_jm) = vel_raw.get(idx) {
                        f += r_ij * v_jm;
                    }
                    if i != j
                        && let Some(&a_jm) = acc_raw.get(idx)
                    {
                        let m_ij = self.mutual_mass_matrix_kg[row + j];
                        f += m_ij * a_jm;
                    }
                }
                if let Some(slot) = force_raw.get_mut(out_base + m) {
                    *slot = f;
                }
            }
        }
    }

    fn added_fluid_mass(&self, element: usize, _mode: usize) -> Mass {
        self.diagonal_added_mass
            .get(element)
            .copied()
            .unwrap_or_default()
    }

    fn commit_step(&mut self, time: Instant, _dt: Time) {
        if self.has_uncommitted_trial {
            self.vel_est.clone_from(&self.last_trial_vel);
            self.prev_accel.clone_from(&self.last_trial_accel);
            self.has_uncommitted_trial = false;
        }
        self.committed_time = time.into_time().into_base();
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
    /// Instant `t + dt` of this step.
    pub time: Instant,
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

/// Zero-sized marker trait selecting the coupling loop strategy at compile time so
/// [`ModalPiezoArray::step_into_with`] monomorphizes into a branch-free loop.
pub trait CouplingStrategy {
    /// Whether implicit Aitken-accelerated sub-iterations are enabled.
    const IMPLICIT: bool;
}

/// Zero-sized marker for single-pass explicit staggered coupling (with LHS diagonal added mass).
#[derive(Clone, Copy, Debug, Default)]
pub struct ExplicitStaggered;

impl CouplingStrategy for ExplicitStaggered {
    const IMPLICIT: bool = false;
}

/// Zero-sized marker for Aitken-accelerated implicit two-way acoustic coupling.
#[derive(Clone, Copy, Debug, Default)]
pub struct ImplicitAitken;

impl CouplingStrategy for ImplicitAitken {
    const IMPLICIT: bool = true;
}

/// Lightweight `Copy` summary returned by [`ModalPiezoArray::step_into`] and
/// [`ModalPiezoArray::step_into_with`] with zero heap allocation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArrayStepSummary {
    /// New simulation instant `t + dt`.
    pub time: Instant,
    /// Number of coupling sub-iterations executed on this step.
    pub subiterations: usize,
}

/// Reusable contiguous SoA scratch and output workspace for [`ModalPiezoArray::step_into`].
///
/// All per-element, per-mode arrays are stored flat in row-major `[element * modes + mode]`
/// order and exposed as zero-copy typed slices via `aequitas::Quantity::from_base_slice`.
/// After construction, repeated calls to [`ModalPiezoArray::step_into`] perform **zero heap
/// allocations**.
#[derive(Clone, Debug)]
pub struct ArrayStepWorkspace {
    elements: usize,
    modes: usize,
    added_masses: Vec<f64>,
    iter_pressures: Vec<f64>,
    iter_forces: Vec<f64>,
    eval_pressures: Vec<f64>,
    eval_forces: Vec<f64>,
    total_forces: Vec<f64>,
    trial_q: Vec<f64>,
    trial_q_dot: Vec<f64>,
    trial_q_ddot: Vec<f64>,
    trial_prev_forces: Vec<f64>,
    trial_v_term: Vec<f64>,
    trial_i_term: Vec<f64>,
    trial_g_eq: Vec<f64>,
    trial_i_hist: Vec<f64>,
    responses: Vec<Response>,
    prev_res: Vec<f64>,
    cur_res: Vec<f64>,
}

impl ArrayStepWorkspace {
    /// Pre-allocate a reusable workspace for an array of `elements` elements and `modes` modes.
    #[must_use]
    pub fn new(elements: usize, modes: usize) -> Self {
        let total = elements * modes;
        Self {
            elements,
            modes,
            added_masses: vec![0.0; total],
            iter_pressures: vec![0.0; total],
            iter_forces: vec![0.0; total],
            eval_pressures: vec![0.0; total],
            eval_forces: vec![0.0; total],
            total_forces: vec![0.0; total],
            trial_q: vec![0.0; total],
            trial_q_dot: vec![0.0; total],
            trial_q_ddot: vec![0.0; total],
            trial_prev_forces: vec![0.0; total],
            trial_v_term: vec![0.0; elements],
            trial_i_term: vec![0.0; elements],
            trial_g_eq: vec![0.0; elements],
            trial_i_hist: vec![0.0; elements],
            responses: vec![Response::default(); modes],
            prev_res: vec![0.0; total * 2],
            cur_res: vec![0.0; total * 2],
        }
    }

    /// Number of elements this workspace is sized for.
    #[must_use]
    pub const fn elements(&self) -> usize {
        self.elements
    }

    /// Number of modes per element this workspace is sized for.
    #[must_use]
    pub const fn modes(&self) -> usize {
        self.modes
    }

    /// Zero-copy contiguous slice of modal displacements `[element * modes + mode]`.
    #[must_use]
    pub fn displacements(&self) -> &[Length] {
        Length::from_base_slice(&self.trial_q)
    }

    /// Zero-copy contiguous slice of modal velocities `[element * modes + mode]`.
    #[must_use]
    pub fn velocities(&self) -> &[Velocity] {
        Velocity::from_base_slice(&self.trial_q_dot)
    }

    /// Zero-copy contiguous slice of modal accelerations `[element * modes + mode]`.
    #[must_use]
    pub fn accelerations(&self) -> &[Acceleration] {
        Acceleration::from_base_slice(&self.trial_q_ddot)
    }

    /// Zero-copy contiguous slice of converged acoustic pressures `[element * modes + mode]`.
    #[must_use]
    pub fn load_pressures(&self) -> &[Pressure] {
        Pressure::from_base_slice(&self.iter_pressures)
    }

    /// Zero-copy contiguous slice of converged acoustic forces `[element * modes + mode]`.
    #[must_use]
    pub fn load_forces(&self) -> &[Force] {
        Force::from_base_slice(&self.iter_forces)
    }

    /// Zero-copy slice of per-element terminal voltages `V(t + dt)`.
    #[must_use]
    pub fn terminal_voltages(&self) -> &[ElectricPotential] {
        ElectricPotential::from_base_slice(&self.trial_v_term)
    }

    /// Zero-copy slice of per-element terminal currents `I(t + dt)`.
    #[must_use]
    pub fn terminal_currents(&self) -> &[ElectricCurrent] {
        ElectricCurrent::from_base_slice(&self.trial_i_term)
    }

    /// Total electrical current summed across all array elements.
    #[must_use]
    pub fn total_current(&self) -> ElectricCurrent {
        ElectricCurrent::from_base(self.trial_i_term.iter().sum())
    }

    /// Zero-copy slice of modal velocities for a single `element`.
    #[must_use]
    pub fn element_velocities(&self, element: usize) -> &[Velocity] {
        let base = element * self.modes;
        Velocity::from_base_slice(&self.trial_q_dot[base..base + self.modes])
    }

    /// Zero-copy slice of modal accelerations for a single `element`.
    #[must_use]
    pub fn element_accelerations(&self, element: usize) -> &[Acceleration] {
        let base = element * self.modes;
        Acceleration::from_base_slice(&self.trial_q_ddot[base..base + self.modes])
    }

    /// Zero-copy slice of converged opposing modal forces for a single `element`.
    #[must_use]
    pub fn element_load_forces(&self, element: usize) -> &[Force] {
        let base = element * self.modes;
        Force::from_base_slice(&self.iter_forces[base..base + self.modes])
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
    drives_dirty: bool,
    coupling: CouplingConfig,
    last_pressures: Vec<f64>,
    last_forces: Vec<f64>,
}

impl ModalPiezoArray {
    /// Construct an array of `drives.len()` elements sharing `table`.
    pub fn new(table: Arc<ModalTable>, drives: Vec<ElementDrive>) -> Result<Self, ModalError> {
        if drives.is_empty() {
            return Err(ModalError::InvalidParameter(
                "piezo array must contain at least one element",
            ));
        }
        for drive in &drives {
            drive.validate_record()?;
        }
        let n = drives.len();
        let nm = table.mode_count();
        let elements = (0..n)
            .map(|_| ModalElement::new(Arc::clone(&table)))
            .collect();
        Ok(Self {
            table,
            elements,
            drives,
            drives_dirty: false,
            coupling: CouplingConfig::default(),
            last_pressures: vec![0.0; n * nm],
            last_forces: vec![0.0; n * nm],
        })
    }

    /// Pre-allocate an [`ArrayStepWorkspace`] sized for this array.
    #[must_use]
    pub fn workspace(&self) -> ArrayStepWorkspace {
        ArrayStepWorkspace::new(self.elements.len(), self.table.mode_count())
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
        self.drives_dirty = true;
        &mut self.drives
    }

    /// Replace one drive atomically. Failed validation leaves the previous binding intact.
    pub fn replace_drive(&mut self, index: usize, drive: ElementDrive) -> Result<(), ModalError> {
        drive.validate_record()?;
        let slot = self
            .drives
            .get_mut(index)
            .ok_or(ModalError::InvalidParameter("drive index out of range"))?;
        *slot = drive;
        Ok(())
    }

    /// Reset all elements and cached loads back to rest at `t = 0`.
    pub fn reset(&mut self) {
        for el in &mut self.elements {
            el.reset();
        }
        self.last_pressures.fill(0.0);
        self.last_forces.fill(0.0);
    }

    /// Zero-allocation, monomorphized array step with a compile-time [`CouplingStrategy`] marker
    /// ([`ExplicitStaggered`] or [`ImplicitAitken`]).
    pub fn step_into_with<S: CouplingStrategy, C: AcousticLoadChannel + ?Sized>(
        &mut self,
        dt: Time,
        channel: &mut C,
        ws: &mut ArrayStepWorkspace,
    ) -> Result<ArrayStepSummary, ModalError> {
        let dt_s = dt.into_base();
        if !(dt_s.is_finite() && dt_s > 0.0) {
            return Err(ModalError::InvalidStep("dt must be finite and > 0"));
        }
        let n = self.elements.len();
        let nm = self.table.mode_count();
        if ws.elements != n {
            return Err(ModalError::DimensionMismatch {
                expected: n,
                got: ws.elements,
            });
        }
        if ws.modes != nm {
            return Err(ModalError::DimensionMismatch {
                expected: nm,
                got: ws.modes,
            });
        }
        if self.drives_dirty {
            for drive in &self.drives {
                drive.validate_record()?;
            }
            self.drives_dirty = false;
        }
        let t_next_s = self.elements[0].state().time + dt_s;
        let t_next = Instant::new(Time::from_base(t_next_s))
            .map_err(|_| ModalError::InvalidStep("simulation time overflowed"))?;

        // Query per-element, per-mode diagonal added fluid mass (monomorphized when C is concrete).
        for i in 0..n {
            let base = i * nm;
            for m in 0..nm {
                let m_add = channel.added_fluid_mass(i, m).into_base();
                if !(m_add.is_finite() && m_add >= 0.0) {
                    return Err(ModalError::InvalidStep(
                        "channel added_fluid_mass must be finite and >= 0",
                    ));
                }
                ws.added_masses[base + m] = m_add;
            }
        }

        ws.iter_pressures.copy_from_slice(&self.last_pressures);
        ws.iter_forces.copy_from_slice(&self.last_forces);

        let max_iters = if S::IMPLICIT {
            self.coupling.max_subiterations
        } else {
            1
        };
        let mut omega = self.coupling.relaxation;
        let mut subiters = 0usize;
        let mut converged = false;

        for iter in 0..max_iters {
            subiters = iter + 1;
            for i in 0..n {
                let base = i * nm;
                for (m, mode) in self.table.modes().iter().enumerate() {
                    let idx = base + m;
                    ws.total_forces[idx] = mode.effective_area.into_base() * ws.iter_pressures[idx]
                        + ws.iter_forces[idx];
                }
            }

            for i in 0..n {
                let base = i * nm;
                let (v_src_q, r_s) = self.drives[i].sample_validated(t_next)?;
                let v_src = v_src_q.into_base();
                let (v1, i_tot, g_eq, i_hist) = match self.elements[i].trial_step_thevenin_into(
                    dt_s,
                    v_src,
                    r_s.into_base(),
                    &ws.total_forces[base..base + nm],
                    &ws.added_masses[base..base + nm],
                    &mut ws.trial_q[base..base + nm],
                    &mut ws.trial_q_dot[base..base + nm],
                    &mut ws.trial_q_ddot[base..base + nm],
                    &mut ws.trial_prev_forces[base..base + nm],
                    &mut ws.responses,
                ) {
                    Ok(vals) => vals,
                    Err(e) => {
                        channel.rollback_step();
                        return Err(e);
                    }
                };
                ws.trial_v_term[i] = v1;
                ws.trial_i_term[i] = i_tot;
                ws.trial_g_eq[i] = g_eq;
                ws.trial_i_hist[i] = i_hist;
            }

            channel.evaluate_loads_contiguous(
                t_next,
                dt,
                n,
                nm,
                Velocity::from_base_slice(&ws.trial_q_dot),
                Acceleration::from_base_slice(&ws.trial_q_ddot),
                Pressure::from_base_slice_mut(&mut ws.eval_pressures),
                Force::from_base_slice_mut(&mut ws.eval_forces),
            );

            let mut diff_sq = 0.0_f64;
            let mut norm_sq = 0.0_f64;
            for i in 0..n {
                let base = i * nm;
                for (m, mode) in self.table.modes().iter().enumerate() {
                    let idx = base + m;
                    let p_new = ws.eval_pressures[idx];
                    let f_new = ws.eval_forces[idx];
                    if !p_new.is_finite() || !f_new.is_finite() {
                        channel.rollback_step();
                        return Err(ModalError::InvalidStep(
                            "acoustic channel returned non-finite load",
                        ));
                    }
                    let a_eff = mode.effective_area.into_base();
                    let f_old_tot = a_eff * ws.iter_pressures[idx] + ws.iter_forces[idx];
                    let f_new_tot = a_eff * p_new + f_new;
                    let d = f_new_tot - f_old_tot;
                    diff_sq += d * d;
                    norm_sq += f_new_tot * f_new_tot;
                    if S::IMPLICIT {
                        let ridx = idx * 2;
                        ws.cur_res[ridx] = p_new - ws.iter_pressures[idx];
                        ws.cur_res[ridx + 1] = f_new - ws.iter_forces[idx];
                    }
                }
            }

            if !S::IMPLICIT || max_iters == 1 {
                ws.iter_pressures.copy_from_slice(&ws.eval_pressures);
                ws.iter_forces.copy_from_slice(&ws.eval_forces);
                converged = true;
                break;
            }

            let diff = diff_sq.sqrt();
            let scale = norm_sq.sqrt().max(self.coupling.absolute_tolerance_n);
            if diff <= self.coupling.relative_tolerance * scale
                || diff <= self.coupling.absolute_tolerance_n
            {
                ws.iter_pressures.copy_from_slice(&ws.eval_pressures);
                ws.iter_forces.copy_from_slice(&ws.eval_forces);
                converged = true;
                break;
            }

            if iter > 0 {
                let mut dot = 0.0_f64;
                let mut dr_sq = 0.0_f64;
                for (&r_prev, &r_cur) in ws.prev_res.iter().zip(ws.cur_res.iter()) {
                    let dr = r_cur - r_prev;
                    dot += r_prev * dr;
                    dr_sq += dr * dr;
                }
                if dr_sq > 1e-30 {
                    omega = (-omega * dot / dr_sq).clamp(0.05, 1.0);
                }
            }
            ws.prev_res.copy_from_slice(&ws.cur_res);
            for idx in 0..(n * nm) {
                ws.iter_pressures[idx] =
                    (1.0 - omega) * ws.iter_pressures[idx] + omega * ws.eval_pressures[idx];
                ws.iter_forces[idx] =
                    (1.0 - omega) * ws.iter_forces[idx] + omega * ws.eval_forces[idx];
            }
        }

        if !converged {
            channel.rollback_step();
            return Err(ModalError::CouplingDiverged {
                iterations: subiters,
            });
        }

        for (i, el) in self.elements.iter_mut().enumerate() {
            let base = i * nm;
            el.commit_slices(
                &ws.trial_q[base..base + nm],
                &ws.trial_q_dot[base..base + nm],
                &ws.trial_q_ddot[base..base + nm],
                ws.trial_v_term[i],
                &ws.trial_prev_forces[base..base + nm],
                t_next_s,
            );
        }
        channel.commit_step(t_next, dt);
        self.last_pressures.copy_from_slice(&ws.iter_pressures);
        self.last_forces.copy_from_slice(&ws.iter_forces);

        Ok(ArrayStepSummary {
            time: t_next,
            subiterations: subiters,
        })
    }

    /// Zero-allocation, monomorphized array step dispatching to [`ExplicitStaggered`] when
    /// `coupling.max_subiterations == 1` or [`ImplicitAitken`] otherwise.
    pub fn step_into<C: AcousticLoadChannel + ?Sized>(
        &mut self,
        dt: Time,
        channel: &mut C,
        ws: &mut ArrayStepWorkspace,
    ) -> Result<ArrayStepSummary, ModalError> {
        if self.coupling.max_subiterations == 1 {
            self.step_into_with::<ExplicitStaggered, C>(dt, channel, ws)
        } else {
            self.step_into_with::<ImplicitAitken, C>(dt, channel, ws)
        }
    }

    /// Run `steps` fixed steps of size `dt` into `ws` with **zero heap allocations**.
    pub fn run_into<C: AcousticLoadChannel + ?Sized>(
        &mut self,
        steps: usize,
        dt: Time,
        channel: &mut C,
        ws: &mut ArrayStepWorkspace,
    ) -> Result<ArrayStepSummary, ModalError> {
        let mut last = ArrayStepSummary {
            time: self.elements[0].state().time(),
            subiterations: 0,
        };
        for _ in 0..steps {
            last = self.step_into(dt, channel, ws)?;
        }
        Ok(last)
    }

    /// Advance the entire `N`-element array by `dt` coupled to `channel`, returning an owned
    /// [`ArrayStepSnapshot`]. Prefer [`Self::step_into`] in allocation-sensitive hot loops.
    pub fn step<C: AcousticLoadChannel + ?Sized>(
        &mut self,
        dt: Time,
        channel: &mut C,
    ) -> Result<ArrayStepSnapshot, ModalError> {
        let mut ws = self.workspace();
        let summary = self.step_into(dt, channel, &mut ws)?;
        let n = self.elements.len();
        let nm = self.table.mode_count();
        let mut elements = Vec::with_capacity(n);
        let mut accelerations = Vec::with_capacity(n);
        let mut loads = Vec::with_capacity(n);
        for i in 0..n {
            let base = i * nm;
            let vel_slice = &ws.trial_q_dot[base..base + nm];
            let surf_vel = Velocity::from_base(vel_slice.iter().sum());
            let modal_vels: Vec<Velocity> =
                vel_slice.iter().map(|&v| Velocity::from_base(v)).collect();
            let acc_slice = &ws.trial_q_ddot[base..base + nm];
            let surf_accel = Acceleration::from_base(acc_slice.iter().sum());
            let modal_accels: Vec<Acceleration> = acc_slice
                .iter()
                .map(|&a| Acceleration::from_base(a))
                .collect();
            accelerations.push(ElementAcceleration {
                element: i,
                modal_velocities: modal_vels.clone(),
                surface_velocity: surf_vel,
                modal_accelerations: modal_accels.clone(),
                surface_acceleration: surf_accel,
            });
            elements.push(ModalStepOutput {
                time: summary.time,
                terminal_voltage: ElectricPotential::from_base(ws.trial_v_term[i]),
                terminal_current: ElectricCurrent::from_base(ws.trial_i_term[i]),
                modal_velocities: modal_vels,
                surface_velocity: surf_vel,
                modal_accelerations: modal_accels,
                surface_acceleration: surf_accel,
                norton: ModalNortonCompanion {
                    conductance: ElectricConductance::from_base(ws.trial_g_eq[i]),
                    history_current: ElectricCurrent::from_base(ws.trial_i_hist[i]),
                },
            });
            loads.push(ElementModalForce {
                element: i,
                modal_pressures: ws.iter_pressures[base..base + nm]
                    .iter()
                    .map(|&p| Pressure::from_base(p))
                    .collect(),
                modal_forces: ws.iter_forces[base..base + nm]
                    .iter()
                    .map(|&f| Force::from_base(f))
                    .collect(),
            });
        }
        Ok(ArrayStepSnapshot {
            time: summary.time,
            subiterations: summary.subiterations,
            elements,
            accelerations,
            loads,
        })
    }

    /// Run `steps` fixed steps of size `dt`, returning the snapshot at each step.
    pub fn run<C: AcousticLoadChannel + ?Sized>(
        &mut self,
        steps: usize,
        dt: Time,
        channel: &mut C,
    ) -> Result<Vec<ArrayStepSnapshot>, ModalError> {
        let mut out = Vec::with_capacity(steps);
        for _ in 0..steps {
            out.push(self.step(dt, channel)?);
        }
        Ok(out)
    }
}
