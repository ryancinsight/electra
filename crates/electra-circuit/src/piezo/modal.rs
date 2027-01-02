//! Modal reduced-order piezoelectric transducer model (Stage-B PMUT ROM, `#164`).
//!
//! Each vibration mode `m` obeys the second-order linear modal ODE with optional fluid added
//! mass `m_rad,m` split cleanly onto the left-hand side (`m_eff,m = m_m + m_rad,m`):
//!
//! ```text
//! (m_m + m_rad,m) q_m'' + (2 ζ_m ω_m m_m) q_m' + (m_m ω_m²) q_m = η_m V(t) - F_load,m(t)
//! I(t) = C_0 dV/dt + Σ_m η_m q_m'(t)
//! ```
//!
//! Time integration uses an unconditionally stable exact exponential / Duhamel propagator
//! (piecewise-linear forcing on `[t, t + dt]`, backed by a 12-term exact matrix-exponential
//! Taylor series for small `ω dt < 0.1` to eliminate floating-point cancellation), yielding
//! exact modal accelerations `q_m''`, terminal current, and an exact linear Norton companion
//! `I(t + dt) = G_eq V(t + dt) + I_hist` for tight electrical source-impedance coupling.

use crate::Instant;
use aequitas::systems::si::quantities::{
    Acceleration, AngularFrequency, Area, Capacitance, Dimensionless, ElectricConductance,
    ElectricCurrent, ElectricPotential, ElectricalImpedance, Force, Length, Mass, Pressure, Time,
    Velocity,
};
use electra_ac::piezo::{ElectromechanicalBvd, ForceFactor, MechanicalMode};
use std::error::Error;
use std::fmt;
use std::sync::Arc;

/// Validation or time-stepping error for modal reduced-order piezoelectric models.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ModalError {
    /// Mode table is empty or a physical parameter is non-finite / out of range.
    InvalidParameter(&'static str),
    /// Time step `dt` is non-finite or non-positive, or a drive/load input is non-finite.
    InvalidStep(&'static str),
    /// Slice length does not match the number of modes or array elements.
    DimensionMismatch {
        /// Expected slice length.
        expected: usize,
        /// Actual slice length supplied.
        got: usize,
    },
    /// Implicit coupling sub-iteration failed to converge within the configured budget.
    CouplingDiverged {
        /// Sub-iterations executed.
        iterations: usize,
    },
}

impl fmt::Display for ModalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter(msg) => write!(f, "invalid modal transducer parameter: {msg}"),
            Self::InvalidStep(msg) => write!(f, "invalid modal integration step: {msg}"),
            Self::DimensionMismatch { expected, got } => {
                write!(f, "dimension mismatch: expected {expected}, got {got}")
            }
            Self::CouplingDiverged { iterations } => {
                write!(
                    f,
                    "implicit acoustic coupling did not converge in {iterations} iterations"
                )
            }
        }
    }
}

impl Error for ModalError {}

/// Single mode row inside an immutable [`ModalTable`].
#[derive(Clone, Debug, PartialEq)]
pub struct ModalModeEntry {
    /// Short-circuit undamped natural angular frequency `ω_m > 0` (`rad/s`).
    pub angular_frequency: AngularFrequency,
    /// Dimensionless structural/viscous damping ratio `ζ_m >= 0`.
    pub damping_ratio: Dimensionless,
    /// Modal effective mass `m_m > 0` (`kg`).
    pub modal_mass: Mass,
    /// Electromechanical force factor `η_m` (`N/V = A·s/m`).
    pub force_factor: ForceFactor,
    /// Effective radiating surface area `A_eff,m >= 0` (`m²`) mapping uniform/projected acoustic
    /// surface pressure `p_m` into modal force `F_load,m = A_eff,m * p_m`.
    pub effective_area: Area,
    /// Opaque spatial mode-shape handle (e.g., `"clamped_disk_01"` or FEM eigenmode tag) used
    /// by external acoustic solvers to project surface velocity/pressure onto mode `m`.
    pub mode_shape_id: String,
}

impl ModalModeEntry {
    /// Convert a validated [`MechanicalMode`] and mode-shape handle into a [`ModalModeEntry`].
    pub fn from_mechanical_mode(
        mode: &MechanicalMode,
        mode_shape_id: impl Into<String>,
    ) -> Result<Self, ModalError> {
        let entry = Self {
            angular_frequency: mode.angular_frequency(),
            damping_ratio: mode.damping_ratio(),
            modal_mass: mode.mass,
            force_factor: mode.force_factor,
            effective_area: mode.effective_area,
            mode_shape_id: mode_shape_id.into(),
        };
        entry.validate()?;
        Ok(entry)
    }

    fn validate(&self) -> Result<(), ModalError> {
        let w = self.angular_frequency.into_base();
        let z = self.damping_ratio.into_base();
        let m = self.modal_mass.into_base();
        let eta = self.force_factor.into_base();
        let area = self.effective_area.into_base();
        if !(w.is_finite() && w > 0.0) {
            return Err(ModalError::InvalidParameter(
                "angular_frequency must be > 0",
            ));
        }
        if !(z.is_finite() && z >= 0.0) {
            return Err(ModalError::InvalidParameter("damping_ratio must be >= 0"));
        }
        if !(m.is_finite() && m > 0.0) {
            return Err(ModalError::InvalidParameter("modal_mass must be > 0"));
        }
        if !eta.is_finite() {
            return Err(ModalError::InvalidParameter("force_factor must be finite"));
        }
        if !(area.is_finite() && area >= 0.0) {
            return Err(ModalError::InvalidParameter("effective_area must be >= 0"));
        }
        Ok(())
    }

    /// Mechanical stiffness `k_m = m_m ω_m²` (`N/m`).
    #[inline]
    pub(crate) fn stiffness_n_per_m(&self) -> f64 {
        let w = self.angular_frequency.into_base();
        self.modal_mass.into_base() * w * w
    }

    /// Mechanical damping coefficient `b_m = 2 ζ_m ω_m m_m` (`N·s/m`).
    #[inline]
    pub(crate) fn damping_n_s_per_m(&self) -> f64 {
        2.0 * self.damping_ratio.into_base()
            * self.angular_frequency.into_base()
            * self.modal_mass.into_base()
    }
}

/// Immutable, `Arc`-shareable modal reduced-order parameter table for a reference piezoelectric
/// transducer element (sized for `N_m ≈ 1..10+` modes and shared across `N` array elements).
#[derive(Clone, Debug, PartialEq)]
pub struct ModalTable {
    clamped_capacitance: Capacitance,
    modes: Vec<ModalModeEntry>,
}

impl ModalTable {
    /// Validate and build an immutable [`ModalTable`].
    pub fn new(
        clamped_capacitance: Capacitance,
        modes: Vec<ModalModeEntry>,
    ) -> Result<Self, ModalError> {
        let c0 = clamped_capacitance.into_base();
        if !(c0.is_finite() && c0 > 0.0) {
            return Err(ModalError::InvalidParameter(
                "clamped_capacitance must be finite and > 0",
            ));
        }
        if modes.is_empty() {
            return Err(ModalError::InvalidParameter(
                "mode table must contain at least one mode",
            ));
        }
        for mode in &modes {
            mode.validate()?;
        }
        Ok(Self {
            clamped_capacitance,
            modes,
        })
    }

    /// Build a [`ModalTable`] directly from an [`ElectromechanicalBvd<MODES>`] and optional
    /// per-mode shape identifiers (defaults to `"mode_0"`, `"mode_1"`, ... if fewer names are
    /// provided).
    pub fn from_electromechanical_bvd<const MODES: usize>(
        bvd: &ElectromechanicalBvd<MODES>,
        mode_shape_ids: &[&str],
    ) -> Result<Self, ModalError> {
        let mut entries = Vec::with_capacity(MODES);
        for (i, mech) in bvd.mechanical().iter().enumerate() {
            let label = mode_shape_ids
                .get(i)
                .copied()
                .map(str::to_owned)
                .unwrap_or_else(|| format!("mode_{i}"));
            entries.push(ModalModeEntry::from_mechanical_mode(mech, label)?);
        }
        Self::new(bvd.clamped(), entries)
    }

    /// Wrap this table in an [`Arc`] for zero-copy sharing across array elements.
    #[must_use]
    pub fn into_shared(self) -> Arc<Self> {
        Arc::new(self)
    }

    /// Clamped electrical capacitance `C_0`.
    #[must_use]
    pub fn clamped_capacitance(&self) -> Capacitance {
        self.clamped_capacitance
    }

    /// All modes in the table.
    #[must_use]
    pub fn modes(&self) -> &[ModalModeEntry] {
        &self.modes
    }

    /// Number of retained vibration modes `N_m`.
    #[must_use]
    pub fn mode_count(&self) -> usize {
        self.modes.len()
    }
}

/// Per-element dynamic state of a modal reduced-order transducer (`q`, `q'`, `q''`).
#[derive(Clone, Debug, PartialEq)]
pub struct ModalTransducerState {
    /// Modal displacements `q_m` (`m`).
    pub q: Vec<f64>,
    /// Modal velocities `q_m'` (`m/s`).
    pub q_dot: Vec<f64>,
    /// Modal accelerations `q_m''` (`m/s²`).
    pub q_ddot: Vec<f64>,
    /// Previous terminal voltage `V(t)` (`V`) for piecewise-linear forcing and `C_0 dV/dt`.
    pub prev_voltage: f64,
    /// Previous per-mode opposing external load force `F_load,m(t)` (`N`).
    pub prev_forces: Vec<f64>,
    /// Current simulation time (`s`).
    pub time: f64,
}

impl ModalTransducerState {
    /// Initialize a quiescent (at-rest) state for `mode_count` modes at `t = 0`.
    #[must_use]
    pub fn rest(mode_count: usize) -> Self {
        Self {
            q: vec![0.0; mode_count],
            q_dot: vec![0.0; mode_count],
            q_ddot: vec![0.0; mode_count],
            prev_voltage: 0.0,
            prev_forces: vec![0.0; mode_count],
            time: 0.0,
        }
    }

    /// Typed displacement of mode `m`.
    #[must_use]
    pub fn displacement(&self, mode: usize) -> Length {
        Length::from_base(self.q[mode])
    }

    /// Typed velocity of mode `m`.
    #[must_use]
    pub fn velocity(&self, mode: usize) -> Velocity {
        Velocity::from_base(self.q_dot[mode])
    }

    /// Typed acceleration of mode `m`.
    #[must_use]
    pub fn acceleration(&self, mode: usize) -> Acceleration {
        Acceleration::from_base(self.q_ddot[mode])
    }

    /// Current simulation instant.
    #[must_use]
    pub fn time(&self) -> Instant {
        Instant::new(Time::from_base(self.time)).expect("simulation time is finite")
    }
}

/// Exact discrete-time Norton companion of a [`ModalElement`] at `t + dt`:
/// `I(t + dt) = g_eq * V(t + dt) + i_hist`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModalNortonCompanion {
    /// Equivalent instantaneous conductance `G_eq = C_0 / dt + Σ_m η_m² (∂q_m' / ∂f_1,m)`.
    pub conductance: ElectricConductance,
    /// Equivalent history current source `I_hist` (independent of `V(t + dt)`).
    pub history_current: ElectricCurrent,
}

impl ModalNortonCompanion {
    /// Solve the terminal voltage when driven by a Thévenin source `(v_source, r_source)`:
    /// `V = (V_src / R_s - I_hist) / (1 / R_s + G_eq)` (returns `v_source` if `r_source == 0`).
    #[must_use]
    pub fn solve_terminal_voltage(
        &self,
        v_source: ElectricPotential,
        r_source: ElectricalImpedance,
    ) -> ElectricPotential {
        let vs = v_source.into_base();
        let r_s = r_source.into_base();
        if r_s <= 0.0 {
            return v_source;
        }
        let g_s = r_s.recip();
        let g_eq = self.conductance.into_base();
        let i_h = self.history_current.into_base();
        ElectricPotential::from_base((g_s * vs - i_h) / (g_s + g_eq))
    }
}

/// Result of advancing one [`ModalElement`] by `dt`.
#[derive(Clone, Debug, PartialEq)]
pub struct ModalStepOutput {
    /// New simulation instant `t + dt`.
    pub time: Instant,
    /// Terminal voltage `V(t + dt)`.
    pub terminal_voltage: ElectricPotential,
    /// Total terminal current `I(t + dt) = C_0 (V_1 - V_0) / dt + Σ_m η_m q_m'(t + dt)`.
    pub terminal_current: ElectricCurrent,
    /// Per-mode exact Duhamel velocities `q_m'(t + dt)`.
    pub modal_velocities: Vec<Velocity>,
    /// Net surface velocity `Σ_m q_m'(t + dt)`.
    pub surface_velocity: Velocity,
    /// Per-mode accelerations `q_m''(t + dt)`.
    pub modal_accelerations: Vec<Acceleration>,
    /// Net surface acceleration `Σ_m q_m''(t + dt)`.
    pub surface_acceleration: Acceleration,
    /// Exact Norton companion at `t + dt` for circuit-level coupling.
    pub norton: ModalNortonCompanion,
}

/// Single reduced-order modal transducer element pairing a shared `Arc<ModalTable>` with
/// private mutable [`ModalTransducerState`].
#[derive(Clone, Debug)]
pub struct ModalElement {
    table: Arc<ModalTable>,
    state: ModalTransducerState,
}

impl ModalElement {
    /// Create a quiescent element sharing `table`.
    #[must_use]
    pub fn new(table: Arc<ModalTable>) -> Self {
        let state = ModalTransducerState::rest(table.mode_count());
        Self { table, state }
    }

    /// Shared immutable mode table.
    #[must_use]
    pub fn table(&self) -> &Arc<ModalTable> {
        &self.table
    }

    /// Current element modal state.
    #[must_use]
    pub fn state(&self) -> &ModalTransducerState {
        &self.state
    }

    /// Reset the element to rest at `t = 0`.
    pub fn reset(&mut self) {
        self.state = ModalTransducerState::rest(self.table.mode_count());
    }

    /// Compute the exact Norton companion `I(t + dt) = G_eq V_1 + I_hist` for step `dt`,
    /// given the opposing modal forces `forces_next` at `t + dt` and optional per-mode
    /// added fluid mass `added_mass` (`m_rad,m >= 0`) split onto the LHS.
    ///
    /// Does not mutate `self.state`.
    pub fn norton_companion(
        &self,
        dt: Time,
        forces_next: &[Force],
        added_mass: Option<&[Mass]>,
    ) -> Result<ModalNortonCompanion, ModalError> {
        let dt_s = validate_step_inputs(self.table.mode_count(), dt, 0.0, forces_next, added_mass)?;
        let c0 = self.table.clamped_capacitance.into_base();
        let mut g_eq = c0 / dt_s;
        let mut i_hist = -(c0 / dt_s) * self.state.prev_voltage;
        for (m, mode) in self.table.modes.iter().enumerate() {
            let m_rad = added_mass.map_or(0.0, |a| a[m].into_base());
            let m_eff = mode.modal_mass.into_base() + m_rad;
            let b = mode.damping_n_s_per_m();
            let k = mode.stiffness_n_per_m();
            let eta = mode.force_factor.into_base();
            let f0 = eta * self.state.prev_voltage - self.state.prev_forces[m];
            let f1_zero_v = -forces_next[m].into_base();
            let (_, v1_zero, _, dv1_df1) = step_mode_duhamel(
                self.state.q[m],
                self.state.q_dot[m],
                m_eff,
                b,
                k,
                f0,
                f1_zero_v,
                dt_s,
            );
            g_eq += eta * eta * dv1_df1;
            i_hist += eta * v1_zero;
        }
        Ok(ModalNortonCompanion {
            conductance: ElectricConductance::from_base(g_eq),
            history_current: ElectricCurrent::from_base(i_hist),
        })
    }

    /// Evaluate a trial advance from `self.state` by `dt` under terminal voltage `voltage_next`
    /// and opposing modal forces `forces_next` (with optional LHS added fluid mass `added_mass`),
    /// returning `(next_state, output)` without mutating `self`.
    pub fn trial_step(
        &self,
        dt: Time,
        voltage_next: ElectricPotential,
        forces_next: &[Force],
        added_mass: Option<&[Mass]>,
    ) -> Result<(ModalTransducerState, ModalStepOutput), ModalError> {
        let v1 = voltage_next.into_base();
        let dt_s = validate_step_inputs(self.table.mode_count(), dt, v1, forces_next, added_mass)?;
        let nm = self.table.mode_count();
        let c0 = self.table.clamped_capacitance.into_base();
        let mut next = ModalTransducerState {
            q: vec![0.0; nm],
            q_dot: vec![0.0; nm],
            q_ddot: vec![0.0; nm],
            prev_voltage: v1,
            prev_forces: Vec::with_capacity(nm),
            time: self.state.time + dt_s,
        };
        let mut g_eq = c0 / dt_s;
        let mut i_motional = 0.0_f64;
        let mut modal_vels = Vec::with_capacity(nm);
        let mut surf_vel = 0.0_f64;
        let mut modal_accels = Vec::with_capacity(nm);
        let mut surf_accel = 0.0_f64;

        for (m, mode) in self.table.modes.iter().enumerate() {
            let m_rad = added_mass.map_or(0.0, |a| a[m].into_base());
            let m_eff = mode.modal_mass.into_base() + m_rad;
            let b = mode.damping_n_s_per_m();
            let k = mode.stiffness_n_per_m();
            let eta = mode.force_factor.into_base();
            let f_ext1 = forces_next[m].into_base();
            next.prev_forces.push(f_ext1);
            let f0 = eta * self.state.prev_voltage - self.state.prev_forces[m];
            let f1 = eta * v1 - f_ext1;
            let (q1, v_m1, a1, dv1_df1) = step_mode_duhamel(
                self.state.q[m],
                self.state.q_dot[m],
                m_eff,
                b,
                k,
                f0,
                f1,
                dt_s,
            );
            next.q[m] = q1;
            next.q_dot[m] = v_m1;
            next.q_ddot[m] = a1;
            i_motional += eta * v_m1;
            g_eq += eta * eta * dv1_df1;
            modal_vels.push(Velocity::from_base(v_m1));
            surf_vel += v_m1;
            modal_accels.push(Acceleration::from_base(a1));
            surf_accel += a1;
        }

        let i_total = c0 * (v1 - self.state.prev_voltage) / dt_s + i_motional;
        let i_hist = i_total - g_eq * v1;
        let output = ModalStepOutput {
            time: Instant::new(Time::from_base(next.time)).expect("simulation time is finite"),
            terminal_voltage: voltage_next,
            terminal_current: ElectricCurrent::from_base(i_total),
            modal_velocities: modal_vels,
            surface_velocity: Velocity::from_base(surf_vel),
            modal_accelerations: modal_accels,
            surface_acceleration: Acceleration::from_base(surf_accel),
            norton: ModalNortonCompanion {
                conductance: ElectricConductance::from_base(g_eq),
                history_current: ElectricCurrent::from_base(i_hist),
            },
        };
        Ok((next, output))
    }

    /// Fused single-pass Thévenin terminal-voltage solve and modal trial advance into
    /// caller-owned slices with **zero heap allocations**.
    ///
    /// Evaluates [`step_mode_duhamel_affine`] **once** per mode (instead of twice via
    /// `norton_companion` + `trial_step`), solves `V_1` against `(v_source, r_source)`,
    /// and reconstructs exact `(q, q', q'')` by affine superposition.
    ///
    /// Returns `(v_term, i_term, g_eq, i_hist)` in SI base units.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn trial_step_thevenin_into(
        &self,
        dt_s: f64,
        v_source: f64,
        r_source: f64,
        forces_next: &[f64],
        added_mass: &[f64],
        out_q: &mut [f64],
        out_q_dot: &mut [f64],
        out_q_ddot: &mut [f64],
        out_prev_forces: &mut [f64],
        scratch_dq: &mut [f64],
        scratch_dv: &mut [f64],
    ) -> Result<(f64, f64, f64, f64), ModalError> {
        let nm = self.table.mode_count();
        if !(dt_s.is_finite() && dt_s > 0.0) {
            return Err(ModalError::InvalidStep("dt must be finite and > 0"));
        }
        if !v_source.is_finite() {
            return Err(ModalError::InvalidStep("terminal voltage must be finite"));
        }
        if !(r_source.is_finite() && r_source >= 0.0) {
            return Err(ModalError::InvalidStep(
                "element drive source_impedance must be finite and >= 0",
            ));
        }
        if forces_next.len() != nm {
            return Err(ModalError::DimensionMismatch {
                expected: nm,
                got: forces_next.len(),
            });
        }
        if added_mass.len() != nm {
            return Err(ModalError::DimensionMismatch {
                expected: nm,
                got: added_mass.len(),
            });
        }
        let c0 = self.table.clamped_capacitance.into_base();
        let mut g_eq = c0 / dt_s;
        let mut i_hist = -(c0 / dt_s) * self.state.prev_voltage;

        for (m, mode) in self.table.modes.iter().enumerate() {
            let f_ext1 = forces_next[m];
            if !f_ext1.is_finite() {
                return Err(ModalError::InvalidStep("modal forces must be finite"));
            }
            let m_rad = added_mass[m];
            if !(m_rad.is_finite() && m_rad >= 0.0) {
                return Err(ModalError::InvalidStep(
                    "added fluid mass must be finite and >= 0",
                ));
            }
            let m_eff = mode.modal_mass.into_base() + m_rad;
            let b = mode.damping_n_s_per_m();
            let k = mode.stiffness_n_per_m();
            let eta = mode.force_factor.into_base();
            let f0 = eta * self.state.prev_voltage - self.state.prev_forces[m];
            let (q1_zero, v1_zero, dq1_df1, dv1_df1) = step_mode_duhamel_affine(
                self.state.q[m],
                self.state.q_dot[m],
                m_eff,
                b,
                k,
                f0,
                -f_ext1,
                dt_s,
            );
            out_q[m] = q1_zero;
            out_q_dot[m] = v1_zero;
            out_prev_forces[m] = f_ext1;
            scratch_dq[m] = dq1_df1;
            scratch_dv[m] = dv1_df1;
            g_eq += eta * eta * dv1_df1;
            i_hist += eta * v1_zero;
        }

        let v1 = if r_source > 0.0 {
            let g_s = r_source.recip();
            (g_s * v_source - i_hist) / (g_s + g_eq)
        } else {
            v_source
        };

        let mut i_motional = 0.0_f64;
        for (m, mode) in self.table.modes.iter().enumerate() {
            let m_eff = mode.modal_mass.into_base() + added_mass[m];
            let b = mode.damping_n_s_per_m();
            let k = mode.stiffness_n_per_m();
            let eta = mode.force_factor.into_base();
            let df = eta * v1;
            let q1 = out_q[m] + scratch_dq[m] * df;
            let v_m1 = out_q_dot[m] + scratch_dv[m] * df;
            let a1 = (df - out_prev_forces[m] - b * v_m1 - k * q1) / m_eff;
            out_q[m] = q1;
            out_q_dot[m] = v_m1;
            out_q_ddot[m] = a1;
            i_motional += eta * v_m1;
        }

        let i_total = c0 * (v1 - self.state.prev_voltage) / dt_s + i_motional;
        Ok((v1, i_total, g_eq, i_hist))
    }

    /// Commit a pre-evaluated trial state onto `self`.
    pub fn commit(&mut self, next: ModalTransducerState) {
        self.state = next;
    }

    /// Commit pre-evaluated trial slices onto `self` without heap allocation.
    pub(crate) fn commit_slices(
        &mut self,
        q: &[f64],
        q_dot: &[f64],
        q_ddot: &[f64],
        prev_voltage: f64,
        prev_forces: &[f64],
        time: f64,
    ) {
        self.state.q.copy_from_slice(q);
        self.state.q_dot.copy_from_slice(q_dot);
        self.state.q_ddot.copy_from_slice(q_ddot);
        self.state.prev_voltage = prev_voltage;
        self.state.prev_forces.copy_from_slice(prev_forces);
        self.state.time = time;
    }

    /// Advance the element by `dt` under terminal voltage `voltage_next` and opposing modal
    /// forces `forces_next` (with optional LHS added fluid mass `added_mass`).
    pub fn step_forces(
        &mut self,
        dt: Time,
        voltage_next: ElectricPotential,
        forces_next: &[Force],
        added_mass: Option<&[Mass]>,
    ) -> Result<ModalStepOutput, ModalError> {
        let (next, out) = self.trial_step(dt, voltage_next, forces_next, added_mass)?;
        self.state = next;
        Ok(out)
    }

    /// Advance the element by `dt` under terminal voltage `voltage_next` and per-mode opposing
    /// acoustic surface pressures `pressures_next` (`F_load,m = A_eff,m * p_m`).
    pub fn step_pressures(
        &mut self,
        dt: Time,
        voltage_next: ElectricPotential,
        pressures_next: &[Pressure],
        added_mass: Option<&[Mass]>,
    ) -> Result<ModalStepOutput, ModalError> {
        let nm = self.table.mode_count();
        if pressures_next.len() != nm {
            return Err(ModalError::DimensionMismatch {
                expected: nm,
                got: pressures_next.len(),
            });
        }
        let forces: Vec<Force> = self
            .table
            .modes
            .iter()
            .zip(pressures_next)
            .map(|(m, p)| *p * m.effective_area)
            .collect();
        self.step_forces(dt, voltage_next, &forces, added_mass)
    }
}

fn validate_step_inputs(
    nm: usize,
    dt: Time,
    v1: f64,
    forces_next: &[Force],
    added_mass: Option<&[Mass]>,
) -> Result<f64, ModalError> {
    let dt_s = dt.into_base();
    if !(dt_s.is_finite() && dt_s > 0.0) {
        return Err(ModalError::InvalidStep("dt must be finite and > 0"));
    }
    if !v1.is_finite() {
        return Err(ModalError::InvalidStep("terminal voltage must be finite"));
    }
    if forces_next.len() != nm {
        return Err(ModalError::DimensionMismatch {
            expected: nm,
            got: forces_next.len(),
        });
    }
    if !forces_next.iter().all(|f| f.into_base().is_finite()) {
        return Err(ModalError::InvalidStep("modal forces must be finite"));
    }
    if let Some(m_add) = added_mass {
        if m_add.len() != nm {
            return Err(ModalError::DimensionMismatch {
                expected: nm,
                got: m_add.len(),
            });
        }
        if !m_add
            .iter()
            .all(|m| m.into_base().is_finite() && m.into_base() >= 0.0)
        {
            return Err(ModalError::InvalidStep(
                "added fluid mass must be finite and >= 0",
            ));
        }
    }
    Ok(dt_s)
}

/// Exact propagator for `m_eff q'' + b q' + k q = f0 + (f1 - f0) * (tau / dt)` over `tau in [0, dt]`.
/// Returns `(q1, v1, a1, dv1_df1)`.
#[allow(clippy::too_many_arguments)]
fn step_mode_duhamel(
    q0: f64,
    v0: f64,
    m_eff: f64,
    b: f64,
    k: f64,
    f0: f64,
    f1: f64,
    dt: f64,
) -> (f64, f64, f64, f64) {
    let w2 = k / m_eff;
    let w = w2.sqrt();
    let two_zw = b / m_eff;
    let z = two_zw / (2.0 * w);
    let r0 = f0 / m_eff;
    let slope = (f1 - f0) / (m_eff * dt);

    // Small-step regime: 12-term exact matrix exponential of the 4x4 augmented linear system
    // [q, v, r, s]' = [v, -w^2 q - 2 z w v + r, s, 0]. Zero division by w or dt; accurate to <1e-18.
    if w.max(two_zw) * dt < 0.1 {
        let apply_exp = |mut x: [f64; 4]| -> [f64; 4] {
            let mut sum = x;
            for n in 1..=12 {
                let scale = dt / (n as f64);
                let next = [
                    x[1] * scale,
                    (-w2 * x[0] - two_zw * x[1] + x[2]) * scale,
                    x[3] * scale,
                    0.0,
                ];
                x = next;
                for i in 0..4 {
                    sum[i] += x[i];
                }
            }
            sum
        };
        let end = apply_exp([q0, v0, r0, slope]);
        let sens = apply_exp([0.0, 0.0, 0.0, 1.0 / (m_eff * dt)]);
        let (q1, v1) = (end[0], end[1]);
        let a1 = (f1 - b * v1 - k * q1) / m_eff;
        return (q1, v1, a1, sens[1]);
    }

    // Closed-form exact Duhamel solution for arbitrary step size (unconditionally stable).
    let inv_w2 = w2.recip();
    let qp0 = (r0 - two_zw * slope * inv_w2) * inv_w2;
    let vp0 = slope * inv_w2;
    let qp1 = (f1 / m_eff - two_zw * slope * inv_w2) * inv_w2;
    let vp1 = vp0;

    let e0 = q0 - qp0;
    let ed0 = v0 - vp0;

    let (phi_qq, phi_qv, phi_vq, phi_vv) = if z < 1.0 - 1e-7 {
        let sigma = z * w;
        let wd = w * (1.0 - z * z).sqrt();
        let decay = (-sigma * dt).exp();
        let (sn, cs) = (wd * dt).sin_cos();
        let s_over_wd = sigma / wd;
        (
            decay * (cs + s_over_wd * sn),
            decay * (sn / wd),
            decay * (-(w2 / wd) * sn),
            decay * (cs - s_over_wd * sn),
        )
    } else if z <= 1.0 + 1e-7 {
        let decay = (-w * dt).exp();
        (
            decay * (1.0 + w * dt),
            decay * dt,
            decay * (-w2 * dt),
            decay * (1.0 - w * dt),
        )
    } else {
        let sigma = z * w;
        let beta = w * (z * z - 1.0).sqrt();
        // Avoid catastrophic cancellation in `lam1 = -sigma + beta` when `z >> 1`:
        // `lam1 * lam2 = w^2` with `lam2 = -(sigma + beta)`.
        let lam2 = -(sigma + beta);
        let lam1 = -w2 / (sigma + beta);
        let e1 = (lam1 * dt).exp();
        let e2 = (lam2 * dt).exp();
        let inv_2b = (2.0 * beta).recip();
        (
            (lam1 * e2 - lam2 * e1) * inv_2b,
            (e1 - e2) * inv_2b,
            (w2 * (e2 - e1)) * inv_2b,
            (lam1 * e1 - lam2 * e2) * inv_2b,
        )
    };

    let q1 = phi_qq * e0 + phi_qv * ed0 + qp1;
    let v1 = phi_vq * e0 + phi_vv * ed0 + vp1;
    let a1 = (f1 - b * v1 - k * q1) / m_eff;
    let ds_df1 = (m_eff * dt).recip();
    let dv1_df1 = (phi_vq * (two_zw * inv_w2 * inv_w2) + (1.0 - phi_vv) * inv_w2) * ds_df1;
    (q1, v1, a1, dv1_df1)
}

/// Exact affine propagator for `m_eff q'' + b q' + k q = f0 + (f1 - f0) * (tau / dt)` over
/// `tau in [0, dt]`. Returns `(q1, v1, dq1_df1, dv1_df1)` so a Thévenin terminal-voltage solve
/// and modal state update can be fused into a single Duhamel evaluation.
#[allow(clippy::too_many_arguments)]
fn step_mode_duhamel_affine(
    q0: f64,
    v0: f64,
    m_eff: f64,
    b: f64,
    k: f64,
    f0: f64,
    f1: f64,
    dt: f64,
) -> (f64, f64, f64, f64) {
    let w2 = k / m_eff;
    let w = w2.sqrt();
    let two_zw = b / m_eff;
    let z = two_zw / (2.0 * w);
    let r0 = f0 / m_eff;
    let slope = (f1 - f0) / (m_eff * dt);

    if w.max(two_zw) * dt < 0.1 {
        let apply_exp = |mut x: [f64; 4]| -> [f64; 4] {
            let mut sum = x;
            for n in 1..=12 {
                let scale = dt / (n as f64);
                let next = [
                    x[1] * scale,
                    (-w2 * x[0] - two_zw * x[1] + x[2]) * scale,
                    x[3] * scale,
                    0.0,
                ];
                x = next;
                for i in 0..4 {
                    sum[i] += x[i];
                }
            }
            sum
        };
        let end = apply_exp([q0, v0, r0, slope]);
        let sens = apply_exp([0.0, 0.0, 0.0, 1.0 / (m_eff * dt)]);
        return (end[0], end[1], sens[0], sens[1]);
    }

    let inv_w2 = w2.recip();
    let qp0 = (r0 - two_zw * slope * inv_w2) * inv_w2;
    let vp0 = slope * inv_w2;
    let qp1 = (f1 / m_eff - two_zw * slope * inv_w2) * inv_w2;
    let vp1 = vp0;

    let e0 = q0 - qp0;
    let ed0 = v0 - vp0;

    let (phi_qq, phi_qv, phi_vq, phi_vv) = if z < 1.0 - 1e-7 {
        let sigma = z * w;
        let wd = w * (1.0 - z * z).sqrt();
        let decay = (-sigma * dt).exp();
        let (sn, cs) = (wd * dt).sin_cos();
        let s_over_wd = sigma / wd;
        (
            decay * (cs + s_over_wd * sn),
            decay * (sn / wd),
            decay * (-(w2 / wd) * sn),
            decay * (cs - s_over_wd * sn),
        )
    } else if z <= 1.0 + 1e-7 {
        let decay = (-w * dt).exp();
        (
            decay * (1.0 + w * dt),
            decay * dt,
            decay * (-w2 * dt),
            decay * (1.0 - w * dt),
        )
    } else {
        let sigma = z * w;
        let beta = w * (z * z - 1.0).sqrt();
        let lam2 = -(sigma + beta);
        let lam1 = -w2 / (sigma + beta);
        let e1 = (lam1 * dt).exp();
        let e2 = (lam2 * dt).exp();
        let inv_2b = (2.0 * beta).recip();
        (
            (lam1 * e2 - lam2 * e1) * inv_2b,
            (e1 - e2) * inv_2b,
            (w2 * (e2 - e1)) * inv_2b,
            (lam1 * e1 - lam2 * e2) * inv_2b,
        )
    };

    let q1 = phi_qq * e0 + phi_qv * ed0 + qp1;
    let v1 = phi_vq * e0 + phi_vv * ed0 + vp1;
    let ds_df1 = (m_eff * dt).recip();
    let dq1_df1 =
        ((phi_qq - 1.0) * (two_zw * inv_w2 * inv_w2) - phi_qv * inv_w2) * ds_df1 + inv_w2 / m_eff;
    let dv1_df1 = (phi_vq * (two_zw * inv_w2 * inv_w2) + (1.0 - phi_vv) * inv_w2) * ds_df1;
    (q1, v1, dq1_df1, dv1_df1)
}

/// Stack-allocated modal state for a const-generic [`FixedModalElement<MODES>`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FixedModalState<const MODES: usize> {
    /// Modal displacements `q_m` (`m`).
    pub q: [f64; MODES],
    /// Modal velocities `q_m'` (`m/s`).
    pub q_dot: [f64; MODES],
    /// Modal accelerations `q_m''` (`m/s²`).
    pub q_ddot: [f64; MODES],
    /// Terminal voltage `V(t)` at the previous sample (`V`).
    pub prev_voltage: f64,
    /// Opposing external modal forces `F_load,m(t)` at the previous sample (`N`).
    pub prev_forces: [f64; MODES],
    /// Current simulation time `t` (`s`).
    pub time: f64,
}

impl<const MODES: usize> FixedModalState<MODES> {
    /// Quiescent initial state at `t = 0`.
    #[must_use]
    pub const fn rest() -> Self {
        Self {
            q: [0.0; MODES],
            q_dot: [0.0; MODES],
            q_ddot: [0.0; MODES],
            prev_voltage: 0.0,
            prev_forces: [0.0; MODES],
            time: 0.0,
        }
    }

    /// Zero-copy typed slice of modal displacements `q_m`.
    #[must_use]
    pub const fn displacements(&self) -> &[Length] {
        Length::from_base_slice(&self.q)
    }

    /// Zero-copy typed slice of modal velocities `q_m'`.
    #[must_use]
    pub const fn velocities(&self) -> &[Velocity] {
        Velocity::from_base_slice(&self.q_dot)
    }

    /// Zero-copy typed slice of modal accelerations `q_m''`.
    #[must_use]
    pub const fn accelerations(&self) -> &[Acceleration] {
        Acceleration::from_base_slice(&self.q_ddot)
    }

    /// Current simulation time.
    #[must_use]
    pub const fn time(&self) -> Time {
        Time::from_base(self.time)
    }
}

/// Stack-allocated step result returned by [`FixedModalElement<MODES>`] without heap allocation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FixedModalStepOutput<const MODES: usize> {
    /// New simulation time `t + dt`.
    pub time: Instant,
    /// Terminal voltage `V(t + dt)`.
    pub terminal_voltage: ElectricPotential,
    /// Total terminal current `I(t + dt)`.
    pub terminal_current: ElectricCurrent,
    /// Per-mode exact Duhamel velocities `q_m'(t + dt)`.
    pub modal_velocities: [Velocity; MODES],
    /// Net surface velocity `Σ_m q_m'(t + dt)`.
    pub surface_velocity: Velocity,
    /// Per-mode accelerations `q_m''(t + dt)`.
    pub modal_accelerations: [Acceleration; MODES],
    /// Net surface acceleration `Σ_m q_m''(t + dt)`.
    pub surface_acceleration: Acceleration,
    /// Exact Norton companion at `t + dt`.
    pub norton: ModalNortonCompanion,
}

/// Const-generic, stack-allocated modal transducer element matching
/// `electra_ac::piezo::BvdLoad<const MODES: usize>`.
///
/// Stores pre-extracted modal parameters and state in fixed-size `[f64; MODES]` arrays so
/// every step executes with **zero heap allocations** and full monomorphization.
#[derive(Clone, Copy, Debug)]
pub struct FixedModalElement<const MODES: usize> {
    clamped_capacitance: f64,
    modal_mass: [f64; MODES],
    damping: [f64; MODES],
    stiffness: [f64; MODES],
    force_factor: [f64; MODES],
    effective_area: [f64; MODES],
    state: FixedModalState<MODES>,
}

impl<const MODES: usize> FixedModalElement<MODES> {
    /// Construct a quiescent fixed-mode element from a validated [`ModalTable`].
    pub fn from_table(table: &ModalTable) -> Result<Self, ModalError> {
        if table.mode_count() != MODES {
            return Err(ModalError::DimensionMismatch {
                expected: MODES,
                got: table.mode_count(),
            });
        }
        let mut modal_mass = [0.0; MODES];
        let mut damping = [0.0; MODES];
        let mut stiffness = [0.0; MODES];
        let mut force_factor = [0.0; MODES];
        let mut effective_area = [0.0; MODES];
        for (m, mode) in table.modes.iter().enumerate() {
            modal_mass[m] = mode.modal_mass.into_base();
            damping[m] = mode.damping_n_s_per_m();
            stiffness[m] = mode.stiffness_n_per_m();
            force_factor[m] = mode.force_factor.into_base();
            effective_area[m] = mode.effective_area.into_base();
        }
        Ok(Self {
            clamped_capacitance: table.clamped_capacitance.into_base(),
            modal_mass,
            damping,
            stiffness,
            force_factor,
            effective_area,
            state: FixedModalState::rest(),
        })
    }

    /// Current stack-allocated modal state.
    #[must_use]
    pub const fn state(&self) -> &FixedModalState<MODES> {
        &self.state
    }

    /// Reset the element back to rest at `t = 0`.
    pub fn reset(&mut self) {
        self.state = FixedModalState::rest();
    }

    /// Advance the element by `dt` under a Thévenin source `(v_source, r_source_ohm)` and
    /// opposing modal forces `forces_next` using a single fused Duhamel pass (zero allocations).
    pub fn step_thevenin(
        &mut self,
        dt: Time,
        v_source: ElectricPotential,
        r_source: ElectricalImpedance,
        forces_next: &[Force; MODES],
        added_mass: Option<&[Mass; MODES]>,
    ) -> Result<FixedModalStepOutput<MODES>, ModalError> {
        let r_source_ohm = r_source.into_base();
        let dt_s = dt.into_base();
        let vs = v_source.into_base();
        if !(dt_s.is_finite() && dt_s > 0.0) {
            return Err(ModalError::InvalidStep("dt must be finite and > 0"));
        }
        if !vs.is_finite() {
            return Err(ModalError::InvalidStep("terminal voltage must be finite"));
        }
        if !(r_source_ohm.is_finite() && r_source_ohm >= 0.0) {
            return Err(ModalError::InvalidStep(
                "element drive source_impedance must be finite and >= 0",
            ));
        }

        let c0 = self.clamped_capacitance;
        let mut g_eq = c0 / dt_s;
        let mut i_hist = -(c0 / dt_s) * self.state.prev_voltage;
        let mut q_zero = [0.0; MODES];
        let mut v_zero = [0.0; MODES];
        let mut dq_df1 = [0.0; MODES];
        let mut dv_df1 = [0.0; MODES];
        let mut f_ext = [0.0; MODES];
        let mut m_rad_arr = [0.0; MODES];

        for m in 0..MODES {
            let fe = forces_next[m].into_base();
            if !fe.is_finite() {
                return Err(ModalError::InvalidStep("modal forces must be finite"));
            }
            let mr = added_mass.map_or(0.0, |a| a[m].into_base());
            if !(mr.is_finite() && mr >= 0.0) {
                return Err(ModalError::InvalidStep(
                    "added fluid mass must be finite and >= 0",
                ));
            }
            f_ext[m] = fe;
            m_rad_arr[m] = mr;
            let m_eff = self.modal_mass[m] + mr;
            let eta = self.force_factor[m];
            let f0 = eta * self.state.prev_voltage - self.state.prev_forces[m];
            let (q1z, v1z, dq, dv) = step_mode_duhamel_affine(
                self.state.q[m],
                self.state.q_dot[m],
                m_eff,
                self.damping[m],
                self.stiffness[m],
                f0,
                -fe,
                dt_s,
            );
            q_zero[m] = q1z;
            v_zero[m] = v1z;
            dq_df1[m] = dq;
            dv_df1[m] = dv;
            g_eq += eta * eta * dv;
            i_hist += eta * v1z;
        }

        let v1 = if r_source_ohm > 0.0 {
            let g_s = r_source_ohm.recip();
            (g_s * vs - i_hist) / (g_s + g_eq)
        } else {
            vs
        };

        let mut next = FixedModalState {
            q: [0.0; MODES],
            q_dot: [0.0; MODES],
            q_ddot: [0.0; MODES],
            prev_voltage: v1,
            prev_forces: f_ext,
            time: self.state.time + dt_s,
        };
        let mut modal_vels = [Velocity::from_base(0.0); MODES];
        let mut modal_accels = [Acceleration::from_base(0.0); MODES];
        let mut surf_vel = 0.0_f64;
        let mut surf_accel = 0.0_f64;
        let mut i_motional = 0.0_f64;

        for m in 0..MODES {
            let m_eff = self.modal_mass[m] + m_rad_arr[m];
            let eta = self.force_factor[m];
            let df = eta * v1;
            let q1 = q_zero[m] + dq_df1[m] * df;
            let v_m1 = v_zero[m] + dv_df1[m] * df;
            let a1 = (df - f_ext[m] - self.damping[m] * v_m1 - self.stiffness[m] * q1) / m_eff;
            next.q[m] = q1;
            next.q_dot[m] = v_m1;
            next.q_ddot[m] = a1;
            modal_vels[m] = Velocity::from_base(v_m1);
            modal_accels[m] = Acceleration::from_base(a1);
            surf_vel += v_m1;
            surf_accel += a1;
            i_motional += eta * v_m1;
        }

        let i_total = c0 * (v1 - self.state.prev_voltage) / dt_s + i_motional;
        self.state = next;
        let next_instant = Instant::new(Time::from_base(next.time))
            .map_err(|_| ModalError::InvalidStep("simulation time overflowed"))?;
        Ok(FixedModalStepOutput {
            time: next_instant,
            terminal_voltage: ElectricPotential::from_base(v1),
            terminal_current: ElectricCurrent::from_base(i_total),
            modal_velocities: modal_vels,
            surface_velocity: Velocity::from_base(surf_vel),
            modal_accelerations: modal_accels,
            surface_acceleration: Acceleration::from_base(surf_accel),
            norton: ModalNortonCompanion {
                conductance: ElectricConductance::from_base(g_eq),
                history_current: ElectricCurrent::from_base(i_hist),
            },
        })
    }

    /// Advance the element by `dt` under ideal voltage `voltage_next` and opposing modal forces
    /// `forces_next` (zero heap allocations).
    pub fn step_forces(
        &mut self,
        dt: Time,
        voltage_next: ElectricPotential,
        forces_next: &[Force; MODES],
        added_mass: Option<&[Mass; MODES]>,
    ) -> Result<FixedModalStepOutput<MODES>, ModalError> {
        self.step_thevenin(
            dt,
            voltage_next,
            ElectricalImpedance::from_base(0.0),
            forces_next,
            added_mass,
        )
    }

    /// Advance the element by `dt` under ideal voltage `voltage_next` and opposing acoustic
    /// surface pressures `pressures_next` (`F_load,m = A_eff,m * p_m`, zero heap allocations).
    pub fn step_pressures(
        &mut self,
        dt: Time,
        voltage_next: ElectricPotential,
        pressures_next: &[Pressure; MODES],
        added_mass: Option<&[Mass; MODES]>,
    ) -> Result<FixedModalStepOutput<MODES>, ModalError> {
        let mut forces = [Force::from_base(0.0); MODES];
        for m in 0..MODES {
            forces[m] = Force::from_base(self.effective_area[m] * pressures_next[m].into_base());
        }
        self.step_forces(dt, voltage_next, &forces, added_mass)
    }
}
