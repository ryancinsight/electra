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
//! with piecewise-linear forcing and cancellation-safe impulse moments, yielding
//! exact modal accelerations `q_m''`, terminal current, and an exact linear Norton companion
//! `I(t + dt) = G_eq V(t + dt) + I_hist` for tight electrical source-impedance coupling.

mod propagation;
mod state;
use propagation::step_mode_duhamel;
pub use state::{ModalNortonCompanion, ModalStepOutput, ModalTransducerState};

use aequitas::systems::si::quantities::{
    Acceleration, AngularFrequency, Area, Capacitance, Dimensionless, ElectricConductance,
    ElectricCurrent, ElectricPotential, Force, Mass, Pressure, Time, Velocity,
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
            time: Time::from_base(next.time),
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

    /// Commit a pre-evaluated trial state onto `self`.
    pub fn commit(&mut self, next: ModalTransducerState) {
        self.state = next;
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
            .map(|(m, p)| Force::from_base(m.effective_area.into_base() * p.into_base()))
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
