//! Mechanical state and terminal readout at a step boundary.
use crate::Instant;
use aequitas::systems::si::quantities::{
    Acceleration, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Length, Time, Velocity,
};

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

    /// Current simulation time.
    #[must_use]
    pub fn time(&self) -> Instant {
        Instant::new(Time::from_base(self.time)).expect("simulation time is finite")
    }
}

/// Exact discrete-time Norton companion of a [`super::ModalElement`] at `t + dt`:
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
        let r_source = r_source.into_base();
        if r_source <= 0.0 {
            return v_source;
        }
        let g_s = r_source.recip();
        let g_eq = self.conductance.into_base();
        let i_h = self.history_current.into_base();
        ElectricPotential::from_base((g_s * vs - i_h) / (g_s + g_eq))
    }
}

/// Result of advancing one [`super::ModalElement`] by `dt`.
#[derive(Clone, Debug, PartialEq)]
pub struct ModalStepOutput {
    /// New simulation time `t + dt`.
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
