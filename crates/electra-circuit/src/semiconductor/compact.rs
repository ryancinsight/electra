//! Pure-Rust compact-model surface (Option C Tier 1 from `docs/osdi-evaluation.md`, `#273`).
//!
//! Promotes the internal nonlinear device-stamp contract into a documented, versioned,
//! zero-`unsafe` pure-Rust trait [`CompactModel`] so native CMC compact models (such as
//! [`super::Psp103`]) and future ahead-of-time Verilog-A/OpenVAF codegen targets join
//! DC operating point, AC, TR-BDF2 transient, Shooting-Newton PSS, Harmonic Balance,
//! `.TF`/`.SENS`/`.PZ`/`.DISTO`, and adjoint `.NOISE` through one unified interface.

use super::ThermodynamicTemperature;

/// Resistive terminal currents (passive sign convention: positive current enters terminal `r`,
/// satisfying KCL `sum_r currents[r] == 0`) and exact analytical conductance Jacobian
/// `jacobian[r][c] = d(currents[r]) / d(volts[c])`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompactLoad<const N: usize> {
    /// Terminal currents entering each terminal `0..N` (`A`).
    pub currents: [f64; N],
    /// Conductance Jacobian `dI_r / dV_c` (`S`).
    pub jacobian: [[f64; N]; N],
}

impl<const N: usize> CompactLoad<N> {
    /// Zero current and zero Jacobian.
    pub const ZERO: Self = Self {
        currents: [0.0; N],
        jacobian: [[0.0; N]; N],
    };

    /// True if every current and conductance entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.currents
            .iter()
            .chain(self.jacobian.iter().flatten())
            .all(|v| v.is_finite())
    }
}

/// Charge-conserving reactive terminal charges (`sum Q == 0`), exact analytical capacitance
/// Jacobian `capacitance[r][c] = d(Q_r) / d(V_c)`, per-store-pair gradient, and floating-point
/// rounding floor `grain` for TR-BDF2 local truncation error control.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompactCharge<const N: usize> {
    /// Charge stored on the first terminal of each [`CompactModel::STORES`] pair (`C`).
    pub charges: [f64; N],
    /// Magnitude scale of terms forming each charge, bounding rounding noise (`C`).
    pub grain: [f64; N],
    /// Terminal capacitance matrix `dQ_r / dV_c` (`F`).
    pub capacitance: [[f64; N]; N],
    /// Per-pair charge gradient `d(charges[p]) / dV_c` (`F`).
    pub gradient: [[f64; N]; N],
}

impl<const N: usize> CompactCharge<N> {
    /// Zero charge and zero capacitance.
    pub const ZERO: Self = Self {
        charges: [0.0; N],
        grain: [0.0; N],
        capacitance: [[0.0; N]; N],
        gradient: [[0.0; N]; N],
    };

    /// True if every charge, grain, capacitance, and gradient entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.charges
            .iter()
            .chain(&self.grain)
            .chain(self.capacitance.iter().flatten())
            .chain(self.gradient.iter().flatten())
            .all(|v| v.is_finite())
    }
}

/// Bias-dependent noise current spectral density contributor between two device terminals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompactNoiseSource {
    /// Contributor label suffix (e.g., `"ch_th"`, `"shot"`).
    pub label: &'static str,
    /// Terminal pair `[a, b]` across which the noise current flows.
    pub terminals: [usize; 2],
    /// White current noise power spectral density `S_I` (`A²/Hz`).
    pub white_psd_a2_per_hz: f64,
    /// Reference DC bias current magnitude `|I|` (`A`) driving `1/f` flicker noise `KF |I|^AF / f`
    /// when flicker parameters are attached to the instance (`0.0` if non-flicker source).
    pub flicker_current_a: f64,
}

/// Pure-Rust compact device model contract for an `N`-terminal nonlinear semiconductor device.
///
/// Terminal voltages `volts: &[f64; N]` are passed relative to the last terminal (`volts[N - 1] == 0`)
/// in SI base units (volts). Implementors must satisfy all six solver contracts documented in
/// `docs/osdi-evaluation.md`: resistive load & exact Jacobian, charge conservation, Newton
/// voltage limiting, temperature scaling, noise exposure, and `C^1`/`C^3` smoothness for HB & `.DISTO`.
pub trait CompactModel<const N: usize> {
    /// Terminal pairs connected by DC conduction paths (for topology connectivity checks).
    const PATHS: &'static [[usize; 2]];
    /// Blocking junction pairs receiving `GMIN` shunting during Newton continuation.
    const JUNCTIONS: &'static [[usize; 2]];
    /// Terminal pairs storing charge (at most `N` pairs).
    const STORES: &'static [[usize; 2]];

    /// Evaluate resistive terminal currents and exact conductance Jacobian at `volts`, returning
    /// `None` if intermediate arithmetic leaves the valid domain.
    fn load(&self, volts: &[f64; N]) -> Option<CompactLoad<N>>;

    /// Evaluate charge-conserving terminal charges and exact capacitance Jacobian at `volts`.
    fn stored(&self, volts: &[f64; N]) -> Option<CompactCharge<N>>;

    /// Initial terminal voltage vector for Newton iteration 0 from rest.
    fn start(&self) -> [f64; N];

    /// Apply SPICE-compatible voltage limiting between trial `new` and previous iterate `old`.
    fn limit(&self, new: [f64; N], old: &[f64; N]) -> [f64; N];

    /// Bias-dependent thermal/shot/flicker noise contributors at the DC operating point `volts`.
    fn noise_sources(
        &self,
        volts: &[f64; N],
        temperature: ThermodynamicTemperature,
    ) -> Vec<CompactNoiseSource>;

    /// Whether an ideal zero-series-resistance junction is running away at `volts`.
    fn runaway_junction(&self, _volts: &[f64; N]) -> bool {
        false
    }
}
