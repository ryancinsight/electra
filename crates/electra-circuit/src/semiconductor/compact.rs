//! Pure-Rust compact-model surface (Option C Tier 1 from `docs/osdi-evaluation.md`, `#273`).
//!
//! Promotes the internal nonlinear device-stamp contract into a documented, versioned,
//! zero-`unsafe` pure-Rust trait [`CompactModel`] so native CMC compact models (such as
//! [`super::Psp103`]) and future ahead-of-time Verilog-A/OpenVAF codegen targets join
//! DC operating point, AC, TR-BDF2 transient, Shooting-Newton PSS, Harmonic Balance,
//! `.TF`/`.SENS`/`.PZ`/`.DISTO`, and adjoint `.NOISE` through one unified interface.

use super::ThermodynamicTemperature;
use crate::ElectricalImpedance;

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

/// Dynamically-sized resistive node currents (`A`) and dense row-major conductance Jacobian
/// `jacobian[r * m + c] = d(currents[r]) / d(volts[c])` (`S`) for an `m`-node
/// [`CompactModelPlugin`] (`m == model.total_nodes()`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DynCompactLoad {
    /// Currents entering each model node `0..m` (`A`), satisfying KCL `sum_r currents[r] == 0`.
    pub currents: Vec<f64>,
    /// Row-major `m × m` conductance Jacobian `dI_r / dV_c` (`S`).
    pub jacobian: Vec<f64>,
}

impl DynCompactLoad {
    /// Zero-initialized load for `nodes` model nodes.
    #[must_use]
    pub fn zeros(nodes: usize) -> Self {
        Self {
            currents: vec![0.0; nodes],
            jacobian: vec![0.0; nodes * nodes],
        }
    }

    /// Clear and resize buffers to `nodes` (zero-alloc when capacity suffices).
    pub fn reset(&mut self, nodes: usize) {
        self.currents.clear();
        self.currents.resize(nodes, 0.0);
        self.jacobian.clear();
        self.jacobian.resize(nodes * nodes, 0.0);
    }

    /// True if every current and Jacobian entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.currents
            .iter()
            .chain(&self.jacobian)
            .all(|v| v.is_finite())
    }

    /// True if dimensions match `nodes` and all entries are finite.
    #[must_use]
    pub fn is_valid(&self, nodes: usize) -> bool {
        self.currents.len() == nodes && self.jacobian.len() == nodes * nodes && self.is_finite()
    }
}

/// Dynamically-sized charge-conserving reactive charges (`C`), rounding-noise floor `grain` (`C`),
/// dense row-major capacitance Jacobian `capacitance[r * m + c] = dQ_r / dV_c` (`F`), and
/// per-store-pair gradient `gradient[p * m + c] = d(charges[p]) / dV_c` (`F`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DynCompactCharge {
    /// Charge stored on the first node of each [`CompactModelPlugin::stores`] pair (`C`).
    pub charges: Vec<f64>,
    /// Magnitude scale of terms forming each stored charge, bounding rounding noise (`C`).
    pub grain: Vec<f64>,
    /// Row-major `m × m` nodal capacitance matrix `dQ_r / dV_c` (`F`).
    pub capacitance: Vec<f64>,
    /// Row-major `num_stores × m` charge gradient `d(charges[p]) / dV_c` (`F`).
    pub gradient: Vec<f64>,
}

impl DynCompactCharge {
    /// Zero-initialized charge container for `nodes` model nodes and `stores` charge pairs.
    #[must_use]
    pub fn zeros(nodes: usize, stores: usize) -> Self {
        Self {
            charges: vec![0.0; stores],
            grain: vec![0.0; stores],
            capacitance: vec![0.0; nodes * nodes],
            gradient: vec![0.0; stores * nodes],
        }
    }

    /// Clear and resize buffers to `(nodes, stores)` (zero-alloc when capacity suffices).
    pub fn reset(&mut self, nodes: usize, stores: usize) {
        self.charges.clear();
        self.charges.resize(stores, 0.0);
        self.grain.clear();
        self.grain.resize(stores, 0.0);
        self.capacitance.clear();
        self.capacitance.resize(nodes * nodes, 0.0);
        self.gradient.clear();
        self.gradient.resize(stores * nodes, 0.0);
    }

    /// Standard star store-pair table `[[0, m - 1], [1, m - 1], ..., [m - 2, m - 1]]` matching
    /// [`Self::from_terminal_charges`].
    #[must_use]
    pub fn star_stores(num_nodes: usize) -> Vec<[usize; 2]> {
        if num_nodes < 2 {
            return Vec::new();
        }
        (0..num_nodes - 1).map(|k| [k, num_nodes - 1]).collect()
    }

    /// Populate `self` using star decomposition onto reference node `m - 1`, guaranteeing exact
    /// charge conservation `sum_r Q_r == 0` and `sum_r dQ_r / dV_c == 0`.
    ///
    /// - `q` has length `m - 1` (`q[r]` is the charge on node `r in 0..m - 1`; `Q_{m - 1} = -sum q`).
    /// - `dq` has length `(m - 1) * m` in row-major order (`dq[r * m + c] = dQ_r / dV_c`).
    /// - `volts` has length `m` (the current model node voltages for `grain` scaling).
    pub fn fill_from_terminal_charges(
        &mut self,
        num_nodes: usize,
        volts: &[f64],
        q: &[f64],
        dq: &[f64],
    ) {
        let stores = num_nodes.saturating_sub(1);
        self.reset(num_nodes, stores);
        if stores == 0 {
            return;
        }
        debug_assert_eq!(volts.len(), num_nodes);
        debug_assert_eq!(q.len(), stores);
        debug_assert_eq!(dq.len(), stores * num_nodes);

        let last_row = (num_nodes - 1) * num_nodes;
        for (r, &qr) in q.iter().enumerate().take(stores) {
            self.charges[r] = qr;
            let row = r * num_nodes;
            let mut moved = 0.0;
            for (c, &vc) in volts.iter().enumerate().take(num_nodes) {
                let cap = dq[row + c];
                self.gradient[row + c] = cap;
                self.capacitance[row + c] = cap;
                self.capacitance[last_row + c] -= cap;
                moved += (cap * vc).abs();
            }
            self.grain[r] = qr.abs() + moved;
        }
    }

    /// Build a charge-conserving [`DynCompactCharge`] from nodal charges `q[0..m - 1]` and their
    /// row-major derivatives `dq[(m - 1) * m]` using star decomposition onto node `m - 1`.
    #[must_use]
    pub fn from_terminal_charges(num_nodes: usize, volts: &[f64], q: &[f64], dq: &[f64]) -> Self {
        let mut out = Self::default();
        out.fill_from_terminal_charges(num_nodes, volts, q, dq);
        out
    }

    /// True if every charge, grain, capacitance, and gradient entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.charges
            .iter()
            .chain(&self.grain)
            .chain(&self.capacitance)
            .chain(&self.gradient)
            .all(|v| v.is_finite())
    }

    /// True if dimensions match `(nodes, stores)` and all entries are finite.
    #[must_use]
    pub fn is_valid(&self, nodes: usize, stores: usize) -> bool {
        self.charges.len() == stores
            && self.grain.len() == stores
            && self.capacitance.len() == nodes * nodes
            && self.gradient.len() == stores * nodes
            && self.is_finite()
    }
}

/// Bias-dependent noise current spectral density contributor between two nodes of a
/// [`CompactModelPlugin`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PluginNoiseSource {
    /// Contributor label suffix (e.g., `"ch_th"`, `"ic_shot"`, `"ib_shot"`).
    pub label: &'static str,
    /// Model node pair `[a, b]` (`0 <= a, b < model.total_nodes()`) across which the noise flows.
    pub terminals: [usize; 2],
    /// White current noise power spectral density `S_I` (`A²/Hz`), must be finite and `>= 0`.
    pub white_psd_a2_per_hz: f64,
    /// Reference DC bias current magnitude `|I|` (`A`) driving external `1/f` flicker noise
    /// `KF |I|^AF / f` when attached via [`crate::nonlinear::FlickerNoise`] (`0.0` if unused).
    pub flicker_current_a: f64,
    /// Optional model-internal `1/f` flicker noise numerator at 1 Hz (`A²/Hz`, e.g.,
    /// `KF * |I|^AF` or BSIM3 Hooge/McWhorter `S_flicker(1 Hz)`). Default `0.0`.
    pub flicker_psd_1hz: f64,
    /// Frequency exponent `EF` for [`Self::flicker_psd_1hz`] (`S(f) = flicker_psd_1hz / f^EF`).
    /// Default `1.0`.
    pub flicker_exp: f64,
}

impl PluginNoiseSource {
    /// Construct a white + optional external-flicker noise contributor with default model-internal
    /// flicker disabled (`flicker_psd_1hz = 0.0`, `flicker_exp = 1.0`).
    #[must_use]
    pub const fn white(
        label: &'static str,
        terminals: [usize; 2],
        white_psd_a2_per_hz: f64,
        flicker_current_a: f64,
    ) -> Self {
        Self {
            label,
            terminals,
            white_psd_a2_per_hz,
            flicker_current_a,
            flicker_psd_1hz: 0.0,
            flicker_exp: 1.0,
        }
    }
}

impl From<CompactNoiseSource> for PluginNoiseSource {
    fn from(src: CompactNoiseSource) -> Self {
        Self::white(
            src.label,
            src.terminals,
            src.white_psd_a2_per_hz,
            src.flicker_current_a,
        )
    }
}

/// Object-safe, dynamically-sized pure-Rust compact device model plugin (`#273`).
///
/// Standardized on SPICE / OSDI caller pin ordering:
/// - 4-terminal MOSFETs: `[D, G, S, B]`
/// - 3/4/5-terminal BJTs: `[C, B, E]`, `[C, B, E, S]`, or `[C, B, E, S, T]`
///
/// Total model node vector length is:
/// `total_nodes() = num_terminals() + internal_nodes().len() + usize::from(uses_ground_reference())`.
///
/// When [`uses_ground_reference`](Self::uses_ground_reference) is `true`, circuit ground (`0`)
/// is appended as node `total_nodes() - 1`, so `volts` passed to every evaluation method are
/// absolute node potentials relative to ground (`volts[M - 1] == 0`). Otherwise, `volts` are
/// relative to node `M - 1` (`volts[M - 1] == 0`).
pub trait CompactModelPlugin: Send + Sync {
    /// Short model identifier (e.g. `"bsim3"`, `"vbic"`, `"hicum_l2"`).
    fn model_name(&self) -> &'static str;

    /// Number of external caller terminals (e.g. `4` for `[D, G, S, B]`, `5` for `[C, B, E, S, T]`).
    fn num_terminals(&self) -> usize;

    /// Names of internal collapsible nodes allocated by
    /// [`crate::nonlinear::NonlinearCircuit::compact_model`] (e.g., `&["ci", "bi", "ei"]`),
    /// appended at node indices `num_terminals()..`.
    fn internal_nodes(&self) -> &[&'static str] {
        &[]
    }

    /// Whether circuit ground (`0`) is appended as the final reference node `total_nodes() - 1`.
    ///
    /// Electro-thermal devices (whose thermal node `T` represents temperature rise `dT` above
    /// ambient referenced to ground `0`) return `true` so `volts[t]` is directly `dT`.
    fn uses_ground_reference(&self) -> bool {
        false
    }

    /// Total node count `num_terminals() + internal_nodes().len() + usize::from(uses_ground_reference())`.
    fn total_nodes(&self) -> usize {
        self.num_terminals()
            + self.internal_nodes().len()
            + usize::from(self.uses_ground_reference())
    }

    /// Constant isothermal series lead resistances `(terminal_index, suffix, resistance)` opened
    /// as linear resistors by [`crate::nonlinear::NonlinearCircuit::compact_model`].
    ///
    /// Keep temperature-modulated extrinsic resistances internal whenever self-heating
    /// (`RTH > 0`) is active; only constant isothermal lead resistances belong here.
    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        Vec::new()
    }

    /// Node index pairs connected by DC conduction paths (for topology connectivity checks).
    fn paths(&self) -> &[[usize; 2]];

    /// Blocking junction pairs receiving `GMIN` shunting during Newton continuation.
    fn junctions(&self) -> &[[usize; 2]];

    /// Node index pairs storing charge (aligned 1-to-1 with [`DynCompactCharge::charges`]).
    fn stores(&self) -> &[[usize; 2]];

    /// Evaluate resistive node currents and exact conductance Jacobian at `volts`
    /// (`volts.len() == total_nodes()`), returning `None` if evaluation leaves the valid domain.
    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad>;

    /// Allocation-reusing variant of [`load`](Self::load) used by the Newton hot loop.
    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        *out = self.load(volts)?;
        Some(())
    }

    /// Evaluate charge-conserving terminal charges and exact capacitance Jacobian at `volts`.
    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge>;

    /// Allocation-reusing variant of [`stored`](Self::stored) used by the transient/HB hot loops.
    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        *out = self.stored(volts)?;
        Some(())
    }

    /// Initial node voltage vector (`len == total_nodes()`) for Newton iteration 0 from rest.
    fn start(&self) -> Vec<f64> {
        vec![0.0; self.total_nodes()]
    }

    /// Apply SPICE-compatible voltage limiting between trial `new` and previous iterate `old`
    /// into `out` (`new.len() == old.len() == out.len() == total_nodes()`).
    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        out.copy_from_slice(new);
        let _ = old;
    }

    /// Bias-dependent noise current spectral density contributors at the DC operating point `volts`.
    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let _ = (volts, temperature);
        Vec::new()
    }

    /// Whether an ideal zero-series-resistance junction is running away at `volts`.
    fn runaway_junction(&self, volts: &[f64]) -> bool {
        let _ = volts;
        false
    }

    /// Optional MOSFET DC gain-sensitivity term `(drain_idx, source_idx, i_ds, beta)` for
    /// `.SENS BETA` adjoint sensitivity, where `drain_idx` and `source_idx` index `0..total_nodes()`.
    fn dc_beta_term(&self, volts: &[f64]) -> Option<(usize, usize, f64, f64)> {
        let _ = volts;
        None
    }
}

/// Adapter bridging any fixed-arity [`CompactModel<N>`] to [`CompactModelPlugin`] with an
/// explicit terminal permutation between caller pin order and the inner model's pin order.
///
/// For example, [`super::Psp103`] uses internal `[D, G, B, S]` while SPICE caller pin order is
/// `[D, G, S, B]`, so wrapping it uses `inner_from_caller = [0, 1, 3, 2]`.
#[derive(Clone, Debug)]
pub struct CompactAdapter<M, const N: usize> {
    model: M,
    name: &'static str,
    /// `inner_from_caller[inner_idx] = caller_idx`.
    inner_from_caller: [usize; N],
    /// `caller_from_inner[caller_idx] = inner_idx`.
    caller_from_inner: [usize; N],
    leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    paths: Vec<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    stores: Vec<[usize; 2]>,
}

impl<M: CompactModel<N>, const N: usize> CompactAdapter<M, N> {
    /// Wrap `model` using identity terminal order (`[0, 1, ..., N - 1]`).
    #[must_use]
    pub fn new(model: M, name: &'static str) -> Self {
        let id = std::array::from_fn(|i| i);
        Self::with_permutation(model, name, id).expect("identity is a valid permutation")
    }

    /// Wrap `model` with explicit permutation `inner_from_caller` where
    /// `inner_from_caller[inner_idx] = caller_idx`. Returns `None` if `inner_from_caller` is not
    /// a permutation of `0..N`.
    #[must_use]
    pub fn with_permutation(
        model: M,
        name: &'static str,
        inner_from_caller: [usize; N],
    ) -> Option<Self> {
        let mut seen = [false; N];
        let mut caller_from_inner = [0usize; N];
        for (inner, &caller) in inner_from_caller.iter().enumerate() {
            if caller >= N || seen[caller] {
                return None;
            }
            seen[caller] = true;
            caller_from_inner[caller] = inner;
        }
        let map_pairs = |pairs: &[[usize; 2]]| -> Vec<[usize; 2]> {
            pairs
                .iter()
                .map(|&[a, b]| [inner_from_caller[a], inner_from_caller[b]])
                .collect()
        };
        Some(Self {
            model,
            name,
            inner_from_caller,
            caller_from_inner,
            leads: Vec::new(),
            paths: map_pairs(M::PATHS),
            junctions: map_pairs(M::JUNCTIONS),
            stores: map_pairs(M::STORES),
        })
    }

    /// Attach constant isothermal series lead resistances in caller pin numbering.
    #[must_use]
    pub fn with_lead_resistances(
        mut self,
        leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    ) -> Self {
        self.leads = leads;
        self
    }

    /// Borrow the wrapped inner model.
    #[must_use]
    pub fn inner(&self) -> &M {
        &self.model
    }

    #[inline]
    fn to_inner_volts(&self, volts: &[f64]) -> Option<[f64; N]> {
        if volts.len() != N || N == 0 {
            return None;
        }
        let v_ref = volts[self.inner_from_caller[N - 1]];
        Some(std::array::from_fn(|i| {
            volts[self.inner_from_caller[i]] - v_ref
        }))
    }
}

impl<M: CompactModel<N> + Send + Sync, const N: usize> CompactModelPlugin for CompactAdapter<M, N> {
    fn model_name(&self) -> &'static str {
        self.name
    }

    fn num_terminals(&self) -> usize {
        N
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        self.leads.clone()
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(N);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        let v_in = self.to_inner_volts(volts)?;
        let load = self.model.load(&v_in)?;
        out.reset(N);
        let ref_c = self.inner_from_caller[N - 1];
        for i in 0..N {
            let r = self.inner_from_caller[i];
            out.currents[r] = load.currents[i];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let g = load.jacobian[i][j];
                out.jacobian[r * N + c] += g;
                out.jacobian[r * N + ref_c] -= g;
            }
        }
        out.is_finite().then_some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::zeros(N, self.stores.len());
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        let v_in = self.to_inner_volts(volts)?;
        let ch = self.model.stored(&v_in)?;
        let s = self.stores.len();
        out.reset(N, s);
        let ref_c = self.inner_from_caller[N - 1];
        for p in 0..s {
            out.charges[p] = ch.charges[p];
            out.grain[p] = ch.grain[p];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let g = ch.gradient[p][j];
                out.gradient[p * N + c] += g;
                out.gradient[p * N + ref_c] -= g;
            }
        }
        for i in 0..N {
            let r = self.inner_from_caller[i];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let cap = ch.capacitance[i][j];
                out.capacitance[r * N + c] += cap;
                out.capacitance[r * N + ref_c] -= cap;
            }
        }
        out.is_finite().then_some(())
    }

    fn start(&self) -> Vec<f64> {
        if N == 0 {
            return Vec::new();
        }
        let s_in = self.model.start();
        let ref_val = s_in[self.caller_from_inner[N - 1]];
        let mut out = vec![0.0; N];
        for i in 0..N {
            out[self.inner_from_caller[i]] = s_in[i] - ref_val;
        }
        out
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        if N == 0 || new.len() != N || old.len() != N || out.len() != N {
            out.copy_from_slice(new);
            return;
        }
        let Some(new_in) = self.to_inner_volts(new) else {
            out.copy_from_slice(new);
            return;
        };
        let Some(old_in) = self.to_inner_volts(old) else {
            out.copy_from_slice(new);
            return;
        };
        let lim_in = self.model.limit(new_in, &old_in);
        if lim_in == new_in {
            out.copy_from_slice(new);
            return;
        }
        let ref_val = lim_in[self.caller_from_inner[N - 1]];
        for i in 0..N {
            out[self.inner_from_caller[i]] = lim_in[i] - ref_val;
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let Some(v_in) = self.to_inner_volts(volts) else {
            return Vec::new();
        };
        self.model
            .noise_sources(&v_in, temperature)
            .into_iter()
            .map(|ns| {
                PluginNoiseSource::white(
                    ns.label,
                    [
                        self.inner_from_caller[ns.terminals[0]],
                        self.inner_from_caller[ns.terminals[1]],
                    ],
                    ns.white_psd_a2_per_hz,
                    ns.flicker_current_a,
                )
            })
            .collect()
    }

    fn runaway_junction(&self, volts: &[f64]) -> bool {
        self.to_inner_volts(volts)
            .is_some_and(|v_in| self.model.runaway_junction(&v_in))
    }
}
