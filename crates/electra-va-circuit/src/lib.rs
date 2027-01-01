//! Bridge from compiled `electra-va` Verilog-A modules to Electra's [`CompactModelPlugin`]
//! solver contract (`#433`).
//!
//! [`VaCompactPlugin`] wraps an immutable, thread-safe [`VaInstance`] and exposes it directly
//! to DC operating point, DC sweep, AC small-signal, TR-BDF2 transient, Shooting-Newton PSS,
//! Harmonic Balance, `.TF`/`.SENS`/`.PZ`/`.DISTO`, and adjoint `.NOISE` via
//! [`electra_circuit::nonlinear::NonlinearCircuit::compact_model`].

mod evaluation;
use std::collections::HashSet;
use std::sync::Arc;
use std::sync::{Mutex, OnceLock};

use electra_va::{ParamValue, VaCompiledModule, VaError, VaInstance};

use electra_circuit::semiconductor::{
    CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
    ThermodynamicTemperature,
};

/// Process-global deduplicated interning pool for `&'static str` model, internal-node, and noise
/// contributor labels required by [`CompactModelPlugin`].
fn intern_label(s: &str) -> &'static str {
    static POOL: OnceLock<Mutex<HashSet<&'static str>>> = OnceLock::new();
    let pool = POOL.get_or_init(|| Mutex::new(HashSet::new()));
    let mut guard = pool
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(&existing) = guard.get(s) {
        return existing;
    }
    let leaked: &'static str = Box::leak(s.to_owned().into_boxed_str());
    guard.insert(leaked);
    leaked
}

/// Pure-Rust [`CompactModelPlugin`] adapter wrapping a compiled and instantiated Verilog-A
/// [`VaInstance`].
///
/// All static metadata (model name, internal node suffixes, noise labels, DC conduction paths,
/// blocking junctions, and star charge-store pairs) is materialized once at construction so the
/// Newton / transient / HB hot loops remain lock-free and allocation-minimal.
#[derive(Clone, Debug)]
pub struct VaCompactPlugin {
    instance: Arc<VaInstance>,
    model_name: &'static str,
    internal_node_names: Vec<&'static str>,
    noise_labels: Vec<&'static str>,
    stores: Vec<[usize; 2]>,
}

impl VaCompactPlugin {
    /// Wrap an already-instantiated [`VaInstance`] as a [`CompactModelPlugin`].
    #[must_use]
    pub fn new(instance: VaInstance) -> Self {
        let ir = instance.ir();
        let model_name = intern_label(&ir.name);
        let internal_node_names: Vec<&'static str> = ir
            .internal_nodes
            .iter()
            .map(|n| intern_label(&n.name))
            .collect();
        let noise_labels: Vec<&'static str> = ir
            .noise_decls
            .iter()
            .map(|d| intern_label(&d.label))
            .collect();
        let stores = if ir.has_reactive {
            DynCompactCharge::star_stores(ir.total_nodes())
        } else {
            Vec::new()
        };
        Self {
            instance: Arc::new(instance),
            model_name,
            internal_node_names,
            noise_labels,
            stores,
        }
    }

    /// Compile a Verilog-A source string and instantiate it at `temperature` with parameter
    /// `overrides`.
    pub fn from_source(
        source: &str,
        temperature: ThermodynamicTemperature,
        overrides: &[(&str, ParamValue)],
    ) -> Result<Self, VaError> {
        let compiled = VaCompiledModule::compile_str(source)?;
        Self::from_compiled(&compiled, temperature, overrides)
    }

    /// Instantiate a previously compiled [`VaCompiledModule`] at `temperature` with parameter
    /// `overrides`.
    pub fn from_compiled(
        compiled: &VaCompiledModule,
        temperature: ThermodynamicTemperature,
        overrides: &[(&str, ParamValue)],
    ) -> Result<Self, VaError> {
        let instance = compiled.instantiate(temperature.into_base(), overrides)?;
        Ok(Self::new(instance))
    }

    /// Access the underlying immutable [`VaInstance`].
    #[must_use]
    pub fn instance(&self) -> &VaInstance {
        &self.instance
    }
}

impl CompactModelPlugin for VaCompactPlugin {
    fn model_name(&self) -> &'static str {
        self.model_name
    }

    fn num_terminals(&self) -> usize {
        self.instance.num_terminals()
    }

    fn internal_nodes(&self) -> &[&'static str] {
        &self.internal_node_names
    }

    fn uses_ground_reference(&self) -> bool {
        self.instance.ir().uses_ground_reference
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.instance.ir().paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.instance.ir().junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::default();
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        let m = self.total_nodes();
        out.currents.clear();
        out.jacobian.clear();
        evaluation::evaluate(&self.instance, volts, |res| {
            out.currents.extend_from_slice(&res.currents);
            out.jacobian.extend_from_slice(&res.conductance);
            out.is_valid(m).then_some(())
        })
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        let m = self.total_nodes();
        out.reset(0, 0);
        if self.stores.is_empty() {
            if volts.len() != m || !volts.iter().all(|v| v.is_finite()) {
                return None;
            }
            out.reset(m, 0);
            return Some(());
        }
        evaluation::evaluate(&self.instance, volts, |res| {
            let n_stores = self.stores.len();
            out.fill_from_terminal_charges(
                m,
                volts,
                &res.charges[..n_stores],
                &res.capacitance[..n_stores * m],
            );
            if !out.is_valid(m, n_stores) {
                out.reset(0, 0);
                return None;
            }
            Some(())
        })
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        self.instance.limit(new, old, out);
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        // The published vector-only API cannot express failure. All solver
        // paths call the checked method below.
        self.try_noise_sources(volts, temperature)
            .unwrap_or_default()
    }

    fn try_noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Option<Vec<PluginNoiseSource>> {
        let samples = self
            .instance
            .eval_noise_at_temp(volts, temperature.into_base())?;
        Some(
            samples
                .into_iter()
                .map(|s| PluginNoiseSource {
                    label: self.noise_labels[s.id.0 as usize],
                    terminals: s.terminals,
                    white_psd_a2_per_hz: s.white_psd,
                    flicker_current_a: 0.0,
                    flicker_psd_1hz: s.flicker_psd_1hz,
                    flicker_exp: s.flicker_exp,
                })
                .collect(),
        )
    }
}
