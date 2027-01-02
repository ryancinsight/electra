//! Immutable compiled Verilog-A virtual machine (`VaCompiledModule` + `VaInstance`).
//!
//! - [`VaCompiledModule`] wraps [`VaModuleIr`] and instantiates [`VaInstance`] after validating
//!   `from`/`exclude` parameter bounds and executing `init_insts` once.
//! - [`VaInstance`] is `Send + Sync` with zero interior mutability.
//! - Bias evaluation dispatches to monomorphized stack-allocated [`Dual<K>`] kernels for
//!   `K ∈ {2, 3, 4, 5, 6, 8, 12, 16}` plus a contiguous flat-slab fallback for `M > 16`,
//!   returning `None` on any domain error (`NaN`/`Inf`) so Newton can step-halve cleanly.
//! - Noise evaluation uses a dedicated scalar `f64` fast path (`IsNoiseEval = true`), scaling
//!   voltage noise on flow branches by `1 / (r_ref * r_ref)`.

use std::collections::HashMap;
use std::sync::Arc;

use crate::ast::ParamType;
use crate::dual::{DEFAULT_LIMEXP_THRESHOLD, Dual, slopes};
use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::ir::{
    BiasClass, BinaryIntOp, BinaryRealOp, BranchId, CmpOp, DEFAULT_FLOW_R_REF, LimitKind, NoiseId,
    Op, ParamValue, UnaryIntOp, UnaryRealOp, VaModuleIr, ValueId,
};
use crate::parser::{parse_str, parse_with_includes};
use crate::preproc::{IncludeResolver, PreprocOptions};
use crate::sema::{lower_source_file, validate_param_bounds};
use crate::span::Span;

/// Exact 2019 SI Boltzmann constant `k_B` (`J/K`).
pub const K_B: f64 = 1.380_649e-23;

/// Exact 2019 SI elementary charge `q` (`C`).
pub const Q_E: f64 = 1.602_176_634e-19;

/// Default room temperature (`300.15 K` = `27 °C`).
pub const DEFAULT_TEMPERATURE_K: f64 = 300.15;

/// Result of evaluating a [`VaInstance`] at node voltages `volts`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VaEvalResult {
    /// Resistive currents entering each model node `0..M` (`A`), satisfying KCL `sum == 0`.
    pub currents: Vec<f64>,
    /// Row-major `M × M` conductance Jacobian `dI_r / dV_c` (`S`).
    pub conductance: Vec<f64>,
    /// Conserved nodal charges on each model node `0..M` (`C`), satisfying `sum == 0`.
    pub charges: Vec<f64>,
    /// Row-major `M × M` capacitance Jacobian `dQ_r / dV_c` (`F`).
    pub capacitance: Vec<f64>,
}

impl VaEvalResult {
    /// Resize and zero-fill buffers for `nodes` model nodes (reusing existing capacity).
    pub fn reset(&mut self, nodes: usize) {
        self.try_reset(nodes)
            .expect("unrepresentable evaluation buffer size");
    }

    fn try_reset(&mut self, nodes: usize) -> Option<()> {
        let square = nodes.checked_mul(nodes)?;
        workspace::reset(&mut self.currents, nodes, 0.)?;
        workspace::reset(&mut self.conductance, square, 0.)?;
        workspace::reset(&mut self.charges, nodes, 0.)?;
        workspace::reset(&mut self.capacitance, square, 0.)
    }

    /// True if all currents, charges, and Jacobian entries are finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.currents
            .iter()
            .chain(&self.conductance)
            .chain(&self.charges)
            .chain(&self.capacitance)
            .all(|v| v.is_finite())
    }
}

/// Evaluated bias-dependent noise contributor from a [`VaInstance`].
#[derive(Clone, Debug, PartialEq)]
pub struct VaNoiseSample {
    /// Noise declaration identifier.
    pub id: NoiseId,
    /// Contributor label suffix (e.g., `"shot"`, `"ch_th"`, `"flicker"`).
    pub label: String,
    /// Node pair `[a, b]` across which the equivalent noise current is injected.
    pub terminals: [usize; 2],
    /// White current noise PSD `S_I` (`A²/Hz`), finite and `>= 0`.
    pub white_psd: f64,
    /// Model-internal flicker noise PSD at 1 Hz (`A²/Hz`), finite and `>= 0`.
    pub flicker_psd_1hz: f64,
    /// Flicker frequency exponent `EF` (`S(f) = flicker_psd_1hz / f^EF`).
    pub flicker_exp: f64,
}

#[derive(Clone, Copy, Debug)]
struct ResolvedLimitHook {
    kind: LimitKind,
    pos: usize,
    neg: usize,
    arg1: f64,
    arg2: f64,
}

/// Compiled, immutable Verilog-A module ready to instantiate at arbitrary temperatures and
/// parameter overrides.
#[derive(Clone, Debug)]
pub struct VaCompiledModule {
    ir: Arc<VaModuleIr>,
}

mod compile;
mod workspace;

/// Immutable, thread-safe (`Send + Sync`, zero interior mutability) instantiated Verilog-A model
/// with precomputed parameter/geometry/temperature constants.
#[derive(Clone, Debug)]
pub struct VaInstance {
    ir: Arc<VaModuleIr>,
    temperature_k: f64,
    mfactor: f64,
    param_reals: Vec<f64>,
    param_ints: Vec<i64>,
    param_given: Vec<bool>,
    init_reals: Vec<f64>,
    init_ints: Vec<i64>,
    init_bools: Vec<bool>,
    init_local_reals: Vec<f64>,
    init_local_ints: Vec<i64>,
    init_local_bools: Vec<bool>,
    branch_r_ref: Vec<f64>,
    resolved_limits: Vec<ResolvedLimitHook>,
}

impl VaInstance {
    /// Access the underlying compiled [`VaModuleIr`].
    #[must_use]
    pub fn ir(&self) -> &VaModuleIr {
        &self.ir
    }

    /// Instantiated ambient temperature (`K`).
    #[must_use]
    pub fn temperature_k(&self) -> f64 {
        self.temperature_k
    }

    /// Instantiated `$mfactor` multiplicity.
    #[must_use]
    pub fn mfactor(&self) -> f64 {
        self.mfactor
    }

    /// Number of external caller terminals.
    #[must_use]
    pub fn num_terminals(&self) -> usize {
        self.ir.num_terminals()
    }

    /// Total number of model nodes (external + internal + optional ground).
    #[must_use]
    pub fn total_nodes(&self) -> usize {
        self.ir.total_nodes()
    }

    /// Resolved flow-node scaling resistance `r_ref` (`Ω`) for `branch`.
    #[must_use]
    pub fn branch_r_ref(&self, branch: BranchId) -> f64 {
        self.branch_r_ref[branch.0 as usize]
    }

    /// Evaluate resistive currents, conductance Jacobian, conserved charges, and capacitance
    /// Jacobian at `volts` (`volts.len() == total_nodes()`), returning `None` on any domain error.
    #[must_use]
    pub fn eval(&self, volts: &[f64]) -> Option<VaEvalResult> {
        let mut out = VaEvalResult::default();
        self.eval_into(volts, &mut out)?;
        Some(out)
    }

    /// Allocation-reusing variant of [`Self::eval`]. Failure clears all four output lengths.
    #[must_use]
    pub fn eval_into(&self, volts: &[f64], out: &mut VaEvalResult) -> Option<()> {
        let result = self.evaluate(volts, out);
        if result.is_none() {
            out.currents.clear();
            out.charges.clear();
            out.conductance.clear();
            out.capacitance.clear();
        }
        result
    }
    fn evaluate(&self, volts: &[f64], out: &mut VaEvalResult) -> Option<()> {
        use workspace::*;
        let m = self.ir.total_nodes();
        if volts.len() != m || !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        out.try_reset(m)?;
        if m == 0 {
            return Some(());
        }
        match m {
            1..=2 => reuse(&TWO, |w| self.eval_fixed(volts, out, w)),
            3 => reuse(&THREE, |w| self.eval_fixed(volts, out, w)),
            4 => reuse(&FOUR, |w| self.eval_fixed(volts, out, w)),
            5 => reuse(&FIVE, |w| self.eval_fixed(volts, out, w)),
            6 => reuse(&SIX, |w| self.eval_fixed(volts, out, w)),
            7..=8 => reuse(&EIGHT, |w| self.eval_fixed(volts, out, w)),
            9..=12 => reuse(&TWELVE, |w| self.eval_fixed(volts, out, w)),
            13..=16 => reuse(&SIXTEEN, |w| self.eval_fixed(volts, out, w)),
            _ => reuse(&DYNAMIC, |w| self.eval_dynamic(volts, out, w)),
        }
    }

    /// Evaluate noise contributors using the scalar `f64` fast path at the instance's temperature.
    #[must_use]
    pub fn eval_noise(&self, volts: &[f64]) -> Option<Vec<VaNoiseSample>> {
        self.eval_noise_with_init(
            volts,
            self.temperature_k,
            &self.init_reals,
            &self.init_ints,
            &self.init_bools,
            &self.init_local_reals,
            &self.init_local_ints,
            &self.init_local_bools,
            &self.branch_r_ref,
        )
    }

    /// Evaluate noise contributors at an explicit `temperature_k` (K), re-running `init_insts`
    /// only if `temperature_k` differs from [`Self::temperature_k`].
    #[must_use]
    pub fn eval_noise_at_temp(
        &self,
        volts: &[f64],
        temperature_k: f64,
    ) -> Option<Vec<VaNoiseSample>> {
        if !(temperature_k.is_finite() && temperature_k > 0.0) {
            return None;
        }
        if temperature_k == self.temperature_k {
            return self.eval_noise(volts);
        }
        let init = run_init_insts(
            &self.ir,
            temperature_k,
            self.mfactor,
            &self.param_reals,
            &self.param_ints,
            &self.param_given,
        )
        .ok()?;
        // Reuse `self.branch_r_ref` so flow-node scaling (`u_f = r_ref * I_br` and `S_V / r_ref^2`)
        // stays consistent with the DC operating point `volts` and MNA Jacobian.
        self.eval_noise_with_init(
            volts,
            temperature_k,
            &init.reals,
            &init.ints,
            &init.bools,
            &init.local_reals,
            &init.local_ints,
            &init.local_bools,
            &self.branch_r_ref,
        )
    }

    /// Apply SPICE-compatible `$limit(...)` voltage limiting between trial `new` and previous
    /// iterate `old` into `out`, preserving `out == new` bit-for-bit whenever no limiter fires
    /// and never modifying the reference node `total_nodes() - 1`.
    pub fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        if new.len() != out.len() {
            return;
        }
        out.copy_from_slice(new);
        let m = self.ir.total_nodes();
        if m == 0 || self.resolved_limits.is_empty() || new.len() != m || old.len() != m {
            return;
        }
        let ref_node = m - 1;
        for h in &self.resolved_limits {
            let v_new = out[h.pos] - out[h.neg];
            let v_old = old[h.pos] - old[h.neg];
            let v_lim = match h.kind {
                LimitKind::PnjLim => pnjlim(v_new, v_old, h.arg1, h.arg2),
                LimitKind::FetLim => fetlim(v_new, v_old, h.arg1),
                LimitKind::LimVds => limvds(v_new, v_old),
            };
            if v_lim.is_finite() && v_lim != v_new {
                if h.pos != ref_node {
                    out[h.pos] = out[h.neg] + v_lim;
                } else if h.neg != ref_node {
                    out[h.neg] = out[h.pos] - v_lim;
                }
            }
        }
    }
}

mod derivatives;
mod fixed;
mod initialization;
mod integer;
mod limit;
mod noise;
mod real;
mod slab;
use derivatives::{eval_binary_slab, eval_unary_slab};
use initialization::run_init_insts;
use integer::{binary_integer, compare_integer, compare_real, real_to_int, unary_integer};
use limit::{fetlim, limvds, pnjlim};
use real::{binary_real, eval_binary_dual, eval_unary_dual, unary_real};
