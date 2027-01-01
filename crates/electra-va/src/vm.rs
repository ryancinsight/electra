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
use crate::dual::{DEFAULT_LIMEXP_THRESHOLD, Dual};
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
        self.currents.clear();
        self.currents.resize(nodes, 0.0);
        self.conductance.clear();
        self.conductance.resize(nodes * nodes, 0.0);
        self.charges.clear();
        self.charges.resize(nodes, 0.0);
        self.capacitance.clear();
        self.capacitance.resize(nodes * nodes, 0.0);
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

impl VaCompiledModule {
    /// Parse, semantically analyze, and compile the first `module` in `source`.
    pub fn compile_str(source: &str) -> Result<Self> {
        Self::compile_module_str(source, None)
    }

    /// Parse, semantically analyze, and compile an optionally named `module` in `source`.
    pub fn compile_module_str(source: &str, module_name: Option<&str>) -> Result<Self> {
        let ast = parse_str(source)?;
        let ir = lower_source_file(&ast, module_name)?;
        Ok(Self { ir: Arc::new(ir) })
    }

    /// Preprocess with `resolver`, parse, and compile the first (or named) `module` in `source`.
    pub fn compile_with_includes(
        source: &str,
        resolver: &dyn IncludeResolver,
        options: &PreprocOptions,
        module_name: Option<&str>,
    ) -> Result<Self> {
        let ast = parse_with_includes(source, resolver, options)?;
        let ir = lower_source_file(&ast, module_name)?;
        Ok(Self { ir: Arc::new(ir) })
    }

    /// Wrap an already-lowered [`VaModuleIr`].
    #[must_use]
    pub fn from_ir(ir: VaModuleIr) -> Self {
        Self { ir: Arc::new(ir) }
    }

    /// Access the underlying immutable [`VaModuleIr`].
    #[must_use]
    pub fn ir(&self) -> &VaModuleIr {
        &self.ir
    }

    /// Instantiate with default parameters at `temperature_k` (K) and `$mfactor = 1.0`.
    pub fn instantiate_default(&self, temperature_k: f64) -> Result<VaInstance> {
        self.instantiate_with_mfactor(temperature_k, 1.0, &[])
    }

    /// Instantiate at `temperature_k` (K) with parameter `overrides` (`$mfactor = 1.0`).
    pub fn instantiate(
        &self,
        temperature_k: f64,
        overrides: &[(&str, ParamValue)],
    ) -> Result<VaInstance> {
        self.instantiate_with_mfactor(temperature_k, 1.0, overrides)
    }

    /// Instantiate at `temperature_k` (K), explicit multiplicity `mfactor`, and `overrides`.
    pub fn instantiate_with_mfactor(
        &self,
        temperature_k: f64,
        mfactor: f64,
        overrides: &[(&str, ParamValue)],
    ) -> Result<VaInstance> {
        if !(temperature_k.is_finite() && temperature_k > 0.0) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                Span::default(),
                format!("temperature must be finite and positive (K), got {temperature_k}"),
            ));
        }
        if !(mfactor.is_finite() && mfactor > 0.0) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                Span::default(),
                format!("$mfactor must be finite and positive, got {mfactor}"),
            ));
        }

        let ir = &self.ir;
        let mut name_to_idx: HashMap<&str, usize> =
            HashMap::with_capacity(ir.params.len() + ir.aliases.len());
        for (idx, p) in ir.params.iter().enumerate() {
            name_to_idx.insert(p.name.as_str(), idx);
        }
        for a in &ir.aliases {
            name_to_idx.insert(a.alias.as_str(), a.target.0 as usize);
        }

        let mut param_reals = vec![0.0; ir.params.len()];
        let mut param_ints = vec![0i64; ir.params.len()];
        let mut param_given = vec![false; ir.params.len()];
        for (idx, p) in ir.params.iter().enumerate() {
            match &p.default {
                ParamValue::Real(v) => param_reals[idx] = *v,
                ParamValue::Int(v) => param_ints[idx] = *v,
                ParamValue::Str(_) => {}
            }
        }

        for (raw_name, val) in overrides {
            let Some(&idx) = name_to_idx.get(*raw_name) else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    Span::default(),
                    format!(
                        "unknown parameter override `{raw_name}` for module `{}`",
                        ir.name
                    ),
                ));
            };
            let decl = &ir.params[idx];
            if decl.is_local {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    decl.span,
                    format!("cannot override `localparam` `{}`", decl.name),
                ));
            }
            match (decl.ty, val) {
                (ParamType::Real, ParamValue::Real(v)) => {
                    validate_param_bounds(&decl.name, *v, &decl.bounds, decl.span)?;
                    param_reals[idx] = *v;
                }
                (ParamType::Real, ParamValue::Int(v)) => {
                    let fv = *v as f64;
                    validate_param_bounds(&decl.name, fv, &decl.bounds, decl.span)?;
                    param_reals[idx] = fv;
                }
                (ParamType::Integer, ParamValue::Int(v)) => {
                    validate_param_bounds(&decl.name, *v as f64, &decl.bounds, decl.span)?;
                    param_ints[idx] = *v;
                }
                (ParamType::Integer, ParamValue::Real(v)) if v.is_finite() && v.fract() == 0.0 => {
                    validate_param_bounds(&decl.name, *v, &decl.bounds, decl.span)?;
                    param_ints[idx] = *v as i64;
                }
                (ParamType::String, ParamValue::Str(_)) => {}
                _ => {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        decl.span,
                        format!(
                            "type mismatch for parameter `{}` (expected {:?})",
                            decl.name, decl.ty
                        ),
                    ));
                }
            }
            param_given[idx] = true;
        }

        let init_state = run_init_insts(
            ir,
            temperature_k,
            mfactor,
            &param_reals,
            &param_ints,
            &param_given,
        )?;

        let mut branch_r_ref = Vec::with_capacity(ir.branches.len());
        for br in &ir.branches {
            let r = match br.r_ref_init {
                Some(vid) => {
                    let meta = ir.values[vid.0 as usize];
                    if meta.bias == BiasClass::Init {
                        let v = init_state.reals[meta.bank_index as usize];
                        if v.is_finite() && v > 0.0 {
                            v
                        } else {
                            DEFAULT_FLOW_R_REF
                        }
                    } else {
                        br.r_ref
                    }
                }
                None => br.r_ref,
            };
            let r_final = if r.is_finite() && r > 0.0 {
                r
            } else {
                DEFAULT_FLOW_R_REF
            };
            branch_r_ref.push(r_final);
        }

        let mut resolved_limits = Vec::with_capacity(ir.limit_hooks.len());
        for hook in &ir.limit_hooks {
            let arg1 = hook
                .arg1_init
                .map(|vid| init_state.reals[ir.values[vid.0 as usize].bank_index as usize])
                .filter(|v| {
                    v.is_finite()
                        && match hook.kind {
                            LimitKind::PnjLim => *v > 0.0,
                            LimitKind::FetLim | LimitKind::LimVds => true,
                        }
                })
                .unwrap_or(hook.arg1_fallback);
            let arg2 = hook
                .arg2_init
                .map(|vid| init_state.reals[ir.values[vid.0 as usize].bank_index as usize])
                .filter(|v| v.is_finite())
                .unwrap_or(hook.arg2_fallback);
            resolved_limits.push(ResolvedLimitHook {
                kind: hook.kind,
                pos: hook.pos.0 as usize,
                neg: hook.neg.0 as usize,
                arg1,
                arg2,
            });
        }

        Ok(VaInstance {
            ir: Arc::clone(&self.ir),
            temperature_k,
            mfactor,
            param_reals,
            param_ints,
            param_given,
            init_reals: init_state.reals,
            init_ints: init_state.ints,
            init_bools: init_state.bools,
            init_local_reals: init_state.local_reals,
            init_local_ints: init_state.local_ints,
            init_local_bools: init_state.local_bools,
            branch_r_ref,
            resolved_limits,
        })
    }
}

struct InitState {
    reals: Vec<f64>,
    ints: Vec<i64>,
    bools: Vec<bool>,
    local_reals: Vec<f64>,
    local_ints: Vec<i64>,
    local_bools: Vec<bool>,
}

fn run_init_insts(
    ir: &VaModuleIr,
    temperature_k: f64,
    mfactor: f64,
    param_reals: &[f64],
    param_ints: &[i64],
    param_given: &[bool],
) -> Result<InitState> {
    let mut reals = vec![0.0; ir.init_bank_counts[0]];
    let mut ints = vec![0i64; ir.init_bank_counts[1]];
    let mut bools = vec![false; ir.init_bank_counts[2]];
    let mut local_reals = vec![0.0; ir.local_bank_counts[0]];
    let mut local_ints = vec![0i64; ir.local_bank_counts[1]];
    let mut local_bools = vec![false; ir.local_bank_counts[2]];

    let read_r = |id: ValueId, reals: &[f64]| -> f64 {
        let meta = ir.values[id.0 as usize];
        reals[meta.bank_index as usize]
    };
    let read_i = |id: ValueId, ints: &[i64]| -> i64 {
        let meta = ir.values[id.0 as usize];
        ints[meta.bank_index as usize]
    };
    let read_b = |id: ValueId, bools: &[bool]| -> bool {
        let meta = ir.values[id.0 as usize];
        bools[meta.bank_index as usize]
    };

    for inst in &ir.init_insts {
        let fail = |msg: &str| Diagnostic::new(DiagnosticKind::Semantic, inst.span, msg);
        match inst.op {
            Op::ConstReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ConstInt(v) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ConstBool(v) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::ParamReal(pid) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = param_reals[pid.0 as usize];
            }
            Op::ParamInt(pid) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = param_ints[pid.0 as usize];
            }
            Op::ParamGiven(pid) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = param_given[pid.0 as usize];
            }
            Op::Temperature => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = temperature_k;
            }
            Op::Vt => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = K_B * temperature_k / Q_E;
            }
            Op::VtAt(t) => {
                let dst = inst.dst.expect("dst");
                let tv = read_r(t, &reals);
                let v = K_B * tv / Q_E;
                if !v.is_finite() {
                    return Err(fail("non-finite `$vt(T)` during module initialization"));
                }
                reals[ir.values[dst.0 as usize].bank_index as usize] = v;
            }
            Op::Mfactor => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = mfactor;
            }
            Op::LoadLocal(lid) => {
                let dst = inst.dst.expect("dst");
                let lm = &ir.locals[lid.0 as usize];
                let dm = ir.values[dst.0 as usize];
                match lm.ty {
                    crate::ir::ValueType::Real => {
                        reals[dm.bank_index as usize] = local_reals[lm.bank_index as usize];
                    }
                    crate::ir::ValueType::Int => {
                        ints[dm.bank_index as usize] = local_ints[lm.bank_index as usize];
                    }
                    crate::ir::ValueType::Bool => {
                        bools[dm.bank_index as usize] = local_bools[lm.bank_index as usize];
                    }
                }
            }
            Op::StoreLocal { local, value } => {
                let lm = &ir.locals[local.0 as usize];
                match lm.ty {
                    crate::ir::ValueType::Real => {
                        local_reals[lm.bank_index as usize] = read_r(value, &reals);
                    }
                    crate::ir::ValueType::Int => {
                        local_ints[lm.bank_index as usize] = read_i(value, &ints);
                    }
                    crate::ir::ValueType::Bool => {
                        local_bools[lm.bank_index as usize] = read_b(value, &bools);
                    }
                }
            }
            Op::IntToReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] = read_i(v, &ints) as f64;
            }
            Op::RealToInt(v) => {
                let dst = inst.dst.expect("dst");
                let r = read_r(v, &reals);
                if !r.is_finite() {
                    return Err(fail("non-finite real-to-int conversion during init"));
                }
                ints[ir.values[dst.0 as usize].bank_index as usize] = r as i64;
            }
            Op::ToBool(v) => {
                let dst = inst.dst.expect("dst");
                let vm = ir.values[v.0 as usize];
                let b = match vm.ty {
                    crate::ir::ValueType::Real => reals[vm.bank_index as usize] != 0.0,
                    crate::ir::ValueType::Int => ints[vm.bank_index as usize] != 0,
                    crate::ir::ValueType::Bool => bools[vm.bank_index as usize],
                };
                bools[ir.values[dst.0 as usize].bank_index as usize] = b;
            }
            Op::BoolToInt(v) => {
                let dst = inst.dst.expect("dst");
                ints[ir.values[dst.0 as usize].bank_index as usize] = i64::from(read_b(v, &bools));
            }
            Op::BoolToReal(v) => {
                let dst = inst.dst.expect("dst");
                reals[ir.values[dst.0 as usize].bank_index as usize] =
                    f64::from(u8::from(read_b(v, &bools)));
            }
            Op::UnaryReal(uop, a) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let out = eval_unary_f64(uop, x)
                    .ok_or_else(|| fail("domain error in init real unary expression"))?;
                reals[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::BinaryReal(bop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let y = read_r(b, &reals);
                let out = eval_binary_f64(bop, x, y)
                    .ok_or_else(|| fail("domain error in init real binary expression"))?;
                reals[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::UnaryInt(uop, a) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let out = eval_unary_i64(uop, x);
                ints[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::BinaryInt(bop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let y = read_i(b, &ints);
                let out = eval_binary_i64(bop, x, y)
                    .ok_or_else(|| fail("integer division/modulo by zero during init"))?;
                ints[ir.values[dst.0 as usize].bank_index as usize] = out;
            }
            Op::CmpReal(cop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_r(a, &reals);
                let y = read_r(b, &reals);
                bools[ir.values[dst.0 as usize].bank_index as usize] = eval_cmp_f64(cop, x, y);
            }
            Op::CmpInt(cop, a, b) => {
                let dst = inst.dst.expect("dst");
                let x = read_i(a, &ints);
                let y = read_i(b, &ints);
                bools[ir.values[dst.0 as usize].bank_index as usize] = eval_cmp_i64(cop, x, y);
            }
            Op::BoolNot(a) => {
                let dst = inst.dst.expect("dst");
                bools[ir.values[dst.0 as usize].bank_index as usize] = !read_b(a, &bools);
            }
            _ => {
                return Err(fail("unsupported bias-dependent operation in init_insts"));
            }
        }
    }

    Ok(InitState {
        reals,
        ints,
        bools,
        local_reals,
        local_ints,
        local_bools,
    })
}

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

    /// Allocation-reusing variant of [`Self::eval`].
    #[must_use]
    pub fn eval_into(&self, volts: &[f64], out: &mut VaEvalResult) -> Option<()> {
        let m = self.ir.total_nodes();
        if volts.len() != m || !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        out.reset(m);
        if m == 0 {
            return Some(());
        }
        match m {
            1..=2 => self.eval_fixed::<2>(volts, out),
            3 => self.eval_fixed::<3>(volts, out),
            4 => self.eval_fixed::<4>(volts, out),
            5 => self.eval_fixed::<5>(volts, out),
            6 => self.eval_fixed::<6>(volts, out),
            7..=8 => self.eval_fixed::<8>(volts, out),
            9..=12 => self.eval_fixed::<12>(volts, out),
            13..=16 => self.eval_fixed::<16>(volts, out),
            _ => self.eval_dynamic(volts, out),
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
        if (temperature_k - self.temperature_k).abs() <= 1e-12 * self.temperature_k.max(1.0) {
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

    fn eval_fixed<const K: usize>(&self, volts: &[f64], out: &mut VaEvalResult) -> Option<()> {
        let ir = &self.ir;
        let m = ir.total_nodes();
        debug_assert!(m <= K);

        let mut node_v = [Dual::<K>::ZERO; K];
        for i in 0..m {
            node_v[i] = Dual::<K>::var(volts[i], i);
        }
        let mut node_i = [Dual::<K>::ZERO; K];
        let mut node_q = [Dual::<K>::ZERO; K];

        // Stamp flow-branch incidence (`I_br = u_f / r_ref` between [pos, neg], and `-V(pos, neg) / r_ref`
        // into [flow, gnd]) once per flow branch.
        if let Some(gnd) = ir.ground_node() {
            let g = gnd.0 as usize;
            for br in &ir.branches {
                if let Some(f_id) = br.flow_node {
                    let f = f_id.0 as usize;
                    let p = br.pos.0 as usize;
                    let n = br.neg.0 as usize;
                    let inv_r = self.branch_r_ref[br.id.0 as usize].recip();
                    let i_br = (node_v[f] - node_v[g]).scale(inv_r);
                    node_i[p] = node_i[p] + i_br;
                    node_i[n] = node_i[n] - i_br;
                    let neg_v_scaled = (node_v[n] - node_v[p]).scale(inv_r);
                    node_i[f] = node_i[f] + neg_v_scaled;
                    node_i[g] = node_i[g] - neg_v_scaled;
                }
            }
        }

        let mut eval_reals = vec![Dual::<K>::ZERO; ir.eval_bank_counts[0]];
        let mut eval_ints = vec![0i64; ir.eval_bank_counts[1]];
        let mut eval_bools = vec![false; ir.eval_bank_counts[2]];
        let mut local_reals: Vec<Dual<K>> = self
            .init_local_reals
            .iter()
            .copied()
            .map(Dual::<K>::constant)
            .collect();
        let mut local_ints = self.init_local_ints.clone();
        let mut local_bools = self.init_local_bools.clone();
        let mut loop_stack: Vec<u32> = Vec::new();

        let read_r = |id: ValueId, eval_reals: &[Dual<K>]| -> Dual<K> {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => Dual::<K>::constant(self.init_reals[meta.bank_index as usize]),
                BiasClass::Bias => eval_reals[meta.bank_index as usize],
            }
        };
        let read_i = |id: ValueId, eval_ints: &[i64]| -> i64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_ints[meta.bank_index as usize],
                BiasClass::Bias => eval_ints[meta.bank_index as usize],
            }
        };
        let read_b = |id: ValueId, eval_bools: &[bool]| -> bool {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_bools[meta.bank_index as usize],
                BiasClass::Bias => eval_bools[meta.bank_index as usize],
            }
        };

        let insts = &ir.eval_insts;
        let mut pc = 0usize;
        while pc < insts.len() {
            let inst = &insts[pc];
            pc += 1;
            match inst.op {
                Op::ConstReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(v);
                }
                Op::ConstInt(v) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = v;
                }
                Op::ConstBool(v) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = v;
                }
                Op::ParamReal(pid) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.param_reals[pid.0 as usize]);
                }
                Op::ParamInt(pid) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        self.param_ints[pid.0 as usize];
                }
                Op::ParamGiven(pid) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        self.param_given[pid.0 as usize];
                }
                Op::Temperature => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.temperature_k);
                }
                Op::Vt => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(K_B * self.temperature_k / Q_E);
                }
                Op::VtAt(t) => {
                    let dst = inst.dst?;
                    let tv = read_r(t, &eval_reals);
                    let res = tv.scale(K_B / Q_E).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::Mfactor => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(self.mfactor);
                }
                Op::Abstime => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = Dual::<K>::ZERO;
                }
                Op::IsNoiseEval => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = false;
                }
                Op::NodeDiff { pos, neg } => {
                    let dst = inst.dst?;
                    let diff = (node_v[pos.0 as usize] - node_v[neg.0 as usize]).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = diff;
                }
                Op::BranchFlow(br_id) => {
                    let dst = inst.dst?;
                    let br = &ir.branches[br_id.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[br_id.0 as usize].recip();
                    let flow = (node_v[f] - node_v[g]).scale(inv_r).checked()?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = flow;
                }
                Op::LoadLocal(lid) => {
                    let dst = inst.dst?;
                    let lm = &ir.locals[lid.0 as usize];
                    let dm = ir.values[dst.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            eval_reals[dm.bank_index as usize] =
                                local_reals[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Int => {
                            eval_ints[dm.bank_index as usize] = local_ints[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Bool => {
                            eval_bools[dm.bank_index as usize] =
                                local_bools[lm.bank_index as usize];
                        }
                    }
                }
                Op::StoreLocal { local, value } => {
                    let lm = &ir.locals[local.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            local_reals[lm.bank_index as usize] = read_r(value, &eval_reals);
                        }
                        crate::ir::ValueType::Int => {
                            local_ints[lm.bank_index as usize] = read_i(value, &eval_ints);
                        }
                        crate::ir::ValueType::Bool => {
                            local_bools[lm.bank_index as usize] = read_b(value, &eval_bools);
                        }
                    }
                }
                Op::IntToReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(read_i(v, &eval_ints) as f64);
                }
                Op::RealToInt(v) => {
                    let dst = inst.dst?;
                    let r = read_r(v, &eval_reals).v;
                    if !r.is_finite() {
                        return None;
                    }
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = r as i64;
                }
                Op::ToBool(v) => {
                    let dst = inst.dst?;
                    let vm = ir.values[v.0 as usize];
                    let b = match vm.ty {
                        crate::ir::ValueType::Real => read_r(v, &eval_reals).v != 0.0,
                        crate::ir::ValueType::Int => read_i(v, &eval_ints) != 0,
                        crate::ir::ValueType::Bool => read_b(v, &eval_bools),
                    };
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] = b;
                }
                Op::BoolToInt(v) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        i64::from(read_b(v, &eval_bools));
                }
                Op::BoolToReal(v) => {
                    let dst = inst.dst?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] =
                        Dual::<K>::constant(f64::from(u8::from(read_b(v, &eval_bools))));
                }
                Op::UnaryReal(uop, a) => {
                    let dst = inst.dst?;
                    let x = read_r(a, &eval_reals);
                    let res = eval_unary_dual(uop, x)?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::BinaryReal(bop, a, b) => {
                    let dst = inst.dst?;
                    let x = read_r(a, &eval_reals);
                    let y = read_r(b, &eval_reals);
                    let res = eval_binary_dual(bop, x, y)?;
                    eval_reals[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::UnaryInt(uop, a) => {
                    let dst = inst.dst?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] =
                        eval_unary_i64(uop, read_i(a, &eval_ints));
                }
                Op::BinaryInt(bop, a, b) => {
                    let dst = inst.dst?;
                    let res = eval_binary_i64(bop, read_i(a, &eval_ints), read_i(b, &eval_ints))?;
                    eval_ints[ir.values[dst.0 as usize].bank_index as usize] = res;
                }
                Op::CmpReal(cop, a, b) => {
                    let dst = inst.dst?;
                    let x = read_r(a, &eval_reals).v;
                    let y = read_r(b, &eval_reals).v;
                    if x.is_nan() || y.is_nan() {
                        return None;
                    }
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        eval_cmp_f64(cop, x, y);
                }
                Op::CmpInt(cop, a, b) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        eval_cmp_i64(cop, read_i(a, &eval_ints), read_i(b, &eval_ints));
                }
                Op::BoolNot(a) => {
                    let dst = inst.dst?;
                    eval_bools[ir.values[dst.0 as usize].bank_index as usize] =
                        !read_b(a, &eval_bools);
                }
                Op::IfFalseJump { cond, target } => {
                    if !read_b(cond, &eval_bools) {
                        pc = target as usize;
                    }
                }
                Op::Jump { target } => {
                    pc = target as usize;
                }
                Op::LoopBegin { max_iters } => {
                    loop_stack.push(max_iters);
                }
                Op::LoopBreakIf { cond, exit_target } => {
                    if read_b(cond, &eval_bools) {
                        loop_stack.pop()?;
                        pc = exit_target as usize;
                    }
                }
                Op::LoopEnd { begin_target } => {
                    let rem = loop_stack.last_mut()?;
                    if *rem == 0 {
                        return None;
                    }
                    *rem -= 1;
                    pc = begin_target as usize;
                }
                Op::ContributeCurrent { pos, neg, value } => {
                    let val = read_r(value, &eval_reals);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_i[p] = (node_i[p] + val).checked()?;
                    node_i[n] = (node_i[n] - val).checked()?;
                }
                Op::ContributeCharge { pos, neg, value } => {
                    let val = read_r(value, &eval_reals);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_q[p] = (node_q[p] + val).checked()?;
                    node_q[n] = (node_q[n] - val).checked()?;
                }
                Op::ContributeVoltage { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let val = read_r(value, &eval_reals).scale(inv_r);
                    node_i[f] = (node_i[f] + val).checked()?;
                    node_i[g] = (node_i[g] - val).checked()?;
                }
                Op::ContributeFlux { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let val = read_r(value, &eval_reals).scale(inv_r);
                    node_q[f] = (node_q[f] + val).checked()?;
                    node_q[g] = (node_q[g] - val).checked()?;
                }
                Op::EmitWhiteNoise { .. } | Op::EmitFlickerNoise { .. } => {}
            }
        }

        for r in 0..m {
            let ci = node_i[r].checked()?;
            let cq = node_q[r].checked()?;
            out.currents[r] = ci.v;
            out.charges[r] = cq.v;
            let row = r * m;
            for c in 0..m {
                out.conductance[row + c] = ci.d[c];
                out.capacitance[row + c] = cq.d[c];
            }
        }
        Some(())
    }

    /// Flat-slab forward-mode AD fallback for modules with `M > 16` nodes.
    fn eval_dynamic(&self, volts: &[f64], out: &mut VaEvalResult) -> Option<()> {
        let ir = &self.ir;
        let m = ir.total_nodes();

        let mut node_i_v = vec![0.0; m];
        let mut node_i_d = vec![0.0; m * m];
        let mut node_q_v = vec![0.0; m];
        let mut node_q_d = vec![0.0; m * m];

        if let Some(gnd) = ir.ground_node() {
            let g = gnd.0 as usize;
            for br in &ir.branches {
                if let Some(f_id) = br.flow_node {
                    let f = f_id.0 as usize;
                    let p = br.pos.0 as usize;
                    let n = br.neg.0 as usize;
                    let inv_r = self.branch_r_ref[br.id.0 as usize].recip();
                    let i_br = (volts[f] - volts[g]) * inv_r;
                    node_i_v[p] += i_br;
                    node_i_v[n] -= i_br;
                    node_i_d[p * m + f] += inv_r;
                    node_i_d[p * m + g] -= inv_r;
                    node_i_d[n * m + f] -= inv_r;
                    node_i_d[n * m + g] += inv_r;

                    let neg_v = (volts[n] - volts[p]) * inv_r;
                    node_i_v[f] += neg_v;
                    node_i_v[g] -= neg_v;
                    node_i_d[f * m + n] += inv_r;
                    node_i_d[f * m + p] -= inv_r;
                    node_i_d[g * m + n] -= inv_r;
                    node_i_d[g * m + p] += inv_r;
                }
            }
        }

        let eval_r_cnt = ir.eval_bank_counts[0];
        let mut eval_rv = vec![0.0; eval_r_cnt];
        let mut eval_rd = vec![0.0; eval_r_cnt * m];
        let mut eval_ints = vec![0i64; ir.eval_bank_counts[1]];
        let mut eval_bools = vec![false; ir.eval_bank_counts[2]];

        let loc_r_cnt = ir.local_bank_counts[0];
        let mut loc_rv = self.init_local_reals.clone();
        let mut loc_rd = vec![0.0; loc_r_cnt * m];
        let mut loc_ints = self.init_local_ints.clone();
        let mut loc_bools = self.init_local_bools.clone();
        let mut loop_stack: Vec<u32> = Vec::new();

        let zeros = vec![0.0; m];
        let mut scratch_a = vec![0.0; m];
        let mut scratch_b = vec![0.0; m];
        let mut scratch_out = vec![0.0; m];

        let read_r = |id: ValueId, eval_rv: &[f64], eval_rd: &[f64], dst_d: &mut [f64]| -> f64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => {
                    dst_d.fill(0.0);
                    self.init_reals[meta.bank_index as usize]
                }
                BiasClass::Bias => {
                    let idx = meta.bank_index as usize;
                    dst_d.copy_from_slice(&eval_rd[idx * m..(idx + 1) * m]);
                    eval_rv[idx]
                }
            }
        };
        let read_i = |id: ValueId, eval_ints: &[i64]| -> i64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_ints[meta.bank_index as usize],
                BiasClass::Bias => eval_ints[meta.bank_index as usize],
            }
        };
        let read_b = |id: ValueId, eval_bools: &[bool]| -> bool {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => self.init_bools[meta.bank_index as usize],
                BiasClass::Bias => eval_bools[meta.bank_index as usize],
            }
        };

        let insts = &ir.eval_insts;
        let mut pc = 0usize;
        while pc < insts.len() {
            let inst = &insts[pc];
            pc += 1;
            match inst.op {
                Op::ConstReal(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = v;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::ConstInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = v;
                }
                Op::ConstBool(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = v;
                }
                Op::ParamReal(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.param_reals[pid.0 as usize];
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::ParamInt(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = self.param_ints[pid.0 as usize];
                }
                Op::ParamGiven(pid) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = self.param_given[pid.0 as usize];
                }
                Op::Temperature => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.temperature_k;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::Vt => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = K_B * self.temperature_k / Q_E;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::VtAt(t) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let tv = read_r(t, &eval_rv, &eval_rd, &mut scratch_a);
                    let scale = K_B / Q_E;
                    let v = tv * scale;
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    for c in 0..m {
                        let d = scratch_a[c] * scale;
                        if !d.is_finite() {
                            return None;
                        }
                        eval_rd[idx * m + c] = d;
                    }
                }
                Op::Mfactor => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = self.mfactor;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::Abstime => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = 0.0;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::IsNoiseEval => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = false;
                }
                Op::NodeDiff { pos, neg } => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    let v = volts[p] - volts[n];
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    let sl = &mut eval_rd[idx * m..(idx + 1) * m];
                    sl.fill(0.0);
                    sl[p] += 1.0;
                    sl[n] -= 1.0;
                }
                Op::BranchFlow(br_id) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let br = &ir.branches[br_id.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[br_id.0 as usize].recip();
                    let v = (volts[f] - volts[g]) * inv_r;
                    if !v.is_finite() {
                        return None;
                    }
                    eval_rv[idx] = v;
                    let sl = &mut eval_rd[idx * m..(idx + 1) * m];
                    sl.fill(0.0);
                    sl[f] += inv_r;
                    sl[g] -= inv_r;
                }
                Op::LoadLocal(lid) => {
                    let lm = &ir.locals[lid.0 as usize];
                    let dm = ir.values[inst.dst?.0 as usize];
                    let di = dm.bank_index as usize;
                    let li = lm.bank_index as usize;
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            eval_rv[di] = loc_rv[li];
                            eval_rd[di * m..(di + 1) * m]
                                .copy_from_slice(&loc_rd[li * m..(li + 1) * m]);
                        }
                        crate::ir::ValueType::Int => eval_ints[di] = loc_ints[li],
                        crate::ir::ValueType::Bool => eval_bools[di] = loc_bools[li],
                    }
                }
                Op::StoreLocal { local, value } => {
                    let lm = &ir.locals[local.0 as usize];
                    let li = lm.bank_index as usize;
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            let v = read_r(value, &eval_rv, &eval_rd, &mut scratch_a);
                            loc_rv[li] = v;
                            loc_rd[li * m..(li + 1) * m].copy_from_slice(&scratch_a);
                        }
                        crate::ir::ValueType::Int => loc_ints[li] = read_i(value, &eval_ints),
                        crate::ir::ValueType::Bool => loc_bools[li] = read_b(value, &eval_bools),
                    }
                }
                Op::IntToReal(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = read_i(v, &eval_ints) as f64;
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::RealToInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let r = read_r(v, &eval_rv, &eval_rd, &mut scratch_a);
                    if !r.is_finite() {
                        return None;
                    }
                    eval_ints[idx] = r as i64;
                }
                Op::ToBool(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let vm = ir.values[v.0 as usize];
                    let b = match vm.ty {
                        crate::ir::ValueType::Real => {
                            read_r(v, &eval_rv, &eval_rd, &mut scratch_a) != 0.0
                        }
                        crate::ir::ValueType::Int => read_i(v, &eval_ints) != 0,
                        crate::ir::ValueType::Bool => read_b(v, &eval_bools),
                    };
                    eval_bools[idx] = b;
                }
                Op::BoolToInt(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = i64::from(read_b(v, &eval_bools));
                }
                Op::BoolToReal(v) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_rv[idx] = f64::from(u8::from(read_b(v, &eval_bools)));
                    eval_rd[idx * m..(idx + 1) * m].fill(0.0);
                }
                Op::UnaryReal(uop, a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let xv = read_r(a, &eval_rv, &eval_rd, &mut scratch_a);
                    let rv = eval_unary_slab(uop, xv, &scratch_a, &mut scratch_out)?;
                    eval_rv[idx] = rv;
                    eval_rd[idx * m..(idx + 1) * m].copy_from_slice(&scratch_out);
                }
                Op::BinaryReal(bop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let xv = read_r(a, &eval_rv, &eval_rd, &mut scratch_a);
                    let yv = read_r(b, &eval_rv, &eval_rd, &mut scratch_b);
                    let rv =
                        eval_binary_slab(bop, xv, &scratch_a, yv, &scratch_b, &mut scratch_out)?;
                    eval_rv[idx] = rv;
                    eval_rd[idx * m..(idx + 1) * m].copy_from_slice(&scratch_out);
                }
                Op::UnaryInt(uop, a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] = eval_unary_i64(uop, read_i(a, &eval_ints));
                }
                Op::BinaryInt(bop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_ints[idx] =
                        eval_binary_i64(bop, read_i(a, &eval_ints), read_i(b, &eval_ints))?;
                }
                Op::CmpReal(cop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    let x = read_r(a, &eval_rv, &eval_rd, &mut scratch_a);
                    let y = read_r(b, &eval_rv, &eval_rd, &mut scratch_b);
                    if x.is_nan() || y.is_nan() {
                        return None;
                    }
                    eval_bools[idx] = eval_cmp_f64(cop, x, y);
                }
                Op::CmpInt(cop, a, b) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] =
                        eval_cmp_i64(cop, read_i(a, &eval_ints), read_i(b, &eval_ints));
                }
                Op::BoolNot(a) => {
                    let idx = ir.values[inst.dst?.0 as usize].bank_index as usize;
                    eval_bools[idx] = !read_b(a, &eval_bools);
                }
                Op::IfFalseJump { cond, target } => {
                    if !read_b(cond, &eval_bools) {
                        pc = target as usize;
                    }
                }
                Op::Jump { target } => pc = target as usize,
                Op::LoopBegin { max_iters } => loop_stack.push(max_iters),
                Op::LoopBreakIf { cond, exit_target } => {
                    if read_b(cond, &eval_bools) {
                        loop_stack.pop()?;
                        pc = exit_target as usize;
                    }
                }
                Op::LoopEnd { begin_target } => {
                    let rem = loop_stack.last_mut()?;
                    if *rem == 0 {
                        return None;
                    }
                    *rem -= 1;
                    pc = begin_target as usize;
                }
                Op::ContributeCurrent { pos, neg, value } => {
                    let v = read_r(value, &eval_rv, &eval_rd, &mut scratch_a);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_i_v[p] += v;
                    node_i_v[n] -= v;
                    for c in 0..m {
                        node_i_d[p * m + c] += scratch_a[c];
                        node_i_d[n * m + c] -= scratch_a[c];
                    }
                }
                Op::ContributeCharge { pos, neg, value } => {
                    let v = read_r(value, &eval_rv, &eval_rd, &mut scratch_a);
                    let p = pos.0 as usize;
                    let n = neg.0 as usize;
                    node_q_v[p] += v;
                    node_q_v[n] -= v;
                    for c in 0..m {
                        node_q_d[p * m + c] += scratch_a[c];
                        node_q_d[n * m + c] -= scratch_a[c];
                    }
                }
                Op::ContributeVoltage { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let v = read_r(value, &eval_rv, &eval_rd, &mut scratch_a) * inv_r;
                    node_i_v[f] += v;
                    node_i_v[g] -= v;
                    for c in 0..m {
                        let d = scratch_a[c] * inv_r;
                        node_i_d[f * m + c] += d;
                        node_i_d[g * m + c] -= d;
                    }
                }
                Op::ContributeFlux { branch, value } => {
                    let br = &ir.branches[branch.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = self.branch_r_ref[branch.0 as usize].recip();
                    let v = read_r(value, &eval_rv, &eval_rd, &mut scratch_a) * inv_r;
                    node_q_v[f] += v;
                    node_q_v[g] -= v;
                    for c in 0..m {
                        let d = scratch_a[c] * inv_r;
                        node_q_d[f * m + c] += d;
                        node_q_d[g * m + c] -= d;
                    }
                }
                Op::EmitWhiteNoise { .. } | Op::EmitFlickerNoise { .. } => {}
            }
        }
        let _ = zeros;

        out.currents.copy_from_slice(&node_i_v);
        out.conductance.copy_from_slice(&node_i_d);
        out.charges.copy_from_slice(&node_q_v);
        out.capacitance.copy_from_slice(&node_q_d);
        out.is_finite().then_some(())
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_noise_with_init(
        &self,
        volts: &[f64],
        temperature_k: f64,
        init_reals: &[f64],
        init_ints: &[i64],
        init_bools: &[bool],
        init_local_reals: &[f64],
        init_local_ints: &[i64],
        init_local_bools: &[bool],
        branch_r_ref: &[f64],
    ) -> Option<Vec<VaNoiseSample>> {
        let ir = &self.ir;
        let m = ir.total_nodes();
        if volts.len() != m || !volts.iter().all(|v| v.is_finite()) {
            return None;
        }
        if ir.noise_decls.is_empty() {
            return Some(Vec::new());
        }

        let mut eval_reals = vec![0.0; ir.eval_bank_counts[0]];
        let mut eval_ints = vec![0i64; ir.eval_bank_counts[1]];
        let mut eval_bools = vec![false; ir.eval_bank_counts[2]];
        let mut local_reals = init_local_reals.to_vec();
        let mut local_ints = init_local_ints.to_vec();
        let mut local_bools = init_local_bools.to_vec();
        let mut loop_stack: Vec<u32> = Vec::new();

        let mut white_acc = vec![0.0; ir.noise_decls.len()];
        let mut flicker_acc = vec![0.0; ir.noise_decls.len()];
        let mut flicker_exp = vec![1.0; ir.noise_decls.len()];
        let mut emitted = vec![false; ir.noise_decls.len()];

        let read_r = |id: ValueId, eval_reals: &[f64]| -> f64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => init_reals[meta.bank_index as usize],
                BiasClass::Bias => eval_reals[meta.bank_index as usize],
            }
        };
        let read_i = |id: ValueId, eval_ints: &[i64]| -> i64 {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => init_ints[meta.bank_index as usize],
                BiasClass::Bias => eval_ints[meta.bank_index as usize],
            }
        };
        let read_b = |id: ValueId, eval_bools: &[bool]| -> bool {
            let meta = ir.values[id.0 as usize];
            match meta.bias {
                BiasClass::Init => init_bools[meta.bank_index as usize],
                BiasClass::Bias => eval_bools[meta.bank_index as usize],
            }
        };

        let insts = &ir.eval_insts;
        let mut pc = 0usize;
        while pc < insts.len() {
            let inst = &insts[pc];
            pc += 1;
            match inst.op {
                Op::ConstReal(v) => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                }
                Op::ConstInt(v) => {
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                }
                Op::ConstBool(v) => {
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                }
                Op::ParamReal(pid) => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        self.param_reals[pid.0 as usize];
                }
                Op::ParamInt(pid) => {
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        self.param_ints[pid.0 as usize];
                }
                Op::ParamGiven(pid) => {
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        self.param_given[pid.0 as usize];
                }
                Op::Temperature => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = temperature_k;
                }
                Op::Vt => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        K_B * temperature_k / Q_E;
                }
                Op::VtAt(t) => {
                    let v = K_B * read_r(t, &eval_reals) / Q_E;
                    if !v.is_finite() {
                        return None;
                    }
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = v;
                }
                Op::Mfactor => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = self.mfactor;
                }
                Op::Abstime => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = 0.0;
                }
                Op::IsNoiseEval => {
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = true;
                }
                Op::NodeDiff { pos, neg } => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        volts[pos.0 as usize] - volts[neg.0 as usize];
                }
                Op::BranchFlow(br_id) => {
                    let br = &ir.branches[br_id.0 as usize];
                    let f = br.flow_node?.0 as usize;
                    let g = ir.ground_node()?.0 as usize;
                    let inv_r = branch_r_ref[br_id.0 as usize].recip();
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        (volts[f] - volts[g]) * inv_r;
                }
                Op::LoadLocal(lid) => {
                    let lm = &ir.locals[lid.0 as usize];
                    let dm = ir.values[inst.dst?.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            eval_reals[dm.bank_index as usize] =
                                local_reals[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Int => {
                            eval_ints[dm.bank_index as usize] = local_ints[lm.bank_index as usize];
                        }
                        crate::ir::ValueType::Bool => {
                            eval_bools[dm.bank_index as usize] =
                                local_bools[lm.bank_index as usize];
                        }
                    }
                }
                Op::StoreLocal { local, value } => {
                    let lm = &ir.locals[local.0 as usize];
                    match lm.ty {
                        crate::ir::ValueType::Real => {
                            local_reals[lm.bank_index as usize] = read_r(value, &eval_reals);
                        }
                        crate::ir::ValueType::Int => {
                            local_ints[lm.bank_index as usize] = read_i(value, &eval_ints);
                        }
                        crate::ir::ValueType::Bool => {
                            local_bools[lm.bank_index as usize] = read_b(value, &eval_bools);
                        }
                    }
                }
                Op::IntToReal(v) => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        read_i(v, &eval_ints) as f64;
                }
                Op::RealToInt(v) => {
                    let r = read_r(v, &eval_reals);
                    if !r.is_finite() {
                        return None;
                    }
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = r as i64;
                }
                Op::ToBool(v) => {
                    let vm = ir.values[v.0 as usize];
                    let b = match vm.ty {
                        crate::ir::ValueType::Real => read_r(v, &eval_reals) != 0.0,
                        crate::ir::ValueType::Int => read_i(v, &eval_ints) != 0,
                        crate::ir::ValueType::Bool => read_b(v, &eval_bools),
                    };
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] = b;
                }
                Op::BoolToInt(v) => {
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        i64::from(read_b(v, &eval_bools));
                }
                Op::BoolToReal(v) => {
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        f64::from(u8::from(read_b(v, &eval_bools)));
                }
                Op::UnaryReal(uop, a) => {
                    let res = eval_unary_f64(uop, read_r(a, &eval_reals))?;
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                }
                Op::BinaryReal(bop, a, b) => {
                    let res = eval_binary_f64(bop, read_r(a, &eval_reals), read_r(b, &eval_reals))?;
                    eval_reals[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                }
                Op::UnaryInt(uop, a) => {
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        eval_unary_i64(uop, read_i(a, &eval_ints));
                }
                Op::BinaryInt(bop, a, b) => {
                    let res = eval_binary_i64(bop, read_i(a, &eval_ints), read_i(b, &eval_ints))?;
                    eval_ints[ir.values[inst.dst?.0 as usize].bank_index as usize] = res;
                }
                Op::CmpReal(cop, a, b) => {
                    let x = read_r(a, &eval_reals);
                    let y = read_r(b, &eval_reals);
                    if x.is_nan() || y.is_nan() {
                        return None;
                    }
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        eval_cmp_f64(cop, x, y);
                }
                Op::CmpInt(cop, a, b) => {
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        eval_cmp_i64(cop, read_i(a, &eval_ints), read_i(b, &eval_ints));
                }
                Op::BoolNot(a) => {
                    eval_bools[ir.values[inst.dst?.0 as usize].bank_index as usize] =
                        !read_b(a, &eval_bools);
                }
                Op::IfFalseJump { cond, target } => {
                    if !read_b(cond, &eval_bools) {
                        pc = target as usize;
                    }
                }
                Op::Jump { target } => pc = target as usize,
                Op::LoopBegin { max_iters } => loop_stack.push(max_iters),
                Op::LoopBreakIf { cond, exit_target } => {
                    if read_b(cond, &eval_bools) {
                        loop_stack.pop()?;
                        pc = exit_target as usize;
                    }
                }
                Op::LoopEnd { begin_target } => {
                    let rem = loop_stack.last_mut()?;
                    if *rem == 0 {
                        return None;
                    }
                    *rem -= 1;
                    pc = begin_target as usize;
                }
                Op::ContributeCurrent { .. }
                | Op::ContributeCharge { .. }
                | Op::ContributeVoltage { .. }
                | Op::ContributeFlux { .. } => {}
                Op::EmitWhiteNoise { noise, psd } => {
                    let idx = noise.0 as usize;
                    let raw = read_r(psd, &eval_reals);
                    if !raw.is_finite() {
                        return None;
                    }
                    let decl = &ir.noise_decls[idx];
                    let scaled = match decl.flow_branch {
                        Some(br) => {
                            let r_ref = branch_r_ref[br.0 as usize];
                            raw / (r_ref * r_ref)
                        }
                        None => raw,
                    };
                    if !scaled.is_finite() {
                        return None;
                    }
                    white_acc[idx] += scaled.max(0.0);
                    emitted[idx] = true;
                }
                Op::EmitFlickerNoise {
                    noise,
                    psd_1hz,
                    exp,
                } => {
                    let idx = noise.0 as usize;
                    let raw = read_r(psd_1hz, &eval_reals);
                    let ef = read_r(exp, &eval_reals);
                    if !raw.is_finite() || !ef.is_finite() {
                        return None;
                    }
                    let decl = &ir.noise_decls[idx];
                    let scaled = match decl.flow_branch {
                        Some(br) => {
                            let r_ref = branch_r_ref[br.0 as usize];
                            raw / (r_ref * r_ref)
                        }
                        None => raw,
                    };
                    if !scaled.is_finite() {
                        return None;
                    }
                    flicker_acc[idx] += scaled.max(0.0);
                    flicker_exp[idx] = ef;
                    emitted[idx] = true;
                }
            }
        }

        let mut samples = Vec::with_capacity(ir.noise_decls.len());
        for (idx, decl) in ir.noise_decls.iter().enumerate() {
            if !emitted[idx] {
                continue;
            }
            samples.push(VaNoiseSample {
                id: decl.id,
                label: decl.label.clone(),
                terminals: [decl.terminals[0].0 as usize, decl.terminals[1].0 as usize],
                white_psd: white_acc[idx],
                flicker_psd_1hz: flicker_acc[idx],
                flicker_exp: flicker_exp[idx],
            });
        }
        Some(samples)
    }
}

fn eval_unary_dual<const K: usize>(op: UnaryRealOp, x: Dual<K>) -> Option<Dual<K>> {
    match op {
        UnaryRealOp::Neg => x.neg().checked(),
        UnaryRealOp::Abs => x.abs().checked(),
        UnaryRealOp::Sqrt => x.checked_sqrt(),
        UnaryRealOp::Exp => x.checked_exp(),
        UnaryRealOp::Expm1 => x.checked_expm1(),
        UnaryRealOp::Limexp => x.limexp().checked(),
        UnaryRealOp::Ln => x.checked_ln(),
        UnaryRealOp::Ln1p => x.checked_ln1p(),
        UnaryRealOp::Log10 => x.checked_log10(),
        UnaryRealOp::Sin => x.sin().checked(),
        UnaryRealOp::Cos => x.cos().checked(),
        UnaryRealOp::Tan => x.checked_tan(),
        UnaryRealOp::Asin => x.checked_asin(),
        UnaryRealOp::Acos => x.checked_acos(),
        UnaryRealOp::Atan => x.atan().checked(),
        UnaryRealOp::Sinh => x.checked_sinh(),
        UnaryRealOp::Cosh => x.checked_cosh(),
        UnaryRealOp::Tanh => x.tanh().checked(),
        UnaryRealOp::Asinh => x.asinh().checked(),
        UnaryRealOp::Acosh => x.checked_acosh(),
        UnaryRealOp::Atanh => x.checked_atanh(),
        UnaryRealOp::Floor => Dual::<K>::constant(x.v.floor()).checked(),
        UnaryRealOp::Ceil => Dual::<K>::constant(x.v.ceil()).checked(),
    }
}

fn eval_binary_dual<const K: usize>(op: BinaryRealOp, x: Dual<K>, y: Dual<K>) -> Option<Dual<K>> {
    match op {
        BinaryRealOp::Add => (x + y).checked(),
        BinaryRealOp::Sub => (x - y).checked(),
        BinaryRealOp::Mul => (x * y).checked(),
        BinaryRealOp::Div => x.checked_div(y),
        BinaryRealOp::Pow => x.checked_pow(y),
        BinaryRealOp::Min => x.min(y).checked(),
        BinaryRealOp::Max => x.max(y).checked(),
        BinaryRealOp::Hypot => x.checked_hypot(y),
        BinaryRealOp::Atan2 => x.checked_atan2(y),
        BinaryRealOp::SmoothPos => {
            if y.d.iter().all(|&d| d == 0.0) {
                x.smooth_pos(y.v).checked()
            } else {
                let r = x.v.hypot(y.v);
                if r == 0.0 {
                    Some(Dual::<K>::ZERO)
                } else {
                    let (v, sx) = if x.v >= 0.0 {
                        (0.5 * (x.v + r), 0.5 * (1.0 + x.v / r))
                    } else {
                        let v = 0.5 * (y.v / (r - x.v)) * y.v;
                        (v, v / r)
                    };
                    let sy = 0.5 * (y.v / r);
                    Dual {
                        v,
                        d: std::array::from_fn(|i| sx * x.d[i] + sy * y.d[i]),
                    }
                    .checked()
                }
            }
        }
    }
}

fn eval_unary_f64(op: UnaryRealOp, x: f64) -> Option<f64> {
    if !x.is_finite() {
        return None;
    }
    let out = match op {
        UnaryRealOp::Neg => -x,
        UnaryRealOp::Abs => x.abs(),
        UnaryRealOp::Sqrt => {
            if x < 0.0 {
                return None;
            }
            x.sqrt()
        }
        UnaryRealOp::Exp => x.exp(),
        UnaryRealOp::Expm1 => x.exp_m1(),
        UnaryRealOp::Limexp => {
            if x <= DEFAULT_LIMEXP_THRESHOLD {
                x.exp()
            } else {
                let e = DEFAULT_LIMEXP_THRESHOLD.exp();
                e * (1.0 + (x - DEFAULT_LIMEXP_THRESHOLD))
            }
        }
        UnaryRealOp::Ln => {
            if x <= 0.0 {
                return None;
            }
            x.ln()
        }
        UnaryRealOp::Ln1p => {
            if x <= -1.0 {
                return None;
            }
            x.ln_1p()
        }
        UnaryRealOp::Log10 => {
            if x <= 0.0 {
                return None;
            }
            x.log10()
        }
        UnaryRealOp::Sin => x.sin(),
        UnaryRealOp::Cos => x.cos(),
        UnaryRealOp::Tan => x.tan(),
        UnaryRealOp::Asin => {
            if x.abs() > 1.0 {
                return None;
            }
            x.asin()
        }
        UnaryRealOp::Acos => {
            if x.abs() > 1.0 {
                return None;
            }
            x.acos()
        }
        UnaryRealOp::Atan => x.atan(),
        UnaryRealOp::Sinh => x.sinh(),
        UnaryRealOp::Cosh => x.cosh(),
        UnaryRealOp::Tanh => x.tanh(),
        UnaryRealOp::Asinh => x.asinh(),
        UnaryRealOp::Acosh => {
            if x < 1.0 {
                return None;
            }
            x.acosh()
        }
        UnaryRealOp::Atanh => {
            if x.abs() >= 1.0 {
                return None;
            }
            x.atanh()
        }
        UnaryRealOp::Floor => x.floor(),
        UnaryRealOp::Ceil => x.ceil(),
    };
    out.is_finite().then_some(out)
}

fn eval_binary_f64(op: BinaryRealOp, x: f64, y: f64) -> Option<f64> {
    if !x.is_finite() || !y.is_finite() {
        return None;
    }
    let out = match op {
        BinaryRealOp::Add => x + y,
        BinaryRealOp::Sub => x - y,
        BinaryRealOp::Mul => x * y,
        BinaryRealOp::Div => {
            if y == 0.0 {
                return None;
            }
            x / y
        }
        BinaryRealOp::Pow => {
            if x < 0.0 && y.fract() != 0.0 {
                return None;
            }
            x.powf(y)
        }
        BinaryRealOp::Min => x.min(y),
        BinaryRealOp::Max => x.max(y),
        BinaryRealOp::Hypot => x.hypot(y),
        BinaryRealOp::Atan2 => {
            if x == 0.0 && y == 0.0 {
                return None;
            }
            x.atan2(y)
        }
        BinaryRealOp::SmoothPos => {
            let r = x.hypot(y);
            if r == 0.0 {
                0.0
            } else if x >= 0.0 {
                0.5 * (x + r)
            } else {
                0.5 * (y / (r - x)) * y
            }
        }
    };
    out.is_finite().then_some(out)
}

fn eval_unary_slab(op: UnaryRealOp, x: f64, dx: &[f64], out_d: &mut [f64]) -> Option<f64> {
    let v = eval_unary_f64(op, x)?;
    let has_nz = || dx.iter().any(|&d| d != 0.0);
    let factor = match op {
        UnaryRealOp::Neg => -1.0,
        UnaryRealOp::Abs => {
            if x > 0.0 {
                1.0
            } else if x < 0.0 {
                -1.0
            } else {
                0.0
            }
        }
        UnaryRealOp::Sqrt => {
            if x == 0.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                0.5 / v
            }
        }
        UnaryRealOp::Exp => v,
        UnaryRealOp::Expm1 => x.exp(),
        UnaryRealOp::Limexp => {
            if x <= DEFAULT_LIMEXP_THRESHOLD {
                x.exp()
            } else {
                DEFAULT_LIMEXP_THRESHOLD.exp()
            }
        }
        UnaryRealOp::Ln => x.recip(),
        UnaryRealOp::Ln1p => (1.0 + x).recip(),
        UnaryRealOp::Log10 => std::f64::consts::LOG10_E / x,
        UnaryRealOp::Sin => x.cos(),
        UnaryRealOp::Cos => -x.sin(),
        UnaryRealOp::Tan => 1.0 + v * v,
        UnaryRealOp::Asin => {
            if x.abs() == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                (1.0 - x * x).sqrt().recip()
            }
        }
        UnaryRealOp::Acos => {
            if x.abs() == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                -(1.0 - x * x).sqrt().recip()
            }
        }
        UnaryRealOp::Atan => (1.0 + x * x).recip(),
        UnaryRealOp::Sinh => x.cosh(),
        UnaryRealOp::Cosh => x.sinh(),
        UnaryRealOp::Tanh => 1.0 - v * v,
        UnaryRealOp::Asinh => x.hypot(1.0).recip(),
        UnaryRealOp::Acosh => {
            if x == 1.0 {
                if has_nz() {
                    return None;
                }
                0.0
            } else {
                ((x - 1.0).sqrt() * (x + 1.0).sqrt()).recip()
            }
        }
        UnaryRealOp::Atanh => (1.0 - x * x).recip(),
        UnaryRealOp::Floor | UnaryRealOp::Ceil => 0.0,
    };
    if !factor.is_finite() {
        return None;
    }
    for (o, &d) in out_d.iter_mut().zip(dx) {
        let val = d * factor;
        if !val.is_finite() {
            return None;
        }
        *o = val;
    }
    Some(v)
}

fn eval_binary_slab(
    op: BinaryRealOp,
    x: f64,
    dx: &[f64],
    y: f64,
    dy: &[f64],
    out_d: &mut [f64],
) -> Option<f64> {
    let v = eval_binary_f64(op, x, y)?;
    match op {
        BinaryRealOp::Add => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a + b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Sub => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a - b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Mul => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = a * y + x * b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Div => {
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = (a - v * b) / y;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::Pow => {
            let y_is_const = dy.iter().all(|&d| d == 0.0);
            if y_is_const {
                if y == 0.0 {
                    out_d.fill(0.0);
                } else if y == 1.0 {
                    out_d.copy_from_slice(dx);
                } else {
                    if x == 0.0 && y < 1.0 && dx.iter().any(|&d| d != 0.0) {
                        return None;
                    }
                    let factor = if x == 0.0 { 0.0 } else { y * v / x };
                    if !factor.is_finite() {
                        return None;
                    }
                    for (o, &a) in out_d.iter_mut().zip(dx) {
                        let d = a * factor;
                        if !d.is_finite() {
                            return None;
                        }
                        *o = d;
                    }
                }
            } else {
                if x <= 0.0 {
                    return None;
                }
                let da = y * v / x;
                let db = v * x.ln();
                if !da.is_finite() || !db.is_finite() {
                    return None;
                }
                for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                    let d = da * a + db * b;
                    if !d.is_finite() {
                        return None;
                    }
                    *o = d;
                }
            }
        }
        BinaryRealOp::Min => {
            if x <= y {
                out_d.copy_from_slice(dx);
            } else {
                out_d.copy_from_slice(dy);
            }
        }
        BinaryRealOp::Max => {
            if x >= y {
                out_d.copy_from_slice(dx);
            } else {
                out_d.copy_from_slice(dy);
            }
        }
        BinaryRealOp::Hypot => {
            if v == 0.0 {
                out_d.fill(0.0);
            } else {
                let sx = x / v;
                let sy = y / v;
                for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                    let d = sx * a + sy * b;
                    if !d.is_finite() {
                        return None;
                    }
                    *o = d;
                }
            }
        }
        BinaryRealOp::Atan2 => {
            let r = x.hypot(y);
            let dy_c = (y / r) / r;
            let dx_c = -(x / r) / r;
            for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                let d = dy_c * a + dx_c * b;
                if !d.is_finite() {
                    return None;
                }
                *o = d;
            }
        }
        BinaryRealOp::SmoothPos => {
            let r = x.hypot(y);
            if r == 0.0 {
                out_d.fill(0.0);
            } else {
                let sx = if x >= 0.0 { 0.5 * (1.0 + x / r) } else { v / r };
                let sy = 0.5 * (y / r);
                for ((o, &a), &b) in out_d.iter_mut().zip(dx).zip(dy) {
                    let d = sx * a + sy * b;
                    if !d.is_finite() {
                        return None;
                    }
                    *o = d;
                }
            }
        }
    }
    Some(v)
}

fn eval_unary_i64(op: UnaryIntOp, x: i64) -> i64 {
    match op {
        UnaryIntOp::Neg => x.wrapping_neg(),
        UnaryIntOp::BitNot => !x,
        UnaryIntOp::Abs => x.wrapping_abs(),
    }
}

fn eval_binary_i64(op: BinaryIntOp, x: i64, y: i64) -> Option<i64> {
    Some(match op {
        BinaryIntOp::Add => x.wrapping_add(y),
        BinaryIntOp::Sub => x.wrapping_sub(y),
        BinaryIntOp::Mul => x.wrapping_mul(y),
        BinaryIntOp::Div => {
            if y == 0 {
                return None;
            }
            x.wrapping_div(y)
        }
        BinaryIntOp::Rem => {
            if y == 0 {
                return None;
            }
            x.wrapping_rem(y)
        }
        BinaryIntOp::BitAnd => x & y,
        BinaryIntOp::BitOr => x | y,
        BinaryIntOp::BitXor => x ^ y,
        BinaryIntOp::Shl => x.wrapping_shl(y as u32),
        BinaryIntOp::Shr => x.wrapping_shr(y as u32),
        BinaryIntOp::Min => x.min(y),
        BinaryIntOp::Max => x.max(y),
    })
}

fn eval_cmp_f64(op: CmpOp, x: f64, y: f64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}

fn eval_cmp_i64(op: CmpOp, x: i64, y: i64) -> bool {
    match op {
        CmpOp::Eq => x == y,
        CmpOp::Ne => x != y,
        CmpOp::Lt => x < y,
        CmpOp::Le => x <= y,
        CmpOp::Gt => x > y,
        CmpOp::Ge => x >= y,
    }
}

fn pnjlim(vnew: f64, vold: f64, vt: f64, vcrit: f64) -> f64 {
    if vt > 0.0 && vnew > vcrit && (vnew - vold).abs() > 2.0 * vt {
        if vold > 0.0 {
            let arg = 1.0 + (vnew - vold) / vt;
            if arg > 0.0 {
                vold + vt * arg.ln()
            } else {
                vcrit
            }
        } else if vnew > 0.0 {
            vt * (vnew / vt).ln()
        } else {
            vnew
        }
    } else {
        vnew
    }
}

fn fetlim(vnew: f64, vold: f64, vto: f64) -> f64 {
    let vtsthi = (2.0 * (vold - vto)).abs() + 2.0;
    let vtstlo = vtsthi / 2.0 + 2.0;
    let vtox = vto + 3.5;
    let delv = vnew - vold;
    if vold >= vto {
        if vold >= vtox {
            if delv <= 0.0 {
                if vnew >= vtox {
                    if -delv > vtstlo { vold - vtstlo } else { vnew }
                } else {
                    vnew.max(vto + 2.0)
                }
            } else if delv >= vtsthi {
                vold + vtsthi
            } else {
                vnew
            }
        } else if delv <= 0.0 {
            vnew.max(vto - 0.5)
        } else {
            vnew.min(vto + 4.0)
        }
    } else if delv <= 0.0 {
        if -delv > vtsthi { vold - vtsthi } else { vnew }
    } else {
        let vtemp = vto + 0.5;
        if vnew <= vtemp {
            if delv > vtstlo { vold + vtstlo } else { vnew }
        } else {
            vtemp
        }
    }
}

fn limvds(vnew: f64, vold: f64) -> f64 {
    if vold >= 3.5 {
        if vnew > vold {
            vnew.min(3.0 * vold + 2.0)
        } else if vnew < 3.5 {
            vnew.max(2.0)
        } else {
            vnew
        }
    } else if vnew > vold {
        vnew.min(4.0)
    } else {
        vnew.max(-0.5)
    }
}
