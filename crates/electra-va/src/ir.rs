//! Immutable hybrid-SSA intermediate representation for compiled Verilog-A compact models.
//!
//! [`VaModuleIr`] separates parameter/geometry/temperature precomputation (`init_insts`) from
//! bias-dependent evaluation (`eval_insts`), uses immutable SSA registers ([`ValueId`]) paired
//! with typed mutable local slots ([`LocalId`]), and represents all control flow via structured
//! jump/loop instructions (`IfFalseJump`, `Jump`, `LoopBegin`/`LoopBreakIf`/`LoopEnd`).

use crate::ast::{BoundKind, ParamType};
use crate::span::Span;

/// Default scaling resistance `R_ref` (`Ω`) for synthesized flow-branch nodes when no positive
/// linear series resistance is detected in `V(a, b) <+ ...`.
pub const DEFAULT_FLOW_R_REF: f64 = 1.0e3;

/// Default upper bound on loop iterations inside a single Verilog-A evaluation to guard against
/// non-terminating loops during Newton exploration.
pub const DEFAULT_MAX_LOOP_ITERS: u32 = 4096;

/// Immutable SSA register identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ValueId(pub u32);

/// Typed mutable local variable slot identifier.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct LocalId(pub u32);

/// Model node index (`0..total_nodes`, ordered as external ports, internal nodes, optional ground).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NodeId(pub u32);

/// Branch identifier inside a compiled Verilog-A module.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BranchId(pub u32);

/// Module parameter identifier inside a compiled Verilog-A module.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ParamId(pub u32);

/// Noise contributor declaration identifier inside a compiled Verilog-A module.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NoiseId(pub u32);

/// Scalar value type of an SSA register or local slot.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ValueType {
    /// Differentiable floating-point scalar (`f64` in init/noise, `Dual<K>` in load/charge).
    Real,
    /// 64-bit signed integer (`i64`).
    Int,
    /// Boolean predicate (`bool`).
    Bool,
}

/// Dependence classification used to hoist bias-independent computations into `init_insts`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BiasClass {
    /// Depends only on constants, parameters, `$temperature`, `$mfactor`, `$param_given`.
    Init,
    /// Depends on node potentials, branch flows, `$abstime`, or `IsNoiseEval`.
    Bias,
}

/// Metadata for a single SSA [`ValueId`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ValueMeta {
    /// Scalar type.
    pub ty: ValueType,
    /// Whether computed once at instantiation (`Init`) or per bias evaluation (`Bias`).
    pub bias: BiasClass,
    /// Dense slot index within the corresponding `(bias, ty)` register bank.
    pub bank_index: u32,
}

/// Metadata for a mutable [`LocalId`] slot.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LocalMeta {
    /// Source or synthetic variable name for diagnostics/debugging.
    pub name: String,
    /// Scalar type of this local slot.
    pub ty: ValueType,
    /// Dense slot index within the corresponding `ty` local bank.
    pub bank_index: u32,
}

/// Physical discipline supported for module ports and internal nodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DisciplineKind {
    /// Electrical discipline (`V` potential, `I` flow).
    Electrical,
    /// Thermal discipline (`Temp` potential, `Pwr` flow).
    Thermal,
}

/// Classification of an internal model node synthesized or declared by a Verilog-A module.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VaInternalNodeKind {
    /// Declared internal electrical node.
    Electrical,
    /// Declared internal thermal node.
    Thermal,
    /// Synthesized flow node carrying scaled branch current `u_f = r_ref * I_br`.
    Flow {
        /// Branch whose current is represented by this flow node.
        branch: BranchId,
        /// Default scaling resistance `r_ref` (`Ω`, strictly positive).
        r_ref: f64,
    },
    /// Auxiliary internal node reserved for time-derivative state augmentation.
    AuxDdt,
}

/// Internal node entry in [`VaModuleIr::internal_nodes`].
#[derive(Clone, Debug, PartialEq)]
pub struct VaInternalNode {
    /// Internal node suffix name (e.g., `"di"`, `"flow_br"`).
    pub name: String,
    /// Node category and metadata.
    pub kind: VaInternalNodeKind,
    /// Assigned [`NodeId`] in `num_terminals..`.
    pub node: NodeId,
}

/// External module port declaration in compiled IR.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VaPort {
    /// External port name.
    pub name: String,
    /// Port discipline (`Electrical` or `Thermal`).
    pub discipline: DisciplineKind,
    /// Assigned [`NodeId`] in `0..num_terminals`.
    pub node: NodeId,
}

/// Compiled branch between two nodes with optional synthesized flow node.
#[derive(Clone, Debug, PartialEq)]
pub struct VaBranch {
    /// Branch identifier.
    pub id: BranchId,
    /// Optional explicit branch name from `branch (p, n) name;`.
    pub name: Option<String>,
    /// Positive node.
    pub pos: NodeId,
    /// Negative node (may be the implicit ground node).
    pub neg: NodeId,
    /// Branch physical discipline.
    pub discipline: DisciplineKind,
    /// Synthesized flow node `f` if this branch receives voltage contributions `V(...) <+ ...`
    /// or is probed via `I(...)`.
    pub flow_node: Option<NodeId>,
    /// Default scaling resistance `r_ref` (`Ω`) for `flow_node`.
    pub r_ref: f64,
    /// Optional hoisted `Init` SSA [`ValueId`] computing linear resistance `R` at instantiation
    /// time so instance overrides of `R` automatically update `r_ref`.
    pub r_ref_init: Option<ValueId>,
}

/// Runtime value of a module parameter.
#[derive(Clone, Debug, PartialEq)]
pub enum ParamValue {
    /// Real (`f64`) parameter value.
    Real(f64),
    /// Integer (`i64`) parameter value.
    Int(i64),
    /// String parameter value.
    Str(String),
}

/// Evaluated endpoint of a parameter `from`/`exclude` bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ParamBoundVal {
    /// Negative infinity `-inf`.
    NegInf,
    /// Positive infinity `+inf`.
    PosInf,
    /// Finite numeric bound.
    Finite(f64),
}

/// Lowered parameter range constraint (`from` or `exclude`).
#[derive(Clone, Debug, PartialEq)]
pub struct ParamBoundIr {
    /// `From` (allowed range) or `Exclude` (forbidden value/range).
    pub kind: BoundKind,
    /// Lower endpoint (or exact excluded value when `is_single` is true).
    pub lower: ParamBoundVal,
    /// Inclusive lower bound (`[`).
    pub lower_inclusive: bool,
    /// Upper endpoint.
    pub upper: ParamBoundVal,
    /// Inclusive upper bound (`]`).
    pub upper_inclusive: bool,
    /// True for single-value `exclude x`.
    pub is_single: bool,
    /// Source span of the bound clause.
    pub span: Span,
}

/// Compiled parameter or localparam declaration.
#[derive(Clone, Debug, PartialEq)]
pub struct VaParamDecl {
    /// Parameter identifier.
    pub id: ParamId,
    /// Parameter name.
    pub name: String,
    /// Parameter scalar type.
    pub ty: ParamType,
    /// True when declared via `localparam` (cannot be overridden by callers).
    pub is_local: bool,
    /// Evaluated default value.
    pub default: ParamValue,
    /// Range constraints (`from` / `exclude`) checked on defaults and overrides.
    pub bounds: Vec<ParamBoundIr>,
    /// Source span.
    pub span: Span,
}

/// Parameter alias mapping (`aliasparam alias = target;`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VaParamAlias {
    /// Alias identifier.
    pub alias: String,
    /// Target parameter identifier.
    pub target: ParamId,
}

/// Noise source spectrum kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum VaNoiseKind {
    /// Frequency-independent white noise (`white_noise(psd, label)`).
    White,
    /// Frequency-dependent flicker noise (`flicker_noise(psd_1hz, exp, label)`).
    Flicker,
}

/// Noise contributor metadata extracted during lowering.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VaNoiseDecl {
    /// Noise contributor identifier.
    pub id: NoiseId,
    /// White or flicker noise.
    pub kind: VaNoiseKind,
    /// Human-readable contributor label (e.g., `"shot"`, `"ch_th"`, `"flicker"`).
    pub label: String,
    /// Node pair `[a, b]` across which the equivalent noise current is injected.
    /// For voltage noise on a flow branch, this is `[flow_node, ground]`.
    pub terminals: [NodeId; 2],
    /// If `Some(br)`, this noise originates from a voltage contribution on flow branch `br`
    /// and its PSD is divided by `r_ref * r_ref` at evaluation time.
    pub flow_branch: Option<BranchId>,
}

/// SPICE-compatible voltage limiting algorithm requested via `$limit(...)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum LimitKind {
    /// SPICE `pnjlim(vnew, vold, vt, vcrit)` PN-junction exponential limiter.
    PnjLim,
    /// SPICE `fetlim(vnew, vold, vto)` MOSFET gate-source limiter.
    FetLim,
    /// SPICE `limvds(vnew, vold)` MOSFET drain-source limiter.
    LimVds,
}

/// Extracted `$limit(V(pos, neg), ...)` voltage-limiting hook.
#[derive(Clone, Debug, PartialEq)]
pub struct VaLimitHook {
    /// Limiter algorithm.
    pub kind: LimitKind,
    /// Positive node of the limited branch.
    pub pos: NodeId,
    /// Negative node of the limited branch.
    pub neg: NodeId,
    /// Optional hoisted `Init` value for the first limiter parameter (e.g., `vt` or `vto`).
    pub arg1_init: Option<ValueId>,
    /// Optional hoisted `Init` value for the second limiter parameter (e.g., `vcrit`).
    pub arg2_init: Option<ValueId>,
    /// Fallback literal for `arg1` when not an init SSA value.
    pub arg1_fallback: f64,
    /// Fallback literal for `arg2` when not an init SSA value.
    pub arg2_fallback: f64,
    /// Source span.
    pub span: Span,
}

/// Unary operations on differentiable real values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UnaryRealOp {
    /// `-x`
    Neg,
    /// `abs(x)`
    Abs,
    /// `sqrt(x)`
    Sqrt,
    /// `exp(x)`
    Exp,
    /// `expm1(x)`
    Expm1,
    /// `limexp(x)`
    Limexp,
    /// `ln(x)`
    Ln,
    /// `ln1p(x)`
    Ln1p,
    /// `log10(x)`
    Log10,
    /// `sin(x)`
    Sin,
    /// `cos(x)`
    Cos,
    /// `tan(x)`
    Tan,
    /// `asin(x)`
    Asin,
    /// `acos(x)`
    Acos,
    /// `atan(x)`
    Atan,
    /// `sinh(x)`
    Sinh,
    /// `cosh(x)`
    Cosh,
    /// `tanh(x)`
    Tanh,
    /// `asinh(x)`
    Asinh,
    /// `acosh(x)`
    Acosh,
    /// `atanh(x)`
    Atanh,
    /// `floor(x)`
    Floor,
    /// `ceil(x)`
    Ceil,
}

/// Binary operations on differentiable real values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinaryRealOp {
    /// `a + b`
    Add,
    /// `a - b`
    Sub,
    /// `a * b`
    Mul,
    /// `a / b`
    Div,
    /// `pow(a, b)` / `a ** b`
    Pow,
    /// `min(a, b)`
    Min,
    /// `max(a, b)`
    Max,
    /// `hypot(a, b)`
    Hypot,
    /// `atan2(a, b)`
    Atan2,
    /// Smooth positive part `0.5 * (a + sqrt(a^2 + b^2))`
    SmoothPos,
}

/// Unary operations on 64-bit integer values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UnaryIntOp {
    /// `-x`
    Neg,
    /// `~x`
    BitNot,
    /// `abs(x)`
    Abs,
}

/// Binary operations on 64-bit integer values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinaryIntOp {
    /// `a + b`
    Add,
    /// `a - b`
    Sub,
    /// `a * b`
    Mul,
    /// `a / b`
    Div,
    /// `a % b`
    Rem,
    /// `a & b`
    BitAnd,
    /// `a | b`
    BitOr,
    /// `a ^ b`
    BitXor,
    /// `a << b`
    Shl,
    /// `a >> b`
    Shr,
    /// `min(a, b)`
    Min,
    /// `max(a, b)`
    Max,
}

/// Ordering/equality comparison operator.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CmpOp {
    /// `==`
    Eq,
    /// `!=`
    Ne,
    /// `<`
    Lt,
    /// `<=`
    Le,
    /// `>`
    Gt,
    /// `>=`
    Ge,
}

/// Single IR operation.
#[derive(Clone, Debug, PartialEq)]
pub enum Op {
    /// Real literal constant.
    ConstReal(f64),
    /// Integer literal constant.
    ConstInt(i64),
    /// Boolean literal constant.
    ConstBool(bool),
    /// Read a real parameter value.
    ParamReal(ParamId),
    /// Read an integer parameter value.
    ParamInt(ParamId),
    /// `$param_given(P)` — `true` if `P` was explicitly overridden at instantiation.
    ParamGiven(ParamId),
    /// `$temperature` in kelvin.
    Temperature,
    /// `$vt` thermal voltage `k_B * $temperature / q` in volts.
    Vt,
    /// `$vt(T)` thermal voltage at explicit temperature `T` (K).
    VtAt(ValueId),
    /// `$mfactor` instance multiplicity factor (default `1.0`).
    Mfactor,
    /// `$abstime` simulation time (default `0.0`).
    Abstime,
    /// True only during scalar `noise_sources` evaluation; false during `load`/`stored`.
    IsNoiseEval,
    /// Potential difference `V(pos) - V(neg)` (or `Temp(pos) - Temp(neg)`).
    NodeDiff {
        /// Positive node.
        pos: NodeId,
        /// Negative node.
        neg: NodeId,
    },
    /// Flow variable `I(branch) = u_f / r_ref` for a synthesized flow branch.
    BranchFlow(BranchId),
    /// Read a mutable local slot.
    LoadLocal(LocalId),
    /// Write a mutable local slot.
    StoreLocal {
        /// Destination local slot.
        local: LocalId,
        /// Source SSA value.
        value: ValueId,
    },
    /// Convert integer SSA value to real.
    IntToReal(ValueId),
    /// Truncate real SSA value to integer.
    RealToInt(ValueId),
    /// Convert real/int/bool SSA value to boolean (`!= 0`).
    ToBool(ValueId),
    /// Convert boolean SSA value to integer (`0` or `1`).
    BoolToInt(ValueId),
    /// Convert boolean SSA value to real (`0.0` or `1.0`).
    BoolToReal(ValueId),
    /// Unary real operation.
    UnaryReal(UnaryRealOp, ValueId),
    /// Binary real operation.
    BinaryReal(BinaryRealOp, ValueId, ValueId),
    /// Unary integer operation.
    UnaryInt(UnaryIntOp, ValueId),
    /// Binary integer operation.
    BinaryInt(BinaryIntOp, ValueId, ValueId),
    /// Compare two real SSA values (by primal value).
    CmpReal(CmpOp, ValueId, ValueId),
    /// Compare two integer SSA values.
    CmpInt(CmpOp, ValueId, ValueId),
    /// Logical negation of a boolean SSA value.
    BoolNot(ValueId),
    /// Structured conditional branch: if `!cond`, jump to instruction index `target`.
    IfFalseJump {
        /// Boolean condition value.
        cond: ValueId,
        /// Instruction index to jump to when `cond` is false.
        target: u32,
    },
    /// Unconditional structured jump to instruction index `target`.
    Jump {
        /// Destination instruction index.
        target: u32,
    },
    /// Mark entry of a structured loop with bounded iteration guard.
    LoopBegin {
        /// Maximum allowed loop iterations before returning a domain failure (`None`).
        max_iters: u32,
    },
    /// Exit the innermost structured loop if `cond` is true, jumping to `exit_target`.
    LoopBreakIf {
        /// Boolean exit condition.
        cond: ValueId,
        /// Instruction index immediately following the matching `LoopEnd`.
        exit_target: u32,
    },
    /// End of a structured loop; decrements iteration budget and jumps back to `begin_target`.
    LoopEnd {
        /// Instruction index immediately following the matching `LoopBegin`.
        begin_target: u32,
    },
    /// Stamp resistive current `value` entering `pos` and leaving `neg`.
    ContributeCurrent {
        /// Positive node.
        pos: NodeId,
        /// Negative node.
        neg: NodeId,
        /// Contributed current (`A` or `W`).
        value: ValueId,
    },
    /// Stamp conserved charge `value` on `pos` and `-value` on `neg` (from `ddt(value)`).
    ContributeCharge {
        /// Positive node.
        pos: NodeId,
        /// Negative node.
        neg: NodeId,
        /// Contributed charge (`C` or `J`).
        value: ValueId,
    },
    /// Stamp resistive voltage contribution `value` onto flow branch `branch`.
    ContributeVoltage {
        /// Target flow branch.
        branch: BranchId,
        /// Contributed voltage (`V`).
        value: ValueId,
    },
    /// Stamp magnetic flux / reactive voltage contribution `ddt(value)` onto flow branch `branch`.
    ContributeFlux {
        /// Target flow branch.
        branch: BranchId,
        /// Contributed flux (`Wb`).
        value: ValueId,
    },
    /// Emit a white noise spectral density sample during noise evaluation.
    EmitWhiteNoise {
        /// Noise declaration index.
        noise: NoiseId,
        /// Power spectral density (`A²/Hz` for current branch, `V²/Hz` for voltage branch).
        psd: ValueId,
    },
    /// Emit a flicker noise spectral density sample during noise evaluation.
    EmitFlickerNoise {
        /// Noise declaration index.
        noise: NoiseId,
        /// 1 Hz power spectral density (`A²/Hz` or `V²/Hz`).
        psd_1hz: ValueId,
        /// Frequency exponent `EF`.
        exp: ValueId,
    },
}

/// A single lowered IR instruction with optional destination SSA register and source span.
#[derive(Clone, Debug, PartialEq)]
pub struct Inst {
    /// Destination SSA register (present for value-producing ops, `None` for side effects/CFG).
    pub dst: Option<ValueId>,
    /// Operation payload.
    pub op: Op,
    /// Source span in the Verilog-A file.
    pub span: Span,
}

/// Complete compiled intermediate representation of a Verilog-A `module`.
#[derive(Clone, Debug, PartialEq)]
pub struct VaModuleIr {
    /// Module name.
    pub name: String,
    /// Ordered external ports (`0..ports.len()`).
    pub ports: Vec<VaPort>,
    /// Internal nodes (`ports.len()..ports.len() + internal_nodes.len()`).
    pub internal_nodes: Vec<VaInternalNode>,
    /// True if circuit ground (`0`) is appended as node `total_nodes() - 1`.
    pub uses_ground_reference: bool,
    /// Compiled branches (named and unnamed flow/current branches).
    pub branches: Vec<VaBranch>,
    /// Declared parameters and localparams.
    pub params: Vec<VaParamDecl>,
    /// Parameter aliases (`aliasparam`).
    pub aliases: Vec<VaParamAlias>,
    /// SSA value metadata indexed by `ValueId`.
    pub values: Vec<ValueMeta>,
    /// Mutable local slot metadata indexed by `LocalId`.
    pub locals: Vec<LocalMeta>,
    /// Number of `Init` registers in each type bank `(real, int, bool)`.
    pub init_bank_counts: [usize; 3],
    /// Number of `Bias` registers in each type bank `(real, int, bool)`.
    pub eval_bank_counts: [usize; 3],
    /// Number of local slots in each type bank `(real, int, bool)`.
    pub local_bank_counts: [usize; 3],
    /// Hoisted parameter/geometry/temperature instructions executed once at instantiation.
    pub init_insts: Vec<Inst>,
    /// Bias-dependent instructions executed per operating-point / Jacobian evaluation.
    pub eval_insts: Vec<Inst>,
    /// DC conduction path node pairs `[a, b]` for topology connectivity checks.
    pub paths: Vec<[usize; 2]>,
    /// Junction node pairs `[a, b]` receiving GMIN shunting during Newton continuation.
    pub junctions: Vec<[usize; 2]>,
    /// Extracted noise contributor declarations.
    pub noise_decls: Vec<VaNoiseDecl>,
    /// Extracted `$limit(...)` voltage-limiting hooks.
    pub limit_hooks: Vec<VaLimitHook>,
    /// True if the module contains any reactive (`ddt(...)`) charge or flux contributions.
    pub has_reactive: bool,
}

impl VaModuleIr {
    /// Number of external caller terminals.
    #[must_use]
    pub fn num_terminals(&self) -> usize {
        self.ports.len()
    }

    /// Total number of model nodes `num_terminals + internal_nodes + usize::from(uses_ground_reference)`.
    #[must_use]
    pub fn total_nodes(&self) -> usize {
        self.ports.len() + self.internal_nodes.len() + usize::from(self.uses_ground_reference)
    }

    /// Node index of the implicit ground reference node, if [`Self::uses_ground_reference`] is true.
    #[must_use]
    pub fn ground_node(&self) -> Option<NodeId> {
        self.uses_ground_reference
            .then(|| NodeId((self.total_nodes() - 1) as u32))
    }
}
