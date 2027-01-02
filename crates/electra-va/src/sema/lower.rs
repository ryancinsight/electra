//! AST-to-IR lowering with affine `ddt(...)` splitting, `BiasClass` hoisting,
//! pure `analog function` inlining, and structured CFG emission.

use std::collections::{HashMap, HashSet};

use crate::ast::{
    AnalogFunctionDecl, AssignOp, BinaryOp, BranchAccess, Expr, ExprKind, ModuleDecl, ParamType,
    Stmt, UnaryOp, VarDecl, VarType,
};
use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::ir::{
    BiasClass, BinaryIntOp, BinaryRealOp, BranchId, CmpOp, DEFAULT_MAX_LOOP_ITERS, Inst, LimitKind,
    LocalId, LocalMeta, NodeId, NoiseId, Op, ParamId, UnaryIntOp, UnaryRealOp, VaBranch,
    VaInternalNode, VaLimitHook, VaModuleIr, VaNoiseDecl, VaNoiseKind, VaParamAlias, VaParamDecl,
    VaPort, ValueId, ValueMeta, ValueType,
};
use crate::span::Span;

use super::{DisciplineTable, NetSymbol, branch_discipline, parse_branch_access_args, resolve_net};

/// Affine decomposition of a lowered expression:
/// `static_val + ddt(ddt_val) + sum(noise_terms)`.
#[derive(Clone, Debug)]
struct AffineVal {
    val: ValueId,
    ddt: Option<ValueId>,
    noise: Vec<PendingNoise>,
}

impl AffineVal {
    fn pure(val: ValueId) -> Self {
        Self {
            val,
            ddt: None,
            noise: Vec::new(),
        }
    }
}

#[derive(Clone, Debug)]
enum PendingNoiseKind {
    White { psd: ValueId },
    Flicker { psd_1hz: ValueId, exp: ValueId },
}

#[derive(Clone, Debug)]
struct PendingNoise {
    kind: PendingNoiseKind,
    label: String,
    span: Span,
}

#[derive(Clone, Debug)]
struct VarSlot {
    ty: ValueType,
    slot: LocalId,
    q_slot: Option<LocalId>,
    has_ddt: bool,
    bias: BiasClass,
    const_init_val: Option<ValueId>,
    written_in_eval: bool,
    read_in_eval: bool,
    static_const_zero: bool,
}

pub(crate) struct Lowerer<'a> {
    module: &'a ModuleDecl,
    disciplines: &'a DisciplineTable,
    ports: Vec<VaPort>,
    internal_nodes: Vec<VaInternalNode>,
    uses_ground_reference: bool,
    ground_node: Option<NodeId>,
    net_map: HashMap<String, NetSymbol>,
    branches: Vec<VaBranch>,
    named_branch_map: HashMap<String, usize>,
    unnamed_flow_map: HashMap<(NetSymbol, NetSymbol), usize>,
    params: Vec<VaParamDecl>,
    param_map: HashMap<String, ParamId>,
    aliases: Vec<VaParamAlias>,
    functions: HashMap<String, &'a AnalogFunctionDecl>,

    values: Vec<ValueMeta>,
    locals: Vec<LocalMeta>,
    init_bank_counts: [usize; 3],
    eval_bank_counts: [usize; 3],
    local_bank_counts: [usize; 3],
    init_insts: Vec<Inst>,
    eval_insts: Vec<Inst>,

    scopes: Vec<HashMap<String, VarSlot>>,
    fn_scope_base: usize,
    in_analog_function: bool,
    call_stack: Vec<String>,
    cf_depth: usize,
    cf_bias_depth: usize,

    paths: Vec<[usize; 2]>,
    path_set: HashSet<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    junction_set: HashSet<[usize; 2]>,
    /// Tracks single-branch node pair provenance for SSA values (used to detect diode-like
    /// exponential junctions even when `$limit` is omitted).
    single_branch_dep: Vec<Option<[usize; 2]>>,
    /// True if an SSA value semantically depends on bias voltages/currents/time (distinct from
    /// whether its instruction was placed in `init_insts` vs `eval_insts`).
    val_bias_dep: Vec<bool>,
    exp_branches: HashSet<[usize; 2]>,
    noise_decls: Vec<VaNoiseDecl>,
    limit_hooks: Vec<VaLimitHook>,
    has_reactive: bool,
}

impl<'a> Lowerer<'a> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        module: &'a ModuleDecl,
        disciplines: &'a DisciplineTable,
        ports: Vec<VaPort>,
        internal_nodes: Vec<VaInternalNode>,
        uses_ground_reference: bool,
        ground_node: Option<NodeId>,
        net_map: HashMap<String, NetSymbol>,
        branches: Vec<VaBranch>,
        named_branch_map: HashMap<String, usize>,
        unnamed_flow_map: HashMap<(NetSymbol, NetSymbol), usize>,
        params: Vec<VaParamDecl>,
        param_map: HashMap<String, ParamId>,
        aliases: Vec<VaParamAlias>,
        functions: HashMap<String, &'a AnalogFunctionDecl>,
    ) -> Self {
        Self {
            module,
            disciplines,
            ports,
            internal_nodes,
            uses_ground_reference,
            ground_node,
            net_map,
            branches,
            named_branch_map,
            unnamed_flow_map,
            params,
            param_map,
            aliases,
            functions,
            values: Vec::new(),
            locals: Vec::new(),
            init_bank_counts: [0; 3],
            eval_bank_counts: [0; 3],
            local_bank_counts: [0; 3],
            init_insts: Vec::new(),
            eval_insts: Vec::new(),
            scopes: vec![HashMap::new()],
            fn_scope_base: 0,
            in_analog_function: false,
            call_stack: Vec::new(),
            cf_depth: 0,
            cf_bias_depth: 0,
            paths: Vec::new(),
            path_set: HashSet::new(),
            junctions: Vec::new(),
            junction_set: HashSet::new(),
            single_branch_dep: Vec::new(),
            val_bias_dep: Vec::new(),
            exp_branches: HashSet::new(),
            noise_decls: Vec::new(),
            limit_hooks: Vec::new(),
            has_reactive: false,
        }
    }

    pub(crate) fn lower_branch_r_ref(&mut self, branch: BranchId, r_expr: &Expr) -> Result<()> {
        let av = self.lower_expr(r_expr)?;
        if av.ddt.is_none() && av.noise.is_empty() {
            let rv = self.ensure_real(av.val, r_expr.span)?;
            if self.val_bias(rv) == BiasClass::Init {
                self.branches[branch.0 as usize].r_ref_init = Some(rv);
            }
        }
        Ok(())
    }

    pub(crate) fn lower_module_body(&mut self) -> Result<()> {
        // Record flow-branch paths `[pos, neg]` and `[flow, gnd]`.
        let flow_paths: Vec<([usize; 2], Option<[usize; 2]>)> = self
            .branches
            .iter()
            .filter_map(|br| {
                let f = br.flow_node?;
                let g = self.ground_node?;
                let p_ab = [br.pos.0 as usize, br.neg.0 as usize];
                let p_fg = [f.0 as usize, g.0 as usize];
                Some((p_fg, (p_ab[0] != p_ab[1]).then_some(p_ab)))
            })
            .collect();
        for (p_fg, p_ab) in flow_paths {
            if let Some(ab) = p_ab {
                self.add_path(ab);
            }
            self.add_path(p_fg);
        }

        // Declare module-scope variables.
        for vdecl in &self.module.vars {
            self.declare_vars(vdecl)?;
        }

        // Lower all analog blocks in order.
        for stmt in &self.module.analog_blocks {
            self.lower_stmt(stmt)?;
        }
        Ok(())
    }

    pub(crate) fn finish(mut self) -> VaModuleIr {
        // Promote diode-like exponential paths into junctions (never gate-bulk because gate-bulk
        // is not in `paths`).
        let exp_paths: Vec<[usize; 2]> = self.exp_branches.iter().copied().collect();
        for pair in exp_paths {
            if self.path_set.contains(&canonical_pair(pair)) {
                self.add_junction(pair);
            }
        }
        VaModuleIr {
            name: self.module.name.clone(),
            ports: self.ports,
            internal_nodes: self.internal_nodes,
            uses_ground_reference: self.uses_ground_reference,
            branches: self.branches,
            params: self.params,
            aliases: self.aliases,
            values: self.values,
            locals: self.locals,
            init_bank_counts: self.init_bank_counts,
            eval_bank_counts: self.eval_bank_counts,
            local_bank_counts: self.local_bank_counts,
            init_insts: self.init_insts,
            eval_insts: self.eval_insts,
            paths: self.paths,
            junctions: self.junctions,
            noise_decls: self.noise_decls,
            limit_hooks: self.limit_hooks,
            has_reactive: self.has_reactive,
        }
    }
}

fn canonical_pair([a, b]: [usize; 2]) -> [usize; 2] {
    if a <= b { [a, b] } else { [b, a] }
}

pub(super) fn unary_math_op(name: &str) -> Option<UnaryRealOp> {
    Some(match name {
        "abs" => UnaryRealOp::Abs,
        "sqrt" => UnaryRealOp::Sqrt,
        "exp" => UnaryRealOp::Exp,
        "expm1" => UnaryRealOp::Expm1,
        "limexp" => UnaryRealOp::Limexp,
        "ln" => UnaryRealOp::Ln,
        "ln1p" => UnaryRealOp::Ln1p,
        "log" | "log10" => UnaryRealOp::Log10,
        "sin" => UnaryRealOp::Sin,
        "cos" => UnaryRealOp::Cos,
        "tan" => UnaryRealOp::Tan,
        "asin" => UnaryRealOp::Asin,
        "acos" => UnaryRealOp::Acos,
        "atan" => UnaryRealOp::Atan,
        "sinh" => UnaryRealOp::Sinh,
        "cosh" => UnaryRealOp::Cosh,
        "tanh" => UnaryRealOp::Tanh,
        "asinh" => UnaryRealOp::Asinh,
        "acosh" => UnaryRealOp::Acosh,
        "atanh" => UnaryRealOp::Atanh,
        "floor" => UnaryRealOp::Floor,
        "ceil" => UnaryRealOp::Ceil,
        _ => return None,
    })
}

pub(super) fn binary_math_op(name: &str) -> Option<BinaryRealOp> {
    Some(match name {
        "pow" => BinaryRealOp::Pow,
        "min" => BinaryRealOp::Min,
        "max" => BinaryRealOp::Max,
        "hypot" => BinaryRealOp::Hypot,
        "atan2" => BinaryRealOp::Atan2,
        "smooth_pos" => BinaryRealOp::SmoothPos,
        _ => return None,
    })
}

fn collect_assigned_vars(stmt: &Stmt, out: &mut HashSet<String>) {
    match stmt {
        Stmt::Block { stmts, .. } => {
            for s in stmts {
                collect_assigned_vars(s, out);
            }
        }
        Stmt::Assign { target, .. } => {
            out.insert(target.clone());
        }
        Stmt::If {
            then_branch,
            else_branch,
            ..
        } => {
            collect_assigned_vars(then_branch, out);
            if let Some(eb) = else_branch {
                collect_assigned_vars(eb, out);
            }
        }
        Stmt::While { body, .. } => collect_assigned_vars(body, out),
        Stmt::For {
            init, step, body, ..
        } => {
            if let Some(i) = init {
                collect_assigned_vars(i, out);
            }
            if let Some(s) = step {
                collect_assigned_vars(s, out);
            }
            collect_assigned_vars(body, out);
        }
        Stmt::Case { arms, default, .. } => {
            for (_, b) in arms {
                collect_assigned_vars(b, out);
            }
            if let Some(d) = default {
                collect_assigned_vars(d, out);
            }
        }
        Stmt::Contribute { .. } | Stmt::ExprStmt { .. } | Stmt::Empty { .. } => {}
    }
}

fn propagate_ddt_vars_stmt(stmt: &Stmt, ddt_vars: &mut HashSet<String>) {
    match stmt {
        Stmt::Block { vars, stmts, .. } => {
            for vd in vars {
                for d in &vd.decls {
                    if let Some(init) = &d.init
                        && expr_references_ddt(init, ddt_vars)
                    {
                        ddt_vars.insert(d.name.clone());
                    }
                }
            }
            for s in stmts {
                propagate_ddt_vars_stmt(s, ddt_vars);
            }
        }
        Stmt::Assign { target, value, .. } => {
            if expr_references_ddt(value, ddt_vars) {
                ddt_vars.insert(target.clone());
            }
        }
        Stmt::If {
            then_branch,
            else_branch,
            ..
        } => {
            propagate_ddt_vars_stmt(then_branch, ddt_vars);
            if let Some(eb) = else_branch {
                propagate_ddt_vars_stmt(eb, ddt_vars);
            }
        }
        Stmt::While { body, .. } => propagate_ddt_vars_stmt(body, ddt_vars),
        Stmt::For {
            init, step, body, ..
        } => {
            if let Some(i) = init {
                propagate_ddt_vars_stmt(i, ddt_vars);
            }
            if let Some(s) = step {
                propagate_ddt_vars_stmt(s, ddt_vars);
            }
            propagate_ddt_vars_stmt(body, ddt_vars);
        }
        Stmt::Case { arms, default, .. } => {
            for (_, b) in arms {
                propagate_ddt_vars_stmt(b, ddt_vars);
            }
            if let Some(d) = default {
                propagate_ddt_vars_stmt(d, ddt_vars);
            }
        }
        Stmt::Contribute { .. } | Stmt::ExprStmt { .. } | Stmt::Empty { .. } => {}
    }
}

fn expr_references_ddt(expr: &Expr, ddt_vars: &HashSet<String>) -> bool {
    match &expr.kind {
        ExprKind::Ident(name) => ddt_vars.contains(name),
        ExprKind::Unary { expr: inner, .. } => expr_references_ddt(inner, ddt_vars),
        ExprKind::Binary { lhs, rhs, .. } => {
            expr_references_ddt(lhs, ddt_vars) || expr_references_ddt(rhs, ddt_vars)
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            expr_references_ddt(cond, ddt_vars)
                || expr_references_ddt(then_expr, ddt_vars)
                || expr_references_ddt(else_expr, ddt_vars)
        }
        ExprKind::Call { callee, args } => {
            callee == "ddt" || args.iter().any(|a| expr_references_ddt(a, ddt_vars))
        }
        ExprKind::SysCall { args, .. } => args.iter().any(|a| expr_references_ddt(a, ddt_vars)),
        _ => false,
    }
}

mod affine;
mod branches;
mod calls;
mod control;
mod devices;
mod expressions;
mod functions;
mod registers;
mod selection;
mod statements;
