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

    fn bank_slot(ty: ValueType) -> usize {
        match ty {
            ValueType::Real => 0,
            ValueType::Int => 1,
            ValueType::Bool => 2,
        }
    }

    fn val_meta(&self, id: ValueId) -> ValueMeta {
        self.values[id.0 as usize]
    }

    fn val_type(&self, id: ValueId) -> ValueType {
        self.values[id.0 as usize].ty
    }

    fn val_bias(&self, id: ValueId) -> BiasClass {
        self.values[id.0 as usize].bias
    }

    fn alloc_local(&mut self, name: impl Into<String>, ty: ValueType) -> LocalId {
        let bank = Self::bank_slot(ty);
        let bank_index = self.local_bank_counts[bank] as u32;
        self.local_bank_counts[bank] += 1;
        let id = LocalId(self.locals.len() as u32);
        self.locals.push(LocalMeta {
            name: name.into(),
            ty,
            bank_index,
        });
        id
    }

    fn val_is_bias_dep(&self, id: ValueId) -> bool {
        self.val_bias_dep[id.0 as usize]
    }

    fn op_is_bias_dep(&self, op: &Op) -> bool {
        match op {
            Op::ConstReal(_)
            | Op::ConstInt(_)
            | Op::ConstBool(_)
            | Op::ParamReal(_)
            | Op::ParamInt(_)
            | Op::ParamGiven(_)
            | Op::Temperature
            | Op::Vt
            | Op::Mfactor => false,
            Op::NodeDiff { .. } | Op::BranchFlow(_) | Op::Abstime | Op::IsNoiseEval => true,
            Op::VtAt(a)
            | Op::IntToReal(a)
            | Op::RealToInt(a)
            | Op::ToBool(a)
            | Op::BoolToInt(a)
            | Op::BoolToReal(a)
            | Op::UnaryReal(_, a)
            | Op::UnaryInt(_, a)
            | Op::BoolNot(a) => self.val_is_bias_dep(*a),
            Op::BinaryReal(_, a, b)
            | Op::BinaryInt(_, a, b)
            | Op::CmpReal(_, a, b)
            | Op::CmpInt(_, a, b) => self.val_is_bias_dep(*a) || self.val_is_bias_dep(*b),
            Op::LoadLocal(_) => true,
            _ => false,
        }
    }

    fn emit_val(
        &mut self,
        ty: ValueType,
        bias: BiasClass,
        op: Op,
        span: Span,
        branch_dep: Option<[usize; 2]>,
    ) -> ValueId {
        let dep = self.op_is_bias_dep(&op);
        self.emit_val_with_dep(ty, bias, dep, op, span, branch_dep)
    }

    fn emit_val_with_dep(
        &mut self,
        ty: ValueType,
        placement_bias: BiasClass,
        semantically_bias_dep: bool,
        op: Op,
        span: Span,
        branch_dep: Option<[usize; 2]>,
    ) -> ValueId {
        // Only hoist into `init_insts` at top-level unconditional control flow (`cf_depth == 0`).
        let effective_bias = if self.cf_depth == 0 && placement_bias == BiasClass::Init {
            BiasClass::Init
        } else {
            BiasClass::Bias
        };
        let bank = Self::bank_slot(ty);
        let bank_index = match effective_bias {
            BiasClass::Init => {
                let idx = self.init_bank_counts[bank] as u32;
                self.init_bank_counts[bank] += 1;
                idx
            }
            BiasClass::Bias => {
                let idx = self.eval_bank_counts[bank] as u32;
                self.eval_bank_counts[bank] += 1;
                idx
            }
        };
        let id = ValueId(self.values.len() as u32);
        self.values.push(ValueMeta {
            ty,
            bias: effective_bias,
            bank_index,
        });
        self.single_branch_dep.push(branch_dep);
        self.val_bias_dep.push(semantically_bias_dep);
        let inst = Inst {
            dst: Some(id),
            op,
            span,
        };
        match effective_bias {
            BiasClass::Init => self.init_insts.push(inst),
            BiasClass::Bias => self.eval_insts.push(inst),
        }
        id
    }

    fn emit_effect(&mut self, to_init: bool, op: Op, span: Span) -> usize {
        let inst = Inst {
            dst: None,
            op,
            span,
        };
        if to_init && self.cf_depth == 0 {
            let idx = self.init_insts.len();
            self.init_insts.push(inst);
            idx
        } else {
            let idx = self.eval_insts.len();
            self.eval_insts.push(inst);
            idx
        }
    }

    fn const_real(&mut self, v: f64, span: Span) -> ValueId {
        self.emit_val(
            ValueType::Real,
            BiasClass::Init,
            Op::ConstReal(v),
            span,
            None,
        )
    }

    fn const_int(&mut self, v: i64, span: Span) -> ValueId {
        self.emit_val(ValueType::Int, BiasClass::Init, Op::ConstInt(v), span, None)
    }

    fn const_bool(&mut self, v: bool, span: Span) -> ValueId {
        self.emit_val(
            ValueType::Bool,
            BiasClass::Init,
            Op::ConstBool(v),
            span,
            None,
        )
    }

    fn ensure_real(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        let dep = self.val_is_bias_dep(v);
        match meta.ty {
            ValueType::Real => Ok(v),
            ValueType::Int => Ok(self.emit_val_with_dep(
                ValueType::Real,
                meta.bias,
                dep,
                Op::IntToReal(v),
                span,
                None,
            )),
            ValueType::Bool => Ok(self.emit_val_with_dep(
                ValueType::Real,
                meta.bias,
                dep,
                Op::BoolToReal(v),
                span,
                None,
            )),
        }
    }

    fn ensure_int(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        match meta.ty {
            ValueType::Int => Ok(v),
            ValueType::Real => {
                Ok(self.emit_val(ValueType::Int, meta.bias, Op::RealToInt(v), span, None))
            }
            ValueType::Bool => {
                Ok(self.emit_val(ValueType::Int, meta.bias, Op::BoolToInt(v), span, None))
            }
        }
    }

    fn ensure_bool(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        match meta.ty {
            ValueType::Bool => Ok(v),
            ValueType::Real | ValueType::Int => {
                Ok(self.emit_val(ValueType::Bool, meta.bias, Op::ToBool(v), span, None))
            }
        }
    }

    fn combine_bias(&self, a: ValueId, b: ValueId) -> BiasClass {
        if self.val_bias(a) == BiasClass::Init && self.val_bias(b) == BiasClass::Init {
            BiasClass::Init
        } else {
            BiasClass::Bias
        }
    }

    fn combine_branch_dep(&self, a: ValueId, b: ValueId) -> Option<[usize; 2]> {
        let da = self.single_branch_dep[a.0 as usize];
        let db = self.single_branch_dep[b.0 as usize];
        match (da, db) {
            (Some(p), None) | (None, Some(p)) => Some(p),
            (Some(p1), Some(p2)) if p1 == p2 => Some(p1),
            _ => None,
        }
    }

    fn add_path(&mut self, pair: [usize; 2]) {
        if pair[0] == pair[1] {
            return;
        }
        let canon = canonical_pair(pair);
        if self.path_set.insert(canon) {
            self.paths.push(pair);
        }
    }

    fn add_junction(&mut self, pair: [usize; 2]) {
        if pair[0] == pair[1] {
            return;
        }
        let canon = canonical_pair(pair);
        if self.junction_set.insert(canon) {
            self.junctions.push(pair);
        }
    }

    fn lookup_var(&self, name: &str) -> Option<(usize, VarSlot)> {
        for (idx, scope) in self
            .scopes
            .iter()
            .enumerate()
            .skip(self.fn_scope_base)
            .rev()
        {
            if let Some(slot) = scope.get(name) {
                return Some((idx, slot.clone()));
            }
        }
        None
    }

    fn lookup_var_mut(&mut self, name: &str) -> Option<&mut VarSlot> {
        let base = self.fn_scope_base;
        for scope in self.scopes[base..].iter_mut().rev() {
            if let Some(slot) = scope.get_mut(name) {
                return Some(slot);
            }
        }
        None
    }

    fn declare_vars(&mut self, vdecl: &VarDecl) -> Result<()> {
        let ty = match vdecl.ty {
            VarType::Real => ValueType::Real,
            VarType::Integer => ValueType::Int,
        };
        for item in &vdecl.decls {
            let local = self.alloc_local(&item.name, ty);
            let mut slot = VarSlot {
                ty,
                slot: local,
                q_slot: None,
                has_ddt: false,
                bias: BiasClass::Init,
                const_init_val: None,
                written_in_eval: false,
                read_in_eval: false,
                static_const_zero: self.cf_depth == 0 && ty == ValueType::Real,
            };
            if let Some(init_expr) = &item.init {
                let av = self.lower_expr(init_expr)?;
                if !av.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        init_expr.span,
                        "noise operators cannot be stored in variable initializers",
                    ));
                }
                let val = match ty {
                    ValueType::Real => self.ensure_real(av.val, init_expr.span)?,
                    ValueType::Int => {
                        if av.ddt.is_some() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                init_expr.span,
                                "cannot assign `ddt(...)` expression to integer variable",
                            ));
                        }
                        self.ensure_int(av.val, init_expr.span)?
                    }
                    ValueType::Bool => unreachable!(),
                };
                let v_bias = self.val_bias(val);
                let v_is_bias_dep = self.val_is_bias_dep(val);
                let to_init = self.cf_depth == 0 && v_bias == BiasClass::Init && av.ddt.is_none();
                self.emit_effect(to_init, Op::StoreLocal { local, value: val }, item.span);
                slot.static_const_zero = ty == ValueType::Real && self.is_const_zero(val);
                if let Some(q) = av.ddt {
                    let ql = self.alloc_local(format!("{}$ddt", item.name), ValueType::Real);
                    self.emit_effect(
                        false,
                        Op::StoreLocal {
                            local: ql,
                            value: q,
                        },
                        item.span,
                    );
                    slot.q_slot = Some(ql);
                    slot.has_ddt = true;
                    slot.bias = BiasClass::Bias;
                    slot.written_in_eval = true;
                } else if to_init {
                    slot.const_init_val = Some(val);
                    slot.bias = BiasClass::Init;
                } else {
                    slot.bias = if self.cf_bias_depth > 0 || v_is_bias_dep {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    };
                    slot.written_in_eval = true;
                }
            }
            self.scopes
                .last_mut()
                .expect("at least one lexical scope")
                .insert(item.name.clone(), slot);
        }
        Ok(())
    }

    fn lower_stmt(&mut self, stmt: &Stmt) -> Result<()> {
        match stmt {
            Stmt::Empty { .. } => Ok(()),
            Stmt::Block { vars, stmts, .. } => {
                if !vars.is_empty() {
                    self.scopes.push(HashMap::new());
                    for vd in vars {
                        self.declare_vars(vd)?;
                    }
                    for s in stmts {
                        self.lower_stmt(s)?;
                    }
                    self.scopes.pop();
                } else {
                    for s in stmts {
                        self.lower_stmt(s)?;
                    }
                }
                Ok(())
            }
            Stmt::Assign {
                target,
                op,
                value,
                span,
            } => self.lower_assign(target, *op, value, *span),
            Stmt::Contribute {
                nature,
                target,
                value,
                span,
            } => {
                if self.in_analog_function {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        *span,
                        "branch contribution `<+` is not allowed inside a pure `analog function`",
                    ));
                }
                self.lower_contribute(nature, target, value, *span)
            }
            Stmt::If {
                cond,
                then_branch,
                else_branch,
                span,
            } => self.lower_if(cond, then_branch, else_branch.as_deref(), *span),
            Stmt::While { cond, body, span } => self.lower_while(cond, body, *span),
            Stmt::For {
                init,
                cond,
                step,
                body,
                span,
            } => self.lower_for(init.as_deref(), cond.as_ref(), step.as_deref(), body, *span),
            Stmt::Case {
                expr,
                arms,
                default,
                span,
            } => self.lower_case(expr, arms, default.as_deref(), *span),
            Stmt::ExprStmt { expr, .. } => {
                if let ExprKind::SysCall { name, .. } = &expr.kind
                    && matches!(
                        name.as_str(),
                        "bound_step"
                            | "strobe"
                            | "display"
                            | "write"
                            | "warning"
                            | "debug"
                            | "discontinuity"
                            | "finish"
                    )
                {
                    return Ok(());
                }
                let _ = self.lower_expr(expr)?;
                Ok(())
            }
        }
    }

    fn lower_assign(&mut self, target: &str, op: AssignOp, value: &Expr, span: Span) -> Result<()> {
        let Some((scope_idx, var_before)) = self.lookup_var(target) else {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("assignment to undeclared variable `{target}`"),
            ));
        };

        let rhs = self.lower_expr(value)?;
        if !rhs.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "noise operators cannot be assigned to scalar variables",
            ));
        }

        let combined = match op {
            AssignOp::Assign => rhs,
            AssignOp::AddAssign
            | AssignOp::SubAssign
            | AssignOp::MulAssign
            | AssignOp::DivAssign => {
                let lhs = self.read_var_affine(scope_idx, target, &var_before, span);
                let bop = match op {
                    AssignOp::AddAssign => BinaryOp::Add,
                    AssignOp::SubAssign => BinaryOp::Sub,
                    AssignOp::MulAssign => BinaryOp::Mul,
                    AssignOp::DivAssign => BinaryOp::Div,
                    AssignOp::Assign => unreachable!(),
                };
                self.combine_binary_affine(bop, lhs, rhs, span)?
            }
        };

        let val = match var_before.ty {
            ValueType::Real => self.ensure_real(combined.val, span)?,
            ValueType::Int => {
                if combined.ddt.is_some() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        format!("cannot assign `ddt(...)` to integer variable `{target}`"),
                    ));
                }
                self.ensure_int(combined.val, span)?
            }
            ValueType::Bool => self.ensure_bool(combined.val, span)?,
        };

        let val_bias = self.val_bias(val);
        let to_init = self.cf_depth == 0
            && !var_before.written_in_eval
            && !var_before.read_in_eval
            && val_bias == BiasClass::Init
            && combined.ddt.is_none()
            && var_before.q_slot.is_none();

        self.emit_effect(
            to_init,
            Op::StoreLocal {
                local: var_before.slot,
                value: val,
            },
            span,
        );

        let mut new_q_slot = var_before.q_slot;
        let has_ddt = if let Some(qv) = combined.ddt {
            let ql = match new_q_slot {
                Some(ql) => ql,
                None => {
                    let ql = self.alloc_local(format!("{target}$ddt"), ValueType::Real);
                    new_q_slot = Some(ql);
                    ql
                }
            };
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: qv,
                },
                span,
            );
            true
        } else {
            if let Some(ql) = new_q_slot {
                let z = self.const_real(0.0, span);
                self.emit_effect(
                    false,
                    Op::StoreLocal {
                        local: ql,
                        value: z,
                    },
                    span,
                );
            }
            false
        };

        let val_is_bias = self.val_is_bias_dep(val);
        let val_is_zero = var_before.ty == ValueType::Real && self.is_const_zero(val);
        let var_mut = self.scopes[scope_idx]
            .get_mut(target)
            .expect("variable exists in scope");
        var_mut.q_slot = new_q_slot;
        var_mut.has_ddt = has_ddt;
        var_mut.static_const_zero = val_is_zero;
        if to_init {
            var_mut.bias = BiasClass::Init;
            var_mut.const_init_val = Some(val);
        } else {
            var_mut.bias = if self.cf_bias_depth > 0 || val_is_bias || has_ddt {
                BiasClass::Bias
            } else {
                BiasClass::Init
            };
            var_mut.const_init_val = None;
            var_mut.written_in_eval = true;
        }
        Ok(())
    }

    fn lower_contribute(
        &mut self,
        nature: &str,
        target: &BranchAccess,
        value: &Expr,
        span: Span,
    ) -> Result<()> {
        let is_potential = self.disciplines.potential_kind(nature).is_some();
        let is_flow = self.disciplines.flow_kind(nature).is_some();
        if !is_potential && !is_flow {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("unknown contribution accessor `{nature}`"),
            ));
        }

        let av = self.lower_expr(value)?;
        let static_val = self.ensure_real(av.val, span)?;

        if is_flow {
            let (pos, neg, _disc) = self.resolve_branch_nodes(target, span)?;
            if !self.is_const_zero(static_val) {
                self.add_path([pos.0 as usize, neg.0 as usize]);
                self.emit_effect(
                    false,
                    Op::ContributeCurrent {
                        pos,
                        neg,
                        value: static_val,
                    },
                    span,
                );
            }
            if let Some(qv) = av.ddt {
                self.has_reactive = true;
                self.emit_effect(
                    false,
                    Op::ContributeCharge {
                        pos,
                        neg,
                        value: qv,
                    },
                    span,
                );
            }
            for n in av.noise {
                self.emit_noise_term(n, [pos, neg], None);
            }
        } else {
            // Potential (voltage) contribution on a flow branch `br`.
            let (br_id, flipped) = self.resolve_flow_branch(target, span)?;
            let sign_val = |this: &mut Self, v: ValueId| -> ValueId {
                if flipped {
                    let dep = this.single_branch_dep[v.0 as usize];
                    this.emit_val(
                        ValueType::Real,
                        this.val_bias(v),
                        Op::UnaryReal(UnaryRealOp::Neg, v),
                        span,
                        dep,
                    )
                } else {
                    v
                }
            };
            let s_val = sign_val(self, static_val);
            if !self.is_const_zero(s_val) {
                self.emit_effect(
                    false,
                    Op::ContributeVoltage {
                        branch: br_id,
                        value: s_val,
                    },
                    span,
                );
            }
            if let Some(qv) = av.ddt {
                self.has_reactive = true;
                let q_signed = sign_val(self, qv);
                self.emit_effect(
                    false,
                    Op::ContributeFlux {
                        branch: br_id,
                        value: q_signed,
                    },
                    span,
                );
            }
            let br = &self.branches[br_id.0 as usize];
            let f_node = br.flow_node.expect("flow branch has flow node");
            let g_node = self.ground_node.expect("flow branch has ground node");
            for n in av.noise {
                self.emit_noise_term(n, [f_node, g_node], Some(br_id));
            }
        }
        Ok(())
    }

    fn emit_noise_term(
        &mut self,
        n: PendingNoise,
        terminals: [NodeId; 2],
        flow_branch: Option<BranchId>,
    ) {
        let id = NoiseId(self.noise_decls.len() as u32);
        let kind = match n.kind {
            PendingNoiseKind::White { .. } => VaNoiseKind::White,
            PendingNoiseKind::Flicker { .. } => VaNoiseKind::Flicker,
        };
        self.noise_decls.push(VaNoiseDecl {
            id,
            kind,
            label: n.label,
            terminals,
            flow_branch,
        });
        match n.kind {
            PendingNoiseKind::White { psd } => {
                self.emit_effect(false, Op::EmitWhiteNoise { noise: id, psd }, n.span);
            }
            PendingNoiseKind::Flicker { psd_1hz, exp } => {
                self.emit_effect(
                    false,
                    Op::EmitFlickerNoise {
                        noise: id,
                        psd_1hz,
                        exp,
                    },
                    n.span,
                );
            }
        }
    }

    fn is_const_zero(&self, v: ValueId) -> bool {
        let meta = self.val_meta(v);
        if meta.bias == BiasClass::Init {
            self.init_insts
                .iter()
                .find(|i| i.dst == Some(v))
                .is_some_and(|i| matches!(i.op, Op::ConstReal(x) if x == 0.0))
        } else {
            self.eval_insts
                .iter()
                .find(|i| i.dst == Some(v))
                .is_some_and(|i| matches!(i.op, Op::ConstReal(x) if x == 0.0))
        }
    }

    fn lower_if(
        &mut self,
        cond: &Expr,
        then_branch: &Stmt,
        else_branch: Option<&Stmt>,
        span: Span,
    ) -> Result<()> {
        let cond_av = self.lower_expr(cond)?;
        if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "condition of `if` statement cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cond_bool = self.ensure_bool(cond_av.val, cond.span)?;
        let cond_is_bias = self.val_is_bias_dep(cond_bool);

        // Pre-clear const_init_val and mark written_in_eval for variables assigned inside arms.
        let mut mutated = HashSet::new();
        collect_assigned_vars(then_branch, &mut mutated);
        let mut ddt_stmts: Vec<&Stmt> = vec![then_branch];
        if let Some(eb) = else_branch {
            collect_assigned_vars(eb, &mut mutated);
            ddt_stmts.push(eb);
        }
        let ddt_vars = self.collect_ddt_vars(&ddt_stmts);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) && slot.q_slot.is_none() {
                    need_q_slots.push(name.clone());
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
            }
        }

        let j_false = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: cond_bool,
                target: 0,
            },
            span,
        );

        let saved_scopes = self.snapshot_var_states();
        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        self.lower_stmt(then_branch)?;
        let then_states = self.snapshot_var_states();

        if let Some(eb) = else_branch {
            let j_end = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_start = self.eval_insts.len() as u32;
            self.patch_jump(j_false, else_start);

            self.restore_var_states_preserving_q_slots(&saved_scopes);
            self.lower_stmt(eb)?;
            let else_states = self.snapshot_var_states();

            let after_else = self.eval_insts.len() as u32;
            self.patch_jump(j_end, after_else);
            self.merge_var_states(&then_states, &else_states);
        } else {
            let after_then = self.eval_insts.len() as u32;
            self.patch_jump(j_false, after_then);
            self.merge_var_states(&then_states, &saved_scopes);
        }

        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;
        Ok(())
    }

    fn lower_while(&mut self, cond: &Expr, body: &Stmt, span: Span) -> Result<()> {
        let mut mutated = HashSet::new();
        collect_assigned_vars(body, &mut mutated);
        let ddt_vars = self.collect_ddt_vars(&[body]);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                slot.bias = BiasClass::Bias;
                slot.static_const_zero = false;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) {
                    if slot.q_slot.is_none() {
                        need_q_slots.push(name.clone());
                    }
                    slot.has_ddt = true;
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
                slot.has_ddt = true;
            }
        }

        let saved_entry = self.snapshot_var_states();

        let begin_idx = self.emit_effect(
            false,
            Op::LoopBegin {
                max_iters: DEFAULT_MAX_LOOP_ITERS,
            },
            span,
        );
        self.cf_depth += 1;
        self.cf_bias_depth += 1;

        let cond_av = self.lower_expr(cond)?;
        if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "condition of `while` loop cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cond_bool = self.ensure_bool(cond_av.val, cond.span)?;
        let not_cond = self.emit_val(
            ValueType::Bool,
            BiasClass::Bias,
            Op::BoolNot(cond_bool),
            cond.span,
            None,
        );
        let brk_idx = self.emit_effect(
            false,
            Op::LoopBreakIf {
                cond: not_cond,
                exit_target: 0,
            },
            cond.span,
        );

        self.lower_stmt(body)?;
        let post_body = self.snapshot_var_states();
        self.emit_effect(
            false,
            Op::LoopEnd {
                begin_target: (begin_idx + 1) as u32,
            },
            span,
        );
        let exit_target = self.eval_insts.len() as u32;
        self.patch_jump(brk_idx, exit_target);
        self.merge_var_states(&post_body, &saved_entry);

        self.cf_bias_depth -= 1;
        self.cf_depth -= 1;
        Ok(())
    }

    fn lower_for(
        &mut self,
        init: Option<&Stmt>,
        cond: Option<&Expr>,
        step: Option<&Stmt>,
        body: &Stmt,
        span: Span,
    ) -> Result<()> {
        if let Some(i) = init {
            self.lower_stmt(i)?;
        }

        let mut mutated = HashSet::new();
        collect_assigned_vars(body, &mut mutated);
        let mut ddt_stmts: Vec<&Stmt> = vec![body];
        if let Some(s) = step {
            collect_assigned_vars(s, &mut mutated);
            ddt_stmts.push(s);
        }
        let ddt_vars = self.collect_ddt_vars(&ddt_stmts);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                slot.bias = BiasClass::Bias;
                slot.static_const_zero = false;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) {
                    if slot.q_slot.is_none() {
                        need_q_slots.push(name.clone());
                    }
                    slot.has_ddt = true;
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
                slot.has_ddt = true;
            }
        }

        let saved_entry = self.snapshot_var_states();

        let begin_idx = self.emit_effect(
            false,
            Op::LoopBegin {
                max_iters: DEFAULT_MAX_LOOP_ITERS,
            },
            span,
        );
        self.cf_depth += 1;
        self.cf_bias_depth += 1;

        let brk_idx = if let Some(c) = cond {
            let cond_av = self.lower_expr(c)?;
            if cond_av.ddt.is_some() || !cond_av.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    c.span,
                    "condition of `for` loop cannot contain `ddt(...)` or noise operators",
                ));
            }
            let cond_bool = self.ensure_bool(cond_av.val, c.span)?;
            let not_cond = self.emit_val(
                ValueType::Bool,
                BiasClass::Bias,
                Op::BoolNot(cond_bool),
                c.span,
                None,
            );
            Some(self.emit_effect(
                false,
                Op::LoopBreakIf {
                    cond: not_cond,
                    exit_target: 0,
                },
                c.span,
            ))
        } else {
            None
        };

        self.lower_stmt(body)?;
        if let Some(s) = step {
            self.lower_stmt(s)?;
        }
        let post_body = self.snapshot_var_states();
        self.emit_effect(
            false,
            Op::LoopEnd {
                begin_target: (begin_idx + 1) as u32,
            },
            span,
        );
        if let Some(bi) = brk_idx {
            let exit_target = self.eval_insts.len() as u32;
            self.patch_jump(bi, exit_target);
        }
        self.merge_var_states(&post_body, &saved_entry);

        self.cf_bias_depth -= 1;
        self.cf_depth -= 1;
        Ok(())
    }

    fn lower_case(
        &mut self,
        scrutinee: &Expr,
        arms: &[(Vec<Expr>, Stmt)],
        default: Option<&Stmt>,
        span: Span,
    ) -> Result<()> {
        let scrut_av = self.lower_expr(scrutinee)?;
        if scrut_av.ddt.is_some() || !scrut_av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                scrutinee.span,
                "`case` scrutinee cannot contain `ddt(...)` or noise operators",
            ));
        }
        let scrut_val = scrut_av.val;
        let scrut_is_bias = self.val_is_bias_dep(scrut_val);

        let mut mutated = HashSet::new();
        let mut ddt_stmts: Vec<&Stmt> =
            Vec::with_capacity(arms.len() + usize::from(default.is_some()));
        for (_, body) in arms {
            collect_assigned_vars(body, &mut mutated);
            ddt_stmts.push(body);
        }
        if let Some(d) = default {
            collect_assigned_vars(d, &mut mutated);
            ddt_stmts.push(d);
        }
        let ddt_vars = self.collect_ddt_vars(&ddt_stmts);
        let mut need_q_slots = Vec::new();
        for name in &mutated {
            if let Some(slot) = self.lookup_var_mut(name) {
                slot.const_init_val = None;
                slot.written_in_eval = true;
                if slot.ty == ValueType::Real && ddt_vars.contains(name) && slot.q_slot.is_none() {
                    need_q_slots.push(name.clone());
                }
            }
        }
        for vname in need_q_slots {
            let ql = self.alloc_local(format!("{vname}$ddt"), ValueType::Real);
            let z = self.const_real(0.0, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: ql,
                    value: z,
                },
                span,
            );
            if let Some(slot) = self.lookup_var_mut(&vname) {
                slot.q_slot = Some(ql);
            }
        }

        let mut end_jumps = Vec::new();
        let saved_entry = self.snapshot_var_states();
        let mut arm_states = Vec::new();

        self.cf_depth += 1;
        if scrut_is_bias {
            self.cf_bias_depth += 1;
        }

        for (pats, body) in arms {
            self.restore_var_states_preserving_q_slots(&saved_entry);
            let mut matched: Option<ValueId> = None;
            for pat in pats {
                let pat_av = self.lower_expr(pat)?;
                if pat_av.ddt.is_some() || !pat_av.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        pat.span,
                        "`case` pattern cannot contain `ddt(...)` or noise operators",
                    ));
                }
                let eq = self.emit_cmp(CmpOp::Eq, scrut_val, pat_av.val, pat.span)?;
                matched = Some(match matched {
                    None => eq,
                    Some(prev) => {
                        // Logical OR of pattern matches (pure, no side effects).
                        let tmp = self.alloc_local("$case_or", ValueType::Bool);
                        let t_val = self.const_bool(true, pat.span);
                        let jf = self.emit_effect(
                            false,
                            Op::IfFalseJump {
                                cond: prev,
                                target: 0,
                            },
                            pat.span,
                        );
                        self.emit_effect(
                            false,
                            Op::StoreLocal {
                                local: tmp,
                                value: t_val,
                            },
                            pat.span,
                        );
                        let je = self.emit_effect(false, Op::Jump { target: 0 }, pat.span);
                        let else_pc = self.eval_insts.len() as u32;
                        self.patch_jump(jf, else_pc);
                        self.emit_effect(
                            false,
                            Op::StoreLocal {
                                local: tmp,
                                value: eq,
                            },
                            pat.span,
                        );
                        let end_pc = self.eval_insts.len() as u32;
                        self.patch_jump(je, end_pc);
                        let or_bias_dep = self.val_is_bias_dep(prev) || self.val_is_bias_dep(eq);
                        self.emit_val_with_dep(
                            ValueType::Bool,
                            BiasClass::Bias,
                            or_bias_dep,
                            Op::LoadLocal(tmp),
                            pat.span,
                            None,
                        )
                    }
                });
            }
            let cond = matched.unwrap_or_else(|| self.const_bool(false, span));
            let j_next = self.emit_effect(false, Op::IfFalseJump { cond, target: 0 }, span);
            self.lower_stmt(body)?;
            arm_states.push(self.snapshot_var_states());
            let j_end = self.emit_effect(false, Op::Jump { target: 0 }, span);
            end_jumps.push(j_end);
            let next_pc = self.eval_insts.len() as u32;
            self.patch_jump(j_next, next_pc);
        }

        self.restore_var_states_preserving_q_slots(&saved_entry);
        if let Some(d) = default {
            self.lower_stmt(d)?;
        }
        arm_states.push(self.snapshot_var_states());

        let end_pc = self.eval_insts.len() as u32;
        for je in end_jumps {
            self.patch_jump(je, end_pc);
        }

        if let Some((first, rest)) = arm_states.split_first() {
            let mut merged = first.clone();
            for st in rest {
                for (si, map) in st.iter().enumerate() {
                    if let Some(target_map) = merged.get_mut(si) {
                        for (k, v) in map {
                            if let Some(tv) = target_map.get_mut(k) {
                                tv.has_ddt |= v.has_ddt;
                                if v.bias == BiasClass::Bias {
                                    tv.bias = BiasClass::Bias;
                                }
                                tv.written_in_eval |= v.written_in_eval;
                                tv.read_in_eval |= v.read_in_eval;
                                tv.static_const_zero &= v.static_const_zero;
                                tv.const_init_val = None;
                            }
                        }
                    }
                }
            }
            self.restore_var_states_preserving_q_slots(&merged);
        }

        if scrut_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;
        Ok(())
    }

    fn patch_jump(&mut self, inst_idx: usize, target: u32) {
        match &mut self.eval_insts[inst_idx].op {
            Op::IfFalseJump { target: t, .. }
            | Op::Jump { target: t }
            | Op::LoopBreakIf { exit_target: t, .. } => *t = target,
            _ => unreachable!("attempted to patch non-jump instruction"),
        }
    }

    fn snapshot_var_states(&self) -> Vec<HashMap<String, VarSlot>> {
        self.scopes.clone()
    }

    fn restore_var_states_preserving_q_slots(&mut self, snap: &[HashMap<String, VarSlot>]) {
        for (scope, snap_scope) in self.scopes.iter_mut().zip(snap.iter()) {
            for (k, snap_v) in snap_scope {
                if let Some(cur) = scope.get_mut(k) {
                    let preserved_q = cur.q_slot.or(snap_v.q_slot);
                    let preserved_eval = cur.written_in_eval || snap_v.written_in_eval;
                    let preserved_read = cur.read_in_eval || snap_v.read_in_eval;
                    *cur = snap_v.clone();
                    cur.q_slot = preserved_q;
                    cur.written_in_eval = preserved_eval;
                    cur.read_in_eval = preserved_read;
                }
            }
        }
    }

    fn merge_var_states(&mut self, a: &[HashMap<String, VarSlot>], b: &[HashMap<String, VarSlot>]) {
        for ((scope, sa), sb) in self.scopes.iter_mut().zip(a.iter()).zip(b.iter()) {
            for (k, cur) in scope.iter_mut() {
                if let (Some(va), Some(vb)) = (sa.get(k), sb.get(k)) {
                    cur.has_ddt = va.has_ddt || vb.has_ddt;
                    cur.q_slot = cur.q_slot.or(va.q_slot).or(vb.q_slot);
                    cur.bias = if va.bias == BiasClass::Bias || vb.bias == BiasClass::Bias {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    };
                    cur.written_in_eval =
                        cur.written_in_eval || va.written_in_eval || vb.written_in_eval;
                    cur.read_in_eval = cur.read_in_eval || va.read_in_eval || vb.read_in_eval;
                    cur.static_const_zero = va.static_const_zero && vb.static_const_zero;
                    if va.const_init_val != vb.const_init_val {
                        cur.const_init_val = None;
                    }
                }
            }
        }
    }

    fn read_var_affine(
        &mut self,
        scope_idx: usize,
        name: &str,
        var: &VarSlot,
        span: Span,
    ) -> AffineVal {
        let s_val = if var.static_const_zero && var.ty == ValueType::Real {
            self.const_real(0.0, span)
        } else if let Some(cid) = var.const_init_val {
            cid
        } else {
            let placement = if var.written_in_eval {
                BiasClass::Bias
            } else {
                var.bias
            };
            let loaded = self.emit_val_with_dep(
                var.ty,
                placement,
                var.bias == BiasClass::Bias,
                Op::LoadLocal(var.slot),
                span,
                None,
            );
            if self.val_bias(loaded) == BiasClass::Bias
                && let Some(slot_mut) = self.scopes[scope_idx].get_mut(name)
            {
                slot_mut.read_in_eval = true;
            }
            loaded
        };
        let ddt = if var.has_ddt {
            var.q_slot.map(|ql| {
                self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::LoadLocal(ql),
                    span,
                    None,
                )
            })
        } else {
            None
        };
        AffineVal {
            val: s_val,
            ddt,
            noise: Vec::new(),
        }
    }

    fn lower_expr(&mut self, expr: &Expr) -> Result<AffineVal> {
        match &expr.kind {
            ExprKind::Real(v) => Ok(AffineVal::pure(self.const_real(*v, expr.span))),
            ExprKind::Int(v) => Ok(AffineVal::pure(self.const_int(*v, expr.span))),
            ExprKind::Inf => Ok(AffineVal::pure(self.const_real(f64::INFINITY, expr.span))),
            ExprKind::Str(_) => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                expr.span,
                "string literal cannot be used in numeric expression",
            )),
            ExprKind::Ident(name) => {
                if let Some((scope_idx, var)) = self.lookup_var(name) {
                    return Ok(self.read_var_affine(scope_idx, name, &var, expr.span));
                }
                if let Some(&pid) = self.param_map.get(name) {
                    let p = &self.params[pid.0 as usize];
                    let v = match p.ty {
                        ParamType::Real => self.emit_val(
                            ValueType::Real,
                            BiasClass::Init,
                            Op::ParamReal(pid),
                            expr.span,
                            None,
                        ),
                        ParamType::Integer => self.emit_val(
                            ValueType::Int,
                            BiasClass::Init,
                            Op::ParamInt(pid),
                            expr.span,
                            None,
                        ),
                        ParamType::String => {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                format!(
                                    "string parameter `{name}` cannot be used as numeric value"
                                ),
                            ));
                        }
                    };
                    return Ok(AffineVal::pure(v));
                }
                Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    expr.span,
                    format!("undeclared identifier `{name}`"),
                ))
            }
            ExprKind::Unary { op, expr: inner } => {
                let av = self.lower_expr(inner)?;
                match op {
                    UnaryOp::Pos => Ok(av),
                    UnaryOp::Neg => {
                        let neg_s = match self.val_type(av.val) {
                            ValueType::Int => self.emit_val(
                                ValueType::Int,
                                self.val_bias(av.val),
                                Op::UnaryInt(UnaryIntOp::Neg, av.val),
                                expr.span,
                                None,
                            ),
                            _ => {
                                let r = self.ensure_real(av.val, expr.span)?;
                                if self.is_const_zero(r) {
                                    r
                                } else {
                                    let dep = self.single_branch_dep[r.0 as usize];
                                    self.emit_val(
                                        ValueType::Real,
                                        self.val_bias(r),
                                        Op::UnaryReal(UnaryRealOp::Neg, r),
                                        expr.span,
                                        dep,
                                    )
                                }
                            }
                        };
                        let neg_q = av.ddt.map(|q| {
                            self.emit_val(
                                ValueType::Real,
                                self.val_bias(q),
                                Op::UnaryReal(UnaryRealOp::Neg, q),
                                expr.span,
                                None,
                            )
                        });
                        // Negating a noise signal leaves its power spectral density `(-1)^2 * PSD` unchanged.
                        Ok(AffineVal {
                            val: neg_s,
                            ddt: neg_q,
                            noise: av.noise,
                        })
                    }
                    UnaryOp::Not => {
                        if av.ddt.is_some() || !av.noise.is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                "logical `!` cannot be applied to `ddt(...)` or noise expressions",
                            ));
                        }
                        let b = self.ensure_bool(av.val, expr.span)?;
                        let res = self.emit_val(
                            ValueType::Bool,
                            self.val_bias(b),
                            Op::BoolNot(b),
                            expr.span,
                            None,
                        );
                        Ok(AffineVal::pure(res))
                    }
                    UnaryOp::BitNot => {
                        if av.ddt.is_some() || !av.noise.is_empty() {
                            return Err(Diagnostic::new(
                                DiagnosticKind::Semantic,
                                expr.span,
                                "bitwise `~` cannot be applied to `ddt(...)` or noise expressions",
                            ));
                        }
                        let iv = self.ensure_int(av.val, expr.span)?;
                        let res = self.emit_val(
                            ValueType::Int,
                            self.val_bias(iv),
                            Op::UnaryInt(UnaryIntOp::BitNot, iv),
                            expr.span,
                            None,
                        );
                        Ok(AffineVal::pure(res))
                    }
                }
            }
            ExprKind::Binary {
                op: BinaryOp::And,
                lhs,
                rhs,
            } => self.lower_short_circuit(true, lhs, rhs, expr.span),
            ExprKind::Binary {
                op: BinaryOp::Or,
                lhs,
                rhs,
            } => self.lower_short_circuit(false, lhs, rhs, expr.span),
            ExprKind::Binary { op, lhs, rhs } => {
                let la = self.lower_expr(lhs)?;
                let ra = self.lower_expr(rhs)?;
                self.combine_binary_affine(*op, la, ra, expr.span)
            }
            ExprKind::Ternary {
                cond,
                then_expr,
                else_expr,
            } => self.lower_ternary(cond, then_expr, else_expr, expr.span),
            ExprKind::Call { callee, args } => self.lower_call(callee, args, expr.span),
            ExprKind::SysCall { name, args } => self.lower_syscall(name, args, expr.span),
        }
    }

    fn lower_short_circuit(
        &mut self,
        is_and: bool,
        lhs: &Expr,
        rhs: &Expr,
        span: Span,
    ) -> Result<AffineVal> {
        let la = self.lower_expr(lhs)?;
        if la.ddt.is_some() || !la.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                lhs.span,
                "logical operator cannot take `ddt(...)` or noise operand",
            ));
        }
        let lb = self.ensure_bool(la.val, lhs.span)?;
        let tmp = self.alloc_local("$sc", ValueType::Bool);
        let cond_is_bias = self.val_is_bias_dep(lb);

        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        let jf = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: lb,
                target: 0,
            },
            span,
        );
        let rhs_is_bias;
        if is_and {
            // lhs is true -> evaluate rhs.
            let ra = self.lower_expr(rhs)?;
            if ra.ddt.is_some() || !ra.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    rhs.span,
                    "logical operator cannot take `ddt(...)` or noise operand",
                ));
            }
            let rb = self.ensure_bool(ra.val, rhs.span)?;
            rhs_is_bias = self.val_is_bias_dep(rb);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: rb,
                },
                rhs.span,
            );
            let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_pc = self.eval_insts.len() as u32;
            self.patch_jump(jf, else_pc);
            let f_val = self.const_bool(false, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: f_val,
                },
                span,
            );
            let end_pc = self.eval_insts.len() as u32;
            self.patch_jump(je, end_pc);
        } else {
            // lhs is true -> short-circuit true.
            let t_val = self.const_bool(true, span);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: t_val,
                },
                span,
            );
            let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
            let else_pc = self.eval_insts.len() as u32;
            self.patch_jump(jf, else_pc);
            let ra = self.lower_expr(rhs)?;
            if ra.ddt.is_some() || !ra.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    rhs.span,
                    "logical operator cannot take `ddt(...)` or noise operand",
                ));
            }
            let rb = self.ensure_bool(ra.val, rhs.span)?;
            rhs_is_bias = self.val_is_bias_dep(rb);
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: tmp,
                    value: rb,
                },
                rhs.span,
            );
            let end_pc = self.eval_insts.len() as u32;
            self.patch_jump(je, end_pc);
        }
        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;

        let res = self.emit_val_with_dep(
            ValueType::Bool,
            BiasClass::Bias,
            cond_is_bias || rhs_is_bias,
            Op::LoadLocal(tmp),
            span,
            None,
        );
        Ok(AffineVal::pure(res))
    }

    fn lower_ternary(
        &mut self,
        cond: &Expr,
        then_expr: &Expr,
        else_expr: &Expr,
        span: Span,
    ) -> Result<AffineVal> {
        let ca = self.lower_expr(cond)?;
        if ca.ddt.is_some() || !ca.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                cond.span,
                "ternary condition cannot contain `ddt(...)` or noise operators",
            ));
        }
        let cb = self.ensure_bool(ca.val, cond.span)?;
        let cond_is_bias = self.val_is_bias_dep(cb);

        let tmp = self.alloc_local("$tern", ValueType::Real);
        let q_tmp_needed = self.expr_may_have_ddt(then_expr) || self.expr_may_have_ddt(else_expr);
        let q_tmp = q_tmp_needed.then(|| self.alloc_local("$tern$ddt", ValueType::Real));

        self.cf_depth += 1;
        if cond_is_bias {
            self.cf_bias_depth += 1;
        }
        let jf = self.emit_effect(
            false,
            Op::IfFalseJump {
                cond: cb,
                target: 0,
            },
            span,
        );
        let ta = self.lower_expr(then_expr)?;
        if !ta.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                then_expr.span,
                "noise operators are not supported inside ternary expressions",
            ));
        }
        let tv = self.ensure_real(ta.val, then_expr.span)?;
        self.emit_effect(
            false,
            Op::StoreLocal {
                local: tmp,
                value: tv,
            },
            then_expr.span,
        );
        if let Some(qt) = q_tmp {
            let qv = ta
                .ddt
                .unwrap_or_else(|| self.const_real(0.0, then_expr.span));
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: qt,
                    value: qv,
                },
                then_expr.span,
            );
        }
        let je = self.emit_effect(false, Op::Jump { target: 0 }, span);
        let else_pc = self.eval_insts.len() as u32;
        self.patch_jump(jf, else_pc);

        let ea = self.lower_expr(else_expr)?;
        if !ea.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                else_expr.span,
                "noise operators are not supported inside ternary expressions",
            ));
        }
        let ev = self.ensure_real(ea.val, else_expr.span)?;
        self.emit_effect(
            false,
            Op::StoreLocal {
                local: tmp,
                value: ev,
            },
            else_expr.span,
        );
        if let Some(qt) = q_tmp {
            let qv = ea
                .ddt
                .unwrap_or_else(|| self.const_real(0.0, else_expr.span));
            self.emit_effect(
                false,
                Op::StoreLocal {
                    local: qt,
                    value: qv,
                },
                else_expr.span,
            );
        }
        let end_pc = self.eval_insts.len() as u32;
        self.patch_jump(je, end_pc);

        if cond_is_bias {
            self.cf_bias_depth -= 1;
        }
        self.cf_depth -= 1;

        let res_bias_dep = cond_is_bias || self.val_is_bias_dep(tv) || self.val_is_bias_dep(ev);
        let res = if self.is_const_zero(tv) && self.is_const_zero(ev) {
            self.const_real(0.0, span)
        } else {
            self.emit_val_with_dep(
                ValueType::Real,
                BiasClass::Bias,
                res_bias_dep,
                Op::LoadLocal(tmp),
                span,
                None,
            )
        };
        let ddt = q_tmp.map(|qt| {
            self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::LoadLocal(qt),
                span,
                None,
            )
        });
        Ok(AffineVal {
            val: res,
            ddt,
            noise: Vec::new(),
        })
    }

    fn combine_binary_affine(
        &mut self,
        op: BinaryOp,
        la: AffineVal,
        ra: AffineVal,
        span: Span,
    ) -> Result<AffineVal> {
        match op {
            BinaryOp::Add | BinaryOp::Sub => {
                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && ra.ddt.is_none()
                    && la.noise.is_empty()
                    && ra.noise.is_empty();
                let s = if both_int {
                    let iop = if op == BinaryOp::Add {
                        BinaryIntOp::Add
                    } else {
                        BinaryIntOp::Sub
                    };
                    let bias = self.combine_bias(la.val, ra.val);
                    self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(iop, la.val, ra.val),
                        span,
                        None,
                    )
                } else {
                    let lr = self.ensure_real(la.val, span)?;
                    let rr = self.ensure_real(ra.val, span)?;
                    let l_zero = self.is_const_zero(lr);
                    let r_zero = self.is_const_zero(rr);
                    if l_zero && r_zero {
                        lr
                    } else if op == BinaryOp::Add && l_zero {
                        rr
                    } else if r_zero {
                        lr
                    } else if op == BinaryOp::Sub && l_zero {
                        let dep = self.single_branch_dep[rr.0 as usize];
                        self.emit_val(
                            ValueType::Real,
                            self.val_bias(rr),
                            Op::UnaryReal(UnaryRealOp::Neg, rr),
                            span,
                            dep,
                        )
                    } else {
                        let rop = if op == BinaryOp::Add {
                            BinaryRealOp::Add
                        } else {
                            BinaryRealOp::Sub
                        };
                        let bias = self.combine_bias(lr, rr);
                        let dep = self.combine_branch_dep(lr, rr);
                        self.emit_val(
                            ValueType::Real,
                            bias,
                            Op::BinaryReal(rop, lr, rr),
                            span,
                            dep,
                        )
                    }
                };
                let ddt = match (la.ddt, ra.ddt) {
                    (None, None) => None,
                    (Some(lq), None) => Some(lq),
                    (None, Some(rq)) => Some(if op == BinaryOp::Add {
                        rq
                    } else {
                        self.emit_val(
                            ValueType::Real,
                            self.val_bias(rq),
                            Op::UnaryReal(UnaryRealOp::Neg, rq),
                            span,
                            None,
                        )
                    }),
                    (Some(lq), Some(rq)) => {
                        let rop = if op == BinaryOp::Add {
                            BinaryRealOp::Add
                        } else {
                            BinaryRealOp::Sub
                        };
                        let bias = self.combine_bias(lq, rq);
                        Some(self.emit_val(
                            ValueType::Real,
                            bias,
                            Op::BinaryReal(rop, lq, rq),
                            span,
                            None,
                        ))
                    }
                };
                let mut noise = la.noise;
                noise.extend(ra.noise);
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Mul => {
                if la.ddt.is_some() && ra.ddt.is_some() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "illegal product of two `ddt(...)` expressions",
                    ));
                }
                if !la.noise.is_empty() && !ra.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "cannot multiply two noise sources together",
                    ));
                }
                if !la.noise.is_empty() && ra.ddt.is_some()
                    || !ra.noise.is_empty() && la.ddt.is_some()
                {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "cannot multiply a noise source by a `ddt(...)` expression",
                    ));
                }

                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && ra.ddt.is_none()
                    && la.noise.is_empty()
                    && ra.noise.is_empty();
                if both_int {
                    let bias = self.combine_bias(la.val, ra.val);
                    let v = self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(BinaryIntOp::Mul, la.val, ra.val),
                        span,
                        None,
                    );
                    return Ok(AffineVal::pure(v));
                }

                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;

                // Conservative charge check: multiplying `ddt(x)` by a bias-dependent factor
                // `g(V)` is non-conservative and must be rejected!
                let ddt = if let Some(lq) = la.ddt {
                    if self.val_is_bias_dep(rr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `g(V) * ddt(x)`: `ddt(...)` may only be scaled by bias-independent expressions (rewrite as `ddt(Q(V))`)",
                        ));
                    }
                    let bias = self.combine_bias(lq, rr);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lq, rr),
                        span,
                        None,
                    ))
                } else if let Some(rq) = ra.ddt {
                    if self.val_is_bias_dep(lr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `g(V) * ddt(x)`: `ddt(...)` may only be scaled by bias-independent expressions (rewrite as `ddt(Q(V))`)",
                        ));
                    }
                    let bias = self.combine_bias(lr, rq);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lr, rq),
                        span,
                        None,
                    ))
                } else {
                    None
                };

                let s = if (self.is_const_zero(lr) && (la.ddt.is_some() || !la.noise.is_empty()))
                    || (self.is_const_zero(rr) && (ra.ddt.is_some() || !ra.noise.is_empty()))
                {
                    if self.is_const_zero(lr) { lr } else { rr }
                } else {
                    let bias = self.combine_bias(lr, rr);
                    let dep = self.combine_branch_dep(lr, rr);
                    self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lr, rr),
                        span,
                        dep,
                    )
                };

                // Scale noise PSD by factor^2 when multiplying noise by a scalar.
                let mut noise = Vec::new();
                if !la.noise.is_empty() {
                    let scale_sq = self.emit_val(
                        ValueType::Real,
                        self.val_bias(rr),
                        Op::BinaryReal(BinaryRealOp::Mul, rr, rr),
                        span,
                        None,
                    );
                    for n in la.noise {
                        noise.push(self.scale_noise(n, scale_sq, span));
                    }
                }
                if !ra.noise.is_empty() {
                    let scale_sq = self.emit_val(
                        ValueType::Real,
                        self.val_bias(lr),
                        Op::BinaryReal(BinaryRealOp::Mul, lr, lr),
                        span,
                        None,
                    );
                    for n in ra.noise {
                        noise.push(self.scale_noise(n, scale_sq, span));
                    }
                }
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Div => {
                if ra.ddt.is_some() || !ra.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "illegal `ddt(...)` or noise operator in denominator",
                    ));
                }
                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && la.noise.is_empty();
                if both_int {
                    let bias = self.combine_bias(la.val, ra.val);
                    let v = self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(BinaryIntOp::Div, la.val, ra.val),
                        span,
                        None,
                    );
                    return Ok(AffineVal::pure(v));
                }
                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;
                let ddt = if let Some(lq) = la.ddt {
                    if self.val_is_bias_dep(rr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `ddt(x) / g(V)`: `ddt(...)` may only be divided by bias-independent expressions",
                        ));
                    }
                    let bias = self.combine_bias(lq, rr);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Div, lq, rr),
                        span,
                        None,
                    ))
                } else {
                    None
                };
                let s = if self.is_const_zero(lr) && (la.ddt.is_some() || !la.noise.is_empty()) {
                    lr
                } else {
                    let bias = self.combine_bias(lr, rr);
                    let dep = self.combine_branch_dep(lr, rr);
                    self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Div, lr, rr),
                        span,
                        dep,
                    )
                };
                let mut noise = Vec::new();
                if !la.noise.is_empty() {
                    let one = self.const_real(1.0, span);
                    let denom_sq = self.emit_val(
                        ValueType::Real,
                        self.val_bias(rr),
                        Op::BinaryReal(BinaryRealOp::Mul, rr, rr),
                        span,
                        None,
                    );
                    let inv_sq = self.emit_val(
                        ValueType::Real,
                        self.val_bias(denom_sq),
                        Op::BinaryReal(BinaryRealOp::Div, one, denom_sq),
                        span,
                        None,
                    );
                    for n in la.noise {
                        noise.push(self.scale_noise(n, inv_sq, span));
                    }
                }
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Pow => {
                self.reject_ddt_or_noise(&la, span, "`pow`/`**`")?;
                self.reject_ddt_or_noise(&ra, span, "`pow`/`**`")?;
                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;
                let bias = self.combine_bias(lr, rr);
                let v = self.emit_val(
                    ValueType::Real,
                    bias,
                    Op::BinaryReal(BinaryRealOp::Pow, lr, rr),
                    span,
                    None,
                );
                Ok(AffineVal::pure(v))
            }
            BinaryOp::Rem
            | BinaryOp::BitAnd
            | BinaryOp::BitOr
            | BinaryOp::BitXor
            | BinaryOp::Shl
            | BinaryOp::Shr => {
                self.reject_ddt_or_noise(&la, span, "integer operator")?;
                self.reject_ddt_or_noise(&ra, span, "integer operator")?;
                let li = self.ensure_int(la.val, span)?;
                let ri = self.ensure_int(ra.val, span)?;
                let iop = match op {
                    BinaryOp::Rem => BinaryIntOp::Rem,
                    BinaryOp::BitAnd => BinaryIntOp::BitAnd,
                    BinaryOp::BitOr => BinaryIntOp::BitOr,
                    BinaryOp::BitXor => BinaryIntOp::BitXor,
                    BinaryOp::Shl => BinaryIntOp::Shl,
                    BinaryOp::Shr => BinaryIntOp::Shr,
                    _ => unreachable!(),
                };
                let bias = self.combine_bias(li, ri);
                let v = self.emit_val(ValueType::Int, bias, Op::BinaryInt(iop, li, ri), span, None);
                Ok(AffineVal::pure(v))
            }
            BinaryOp::Eq
            | BinaryOp::Ne
            | BinaryOp::Lt
            | BinaryOp::Le
            | BinaryOp::Gt
            | BinaryOp::Ge => {
                self.reject_ddt_or_noise(&la, span, "comparison operator")?;
                self.reject_ddt_or_noise(&ra, span, "comparison operator")?;
                let cop = match op {
                    BinaryOp::Eq => CmpOp::Eq,
                    BinaryOp::Ne => CmpOp::Ne,
                    BinaryOp::Lt => CmpOp::Lt,
                    BinaryOp::Le => CmpOp::Le,
                    BinaryOp::Gt => CmpOp::Gt,
                    BinaryOp::Ge => CmpOp::Ge,
                    _ => unreachable!(),
                };
                let v = self.emit_cmp(cop, la.val, ra.val, span)?;
                Ok(AffineVal::pure(v))
            }
            BinaryOp::And | BinaryOp::Or => unreachable!("handled via short-circuit lowering"),
        }
    }

    fn scale_noise(&mut self, n: PendingNoise, scale_sq: ValueId, span: Span) -> PendingNoise {
        let kind = match n.kind {
            PendingNoiseKind::White { psd } => {
                let bias = self.combine_bias(psd, scale_sq);
                let scaled = self.emit_val(
                    ValueType::Real,
                    bias,
                    Op::BinaryReal(BinaryRealOp::Mul, psd, scale_sq),
                    span,
                    None,
                );
                PendingNoiseKind::White { psd: scaled }
            }
            PendingNoiseKind::Flicker { psd_1hz, exp } => {
                let bias = self.combine_bias(psd_1hz, scale_sq);
                let scaled = self.emit_val(
                    ValueType::Real,
                    bias,
                    Op::BinaryReal(BinaryRealOp::Mul, psd_1hz, scale_sq),
                    span,
                    None,
                );
                PendingNoiseKind::Flicker {
                    psd_1hz: scaled,
                    exp,
                }
            }
        };
        PendingNoise {
            kind,
            label: n.label,
            span: n.span,
        }
    }

    fn emit_cmp(&mut self, op: CmpOp, lhs: ValueId, rhs: ValueId, span: Span) -> Result<ValueId> {
        let both_int = self.val_type(lhs) == ValueType::Int && self.val_type(rhs) == ValueType::Int;
        if both_int {
            let bias = self.combine_bias(lhs, rhs);
            Ok(self.emit_val(ValueType::Bool, bias, Op::CmpInt(op, lhs, rhs), span, None))
        } else {
            let lr = self.ensure_real(lhs, span)?;
            let rr = self.ensure_real(rhs, span)?;
            let bias = self.combine_bias(lr, rr);
            Ok(self.emit_val(ValueType::Bool, bias, Op::CmpReal(op, lr, rr), span, None))
        }
    }

    fn reject_ddt_or_noise(&self, av: &AffineVal, span: Span, context: &str) -> Result<()> {
        if av.ddt.is_some() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("`ddt(...)` cannot be passed to {context}"),
            ));
        }
        if !av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("noise operator cannot be passed to {context}"),
            ));
        }
        Ok(())
    }

    fn lower_call(&mut self, callee: &str, args: &[Expr], span: Span) -> Result<AffineVal> {
        // 1. Potential accessors: `V(a, b)`, `V(br)`, `Temp(dt)`.
        if self.disciplines.potential_kind(callee).is_some() {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "potential access `{callee}(...)` is not allowed inside a pure `analog function`"
                    ),
                ));
            }
            let target = parse_branch_access_args(callee, args, span)?;
            let (pos, neg, _disc) = self.resolve_branch_nodes(&target, span)?;
            let dep = (pos != neg).then_some([pos.0 as usize, neg.0 as usize]);
            let v = self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::NodeDiff { pos, neg },
                span,
                dep,
            );
            return Ok(AffineVal::pure(v));
        }

        // 2. Flow accessors: `I(br)`, `I(a, b)`, `Pwr(dt)`.
        if self.disciplines.flow_kind(callee).is_some() {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "flow access `{callee}(...)` is not allowed inside a pure `analog function`"
                    ),
                ));
            }
            let target = parse_branch_access_args(callee, args, span)?;
            let (br_id, flipped) = self.resolve_flow_branch(&target, span)?;
            let raw = self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::BranchFlow(br_id),
                span,
                None,
            );
            let v = if flipped {
                self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::UnaryReal(UnaryRealOp::Neg, raw),
                    span,
                    None,
                )
            } else {
                raw
            };
            return Ok(AffineVal::pure(v));
        }

        // 3. Time-derivative operator `ddt(expr)`.
        if callee == "ddt" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`ddt(...)` is not allowed inside a pure `analog function`",
                ));
            }
            if args.len() != 1 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`ddt` expects 1 argument, got {}", args.len()),
                ));
            }
            let inner = self.lower_expr(&args[0])?;
            if inner.ddt.is_some() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "illegal nested `ddt(ddt(...))`: second-order time derivatives are not supported",
                ));
            }
            if !inner.noise.is_empty() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "noise operator cannot appear inside `ddt(...)`",
                ));
            }
            let q = self.ensure_real(inner.val, args[0].span)?;
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: Some(q),
                noise: Vec::new(),
            });
        }

        // 4. Noise operators `white_noise(psd [, "label"])` and `flicker_noise(psd, exp [, "label"])`.
        if callee == "white_noise" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`white_noise` is not allowed inside a pure `analog function`",
                ));
            }
            if args.is_empty() || args.len() > 2 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`white_noise` expects 1 or 2 arguments, got {}", args.len()),
                ));
            }
            let psd_av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&psd_av, args[0].span, "`white_noise`")?;
            let psd = self.ensure_real(psd_av.val, args[0].span)?;
            let label = if let Some(lbl_expr) = args.get(1) {
                match &lbl_expr.kind {
                    ExprKind::Str(s) => s.clone(),
                    _ => {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            lbl_expr.span,
                            "`white_noise` second argument must be a string label",
                        ));
                    }
                }
            } else {
                format!("white_{}", self.noise_decls.len())
            };
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: None,
                noise: vec![PendingNoise {
                    kind: PendingNoiseKind::White { psd },
                    label,
                    span,
                }],
            });
        }
        if callee == "flicker_noise" {
            if self.in_analog_function {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "`flicker_noise` is not allowed inside a pure `analog function`",
                ));
            }
            if args.len() < 2 || args.len() > 3 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!(
                        "`flicker_noise` expects 2 or 3 arguments, got {}",
                        args.len()
                    ),
                ));
            }
            let psd_av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&psd_av, args[0].span, "`flicker_noise`")?;
            let psd_1hz = self.ensure_real(psd_av.val, args[0].span)?;
            let exp_av = self.lower_expr(&args[1])?;
            self.reject_ddt_or_noise(&exp_av, args[1].span, "`flicker_noise`")?;
            let exp = self.ensure_real(exp_av.val, args[1].span)?;
            let label = if let Some(lbl_expr) = args.get(2) {
                match &lbl_expr.kind {
                    ExprKind::Str(s) => s.clone(),
                    _ => {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            lbl_expr.span,
                            "`flicker_noise` third argument must be a string label",
                        ));
                    }
                }
            } else {
                format!("flicker_{}", self.noise_decls.len())
            };
            let zero = self.const_real(0.0, span);
            return Ok(AffineVal {
                val: zero,
                ddt: None,
                noise: vec![PendingNoise {
                    kind: PendingNoiseKind::Flicker { psd_1hz, exp },
                    label,
                    span,
                }],
            });
        }

        // 5. `analysis("noise")` -> `IsNoiseEval`; other `analysis(...)` fold to `false` so
        //    reactive `else` branches remain active for `CompactModelPlugin::stored`.
        if callee == "analysis" {
            if args.len() != 1 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`analysis` expects 1 string argument, got {}", args.len()),
                ));
            }
            let ExprKind::Str(kind) = &args[0].kind else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    args[0].span,
                    "`analysis(...)` argument must be a string literal",
                ));
            };
            let v = if kind.eq_ignore_ascii_case("noise") {
                self.emit_val(
                    ValueType::Bool,
                    BiasClass::Bias,
                    Op::IsNoiseEval,
                    span,
                    None,
                )
            } else {
                self.const_bool(false, span)
            };
            return Ok(AffineVal::pure(v));
        }

        // 6. User-defined pure `analog function` inlining.
        if let Some(&fn_decl) = self.functions.get(callee) {
            return self.inline_analog_function(fn_decl, args, span);
        }

        // 7. Standard IEEE 1364-2005 math functions.
        if let Some(uop) = unary_math_op(callee) {
            if args.len() != 1 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`{callee}` expects 1 argument, got {}", args.len()),
                ));
            }
            let av = self.lower_expr(&args[0])?;
            self.reject_ddt_or_noise(&av, span, callee)?;
            if uop == UnaryRealOp::Abs && self.val_type(av.val) == ValueType::Int {
                let v = self.emit_val(
                    ValueType::Int,
                    self.val_bias(av.val),
                    Op::UnaryInt(UnaryIntOp::Abs, av.val),
                    span,
                    None,
                );
                return Ok(AffineVal::pure(v));
            }
            let rv = self.ensure_real(av.val, args[0].span)?;
            if matches!(
                uop,
                UnaryRealOp::Exp | UnaryRealOp::Expm1 | UnaryRealOp::Limexp
            ) && let Some(pair) = self.single_branch_dep[rv.0 as usize]
            {
                self.exp_branches.insert(pair);
            }
            let v = self.emit_val(
                ValueType::Real,
                self.val_bias(rv),
                Op::UnaryReal(uop, rv),
                span,
                None,
            );
            return Ok(AffineVal::pure(v));
        }

        if let Some(bop) = binary_math_op(callee) {
            if args.len() != 2 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`{callee}` expects 2 arguments, got {}", args.len()),
                ));
            }
            let la = self.lower_expr(&args[0])?;
            let ra = self.lower_expr(&args[1])?;
            self.reject_ddt_or_noise(&la, span, callee)?;
            self.reject_ddt_or_noise(&ra, span, callee)?;
            if matches!(bop, BinaryRealOp::Min | BinaryRealOp::Max)
                && self.val_type(la.val) == ValueType::Int
                && self.val_type(ra.val) == ValueType::Int
            {
                let iop = if bop == BinaryRealOp::Min {
                    BinaryIntOp::Min
                } else {
                    BinaryIntOp::Max
                };
                let bias = self.combine_bias(la.val, ra.val);
                let v = self.emit_val(
                    ValueType::Int,
                    bias,
                    Op::BinaryInt(iop, la.val, ra.val),
                    span,
                    None,
                );
                return Ok(AffineVal::pure(v));
            }
            let lr = self.ensure_real(la.val, args[0].span)?;
            let rr = self.ensure_real(ra.val, args[1].span)?;
            let bias = self.combine_bias(lr, rr);
            let v = self.emit_val(
                ValueType::Real,
                bias,
                Op::BinaryReal(bop, lr, rr),
                span,
                None,
            );
            return Ok(AffineVal::pure(v));
        }

        Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("unknown function `{callee}`"),
        ))
    }

    fn inline_analog_function(
        &mut self,
        fn_decl: &'a AnalogFunctionDecl,
        args: &[Expr],
        span: Span,
    ) -> Result<AffineVal> {
        if self.call_stack.iter().any(|n| n == &fn_decl.name) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!(
                    "recursive `analog function` call to `{}` is not supported",
                    fn_decl.name
                ),
            ));
        }
        if args.len() != fn_decl.params.len() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!(
                    "`analog function` `{}` expects {} arguments, got {}",
                    fn_decl.name,
                    fn_decl.params.len(),
                    args.len()
                ),
            ));
        }

        // Evaluate actual arguments in the caller's scope before switching lexical frame.
        let mut arg_vals = Vec::with_capacity(args.len());
        let mut all_args_init = self.cf_depth == 0;
        for (arg_expr, param) in args.iter().zip(&fn_decl.params) {
            let av = self.lower_expr(arg_expr)?;
            self.reject_ddt_or_noise(&av, arg_expr.span, &fn_decl.name)?;
            let v = match param.ty {
                VarType::Real => self.ensure_real(av.val, arg_expr.span)?,
                VarType::Integer => self.ensure_int(av.val, arg_expr.span)?,
            };
            if self.val_bias(v) != BiasClass::Init {
                all_args_init = false;
            }
            arg_vals.push(v);
        }

        let prev_base = self.fn_scope_base;
        let prev_in_fn = self.in_analog_function;
        self.call_stack.push(fn_decl.name.clone());
        self.fn_scope_base = self.scopes.len();
        self.in_analog_function = true;

        let mut fn_scope: HashMap<String, VarSlot> = HashMap::new();
        let ret_ty = match fn_decl.ty {
            VarType::Real => ValueType::Real,
            VarType::Integer => ValueType::Int,
        };
        let ret_local = self.alloc_local(format!("{}$ret", fn_decl.name), ret_ty);
        let init_zero = match ret_ty {
            ValueType::Real => self.const_real(0.0, fn_decl.span),
            ValueType::Int => self.const_int(0, fn_decl.span),
            ValueType::Bool => unreachable!(),
        };
        self.emit_effect(
            all_args_init,
            Op::StoreLocal {
                local: ret_local,
                value: init_zero,
            },
            fn_decl.span,
        );
        fn_scope.insert(
            fn_decl.name.clone(),
            VarSlot {
                ty: ret_ty,
                slot: ret_local,
                q_slot: None,
                has_ddt: false,
                bias: if self.cf_bias_depth > 0 {
                    BiasClass::Bias
                } else {
                    BiasClass::Init
                },
                const_init_val: None,
                written_in_eval: !all_args_init,
                read_in_eval: false,
                static_const_zero: false,
            },
        );

        for (param, val) in fn_decl.params.iter().zip(arg_vals) {
            let pty = match param.ty {
                VarType::Real => ValueType::Real,
                VarType::Integer => ValueType::Int,
            };
            let plocal = self.alloc_local(format!("{}${}", fn_decl.name, param.name), pty);
            let p_init = all_args_init && self.val_bias(val) == BiasClass::Init;
            self.emit_effect(
                p_init,
                Op::StoreLocal {
                    local: plocal,
                    value: val,
                },
                param.span,
            );
            fn_scope.insert(
                param.name.clone(),
                VarSlot {
                    ty: pty,
                    slot: plocal,
                    q_slot: None,
                    has_ddt: false,
                    bias: if self.val_is_bias_dep(val) {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    },
                    const_init_val: p_init.then_some(val),
                    written_in_eval: !p_init,
                    read_in_eval: false,
                    static_const_zero: pty == ValueType::Real && self.is_const_zero(val),
                },
            );
        }

        self.scopes.push(fn_scope);
        for vd in &fn_decl.vars {
            self.declare_vars(vd)?;
        }
        self.lower_stmt(&fn_decl.body)?;

        let ret_slot = self.scopes[self.fn_scope_base]
            .get(&fn_decl.name)
            .expect("return slot exists")
            .clone();
        self.scopes.pop();
        self.fn_scope_base = prev_base;
        self.in_analog_function = prev_in_fn;
        self.call_stack.pop();

        let res = if let Some(cid) = ret_slot.const_init_val {
            cid
        } else {
            let placement = if ret_slot.written_in_eval {
                BiasClass::Bias
            } else {
                ret_slot.bias
            };
            self.emit_val_with_dep(
                ret_ty,
                placement,
                ret_slot.bias == BiasClass::Bias,
                Op::LoadLocal(ret_local),
                span,
                None,
            )
        };
        Ok(AffineVal::pure(res))
    }

    fn lower_syscall(&mut self, name: &str, args: &[Expr], span: Span) -> Result<AffineVal> {
        match name {
            "temperature" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$temperature` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Temperature,
                    span,
                    None,
                )))
            }
            "vt" => match args {
                [] => Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Vt,
                    span,
                    None,
                ))),
                [t_expr] => {
                    let av = self.lower_expr(t_expr)?;
                    self.reject_ddt_or_noise(&av, t_expr.span, "`$vt`")?;
                    let tv = self.ensure_real(av.val, t_expr.span)?;
                    Ok(AffineVal::pure(self.emit_val(
                        ValueType::Real,
                        self.val_bias(tv),
                        Op::VtAt(tv),
                        span,
                        None,
                    )))
                }
                _ => Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`$vt` expects 0 or 1 arguments, got {}", args.len()),
                )),
            },
            "mfactor" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$mfactor` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Mfactor,
                    span,
                    None,
                )))
            }
            "abstime" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$abstime` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::Abstime,
                    span,
                    None,
                )))
            }
            "param_given" => {
                if args.len() != 1 {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$param_given` expects 1 parameter identifier argument",
                    ));
                }
                let ExprKind::Ident(pname) = &args[0].kind else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        args[0].span,
                        "`$param_given` expects a parameter identifier",
                    ));
                };
                let Some(&pid) = self.param_map.get(pname) else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        args[0].span,
                        format!("unknown parameter `{pname}` in `$param_given`"),
                    ));
                };
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Bool,
                    BiasClass::Init,
                    Op::ParamGiven(pid),
                    span,
                    None,
                )))
            }
            "limit" => self.lower_limit(args, span),
            _ => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("unsupported system function `${name}`"),
            )),
        }
    }

    fn lower_limit(&mut self, args: &[Expr], span: Span) -> Result<AffineVal> {
        if self.in_analog_function {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "`$limit` is not allowed inside a pure `analog function`",
            ));
        }
        if args.len() < 2 {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                "`$limit` expects at least 2 arguments: `$limit(V(p, n), \"pnjlim\", ...)`",
            ));
        }
        // First argument must be a potential access `V(p, n)` or `V(br)`.
        let ExprKind::Call {
            callee,
            args: v_args,
        } = &args[0].kind
        else {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                args[0].span,
                "`$limit` first argument must be a branch potential access such as `V(a, c)`",
            ));
        };
        if self.disciplines.potential_kind(callee).is_none() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                args[0].span,
                format!("`$limit` first argument `{callee}` is not a potential accessor"),
            ));
        }
        let target = parse_branch_access_args(callee, v_args, args[0].span)?;
        let (pos, neg, _) = self.resolve_branch_nodes(&target, args[0].span)?;

        let kind_str = match &args[1].kind {
            ExprKind::Str(s) | ExprKind::Ident(s) => s.as_str(),
            _ => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    args[1].span,
                    "`$limit` second argument must be a limiter name (`\"pnjlim\"`, `\"fetlim\"`, or `\"limvds\"`)",
                ));
            }
        };
        let kind = match kind_str {
            "pnjlim" => LimitKind::PnjLim,
            "fetlim" => LimitKind::FetLim,
            "limvds" => LimitKind::LimVds,
            other => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    args[1].span,
                    format!("unsupported `$limit` algorithm `{other}`"),
                ));
            }
        };

        let mut arg1_init = None;
        let mut arg2_init = None;
        let arg1_fallback = match kind {
            LimitKind::PnjLim => 0.025_851_99,
            LimitKind::FetLim => 0.5,
            LimitKind::LimVds => 0.0,
        };
        let arg2_fallback = match kind {
            LimitKind::PnjLim => 0.65,
            LimitKind::FetLim | LimitKind::LimVds => 0.0,
        };

        if let Some(a1) = args.get(2) {
            let av = self.lower_expr(a1)?;
            self.reject_ddt_or_noise(&av, a1.span, "`$limit`")?;
            let rv = self.ensure_real(av.val, a1.span)?;
            if self.val_bias(rv) == BiasClass::Init {
                arg1_init = Some(rv);
            }
        }
        if let Some(a2) = args.get(3) {
            let av = self.lower_expr(a2)?;
            self.reject_ddt_or_noise(&av, a2.span, "`$limit`")?;
            let rv = self.ensure_real(av.val, a2.span)?;
            if self.val_bias(rv) == BiasClass::Init {
                arg2_init = Some(rv);
            }
        }

        self.limit_hooks.push(VaLimitHook {
            kind,
            pos,
            neg,
            arg1_init,
            arg2_init,
            arg1_fallback,
            arg2_fallback,
            span,
        });
        if kind == LimitKind::PnjLim {
            self.add_junction([pos.0 as usize, neg.0 as usize]);
        }

        let dep = (pos != neg).then_some([pos.0 as usize, neg.0 as usize]);
        let v = self.emit_val(
            ValueType::Real,
            BiasClass::Bias,
            Op::NodeDiff { pos, neg },
            span,
            dep,
        );
        Ok(AffineVal::pure(v))
    }

    fn resolve_branch_nodes(
        &self,
        target: &BranchAccess,
        span: Span,
    ) -> Result<(NodeId, NodeId, crate::ir::DisciplineKind)> {
        if target.neg.is_none()
            && let Some(&br_idx) = self.named_branch_map.get(&target.pos)
        {
            let br = &self.branches[br_idx];
            return Ok((br.pos, br.neg, br.discipline));
        }
        let pos_sym = resolve_net(&target.pos, &self.net_map, span)?;
        let neg_sym = match &target.neg {
            Some(n) => resolve_net(n, &self.net_map, span)?,
            None => NetSymbol::Ground,
        };
        let disc = branch_discipline(pos_sym, neg_sym, span)?;
        Ok((self.sym_to_node(pos_sym), self.sym_to_node(neg_sym), disc))
    }

    fn resolve_flow_branch(&self, target: &BranchAccess, span: Span) -> Result<(BranchId, bool)> {
        if target.neg.is_none()
            && let Some(&br_idx) = self.named_branch_map.get(&target.pos)
        {
            let br = &self.branches[br_idx];
            if br.flow_node.is_some() {
                return Ok((br.id, false));
            }
        }
        let pos_sym = resolve_net(&target.pos, &self.net_map, span)?;
        let neg_sym = match &target.neg {
            Some(n) => resolve_net(n, &self.net_map, span)?,
            None => NetSymbol::Ground,
        };
        if let Some(&br_idx) = self.unnamed_flow_map.get(&(pos_sym, neg_sym)) {
            return Ok((BranchId(br_idx as u32), false));
        }
        if let Some(&br_idx) = self.unnamed_flow_map.get(&(neg_sym, pos_sym)) {
            return Ok((BranchId(br_idx as u32), true));
        }
        Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            "internal error: flow branch was not synthesized during pre-scan",
        ))
    }

    fn sym_to_node(&self, sym: NetSymbol) -> NodeId {
        match sym {
            NetSymbol::Node(id, _) => id,
            NetSymbol::Ground => self.ground_node.expect("ground node allocated"),
        }
    }

    fn current_ddt_vars(&self) -> HashSet<String> {
        let mut vars = HashSet::new();
        for scope in &self.scopes[self.fn_scope_base..] {
            for (name, slot) in scope {
                if slot.has_ddt {
                    vars.insert(name.clone());
                }
            }
        }
        vars
    }

    fn expr_may_have_ddt(&self, expr: &Expr) -> bool {
        let ddt_vars = self.current_ddt_vars();
        expr_references_ddt(expr, &ddt_vars)
    }

    fn collect_ddt_vars(&self, stmts: &[&Stmt]) -> HashSet<String> {
        let mut ddt_vars = self.current_ddt_vars();
        loop {
            let before = ddt_vars.len();
            for s in stmts {
                propagate_ddt_vars_stmt(s, &mut ddt_vars);
            }
            if ddt_vars.len() == before {
                break;
            }
        }
        ddt_vars
    }
}

fn canonical_pair([a, b]: [usize; 2]) -> [usize; 2] {
    if a <= b { [a, b] } else { [b, a] }
}

fn unary_math_op(name: &str) -> Option<UnaryRealOp> {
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

fn binary_math_op(name: &str) -> Option<BinaryRealOp> {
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
