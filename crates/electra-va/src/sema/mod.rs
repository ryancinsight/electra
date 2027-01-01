//! Semantic analysis, discipline/parameter validation, flow-branch synthesis, affine `ddt(...)`
//! splitting, `BiasClass` hoisting, and IR lowering for Verilog-A modules.

mod lower;

use std::collections::{HashMap, HashSet};

use crate::ast::{
    AnalogFunctionDecl, BinaryOp, BoundKind, BranchAccess, Expr, ExprKind, ModuleDecl, ParamType,
    PortDirection, RangeEndpoint, SourceFile, Stmt, TopItem, UnaryOp,
};
use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::ir::{
    BranchId, DEFAULT_FLOW_R_REF, DisciplineKind, NodeId, ParamBoundIr, ParamBoundVal, ParamId,
    ParamValue, VaBranch, VaInternalNode, VaInternalNodeKind, VaModuleIr, VaParamAlias,
    VaParamDecl, VaPort,
};
use crate::span::Span;

use lower::Lowerer;

/// Lower the first (or named) `module` in a parsed [`SourceFile`] into [`VaModuleIr`].
pub fn lower_source_file(file: &SourceFile, module_name: Option<&str>) -> Result<VaModuleIr> {
    let mut disciplines = DisciplineTable::with_builtins();
    let mut target: Option<&ModuleDecl> = None;

    for item in &file.items {
        match item {
            TopItem::Nature(n) => disciplines.register_nature(n),
            TopItem::Discipline(d) => disciplines.register_discipline(d),
            TopItem::Module(m) => {
                if let Some(wanted) = module_name {
                    if m.name == wanted {
                        target = Some(m);
                    }
                } else if target.is_none() {
                    target = Some(m);
                }
            }
        }
    }

    let Some(module) = target else {
        let msg = match module_name {
            Some(name) => format!("module `{name}` not found in source file"),
            None => "no Verilog-A `module` declaration found in source file".to_owned(),
        };
        return Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            Span::default(),
            msg,
        ));
    };

    lower_module(module, &disciplines)
}

/// Lower a single parsed [`ModuleDecl`] into [`VaModuleIr`] using built-in `electrical`/`thermal`
/// disciplines.
pub fn lower_module_decl(module: &ModuleDecl) -> Result<VaModuleIr> {
    lower_module(module, &DisciplineTable::with_builtins())
}

/// Registered nature/discipline metadata.
#[derive(Clone, Debug)]
pub(crate) struct DisciplineTable {
    /// Map from discipline name -> `DisciplineKind`.
    disciplines: HashMap<String, DisciplineKind>,
    /// Map from nature name -> access function identifier (e.g., `"Voltage"` -> `"V"`).
    nature_access: HashMap<String, String>,
    /// Map from potential accessor name -> `DisciplineKind`.
    potential_accessors: HashMap<String, DisciplineKind>,
    /// Map from flow accessor name -> `DisciplineKind`.
    flow_accessors: HashMap<String, DisciplineKind>,
}

impl DisciplineTable {
    pub(crate) fn with_builtins() -> Self {
        let mut disciplines = HashMap::new();
        disciplines.insert("electrical".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("voltage".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("current".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("thermal".to_owned(), DisciplineKind::Thermal);

        let mut nature_access = HashMap::new();
        nature_access.insert("Voltage".to_owned(), "V".to_owned());
        nature_access.insert("Current".to_owned(), "I".to_owned());
        nature_access.insert("Temperature".to_owned(), "Temp".to_owned());
        nature_access.insert("Power".to_owned(), "Pwr".to_owned());

        let mut potential_accessors = HashMap::new();
        potential_accessors.insert("V".to_owned(), DisciplineKind::Electrical);
        potential_accessors.insert("Temp".to_owned(), DisciplineKind::Thermal);

        let mut flow_accessors = HashMap::new();
        flow_accessors.insert("I".to_owned(), DisciplineKind::Electrical);
        flow_accessors.insert("Pwr".to_owned(), DisciplineKind::Thermal);

        Self {
            disciplines,
            nature_access,
            potential_accessors,
            flow_accessors,
        }
    }

    fn register_nature(&mut self, decl: &crate::ast::NatureDecl) {
        for (k, v) in &decl.attributes {
            if k == "access"
                && let ExprKind::Ident(acc) = &v.kind
            {
                self.nature_access.insert(decl.name.clone(), acc.clone());
            }
        }
    }

    fn register_discipline(&mut self, decl: &crate::ast::DisciplineDecl) {
        let kind = if decl.name.eq_ignore_ascii_case("thermal")
            || decl
                .potential
                .as_deref()
                .is_some_and(|p| p.eq_ignore_ascii_case("Temperature"))
            || decl
                .flow
                .as_deref()
                .is_some_and(|f| f.eq_ignore_ascii_case("Power"))
        {
            DisciplineKind::Thermal
        } else {
            DisciplineKind::Electrical
        };
        self.disciplines.insert(decl.name.clone(), kind);
        if let Some(pot) = &decl.potential
            && let Some(acc) = self.nature_access.get(pot)
        {
            self.potential_accessors.insert(acc.clone(), kind);
        }
        if let Some(flw) = &decl.flow
            && let Some(acc) = self.nature_access.get(flw)
        {
            self.flow_accessors.insert(acc.clone(), kind);
        }
    }

    pub(crate) fn lookup_discipline(&self, name: &str) -> Option<DisciplineKind> {
        self.disciplines.get(name).copied()
    }

    pub(crate) fn potential_kind(&self, acc: &str) -> Option<DisciplineKind> {
        self.potential_accessors.get(acc).copied()
    }

    pub(crate) fn flow_kind(&self, acc: &str) -> Option<DisciplineKind> {
        self.flow_accessors.get(acc).copied()
    }
}

/// Validate a numeric value against lowered `from` / `exclude` parameter bounds.
pub fn validate_param_bounds(
    name: &str,
    value: f64,
    bounds: &[ParamBoundIr],
    span: Span,
) -> Result<()> {
    if !value.is_finite() {
        return Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("parameter `{name}` must be finite, got {value}"),
        ));
    }
    let has_from = bounds.iter().any(|b| b.kind == BoundKind::From);
    if has_from {
        let mut matched_any = false;
        for b in bounds.iter().filter(|b| b.kind == BoundKind::From) {
            if value_in_interval(value, b) {
                matched_any = true;
                break;
            }
        }
        if !matched_any {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("parameter `{name}` value {value} violates `from` range constraint"),
            ));
        }
    }
    for b in bounds.iter().filter(|b| b.kind == BoundKind::Exclude) {
        let excluded = if b.is_single {
            match b.lower {
                ParamBoundVal::Finite(x) => value == x,
                ParamBoundVal::NegInf | ParamBoundVal::PosInf => false,
            }
        } else {
            value_in_interval(value, b)
        };
        if excluded {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("parameter `{name}` value {value} violates `exclude` constraint"),
            ));
        }
    }
    Ok(())
}

fn value_in_interval(value: f64, b: &ParamBoundIr) -> bool {
    let lo_ok = match b.lower {
        ParamBoundVal::NegInf => true,
        ParamBoundVal::PosInf => false,
        ParamBoundVal::Finite(lo) => {
            if b.lower_inclusive {
                value >= lo
            } else {
                value > lo
            }
        }
    };
    let hi_ok = match b.upper {
        ParamBoundVal::PosInf => true,
        ParamBoundVal::NegInf => false,
        ParamBoundVal::Finite(hi) => {
            if b.upper_inclusive {
                value <= hi
            } else {
                value < hi
            }
        }
    };
    lo_ok && hi_ok
}

/// Evaluate a compile-time constant expression over literals and previously defined parameters.
pub(crate) fn eval_const_expr(expr: &Expr, env: &HashMap<String, f64>) -> Result<f64> {
    match &expr.kind {
        ExprKind::Real(v) => Ok(*v),
        ExprKind::Int(v) => Ok(*v as f64),
        ExprKind::Inf => Ok(f64::INFINITY),
        ExprKind::Ident(name) => env.get(name).copied().ok_or_else(|| {
            Diagnostic::new(
                DiagnosticKind::Semantic,
                expr.span,
                format!("unknown constant parameter `{name}` in constant expression"),
            )
        }),
        ExprKind::Unary { op, expr: inner } => {
            let v = eval_const_expr(inner, env)?;
            match op {
                UnaryOp::Pos => Ok(v),
                UnaryOp::Neg => Ok(-v),
                UnaryOp::Not => Ok(if v == 0.0 { 1.0 } else { 0.0 }),
                UnaryOp::BitNot => Ok(!(v as i64) as f64),
            }
        }
        ExprKind::Binary { op, lhs, rhs } => {
            let a = eval_const_expr(lhs, env)?;
            let b = eval_const_expr(rhs, env)?;
            let out = match op {
                BinaryOp::Add => a + b,
                BinaryOp::Sub => a - b,
                BinaryOp::Mul => a * b,
                BinaryOp::Div => {
                    if b == 0.0 {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            expr.span,
                            "division by zero in constant expression",
                        ));
                    }
                    a / b
                }
                BinaryOp::Rem => {
                    if b == 0.0 {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            expr.span,
                            "modulo by zero in constant expression",
                        ));
                    }
                    a % b
                }
                BinaryOp::Pow => a.powf(b),
                BinaryOp::Eq => f64::from(u8::from(a == b)),
                BinaryOp::Ne => f64::from(u8::from(a != b)),
                BinaryOp::Lt => f64::from(u8::from(a < b)),
                BinaryOp::Le => f64::from(u8::from(a <= b)),
                BinaryOp::Gt => f64::from(u8::from(a > b)),
                BinaryOp::Ge => f64::from(u8::from(a >= b)),
                BinaryOp::And => f64::from(u8::from(a != 0.0 && b != 0.0)),
                BinaryOp::Or => f64::from(u8::from(a != 0.0 || b != 0.0)),
                BinaryOp::BitAnd => ((a as i64) & (b as i64)) as f64,
                BinaryOp::BitOr => ((a as i64) | (b as i64)) as f64,
                BinaryOp::BitXor => ((a as i64) ^ (b as i64)) as f64,
                BinaryOp::Shl => ((a as i64).wrapping_shl(b as u32)) as f64,
                BinaryOp::Shr => ((a as i64).wrapping_shr(b as u32)) as f64,
            };
            Ok(out)
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            if eval_const_expr(cond, env)? != 0.0 {
                eval_const_expr(then_expr, env)
            } else {
                eval_const_expr(else_expr, env)
            }
        }
        ExprKind::Call { callee, args } => {
            let vals: Vec<f64> = args
                .iter()
                .map(|a| eval_const_expr(a, env))
                .collect::<Result<_>>()?;
            match (callee.as_str(), vals.as_slice()) {
                ("abs", [x]) => Ok(x.abs()),
                ("sqrt", [x]) => Ok(x.sqrt()),
                ("exp", [x]) => Ok(x.exp()),
                ("ln", [x]) => Ok(x.ln()),
                ("log" | "log10", [x]) => Ok(x.log10()),
                ("sin", [x]) => Ok(x.sin()),
                ("cos", [x]) => Ok(x.cos()),
                ("tan", [x]) => Ok(x.tan()),
                ("pow", [a, b]) => Ok(a.powf(*b)),
                ("min", [a, b]) => Ok(a.min(*b)),
                ("max", [a, b]) => Ok(a.max(*b)),
                ("hypot", [a, b]) => Ok(a.hypot(*b)),
                ("floor", [x]) => Ok(x.floor()),
                ("ceil", [x]) => Ok(x.ceil()),
                _ => Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    expr.span,
                    format!("unsupported call `{callee}` in constant parameter expression"),
                )),
            }
        }
        ExprKind::Str(_) | ExprKind::SysCall { .. } => Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            expr.span,
            "expression is not a compile-time numeric constant",
        )),
    }
}

/// Resolved net symbol: either a real model node or ground reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum NetSymbol {
    Node(NodeId, DisciplineKind),
    Ground,
}

/// Pending branch descriptor discovered before ground node ID assignment.
#[derive(Clone, Debug)]
pub(crate) struct PendingBranch {
    pub name: Option<String>,
    pub pos: NetSymbol,
    pub neg: NetSymbol,
    pub discipline: DisciplineKind,
    pub needs_flow: bool,
    pub r_ref_expr: Option<Expr>,
}

fn lower_module(module: &ModuleDecl, disciplines: &DisciplineTable) -> Result<VaModuleIr> {
    // 1. Validate ports, port_decls, and net/ground declarations.
    let mut port_index: HashMap<String, usize> = HashMap::new();
    let mut port_disciplines: Vec<Option<DisciplineKind>> = Vec::with_capacity(module.ports.len());
    for (idx, p) in module.ports.iter().enumerate() {
        if port_index.insert(p.clone(), idx).is_some() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                module.span,
                format!("duplicate port `{p}` in module `{}`", module.name),
            ));
        }
        port_disciplines.push(None);
    }

    for pdecl in &module.port_decls {
        let disc = match &pdecl.discipline {
            Some(d) => Some(disciplines.lookup_discipline(d).ok_or_else(|| {
                Diagnostic::new(
                    DiagnosticKind::Semantic,
                    pdecl.span,
                    format!("unknown discipline `{d}` on port declaration"),
                )
            })?),
            None => None,
        };
        for name in &pdecl.names {
            let Some(&idx) = port_index.get(name) else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    pdecl.span,
                    format!(
                        "port declaration `{name}` is not in module `{}` port list",
                        module.name
                    ),
                ));
            };
            if let Some(d) = disc {
                if let Some(prev) = port_disciplines[idx]
                    && prev != d
                {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        pdecl.span,
                        format!("conflicting disciplines declared for port `{name}`"),
                    ));
                }
                port_disciplines[idx] = Some(d);
            }
        }
    }

    let mut ground_names: HashSet<String> = HashSet::new();
    let mut internal_nodes: Vec<VaInternalNode> = Vec::new();
    let mut net_map: HashMap<String, NetSymbol> = HashMap::new();
    let mut uses_ground_reference = false;

    for net in &module.nets {
        if net.is_ground {
            uses_ground_reference = true;
            for name in &net.names {
                if port_index.contains_key(name) {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        net.span,
                        format!("external port `{name}` cannot be declared `ground`"),
                    ));
                }
                ground_names.insert(name.clone());
                net_map.insert(name.clone(), NetSymbol::Ground);
            }
            continue;
        }
        let disc = disciplines
            .lookup_discipline(&net.discipline)
            .ok_or_else(|| {
                Diagnostic::new(
                    DiagnosticKind::Semantic,
                    net.span,
                    format!("unknown discipline `{}`", net.discipline),
                )
            })?;
        if disc == DisciplineKind::Thermal {
            uses_ground_reference = true;
        }
        for name in &net.names {
            if let Some(&idx) = port_index.get(name) {
                if let Some(prev) = port_disciplines[idx]
                    && prev != disc
                {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        net.span,
                        format!("conflicting disciplines declared for port `{name}`"),
                    ));
                }
                port_disciplines[idx] = Some(disc);
            } else if ground_names.contains(name) {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    net.span,
                    format!(
                        "ground node `{name}` cannot also be declared `{}`",
                        net.discipline
                    ),
                ));
            } else if let Some(prev) = net_map.get(name) {
                if *prev
                    != NetSymbol::Node(
                        match *prev {
                            NetSymbol::Node(id, _) => id,
                            NetSymbol::Ground => unreachable!(),
                        },
                        disc,
                    )
                {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        net.span,
                        format!("conflicting disciplines declared for internal node `{name}`"),
                    ));
                }
            } else {
                let id = NodeId((module.ports.len() + internal_nodes.len()) as u32);
                let kind = match disc {
                    DisciplineKind::Electrical => VaInternalNodeKind::Electrical,
                    DisciplineKind::Thermal => VaInternalNodeKind::Thermal,
                };
                internal_nodes.push(VaInternalNode {
                    name: name.clone(),
                    kind,
                    node: id,
                });
                net_map.insert(name.clone(), NetSymbol::Node(id, disc));
            }
        }
    }

    let mut ports = Vec::with_capacity(module.ports.len());
    for (idx, name) in module.ports.iter().enumerate() {
        let disc = port_disciplines[idx].unwrap_or(DisciplineKind::Electrical);
        if disc == DisciplineKind::Thermal {
            uses_ground_reference = true;
        }
        let node = NodeId(idx as u32);
        ports.push(VaPort {
            name: name.clone(),
            discipline: disc,
            node,
        });
        net_map.insert(name.clone(), NetSymbol::Node(node, disc));
    }

    // 2. Validate parameters, localparams, bounds, and aliases.
    let mut params: Vec<VaParamDecl> = Vec::with_capacity(module.params.len());
    let mut param_map: HashMap<String, ParamId> = HashMap::new();
    let mut const_env: HashMap<String, f64> = HashMap::new();

    for p in &module.params {
        if param_map.contains_key(&p.name) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                p.span,
                format!("duplicate parameter `{}`", p.name),
            ));
        }
        let id = ParamId(params.len() as u32);
        let default = match p.ty {
            ParamType::Real => {
                let v = eval_const_expr(&p.default, &const_env)?;
                if !v.is_finite() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        p.default.span,
                        format!("parameter `{}` default must be finite", p.name),
                    ));
                }
                const_env.insert(p.name.clone(), v);
                ParamValue::Real(v)
            }
            ParamType::Integer => {
                let v = eval_const_expr(&p.default, &const_env)?;
                if !v.is_finite() || v.fract() != 0.0 {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        p.default.span,
                        format!(
                            "integer parameter `{}` default must be an exact integer",
                            p.name
                        ),
                    ));
                }
                let iv = v as i64;
                const_env.insert(p.name.clone(), iv as f64);
                ParamValue::Int(iv)
            }
            ParamType::String => match &p.default.kind {
                ExprKind::Str(s) => ParamValue::Str(s.clone()),
                _ => {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        p.default.span,
                        format!(
                            "string parameter `{}` default must be a string literal",
                            p.name
                        ),
                    ));
                }
            },
        };

        let mut bounds = Vec::with_capacity(p.bounds.len());
        for b in &p.bounds {
            let lower = eval_endpoint(&b.lower, &const_env)?;
            let upper = eval_endpoint(&b.upper, &const_env)?;
            bounds.push(ParamBoundIr {
                kind: b.kind,
                lower,
                lower_inclusive: b.lower_inclusive,
                upper,
                upper_inclusive: b.upper_inclusive,
                is_single: b.is_single,
                span: b.span,
            });
        }
        match &default {
            ParamValue::Real(v) => validate_param_bounds(&p.name, *v, &bounds, p.span)?,
            ParamValue::Int(v) => validate_param_bounds(&p.name, *v as f64, &bounds, p.span)?,
            ParamValue::Str(_) => {}
        }

        param_map.insert(p.name.clone(), id);
        params.push(VaParamDecl {
            id,
            name: p.name.clone(),
            ty: p.ty,
            is_local: p.is_local,
            default,
            bounds,
            span: p.span,
        });
    }

    let mut aliases: Vec<VaParamAlias> = Vec::with_capacity(module.aliases.len());
    for a in &module.aliases {
        let Some(&target) = param_map.get(&a.target) else {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                a.span,
                format!(
                    "`aliasparam {} = {}`: target parameter does not exist",
                    a.alias, a.target
                ),
            ));
        };
        if param_map.contains_key(&a.alias) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                a.span,
                format!(
                    "`aliasparam {}` collides with an existing parameter or alias",
                    a.alias
                ),
            ));
        }
        param_map.insert(a.alias.clone(), target);
        aliases.push(VaParamAlias {
            alias: a.alias.clone(),
            target,
        });
    }

    // 3. Validate analog functions (unique names, pure `input` parameters).
    let mut functions: HashMap<String, &AnalogFunctionDecl> = HashMap::new();
    for f in &module.functions {
        if functions.insert(f.name.clone(), f).is_some() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                f.span,
                format!("duplicate `analog function` `{}`", f.name),
            ));
        }
        for fp in &f.params {
            if fp.direction != PortDirection::Input {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    fp.span,
                    format!(
                        "pure `analog function` `{}` only supports `input` parameters (found `{}`)",
                        f.name, fp.name
                    ),
                ));
            }
        }
    }

    // 4. Register declared named branches.
    let mut pending_branches: Vec<PendingBranch> = Vec::new();
    let mut named_branch_map: HashMap<String, usize> = HashMap::new();
    let mut unnamed_flow_map: HashMap<(NetSymbol, NetSymbol), usize> = HashMap::new();

    for br in &module.branches {
        if named_branch_map.contains_key(&br.name) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                br.span,
                format!("duplicate branch `{}`", br.name),
            ));
        }
        let pos = resolve_net(&br.pos, &net_map, br.span)?;
        let neg = match &br.neg {
            Some(n) => resolve_net(n, &net_map, br.span)?,
            None => {
                uses_ground_reference = true;
                NetSymbol::Ground
            }
        };
        let disc = branch_discipline(pos, neg, br.span)?;
        let idx = pending_branches.len();
        pending_branches.push(PendingBranch {
            name: Some(br.name.clone()),
            pos,
            neg,
            discipline: disc,
            needs_flow: false,
            r_ref_expr: None,
        });
        named_branch_map.insert(br.name.clone(), idx);
    }

    // 5. Pre-scan analog blocks to discover:
    //    - single-node accesses (needing ground reference),
    //    - voltage/potential contributions V(...) <+ ... (needing flow nodes + linear R extraction),
    //    - flow reads I(...) (needing flow nodes).
    let numeric_params: HashSet<String> = param_map
        .iter()
        .filter(|&(_, pid)| params[pid.0 as usize].ty != ParamType::String)
        .map(|(name, _)| name.clone())
        .collect();
    for stmt in &module.analog_blocks {
        prescan_stmt(
            stmt,
            disciplines,
            &net_map,
            &named_branch_map,
            &numeric_params,
            &mut unnamed_flow_map,
            &mut pending_branches,
            &mut uses_ground_reference,
        )?;
    }

    // Synthesize Flow internal nodes for every branch with `needs_flow == true`.
    let mut flow_node_for_branch: Vec<Option<NodeId>> = vec![None; pending_branches.len()];
    let mut default_r_ref_for_branch: Vec<f64> = vec![DEFAULT_FLOW_R_REF; pending_branches.len()];
    for (idx, pb) in pending_branches.iter().enumerate() {
        if pb.needs_flow {
            uses_ground_reference = true;
            let r_ref = pb
                .r_ref_expr
                .as_ref()
                .and_then(|e| eval_const_expr(e, &const_env).ok())
                .filter(|r| r.is_finite() && *r > 0.0)
                .unwrap_or(DEFAULT_FLOW_R_REF);
            default_r_ref_for_branch[idx] = r_ref;
            let f_node = NodeId((ports.len() + internal_nodes.len()) as u32);
            let fname = match &pb.name {
                Some(n) => format!("flow_{n}"),
                None => format!("flow_{idx}"),
            };
            internal_nodes.push(VaInternalNode {
                name: fname,
                kind: VaInternalNodeKind::Flow {
                    branch: BranchId(idx as u32),
                    r_ref,
                },
                node: f_node,
            });
            flow_node_for_branch[idx] = Some(f_node);
        }
    }

    // Ground node index is strictly after all ports and all internal nodes (including Flow nodes).
    let ground_node =
        uses_ground_reference.then(|| NodeId((ports.len() + internal_nodes.len()) as u32));

    let resolve_node = |sym: NetSymbol| -> NodeId {
        match sym {
            NetSymbol::Node(id, _) => id,
            NetSymbol::Ground => ground_node.expect("ground node allocated when Ground referenced"),
        }
    };

    let mut branches: Vec<VaBranch> = Vec::with_capacity(pending_branches.len());
    for (idx, pb) in pending_branches.iter().enumerate() {
        branches.push(VaBranch {
            id: BranchId(idx as u32),
            name: pb.name.clone(),
            pos: resolve_node(pb.pos),
            neg: resolve_node(pb.neg),
            discipline: pb.discipline,
            flow_node: flow_node_for_branch[idx],
            r_ref: default_r_ref_for_branch[idx],
            r_ref_init: None,
        });
    }

    // 6. Run full IR lowerer: affine ddt splitting, BiasClass hoisting, analog function inlining,
    //    structured CFG, noise/limit/paths/junctions extraction.
    let mut lowerer = Lowerer::new(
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
    );

    // Lower optional linear-R expressions for flow branches into init_insts so runtime parameter
    // overrides automatically select optimal `r_ref`.
    for (idx, pb) in pending_branches.iter().enumerate() {
        if pb.needs_flow
            && let Some(r_expr) = &pb.r_ref_expr
        {
            lowerer.lower_branch_r_ref(BranchId(idx as u32), r_expr)?;
        }
    }

    lowerer.lower_module_body()?;
    Ok(lowerer.finish())
}

fn eval_endpoint(ep: &RangeEndpoint, env: &HashMap<String, f64>) -> Result<ParamBoundVal> {
    match ep {
        RangeEndpoint::NegInf => Ok(ParamBoundVal::NegInf),
        RangeEndpoint::PosInf => Ok(ParamBoundVal::PosInf),
        RangeEndpoint::Finite(e) => {
            let v = eval_const_expr(e, env)?;
            if v == f64::INFINITY {
                Ok(ParamBoundVal::PosInf)
            } else if v == f64::NEG_INFINITY {
                Ok(ParamBoundVal::NegInf)
            } else if v.is_nan() {
                Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    e.span,
                    "parameter range endpoint evaluated to NaN",
                ))
            } else {
                Ok(ParamBoundVal::Finite(v))
            }
        }
    }
}

pub(crate) fn resolve_net(
    name: &str,
    net_map: &HashMap<String, NetSymbol>,
    span: Span,
) -> Result<NetSymbol> {
    net_map.get(name).copied().ok_or_else(|| {
        Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("undeclared net or node `{name}`"),
        )
    })
}

pub(crate) fn branch_discipline(
    pos: NetSymbol,
    neg: NetSymbol,
    span: Span,
) -> Result<DisciplineKind> {
    match (pos, neg) {
        (NetSymbol::Node(_, d1), NetSymbol::Node(_, d2)) => {
            if d1 != d2 {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    "branch connects nodes with incompatible disciplines",
                ));
            }
            Ok(d1)
        }
        (NetSymbol::Node(_, d), NetSymbol::Ground) | (NetSymbol::Ground, NetSymbol::Node(_, d)) => {
            Ok(d)
        }
        (NetSymbol::Ground, NetSymbol::Ground) => Ok(DisciplineKind::Electrical),
    }
}

#[allow(clippy::too_many_arguments)]
fn prescan_stmt(
    stmt: &Stmt,
    disciplines: &DisciplineTable,
    net_map: &HashMap<String, NetSymbol>,
    named_branch_map: &HashMap<String, usize>,
    numeric_params: &HashSet<String>,
    unnamed_flow_map: &mut HashMap<(NetSymbol, NetSymbol), usize>,
    pending_branches: &mut Vec<PendingBranch>,
    uses_ground_reference: &mut bool,
) -> Result<()> {
    match stmt {
        Stmt::Block { vars, stmts, .. } => {
            for v in vars {
                for d in &v.decls {
                    if let Some(init) = &d.init {
                        prescan_expr(
                            init,
                            disciplines,
                            net_map,
                            named_branch_map,
                            unnamed_flow_map,
                            pending_branches,
                            uses_ground_reference,
                        )?;
                    }
                }
            }
            for s in stmts {
                prescan_stmt(
                    s,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
        }
        Stmt::Assign { value, .. } | Stmt::ExprStmt { expr: value, .. } => {
            prescan_expr(
                value,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
        }
        Stmt::Contribute {
            nature,
            target,
            value,
            span,
        } => {
            let is_potential = disciplines.potential_kind(nature).is_some();
            let is_flow = disciplines.flow_kind(nature).is_some();
            if !is_potential && !is_flow {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    *span,
                    format!("unknown branch access function `{nature}` in contribution"),
                ));
            }
            if target.neg.is_none() && !named_branch_map.contains_key(&target.pos) {
                *uses_ground_reference = true;
            }
            if is_potential {
                let (br_idx, _flipped) = get_or_create_flow_branch(
                    target,
                    *span,
                    net_map,
                    named_branch_map,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
                pending_branches[br_idx].needs_flow = true;
                if pending_branches[br_idx].r_ref_expr.is_none() {
                    let target_sig = BranchMatchTarget::from_pending(&pending_branches[br_idx]);
                    if let Some(r_expr) = extract_linear_r_coeff(
                        value,
                        &target_sig,
                        disciplines,
                        net_map,
                        named_branch_map,
                        numeric_params,
                    ) {
                        pending_branches[br_idx].r_ref_expr = Some(r_expr);
                    }
                }
            }
            prescan_expr(
                value,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
        }
        Stmt::If {
            cond,
            then_branch,
            else_branch,
            ..
        } => {
            prescan_expr(
                cond,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            prescan_stmt(
                then_branch,
                disciplines,
                net_map,
                named_branch_map,
                numeric_params,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            if let Some(eb) = else_branch {
                prescan_stmt(
                    eb,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
        }
        Stmt::While { cond, body, .. } => {
            prescan_expr(
                cond,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            prescan_stmt(
                body,
                disciplines,
                net_map,
                named_branch_map,
                numeric_params,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
        }
        Stmt::For {
            init,
            cond,
            step,
            body,
            ..
        } => {
            if let Some(i) = init {
                prescan_stmt(
                    i,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            if let Some(c) = cond {
                prescan_expr(
                    c,
                    disciplines,
                    net_map,
                    named_branch_map,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            if let Some(s) = step {
                prescan_stmt(
                    s,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            prescan_stmt(
                body,
                disciplines,
                net_map,
                named_branch_map,
                numeric_params,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
        }
        Stmt::Case {
            expr,
            arms,
            default,
            ..
        } => {
            prescan_expr(
                expr,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            for (pats, body) in arms {
                for p in pats {
                    prescan_expr(
                        p,
                        disciplines,
                        net_map,
                        named_branch_map,
                        unnamed_flow_map,
                        pending_branches,
                        uses_ground_reference,
                    )?;
                }
                prescan_stmt(
                    body,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            if let Some(d) = default {
                prescan_stmt(
                    d,
                    disciplines,
                    net_map,
                    named_branch_map,
                    numeric_params,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
        }
        Stmt::Empty { .. } => {}
    }
    Ok(())
}

fn prescan_expr(
    expr: &Expr,
    disciplines: &DisciplineTable,
    net_map: &HashMap<String, NetSymbol>,
    named_branch_map: &HashMap<String, usize>,
    unnamed_flow_map: &mut HashMap<(NetSymbol, NetSymbol), usize>,
    pending_branches: &mut Vec<PendingBranch>,
    uses_ground_reference: &mut bool,
) -> Result<()> {
    match &expr.kind {
        ExprKind::Unary { expr: inner, .. } => prescan_expr(
            inner,
            disciplines,
            net_map,
            named_branch_map,
            unnamed_flow_map,
            pending_branches,
            uses_ground_reference,
        ),
        ExprKind::Binary { lhs, rhs, .. } => {
            prescan_expr(
                lhs,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            prescan_expr(
                rhs,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            prescan_expr(
                cond,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            prescan_expr(
                then_expr,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )?;
            prescan_expr(
                else_expr,
                disciplines,
                net_map,
                named_branch_map,
                unnamed_flow_map,
                pending_branches,
                uses_ground_reference,
            )
        }
        ExprKind::Call { callee, args } => {
            if disciplines.potential_kind(callee).is_some() {
                if args.len() == 1
                    && let ExprKind::Ident(n) = &args[0].kind
                    && !named_branch_map.contains_key(n)
                {
                    *uses_ground_reference = true;
                }
                return Ok(());
            }
            if disciplines.flow_kind(callee).is_some() {
                let target = parse_branch_access_args(callee, args, expr.span)?;
                let (br_idx, _) = get_or_create_flow_branch(
                    &target,
                    expr.span,
                    net_map,
                    named_branch_map,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
                pending_branches[br_idx].needs_flow = true;
                return Ok(());
            }
            for a in args {
                prescan_expr(
                    a,
                    disciplines,
                    net_map,
                    named_branch_map,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            Ok(())
        }
        ExprKind::SysCall { args, .. } => {
            for a in args {
                prescan_expr(
                    a,
                    disciplines,
                    net_map,
                    named_branch_map,
                    unnamed_flow_map,
                    pending_branches,
                    uses_ground_reference,
                )?;
            }
            Ok(())
        }
        _ => Ok(()),
    }
}

pub(crate) fn parse_branch_access_args(
    callee: &str,
    args: &[Expr],
    span: Span,
) -> Result<BranchAccess> {
    match args {
        [a] => match &a.kind {
            ExprKind::Ident(name) => Ok(BranchAccess {
                pos: name.clone(),
                neg: None,
            }),
            _ => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                a.span,
                format!("`{callee}(...)` expects node or branch identifier"),
            )),
        },
        [a, b] => match (&a.kind, &b.kind) {
            (ExprKind::Ident(p), ExprKind::Ident(n)) => Ok(BranchAccess {
                pos: p.clone(),
                neg: Some(n.clone()),
            }),
            _ => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("`{callee}(p, n)` expects node identifiers"),
            )),
        },
        _ => Err(Diagnostic::new(
            DiagnosticKind::Semantic,
            span,
            format!("`{callee}` expects 1 or 2 arguments, got {}", args.len()),
        )),
    }
}

fn get_or_create_flow_branch(
    target: &BranchAccess,
    span: Span,
    net_map: &HashMap<String, NetSymbol>,
    named_branch_map: &HashMap<String, usize>,
    unnamed_flow_map: &mut HashMap<(NetSymbol, NetSymbol), usize>,
    pending_branches: &mut Vec<PendingBranch>,
    uses_ground_reference: &mut bool,
) -> Result<(usize, bool)> {
    if target.neg.is_none()
        && let Some(&idx) = named_branch_map.get(&target.pos)
    {
        return Ok((idx, false));
    }
    let pos = resolve_net(&target.pos, net_map, span)?;
    let neg = match &target.neg {
        Some(n) => resolve_net(n, net_map, span)?,
        None => {
            *uses_ground_reference = true;
            NetSymbol::Ground
        }
    };
    if let Some(&idx) = unnamed_flow_map.get(&(pos, neg)) {
        return Ok((idx, false));
    }
    if let Some(&idx) = unnamed_flow_map.get(&(neg, pos)) {
        return Ok((idx, true));
    }
    let disc = branch_discipline(pos, neg, span)?;
    let idx = pending_branches.len();
    pending_branches.push(PendingBranch {
        name: None,
        pos,
        neg,
        discipline: disc,
        needs_flow: true,
        r_ref_expr: None,
    });
    unnamed_flow_map.insert((pos, neg), idx);
    Ok((idx, false))
}

struct BranchMatchTarget {
    name: Option<String>,
    pos: NetSymbol,
    neg: NetSymbol,
}

impl BranchMatchTarget {
    fn from_pending(pb: &PendingBranch) -> Self {
        Self {
            name: pb.name.clone(),
            pos: pb.pos,
            neg: pb.neg,
        }
    }
}

fn is_flow_call_for_branch(
    expr: &Expr,
    target: &BranchMatchTarget,
    disciplines: &DisciplineTable,
    net_map: &HashMap<String, NetSymbol>,
    named_branch_map: &HashMap<String, usize>,
) -> bool {
    let ExprKind::Call { callee, args } = &expr.kind else {
        return false;
    };
    if disciplines.flow_kind(callee).is_none() {
        return false;
    }
    match args.as_slice() {
        [a] => {
            if let ExprKind::Ident(n) = &a.kind {
                if let Some(tname) = &target.name
                    && n == tname
                {
                    return true;
                }
                if !named_branch_map.contains_key(n)
                    && let Some(&sym) = net_map.get(n)
                {
                    return sym == target.pos && target.neg == NetSymbol::Ground;
                }
            }
            false
        }
        [a, b] => {
            if let (ExprKind::Ident(p), ExprKind::Ident(n)) = (&a.kind, &b.kind)
                && let (Some(&sp), Some(&sn)) = (net_map.get(p), net_map.get(n))
            {
                return (sp == target.pos && sn == target.neg)
                    || (sp == target.neg && sn == target.pos);
            }
            false
        }
        _ => false,
    }
}

fn is_static_param_expr(expr: &Expr, numeric_params: &HashSet<String>) -> bool {
    match &expr.kind {
        ExprKind::Real(_) | ExprKind::Int(_) => true,
        ExprKind::Ident(name) => numeric_params.contains(name),
        ExprKind::Unary { expr: inner, .. } => is_static_param_expr(inner, numeric_params),
        ExprKind::Binary { op, lhs, rhs } => {
            !matches!(op, BinaryOp::And | BinaryOp::Or)
                && is_static_param_expr(lhs, numeric_params)
                && is_static_param_expr(rhs, numeric_params)
        }
        ExprKind::Call { callee, args } => {
            matches!(
                callee.as_str(),
                "abs"
                    | "sqrt"
                    | "exp"
                    | "expm1"
                    | "limexp"
                    | "ln"
                    | "ln1p"
                    | "log"
                    | "log10"
                    | "sin"
                    | "cos"
                    | "tan"
                    | "asin"
                    | "acos"
                    | "atan"
                    | "sinh"
                    | "cosh"
                    | "tanh"
                    | "asinh"
                    | "acosh"
                    | "atanh"
                    | "floor"
                    | "ceil"
                    | "pow"
                    | "min"
                    | "max"
                    | "hypot"
                    | "atan2"
                    | "smooth_pos"
            ) && args.iter().all(|a| is_static_param_expr(a, numeric_params))
        }
        ExprKind::SysCall { name, args } => {
            matches!(name.as_str(), "temperature" | "vt" | "mfactor")
                && args.iter().all(|a| is_static_param_expr(a, numeric_params))
        }
        _ => false,
    }
}

/// Extract a positive linear resistance coefficient `R` from additive terms of
/// `V(br) <+ R * I(br) + ...` so `Flow { r_ref }` uses optimal unit scaling.
fn extract_linear_r_coeff(
    expr: &Expr,
    target: &BranchMatchTarget,
    disciplines: &DisciplineTable,
    net_map: &HashMap<String, NetSymbol>,
    named_branch_map: &HashMap<String, usize>,
    numeric_params: &HashSet<String>,
) -> Option<Expr> {
    match &expr.kind {
        ExprKind::Binary {
            op: BinaryOp::Add | BinaryOp::Sub,
            lhs,
            rhs,
        } => extract_linear_r_coeff(
            lhs,
            target,
            disciplines,
            net_map,
            named_branch_map,
            numeric_params,
        )
        .or_else(|| {
            extract_linear_r_coeff(
                rhs,
                target,
                disciplines,
                net_map,
                named_branch_map,
                numeric_params,
            )
        }),
        ExprKind::Unary {
            op: UnaryOp::Pos,
            expr: inner,
        } => extract_linear_r_coeff(
            inner,
            target,
            disciplines,
            net_map,
            named_branch_map,
            numeric_params,
        ),
        ExprKind::Binary {
            op: BinaryOp::Mul,
            lhs,
            rhs,
        } => {
            if is_flow_call_for_branch(rhs, target, disciplines, net_map, named_branch_map)
                && is_static_param_expr(lhs, numeric_params)
            {
                Some((**lhs).clone())
            } else if is_flow_call_for_branch(lhs, target, disciplines, net_map, named_branch_map)
                && is_static_param_expr(rhs, numeric_params)
            {
                Some((**rhs).clone())
            } else {
                None
            }
        }
        ExprKind::Binary {
            op: BinaryOp::Div,
            lhs,
            rhs,
        } => {
            if is_flow_call_for_branch(lhs, target, disciplines, net_map, named_branch_map)
                && is_static_param_expr(rhs, numeric_params)
            {
                Some(Expr::new(
                    ExprKind::Binary {
                        op: BinaryOp::Div,
                        lhs: Box::new(Expr::new(ExprKind::Real(1.0), expr.span)),
                        rhs: rhs.clone(),
                    },
                    expr.span,
                ))
            } else {
                None
            }
        }
        _ => None,
    }
}
