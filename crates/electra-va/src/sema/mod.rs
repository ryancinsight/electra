//! Semantic analysis, discipline/parameter validation, flow-branch synthesis, affine `ddt(...)`
//! splitting, `BiasClass` hoisting, and IR lowering for Verilog-A modules.

mod bounds;
mod branches;
mod constants;
mod disciplines;
mod lower;
mod parameters;
mod scan;
pub use bounds::validate_param_bounds;
use constants::{Number, eval_const_expr};
use disciplines::DisciplineTable;
pub(crate) use parameters::resolve_parameters;
use scan::prescan_stmt;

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
    let parameters::Declarations {
        params,
        param_map,
        aliases,
        const_env,
    } = parameters::lower(module)?;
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
                .map(Number::real)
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
