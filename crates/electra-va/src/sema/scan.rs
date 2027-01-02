use super::branches::*;
use super::*;
#[allow(clippy::too_many_arguments)]
pub(super) fn prescan_stmt(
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
