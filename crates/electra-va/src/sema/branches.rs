use super::*;
pub(super) fn get_or_create_flow_branch(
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

pub(super) struct BranchMatchTarget {
    name: Option<String>,
    pos: NetSymbol,
    neg: NetSymbol,
}

impl BranchMatchTarget {
    pub(super) fn from_pending(pb: &PendingBranch) -> Self {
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
pub(super) fn extract_linear_r_coeff(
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
