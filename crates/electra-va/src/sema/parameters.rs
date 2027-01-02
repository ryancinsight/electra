use super::bounds::{endpoint, validate};
use super::*;
pub(super) struct Declarations<'a> {
    pub params: Vec<VaParamDecl>,
    pub param_map: HashMap<String, ParamId>,
    pub aliases: Vec<VaParamAlias>,
    pub const_env: HashMap<&'a str, Number>,
}
pub(super) fn lower(module: &ModuleDecl) -> Result<Declarations<'_>> {
    let mut params: Vec<VaParamDecl> = Vec::with_capacity(module.params.len());
    let mut param_map: HashMap<String, ParamId> = HashMap::new();
    let mut const_env: HashMap<&str, Number> = HashMap::new();

    for (i, p) in module.params.iter().enumerate() {
        if param_map.contains_key(&p.name) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                p.span,
                format!("duplicate parameter `{}`", p.name),
            ));
        }
        let id = ParamId(i as u32);
        param_map.insert(p.name.clone(), id);
    }

    let mut synonyms: HashMap<ParamId, Vec<&str>> = HashMap::new();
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
        synonyms.entry(target).or_default().push(&a.alias);
        aliases.push(VaParamAlias {
            alias: a.alias.clone(),
            target,
        });
    }

    for p in &module.params {
        let id = ParamId(params.len() as u32);
        if p.ty != ParamType::String {
            constants::check(&p.default, &const_env)?;
        }
        for b in &p.bounds {
            for e in [&b.lower, &b.upper] {
                if let RangeEndpoint::Finite(x) = e {
                    constants::check(x, &const_env)?;
                }
            }
        }
        let default = resolve(p.ty, &p.name, &p.default, None, &const_env)?;
        let bounds = p
            .bounds
            .iter()
            .map(|b| bound(b, &const_env))
            .collect::<Result<Vec<_>>>()?;
        if let Some(v) = Number::from_param(&default) {
            validate(&p.name, v, &bounds, p.span)?;
            const_env.insert(&p.name, v);
            for &name in synonyms.get(&id).into_iter().flatten() {
                const_env.insert(name, v);
            }
        }

        params.push(VaParamDecl {
            id,
            name: p.name.clone(),
            ty: p.ty,
            is_local: p.is_local,
            default_expr: p.default.clone(),
            bound_exprs: p.bounds.clone(),
            default,
            bounds,
            span: p.span,
        });
    }

    Ok(Declarations {
        params,
        param_map,
        aliases,
        const_env,
    })
}
fn bound(b: &crate::ast::RangeBound, env: &HashMap<&str, Number>) -> Result<ParamBoundIr> {
    Ok(ParamBoundIr {
        kind: b.kind,
        lower: endpoint(&b.lower, env)?,
        upper: endpoint(&b.upper, env)?,
        lower_inclusive: b.lower_inclusive,
        upper_inclusive: b.upper_inclusive,
        is_single: b.is_single,
        span: b.span,
    })
}
fn resolve(
    ty: ParamType,
    name: &str,
    expr: &Expr,
    supplied: Option<&ParamValue>,
    env: &HashMap<&str, Number>,
) -> Result<ParamValue> {
    let invalid = || {
        Diagnostic::new(
            DiagnosticKind::Semantic,
            expr.span,
            format!(
                "parameter `{name}` requires a finite {ty:?} value with exact integer assignments"
            ),
        )
    };
    if ty == ParamType::String {
        return match (supplied, &expr.kind) {
            (Some(ParamValue::Str(s)), _) | (None, ExprKind::Str(s)) => {
                Ok(ParamValue::Str(s.clone()))
            }
            _ => Err(invalid()),
        };
    }
    let x = match supplied {
        Some(v) => Number::from_param(v).ok_or_else(invalid)?,
        None => eval_const_expr(expr, env)?,
    };
    if ty == ParamType::Real && x.real().is_finite() {
        Ok(ParamValue::Real(x.real()))
    } else if ty == ParamType::Integer && !matches!(x,Number::Real(r) if r.fract()!=0.) {
        x.integer().map(ParamValue::Int).ok_or_else(invalid)
    } else {
        Err(invalid())
    }
}

/// Resolve all names before evaluation so caller order cannot affect dependencies.
/// Induction invariant at entry i: env holds exactly the effective numeric
/// declarations before i, including locals. Banks are owned by this instance.
pub(crate) fn resolve_parameters(
    ir: &VaModuleIr,
    overrides: &[(&str, ParamValue)],
) -> Result<(Vec<f64>, Vec<i64>, Vec<bool>)> {
    let n = ir.params.len();
    let mut synonyms: HashMap<ParamId, Vec<&str>> = HashMap::new();
    let mut values = HashMap::with_capacity(overrides.len());
    if !overrides.is_empty() {
        let mut names = HashMap::with_capacity(n + ir.aliases.len());
        for (i, p) in ir.params.iter().enumerate() {
            names.insert(p.name.as_str(), i);
        }
        for a in &ir.aliases {
            synonyms.entry(a.target).or_default().push(&a.alias);
            names.insert(&a.alias, a.target.0 as usize);
        }
        for &(name, ref value) in overrides {
            let Some((&i, p)) = names.get(name).and_then(|i| Some((i, ir.params.get(*i)?))) else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    Span::default(),
                    format!("unknown parameter override `{name}`"),
                ));
            };
            if p.is_local {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    p.span,
                    format!("cannot override `localparam` `{}`", p.name),
                ));
            }
            if values.insert(i, value).is_some() {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    p.span,
                    format!("duplicate override of `{}`", p.name),
                ));
            }
        }
    }
    let mut reals = vec![0.; n];
    let mut ints = vec![0; n];
    let mut given = vec![false; n];
    let mut env = HashMap::new();
    let mut bounds = Vec::new();
    for (i, p) in ir.params.iter().enumerate() {
        let effective;
        let (value, ranges) = if overrides.is_empty() {
            (&p.default, &p.bounds)
        } else {
            let supplied = values.get(&i).copied();
            given[i] = supplied.is_some();
            effective = resolve(p.ty, &p.name, &p.default_expr, supplied, &env)?;
            bounds.clear();
            for b in &p.bound_exprs {
                bounds.push(bound(b, &env)?);
            }
            (&effective, &bounds)
        };
        if let Some(x) = Number::from_param(value) {
            validate(&p.name, x, ranges, p.span)?;
            if !overrides.is_empty() {
                env.insert(p.name.as_str(), x);
                for &name in synonyms.get(&p.id).into_iter().flatten() {
                    env.insert(name, x);
                }
            }
        }
        match value {
            ParamValue::Int(v) => ints[i] = *v,
            ParamValue::Real(v) => reals[i] = *v,
            ParamValue::Str(_) => {}
        }
    }
    Ok((reals, ints, given))
}
