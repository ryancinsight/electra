use super::{
    super::value::{
        Dim, DimExpr, DimValue, Unit, Value, is_unit_token, parse_plain_number, strip_outer_braces,
    },
    source::{Deck, Loc},
};
use crate::FileError;

pub(super) struct RawParameter<'a> {
    pub name: &'a str,
    pub raw: &'a str,
    pub at: Loc,
}

#[derive(Clone, Debug)]
pub(super) enum ParamInit {
    Const(DimValue),
    Expr(DimExpr),
}

#[derive(Clone, Debug)]
pub(super) struct CompiledParam<'a> {
    pub name: &'a str,
    pub dim: Dim,
    pub init: ParamInit,
}

pub(super) fn identifier(name: &str) -> Result<(), String> {
    if name.is_empty() || name.contains(['/', '{', '}', '=']) {
        Err(format!("invalid hierarchy identifier '{name}'"))
    } else {
        Ok(())
    }
}

/// Split a `.param` card body into `(name, raw_value)` assignments, keeping `{...}`
/// and `(...)` expressions intact across internal whitespace.
pub(super) fn parse_param_assignments(body: &str) -> Result<Vec<(&str, &str)>, String> {
    let mut found = Vec::new();
    let mut rest = body.trim();
    if rest.is_empty() {
        return Err("empty .param declaration".into());
    }
    while !rest.is_empty() {
        let (name, tail) = rest
            .split_once('=')
            .ok_or_else(|| format!("expected name=value, got '{rest}'"))?;
        let name = name.trim();
        identifier(name)?;
        let tail = tail.trim_start();
        if tail.is_empty() {
            return Err(format!("{name}: missing value"));
        }
        let (val, after) = take_value_slice(tail)?;
        found.push((name, val));
        rest = after.trim_start();
    }
    Ok(found)
}

fn take_value_slice(s: &str) -> Result<(&str, &str), String> {
    if s.starts_with('{') {
        let mut depth = 0usize;
        for (i, ch) in s.char_indices() {
            match ch {
                '{' => depth += 1,
                '}' => {
                    depth -= 1;
                    if depth == 0 {
                        return Ok((&s[..=i], &s[i + 1..]));
                    }
                }
                _ => {}
            }
        }
        return Err(".param: unterminated '{'".into());
    }
    let mut paren = 0usize;
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        match bytes[i] {
            b'(' => paren += 1,
            b')' => paren = paren.saturating_sub(1),
            b if b.is_ascii_whitespace() && paren == 0 => break,
            _ => {}
        }
        i += 1;
    }
    if paren != 0 {
        return Err(".param: unterminated '('".into());
    }
    let val = &s[..i];
    let after = &s[i..];
    if parse_plain_number(val).is_some() {
        let trimmed = after.trim_start();
        let next_end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
        let next_tok = &trimmed[..next_end];
        let is_next_assign =
            next_tok.contains('=') || trimmed[next_end..].trim_start().starts_with('=');
        if !next_tok.is_empty() && !is_next_assign && is_unit_token(next_tok) {
            let lead_ws = after.len() - trimmed.len();
            let total_end = i + lead_ws + next_end;
            return Ok((&s[..total_end], &s[total_end..]));
        }
    }
    Ok((val, after))
}

pub(super) fn declare_raw<'a>(
    params: &mut Vec<RawParameter<'a>>,
    name: &'a str,
    raw: &'a str,
    at: Loc,
) -> Result<(), String> {
    identifier(name)?;
    if params.iter().any(|p| p.name.eq_ignore_ascii_case(name)) {
        return Err(format!("duplicate parameter {name}"));
    }
    if raw.is_empty() {
        return Err(format!("{name}: missing value"));
    }
    params.push(RawParameter { name, raw, at });
    Ok(())
}

/// True when a `.param` RHS should be compiled as a dimensional arithmetic expression
/// rather than a single literal token (so bare untyped `.param r=5` still reports `needs a unit`).
pub(super) fn is_param_expr(raw: &str) -> bool {
    let trimmed = raw.trim();
    if trimmed.contains([
        '{', '}', '(', ')', '*', '/', '^', '?', ':', '<', '>', '&', '|', '!',
    ]) {
        return true;
    }
    // Check for binary `+` or `-` (or repeated unary signs) outside scientific notation exponents (`1e-3`, `1E+3`).
    let bytes = trimmed.as_bytes();
    for (idx, &b) in bytes.iter().enumerate() {
        if idx > 0 && (b == b'+' || b == b'-') && !matches!(bytes[idx - 1], b'e' | b'E') {
            return true;
        }
    }
    // Pure identifier or unary-signed identifier referencing another parameter
    // (e.g. `.param b=a`, `.param b=-v1`, `.param b=+v1`), while keeping signed
    // bare numbers like `-5` on the literal path so untyped `.param r=-5` still
    // reports `needs a unit`.
    let body = trimmed
        .strip_prefix(['+', '-'])
        .map_or(trimmed, str::trim_start);
    body.bytes()
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
}

/// Resolve all parameter declarations of a block (handling forward references, cycle
/// detection, and bind-time dimensional checking) and return `(compiled_params, eval_order)`.
pub(super) fn compile_block_params<'a>(
    raw_params: &[RawParameter<'a>],
    deck: &Deck,
) -> Result<(Vec<CompiledParam<'a>>, Vec<usize>), FileError> {
    let n = raw_params.len();
    let mut state = vec![0u8; n]; // 0 = unvisited, 1 = visiting, 2 = done
    let mut compiled: Vec<Option<CompiledParam<'a>>> = vec![None; n];
    let mut eval_order = Vec::with_capacity(n);

    fn visit<'a>(
        idx: usize,
        raw_params: &[RawParameter<'a>],
        state: &mut [u8],
        compiled: &mut [Option<CompiledParam<'a>>],
        eval_order: &mut Vec<usize>,
        deck: &Deck,
    ) -> Result<Dim, FileError> {
        if state[idx] == 2 {
            return Ok(compiled[idx].as_ref().expect("resolved").dim);
        }
        let param = &raw_params[idx];
        if state[idx] == 1 {
            return Err(deck.error(
                param.at,
                format!("cyclic definition of parameter '{}'", param.name),
            ));
        }
        state[idx] = 1;
        let result = if !is_param_expr(param.raw) {
            let val = Value::literal_dim(param.raw)
                .map_err(|e| deck.error(param.at, format!("{}: {e}", param.name)))?;
            CompiledParam {
                name: param.name,
                dim: val.dim,
                init: ParamInit::Const(val),
            }
        } else {
            // Collect any referenced local parameters first so we can resolve them via DFS
            // without re-entering a borrowed closure.
            let mut dep_err: Option<FileError> = None;
            let expr = DimExpr::compile(param.raw, |ident| {
                let Some(dep_idx) = raw_params
                    .iter()
                    .position(|p| p.name.eq_ignore_ascii_case(ident))
                else {
                    return Err(format!("unknown local parameter {ident}"));
                };
                match visit(dep_idx, raw_params, state, compiled, eval_order, deck) {
                    Ok(dim) => Ok((dep_idx, dim)),
                    Err(e) => {
                        let msg = e.error.message.clone();
                        dep_err = Some(e);
                        Err(msg)
                    }
                }
            });
            match expr {
                Ok(expr) => {
                    let dim = expr.dim();
                    CompiledParam {
                        name: param.name,
                        dim,
                        init: ParamInit::Expr(expr),
                    }
                }
                Err(msg) => {
                    if let Some(e) = dep_err {
                        return Err(e);
                    }
                    return Err(deck.error(param.at, format!("{}: {msg}", param.name)));
                }
            }
        };
        let dim = result.dim;
        compiled[idx] = Some(result);
        state[idx] = 2;
        eval_order.push(idx);
        Ok(dim)
    }

    for i in 0..n {
        if state[i] == 0 {
            visit(
                i,
                raw_params,
                &mut state,
                &mut compiled,
                &mut eval_order,
                deck,
            )?;
        }
    }

    // Also eagerly evaluate non-dependent defaults at compile time so division by zero or
    // invalid domain in root `.param` expressions is caught immediately.
    let compiled: Vec<CompiledParam<'a>> = compiled
        .into_iter()
        .map(|p| p.expect("all params resolved"))
        .collect();
    let mut probe_env = vec![
        DimValue {
            value: 0.0,
            dim: Dim::DIMENSIONLESS
        };
        n
    ];
    for &idx in &eval_order {
        let val = match &compiled[idx].init {
            ParamInit::Const(v) => *v,
            ParamInit::Expr(expr) => expr.eval(&probe_env).map_err(|e| {
                deck.error(raw_params[idx].at, format!("{}: {e}", raw_params[idx].name))
            })?,
        };
        probe_env[idx] = val;
    }

    Ok((compiled, eval_order))
}

#[derive(Clone, Debug)]
pub(super) enum Operand {
    Constant(DimValue),
    Parameter(usize),
    Expr(DimExpr),
}

impl Operand {
    /// Bind a token to a target physical `Unit` (with bind-time dimension checking).
    pub fn bind_unit(token: &str, want: Unit, params: &[CompiledParam]) -> Result<Self, String> {
        Self::bind_dim(token, want.dim(), Some(want), params)
    }

    /// Bind a spaced quantity literal `number_token unit_token` to a target `Dim`.
    pub fn bind_dim_spaced(
        number_token: &str,
        unit_token: &str,
        want_dim: Dim,
    ) -> Result<Self, String> {
        let dim_val = DimValue::parse_spaced(number_token, unit_token)?;
        if dim_val.dim != want_dim {
            return Err(format!("expected {want_dim}, got {}", dim_val.dim));
        }
        Ok(Self::Constant(dim_val))
    }

    /// Bind a token to a target `Dim` (e.g. a subcircuit formal parameter's dimension).
    pub fn bind_dim(
        token: &str,
        want_dim: Dim,
        want_unit: Option<Unit>,
        params: &[CompiledParam],
    ) -> Result<Self, String> {
        if let Some(inner) = strip_outer_braces(token) {
            let trimmed = inner.trim();
            // Fast path for a bare single parameter reference `{key}`: keeps exact diagnostic wording.
            let plain_ident = !trimmed.is_empty()
                && trimmed
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'$')
                && trimmed
                    .bytes()
                    .next()
                    .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_');
            if plain_ident {
                if let Some(i) = params
                    .iter()
                    .position(|p| p.name.eq_ignore_ascii_case(trimmed))
                {
                    let got = params[i].dim;
                    if got != want_dim {
                        return Err(format!(
                            "parameter {trimmed}: expected {want_dim}, got {got}"
                        ));
                    }
                    return Ok(Self::Parameter(i));
                }
                if !trimmed.eq_ignore_ascii_case("pi") && !trimmed.eq_ignore_ascii_case("e") {
                    return Err(format!("unknown local parameter {trimmed}"));
                }
            }
            let expr = DimExpr::compile(trimmed, |ident| {
                params
                    .iter()
                    .position(|p| p.name.eq_ignore_ascii_case(ident))
                    .map(|i| (i, params[i].dim))
                    .ok_or_else(|| format!("unknown local parameter {ident}"))
            })?;
            if expr.dim() != want_dim {
                return Err(format!("expected {want_dim}, got {}", expr.dim()));
            }
            Ok(Self::Expr(expr))
        } else if let Some(unit) = want_unit {
            unit.value(token)
                .map(|v| Self::Constant(DimValue::from_value(v)))
        } else {
            // Subcircuit formal parameter whose dimension is a general SI `Dim` (e.g. `Hz`, `m`, `W`).
            let mut parts = token.split_whitespace();
            if let (Some(num), Some(unit_tok), None) = (parts.next(), parts.next(), parts.next())
                && parse_plain_number(num).is_some()
                && is_unit_token(unit_tok)
            {
                return Self::bind_dim_spaced(num, unit_tok, want_dim);
            }
            if is_param_expr(token) {
                let expr = DimExpr::compile(token, |ident| {
                    params
                        .iter()
                        .position(|p| p.name.eq_ignore_ascii_case(ident))
                        .map(|i| (i, params[i].dim))
                        .ok_or_else(|| format!("unknown local parameter {ident}"))
                })?;
                if expr.dim() != want_dim {
                    return Err(format!("expected {want_dim}, got {}", expr.dim()));
                }
                return Ok(Self::Expr(expr));
            }
            if let Some(dim_val) = DimValue::parse_labelled(token)? {
                if dim_val.dim != want_dim {
                    return Err(format!("expected {want_dim}, got {}", dim_val.dim));
                }
                return Ok(Self::Constant(dim_val));
            }
            let raw = super::super::number::magnitude(token)
                .ok_or_else(|| format!("invalid finite {want_dim} magnitude '{token}'"))?;
            Ok(Self::Constant(DimValue {
                value: raw,
                dim: want_dim,
            }))
        }
    }

    pub fn eval_dim(&self, env: &[DimValue]) -> Result<DimValue, String> {
        match self {
            Self::Constant(v) => Ok(*v),
            Self::Parameter(i) => Ok(env[*i]),
            Self::Expr(expr) => expr.eval(env),
        }
    }

    pub fn eval_value(&self, unit: Unit, env: &[DimValue]) -> Result<Value, String> {
        self.eval_dim(env)?.into_unit(unit)
    }
}
