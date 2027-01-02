//! An expression's operands select its operation before the enclosing assignment.
//! Preserve VM Bool separately because only Int/Int arithmetic is integral.
use super::*;
use crate::ir::{BinaryIntOp as I, BinaryRealOp as R, CmpOp, UnaryIntOp as U, arithmetic::*};
use Number::*;

#[derive(Clone, Copy, Debug)]
pub(super) enum Number {
    Int(i64),
    Real(f64),
    Bool(bool),
}
impl Number {
    pub fn from_param(p: &ParamValue) -> Option<Self> {
        match p {
            ParamValue::Int(i) => Some(Int(*i)),
            ParamValue::Real(v) => Some(Real(*v)),
            ParamValue::Str(_) => None,
        }
    }
    pub fn real(self) -> f64 {
        match self {
            Real(r) => r,
            Int(i) => i as f64,
            Bool(b) => f64::from(b),
        }
    }
    pub fn integer(self) -> Option<i64> {
        match self {
            Real(r) => truncate(r),
            Int(i) => Some(i),
            Bool(b) => Some(i64::from(b)),
        }
    }
    fn binary(self, op: BinaryOp, other: Self) -> Option<Self> {
        use BinaryOp::*;
        let pair = match (self, other) {
            (Int(a), Int(b)) => Some((a, b)),
            _ => None,
        };
        let real = |op| binary_real(op, self.real(), other.real()).map(Real);
        let integer = |op| binary_integer(op, self.integer()?, other.integer()?).map(Int);
        let arithmetic = |i, r| if pair.is_some() { integer(i) } else { real(r) };
        let compare = |op| {
            Some(Bool(match pair {
                Some((a, b)) => compare_integer(op, a, b),
                None => compare_real(op, self.real(), other.real()),
            }))
        };
        match op {
            Add => arithmetic(I::Add, R::Add),
            Sub => arithmetic(I::Sub, R::Sub),
            Mul => arithmetic(I::Mul, R::Mul),
            Div => arithmetic(I::Div, R::Div),
            Pow => real(R::Pow),
            Rem => integer(I::Rem),
            BitAnd => integer(I::BitAnd),
            BitOr => integer(I::BitOr),
            BitXor => integer(I::BitXor),
            Shl => integer(I::Shl),
            Shr => integer(I::Shr),
            Eq => compare(CmpOp::Eq),
            Ne => compare(CmpOp::Ne),
            Lt => compare(CmpOp::Lt),
            Le => compare(CmpOp::Le),
            Gt => compare(CmpOp::Gt),
            Ge => compare(CmpOp::Ge),
            And | Or => Some(Bool(other.real() != 0.0)), // lhs has already selected the rhs
        }
    }
}

/// Check names and call signatures even on a short-circuited branch. Numeric
/// domain checks belong to evaluation, since overrides can change reachability.
pub(super) fn check(expr: &Expr, env: &HashMap<&str, Number>) -> Result<()> {
    let visit = |x| check(x, env);
    match &expr.kind {
        ExprKind::Inf | ExprKind::Real(_) | ExprKind::Int(_) => return Ok(()),
        ExprKind::Ident(name) if env.contains_key(name.as_str()) => return Ok(()),
        ExprKind::Unary { expr, .. } => return visit(expr),
        ExprKind::Binary { lhs, rhs, .. } => {
            visit(lhs)?;
            return visit(rhs);
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            visit(cond)?;
            visit(then_expr)?;
            return visit(else_expr);
        }
        ExprKind::Call { callee, args }
            if (args.len() == 1 && lower::unary_math_op(callee).is_some())
                || (args.len() == 2 && lower::binary_math_op(callee).is_some()) =>
        {
            return args.iter().try_for_each(visit);
        }
        _ => {}
    }
    Err(Diagnostic::new(
        DiagnosticKind::Semantic,
        expr.span,
        "expected a numeric constant using previously declared parameters",
    ))
}

pub(super) fn eval_const_expr(expr: &Expr, env: &HashMap<&str, Number>) -> Result<Number> {
    let eval = |x: &Expr| eval_const_expr(x, env);
    let out = match &expr.kind {
        ExprKind::Real(v) => v.is_finite().then_some(Real(*v)),
        ExprKind::Int(v) => Some(Int(*v)),
        ExprKind::Ident(name) => env.get(name.as_str()).copied(),
        ExprKind::Unary { op, expr: inner } => {
            let x = eval(inner)?;
            match (op, x) {
                (UnaryOp::Pos, _) => Some(x),
                (UnaryOp::Neg, Int(i)) => Some(Int(unary_integer(U::Neg, i))),
                (UnaryOp::Neg, _) => Some(Real(-x.real())),
                (UnaryOp::Not, _) => Some(Bool(x.real() == 0.)),
                (UnaryOp::BitNot, _) => x.integer().map(|i| Int(unary_integer(U::BitNot, i))),
            }
        }
        ExprKind::Binary { op, lhs, rhs } => {
            let x = eval(lhs)?;
            match op {
                BinaryOp::And if x.real() == 0. => Some(Bool(false)),
                BinaryOp::Or if x.real() != 0. => Some(Bool(true)),
                _ => x.binary(*op, eval(rhs)?),
            }
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            // Selection joins the two arms in a real register, as in lower/selection.
            Some(Real(
                eval(if eval(cond)?.real() != 0. {
                    then_expr
                } else {
                    else_expr
                })?
                .real(),
            ))
        }
        ExprKind::Call { callee, args } => match args.as_slice() {
            [a] => match (callee.as_str(), eval(a)?) {
                ("abs", Int(x)) => Some(Int(unary_integer(U::Abs, x))),
                (_, x) => lower::unary_math_op(callee)
                    .and_then(|op| unary_real(op, x.real()))
                    .map(Real),
            },
            [a, b] => match (callee.as_str(), eval(a)?, eval(b)?) {
                ("min", Int(x), Int(y)) => binary_integer(I::Min, x, y).map(Int),
                ("max", Int(x), Int(y)) => binary_integer(I::Max, x, y).map(Int),
                (_, x, y) => lower::binary_math_op(callee)
                    .and_then(|op| binary_real(op, x.real(), y.real()))
                    .map(Real),
            },
            _ => None,
        },
        _ => None,
    };
    out.ok_or_else(|| {
        Diagnostic::new(
            DiagnosticKind::Semantic,
            expr.span,
            "invalid constant expression (domain, division by zero or overflow)",
        )
    })
}
