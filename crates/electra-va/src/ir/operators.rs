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
