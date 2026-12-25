//! Zero-dependency behavioral source (`B`) expression compiler and forward-mode AD evaluator.
//!
//! Supports `V(node)`, differential `V(a, b)`, numeric literals with SI suffixes, `.param`
//! substitution at compile time, unary `+ -`, binary `+ - * / ^ **`, and functions
//! `abs`, `sqrt`, `exp`, `ln`, `log`, `log10`, `sin`, `cos`, `tan`, `tanh`, `sinh`, `cosh`,
//! `atan`, `min`, `max`, `pow`, `pwr`, `uramp`, `u`, and `if(cond, a, b)`.
use super::{expr::Params, number::magnitude};
use std::collections::HashMap;

const MAX_DEPTH: usize = 64;

/// Compiled AST node in a behavioral expression.
#[derive(Clone, Debug)]
enum Node {
    Const(f64),
    /// Index into [`BehavioralExpr::nodes`] (value of `V(name)`).
    Voltage(usize),
    Neg(Box<Node>),
    Binary(BinOp, Box<Node>, Box<Node>),
    Unary(UnaryFn, Box<Node>),
    MinMax(bool, Box<Node>, Box<Node>),
    If(Box<Node>, Box<Node>, Box<Node>),
}

#[derive(Clone, Copy, Debug)]
enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Pwr,
    Gt,
    Lt,
    Ge,
    Le,
    Eq,
    Ne,
}

#[derive(Clone, Copy, Debug)]
enum UnaryFn {
    Abs,
    Sqrt,
    Exp,
    Ln,
    Log10,
    Sin,
    Cos,
    Tan,
    Tanh,
    Sinh,
    Cosh,
    Atan,
    Uramp,
    UnitStep,
}

/// Dual-number evaluation value + gradient vector over the expression's distinct control nodes.
struct Dual {
    val: f64,
    grad: Vec<f64>,
}

impl Dual {
    fn constant(val: f64, n: usize) -> Self {
        Self {
            val,
            grad: vec![0.; n],
        }
    }
    fn variable(idx: usize, val: f64, n: usize) -> Self {
        let mut grad = vec![0.; n];
        grad[idx] = 1.;
        Self { val, grad }
    }
}

/// Compiled behavioral source expression referencing node voltages `V(node)` / `V(a, b)`.
#[derive(Clone, Debug)]
pub struct BehavioralExpr {
    root: Node,
    /// Distinct referenced node names (ASCII lowercase).
    node_names: Vec<String>,
}

impl BehavioralExpr {
    /// Compile a behavioral source RHS expression (with optional surrounding `{...}`).
    pub fn parse(source: &str) -> Result<Self, String> {
        let empty = Params::default();
        Self::parse_with_params(source, &empty)
    }

    /// Compile a behavioral source RHS expression, substituting `.param` values from `params`.
    pub(crate) fn parse_with_params(source: &str, params: &Params) -> Result<Self, String> {
        let trimmed = source.trim();
        let inner = trimmed
            .strip_prefix('{')
            .and_then(|s| s.strip_suffix('}'))
            .unwrap_or(trimmed);
        if inner.trim().is_empty() {
            return Err("behavioral expression is empty".into());
        }
        let mut node_names = Vec::new();
        let mut node_map = HashMap::new();
        let mut parser = Parser {
            src: inner.as_bytes(),
            pos: 0,
            params,
            node_names: &mut node_names,
            node_map: &mut node_map,
            depth: 0,
        };
        let root = parser.parse_cmp()?;
        parser.skip_ws();
        if parser.pos != parser.src.len() {
            let tail = std::str::from_utf8(&parser.src[parser.pos..]).unwrap_or("");
            return Err(format!(
                "unexpected trailing text '{tail}' in behavioral expression"
            ));
        }
        Ok(Self { root, node_names })
    }

    /// Distinct node names referenced by `V(...)` in this expression, in control order.
    #[must_use]
    pub fn node_names(&self) -> &[String] {
        &self.node_names
    }

    /// Rename node references (used during `.subckt` flattening).
    pub(crate) fn rewrite_nodes(&mut self, mut map: impl FnMut(&str) -> String) {
        let mut new_names = Vec::with_capacity(self.node_names.len());
        let mut new_map: HashMap<String, usize> = HashMap::new();
        let mut remap = vec![0usize; self.node_names.len()];
        for (i, old) in self.node_names.iter().enumerate() {
            let mapped = map(old).to_ascii_lowercase();
            let idx = *new_map.entry(mapped.clone()).or_insert_with(|| {
                let id = new_names.len();
                new_names.push(mapped);
                id
            });
            remap[i] = idx;
        }
        fn apply(node: &mut Node, remap: &[usize]) {
            match node {
                Node::Const(_) => {}
                Node::Voltage(idx) => *idx = remap[*idx],
                Node::Neg(a) | Node::Unary(_, a) => apply(a, remap),
                Node::Binary(_, a, b) | Node::MinMax(_, a, b) => {
                    apply(a, remap);
                    apply(b, remap);
                }
                Node::If(c, a, b) => {
                    apply(c, remap);
                    apply(a, remap);
                    apply(b, remap);
                }
            }
        }
        apply(&mut self.root, &remap);
        self.node_names = new_names;
    }

    /// Evaluate the expression and its exact gradient with respect to `control_volts`.
    ///
    /// Returns `None` if evaluation encounters a non-finite value or invalid domain.
    pub fn eval_with_grad(&self, control_volts: &[f64]) -> Option<(f64, Vec<f64>)> {
        let n = self.node_names.len();
        if control_volts.len() != n {
            return None;
        }
        let d = eval_node(&self.root, control_volts, n)?;
        (d.val.is_finite() && d.grad.iter().all(|g| g.is_finite())).then_some((d.val, d.grad))
    }

    /// Evaluate the expression value without gradient allocation overhead.
    pub fn eval(&self, control_volts: &[f64]) -> Option<f64> {
        self.eval_with_grad(control_volts).map(|(v, _)| v)
    }

    /// Format the AST back into a SPICE expression string (for rewritten subcircuit emission).
    pub(crate) fn format_expr(&self) -> String {
        fmt_node(&self.root, &self.node_names)
    }
}

/// Kind of behavioral source (`I=expr` or `V=expr`).
#[derive(Clone, Debug)]
pub enum BehavioralSource {
    /// Current flowing from positive to negative terminal: `I = expr`.
    Current(BehavioralExpr),
    /// Voltage across positive to negative terminal: `V(+, -) = expr`.
    Voltage(BehavioralExpr),
}

fn eval_node(node: &Node, volts: &[f64], n: usize) -> Option<Dual> {
    match node {
        Node::Const(c) => Some(Dual::constant(*c, n)),
        Node::Voltage(idx) => Some(Dual::variable(*idx, volts[*idx], n)),
        Node::Neg(a) => {
            let mut d = eval_node(a, volts, n)?;
            d.val = -d.val;
            for g in &mut d.grad {
                *g = -*g;
            }
            Some(d)
        }
        Node::Binary(op, a, b) => {
            let da = eval_node(a, volts, n)?;
            let db = eval_node(b, volts, n)?;
            let mut grad = vec![0.; n];
            let val = match op {
                BinOp::Add => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga + gb;
                    }
                    da.val + db.val
                }
                BinOp::Sub => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga - gb;
                    }
                    da.val - db.val
                }
                BinOp::Mul => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga * db.val + da.val * gb;
                    }
                    da.val * db.val
                }
                BinOp::Div => {
                    if db.val == 0. {
                        return None;
                    }
                    let inv = 1. / db.val;
                    let inv2 = inv * inv;
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = (ga * db.val - da.val * gb) * inv2;
                    }
                    da.val * inv
                }
                BinOp::Pow => {
                    let v = da.val.powf(db.val);
                    if !v.is_finite() {
                        return None;
                    }
                    let df_da = if da.val == 0. {
                        if db.val > 1. {
                            0.
                        } else if db.val == 1. {
                            1.
                        } else {
                            return None;
                        }
                    } else {
                        db.val * da.val.powf(db.val - 1.)
                    };
                    let df_db = if da.val > 0. { v * da.val.ln() } else { 0. };
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = df_da * ga + df_db * gb;
                    }
                    v
                }
                // As in the B source of ngspice, the result has the sign of the base.
                BinOp::Pwr => {
                    let (size, power) = (da.val.abs(), db.val);
                    let v = size.powf(power).copysign(da.val);
                    let df_da = power * size.powf(power - 1.);
                    let df_db = if size > 0. { v * size.ln() } else { 0. };
                    if !(v.is_finite() && df_da.is_finite()) {
                        return None;
                    }
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = df_da * ga + df_db * gb;
                    }
                    v
                }
                BinOp::Gt => f64::from(da.val > db.val),
                BinOp::Lt => f64::from(da.val < db.val),
                BinOp::Ge => f64::from(da.val >= db.val),
                BinOp::Le => f64::from(da.val <= db.val),
                BinOp::Eq => f64::from(da.val == db.val),
                BinOp::Ne => f64::from(da.val != db.val),
            };
            val.is_finite().then_some(Dual { val, grad })
        }
        Node::Unary(func, a) => {
            let mut d = eval_node(a, volts, n)?;
            let x = d.val;
            let (val, deriv) = match func {
                UnaryFn::Abs => (x.abs(), if x >= 0. { 1. } else { -1. }),
                UnaryFn::Sqrt => {
                    if x < 0. {
                        return None;
                    }
                    let r = x.sqrt();
                    let der = if r > 0. { 0.5 / r } else { 0. };
                    (r, der)
                }
                UnaryFn::Exp => {
                    let e = x.exp();
                    (e, e)
                }
                UnaryFn::Ln => {
                    if x <= 0. {
                        return None;
                    }
                    (x.ln(), 1. / x)
                }
                UnaryFn::Log10 => {
                    if x <= 0. {
                        return None;
                    }
                    (x.log10(), 1. / (x * std::f64::consts::LN_10))
                }
                UnaryFn::Sin => (x.sin(), x.cos()),
                UnaryFn::Cos => (x.cos(), -x.sin()),
                UnaryFn::Tan => {
                    let c = x.cos();
                    if c == 0. {
                        return None;
                    }
                    (x.tan(), 1. / (c * c))
                }
                UnaryFn::Tanh => {
                    let th = x.tanh();
                    (th, 1. - th * th)
                }
                UnaryFn::Sinh => (x.sinh(), x.cosh()),
                UnaryFn::Cosh => (x.cosh(), x.sinh()),
                UnaryFn::Atan => (x.atan(), 1. / (1. + x * x)),
                UnaryFn::Uramp => {
                    if x > 0. {
                        (x, 1.)
                    } else {
                        (0., 0.)
                    }
                }
                UnaryFn::UnitStep => (if x > 0. { 1. } else { 0. }, 0.),
            };
            if !val.is_finite() || !deriv.is_finite() {
                return None;
            }
            for g in &mut d.grad {
                *g *= deriv;
            }
            d.val = val;
            Some(d)
        }
        Node::MinMax(is_max, a, b) => {
            let da = eval_node(a, volts, n)?;
            let db = eval_node(b, volts, n)?;
            let pick_a = if *is_max {
                da.val >= db.val
            } else {
                da.val <= db.val
            };
            Some(if pick_a { da } else { db })
        }
        Node::If(c, a, b) => {
            let dc = eval_node(c, volts, n)?;
            if dc.val > 0.5 {
                eval_node(a, volts, n)
            } else {
                eval_node(b, volts, n)
            }
        }
    }
}

fn fmt_node(node: &Node, names: &[String]) -> String {
    match node {
        Node::Const(c) => format!("{c}"),
        Node::Voltage(i) => format!("V({})", names[*i]),
        Node::Neg(a) => format!("(-{})", fmt_node(a, names)),
        Node::Binary(op, a, b) => {
            let sa = fmt_node(a, names);
            let sb = fmt_node(b, names);
            match op {
                BinOp::Add => format!("({sa}+{sb})"),
                BinOp::Sub => format!("({sa}-{sb})"),
                BinOp::Mul => format!("({sa}*{sb})"),
                BinOp::Div => format!("({sa}/{sb})"),
                BinOp::Pow => format!("pow({sa},{sb})"),
                BinOp::Pwr => format!("pwr({sa},{sb})"),
                BinOp::Gt => format!("({sa}>{sb})"),
                BinOp::Lt => format!("({sa}<{sb})"),
                BinOp::Ge => format!("({sa}>={sb})"),
                BinOp::Le => format!("({sa}<={sb})"),
                BinOp::Eq => format!("({sa}=={sb})"),
                BinOp::Ne => format!("({sa}!={sb})"),
            }
        }
        Node::Unary(func, a) => {
            let name = match func {
                UnaryFn::Abs => "abs",
                UnaryFn::Sqrt => "sqrt",
                UnaryFn::Exp => "exp",
                UnaryFn::Ln => "ln",
                UnaryFn::Log10 => "log10",
                UnaryFn::Sin => "sin",
                UnaryFn::Cos => "cos",
                UnaryFn::Tan => "tan",
                UnaryFn::Tanh => "tanh",
                UnaryFn::Sinh => "sinh",
                UnaryFn::Cosh => "cosh",
                UnaryFn::Atan => "atan",
                UnaryFn::Uramp => "uramp",
                UnaryFn::UnitStep => "u",
            };
            format!("{name}({})", fmt_node(a, names))
        }
        Node::MinMax(is_max, a, b) => {
            let name = if *is_max { "max" } else { "min" };
            format!("{name}({},{})", fmt_node(a, names), fmt_node(b, names))
        }
        Node::If(c, a, b) => format!(
            "if({},{},{})",
            fmt_node(c, names),
            fmt_node(a, names),
            fmt_node(b, names)
        ),
    }
}

struct Parser<'a> {
    src: &'a [u8],
    pos: usize,
    params: &'a Params,
    node_names: &'a mut Vec<String>,
    node_map: &'a mut HashMap<String, usize>,
    depth: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.src.len() && self.src[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.src.get(self.pos).copied()
    }

    fn intern_node(&mut self, name: &str) -> Node {
        let key = name.trim().to_ascii_lowercase();
        let canonical = if key == "gnd" { "0".to_owned() } else { key };
        if canonical == "0" {
            return Node::Const(0.);
        }
        let idx = *self.node_map.entry(canonical.clone()).or_insert_with(|| {
            let id = self.node_names.len();
            self.node_names.push(canonical);
            id
        });
        Node::Voltage(idx)
    }

    fn parse_cmp(&mut self) -> Result<Node, String> {
        let mut lhs = self.parse_add()?;
        loop {
            self.skip_ws();
            let op = match (self.peek(), self.src.get(self.pos + 1).copied()) {
                (Some(b'>'), Some(b'=')) => {
                    self.pos += 2;
                    BinOp::Ge
                }
                (Some(b'<'), Some(b'=')) => {
                    self.pos += 2;
                    BinOp::Le
                }
                (Some(b'='), Some(b'=')) => {
                    self.pos += 2;
                    BinOp::Eq
                }
                (Some(b'!'), Some(b'=')) => {
                    self.pos += 2;
                    BinOp::Ne
                }
                (Some(b'>'), _) => {
                    self.pos += 1;
                    BinOp::Gt
                }
                (Some(b'<'), _) => {
                    self.pos += 1;
                    BinOp::Lt
                }
                _ => break,
            };
            let rhs = self.parse_add()?;
            lhs = Node::Binary(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_add(&mut self) -> Result<Node, String> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("behavioral expression depth exceeded".into());
        }
        let mut lhs = self.parse_mul()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    let rhs = self.parse_mul()?;
                    lhs = Node::Binary(BinOp::Add, Box::new(lhs), Box::new(rhs));
                }
                Some(b'-') => {
                    self.pos += 1;
                    let rhs = self.parse_mul()?;
                    lhs = Node::Binary(BinOp::Sub, Box::new(lhs), Box::new(rhs));
                }
                _ => break,
            }
        }
        self.depth -= 1;
        Ok(lhs)
    }

    fn parse_mul(&mut self) -> Result<Node, String> {
        let mut lhs = self.parse_unary()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'*') if self.src.get(self.pos + 1) != Some(&b'*') => {
                    self.pos += 1;
                    let rhs = self.parse_unary()?;
                    lhs = Node::Binary(BinOp::Mul, Box::new(lhs), Box::new(rhs));
                }
                Some(b'/') => {
                    self.pos += 1;
                    let rhs = self.parse_unary()?;
                    lhs = Node::Binary(BinOp::Div, Box::new(lhs), Box::new(rhs));
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> Result<Node, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some(b'-') => {
                self.pos += 1;
                let inner = self.parse_unary()?;
                Ok(Node::Neg(Box::new(inner)))
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<Node, String> {
        let base = self.parse_primary()?;
        self.skip_ws();
        if self.peek() == Some(b'^') {
            self.pos += 1;
            return self.parse_exponent(base);
        }
        if self.peek() == Some(b'*') && self.src.get(self.pos + 1) == Some(&b'*') {
            self.pos += 2;
            return self.parse_exponent(base);
        }
        Ok(base)
    }

    fn parse_exponent(&mut self, base: Node) -> Result<Node, String> {
        self.skip_ws();
        let negative = self.peek() == Some(b'-');
        if negative || self.peek() == Some(b'+') {
            self.pos += 1;
        }
        let mut exponent = self.parse_primary()?;
        if negative {
            exponent = match exponent {
                Node::Const(value) => Node::Const(-value),
                other => Node::Neg(Box::new(other)),
            };
        }
        self.skip_ws();
        if self.peek() == Some(b'^') || self.src[self.pos..].starts_with(b"**") {
            return Err("put parentheses into a repeated power".into());
        }
        power(base, exponent)
    }

    fn parse_primary(&mut self) -> Result<Node, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'(') => {
                self.pos += 1;
                let node = self.parse_cmp()?;
                self.skip_ws();
                if self.peek() != Some(b')') {
                    return Err("unterminated '(' in behavioral expression".into());
                }
                self.pos += 1;
                Ok(node)
            }
            Some(b) if b.is_ascii_digit() || b == b'.' => {
                let start = self.pos;
                while let Some(c) = self.peek() {
                    let is_exp_sign = (c == b'+' || c == b'-')
                        && self.pos > start
                        && matches!(self.src[self.pos - 1], b'e' | b'E');
                    if c.is_ascii_alphanumeric() || c == b'.' || is_exp_sign {
                        self.pos += 1;
                    } else {
                        break;
                    }
                }
                let tok = std::str::from_utf8(&self.src[start..self.pos])
                    .map_err(|_| "invalid numeric literal".to_owned())?;
                let val = magnitude(tok)
                    .ok_or_else(|| format!("invalid number '{tok}' in behavioral expression"))?;
                Ok(Node::Const(val))
            }
            Some(b) if b.is_ascii_alphabetic() || b == b'_' => {
                let start = self.pos;
                while let Some(c) = self.peek() {
                    if c.is_ascii_alphanumeric() || matches!(c, b'_' | b'$') {
                        self.pos += 1;
                    } else {
                        break;
                    }
                }
                let ident = std::str::from_utf8(&self.src[start..self.pos])
                    .map_err(|_| "invalid identifier".to_owned())?
                    .to_ascii_lowercase();
                self.skip_ws();
                if self.peek() == Some(b'(') {
                    if ident == "v" {
                        return self.parse_voltage_ref();
                    }
                    self.pos += 1;
                    let mut args = Vec::new();
                    self.skip_ws();
                    if self.peek() != Some(b')') {
                        loop {
                            args.push(self.parse_cmp()?);
                            self.skip_ws();
                            match self.peek() {
                                Some(b',') => self.pos += 1,
                                Some(b')') => break,
                                _ => {
                                    return Err(format!(
                                        "expected ',' or ')' in call to '{ident}'"
                                    ));
                                }
                            }
                        }
                    }
                    self.pos += 1;
                    return build_call(&ident, args);
                }
                self.params.eval(&ident).map(Node::Const)
            }
            other => Err(format!(
                "unexpected character {:?} in behavioral expression",
                other.map(|b| b as char)
            )),
        }
    }

    fn parse_voltage_ref(&mut self) -> Result<Node, String> {
        self.pos += 1; // skip '('
        let mut names = Vec::with_capacity(2);
        loop {
            self.skip_ws();
            let start = self.pos;
            while let Some(c) = self.peek() {
                if c.is_ascii_whitespace() || c == b',' || c == b')' {
                    break;
                }
                self.pos += 1;
            }
            if self.pos == start {
                return Err("expected node name inside V(...)".into());
            }
            let name = std::str::from_utf8(&self.src[start..self.pos])
                .map_err(|_| "invalid node name in V(...)".to_owned())?
                .to_owned();
            names.push(name);
            self.skip_ws();
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b')') => {
                    self.pos += 1;
                    break;
                }
                _ => return Err("unterminated V(...) reference".into()),
            }
        }
        match names.as_slice() {
            [a] => Ok(self.intern_node(a)),
            [a, b] => {
                let na = self.intern_node(a);
                let nb = self.intern_node(b);
                Ok(Node::Binary(BinOp::Sub, Box::new(na), Box::new(nb)))
            }
            _ => Err("V(...) expects 1 or 2 node names".into()),
        }
    }
}

/// `base ^ exponent`, where all simulators agree on it.
///
/// For a negative base ngspice raises the magnitude and others keep the sign, so the base
/// must not become negative, or the exponent must be an even number.
fn power(base: Node, exponent: Node) -> Result<Node, String> {
    fn never_negative(node: &Node) -> bool {
        match node {
            Node::Const(value) => *value >= 0.,
            Node::Unary(function, _) => matches!(
                function,
                UnaryFn::Abs
                    | UnaryFn::Sqrt
                    | UnaryFn::Exp
                    | UnaryFn::Cosh
                    | UnaryFn::Uramp
                    | UnaryFn::UnitStep
            ),
            Node::Binary(BinOp::Pow, base, exponent) => {
                never_negative(base) || !matches!(**exponent, Node::Const(1.))
            }
            Node::Binary(BinOp::Add | BinOp::Mul | BinOp::Div, a, b) => {
                never_negative(a) && never_negative(b)
            }
            _ => false,
        }
    }
    let settled = matches!(exponent, Node::Const(value) if value % 2. == 0. || value == 1.);
    if !settled && !never_negative(&base) {
        return Err(
            "a base that can be negative needs an even exponent, pwr(x, y), which keeps the \
             sign, or abs(x)^y"
                .into(),
        );
    }
    Ok(Node::Binary(BinOp::Pow, Box::new(base), Box::new(exponent)))
}

fn build_call(name: &str, mut args: Vec<Node>) -> Result<Node, String> {
    let unary = |f: UnaryFn, args: &mut Vec<Node>| -> Result<Node, String> {
        if args.len() != 1 {
            return Err(format!("{name} expects 1 argument"));
        }
        Ok(Node::Unary(f, Box::new(args.pop().unwrap())))
    };
    let binary =
        |op: fn(Box<Node>, Box<Node>) -> Node, args: &mut Vec<Node>| -> Result<Node, String> {
            if args.len() != 2 {
                return Err(format!("{name} expects 2 arguments"));
            }
            let b = Box::new(args.pop().unwrap());
            let a = Box::new(args.pop().unwrap());
            Ok(op(a, b))
        };
    match name {
        "abs" => unary(UnaryFn::Abs, &mut args),
        "sqrt" => unary(UnaryFn::Sqrt, &mut args),
        "exp" => unary(UnaryFn::Exp, &mut args),
        "ln" | "log" => unary(UnaryFn::Ln, &mut args),
        "log10" => unary(UnaryFn::Log10, &mut args),
        "sin" => unary(UnaryFn::Sin, &mut args),
        "cos" => unary(UnaryFn::Cos, &mut args),
        "tan" => unary(UnaryFn::Tan, &mut args),
        "tanh" => unary(UnaryFn::Tanh, &mut args),
        "sinh" => unary(UnaryFn::Sinh, &mut args),
        "cosh" => unary(UnaryFn::Cosh, &mut args),
        "atan" => unary(UnaryFn::Atan, &mut args),
        "uramp" => unary(UnaryFn::Uramp, &mut args),
        "u" => unary(UnaryFn::UnitStep, &mut args),
        "min" => binary(|a, b| Node::MinMax(false, a, b), &mut args),
        "max" => binary(|a, b| Node::MinMax(true, a, b), &mut args),
        "pow" => {
            if args.len() != 2 {
                return Err("pow expects 2 arguments".into());
            }
            let exponent = args.pop().unwrap();
            power(args.pop().unwrap(), exponent)
        }
        "pwr" => binary(|a, b| Node::Binary(BinOp::Pwr, a, b), &mut args),
        "if" => {
            if args.len() != 3 {
                return Err("if expects 3 arguments: if(cond, a, b)".into());
            }
            let b = Box::new(args.pop().unwrap());
            let a = Box::new(args.pop().unwrap());
            let c = Box::new(args.pop().unwrap());
            Ok(Node::If(c, a, b))
        }
        _ => Err(format!("unknown behavioral function '{name}'")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_mode_ad_matches_finite_differences() {
        let expr =
            BehavioralExpr::parse("2*tanh(V(in,ref)) + 0.3*V(in)^2 + uramp(V(in)-0.2)").unwrap();
        let v = [0.65, 0.15];
        let (val, grad) = expr.eval_with_grad(&v).unwrap();
        let want = 2. * (0.5_f64).tanh() + 0.3 * 0.65 * 0.65 + 0.45;
        assert!((val - want).abs() < 1e-12, "{val} vs {want}");
        let h = 1e-7;
        for i in 0..2 {
            let mut up = v;
            let mut dn = v;
            up[i] += h;
            dn[i] -= h;
            let fd = (expr.eval(&up).unwrap() - expr.eval(&dn).unwrap()) / (2. * h);
            assert!(
                (grad[i] - fd).abs() < 1e-6,
                "node {i}: grad={} fd={fd}",
                grad[i]
            );
        }
    }

    #[test]
    fn powers_follow_ngspice_or_are_refused() {
        let value = |text: &str| BehavioralExpr::parse(text).unwrap().eval(&[-2.]).unwrap();
        assert_eq!(value("V(a)^2"), 4.);
        assert_eq!(value("-V(a)^2"), -4.);
        assert_eq!(value("pwr(V(a), 3)"), -8.);
        assert_eq!(value("abs(V(a))^3"), 8.);
        assert_eq!(value("2^V(a)"), 0.25);
        let slope = BehavioralExpr::parse("pwr(V(a), 3)").unwrap();
        assert_eq!(slope.eval_with_grad(&[-2.]).unwrap().1, [12.]);
        for text in ["V(a)^3", "V(a)^2^3", "pow(V(a), 0.5)", "V(a)^V(a)"] {
            assert!(BehavioralExpr::parse(text).is_err(), "{text}");
        }
    }
}
