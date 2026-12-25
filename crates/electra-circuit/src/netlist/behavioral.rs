//! Behavioral source (`B`) expressions with exact derivatives by forward differentiation.
//!
//! [`super::expr`] reads the text. Beside its operators, there are `V(node)`, differential
//! `V(a, b)`, `.param` values, and the functions `abs`, `sqrt`, `exp`, `ln`, `log`, `log10`,
//! `sin`, `cos`, `tan`, `tanh`, `sinh`, `cosh`, `atan`, `floor`, `ceil`, `nint`, `sgn`, `min`,
//! `max`, `pow`, `pwr`, `uramp`, `u`, and `if(cond, a, b)`.
use super::expr::{self, Algebra, Operator, Params};
use std::collections::HashMap;

/// Longest chain of operations. The evaluation calls itself for each of them.
const MAX_DEPTH: usize = 1_000;

/// Compiled AST node in a behavioral expression.
#[derive(Clone, Debug)]
enum Node {
    Const(f64),
    /// Index into [`BehavioralExpr::nodes`] (value of `V(name)`).
    Voltage(usize),
    Neg(Box<Node>),
    Binary(Operator, Box<Node>, Box<Node>),
    /// Power of the magnitude, with the sign of the base.
    SignedPower(Box<Node>, Box<Node>),
    Unary(UnaryFn, Box<Node>),
    MinMax(bool, Box<Node>, Box<Node>),
    If(Box<Node>, Box<Node>, Box<Node>),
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
    Floor,
    Ceil,
    Nint,
    Sgn,
    Not,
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
    pub(crate) fn parse_with_params(source: &str, params: &Params<'_>) -> Result<Self, String> {
        if source.trim().is_empty() {
            return Err("behavioral expression is empty".into());
        }
        let mut tree = Tree {
            params,
            names: Vec::new(),
            known: HashMap::new(),
        };
        let (root, _) = expr::parse(source, &mut tree)?;
        Ok(Self {
            root,
            node_names: tree.names,
        })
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
                Node::Binary(_, a, b) | Node::SignedPower(a, b) | Node::MinMax(_, a, b) => {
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
                Operator::Add => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga + gb;
                    }
                    da.val + db.val
                }
                Operator::Sub => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga - gb;
                    }
                    da.val - db.val
                }
                Operator::Mul => {
                    for ((g, &ga), &gb) in grad.iter_mut().zip(&da.grad).zip(&db.grad) {
                        *g = ga * db.val + da.val * gb;
                    }
                    da.val * db.val
                }
                Operator::Div => {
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
                Operator::Pow => {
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
                _ => f64::from(op.test(da.val, db.val)?),
            };
            val.is_finite().then_some(Dual { val, grad })
        }
        // As in the B source of ngspice, the result has the sign of the base.
        Node::SignedPower(a, b) => {
            let da = eval_node(a, volts, n)?;
            let db = eval_node(b, volts, n)?;
            let (size, power) = (da.val.abs(), db.val);
            let val = size.powf(power).copysign(da.val);
            let df_da = power * size.powf(power - 1.);
            let df_db = if size > 0. { val * size.ln() } else { 0. };
            if !(val.is_finite() && df_da.is_finite()) {
                return None;
            }
            let grads = da.grad.iter().zip(&db.grad);
            let grad = grads.map(|(ga, gb)| df_da * ga + df_db * gb).collect();
            Some(Dual { val, grad })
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
                // As in ngspice, the step has half of its height at zero.
                UnaryFn::UnitStep => (0.5 * (1. + sign(x)), 0.),
                UnaryFn::Floor => (x.floor(), 0.),
                UnaryFn::Ceil => (x.ceil(), 0.),
                UnaryFn::Nint => (x.round_ties_even(), 0.),
                UnaryFn::Sgn => (sign(x), 0.),
                UnaryFn::Not => (f64::from(x == 0.), 0.),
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
            if dc.val != 0. {
                eval_node(a, volts, n)
            } else {
                eval_node(b, volts, n)
            }
        }
    }
}

fn sign(x: f64) -> f64 {
    if x == 0. { 0. } else { x.signum() }
}

/// Builds the tree of an expression. Each value comes with its depth.
struct Tree<'p> {
    params: &'p Params<'p>,
    names: Vec<String>,
    known: HashMap<String, usize>,
}

type Branch = (Node, usize);

/// Join branches under one node.
fn join<const N: usize>(
    branches: [Branch; N],
    node: impl FnOnce([Box<Node>; N]) -> Node,
) -> Result<Branch, String> {
    let depth = 1 + branches.iter().map(|(_, depth)| *depth).max().unwrap_or(0);
    if depth > MAX_DEPTH {
        return Err("a behavioral expression has too many operations".into());
    }
    let mut node = node(branches.map(|(node, _)| Box::new(node)));
    // Operations on constants have one value.
    let constant = match &node {
        Node::Const(_) | Node::Voltage(_) => false,
        Node::Neg(a) | Node::Unary(_, a) => is_constant(a),
        Node::Binary(_, a, b) | Node::SignedPower(a, b) | Node::MinMax(_, a, b) => {
            is_constant(a) && is_constant(b)
        }
        Node::If(c, a, b) => is_constant(c) && is_constant(a) && is_constant(b),
    };
    if !constant {
        return Ok((node, depth));
    }
    // One without a value counts only where a condition selects it.
    if let Some(value) = eval_node(&node, &[], 0) {
        node = Node::Const(value.val);
    }
    Ok((node, depth))
}

fn is_constant(node: &Node) -> bool {
    matches!(node, Node::Const(_))
}

impl Algebra for Tree<'_> {
    type Value = Branch;
    const VOLTAGES: bool = true;

    fn number(&mut self, value: f64) -> Branch {
        (Node::Const(value), 1)
    }

    fn name(&mut self, name: &str) -> Result<Branch, String> {
        self.params.value(name).map(|value| (Node::Const(value), 1))
    }

    fn voltage(&mut self, node: &str) -> Branch {
        let name = node.to_ascii_lowercase();
        if name == "0" || name == "gnd" {
            return (Node::Const(0.), 1);
        }
        let place = *self.known.entry(name).or_insert_with_key(|name| {
            self.names.push(name.clone());
            self.names.len() - 1
        });
        (Node::Voltage(place), 1)
    }

    fn negate(&mut self, (node, depth): Branch) -> Branch {
        match node {
            Node::Const(value) => (Node::Const(-value), depth),
            node => (Node::Neg(Box::new(node)), depth + 1),
        }
    }

    fn not(&mut self, value: Branch) -> Result<Branch, String> {
        join([value], |[a]| Node::Unary(UnaryFn::Not, a))
    }

    fn binary(&mut self, operator: Operator, a: Branch, b: Branch) -> Result<Branch, String> {
        if operator == Operator::Pow {
            check_power(&a.0, &b.0)?;
        }
        join([a, b], |[a, b]| Node::Binary(operator, a, b))
    }

    fn choose(&mut self, options: [Branch; 3]) -> Result<Branch, String> {
        join(options, |[c, a, b]| Node::If(c, a, b))
    }

    fn call(&mut self, name: &str, args: Vec<Branch>) -> Result<Branch, String> {
        fn exact<const N: usize>(name: &str, args: Vec<Branch>) -> Result<[Branch; N], String> {
            let wrong = |_| {
                format!(
                    "{name} expects {N} argument{}",
                    if N == 1 { "" } else { "s" }
                )
            };
            args.try_into().map_err(wrong)
        }
        let function = match name {
            "min" | "max" => {
                return join(exact(name, args)?, |[a, b]| {
                    Node::MinMax(name == "max", a, b)
                });
            }
            "pow" => {
                let [a, b] = exact(name, args)?;
                return self.binary(Operator::Pow, a, b);
            }
            "pwr" => return join(exact(name, args)?, |[a, b]| Node::SignedPower(a, b)),
            "if" => return self.choose(exact(name, args)?),
            "abs" => UnaryFn::Abs,
            "sqrt" => UnaryFn::Sqrt,
            "exp" => UnaryFn::Exp,
            "ln" | "log" => UnaryFn::Ln,
            "log10" => UnaryFn::Log10,
            "sin" => UnaryFn::Sin,
            "cos" => UnaryFn::Cos,
            "tan" => UnaryFn::Tan,
            "tanh" => UnaryFn::Tanh,
            "sinh" => UnaryFn::Sinh,
            "cosh" => UnaryFn::Cosh,
            "atan" => UnaryFn::Atan,
            "uramp" => UnaryFn::Uramp,
            "u" => UnaryFn::UnitStep,
            "floor" => UnaryFn::Floor,
            "ceil" => UnaryFn::Ceil,
            "nint" => UnaryFn::Nint,
            "sgn" => UnaryFn::Sgn,
            _ => return Err(format!("unknown behavioral function '{name}'")),
        };
        join(exact(name, args)?, |[a]| Node::Unary(function, a))
    }
}

/// Refuse `base ^ exponent` where simulators disagree on it.
///
/// For a negative base ngspice raises the magnitude and others keep the sign, so the base
/// must not become negative, or the exponent must be an even number.
fn check_power(base: &Node, exponent: &Node) -> Result<(), String> {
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
            Node::Binary(Operator::Pow, base, exponent) => {
                never_negative(base) || !matches!(**exponent, Node::Const(1.))
            }
            Node::Binary(Operator::Add | Operator::Mul | Operator::Div, a, b) => {
                never_negative(a) && never_negative(b)
            }
            _ => false,
        }
    }
    let settled = matches!(exponent, Node::Const(value) if value % 2. == 0. || *value == 1.);
    if !settled && !never_negative(base) {
        return Err(
            "a base that can be negative needs an even exponent, pwr(x, y), which keeps the \
             sign, or abs(x)^y"
                .into(),
        );
    }
    Ok(())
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
        assert_eq!(value("(V(a)+1)^-2"), 1.);
        assert_eq!(value("pow(V(a)+1, 2*-1)"), 1.);
        let slope = BehavioralExpr::parse("pwr(V(a), 3)").unwrap();
        assert_eq!(slope.eval_with_grad(&[-2.]).unwrap().1, [12.]);
        for text in ["V(a)^3", "V(a)^2^3", "pow(V(a), 0.5)", "V(a)^V(a)"] {
            assert!(BehavioralExpr::parse(text).is_err(), "{text}");
        }
    }

    /// Values of ngspice 42.
    #[test]
    fn operators_and_steps_follow_ngspice() {
        let value = |text: &str| {
            let read = BehavioralExpr::parse(text).unwrap();
            read.eval(&[4., 1.][..read.node_names().len()]).unwrap()
        };
        for (text, want) in [
            ("V(a)>3?V(a)*2:0", 8.),
            ("(V(a)>3)&&(V(b)>5)", 0.),
            ("V(a)>3?1:2+5", 1.),
            ("1+2>2", 1.),
            ("V(a)>5?1:V(a)>3?2:3", 2.),
            ("V(a)>5||V(b)>0", 1.),
            ("!V(a)", 0.),
            ("u(0)+u(1)", 1.5),
            ("floor(-1.5)+ceil(-1.5)+sgn(-3)+nint(2.5)", -2.),
            ("-V(a)^2", -16.),
        ] {
            assert_eq!(value(text), want, "{text}");
        }
        let long = vec!["V(a)"; 900].join("+");
        assert_eq!(value(&long), 3600.);
        assert!(BehavioralExpr::parse(&vec!["V(a)"; 200_000].join("+")).is_err());
    }
}
