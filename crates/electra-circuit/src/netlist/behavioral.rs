//! Behavioral source (`B`) expressions with exact derivatives by differentiation in reverse.
//!
//! [`super::expr`] reads the text. Beside its operators, there are `V(node)`, differential
//! `V(a, b)`, `.param` values, and the functions `abs`, `sqrt`, `exp`, `ln`, `log`, `log10`,
//! `sin`, `cos`, `tan`, `tanh`, `sinh`, `cosh`, `atan`, `floor`, `ceil`, `nint`, `sgn`, `min`,
//! `max`, `pow`, `pwr`, `uramp`, `u`, and `if(cond, a, b)`.
use super::expr::{self, Algebra, Operator, Params};
use std::collections::HashMap;

/// Largest number of operations in one expression.
const MOST: usize = 100_000;

/// Operation on a stack of values, in the order of evaluation.
#[derive(Clone, Copy, Debug)]
enum Op {
    Const(f64),
    /// Place in [`BehavioralExpr::node_names`] of the node whose voltage counts.
    Voltage(usize),
    /// Place in [`BehavioralExpr::current_names`] of the voltage source whose branch current counts.
    Current(usize),
    /// Current simulation time in seconds (`0.0` during DC / small-signal AC).
    Time,
    Neg,
    Binary(Operator),
    /// Power of the magnitude, with the sign of the base.
    SignedPower,
    Unary(UnaryFn),
    MinMax(bool),
    /// Take a condition, and leave out so many operations if it is zero.
    Unless(usize),
    /// Leave out so many operations.
    Skip(usize),
    /// Straight lines through so many points, whose coordinates follow as constants. The ends hold
    /// their values.
    Table(usize),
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

/// Place of an operand without a slope: a constant or the time.
const FLAT: usize = usize::MAX;

/// One operation of an evaluation: places of its operands and its slopes over them.
#[derive(Clone, Copy)]
struct Link {
    operands: [usize; 2],
    slopes: [f64; 2],
}

/// Memory of an evaluation, kept from one to the next so that none of them allocates.
///
/// The value runs forward and leaves one [`Link`] for each operation. The slopes run back over the
/// links once, whatever the number of controls. The first places are those of the controls.
#[derive(Default)]
pub(crate) struct Tape {
    /// Values on the stack, with their places.
    stack: Vec<(f64, usize)>,
    links: Vec<Link>,
    /// Slope of the result over the value at each place.
    shares: Vec<f64>,
}

impl Tape {
    /// Take the last value away.
    fn pop(&mut self) -> (f64, usize) {
        self.stack.pop().expect("an operation has its operands")
    }

    /// Put a function of the operands on the stack.
    fn link(&mut self, controls: usize, value: f64, operands: [usize; 2], slopes: [f64; 2]) {
        let live = |k: usize| operands[k] != FLAT && slopes[k] != 0.;
        let place = if live(0) || live(1) {
            self.links.push(Link { operands, slopes });
            controls + self.links.len() - 1
        } else {
            FLAT
        };
        self.stack.push((value, place));
    }

    /// Run operations. `None` if one of them has no finite value.
    ///
    /// When `periodic` is `Some(out)`, records `(op_index, arg, depends_on_controls)` for each
    /// executed periodic unary function (`sin`, `cos`, `tan`).
    fn run(
        &mut self,
        ops: &[Op],
        volts: &[f64],
        currents: &[f64],
        time: f64,
        mut periodic: Option<&mut Vec<(usize, f64, bool)>>,
    ) -> Option<f64> {
        if let Some(out) = periodic.as_deref_mut() {
            out.clear();
        }
        let controls = volts.len() + currents.len();
        self.stack.clear();
        self.links.clear();
        let mut at = 0;
        while let Some(op) = ops.get(at) {
            let op_index = at;
            at += 1;
            match *op {
                Op::Const(value) => self.stack.push((value, FLAT)),
                Op::Voltage(node) => self.stack.push((volts[node], node)),
                Op::Current(idx) => self.stack.push((currents[idx], volts.len() + idx)),
                Op::Time => self.stack.push((time, FLAT)),
                Op::Neg => {
                    let (x, place) = self.pop();
                    self.link(controls, -x, [place, FLAT], [-1., 0.]);
                }
                Op::Unary(function) => {
                    let (x, place) = self.pop();
                    if function.is_periodic()
                        && let Some(out) = periodic.as_deref_mut()
                    {
                        out.push((op_index, x, place != FLAT));
                    }
                    let (value, slope) = function.apply(x)?;
                    self.link(controls, value, [place, FLAT], [slope, 0.]);
                }
                Op::Binary(operator) => {
                    let ((b, second), (a, first)) = (self.pop(), self.pop());
                    let (value, slopes) = binary(operator, [a, b])?;
                    self.link(controls, value, [first, second], slopes);
                }
                Op::SignedPower => {
                    // As in the B source of ngspice, the result has the sign of the base.
                    let ((power, second), (base, first)) = (self.pop(), self.pop());
                    let size = base.abs();
                    let (value, slope) = if power == 0. {
                        (1.0_f64.copysign(base), 0.)
                    } else {
                        let value = size.powf(power).copysign(base);
                        let slope = if size > 0. {
                            power * size.powf(power - 1.)
                        } else if power > 1. {
                            0.
                        } else if power == 1. {
                            1.
                        } else if power > 0. {
                            f64::INFINITY
                        } else {
                            return None;
                        };
                        (value, slope)
                    };
                    let other = if size > 0. && second != FLAT {
                        value * size.ln()
                    } else {
                        0.
                    };
                    if !value.is_finite() {
                        return None;
                    }
                    self.link(controls, value, [first, second], [slope, other]);
                }
                Op::MinMax(largest) => {
                    let (b, a) = (self.pop(), self.pop());
                    if !(a.0.is_finite() && b.0.is_finite()) {
                        return None;
                    }
                    let first = if largest { a.0 >= b.0 } else { a.0 <= b.0 };
                    self.stack.push(if first { a } else { b });
                }
                Op::Unless(count) => {
                    let cond = self.pop().0;
                    if !cond.is_finite() {
                        return None;
                    }
                    if cond == 0. {
                        at += count;
                    }
                }
                Op::Skip(count) => at += count,
                Op::Table(count) => {
                    let (x, place) = self.pop();
                    let points = &ops[at..at + 2 * count];
                    at += 2 * count;
                    let (value, slope) = line(points, x)?;
                    self.link(controls, value, [place, FLAT], [slope, 0.]);
                }
            }
        }
        let value = self.stack.last()?.0;
        value.is_finite().then_some(value)
    }

    /// Slopes of the last result over the controls. `None` if one of them is not finite.
    fn slopes(&mut self, into: &mut [f64]) -> Option<()> {
        let controls = into.len();
        self.shares.clear();
        self.shares.resize(controls + self.links.len(), 0.);
        let place = self.stack.last()?.1;
        if place != FLAT {
            self.shares[place] = 1.;
        }
        for (k, link) in self.links.iter().enumerate().rev() {
            let share = self.shares[controls + k];
            // Zero on either side must not multiply an overflowing slope into NaN.
            if share == 0. {
                continue;
            }
            for (&operand, &slope) in link.operands.iter().zip(&link.slopes) {
                if operand != FLAT && slope != 0. {
                    self.shares[operand] += share * slope;
                }
            }
        }
        into.copy_from_slice(&self.shares[..controls]);
        into.iter().all(|slope| slope.is_finite()).then_some(())
    }
}

/// Value and slope at `x` of straight lines through points, which are pairs of constants.
fn line(points: &[Op], x: f64) -> Option<(f64, f64)> {
    let number = |at: usize| match points[at] {
        Op::Const(value) => value,
        _ => f64::NAN,
    };
    if !x.is_finite() {
        return None;
    }
    let (mut low, mut high) = (0, points.len() / 2);
    while low < high {
        let middle = usize::midpoint(low, high);
        if number(2 * middle) <= x {
            low = middle + 1;
        } else {
            high = middle;
        }
    }
    if low == 0 {
        return Some((number(1), 0.));
    }
    if 2 * low == points.len() {
        return Some((number(points.len() - 1), 0.));
    }
    let [from, before, to, after] = [0, 1, 2, 3].map(|k| number(2 * low - 2 + k));
    let slope = (after - before) / (to - from);
    Some((slope.mul_add(x - from, before), slope))
}

/// Value of an operator, and its slopes over both operands.
fn binary(operator: Operator, [a, b]: [f64; 2]) -> Option<(f64, [f64; 2])> {
    let (value, slopes) = match operator {
        Operator::Add => (a + b, [1., 1.]),
        Operator::Sub => (a - b, [1., -1.]),
        Operator::Mul => (a * b, [b, a]),
        Operator::Div => {
            if b == 0. {
                return None;
            }
            let value = a / b;
            (value, [1. / b, -value / b])
        }
        Operator::Pow => {
            if b == 0. {
                let value = 1.;
                let other = if a > 0. { a.ln() } else { 0. };
                (value, [0., other])
            } else {
                let value = a.powf(b);
                let slope = if a != 0. {
                    b * a.powf(b - 1.)
                } else if b > 1. {
                    0.
                } else if b == 1. {
                    1.
                } else if b > 0. {
                    f64::INFINITY
                } else {
                    return None;
                };
                let other = if a > 0. { value * a.ln() } else { 0. };
                (value, [slope, other])
            }
        }
        _ => (f64::from(operator.test(a, b)?), [0., 0.]),
    };
    value.is_finite().then_some((value, slopes))
}

/// Compiled behavioral source expression referencing node voltages `V(node)` / `V(a, b)`,
/// voltage-source branch currents `I(Vname)`, and transient simulation `time`.
#[derive(Clone, Debug)]
pub struct BehavioralExpr {
    ops: Vec<Op>,
    /// Distinct referenced node names (ASCII lowercase).
    node_names: Vec<String>,
    /// Distinct referenced voltage-source names for `I(Vname)` (ASCII lowercase).
    current_names: Vec<String>,
    /// Whether the expression references simulation `time`.
    uses_time: bool,
    /// Whether the expression contains a periodic unary function (`sin`, `cos`, `tan`).
    has_periodic: bool,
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
        let mut program = Program {
            params,
            names: Vec::new(),
            known: HashMap::new(),
            currents: Vec::new(),
            known_currents: HashMap::new(),
            uses_time: false,
        };
        let ops = expr::parse(source, &mut program)?.ops;
        let has_periodic = ops
            .iter()
            .any(|op| matches!(op, Op::Unary(f) if f.is_periodic()));
        Ok(Self {
            ops,
            node_names: program.names,
            current_names: program.currents,
            uses_time: program.uses_time,
            has_periodic,
        })
    }

    /// Distinct node names referenced by `V(...)` in this expression, in control order.
    #[must_use]
    pub fn node_names(&self) -> &[String] {
        &self.node_names
    }

    /// Distinct voltage-source names referenced by `I(...)` in this expression, in control order.
    #[must_use]
    pub fn current_names(&self) -> &[String] {
        &self.current_names
    }

    /// Whether this expression references the transient simulation `time` variable.
    #[must_use]
    pub fn uses_time(&self) -> bool {
        self.uses_time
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
        for op in &mut self.ops {
            if let Op::Voltage(node) = op {
                *node = remap[*node];
            }
        }
        self.node_names = new_names;
    }

    /// Rename branch-current source references (used during `.subckt` flattening).
    pub(crate) fn rewrite_currents(&mut self, mut map: impl FnMut(&str) -> String) {
        let mut new_names = Vec::with_capacity(self.current_names.len());
        let mut new_map: HashMap<String, usize> = HashMap::new();
        let mut remap = vec![0usize; self.current_names.len()];
        for (i, old) in self.current_names.iter().enumerate() {
            let mapped = map(old).to_ascii_lowercase();
            let idx = *new_map.entry(mapped.clone()).or_insert_with(|| {
                let id = new_names.len();
                new_names.push(mapped);
                id
            });
            remap[i] = idx;
        }
        for op in &mut self.ops {
            if let Op::Current(idx) = op {
                *idx = remap[*idx];
            }
        }
        self.current_names = new_names;
    }

    /// Evaluate the expression and its exact gradient with respect to `control_volts` (at `time = 0`
    /// and with no branch-current operands).
    ///
    /// Returns `None` if evaluation encounters a non-finite value or invalid domain.
    pub fn eval_with_grad(&self, control_volts: &[f64]) -> Option<(f64, Vec<f64>)> {
        self.eval_with_grad_at(control_volts, &[], 0.0)
    }

    /// Evaluate the expression value without its gradient (at `time = 0` and with no branch-current
    /// operands).
    pub fn eval(&self, control_volts: &[f64]) -> Option<f64> {
        self.eval_at(control_volts, &[], 0.0)
    }

    /// Evaluate the expression and its exact gradient with respect to `[control_volts..., branch_currents...]`
    /// at simulation time `time` (in seconds).
    ///
    /// Returns `None` if operand lengths mismatch or evaluation encounters a non-finite value/slope.
    pub fn eval_with_grad_at(
        &self,
        control_volts: &[f64],
        branch_currents: &[f64],
        time: f64,
    ) -> Option<(f64, Vec<f64>)> {
        let mut tape = Tape::default();
        let mut slopes = vec![0.; self.node_names.len() + self.current_names.len()];
        let value = self.run(control_volts, branch_currents, time, &mut tape)?;
        tape.slopes(&mut slopes)?;
        Some((value, slopes))
    }

    /// Evaluate the expression value without its gradient at simulation time `time` (in seconds).
    pub fn eval_at(
        &self,
        control_volts: &[f64],
        branch_currents: &[f64],
        time: f64,
    ) -> Option<f64> {
        self.run(control_volts, branch_currents, time, &mut Tape::default())
    }

    /// Evaluate against a combined control slice `[volts..., currents...]` at simulation time `time`.
    pub(crate) fn eval_with_grad_controls(
        &self,
        controls: &[f64],
        time: f64,
    ) -> Option<(f64, Vec<f64>)> {
        let mut slopes = vec![0.; controls.len()];
        let value = self.eval_with_grad_on(controls, time, &mut Tape::default(), &mut slopes)?;
        Some((value, slopes))
    }

    /// Whether this expression contains a periodic unary function (`sin`, `cos`, `tan`).
    #[must_use]
    pub(crate) fn has_periodic(&self) -> bool {
        self.has_periodic
    }

    /// As [`Self::eval_with_grad_controls`], with the memory of an earlier evaluation and the slopes
    /// written in place. On `None` the slopes hold nothing of use.
    pub(crate) fn eval_with_grad_on(
        &self,
        controls: &[f64],
        time: f64,
        tape: &mut Tape,
        slopes: &mut [f64],
    ) -> Option<f64> {
        let (volts, currents) = controls.split_at_checked(self.node_names.len())?;
        let value = self.run_with_periodic(volts, currents, time, tape, None)?;
        tape.slopes(slopes)?;
        Some(value)
    }

    /// As [`Self::eval_with_grad_on`], also recording `(op_index, arg, depends_on_controls)` for
    /// each executed periodic unary function (`sin`, `cos`, `tan`).
    pub(crate) fn eval_with_grad_on_periodic(
        &self,
        controls: &[f64],
        time: f64,
        tape: &mut Tape,
        slopes: &mut [f64],
        periodic: &mut Vec<(usize, f64, bool)>,
    ) -> Option<f64> {
        let (volts, currents) = controls.split_at_checked(self.node_names.len())?;
        let value = self.run_with_periodic(volts, currents, time, tape, Some(periodic))?;
        tape.slopes(slopes)?;
        Some(value)
    }

    fn run(
        &self,
        control_volts: &[f64],
        branch_currents: &[f64],
        time: f64,
        tape: &mut Tape,
    ) -> Option<f64> {
        self.run_with_periodic(control_volts, branch_currents, time, tape, None)
    }

    fn run_with_periodic(
        &self,
        control_volts: &[f64],
        branch_currents: &[f64],
        time: f64,
        tape: &mut Tape,
        periodic: Option<&mut Vec<(usize, f64, bool)>>,
    ) -> Option<f64> {
        if control_volts.len() != self.node_names.len()
            || branch_currents.len() != self.current_names.len()
            || !time.is_finite()
            || !control_volts.iter().all(|v| v.is_finite())
            || !branch_currents.iter().all(|i| i.is_finite())
        {
            return None;
        }
        tape.run(&self.ops, control_volts, branch_currents, time, periodic)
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

impl UnaryFn {
    fn is_periodic(self) -> bool {
        matches!(self, UnaryFn::Sin | UnaryFn::Cos | UnaryFn::Tan)
    }

    /// Value and slope, if the value is finite.
    fn apply(self, x: f64) -> Option<(f64, f64)> {
        if !x.is_finite() {
            return None;
        }
        let (value, slope) = match self {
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
        value.is_finite().then_some((value, slope))
    }
}

fn sign(x: f64) -> f64 {
    if x == 0. { 0. } else { x.signum() }
}

/// Writes the operations of an expression.
struct Program<'p> {
    params: &'p Params<'p>,
    names: Vec<String>,
    known: HashMap<String, usize>,
    currents: Vec<String>,
    known_currents: HashMap<String, usize>,
    uses_time: bool,
}

/// Operations that leave one value.
struct Branch {
    ops: Vec<Op>,
    /// The value can never be below zero.
    positive: bool,
}

impl Branch {
    fn constant(value: f64) -> Self {
        Self {
            ops: vec![Op::Const(value)],
            positive: value >= 0.,
        }
    }

    /// The value, if it does not depend on a voltage.
    fn value(&self) -> Option<f64> {
        match self.ops[..] {
            [Op::Const(value)] => Some(value),
            _ => None,
        }
    }

    /// Put another branch behind this one, and an operation on both.
    fn with(
        mut self,
        others: impl IntoIterator<Item = Self>,
        op: Op,
        positive: bool,
    ) -> Result<Self, String> {
        let mut constant = self.value().is_some();
        for other in others {
            constant &= other.value().is_some();
            self.ops.extend(other.ops);
        }
        self.ops.push(op);
        self.positive = positive;
        self.settled(constant)
    }

    /// Operations on constants have one value. One without a value stays, and counts only where
    /// a condition selects it.
    fn settled(self, constant: bool) -> Result<Self, String> {
        if self.ops.len() > MOST {
            return Err("a behavioral expression has too many operations".into());
        }
        if constant && let Some(value) = Tape::default().run(&self.ops, &[], &[], 0.0, None) {
            return Ok(Self::constant(value));
        }
        Ok(self)
    }
}

impl Algebra for Program<'_> {
    type Value = Branch;
    const VOLTAGES: bool = true;

    fn number(&mut self, value: f64) -> Branch {
        Branch::constant(value)
    }

    fn name(&mut self, name: &str) -> Result<Branch, String> {
        if let Ok(value) = self.params.value(name) {
            return Ok(Branch::constant(value));
        }
        if name.eq_ignore_ascii_case("time") {
            self.uses_time = true;
            return Ok(Branch {
                ops: vec![Op::Time],
                positive: true,
            });
        }
        self.params.value(name).map(Branch::constant)
    }

    fn voltage(&mut self, node: &str) -> Branch {
        let name = node.to_ascii_lowercase();
        if name == "0" || name == "gnd" {
            return Branch::constant(0.);
        }
        let place = *self.known.entry(name).or_insert_with_key(|name| {
            self.names.push(name.clone());
            self.names.len() - 1
        });
        Branch {
            ops: vec![Op::Voltage(place)],
            positive: false,
        }
    }

    fn current(&mut self, part: &str) -> Result<Branch, String> {
        let name = part.to_ascii_lowercase();
        let place = *self.known_currents.entry(name).or_insert_with_key(|name| {
            self.currents.push(name.clone());
            self.currents.len() - 1
        });
        Ok(Branch {
            ops: vec![Op::Current(place)],
            positive: false,
        })
    }

    fn negate(&mut self, mut value: Branch) -> Branch {
        if let Some(value) = value.value() {
            return Branch::constant(-value);
        }
        value.ops.push(Op::Neg);
        value.positive = false;
        value
    }

    fn not(&mut self, value: Branch) -> Result<Branch, String> {
        value.with([], Op::Unary(UnaryFn::Not), false)
    }

    fn binary(&mut self, operator: Operator, a: Branch, b: Branch) -> Result<Branch, String> {
        let positive = match operator {
            Operator::Add | Operator::Mul | Operator::Div => a.positive && b.positive,
            Operator::Pow => {
                check_power(&a, &b)?;
                a.positive || b.value() != Some(1.)
            }
            _ => false,
        };
        a.with([b], Op::Binary(operator), positive)
    }

    fn choose(&mut self, [mut condition, mut yes, no]: [Branch; 3]) -> Result<Branch, String> {
        let constant = [&condition, &yes, &no]
            .iter()
            .all(|branch| branch.value().is_some());
        yes.ops.push(Op::Skip(no.ops.len()));
        condition.ops.push(Op::Unless(yes.ops.len()));
        condition.ops.extend(yes.ops);
        condition.ops.extend(no.ops);
        condition.positive = false;
        condition.settled(constant)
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
                let [a, b] = exact(name, args)?;
                return a.with([b], Op::MinMax(name == "max"), false);
            }
            "pow" => {
                let [a, b] = exact(name, args)?;
                return self.binary(Operator::Pow, a, b);
            }
            "pwr" => {
                let [a, b] = exact(name, args)?;
                return a.with([b], Op::SignedPower, false);
            }
            "if" => return self.choose(exact(name, args)?),
            "table" => {
                let mut args = args.into_iter();
                let input = args.next().ok_or("table expects an input and points")?;
                let values: Option<Vec<f64>> = args.map(|point| point.value()).collect();
                let values = values.ok_or("the points of a table must be constants")?;
                let rising = |pair: &[f64]| pair[0] < pair[2];
                let whole = !values.is_empty() && values.len().is_multiple_of(2);
                if !whole || !values.windows(3).step_by(2).all(rising) {
                    return Err("table expects pairs x, y with rising x".into());
                }
                let constant = input.value().is_some();
                let Branch { mut ops, .. } = input;
                ops.push(Op::Table(values.len() / 2));
                ops.extend(values.into_iter().map(Op::Const));
                let positive = false;
                return Branch { ops, positive }.settled(constant);
            }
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
        let positive = matches!(
            function,
            UnaryFn::Abs
                | UnaryFn::Sqrt
                | UnaryFn::Exp
                | UnaryFn::Cosh
                | UnaryFn::Uramp
                | UnaryFn::UnitStep
        );
        let [value] = exact(name, args)?;
        value.with([], Op::Unary(function), positive)
    }
}

/// Refuse `base ^ exponent` where simulators disagree on it.
///
/// For a negative base ngspice raises the magnitude and others keep the sign, so the base
/// must not become negative, or the exponent must be an even number.
fn check_power(base: &Branch, exponent: &Branch) -> Result<(), String> {
    let settled = exponent
        .value()
        .is_some_and(|value| value % 2. == 0. || value == 1.);
    if !settled && !base.positive {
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

    #[test]
    fn every_operation_has_the_slope_of_its_value() {
        // Away from the corners, the difference of two values close by gives the slope.
        let at = [0.7, -1.3, 2.9];
        for text in [
            "V(a)+V(b)",
            "V(a)-V(b)",
            "V(a)*V(b)*V(c)",
            "V(a)/V(b)",
            "V(b)/(V(a)*V(c))",
            "-V(b)",
            "V(b)^2",
            "abs(V(b))^V(c)",
            "pwr(V(b),V(c))",
            "min(V(a)*2,V(c))",
            "min(V(c),V(a)*2)",
            "max(V(a)*2,V(c)*3)",
            "max(V(c)*3,V(a)*2)",
            "abs(V(b))+sqrt(V(c))+exp(V(a))+ln(V(c))+log10(V(a))",
            "sin(V(a))*cos(V(b))+tan(V(a))",
            "tanh(V(b))+sinh(V(a))-cosh(V(b))+atan(V(c))",
            "uramp(V(b))+uramp(V(c))*V(a)",
            "u(V(a))+floor(V(b))+ceil(V(c))+nint(V(a))+sgn(V(b))",
            "V(b)?V(a)*V(c):V(c)",
            "(V(a)>V(c))?V(a)*V(c):V(b)*V(c)",
            "if(V(a)<V(c),if(V(b)>0,V(a),V(b)^2),V(c))*V(a)",
            "!(V(a)>1)*V(c)+(V(a)>1||V(c)>1)*V(b)",
        ] {
            let read = BehavioralExpr::parse(text).unwrap();
            let volts: Vec<f64> = read
                .node_names()
                .iter()
                .map(|name| at[usize::from(name.as_bytes()[0] - b'a')])
                .collect();
            let (value, slopes) = read.eval_with_grad(&volts).unwrap();
            assert_eq!(read.eval(&volts), Some(value), "{text}");
            for (k, slope) in slopes.iter().enumerate() {
                let beside = |step: f64| {
                    let mut volts = volts.clone();
                    volts[k] += step;
                    read.eval(&volts).unwrap()
                };
                let near = (beside(1e-6) - beside(-1e-6)) / 2e-6;
                assert!(
                    (slope - near).abs() < 1e-7 * (1. + near.abs()),
                    "{text}: {slope} {near}"
                );
            }
        }
        // A step of a value whose slope overflows still has none.
        let step = BehavioralExpr::parse("(V(a)*exp(709)*1e10)>0").unwrap();
        assert_eq!(step.eval_with_grad(&[1e-200]), Some((1., vec![0.])));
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
        // The evaluation needs no more room on the call stack for a longer expression.
        let long = vec!["V(a)"; 30_000].join("+");
        assert_eq!(value(&long), 120_000.);
        let read = BehavioralExpr::parse(&long).unwrap();
        assert_eq!(read.eval_with_grad(&[4.]), Some((120_000., vec![30_000.])));
        assert!(BehavioralExpr::parse(&vec!["V(a)"; 200_000].join("+")).is_err());
    }
}
