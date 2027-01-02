//! SPICE arithmetic, as numbers for `.param` and `{expr}` and as a list of operations for `B` sources.
//!
//! One parser reads both, generic over what it builds: `?:`, `|| &&`, comparisons,
//! `+ - * / ^ **`, signs, `!`, parentheses or braces, calls, names, and numbers with a scale
//! (`T G MEG K M U N P F` via [`super::number::magnitude`]). As in SPICE, letters after a
//! number that are no scale are its unit, and `log` is natural.
//!
//! Simulators disagree on a negative base and on the order of `a^b^c`: ngspice takes the
//! magnitude of the base and works from the left. Both are errors here.
use super::number::magnitude;
use std::collections::{HashMap, HashSet};

/// Deepest nesting of parentheses and calls, and longest chain of parameters used before
/// they are defined.
const MAX_DEPTH: usize = 64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Operator {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Gt,
    Lt,
    Ge,
    Le,
    Eq,
    Ne,
    And,
    Or,
}

impl Operator {
    /// Value of a comparison or a logical operator. `None` for arithmetic.
    pub fn test(self, a: f64, b: f64) -> Option<bool> {
        Some(match self {
            Self::Gt => a > b,
            Self::Lt => a < b,
            Self::Ge => a >= b,
            Self::Le => a <= b,
            Self::Eq => a == b,
            Self::Ne => a != b,
            Self::And => a != 0. && b != 0.,
            Self::Or => a != 0. || b != 0.,
            _ => return None,
        })
    }
}

/// What the parser builds from an expression.
pub(super) trait Algebra {
    type Value;
    /// Whether `V(node)` and `V(a, b)` are voltages.
    const VOLTAGES: bool;
    /// Whether a bare numeric literal may be followed by a space and a standalone unit token.
    const SPACED_UNITS: bool = false;

    fn number(&mut self, value: f64) -> Self::Value;
    /// Parse a single numeric-or-quantity literal token (default: strip trailing unit text).
    fn literal(&mut self, token: &str) -> Result<Self::Value, String> {
        let value =
            number(token).ok_or_else(|| format!("invalid number '{token}' in an expression"))?;
        Ok(self.number(value))
    }
    /// Parse a spaced quantity literal `number unit` (e.g. `10 kOhm`) when `SPACED_UNITS` is true.
    fn spaced_literal(&mut self, number: &str, unit: &str) -> Result<Self::Value, String> {
        let dim_val = super::value::DimValue::parse_spaced(number, unit)?;
        Ok(self.number(dim_val.value))
    }
    fn name(&mut self, name: &str) -> Result<Self::Value, String>;
    fn voltage(&mut self, node: &str) -> Self::Value;
    fn current(&mut self, part: &str) -> Result<Self::Value, String> {
        Err(format!("I({part}) is not supported in this expression"))
    }
    fn negate(&mut self, value: Self::Value) -> Self::Value;
    fn not(&mut self, value: Self::Value) -> Result<Self::Value, String>;
    fn binary(
        &mut self,
        operator: Operator,
        a: Self::Value,
        b: Self::Value,
    ) -> Result<Self::Value, String>;
    fn choose(&mut self, options: [Self::Value; 3]) -> Result<Self::Value, String>;
    fn call(&mut self, name: &str, args: Vec<Self::Value>) -> Result<Self::Value, String>;
}

/// Read a whole expression.
pub(super) fn parse<A: Algebra>(source: &str, algebra: &mut A) -> Result<A::Value, String> {
    let mut parser = Parser {
        source,
        at: 0,
        depth: 0,
        algebra,
    };
    let value = parser.choice()?;
    match parser.rest() {
        "" => Ok(value),
        rest => Err(format!("unexpected text '{rest}' in an expression")),
    }
}

struct Parser<'s, 'a, A> {
    source: &'s str,
    at: usize,
    depth: usize,
    algebra: &'a mut A,
}

impl<'s, A: Algebra> Parser<'s, '_, A> {
    /// Text that is left, without the space before it.
    fn rest(&mut self) -> &'s str {
        let rest = self.source[self.at..].trim_start();
        self.at = self.source.len() - rest.len();
        rest
    }

    fn take(&mut self, token: &str) -> bool {
        let found = self.rest().starts_with(token);
        if found {
            self.at += token.len();
        }
        found
    }

    /// First of the operators that comes next.
    fn operator(&mut self, known: &[(&str, Operator)]) -> Option<Operator> {
        let found = known.iter().find(|(token, _)| self.take(token));
        found.map(|(_, operator)| *operator)
    }

    /// Read what stands inside parentheses, a call or a branch.
    fn nested(&mut self) -> Result<A::Value, String> {
        if self.depth == MAX_DEPTH {
            return Err("an expression is nested too deeply".into());
        }
        self.depth += 1;
        let value = self.choice()?;
        self.depth -= 1;
        Ok(value)
    }

    fn choice(&mut self) -> Result<A::Value, String> {
        let condition = self.either()?;
        if !self.take("?") {
            return Ok(condition);
        }
        let yes = self.nested()?;
        if !self.take(":") {
            return Err("expected ':' after '?'".into());
        }
        let no = self.nested()?;
        self.algebra.choose([condition, yes, no])
    }

    fn chain(
        &mut self,
        known: &[(&str, Operator)],
        operand: fn(&mut Self) -> Result<A::Value, String>,
    ) -> Result<A::Value, String> {
        let mut value = operand(self)?;
        while let Some(operator) = self.operator(known) {
            let right = operand(self)?;
            value = self.algebra.binary(operator, value, right)?;
        }
        Ok(value)
    }

    fn either(&mut self) -> Result<A::Value, String> {
        self.chain(&[("||", Operator::Or)], Self::both)
    }

    fn both(&mut self) -> Result<A::Value, String> {
        self.chain(&[("&&", Operator::And)], Self::comparison)
    }

    fn comparison(&mut self) -> Result<A::Value, String> {
        let known = [
            (">=", Operator::Ge),
            ("<=", Operator::Le),
            ("==", Operator::Eq),
            ("!=", Operator::Ne),
            (">", Operator::Gt),
            ("<", Operator::Lt),
        ];
        self.chain(&known, Self::sum)
    }

    fn sum(&mut self) -> Result<A::Value, String> {
        self.chain(&[("+", Operator::Add), ("-", Operator::Sub)], Self::product)
    }

    fn product(&mut self) -> Result<A::Value, String> {
        // `power` has read any `**`.
        self.chain(&[("*", Operator::Mul), ("/", Operator::Div)], Self::signed)
    }

    fn prefixed(
        &mut self,
        operand: fn(&mut Self) -> Result<A::Value, String>,
    ) -> Result<A::Value, String> {
        let mut stack = [0u8; 8];
        let mut count = 0usize;
        let mut overflow = Vec::new();
        loop {
            let op = if self.take("!") {
                1u8
            } else if self.take("-") {
                2u8
            } else if self.take("+") {
                continue;
            } else {
                break;
            };
            if count < stack.len() {
                stack[count] = op;
                count += 1;
            } else {
                overflow.push(op);
            }
        }
        let mut value = operand(self)?;
        for &op in overflow.iter().rev().chain(stack[..count].iter().rev()) {
            value = match op {
                1 => self.algebra.not(value)?,
                _ => self.algebra.negate(value),
            };
        }
        Ok(value)
    }

    fn signed(&mut self) -> Result<A::Value, String> {
        self.prefixed(Self::power)
    }

    fn power(&mut self) -> Result<A::Value, String> {
        let power = [("^", Operator::Pow), ("**", Operator::Pow)];
        let base = self.primary()?;
        if self.operator(&power).is_none() {
            return Ok(base);
        }
        let exponent = self.prefixed(Self::primary)?;
        if self.operator(&power).is_some() {
            return Err("put parentheses into a repeated power".into());
        }
        self.algebra.binary(Operator::Pow, base, exponent)
    }

    fn primary(&mut self) -> Result<A::Value, String> {
        for (open, close) in [("(", ")"), ("{", "}")] {
            if self.take(open) {
                let value = self.nested()?;
                return if self.take(close) {
                    Ok(value)
                } else {
                    Err(format!("expected '{close}' in an expression"))
                };
            }
        }
        let rest = self.rest();
        match rest.chars().next() {
            Some('0'..='9' | '.') => {
                let mut before = ' ';
                let end = rest.find(|c: char| {
                    let exponent = matches!(c, '+' | '-') && matches!(before, 'e' | 'E');
                    before = c;
                    !(c.is_ascii_alphanumeric() || c == '.' || exponent)
                });
                let token = &rest[..end.unwrap_or(rest.len())];
                self.at += token.len();
                if A::SPACED_UNITS && super::value::parse_plain_number(token).is_some() {
                    let after = self.rest();
                    let uend = after
                        .find(|c: char| !c.is_ascii_alphabetic())
                        .unwrap_or(after.len());
                    let candidate = &after[..uend];
                    let tail = &after[uend..];
                    let continues_ident = tail
                        .chars()
                        .next()
                        .is_some_and(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '$'));
                    let followed_by_call = tail.trim_start().starts_with('(');
                    if !candidate.is_empty()
                        && !continues_ident
                        && !followed_by_call
                        && super::value::is_unit_token(candidate)
                    {
                        self.at += candidate.len();
                        return self.algebra.spaced_literal(token, candidate);
                    }
                }
                self.algebra.literal(token)
            }
            Some(c) if c.is_ascii_alphabetic() || c == '_' => {
                let end = rest.find(|c: char| !(c.is_ascii_alphanumeric() || "_$".contains(c)));
                let name = &rest[..end.unwrap_or(rest.len())];
                self.at += name.len();
                let name = name.to_ascii_lowercase();
                if !self.take("(") {
                    self.algebra.name(&name)
                } else if A::VOLTAGES && name == "v" {
                    self.voltage()
                } else if A::VOLTAGES && name == "i" {
                    self.current()
                } else {
                    self.call(&name)
                }
            }
            Some(other) => Err(format!("unexpected character '{other}' in an expression")),
            None => Err("unexpected end of an expression".into()),
        }
    }

    fn call(&mut self, name: &str) -> Result<A::Value, String> {
        let mut args = Vec::new();
        while !self.take(")") {
            if !args.is_empty() && !self.take(",") {
                return Err(format!("expected ',' or ')' in the call of '{name}'"));
            }
            args.push(self.nested()?);
        }
        self.algebra.call(name, args)
    }

    /// Part name of `I(Vname)` branch-current probe.
    fn current(&mut self) -> Result<A::Value, String> {
        let inside = self
            .rest()
            .split_once(')')
            .ok_or("expected ')' after I(")?
            .0;
        self.at += inside.len() + 1;
        let part = inside.trim();
        if part.is_empty() || part.contains(',') || part.contains(char::is_whitespace) {
            return Err(format!("I({inside}) expects a single voltage-source name"));
        }
        self.algebra.current(part)
    }

    /// Nodes of `V(a)` or `V(a, b)`, whose names can hold any other character.
    fn voltage(&mut self) -> Result<A::Value, String> {
        let inside = self
            .rest()
            .split_once(')')
            .ok_or("expected ')' after V(")?
            .0;
        self.at += inside.len() + 1;
        let nodes: Vec<&str> = inside.split(',').map(str::trim).collect();
        if nodes
            .iter()
            .any(|n| n.is_empty() || n.contains(char::is_whitespace))
        {
            return Err(format!("V({inside}) expects one or two nodes"));
        }
        match nodes[..] {
            [node] => Ok(self.algebra.voltage(node)),
            [a, b] => {
                let [a, b] = [a, b].map(|node| self.algebra.voltage(node));
                self.algebra.binary(Operator::Sub, a, b)
            }
            _ => Err(format!("V({inside}) expects one or two nodes")),
        }
    }
}

/// A number with a scale and, after it, the letters of a unit.
fn number(token: &str) -> Option<f64> {
    let letters = token.trim_end_matches(|c: char| c.is_ascii_alphabetic());
    let suffix = &token[letters.len()..];
    if suffix == "cm" {
        let raw = super::value::parse_plain_number(letters)?;
        let scaled = raw * 1e-2;
        if scaled == 0.0 && raw != 0.0 {
            return None;
        }
        return scaled.is_finite().then_some(scaled);
    }
    (letters.len()..=token.len())
        .rev()
        .find_map(|end| magnitude(&token[..end]))
}

/// Arithmetic on numbers, with the source of its names. An error only counts in the branch that
/// a condition selects.
struct Numbers<F>(F);

impl<F: FnMut(&str) -> Result<f64, String>> Algebra for Numbers<F> {
    type Value = Result<f64, String>;
    const VOLTAGES: bool = false;
    const SPACED_UNITS: bool = true;

    fn number(&mut self, value: f64) -> Self::Value {
        Ok(value)
    }

    fn name(&mut self, name: &str) -> Result<Self::Value, String> {
        Ok((self.0)(name))
    }

    fn voltage(&mut self, node: &str) -> Self::Value {
        Err(format!("V({node}) is no number"))
    }

    fn negate(&mut self, value: Self::Value) -> Self::Value {
        value.map(|value| -value)
    }

    fn not(&mut self, value: Self::Value) -> Result<Self::Value, String> {
        Ok(value.and_then(|value| {
            if value.is_nan() {
                Err("expression evaluated to NaN".into())
            } else {
                Ok(f64::from(value == 0.))
            }
        }))
    }

    fn binary(
        &mut self,
        operator: Operator,
        a: Self::Value,
        b: Self::Value,
    ) -> Result<Self::Value, String> {
        let (a, b) = match (a, b) {
            (Ok(a), Ok(b)) => (a, b),
            (Err(e), _) | (_, Err(e)) => return Ok(Err(e)),
        };
        if a.is_nan() || b.is_nan() {
            return Ok(Err("expression evaluated to NaN".into()));
        }
        let result = match operator {
            Operator::Add => Ok(a + b),
            Operator::Sub => Ok(a - b),
            Operator::Mul => Ok(a * b),
            Operator::Div if b == 0. => Err("division by zero in an expression".into()),
            Operator::Div => Ok(a / b),
            Operator::Pow if a < 0. && b % 2. != 0. => {
                Err("a negative base needs pow(x, y) or pwr(x, y)".into())
            }
            Operator::Pow => Ok(a.powf(b)),
            _ => Ok(f64::from(operator.test(a, b).unwrap_or_default())),
        };
        Ok(result.and_then(|v| {
            if v.is_nan() {
                Err("expression evaluated to NaN".into())
            } else {
                Ok(v)
            }
        }))
    }

    fn choose(&mut self, [condition, yes, no]: [Self::Value; 3]) -> Result<Self::Value, String> {
        Ok(condition.and_then(|condition| {
            if condition.is_nan() {
                Err("expression evaluated to NaN".into())
            } else if condition != 0. {
                yes
            } else {
                no
            }
        }))
    }

    fn call(&mut self, name: &str, args: Vec<Self::Value>) -> Result<Self::Value, String> {
        let args: Result<Vec<f64>, String> = args.into_iter().collect();
        Ok(args.and_then(|args| eval_func(name, &args)))
    }
}

fn evaluate(text: &str, names: impl FnMut(&str) -> Result<f64, String>) -> Result<f64, String> {
    let value = parse(text, &mut Numbers(names))??;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(format!("'{text}' has no finite value"))
    }
}

/// Text inside the braces of `{expr}`, or a text without braces.
fn unbraced(token: &str) -> &str {
    let token = token.trim();
    super::value::strip_outer_braces(token).unwrap_or(token)
}

/// Parameters `name=expression` in the order of a deck, with lowercase names.
pub(crate) type Definitions = Vec<(String, String)>;

/// Read the assignments of a `.param` card.
///
/// Expressions may be wrapped in `{...}` or unbraced; whitespace inside `{...}` or `(...)` is
/// preserved.
pub(crate) fn definitions(body: &str) -> Result<Definitions, String> {
    let mut found = Vec::new();
    let mut rest = body.trim();
    if rest.is_empty() {
        return Err(".param expects at least one name=value assignment".into());
    }
    while !rest.is_empty() {
        let (name, tail) = rest
            .split_once('=')
            .ok_or_else(|| format!(".param: expected name=value, got '{rest}'"))?;
        let name = name.trim();
        let valid = |c: char| c.is_ascii_alphanumeric() || c == '_' || c == '$';
        if name.is_empty() || !name.chars().all(valid) {
            return Err(format!(".param: invalid parameter name '{name}'"));
        }
        if tail.trim().is_empty() {
            return Err(format!(".param: missing value for '{name}'"));
        }
        let (value, tail) = take_param_value(tail.trim_start())?;
        found.push((name.to_ascii_lowercase(), value.into()));
        rest = tail.trim_start();
    }
    Ok(found)
}

mod dimensions;
pub(super) use dimensions::Dimensions;

/// Values of the parameters of a scope. A name that it lacks has the value of the scope that
/// uses it, as in ngspice.
#[derive(Debug, Default)]
pub(crate) struct Params<'o> {
    values: HashMap<String, f64>,
    // Only decks containing K expressions need dimensional parameter bindings.
    dimensions: Option<Dimensions>,
    outer: Option<&'o Params<'o>>,
}

impl<'o> Params<'o> {
    /// Evaluate each definition once. The values in `given` replace those of the definitions,
    /// and of two definitions of a name the last one holds. The only definition of a name can
    /// use this name for the value of the outer scope.
    ///
    /// An error comes with the place of its definition in `entries`.
    pub(super) fn bind(
        outer: Option<&'o Self>,
        given: HashMap<String, f64>,
        entries: &[(String, String)],
        dimensions: Option<Dimensions>,
    ) -> Result<Self, (usize, String)> {
        let mut scope = Resolver::new(outer, given, entries, dimensions);
        for (at, (name, _)) in entries.iter().enumerate() {
            scope.resolve(name).map_err(|message| (at, message))?;
        }
        Ok(scope.params)
    }

    /// Keep only top-level bindings. Ordinary analyses have no control
    /// commands and can release dimensional scratch after elaboration.
    pub(super) fn into_root(self, keep_dimensions: bool) -> Params<'static> {
        debug_assert!(self.outer.is_none());
        Params {
            values: self.values,
            outer: None,
            dimensions: if keep_dimensions {
                self.dimensions
            } else {
                None
            },
        }
    }

    pub(super) fn local(&self, name: &str) -> Option<f64> {
        self.values.get(name).copied()
    }

    fn get(&self, name: &str) -> Result<f64, String> {
        let mut scope = Some(self);
        while let Some(params) = scope {
            if let Some(value) = params.values.get(name) {
                return Ok(*value);
            }
            scope = params.outer;
        }
        // A deck can give the names of the constants to its own parameters.
        match name {
            "pi" => Ok(std::f64::consts::PI),
            "e" => Ok(std::f64::consts::E),
            _ => Err(format!("unknown parameter '{name}'")),
        }
    }

    /// Evaluate a token that may be a `{expr}`, a bare parameter name, or a literal number.
    pub fn eval_token(&self, token: &str) -> Result<f64, String> {
        self.eval(unbraced(token))
    }

    /// Evaluate an expression.
    pub fn eval(&self, expr: &str) -> Result<f64, String> {
        evaluate(expr, |name| self.get(name))
    }

    /// Value of a name for an expression that is no number, such as that of a `B` source.
    pub(super) fn value(&self, name: &str) -> Result<f64, String> {
        self.get(name)
    }
}

/// A scope whose definitions can use later ones.
pub(super) struct Resolver<'e, 'o> {
    entries: &'e [(String, String)],
    /// Place of the definition that holds for each name.
    places: HashMap<&'e str, usize>,
    /// Definitions that wait for the value of another one.
    open: Vec<usize>,
    /// Which definitions do not hold yet. Empty if all do.
    hidden: Vec<bool>,
    /// Names read from outside of the scope, if they are of interest.
    outside: Option<HashSet<String>>,
    params: Params<'o>,
}

impl<'e, 'o> Resolver<'e, 'o> {
    fn new(
        outer: Option<&'o Params<'o>>,
        given: HashMap<String, f64>,
        entries: &'e [(String, String)],
        dimensions: Option<Dimensions>,
    ) -> Self {
        let places = entries.iter().enumerate();
        Self {
            entries,
            places: places.map(|(at, (name, _))| (&**name, at)).collect(),
            open: Vec::new(),
            hidden: Vec::new(),
            outside: None,
            params: Params {
                values: given,
                dimensions,
                outer,
            },
        }
    }

    /// A scope in which no definition holds before [`show`](Self::show).
    pub(super) fn hiding(
        outer: Option<&'o Params<'o>>,
        given: HashMap<String, f64>,
        entries: &'e [(String, String)],
    ) -> Self {
        let mut scope = Self::new(outer, given, entries, None);
        scope.places.clear();
        scope.hidden = vec![true; entries.len()];
        scope.outside = Some(HashSet::new());
        scope
    }

    /// Let a definition hold. Whether a value that was read already can have changed, after which
    /// all but those in `given` are evaluated again.
    pub(super) fn show(&mut self, at: usize, given: &HashMap<String, f64>) -> bool {
        let name = &*self.entries[at].0;
        self.hidden[at] = false;
        let place = self.places.entry(name).or_insert(at);
        *place = at.max(*place);
        if given.contains_key(name) {
            return false;
        }
        let outside = self.outside.as_ref();
        let read = self.params.values.contains_key(name)
            || outside.is_some_and(|names| names.contains(name));
        if read {
            self.params.values.clone_from(given);
            self.outside = Some(HashSet::new());
        }
        read
    }

    /// Value of an expression with the definitions that hold.
    pub(super) fn value(&mut self, text: &str) -> Result<f64, String> {
        evaluate(unbraced(text), |name| self.resolve(name))
    }

    fn hides(&self, at: usize) -> bool {
        self.hidden.get(at).is_some_and(|hidden| *hidden)
    }

    fn reads_outside(&mut self, name: &str) {
        if let Some(names) = &mut self.outside
            && !names.contains(name)
        {
            names.insert(name.into());
        }
    }

    fn resolve(&mut self, name: &str) -> Result<f64, String> {
        if let Some(value) = self.params.values.get(name) {
            return Ok(*value);
        }
        let Some(&at) = self.places.get(name) else {
            self.reads_outside(name);
            return self.params.get(name);
        };
        if self.open.last() == Some(&at)
            && let Some(outer) = self.params.outer
            && self
                .entries
                .iter()
                .enumerate()
                .filter(|&(at, (known, _))| known == name && !self.hides(at))
                .count()
                == 1
        {
            return outer.get(name);
        }
        if self.open.contains(&at) {
            return Err(format!("cyclic definition of parameter '{name}'"));
        }
        if self.open.len() == MAX_DEPTH {
            return Err("too many parameters are used before their definition".into());
        }
        self.open.push(at);
        let (name, text) = &self.entries[at];
        let value = evaluate(unbraced(text), |name| self.resolve(name))?;
        self.open.pop();
        // All dependencies are bound now. A self-reference still sees its outer value.
        // Defer errors on unrelated SPICE parameters until a K expression uses them.
        if self.params.dimensions.is_some() {
            let checked = self.params.quantity(text);
            if let Some(bindings) = &mut self.params.dimensions {
                bindings.insert(name.clone(), checked);
            }
        }
        self.params.values.insert(name.clone(), value);
        Ok(value)
    }
}

/// Split one parameter RHS from the remainder of a `.param` line.
fn take_param_value(s: &str) -> Result<(&str, &str), String> {
    if let Some(after_brace) = s.strip_prefix('{') {
        let mut depth = 1usize;
        for (i, ch) in after_brace.char_indices() {
            match ch {
                '{' => depth += 1,
                '}' => {
                    depth -= 1;
                    if depth == 0 {
                        let inner = &after_brace[..i];
                        let tail = &after_brace[i + 1..];
                        return Ok((inner.trim(), tail));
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
    if super::value::parse_plain_number(val).is_some() {
        let trimmed = after.trim_start();
        let next_end = trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
        let next_tok = &trimmed[..next_end];
        let is_next_assign =
            next_tok.contains('=') || trimmed[next_end..].trim_start().starts_with('=');
        if !next_tok.is_empty() && !is_next_assign && super::value::is_unit_token(next_tok) {
            let lead_ws = after.len() - trimmed.len();
            let total_end = i + lead_ws + next_end;
            return Ok((&s[..total_end], &s[total_end..]));
        }
    }
    Ok((val, after))
}

fn eval_func(name: &str, args: &[f64]) -> Result<f64, String> {
    if args.iter().any(|x| x.is_nan()) {
        return Err(format!("function '{name}' received NaN"));
    }
    let check = |value: f64| -> Result<f64, String> {
        if value.is_nan() {
            Err(format!("function '{name}' evaluated to NaN"))
        } else {
            Ok(value)
        }
    };
    let one = |f: fn(f64) -> f64| -> Result<f64, String> {
        if args.len() != 1 {
            return Err(format!("function '{name}' expects 1 argument"));
        }
        check(f(args[0]))
    };
    let two = |f: fn(f64, f64) -> f64| -> Result<f64, String> {
        if args.len() != 2 {
            return Err(format!("function '{name}' expects 2 arguments"));
        }
        check(f(args[0], args[1]))
    };
    match name {
        "abs" => one(f64::abs),
        "sqrt" => {
            if args.len() != 1 || args[0] < 0. {
                return Err("sqrt expects one nonnegative argument".into());
            }
            check(args[0].sqrt())
        }
        "exp" => one(f64::exp),
        "ln" | "log" => {
            if args.len() != 1 || args[0] <= 0. {
                return Err(format!("{name} expects one positive argument"));
            }
            check(args[0].ln())
        }
        "log10" => {
            if args.len() != 1 || args[0] <= 0. {
                return Err("log10 expects one positive argument".into());
            }
            check(args[0].log10())
        }
        "sin" => one(f64::sin),
        "cos" => one(f64::cos),
        "tan" => one(f64::tan),
        "asin" | "arcsin" => {
            if args.len() != 1 || !(-1.0..=1.0).contains(&args[0]) {
                return Err(format!("{name} expects one argument in [-1, 1]"));
            }
            check(args[0].asin())
        }
        "acos" | "arccos" => {
            if args.len() != 1 || !(-1.0..=1.0).contains(&args[0]) {
                return Err(format!("{name} expects one argument in [-1, 1]"));
            }
            check(args[0].acos())
        }
        "atan" | "arctan" => one(f64::atan),
        "sinh" => one(f64::sinh),
        "cosh" => one(f64::cosh),
        "tanh" => one(f64::tanh),
        "sqr" => one(|x| x * x),
        "int" => one(f64::trunc),
        "floor" => one(f64::floor),
        "ceil" => one(f64::ceil),
        "nint" => one(f64::round_ties_even),
        "sgn" => one(|x| if x == 0. { 0. } else { x.signum() }),
        "min" => two(f64::min),
        "max" => two(f64::max),
        "pow" => two(f64::powf),
        "pwr" => {
            if args.len() != 2 {
                return Err("function 'pwr' expects 2 arguments".into());
            }
            check(args[0].abs().powf(args[1]))
        }
        _ => Err(format!("unknown function '{name}'")),
    }
}

#[cfg(test)]
mod tests {
    use super::{Params, definitions};

    fn scope(card: &str) -> Params<'static> {
        Params::bind(None, Default::default(), &definitions(card).unwrap(), None).unwrap()
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * (1. + b.abs()), "{a} vs {b}");
    }

    #[test]
    fn evaluates_arithmetic_suffixes_and_functions() {
        let p = scope("r1={r0 * 2 + 500} r0=1k fc={1 / (2 * pi * r0 * 1u)}");
        close(p.eval_token("{r1}").unwrap(), 2500.);
        close(
            p.eval_token("{fc}").unwrap(),
            1. / (std::f64::consts::TAU * 1e-3),
        );
        close(p.eval("2^3 + 2**2").unwrap(), 12.);
        close(p.eval("pwr(-3, 2) + abs(-4)").unwrap(), 13.);
        close(p.eval("max(sin(0), cos(0)) + sqrt(9)").unwrap(), 4.);
        close(p.eval("log10(1000) + ln(e)").unwrap(), 4.);
        close(p.eval("1e-3 + 2meg * 1n").unwrap(), 0.003);
        close(p.eval("min(5, -2) * -3").unwrap(), 6.);
        close(p.eval("exp(0)").unwrap(), 1.);
    }

    #[test]
    fn reads_units_and_leaves_no_power_to_convention() {
        let p = scope("supply=9V load=2.5kOhm e=5 w = 10um");
        for (text, want) in [
            ("supply", 9.),
            ("load", 2500.),
            ("e", 5.),
            ("w", 1e-5),
            ("-2^2", -4.),
            ("(-2)^2", 4.),
            ("2^-1", 0.5),
            ("(2^3)^2", 64.),
            ("pow(-2, 3)", -8.),
            ("pwr(-3, 3)", 27.),
            ("sqr(3) + int(-2.7) + sgn(-3)", 6.),
            ("1>2?3:4", 4.),
            ("5>6?1:2>1?8:9", 8.),
            ("2<3==1", 1.),
            ("1||0&&0", 1.),
            ("!0+1", 2.),
            ("nint(2.5)", 2.),
            ("--+-3", -3.),
            ("0>0 ? 1/0 : 2", 2.),
        ] {
            close(p.eval(text).unwrap(), want);
        }
        for text in ["2^3^2", "2**3**2", "(-2)^3", "(-8)^(1/3)"] {
            assert!(p.eval(text).is_err(), "{text}");
        }
    }

    #[test]
    fn rejects_cycles_and_bad_expressions() {
        let cyclic = |card: &str| {
            let read = Params::bind(None, Default::default(), &definitions(card).unwrap(), None);
            read.unwrap_err()
        };
        assert!(cyclic("a={b+1} b={a+1}").1.contains("cyclic"));
        assert_eq!(cyclic("a=1 b={b+1}").0, 1);
        let p = Params::default();
        assert!(p.eval("1/0").is_err());
        assert!(p.eval("sqrt(-1)").is_err());
        assert!(p.eval("ln(0)").is_err());
        assert!(p.eval("unknown_fn(1)").is_err());
        assert!(p.eval("missing_param").is_err());
    }

    #[test]
    fn evaluates_each_definition_once_and_nests_scopes() {
        // Text in place of values would take 2^60 steps.
        let mut card = String::from("p0=1");
        for i in 1..=60 {
            card += &format!(" p{i}={{p{0}+p{0}}}", i - 1);
        }
        let outer = scope(&card);
        close(outer.eval("p60").unwrap(), 2_f64.powi(60));
        let given = [("w".to_owned(), 4.)].into();
        let entries = definitions("w=1 p0={p0*3} d={2*w}").unwrap();
        let inner = Params::bind(Some(&outer), given, &entries, None).unwrap();
        for (text, want) in [("w", 4.), ("p0", 3.), ("d", 8.), ("p1", 2.)] {
            close(inner.eval(text).unwrap(), want);
        }
        let deep = "(".repeat(200_000);
        assert!(outer.eval(&deep).is_err());
        close(
            outer.eval(&format!("{}1", "-".repeat(200_000))).unwrap(),
            1.,
        );
    }
}
