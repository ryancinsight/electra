//! Zero-dependency SPICE arithmetic expression parser and evaluator.
//!
//! Supports `.param name=expr` definitions and `{expr}` substitutions with
//! binary `+ - * / ^ **`, unary `+ -`, parentheses, SI suffixes
//! (`T G MEG K M U N P F` via [`super::number::magnitude`]), constants `pi` and `e`,
//! functions `abs sgn int floor ceil sqr sqrt exp ln log log10 sin cos tan asin acos atan sinh
//! cosh tanh min max pow pwr`, and case-insensitive parameter references with cycle detection.
//! As in SPICE, letters after a number that are no scale are its unit, and `log` is natural.
//!
//! Simulators disagree on a negative base and on the order of `a^b^c`: ngspice takes the
//! magnitude of the base and works from the left. Both are errors here.
use super::number::magnitude;
use std::collections::{HashMap, HashSet};

const MAX_DEPTH: usize = 64;

/// Parameter table holding raw expression strings keyed by ASCII-lowercase name.
#[derive(Clone, Debug, Default)]
pub(crate) struct Params {
    entries: HashMap<String, String>,
}

impl Params {
    /// Insert or replace a parameter definition.
    pub fn insert(&mut self, name: &str, expr: &str) {
        self.entries
            .insert(name.to_ascii_lowercase(), expr.trim().to_owned());
    }

    /// Parse one or more `name=expr` assignments from a `.param` card body.
    ///
    /// Expressions may be wrapped in `{...}` or unbraced; whitespace inside
    /// `{...}` or `(...)` is preserved.
    pub fn parse_card(&mut self, body: &str) -> Result<(), String> {
        let mut rest = body.trim();
        if rest.is_empty() {
            return Err(".param expects at least one name=value assignment".into());
        }
        while !rest.is_empty() {
            let eq = rest
                .find('=')
                .ok_or_else(|| format!(".param: expected name=value, got '{rest}'"))?;
            let name = rest[..eq].trim();
            if name.is_empty()
                || !name
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '$')
            {
                return Err(format!(".param: invalid parameter name '{name}'"));
            }
            rest = rest[eq + 1..].trim_start();
            if rest.is_empty() {
                return Err(format!(".param: missing value for '{name}'"));
            }
            let (value, tail) = take_param_value(rest)?;
            self.insert(name, value);
            rest = tail.trim_start();
        }
        Ok(())
    }

    /// Evaluate a token that may be a `{expr}`, a bare parameter name, or a literal number.
    pub fn eval_token(&self, token: &str) -> Result<f64, String> {
        let trimmed = token.trim();
        if let Some(inner) = trimmed.strip_prefix('{').and_then(|s| s.strip_suffix('}')) {
            return self.eval(inner);
        }
        self.eval(trimmed)
    }

    /// Evaluate an expression string with cycle detection and recursion cap.
    pub fn eval(&self, expr: &str) -> Result<f64, String> {
        let mut visiting = HashSet::new();
        self.eval_inner(expr, &mut visiting, 0)
    }

    fn eval_inner(
        &self,
        expr: &str,
        visiting: &mut HashSet<String>,
        depth: usize,
    ) -> Result<f64, String> {
        if depth > MAX_DEPTH {
            return Err("expression recursion depth exceeded".into());
        }
        let mut parser = Parser {
            src: expr.as_bytes(),
            pos: 0,
            params: self,
            visiting,
            depth,
        };
        let value = parser.parse_add()?;
        parser.skip_ws();
        if parser.pos != parser.src.len() {
            let tail = std::str::from_utf8(&parser.src[parser.pos..]).unwrap_or("");
            return Err(format!("unexpected trailing expression text '{tail}'"));
        }
        if !value.is_finite() {
            return Err(format!(
                "expression '{expr}' evaluated to a non-finite value"
            ));
        }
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
    Ok((&s[..i], &s[i..]))
}

/// A number with a scale and, after it, the letters of a unit.
fn number(token: &str) -> Option<f64> {
    let letters = token.trim_end_matches(|c: char| c.is_ascii_alphabetic());
    (letters.len()..=token.len())
        .rev()
        .find_map(|end| magnitude(&token[..end]))
}

struct Parser<'a> {
    src: &'a [u8],
    pos: usize,
    params: &'a Params,
    visiting: &'a mut HashSet<String>,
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

    fn parse_add(&mut self) -> Result<f64, String> {
        let mut val = self.parse_mul()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    val += self.parse_mul()?;
                }
                Some(b'-') => {
                    self.pos += 1;
                    val -= self.parse_mul()?;
                }
                _ => break,
            }
        }
        Ok(val)
    }

    fn parse_mul(&mut self) -> Result<f64, String> {
        let mut val = self.parse_unary()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'*') => {
                    // `**` is exponentiation, handled in parse_pow.
                    if self.src.get(self.pos + 1) == Some(&b'*') {
                        break;
                    }
                    self.pos += 1;
                    val *= self.parse_unary()?;
                }
                Some(b'/') => {
                    self.pos += 1;
                    let rhs = self.parse_unary()?;
                    if rhs == 0. {
                        return Err("division by zero in expression".into());
                    }
                    val /= rhs;
                }
                _ => break,
            }
        }
        Ok(val)
    }

    fn parse_unary(&mut self) -> Result<f64, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some(b'-') => {
                self.pos += 1;
                Ok(-self.parse_unary()?)
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<f64, String> {
        let base = self.parse_primary()?;
        self.skip_ws();
        let is_pow = match self.peek() {
            Some(b'^') => {
                self.pos += 1;
                true
            }
            Some(b'*') if self.src.get(self.pos + 1) == Some(&b'*') => {
                self.pos += 2;
                true
            }
            _ => false,
        };
        if is_pow {
            let exp = self.parse_exponent()?;
            self.skip_ws();
            if self.peek() == Some(b'^') || self.src[self.pos..].starts_with(b"**") {
                return Err("put parentheses into a repeated power".into());
            }
            if base < 0. && exp % 2. != 0. {
                return Err("a negative base needs pow(x, y) or pwr(x, y)".into());
            }
            Ok(base.powf(exp))
        } else {
            Ok(base)
        }
    }

    /// A signed operand of a power.
    fn parse_exponent(&mut self) -> Result<f64, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'-') => {
                self.pos += 1;
                Ok(-self.parse_primary()?)
            }
            Some(b'+') => {
                self.pos += 1;
                self.parse_primary()
            }
            _ => self.parse_primary(),
        }
    }

    fn parse_primary(&mut self) -> Result<f64, String> {
        self.skip_ws();
        if self.depth > MAX_DEPTH {
            return Err("expression recursion depth exceeded".into());
        }
        match self.peek() {
            Some(b'(') => {
                self.pos += 1;
                self.depth += 1;
                let v = self.parse_add()?;
                self.depth -= 1;
                self.skip_ws();
                if self.peek() != Some(b')') {
                    return Err("unterminated '(' in expression".into());
                }
                self.pos += 1;
                Ok(v)
            }
            Some(b'{') => {
                self.pos += 1;
                self.depth += 1;
                let v = self.parse_add()?;
                self.depth -= 1;
                self.skip_ws();
                if self.peek() != Some(b'}') {
                    return Err("unterminated '{' in expression".into());
                }
                self.pos += 1;
                Ok(v)
            }
            Some(b'0'..=b'9' | b'.') => self.parse_number(),
            Some(c) if c.is_ascii_alphabetic() || c == b'_' => self.parse_ident_or_call(),
            Some(other) => Err(format!(
                "unexpected character '{}' in expression",
                other as char
            )),
            None => Err("unexpected end of expression".into()),
        }
    }

    fn parse_number(&mut self) -> Result<f64, String> {
        let start = self.pos;
        while let Some(b) = self.peek() {
            if b.is_ascii_alphanumeric() || b == b'.' {
                // Handle signed exponent inside scientific notation, e.g. 1e-3 or 2.5E+6.
                if (b == b'e' || b == b'E')
                    && matches!(self.src.get(self.pos + 1), Some(b'+' | b'-'))
                {
                    self.pos += 2;
                    while self.peek().is_some_and(|d| d.is_ascii_digit()) {
                        self.pos += 1;
                    }
                    // Consume any trailing suffix letters (e.g. rarely `1e-3u`).
                    while self.peek().is_some_and(|d| d.is_ascii_alphabetic()) {
                        self.pos += 1;
                    }
                    break;
                }
                self.pos += 1;
            } else {
                break;
            }
        }
        let token = std::str::from_utf8(&self.src[start..self.pos])
            .map_err(|_| "invalid UTF-8 in number".to_owned())?;
        number(token).ok_or_else(|| format!("invalid number '{token}' in expression"))
    }

    fn parse_ident_or_call(&mut self) -> Result<f64, String> {
        let start = self.pos;
        while let Some(b) = self.peek() {
            if b.is_ascii_alphanumeric() || b == b'_' || b == b'$' {
                self.pos += 1;
            } else {
                break;
            }
        }
        let ident = std::str::from_utf8(&self.src[start..self.pos])
            .map_err(|_| "invalid UTF-8 in identifier".to_owned())?
            .to_ascii_lowercase();
        self.skip_ws();
        if self.peek() == Some(b'(') {
            self.pos += 1;
            let mut args = Vec::new();
            self.skip_ws();
            if self.peek() != Some(b')') {
                loop {
                    self.depth += 1;
                    let arg = self.parse_add()?;
                    self.depth -= 1;
                    args.push(arg);
                    self.skip_ws();
                    match self.peek() {
                        Some(b',') => self.pos += 1,
                        Some(b')') => break,
                        _ => return Err(format!("expected ',' or ')' in call to '{ident}'")),
                    }
                }
            }
            if self.peek() != Some(b')') {
                return Err(format!("unterminated call to '{ident}'"));
            }
            self.pos += 1;
            return eval_func(&ident, &args);
        }
        // A deck can give the names of the constants to its own parameters.
        let Some(def) = self.params.entries.get(&ident) else {
            return match ident.as_str() {
                "pi" => Ok(std::f64::consts::PI),
                "e" => Ok(std::f64::consts::E),
                _ => Err(format!("unknown parameter '{ident}'")),
            };
        };
        if !self.visiting.insert(ident.clone()) {
            return Err(format!("cyclic parameter definition involving '{ident}'"));
        }
        let result = self.params.eval_inner(def, self.visiting, self.depth + 1);
        self.visiting.remove(&ident);
        result
    }
}

fn eval_func(name: &str, args: &[f64]) -> Result<f64, String> {
    let one = |f: fn(f64) -> f64| -> Result<f64, String> {
        if args.len() != 1 {
            return Err(format!("function '{name}' expects 1 argument"));
        }
        Ok(f(args[0]))
    };
    let two = |f: fn(f64, f64) -> f64| -> Result<f64, String> {
        if args.len() != 2 {
            return Err(format!("function '{name}' expects 2 arguments"));
        }
        Ok(f(args[0], args[1]))
    };
    match name {
        "abs" => one(f64::abs),
        "sqrt" => {
            if args.len() != 1 || args[0] < 0. {
                return Err("sqrt expects one nonnegative argument".into());
            }
            Ok(args[0].sqrt())
        }
        "exp" => one(f64::exp),
        "ln" | "log" => {
            if args.len() != 1 || args[0] <= 0. {
                return Err(format!("{name} expects one positive argument"));
            }
            Ok(args[0].ln())
        }
        "log10" => {
            if args.len() != 1 || args[0] <= 0. {
                return Err("log10 expects one positive argument".into());
            }
            Ok(args[0].log10())
        }
        "sin" => one(f64::sin),
        "cos" => one(f64::cos),
        "tan" => one(f64::tan),
        "asin" | "arcsin" => one(f64::asin),
        "acos" | "arccos" => one(f64::acos),
        "atan" | "arctan" => one(f64::atan),
        "sinh" => one(f64::sinh),
        "cosh" => one(f64::cosh),
        "tanh" => one(f64::tanh),
        "sqr" => one(|x| x * x),
        "int" => one(f64::trunc),
        "floor" => one(f64::floor),
        "ceil" => one(f64::ceil),
        "sgn" => one(|x| if x == 0. { 0. } else { x.signum() }),
        "min" => two(f64::min),
        "max" => two(f64::max),
        "pow" => two(f64::powf),
        "pwr" => {
            if args.len() != 2 {
                return Err("function 'pwr' expects 2 arguments".into());
            }
            Ok(args[0].abs().powf(args[1]))
        }
        _ => Err(format!("unknown function '{name}'")),
    }
}

#[cfg(test)]
mod tests {
    use super::Params;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * (1. + b.abs()), "{a} vs {b}");
    }

    #[test]
    fn evaluates_arithmetic_suffixes_and_functions() {
        let mut p = Params::default();
        p.parse_card("r0=1k r1={r0 * 2 + 500} fc={1 / (2 * pi * r0 * 1u)}")
            .unwrap();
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
        let mut p = Params::default();
        p.parse_card("supply=9V load=2.5kOhm e=5 w = 10um").unwrap();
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
        ] {
            close(p.eval(text).unwrap(), want);
        }
        for text in ["2^3^2", "2**3**2", "(-2)^3", "(-8)^(1/3)"] {
            assert!(p.eval(text).is_err(), "{text}");
        }
    }

    #[test]
    fn rejects_cycles_and_bad_expressions() {
        let mut p = Params::default();
        p.parse_card("a={b+1} b={a+1}").unwrap();
        assert!(p.eval_token("{a}").unwrap_err().contains("cyclic"));
        assert!(p.eval("1/0").is_err());
        assert!(p.eval("sqrt(-1)").is_err());
        assert!(p.eval("ln(0)").is_err());
        assert!(p.eval("unknown_fn(1)").is_err());
        assert!(p.eval("missing_param").is_err());
    }
}
