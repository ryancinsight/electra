//! Solution in two words and its residual in twice the working precision.
use super::{Signal, Stamp, System, operator::Equations};

/// Unevaluated sum of two parts per unknown. Large potentials that differ by a
/// little then keep the drop between them, and with it the branch current.
#[derive(Clone)]
pub(in crate::analysis::mna) struct Refined {
    pub head: Vec<f64>,
    tail: Vec<f64>,
}

/// Relative size of a correction that ends the refinement, about 1e-12.
const SETTLED: f64 = 1. / (1_u64 << 40) as f64;

/// Rounded sum and its exact error.
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let t = s - a;
    (s, (a - (s - t)) + (b - t))
}

/// Rounded product and its exact error.
#[inline]
pub(in crate::analysis::mna) fn two_product(a: f64, b: f64) -> (f64, f64) {
    let product = a * b;
    (product, a.mul_add(b, -product))
}

impl Refined {
    pub fn new(order: usize) -> Self {
        Self {
            head: vec![0.; order],
            tail: vec![0.; order],
        }
    }
    /// Take the values of a solution of the same order.
    pub fn copy_from(&mut self, other: &Self) {
        self.head.copy_from_slice(&other.head);
        self.tail.copy_from_slice(&other.tail);
    }
    /// Start again from the contents of `head`.
    pub fn restart(&mut self) {
        self.tail.fill(0.);
    }
    #[inline]
    pub fn difference(&self, a: usize, b: usize) -> f64 {
        (self.head[a] - self.head[b]) + (self.tail[a] - self.tail[b])
    }
    /// Whether a correction no longer matters: it is far below each unknown, or below
    /// what the two words resolve beside the largest one.
    pub fn settled(&self, correction: &[f64]) -> bool {
        let largest = self.head.iter().fold(0_f64, |m, x| m.max(x.abs()));
        let floor = largest * f64::EPSILON * f64::EPSILON;
        self.head
            .iter()
            .zip(correction)
            .all(|(x, d)| d.abs() <= (x.abs() * SETTLED).max(floor))
    }
    /// Largest magnitude in a correction.
    pub fn size(correction: &[f64]) -> f64 {
        correction.iter().fold(0_f64, |m, d| m.max(d.abs()))
    }
    /// Add a correction. A correction that is not finite leaves the solution as it is.
    pub fn correct(&mut self, correction: &[f64]) -> bool {
        if !correction.iter().all(|d| d.is_finite()) {
            return false;
        }
        for ((x, y), d) in self.head.iter_mut().zip(&mut self.tail).zip(correction) {
            let (sum, error) = two_sum(*x, *d);
            (*x, *y) = two_sum(sum, error + *y);
        }
        true
    }
}

/// Subtracts the terms of each part from `out`, with the rounding errors in `carry`.
pub(super) struct Remainder<'a> {
    pub x: &'a Refined,
    pub out: &'a mut [f64],
    pub carry: &'a mut [f64],
}

impl Remainder<'_> {
    /// A signal in two words. The drop between two nodes is taken once for all rows of a part.
    #[inline]
    fn read(&self, signal: Signal) -> [f64; 2] {
        let Refined { head, tail } = self.x;
        match signal {
            Signal::Difference(a, b) => {
                let (drop, error) = two_sum(head[a], -head[b]);
                [drop, error + (tail[a] - tail[b])]
            }
            Signal::Unknown(at) => [head[at], tail[at]],
        }
    }

    /// Product of a signal and a weight, in two words.
    #[inline]
    fn scale(weight: f64, [value, rest]: [f64; 2]) -> [f64; 2] {
        let (product, error) = two_product(weight, value);
        [product, error + weight * rest]
    }

    /// Subtract a signal with a weight from a row.
    #[inline]
    pub fn subtract(&mut self, row: usize, signal: Signal, weight: f64) {
        let value = self.read(signal);
        self.add(row, Self::scale(-weight, value));
    }

    #[inline]
    fn add(&mut self, row: usize, [term, rest]: [f64; 2]) {
        let (sum, error) = two_sum(self.out[row], term);
        self.out[row] = sum;
        self.carry[row] += error + rest;
    }
}

impl Equations for Remainder<'_> {
    #[inline]
    fn inject(&mut self, stamp: &Stamp, signal: Signal) {
        let value = self.read(signal);
        let term = Self::scale(stamp.at_a, value);
        self.add(stamp.a, term.map(|x| -x));
        // Rows with the same unit get the same number.
        let same = stamp.at_a == stamp.at_b;
        self.add(
            stamp.b,
            if same {
                term
            } else {
                Self::scale(stamp.at_b, value)
            },
        );
    }
    #[inline]
    fn voltage(&mut self, row: usize, signal: Signal, gain: f64) {
        self.subtract(row, signal, gain);
    }
}

impl System {
    /// Overwrite `out` with `rhs - A x`, using `carry` for the rounding errors. `attached`
    /// reports further terms by row, which are subtracted as well. The sums of islands do not have
    /// them, but those that `leaving` reports for their rows.
    /// Returns whether any equation has a remainder.
    pub(in crate::analysis::mna) fn residual(
        &self,
        x: &Refined,
        rhs: &[f64],
        out: &mut [f64],
        carry: &mut [f64],
        attached: impl FnOnce(&mut dyn FnMut(usize, f64)),
        leaving: impl FnOnce(&mut dyn FnMut(usize, f64)),
    ) -> bool {
        out.copy_from_slice(rhs);
        carry.fill(0.);
        self.stamp(&mut Remainder { x, out, carry });
        let subtract = |out: &mut [f64], carry: &mut [f64], row: usize, value: f64| {
            let (sum, error) = two_sum(out[row], -value);
            out[row] = sum;
            carry[row] += error;
        };
        attached(&mut |row, value| subtract(out, carry, row, value));
        if !self.islands.is_empty() {
            self.island_residual(x, rhs, out, carry);
            leaving(&mut |row, value| subtract(out, carry, row, value));
        }
        // Attached terms may also reach the reference, which has no equation.
        out[0] = 0.;
        carry[0] = 0.;
        let mut any = false;
        for (value, error) in out.iter_mut().zip(carry) {
            *value += *error;
            any |= *value != 0.;
        }
        any
    }
}
