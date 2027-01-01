//! Scalar entries for consumers that need the individual matrix coefficients.
use super::{Signal, Stamp, System, operator::Equations};

struct Coefficients<F>(F);
impl<F: FnMut(usize, usize, f64)> Equations for Coefficients<F> {
    fn inject(&mut self, stamp: &Stamp, signal: Signal) {
        self.voltage(stamp.a, signal, stamp.at_a);
        self.voltage(stamp.b, signal, -stamp.at_b);
    }
    fn voltage(&mut self, row: usize, signal: Signal, weight: f64) {
        if row != 0 && weight != 0. {
            signal.coefficients(|column, sign| {
                if column != 0 {
                    (self.0)(row, column, weight * sign);
                }
            });
        }
    }
}
impl System {
    pub(in crate::analysis) fn coefficients(&self, visit: impl FnMut(usize, usize, f64)) {
        self.stamp(&mut Coefficients(visit));
    }

    /// The coefficients of all parts but the resistors.
    pub(in crate::analysis) fn other_coefficients(&self, visit: impl FnMut(usize, usize, f64)) {
        self.stamp_others(&mut Coefficients(visit));
    }

    /// The ends of each resistor, with its conductance in the units of their rows.
    pub(in crate::analysis) fn resistors(&self) -> impl Iterator<Item = ([usize; 2], [f64; 2])> {
        self.resistors
            .iter()
            .map(|r| ([r.a, r.b], [r.at_a, r.at_b]))
    }
}
