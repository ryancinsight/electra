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
    pub(in crate::analysis::mna) fn coefficients(&self, visit: impl FnMut(usize, usize, f64)) {
        self.stamp(&mut Coefficients(visit));
    }

    pub(super) fn compact_coefficient_offsets(&self) -> bool {
        // A resistor or controlled current stamps at most two terms per
        // endpoint. A voltage source stamps at most two current terms and
        // two terms for each difference in its constraint.
        compact_offsets(
            self.resistors.len(),
            self.sources.len(),
            self.controls.currents.len(),
        )
    }
}

fn compact_offsets(resistors: usize, sources: usize, currents: usize) -> bool {
    let bound = 4 * resistors as u128 + 6 * sources as u128 + 4 * currents as u128;
    bound <= u128::from(u32::MAX)
}

#[cfg(test)]
mod tests {
    use super::compact_offsets;

    #[test]
    fn compact_offsets_use_the_total_of_all_stamp_families() {
        assert!(compact_offsets(1_073_741_820, 2, 0));
        assert!(!compact_offsets(1_073_741_820, 2, 1));
        assert!(!compact_offsets(usize::MAX, usize::MAX, usize::MAX));
    }
}
