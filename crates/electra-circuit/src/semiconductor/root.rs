//! Root of a rising function between two bounds.

/// Newton steps, with bisection where they leave the bracket or shrink too slowly.
/// `f` returns the value and the slope, and may return an infinite value where it
/// overflows. The value must not be positive at `low` nor negative at `high`.
pub(super) fn rising(
    [mut low, mut high]: [f64; 2],
    start: f64,
    mut f: impl FnMut(f64) -> (f64, f64),
) -> f64 {
    let mut x = start;
    let mut before = high - low;
    let mut last = before;
    for _ in 0..200 {
        let (value, slope) = f(x);
        if value == 0. {
            break;
        }
        if value > 0. {
            high = x;
        } else {
            low = x;
        }
        let step = value / slope;
        let newton = x - step;
        // A step of a few roundings would only follow the noise of the function.
        if step.abs() <= 8. * f64::EPSILON * x.abs() {
            return newton.clamp(low, high);
        }
        // Not a number fails here as well.
        let next = if newton > low && newton < high && 2. * step.abs() < before.abs() {
            newton
        } else {
            low + 0.5 * (high - low)
        };
        before = last;
        last = next - x;
        if next == x || last.abs() <= f64::EPSILON * x.abs() {
            return next;
        }
        x = next;
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_steep_flat_and_overflowing_roots() {
        let steep = |x: f64| ((x / 0.026).exp() - 1e12, (x / 0.026).exp() / 0.026);
        for start in [0., 0.5, 100.] {
            let x = rising([0., 100.], start, steep);
            assert!((x / (0.026 * 1e12_f64.ln()) - 1.).abs() < 1e-14, "{x}");
        }
        let flat = |x: f64| (x.powi(9) - 1e-9, 9. * x.powi(8));
        assert!((rising([0., 1.], 0., flat) - 0.1).abs() < 1e-15);
        assert_eq!(rising([-1., 1.], 0.25, |x| (x, 1.)), 0.);
    }
}
