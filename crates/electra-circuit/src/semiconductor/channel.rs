//! Gradual-channel current shared by the MOSFET models.

/// Gate voltage above the threshold that counts for the strong inversion law, and its slope.
///
/// With a `width` it falls off as `width · exp(x / width)` below the threshold, so the
/// current, which goes with its square, falls by a factor e for each half of the width.
pub(super) fn overdrive(above: f64, width: f64) -> (f64, f64) {
    if width == 0. {
        return if above > 0. { (above, 1.) } else { (0., 0.) };
    }
    let x = above / width;
    if x > 0. {
        let tail = (-x).exp();
        (above + width * tail.ln_1p(), 1. / (1. + tail))
    } else {
        let head = x.exp();
        (width * head.ln_1p(), head / (1. + head))
    }
}

/// Current over the gain factor at an overdrive and a drain voltage that are not
/// negative, with its derivatives by both.
pub(super) fn current(overdrive: f64, drain: f64) -> [f64; 3] {
    let open = overdrive.min(drain);
    [open * (overdrive - 0.5 * open), open, overdrive - open]
}
