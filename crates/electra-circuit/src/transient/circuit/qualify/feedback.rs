//! Whether a controller that corrects several times from several readings comes to rest.

/// Change of each reading (row) for a change of each time (column) in the real circuit, and the
/// change of each time (row) that the controller makes for an error of each reading (column).
///
/// A controller that divides each error by the slope of its own reading leaves out that a change
/// of one time moves the readings after it. The rest of one round is `1 - p K S` of the error
/// before, with the part `p` of the correction that is applied, and grows if that matrix has an
/// eigenvalue beyond one. A run from the right times does not show this, because its errors are
/// zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Correction<const N: usize> {
    /// `S`, from small changes of the times of a run.
    pub effect: [[f64; N]; N],
    /// `K`, of the controller.
    pub gain: [[f64; N]; N],
}

/// Doublings of the power in Gelfand's formula. The rounding of the root is below `N^(2^-40)`.
const DOUBLINGS: u32 = 40;

impl<const N: usize> Correction<N> {
    /// Factor by which the error falls from round to round in the end, at the part `part`. One or
    /// more does not come to rest. It is the spectral radius of `1 - part K S`.
    #[must_use]
    pub fn rest(&self, part: f64) -> f64 {
        let mut m: [[f64; N]; N] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let product: f64 = (0..N).map(|k| self.gain[i][k] * self.effect[k][j]).sum();
                f64::from(u8::from(i == j)) - part * product
            })
        });
        // m^(2^n), kept near one with its size in `log`.
        let mut log = 0.;
        let mut power = 1.;
        for _ in 0..=DOUBLINGS {
            let size = m.iter().flatten().fold(0f64, |a, x| a.max(x.abs()));
            if size == 0. {
                return 0.;
            }
            if !size.is_finite() {
                return f64::INFINITY;
            }
            log += size.ln() / power;
            for x in m.iter_mut().flatten() {
                *x /= size;
            }
            m = std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..N).map(|k| m[i][k] * m[k][j]).sum())
            });
            power *= 2.;
        }
        log.exp()
    }

    /// Largest part of the correction with which the loop comes to rest. `None` if no part does:
    /// then a correction points the wrong way.
    ///
    /// ```
    /// use electra_circuit::transient::circuit::qualify::Correction;
    /// // The second reading also follows the first time, and the second time pulls the first back.
    /// let effect = [[1., 1.5], [1.5, 1.]];
    /// let own = [[1., 0.], [0., 1.]];
    /// assert_eq!(Correction { effect, gain: own }.largest_part(), None);
    /// let gain = [[-0.8, 1.2], [1.2, -0.8]]; // the inverse
    /// let part = Correction { effect, gain }.largest_part().unwrap();
    /// assert!((part - 2.).abs() < 1e-6);
    /// ```
    #[must_use]
    pub fn largest_part(&self) -> Option<f64> {
        // Each eigenvalue x of K S allows 0 < p < 2 Re x / |x|^2, so the parts that settle are one
        // interval from zero. The norm of K S gives a scale at which a small part shows its sign.
        let norm = |m: &[[f64; N]; N]| {
            m.iter()
                .map(|r| r.iter().map(|x| x.abs()).sum::<f64>())
                .fold(0., f64::max)
        };
        let scale = norm(&self.gain) * norm(&self.effect);
        if !(scale > 0. && scale.is_finite()) {
            return None;
        }
        let settles = |part: f64| self.rest(part) < 1. - 1e-12;
        let mut low = 1e-4 / scale;
        if !settles(low) {
            return None;
        }
        let mut high = low;
        while settles(high) {
            low = high;
            high *= 2.;
            if high * scale > 1e12 {
                return None;
            }
        }
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            if settles(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        Some(low)
    }
}
