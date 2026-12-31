//! Whether a controller that corrects several times from several readings comes to rest.
use electra_ac::{Complex64, vector_fit::real_eigenvalues};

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

impl<const N: usize> Correction<N> {
    /// Eigenvalues of `K S` and its Frobenius norm. `None` if an entry is not finite.
    fn roots(&self) -> Option<(Vec<Complex64>, f64)> {
        let product =
            |i: usize, j: usize| (0..N).map(|k| self.gain[i][k] * self.effect[k][j]).sum();
        let mut m: Vec<f64> = (0..N * N).map(|n| product(n / N, n % N)).collect();
        let norm = m.iter().fold(0f64, |a, x| a.hypot(*x));
        Some((real_eigenvalues(N, &mut m)?, norm))
    }

    /// Factor by which the error falls from round to round in the end, at the part `part`. One or
    /// more does not come to rest. It is the spectral radius of `1 - part K S`, and infinite if an
    /// entry is not finite.
    #[must_use]
    pub fn rest(&self, part: f64) -> f64 {
        let one = Complex64::new(1., 0.);
        match self.roots().filter(|_| part.is_finite()) {
            Some((roots, _)) => roots
                .iter()
                .map(|x| (one - *x * part).norm())
                .fold(0., f64::max),
            None => f64::INFINITY,
        }
    }

    /// Bound of the parts of the correction with which the loop comes to rest: every part above
    /// zero and below it does. `None` if no part does. Then the correction makes some error
    /// larger, or it leaves some combination of the times as it is. A combination that is left out
    /// twice over can hide in rounding, about 1e-8 of the largest correction.
    ///
    /// ```
    /// use electra_circuit::transient::circuit::qualify::Correction;
    /// // The second reading also follows the first time, and the first reading the second time.
    /// let effect = [[1., 1.5], [1.5, 1.]];
    /// let own = [[1., 0.], [0., 1.]];
    /// assert_eq!(Correction { effect, gain: own }.largest_part(), None);
    /// let gain = [[-0.8, 1.2], [1.2, -0.8]]; // the inverse
    /// let part = Correction { effect, gain }.largest_part().unwrap();
    /// assert!((part - 2.).abs() < 1e-9);
    /// ```
    #[must_use]
    pub fn largest_part(&self) -> Option<f64> {
        let (roots, norm) = self.roots()?;
        // |1 - p x| < 1 for 0 < p < 2 Re x / |x|^2. The rounding of a root grows with the norm.
        if roots.iter().any(|x| x.re <= 1e-12 * norm) {
            return None;
        }
        Some(
            roots
                .iter()
                .map(|x| 2. * x.re / x.norm_sqr())
                .fold(f64::INFINITY, f64::min),
        )
    }
}
