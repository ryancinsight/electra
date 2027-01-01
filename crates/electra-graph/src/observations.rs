//! Independences from measured or simulated samples.
use crate::Independence;
use aequitas::systems::si::quantities::Dimensionless;
use std::fmt;

/// Samples of several variables, tested for linear dependence by partial correlation.
///
/// The test of Fisher holds for variables with a joint normal distribution. Dependence that is
/// not linear can go unseen, for example that of a loss on a dead time near its best value.
///
/// Two variables count as independent where the samples cannot tell: if the condition fixes one of
/// them, or if it has as many variables as there are samples, less three.
#[derive(Clone, Debug)]
pub struct Observations {
    len: usize,
    samples: f64,
    /// Correlations by rows.
    correlations: Vec<f64>,
    threshold: f64,
}

/// Why samples are refused.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ObservationsError {
    /// The variables have different numbers of samples, or fewer than five.
    Count,
    /// This variable does not change or has a value that is not finite.
    Constant(usize),
    /// The threshold is not a positive number.
    Threshold,
}

impl fmt::Display for ObservationsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Count => write!(
                f,
                "each variable needs the same number of samples, five or more"
            ),
            Self::Constant(at) => write!(f, "variable {at} must change and be finite"),
            Self::Threshold => write!(f, "the threshold must be positive"),
        }
    }
}

impl std::error::Error for ObservationsError {}

impl Observations {
    /// Take the samples of each variable. Two variables count as dependent if their partial
    /// correlation lies more than `threshold` standard deviations from zero. Chance alone passes
    /// 1.96 in 5 %, 2.58 in 1 % and 3.29 in 0.1 % of the tests.
    ///
    /// # Errors
    ///
    /// [`ObservationsError`] for samples that cannot be compared.
    pub fn new(
        variables: &[Vec<f64>],
        threshold: Dimensionless,
    ) -> Result<Self, ObservationsError> {
        let samples = variables.first().map_or(0, Vec::len);
        if samples < 5 || variables.iter().any(|v| v.len() != samples) {
            return Err(ObservationsError::Count);
        }
        let threshold = threshold.into_base();
        if !(threshold > 0. && threshold.is_finite()) {
            return Err(ObservationsError::Threshold);
        }
        let scaled = |(at, values): (usize, &Vec<f64>)| {
            // In units of the largest value, so that no sum overflows.
            let size = values.iter().fold(0_f64, |most, x| most.max(x.abs()));
            let mean = values.iter().map(|x| x / size).sum::<f64>() / samples as f64;
            let norm = values
                .iter()
                .fold(0_f64, |sum, x| sum.hypot(x / size - mean));
            // A spread of a few roundings is no change.
            let changes = norm.is_finite() && norm > 8. * f64::EPSILON * (samples as f64).sqrt();
            let unit = || {
                values
                    .iter()
                    .map(|x| (x / size - mean) / norm)
                    .collect::<Vec<f64>>()
            };
            changes.then(unit).ok_or(ObservationsError::Constant(at))
        };
        let units: Vec<Vec<f64>> = variables
            .iter()
            .enumerate()
            .map(scaled)
            .collect::<Result<_, _>>()?;
        let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let rows = units
            .iter()
            .flat_map(|a| units.iter().map(|b| product(a, b)));
        Ok(Self {
            len: units.len(),
            samples: samples as f64,
            correlations: rows.collect(),
            threshold,
        })
    }

    /// Number of variables.
    #[must_use]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether there are no variables. This is never so.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Correlation of `a` and `b` that is left once the variables in `given` are known, or `None`
    /// if these fix one of the two.
    #[must_use]
    pub fn partial(&self, a: usize, b: usize, given: &[usize]) -> Option<f64> {
        /// Share of the variance below which a variable counts as fixed by others.
        const FIXED: f64 = 1e-13;
        // Eliminate the given variables from the matrix of all correlations.
        let places: Vec<usize> = given.iter().copied().chain([a, b]).collect();
        let n = places.len();
        let mut matrix: Vec<f64> = places
            .iter()
            .flat_map(|row| {
                places
                    .iter()
                    .map(move |column| self.correlations[row * self.len + column])
            })
            .collect();
        for step in 0..given.len() {
            // The largest variance first. One that others fix adds nothing.
            let pivot = (step..given.len())
                .max_by(|x, y| matrix[x * n + x].total_cmp(&matrix[y * n + y]))?;
            if matrix[pivot * n + pivot] <= FIXED {
                break;
            }
            if pivot != step {
                (0..n).for_each(|k| matrix.swap(pivot * n + k, step * n + k));
                (0..n).for_each(|k| matrix.swap(k * n + pivot, k * n + step));
            }
            for row in step + 1..n {
                let factor = matrix[row * n + step] / matrix[step * n + step];
                for column in step..n {
                    matrix[row * n + column] -= factor * matrix[step * n + column];
                }
            }
        }
        let [x, y] = [n - 2, n - 1];
        let [vx, vy] = [x, y].map(|k| matrix[k * n + k]);
        (vx > FIXED && vy > FIXED).then(|| (matrix[x * n + y] / (vx * vy).sqrt()).clamp(-1., 1.))
    }
}

impl Independence for Observations {
    fn independent(&self, a: usize, b: usize, given: &[usize]) -> bool {
        let Some(correlation) = self.partial(a, b, given) else {
            return true;
        };
        let freedom = self.samples - given.len() as f64 - 3.;
        // Too few samples to tell.
        freedom <= 0. || correlation.atanh().abs() * freedom.sqrt() <= self.threshold
    }
}
