//! Coefficients of the integration scheme.
//!
//! It is a singly diagonally implicit Runge–Kutta scheme of order four with five implicit
//! stages, the last of which ends the step. It damps fast modes fully (L-stable). Every
//! stage solves the same matrix, because the diagonal is [`GAMMA`].
//!
//! The scheme belongs to the family of Kennedy and Carpenter, "Diagonally Implicit
//! Runge-Kutta Methods for Ordinary Differential Equations. A Review",
//! NASA/TM-2016-219173, with every stage inside the step: the free nodes are 5/8 and 19/20
//! here. The first two weights of each stage are equal. The slope of a capacitor that jumps
//! at a corner of the ideal source across it then has no effect on the states.

/// Share of the step in every implicit stage.
pub(super) const GAMMA: f64 = 0.25;
/// Number of implicit stages.
pub(super) const STAGES: usize = 5;

/// Time of each implicit stage in the step.
pub(super) const NODES: [f64; STAGES] = [0.5, NODE, 0.625, 0.95, 1.];
/// Weights of the slope at the start of the step and of those of the stages before, by
/// stage. All are parts of the step.
pub(super) const WEIGHTS: [[f64; STAGES]; STAGES] = [
    [GAMMA, 0., 0., 0., 0.],
    [A3, A3, 0., 0., 0.],
    [A4, A4, 0.528_109_216_769_114_5, 0., 0.],
    [
        A5,
        A5,
        1.208_041_894_006_346_4,
        0.436_924_890_941_539_75,
        0.,
    ],
    [
        B,
        B,
        0.286_082_656_588_661_1,
        0.550_829_263_151_170_8,
        -0.163_480_206_574_288_58,
    ],
];
/// Weights that turn the slope at the start and those of the stages into the difference from
/// an embedded solution of order three, which does without the last stage.
pub(super) const ERROR: [f64; STAGES + 1] = [
    E,
    E,
    -2.236_601_923_554_624,
    -0.100_410_392_670_700_65,
    -0.544_934_021_914_295_3,
    GAMMA,
];
/// (2 - sqrt 2) / 4
const NODE: f64 = 0.146_446_609_406_726_24;
const A3: f64 = -0.051_776_695_296_636_88;
const A4: f64 = -0.076_554_608_384_557_27;
const A5: f64 = -0.472_483_392_473_943_05;
const B: f64 = 0.038_284_143_417_228_37;
const E: f64 = 1.315_973_169_069_810_2;

#[cfg(test)]
mod tests {
    use super::*;
    use electra_ac::Complex64;

    type Vector = [f64; STAGES + 1];

    /// Weights of a stage for the start and for all stages.
    fn row(stage: usize) -> Vector {
        let mut row = [0.; STAGES + 1];
        row[..STAGES].copy_from_slice(&WEIGHTS[stage]);
        row[stage + 1] = GAMMA;
        row
    }

    fn dot(a: Vector, b: Vector) -> f64 {
        a.iter().zip(b).map(|(a, b)| a * b).sum()
    }

    /// The rows of the scheme times a vector.
    fn times(v: Vector) -> Vector {
        std::array::from_fn(|i| i.checked_sub(1).map_or(0., |i| dot(row(i), v)))
    }

    #[test]
    fn the_order_is_four_and_that_of_the_embedded_solution_three() {
        let mut nodes = [0.; STAGES + 1];
        nodes[1..].copy_from_slice(&NODES);
        let power = |n: i32| nodes.map(|c| c.powi(n));
        let product = |a: Vector| std::array::from_fn(|i| a[i] * nodes[i]);
        // Every rooted tree with up to four nodes, with its density.
        let trees = [
            (power(0), 1.),
            (power(1), 2.),
            (power(2), 3.),
            (times(nodes), 6.),
            (power(3), 4.),
            (product(times(nodes)), 8.),
            (times(power(2)), 12.),
            (times(times(nodes)), 24.),
        ];
        for (at, (tree, density)) in trees.into_iter().enumerate() {
            assert!(
                (dot(row(STAGES - 1), tree) - 1. / density).abs() < 1e-14,
                "{at}"
            );
            if at < 4 {
                assert!(dot(ERROR, tree).abs() < 1e-14, "{at}");
            }
        }
        // Each stage has order two.
        let [time, half] = [times(power(0)), times(nodes)];
        for (stage, node) in nodes.into_iter().enumerate() {
            assert!((time[stage] - node).abs() < 1e-14);
            assert!((half[stage] - node * node / 2.).abs() < 1e-14);
        }
    }

    /// Values of `x' = x z / h` after one step and of the measure of the error.
    fn step(z: Complex64) -> [Complex64; 2] {
        let one = Complex64::new(1., 0.);
        let mut slopes = [z; STAGES + 1];
        let mut x = one;
        for stage in 0..STAGES {
            let row = row(stage);
            let known = (0..=stage).fold(one, |sum, j| sum + slopes[j] * row[j]);
            x = known / (one - z * GAMMA);
            slopes[stage + 1] = x * z;
        }
        let terms = slopes.into_iter().zip(ERROR);
        let error = terms.fold(Complex64::new(0., 0.), |sum, (slope, e)| sum + slope * e);
        [x, error]
    }

    #[test]
    fn no_mode_grows_and_fast_ones_vanish() {
        for k in 0..600 {
            let z = 10_f64.powf(f64::from(k) / 100. - 2.);
            let size = step(Complex64::new(0., z))[0].norm_sqr();
            assert!(size <= 1. + 1e-12, "{z} {size}");
        }
        for part in step(Complex64::new(-1e6, 0.)) {
            assert!(part.norm_sqr() < 1e-6);
        }
        // The error is z^4 / 256 (1 - z / 4)^5, above the true one up to one radian.
        for z in [
            Complex64::new(-0.1, 0.),
            Complex64::new(-1., 0.),
            Complex64::new(0., 1.),
        ] {
            let [x, error] = step(z);
            let stage = Complex64::new(1., 0.) - z * GAMMA;
            let fifth = stage * stage * stage * stage * stage;
            let want = z * z * z * z / fifth * (1. / 256.);
            assert!((error - want).norm_sqr().sqrt() < 1e-13);
            let (sin, cos) = z.im.sin_cos();
            let exact = Complex64::new(cos, sin) * z.re.exp();
            assert!((x - exact).norm_sqr() < error.norm_sqr());
        }
    }
}
