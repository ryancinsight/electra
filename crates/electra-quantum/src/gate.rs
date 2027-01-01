//! Gates and their matrices.
use aequitas::systems::si::quantities::Angle;
use eunomia::Complex64;
use std::f64::consts::FRAC_1_SQRT_2 as HALF;

/// Unitary operation on one to three qubits.
///
/// For controlled gates the target is the last qubit.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Gate {
    /// Exchange of zero and one.
    X,
    /// Half a turn about the y axis.
    Y,
    /// Opposite sign for one.
    Z,
    /// Hadamard gate.
    H,
    /// Quarter turn of the phase of one.
    S,
    /// Inverse of [`Gate::S`].
    Sdg,
    /// Eighth turn of the phase of one.
    T,
    /// Inverse of [`Gate::T`].
    Tdg,
    /// Square root of [`Gate::X`].
    Sx,
    /// Turn about the x axis.
    Rx(Angle),
    /// Turn about the y axis.
    Ry(Angle),
    /// Turn about the z axis.
    Rz(Angle),
    /// Phase of one.
    Phase(Angle),
    /// Any gate on one qubit, by rows.
    Unitary([[Complex64; 2]; 2]),
    /// Exchange of the second qubit if the first one is one.
    Cx,
    /// Opposite sign if both are one.
    Cz,
    /// Phase if both are one.
    ControlledPhase(Angle),
    /// Exchange of two qubits.
    Swap,
    /// Exchange of two qubits with a quarter turn of the phase, as from a resonant coupling.
    ISwap,
    /// Turn about zz, as from a dispersive coupling.
    Rzz(Angle),
    /// Exchange of the third qubit if the first two are one (Toffoli gate).
    Ccx,
}

const O: Complex64 = Complex64::new(0., 0.);
const I: Complex64 = Complex64::new(1., 0.);
const J: Complex64 = Complex64::new(0., 1.);

fn turn(angle: f64) -> Complex64 {
    Complex64::new(angle.cos(), angle.sin())
}

impl Gate {
    /// Number of qubits.
    #[must_use]
    pub fn qubits(&self) -> usize {
        match self {
            Self::Cx
            | Self::Cz
            | Self::ControlledPhase(_)
            | Self::Swap
            | Self::ISwap
            | Self::Rzz(_) => 2,
            Self::Ccx => 3,
            _ => 1,
        }
    }

    /// Matrix by rows. The first qubit of the gate is bit 0 of the row and of the column.
    #[must_use]
    pub fn matrix(&self) -> Vec<Complex64> {
        let real = |x| Complex64::new(x, 0.);
        let imaginary = |x| Complex64::new(0., x);
        let half = |angle: &Angle| (0.5 * angle.into_base()).sin_cos();
        // Matrix that only moves states: the row for each column.
        let moves = |rows: &[usize]| {
            let n = rows.len();
            let mut matrix = vec![O; n * n];
            (0..n).for_each(|column| matrix[rows[column] * n + column] = I);
            matrix
        };
        let diagonal = |values: &[Complex64]| {
            let n = values.len();
            let mut matrix = vec![O; n * n];
            (0..n).for_each(|k| matrix[k * n + k] = values[k]);
            matrix
        };
        match self {
            Self::X => moves(&[1, 0]),
            Self::Y => vec![O, imaginary(-1.), J, O],
            Self::Z => diagonal(&[I, real(-1.)]),
            Self::H => vec![real(HALF), real(HALF), real(HALF), real(-HALF)],
            Self::S => diagonal(&[I, J]),
            Self::Sdg => diagonal(&[I, imaginary(-1.)]),
            Self::T => diagonal(&[I, Complex64::new(HALF, HALF)]),
            Self::Tdg => diagonal(&[I, Complex64::new(HALF, -HALF)]),
            Self::Sx => {
                let [a, b] = [0.5, -0.5].map(|x| Complex64::new(0.5, x));
                vec![a, b, b, a]
            }
            Self::Rx(angle) => {
                let (s, c) = half(angle);
                vec![real(c), imaginary(-s), imaginary(-s), real(c)]
            }
            Self::Ry(angle) => {
                let (s, c) = half(angle);
                vec![real(c), real(-s), real(s), real(c)]
            }
            Self::Rz(angle) => {
                let (s, c) = half(angle);
                diagonal(&[Complex64::new(c, -s), Complex64::new(c, s)])
            }
            Self::Phase(angle) => diagonal(&[I, turn(angle.into_base())]),
            Self::Unitary(rows) => rows.iter().flatten().copied().collect(),
            Self::Cx => moves(&[0, 3, 2, 1]),
            Self::Cz => diagonal(&[I, I, I, real(-1.)]),
            Self::ControlledPhase(angle) => diagonal(&[I, I, I, turn(angle.into_base())]),
            Self::Swap => moves(&[0, 2, 1, 3]),
            Self::ISwap => {
                let mut matrix = vec![O; 16];
                matrix[0] = I;
                matrix[15] = I;
                matrix[6] = J;
                matrix[9] = J;
                matrix
            }
            Self::Rzz(angle) => {
                let (s, c) = half(angle);
                let [same, other] = [-s, s].map(|s| Complex64::new(c, s));
                diagonal(&[same, other, other, same])
            }
            Self::Ccx => moves(&[0, 1, 2, 7, 4, 5, 6, 3]),
        }
    }

    /// Whether the matrix is finite and its columns have length one and right angles.
    pub(crate) fn valid(&self) -> bool {
        let matrix = self.matrix();
        let n = 1 << self.qubits();
        (0..n).all(|a| {
            (a..n).all(|b| {
                let product = (0..n).fold(O, |sum, row| {
                    sum + matrix[row * n + a].conj() * matrix[row * n + b]
                });
                let expected = if a == b { I } else { O };
                // Not a number fails.
                (product - expected).norm_sqr() < 1e-20
            })
        })
    }
}
