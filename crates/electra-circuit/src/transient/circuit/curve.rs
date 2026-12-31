//! Capacitors and inductors whose value depends on their own voltage or current.
use super::CircuitError;
use crate::{
    ElectricPotential,
    semiconductor::{ChargePoint, PowerMosfet},
};
use aequitas::{
    Quantity,
    systems::si::{
        dimensions,
        quantities::{ElectricCharge, Energy},
    },
};
use std::{cmp::Ordering, collections::BinaryHeap, marker::PhantomData};

/// Stored charge or flux as a chain of straight lines through the origin.
///
/// `X` is the voltage or current of the part, `S` its slope (capacitance or
/// inductance) and `Q` what it stores (charge or flux). The slope is constant
/// between two limits, so a circuit is linear there and [`super::Run`] follows it
/// exactly from limit to limit. The stored quantity has no jump, and the energy
/// balance of a curved part holds to rounding whatever the number of pieces is.
///
/// ```
/// use electra_circuit::{Dimensionless, ElectricPotential, transient::Capacitance};
/// use electra_circuit::transient::circuit::CapacitanceCurve;
///
/// // Junction of 100 pF at zero bias, from 60 V reverse to 0.7 V forward.
/// let volt = ElectricPotential::from_base;
/// let curve = CapacitanceCurve::junction(
///     Capacitance::from_base(100e-12),
///     volt(0.8),
///     Dimensionless::from_base(0.5),
///     Dimensionless::from_base(0.5),
///     [volt(-60.), volt(0.7)],
///     24,
/// )?;
/// let there = curve.slope(volt(-39.2)).into_base();
/// assert!((there / (100e-12 / 50_f64.sqrt()) - 1.).abs() < 0.05);
/// # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct StorageCurve<X, S, Q> {
    pub(super) law: Law,
    dimensions: Dimensions<X, S, Q>,
}
type Dimensions<X, S, Q> = PhantomData<fn() -> (X, S, Q)>;
/// A voltage or current with the capacitance or inductance there.
pub type CurvePoint<X, S> = (Quantity<f64, X>, Quantity<f64, S>);
/// Charge of a capacitor over its voltage, first node positive.
pub type CapacitanceCurve = StorageCurve<
    dimensions::ElectricPotential,
    dimensions::Capacitance,
    dimensions::ElectricCharge,
>;
/// Flux of an inductor over its current, positive from its first node.
pub type InductanceCurve =
    StorageCurve<dimensions::ElectricCurrent, dimensions::Inductance, dimensions::MagneticFlux>;

/// Largest number of pieces of one curve.
const MAX_PIECES: usize = 4096;

/// One straight line of a curve, from `low` up to the start of the next.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Piece {
    low: f64,
    slope: f64,
    /// Constant parts: `stored = slope x + offset`, `energy = slope x^2 / 2 + energy`.
    offset: f64,
    energy: f64,
}

/// A curve in SI base units.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Law(Vec<Piece>);

impl Law {
    /// Pieces from the slope below the first limit and each limit with the slope above it.
    fn new(first: f64, rest: impl IntoIterator<Item = (f64, f64)>) -> Result<Self, CircuitError> {
        let mut pieces: Vec<Piece> = Vec::new();
        for (low, slope) in std::iter::once((f64::NEG_INFINITY, first)).chain(rest) {
            let valid = slope.is_finite() && slope > 0. && slope.recip().is_finite();
            // Not a number fails here as well.
            let after = pieces.last().is_none_or(|p| low > p.low && low.is_finite());
            if !(valid && after && pieces.len() < MAX_PIECES) {
                return Err(CircuitError::Component);
            }
            pieces.push(Piece {
                low,
                slope,
                offset: 0.,
                energy: 0.,
            });
        }
        // Join the lines at the limits, away from the piece that holds the origin.
        let origin = pieces.partition_point(|p| p.low <= 0.) - 1;
        let step = |from: Piece, to: Piece, at: f64| Piece {
            offset: from.offset + (from.slope - to.slope) * at,
            energy: from.energy + 0.5 * (from.slope - to.slope) * at * at,
            ..to
        };
        for k in origin + 1..pieces.len() {
            pieces[k] = step(pieces[k - 1], pieces[k], pieces[k].low);
        }
        for k in (0..origin).rev() {
            pieces[k] = step(pieces[k + 1], pieces[k], pieces[k + 1].low);
        }
        if pieces
            .iter()
            .any(|p| !(p.offset.is_finite() && p.energy.is_finite()))
        {
            return Err(CircuitError::Component);
        }
        Ok(Self(pieces))
    }

    /// Curve through `stored` at the ends of up to `count` pieces of `range`, with
    /// more pieces where the straight line misses more energy. `marks` are rising
    /// arguments at which the function has to be looked at as well, with its values.
    fn fitted(
        [from, to]: [f64; 2],
        count: usize,
        marks: &[(f64, f64)],
        mut stored: impl FnMut(f64) -> f64,
    ) -> Result<Self, CircuitError> {
        /// A stretch of the range with its values at five even points.
        struct Part {
            x: [f64; 5],
            y: [f64; 5],
            error: f64,
        }
        impl Part {
            /// Fails where the function does not rise.
            fn new(x: [f64; 5], y: [f64; 5], marks: &[(f64, f64)]) -> Result<Self, CircuitError> {
                let rises = |k: usize| y[k + 1] > y[k] || x[k + 1] <= x[k];
                if !(0..4).all(rises) {
                    return Err(CircuitError::Component);
                }
                let slope = (y[4] - y[0]) / (x[4] - x[0]);
                let missed = |most: f64, (at, value): (f64, f64)| {
                    most.max((value - y[0] - slope * (at - x[0])).abs())
                };
                let first = marks.partition_point(|m| m.0 <= x[0]);
                let last = marks.partition_point(|m| m.0 < x[4]).max(first);
                let inner = (1..4).map(|k| (x[k], y[k]));
                let inner = inner.chain(marks[first..last].iter().copied());
                let missed = inner.fold(0_f64, missed);
                // A straight stretch, or one at the resolution of the numbers, stays whole.
                let straight = missed <= 8. * f64::EPSILON * y[0].abs().max(y[4].abs());
                let flat = x.windows(2).any(|w| w[0] >= w[1]);
                let error = if straight || flat {
                    0.
                } else {
                    missed * missed / slope
                };
                Ok(Self { x, y, error })
            }
        }
        impl PartialEq for Part {
            fn eq(&self, other: &Self) -> bool {
                self.cmp(other).is_eq()
            }
        }
        impl Eq for Part {}
        impl PartialOrd for Part {
            fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
                Some(self.cmp(other))
            }
        }
        impl Ord for Part {
            fn cmp(&self, other: &Self) -> Ordering {
                self.error.total_cmp(&other.error)
            }
        }
        let width = to - from;
        if !(from.is_finite()
            && width > 0.
            && width.is_finite()
            && (1..=MAX_PIECES).contains(&count))
        {
            return Err(CircuitError::Component);
        }
        let middle = |a: f64, b: f64| a + 0.5 * (b - a);
        let center = middle(from, to);
        let x = [from, middle(from, center), center, middle(center, to), to];
        let mut parts = BinaryHeap::with_capacity(count);
        parts.push(Part::new(x, x.map(&mut stored), marks)?);
        while parts.len() < count && parts.peek().is_some_and(|p| p.error > 0.) {
            let Some(Part { x, y, .. }) = parts.pop() else {
                break;
            };
            for k in [0, 2] {
                let inner = [middle(x[k], x[k + 1]), middle(x[k + 1], x[k + 2])];
                let new = inner.map(&mut stored);
                parts.push(Part::new(
                    [x[k], inner[0], x[k + 1], inner[1], x[k + 2]],
                    [y[k], new[0], y[k + 1], new[1], y[k + 2]],
                    marks,
                )?);
            }
        }
        let mut lines: Vec<(f64, f64)> = parts
            .into_iter()
            .map(|Part { x, y, .. }| (x[0], (y[4] - y[0]) / (x[4] - x[0])))
            .collect();
        lines.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        Self::new(lines[0].1, lines.into_iter().skip(1))
    }

    /// Even curve from the part at positive arguments.
    fn mirrored(&self) -> Result<Self, CircuitError> {
        let above = || self.0.iter().filter(|p| p.low > 0.);
        let inner = self.0[self.piece(0.)].slope;
        // Going up, the slope below a mirrored limit is the one above its original.
        let first = above().next_back().map_or(inner, |p| p.slope);
        let below = above().rev().enumerate().map(|(k, p)| {
            let next = above().rev().nth(k + 1).map_or(inner, |p| p.slope);
            (-p.low, next)
        });
        Self::new(first, below.chain(above().map(|p| (p.low, p.slope))))
    }

    pub(super) fn len(&self) -> usize {
        self.0.len()
    }
    /// Piece at `x`; a limit belongs to the piece above it.
    pub(super) fn piece(&self, x: f64) -> usize {
        self.0.partition_point(|p| p.low <= x).max(1) - 1
    }
    /// Ends of a piece, infinite for the outer ones.
    pub(super) fn ends(&self, piece: usize) -> [f64; 2] {
        let high = self.0.get(piece + 1).map_or(f64::INFINITY, |p| p.low);
        [self.0[piece].low, high]
    }
    pub(super) fn slope(&self, piece: usize) -> f64 {
        self.0[piece].slope
    }
    /// Largest magnitude of a limit.
    pub(super) fn reach(&self) -> f64 {
        self.0[1..].iter().fold(0., |a, p| a.max(p.low.abs()))
    }
    /// Smallest slope of all pieces.
    pub(super) fn least(&self) -> f64 {
        self.0.iter().fold(f64::INFINITY, |a, p| a.min(p.slope))
    }
    fn stored(&self, x: f64) -> f64 {
        let p = &self.0[self.piece(x)];
        p.slope * x + p.offset
    }
    pub(super) fn energy(&self, x: f64) -> f64 {
        let p = &self.0[self.piece(x)];
        0.5 * p.slope * x * x + p.energy
    }
}

impl<X, S, Q> StorageCurve<X, S, Q> {
    fn from_law(law: Law) -> Self {
        Self {
            law,
            dimensions: PhantomData,
        }
    }

    /// Constant slopes: `first` below the lowest limit, then each limit with the
    /// slope above it. The limits rise and every slope is positive.
    pub fn steps(first: Quantity<f64, S>, rest: &[CurvePoint<X, S>]) -> Result<Self, CircuitError> {
        let rest = rest.iter().map(|(x, s)| (x.into_base(), s.into_base()));
        Law::new(first.into_base(), rest).map(Self::from_law)
    }

    /// Curve along any rising function `stored`, with its exact differences between
    /// the ends of the pieces.
    ///
    /// The pieces, at most `pieces` of them, get shorter where the function bends
    /// more. The error in between falls with the square of their number, so doubling
    /// it shows what is left. The function is looked at in the ends and three points
    /// between them of each piece, so ask for enough pieces to resolve its features.
    /// Beyond `range` the outer slopes go on. A function that does not rise from each
    /// of these points to the next returns [`CircuitError::Component`].
    pub fn fitted(
        range: [Quantity<f64, X>; 2],
        pieces: usize,
        mut stored: impl FnMut(Quantity<f64, X>) -> Quantity<f64, Q>,
    ) -> Result<Self, CircuitError> {
        let base = |x| stored(Quantity::from_base(x)).into_base();
        Law::fitted(range.map(Quantity::into_base), pieces, &[], base).map(Self::from_law)
    }

    /// Curve from slopes read at rising arguments, as a data sheet gives them, with
    /// straight lines in between. Beyond the first and the last point the slope stays.
    pub fn tabulated(points: &[CurvePoint<X, S>], pieces: usize) -> Result<Self, CircuitError> {
        let point = |k: usize| (points[k].0.into_base(), points[k].1.into_base());
        if points.len() < 2 {
            return Err(CircuitError::Component);
        }
        // Stored quantity at each point, from the first one.
        let mut sums = vec![0.];
        for k in 1..points.len() {
            let ((a, s), (b, t)) = (point(k - 1), point(k));
            let valid = b > a && s > 0. && t > 0. && (b - a).is_finite();
            if !(valid && (s + t).is_finite()) {
                return Err(CircuitError::Component);
            }
            sums.push(sums[k - 1] + 0.5 * (b - a) * (s + t));
        }
        let last = points.len() - 1;
        let stored = |x: f64| {
            let k = points
                .partition_point(|p| p.0.into_base() <= x)
                .clamp(1, last);
            let ((a, s), (b, t)) = (point(k - 1), point(k));
            let d = x - a;
            sums[k - 1] + d * (s + 0.5 * (t - s) * d / (b - a))
        };
        // Between two points the charge bends one way, so its middle shows it.
        let marks: Vec<(f64, f64)> = (1..=last)
            .flat_map(|k| {
                let (a, b) = (point(k - 1).0, point(k).0);
                [a + 0.5 * (b - a), b]
            })
            .map(|x| (x, stored(x)))
            .collect();
        let range = [point(0).0, point(last).0];
        Law::fitted(range, pieces, &marks, stored).map(Self::from_law)
    }

    /// The same curve for both signs of the argument, from its part at positive
    /// ones: a transistor pair that blocks both ways, or a core without bias.
    pub fn mirrored(&self) -> Result<Self, CircuitError> {
        self.law.mirrored().map(Self::from_law)
    }

    /// Number of pieces.
    pub fn pieces(&self) -> usize {
        self.law.len()
    }
    /// Capacitance or inductance at an argument; at a limit the one above it.
    pub fn slope(&self, at: Quantity<f64, X>) -> Quantity<f64, S> {
        Quantity::from_base(self.law.slope(self.law.piece(at.into_base())))
    }
    /// Stored charge or flux, zero at zero.
    pub fn stored(&self, at: Quantity<f64, X>) -> Quantity<f64, Q> {
        Quantity::from_base(self.law.stored(at.into_base()))
    }
    /// Stored energy, zero at zero.
    pub fn energy(&self, at: Quantity<f64, X>) -> Energy {
        Energy::from_base(self.law.energy(at.into_base()))
    }
}

impl CapacitanceCurve {
    /// Piecewise-constant capacitance segments `(v_lo, v_hi, capacitance)` covering `[from, to]`.
    pub(super) fn segments(&self, from: f64, to: f64) -> Vec<(f64, f64, f64)> {
        if !(from.is_finite() && to.is_finite() && to > from) {
            return Vec::new();
        }
        let mut out = Vec::new();
        let mut k = self.law.piece(from);
        let mut cur = from;
        while cur < to && k < self.law.len() {
            let [_, hi] = self.law.ends(k);
            let next = hi.min(to);
            if next > cur {
                out.push((cur, next, self.law.slope(k)));
            }
            cur = next;
            k += 1;
        }
        out
    }

    /// Piecewise-constant capacitance segments `(v_lo, v_hi, capacitance)` starting at `from`
    /// and extending upward (last segment has `v_hi == f64::INFINITY`).
    pub(super) fn segments_above(&self, from: f64) -> Vec<(f64, f64, f64)> {
        if !from.is_finite() {
            return Vec::new();
        }
        let mut out = Vec::new();
        let mut k = self.law.piece(from);
        let mut cur = from;
        while k < self.law.len() {
            let [_, hi] = self.law.ends(k);
            if hi > cur {
                out.push((cur, hi, self.law.slope(k)));
            }
            cur = hi;
            k += 1;
        }
        out
    }
}

impl CapacitanceCurve {
    /// Depletion capacitance of a junction, over the forward voltage: `zero_bias /
    /// (1 - v / built_in)^grading` below `forward * built_in`, and its tangent above,
    /// as SPICE does with CJO, VJ, M and FC. Diffusion charge is not included.
    ///
    /// The grading is above zero and at most one, `forward` at least zero and below one.
    pub fn junction(
        zero_bias: Quantity<f64, dimensions::Capacitance>,
        built_in: Quantity<f64, dimensions::ElectricPotential>,
        grading: crate::Dimensionless,
        forward: crate::Dimensionless,
        range: [Quantity<f64, dimensions::ElectricPotential>; 2],
        pieces: usize,
    ) -> Result<Self, CircuitError> {
        let (c, vj) = (zero_bias.into_base(), built_in.into_base());
        let (m, fc) = (grading.into_base(), forward.into_base());
        if !(c > 0. && vj > 0. && m > 0. && m <= 1. && (0. ..1.).contains(&fc)) {
            return Err(CircuitError::Component);
        }
        // Charge over `c vj` at `u = v / vj`, without cancellation near zero.
        let depletion = |u: f64| {
            let log = (-u).ln_1p();
            if m == 1. {
                -log
            } else {
                -((1. - m) * log).exp_m1() / (1. - m)
            }
        };
        let charge = |v: f64| {
            let u = v / vj;
            c * vj
                * if u <= fc {
                    depletion(u)
                } else {
                    let d = u - fc;
                    let slope = (1. - fc).powf(-m);
                    depletion(fc) + slope * d * (1. + 0.5 * m * d / (1. - fc))
                }
        };
        Law::fitted(range.map(Quantity::into_base), pieces, &[], charge).map(Self::from_law)
    }
}

impl CapacitanceCurve {
    /// Output capacitance of a power transistor that is held off with its gate at the
    /// source: the charge of its body diode and of its gate to drain capacitance over the
    /// voltage from drain to source. Place it from the drain to the source beside the
    /// switch and the diode.
    ///
    /// `peak` is the highest voltage that it blocks, negative for a P-channel part.
    ///
    /// ```
    /// use electra_circuit::{Dimensionless, ElectricCurrent, ElectricPotential};
    /// use electra_circuit::semiconductor::{
    ///     Depletion, DepletionSpec, DiodeModel, JunctionDiode, PowerMosfet, PowerMosfetSpec,
    ///     ThermodynamicTemperature,
    /// };
    /// use electra_circuit::transient::{Capacitance, circuit::CapacitanceCurve};
    ///
    /// let (volt, farad) = (ElectricPotential::from_base, Capacitance::from_base);
    /// let (one, room) = (Dimensionless::from_base, ThermodynamicTemperature::from_base(300.15));
    /// let junction = DepletionSpec {
    ///     zero_bias: farad(600e-12),
    ///     built_in: volt(0.8),
    ///     grading: one(0.45),
    ///     forward: one(0.5),
    /// };
    /// let body = JunctionDiode::new(ElectricCurrent::from_base(1e-12), one(1.), room)
    ///     .map(DiodeModel::new)
    ///     .unwrap()
    ///     .with_depletion(Depletion::new(&junction).unwrap());
    /// let spec = PowerMosfetSpec {
    ///     gate_drain: [farad(5e-12), farad(400e-12)],
    ///     ..Default::default()
    /// };
    /// let part = PowerMosfet::new(&spec, body, room).unwrap();
    /// let curve = CapacitanceCurve::output(&part, volt(100.), 32)?;
    /// let at = |v| curve.slope(volt(v)).into_base();
    /// assert!(at(0.) > 5. * at(80.));
    /// # Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
    /// ```
    pub fn output(
        part: &PowerMosfet,
        peak: ElectricPotential,
        pieces: usize,
    ) -> Result<Self, CircuitError> {
        let peak = peak.into_base();
        // The other sign turns the body diode on.
        if part.channel().sign() * peak <= 0. {
            return Err(CircuitError::Component);
        }
        let range = [peak.min(0.), peak.max(0.)].map(ElectricPotential::from_base);
        Self::fitted(range, pieces, |v| {
            let charge = |point: Option<ChargePoint>| point.map(|p| p.charge.into_base());
            let own = charge(part.drain_source_charge(v));
            let gate = charge(part.gate_drain_charge(-v));
            // Not a number is refused with the curve.
            ElectricCharge::from_base(own.zip(gate).map_or(f64::NAN, |(d, g)| d - g))
        })
    }
}

impl InductanceCurve {
    /// Core that saturates softly: the inductance falls from `unsaturated` at zero
    /// to `saturated`, `L = Ls + (Lu - Ls) / cosh^2(i / knee)`, the same for both
    /// signs. The pieces cover `peak` each way.
    pub fn saturating(
        unsaturated: Quantity<f64, dimensions::Inductance>,
        saturated: Quantity<f64, dimensions::Inductance>,
        knee: Quantity<f64, dimensions::ElectricCurrent>,
        peak: Quantity<f64, dimensions::ElectricCurrent>,
        pieces: usize,
    ) -> Result<Self, CircuitError> {
        let (full, rest) = (unsaturated.into_base(), saturated.into_base());
        let knee = knee.into_base();
        if pieces == 0
            || !(rest.is_finite()
                && full.is_finite()
                && knee.is_finite()
                && rest > 0.
                && full >= rest
                && knee > 0.)
        {
            return Err(CircuitError::Component);
        }
        let flux = |i: f64| rest * i + (full - rest) * knee * (i / knee).tanh();
        let half = pieces.div_ceil(2);
        Law::fitted([0., peak.into_base()], half, &[], flux)?
            .mirrored()
            .map(Self::from_law)
    }
}
