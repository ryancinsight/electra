//! Linear electromechanics of a bimorph: sensing, capacitance and its equivalent circuit.
//!
//! Per unit length of the beam, the terminal charge `q` and the bending moment `M`
//! follow from the terminal voltage `V` and the curvature `kappa`:
//!
//! ```text
//! M = (YI) kappa - G V,        q = C' V + G kappa
//! ```
//!
//! The same coupling `G(s) = Y_p b d_31 (t_s + t_p)` of a pair of layers in parallel
//! appears in both, so the charge per tip force equals the tip displacement per volt.
//! `C'` is the capacitance at constant curvature, with the permittivity
//! `eps (1 - k^2)`. In [`Wiring::Series`] each layer takes half the voltage and both
//! carry the same charge: `G` halves and `C'` falls to a quarter.
//!
//! The bending modes of the shorted beam are the motional branches of a
//! Butterworth–Van Dyke circuit, which [`Bender::bvd`] returns. [`BenderMode`] also
//! holds the mechanical port: the tip moves with the motional current over the force
//! factor, and a tip force acts like a voltage in series with the branch.
//!
//! The modes come from 200 cubic beam elements. For a uniform beam the frequency is
//! exact within 1e-9 for the first mode and 1e-7 for the fifth, modal masses and force
//! factors within 1e-7. The limits of [`beam`](super::beam) apply. The substrate
//! carries no field, shear and rotary inertia of the beam are neglected, and the
//! vibration is small.
use super::{
    BvdLoad, MotionalBranch,
    beam::{BeamError, BeamSolution, Bimorph, ElectricalDrive},
};
use crate::{
    Capacitance, Dimensionless, ElectricPotential, Force, Frequency, Permittivity, Torque,
    pdn::BankError,
};
use aequitas::systems::si::quantities::{
    ElectricCharge, Mass, MassDensity, MomentOfInertia, SpringStiffness,
};
use std::ops::Div;

/// Force per volt, equal to the motional current per velocity.
pub type ForceFactor = <Force as Div<ElectricPotential>>::Output;

/// Connection of the two piezoelectric layers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Wiring {
    /// Outer electrodes only. Each layer takes half the terminal voltage.
    Series,
    /// Outer electrodes against the substrate. Each layer takes the full voltage.
    Parallel,
}

/// Rigid mass at the free end.
#[derive(Clone, Copy, Debug, Default)]
pub struct TipMass {
    /// Mass.
    pub mass: Mass,
    /// Moment of inertia about the tip for bending.
    pub inertia: MomentOfInertia,
}

/// Material, wiring and tip mass of a [`Bender`].
#[derive(Clone, Copy, Debug)]
pub struct BenderSpec {
    /// Permittivity of the piezoelectric layers at constant stress.
    pub permittivity: Permittivity,
    /// Density of the piezoelectric layers.
    pub piezo_density: MassDensity,
    /// Density of the substrate.
    pub substrate_density: MassDensity,
    /// Connection of the layers.
    pub wiring: Wiring,
    /// Mass at the free end.
    pub tip: TipMass,
}

/// Failure of the beam model or of its equivalent circuit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BenderError {
    /// The beam or its material is invalid.
    Beam(BeamError),
    /// A mode has no representable motional branch.
    Port(BankError),
}
impl From<BeamError> for BenderError {
    fn from(error: BeamError) -> Self {
        Self::Beam(error)
    }
}
impl From<BankError> for BenderError {
    fn from(error: BankError) -> Self {
        Self::Port(error)
    }
}
impl core::fmt::Display for BenderError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Beam(error) => error.fmt(f),
            Self::Port(error) => error.fmt(f),
        }
    }
}
impl std::error::Error for BenderError {}

/// One bending mode of the shorted beam, seen from the electrodes and from the tip.
#[derive(Clone, Copy, Debug, Default)]
pub struct BenderMode {
    /// Motional branch between the electrodes.
    pub branch: MotionalBranch,
    /// Resonance with shorted electrodes.
    pub frequency: Frequency,
    /// Mass that moves with the velocity of the tip.
    pub mass: Mass,
    /// Stiffness against a tip force in the shape of this mode.
    pub stiffness: SpringStiffness,
    /// Tip force per volt, and motional current per tip velocity. A tip force `F`
    /// acts like a voltage `F / force_factor` in series with the branch.
    pub force_factor: ForceFactor,
}

/// A [`Bimorph`] as a two-way transducer.
///
/// ```
/// use electra_ac::{Dimensionless, ElasticModulus, Force, Length, LengthPerElectricPotential};
/// use electra_ac::{Permittivity, Torque};
/// use electra_ac::piezo::{Bender, BenderSpec, TipMass, Wiring, beam::{Bimorph, BimorphSpec, Taper}};
/// use aequitas::systems::si::quantities::MassDensity;
/// let mm = |v: f64| Length::from_base(v * 1e-3);
/// let beam = Bimorph::new(BimorphSpec { length: mm(50.8), width: mm(31.8),
///     piezo_modulus: ElasticModulus::from_base(66e9), substrate_modulus: ElasticModulus::from_base(105e9),
///     piezo_strain_coefficient: LengthPerElectricPotential::from_base(190e-12),
///     piezo_layer_root: mm(0.26), substrate_root: mm(0.14),
///     piezo_taper: Taper::Uniform, substrate_taper: Taper::Uniform })?;
/// let bender = Bender::new(beam, BenderSpec { permittivity: Permittivity::from_base(15.66e-9),
///     piezo_density: MassDensity::from_base(7800.), substrate_density: MassDensity::from_base(9000.),
///     wiring: Wiring::Series, tip: TipMass::default() })?;
/// let first = bender.mode(0, Dimensionless::from_base(60.))?;
/// assert!((first.frequency.into_base() - 119.88).abs() < 0.01);
/// // One newton at the tip of the open sensor.
/// let volts = bender.open_circuit_voltage(Force::from_base(1.), Torque::default());
/// assert!((volts.into_base() + 41.93).abs() < 0.01);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct Bender {
    beam: Bimorph,
    wiring: Wiring,
    /// Capacitance at constant curvature.
    clamped: f64,
    /// Charge per volt, tip force and tip moment through bending.
    compliant: f64,
    per_force: f64,
    per_moment: f64,
    elements: Vec<Element>,
    /// Mass at the tip, and inertia over the element length squared.
    tip: [f64; 2],
}

/// Elements of the dynamic model.
const ELEMENTS: usize = 200;

/// Cubic beam element between two nodes, each with its displacement and its slope times
/// the element length.
///
/// The curvature of a cubic is linear in the position `xi` along the element, so three
/// moments of the rigidity hold its stiffness and two of the coupling its charge. The
/// mass per length is kept at the Gauss points.
#[derive(Clone, Copy, Debug, Default)]
struct Element {
    rigidity: [f64; 3],
    coupling: [f64; 2],
    line: [f64; 4],
}

/// Displacement and scaled slope at both ends.
type Ends = [f64; 4];

impl Element {
    /// Value at `xi = 0` and slope of the curvature, times the element length squared.
    fn curvature([w1, t1, w2, t2]: Ends) -> [f64; 2] {
        let rise = w2 - w1;
        [6. * rise - 4. * t1 - 2. * t2, 6. * (t1 + t2) - 12. * rise]
    }

    /// Displacement at the Gauss points.
    fn displacement(x: Ends) -> [f64; 4] {
        SHAPES.map(|shape| shape[0] * x[0] + shape[1] * x[1] + shape[2] * x[2] + shape[3] * x[3])
    }

    /// `M x` for the mass `M`.
    fn inertia(&self, x: Ends) -> Ends {
        let mut out = [0.; 4];
        for ((w, line), shape) in Self::displacement(x).iter().zip(self.line).zip(SHAPES) {
            for (value, n) in out.iter_mut().zip(shape) {
                *value += w * line * n;
            }
        }
        out
    }

    /// The entries of `K - shift M` in the order of [`PAIRS`].
    fn matrix(&self, shift: f64) -> [f64; 10] {
        let ([s0, s1, s2], line) = (self.rigidity, self.line.map(|m| -shift * m));
        let parts = [s0, s1, s2, line[0], line[1], line[2], line[3]];
        let mut out = [0.; 10];
        for (part, row) in parts.iter().zip(&ENTRIES) {
            for (value, entry) in out.iter_mut().zip(row) {
                *value += part * entry;
            }
        }
        out
    }

    /// Twice the strain energy, twice the kinetic energy at unit angular frequency and
    /// the charge.
    fn energies(&self, x: Ends) -> [f64; 3] {
        let ([a, b], [s0, s1, s2]) = (Self::curvature(x), self.rigidity);
        let w = Self::displacement(x);
        [
            s0 * a * a + 2. * s1 * a * b + s2 * b * b,
            w.iter().zip(self.line).map(|(w, line)| line * w * w).sum(),
            self.coupling[0] * a + self.coupling[1] * b,
        ]
    }
}

/// Symmetric two-by-two matrix as its diagonal and its off-diagonal value.
type Pivot = [f64; 3];

fn inverse([a, d, b]: Pivot) -> Pivot {
    let scale = a.abs().max(d.abs()).max(b.abs());
    if scale == 0. || !scale.is_finite() {
        return [f64::NAN; 3];
    }
    let (sa, sd, sb) = (a / scale, d / scale, b / scale);
    let determinant = sa * sd - sb * sb;
    [
        (sd / determinant) / scale,
        (sa / determinant) / scale,
        (-sb / determinant) / scale,
    ]
}

fn times([a, d, b]: Pivot, x: [f64; 2]) -> [f64; 2] {
    [a * x[0] + b * x[1], b * x[0] + d * x[1]]
}

/// Inverse pivot of a free node and its coupling to the next one, by columns.
#[derive(Clone, Copy, Default)]
struct Factor {
    inverse: Pivot,
    next: [[f64; 2]; 2],
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn negative_values([a, d, b]: Pivot) -> usize {
    let scale = a.abs().max(d.abs()).max(b.abs());
    if scale == 0. || !scale.is_finite() {
        return 0;
    }
    let (a, d, b) = (a / scale, d / scale, b / scale);
    let determinant = a * d - b * b;
    if determinant < 0. {
        1
    } else if determinant > 0. {
        if a + d < 0. { 2 } else { 0 }
    } else if a + d < 0. {
        1
    } else {
        0
    }
}

impl Bender {
    /// Prepare the static response and the beam elements. The beam takes the
    /// permittivity, see [`Bimorph::with_permittivity`].
    pub fn new(beam: Bimorph, spec: BenderSpec) -> Result<Self, BenderError> {
        let beam = beam.with_permittivity(spec.permittivity)?;
        let densities = [
            spec.piezo_density.into_base(),
            spec.substrate_density.into_base(),
        ];
        let tip = [spec.tip.mass.into_base(), spec.tip.inertia.into_base()];
        let valid = |v: &f64| v.is_finite() && *v >= 0.;
        if !(densities.iter().chain(&tip).all(valid) && densities[0] > 0.) {
            return Err(BeamError::Geometry.into());
        }
        let share = spec.wiring.coupling_share();
        let length = beam.length().into_base();
        let h = length / ELEMENTS as f64;
        let mut bender = Self {
            wiring: spec.wiring,
            clamped: 0.,
            compliant: 0.,
            per_force: 0.,
            per_moment: 0.,
            elements: vec![Element::default(); ELEMENTS],
            tip: [tip[0], tip[1] / (h * h)],
            beam,
        };
        let strain_free = bender.beam.clamped_permittivity(spec.permittivity);
        for (i, element) in bender.elements.iter_mut().enumerate() {
            for (point, (xi, weight)) in GAUSS.into_iter().enumerate() {
                let s_bar = (i as f64 + xi) / ELEMENTS as f64;
                let (section, weight) = (bender.beam.section(s_bar), weight * h);
                let rigidity = section.flexural_rigidity.into_base();
                let (piezo, substrate) = (
                    bender.beam.piezo_thickness(s_bar).into_base(),
                    bender.beam.substrate_thickness(s_bar).into_base(),
                );
                let width = bender.beam.width().into_base();
                let line = width * (2. * piezo * densities[0] + substrate * densities[1]);
                let coupling =
                    section.piezo_moment_per_field.quantity().into_base() / piezo * share;
                let arm = length * (1. - s_bar);
                bender.clamped += weight * 2. * width * strain_free / piezo * share * share;
                bender.compliant += weight * coupling * coupling / rigidity;
                bender.per_force += weight * coupling * arm / rigidity;
                bender.per_moment += weight * coupling / rigidity;
                let bend = weight * rigidity / (h * h) / (h * h);
                for (moment, power) in element.rigidity.iter_mut().zip([1., xi, xi * xi]) {
                    *moment += bend * power;
                }
                for (moment, power) in element.coupling.iter_mut().zip([1., xi]) {
                    *moment += weight * coupling / (h * h) * power;
                }
                element.line[point] = weight * line;
            }
        }
        let statics = [
            bender.clamped,
            bender.compliant,
            bender.per_force,
            bender.per_moment,
            bender.tip[0],
            bender.tip[1],
        ];
        let elements_finite = bender.elements.iter().all(|e| {
            e.rigidity
                .iter()
                .chain(&e.coupling)
                .chain(&e.line)
                .all(|v| v.is_finite())
        });
        if statics.iter().all(|v| v.is_finite()) && elements_finite {
            Ok(bender)
        } else {
            Err(BeamError::DynamicRange.into())
        }
    }

    /// The beam with the permittivity of its layers, for [`solve`](super::beam::solve).
    pub fn beam(&self) -> &Bimorph {
        &self.beam
    }

    /// Beam drive that corresponds to a terminal voltage.
    pub fn drive(&self, volts: ElectricPotential) -> ElectricalDrive {
        ElectricalDrive::VoltagePerLayer(volts * self.wiring.coupling_share())
    }

    /// Capacitance with the curvature held at zero.
    pub fn clamped_capacitance(&self) -> Capacitance {
        Capacitance::from_base(self.clamped)
    }

    /// Capacitance of the free cantilever far below its first resonance.
    pub fn free_capacitance(&self) -> Capacitance {
        Capacitance::from_base(self.clamped + self.compliant)
    }

    /// Charge that a small tip force and tip moment drive into the positive terminal of
    /// the shorted sensor. Loads are positive in the direction in which a positive
    /// voltage bends the beam.
    pub fn short_circuit_charge(&self, force: Force, moment: Torque) -> ElectricCharge {
        ElectricCharge::from_base(
            self.per_force * force.into_base() + self.per_moment * moment.into_base(),
        )
    }

    /// Voltage of the open sensor under a small tip force and tip moment.
    pub fn open_circuit_voltage(&self, force: Force, moment: Torque) -> ElectricPotential {
        let charge = self.short_circuit_charge(force, moment).into_base();
        ElectricPotential::from_base(-charge / (self.clamped + self.compliant))
    }

    /// Charge at the terminals of a beam in the shape `shape` under the voltage `volts`.
    /// It holds for finite rotation. The shape must be a solution for [`Self::beam`]
    /// with the drive [`Self::drive`] of the same voltage.
    pub fn charge(&self, shape: &BeamSolution, volts: ElectricPotential) -> ElectricCharge {
        let share = self.wiring.coupling_share();
        let layer = volts.into_base() * share;
        let bending = shape.integrate(|s_bar, moment| {
            let section = self.beam.section(s_bar);
            // Moment per volt across each layer.
            let coupling = section.piezo_moment_per_field.quantity().into_base()
                / self.beam.piezo_thickness(s_bar).into_base();
            let curvature = (moment + coupling * layer) / section.flexural_rigidity.into_base();
            coupling * share * curvature
        });
        ElectricCharge::from_base(self.clamped * volts.into_base() + bending)
    }

    /// Bending mode `index`, counted from zero, with the mechanical quality factor
    /// `quality`.
    pub fn mode(&self, index: usize, quality: Dimensionless) -> Result<BenderMode, BenderError> {
        self.solve::<1>(index, quality).map(|[mode]| mode)
    }

    /// The first `MODES` bending modes, all with the mechanical quality factor `quality`.
    /// They share the search for their frequencies and one workspace.
    pub fn modes<const MODES: usize>(
        &self,
        quality: Dimensionless,
    ) -> Result<[BenderMode; MODES], BenderError> {
        self.solve(0, quality)
    }

    /// Butterworth–Van Dyke element with the first `MODES` modes, all with the
    /// mechanical quality factor `quality`.
    ///
    /// The compliances of the higher modes join the clamped capacitance, so the
    /// low-frequency capacitance is that of the free cantilever.
    pub fn bvd<const MODES: usize>(
        &self,
        quality: Dimensionless,
    ) -> Result<BvdLoad<MODES>, BenderError> {
        let branches = self.modes::<MODES>(quality)?.map(|mode| mode.branch);
        let modal: f64 = branches.iter().map(|b| b.capacitance.into_base()).sum();
        let rest = Capacitance::from_base(self.clamped + (self.compliant - modal));
        Ok(BvdLoad::with_modes(rest, branches)?)
    }

    /// `MODES` successive modes from the mode `first`.
    fn solve<const MODES: usize>(
        &self,
        first: usize,
        quality: Dimensionless,
    ) -> Result<[BenderMode; MODES], BenderError> {
        let mut search = Search::<MODES>::new(self, first);
        let mut modes = [BenderMode::default(); MODES];
        for (i, mode) in modes.iter_mut().enumerate() {
            search.shape(i)?;
            let [raw_stiffness, raw_mass, raw_charge] = search.energies();
            let frequency = aequitas::systems::si::quantities::AngularFrequency::from_base(
                (raw_stiffness / raw_mass).sqrt(),
            )
            .frequency();
            let compliance = Capacitance::from_base(raw_charge * (raw_charge / raw_stiffness));
            let branch = MotionalBranch::resonant(compliance, frequency, quality.into_base())?;
            // Refer mechanical port quantities to the motion of the tip.
            let tip = search.shape[ELEMENTS][0];
            let (stiffness, mass, factor) = (
                raw_stiffness / tip / tip,
                raw_mass / tip / tip,
                raw_charge / tip,
            );
            *mode = BenderMode {
                branch,
                frequency,
                mass: Mass::from_base(mass),
                stiffness: SpringStiffness::from_base(stiffness),
                force_factor: ForceFactor::from_base(factor),
            };
        }
        Ok(modes)
    }

    /// Eliminate `K - shift M` from the first free node to the tip and report the
    /// factors. Returns the number of negative pivots, which is that of the modes below
    /// the shift.
    fn eliminate(&self, shift: f64, mut keep: impl FnMut(usize, Factor)) -> usize {
        let mut negative = 0;
        // Pivot of the node at the start of the element.
        let mut pivot = [0.; 3];
        for (i, element) in self.elements.iter().enumerate() {
            let [k11, k22, k21, k31, k32, k41, k42, k33, k44, k43] = element.matrix(shift);
            let end = [k33, k44, k43];
            if i == 0 {
                pivot = end;
                continue;
            }
            for (value, start) in pivot.iter_mut().zip([k11, k22, k21]) {
                *value += start;
            }
            negative += negative_values(pivot);
            let factor = Factor {
                inverse: inverse(pivot),
                next: [[k31, k32], [k41, k42]],
            };
            keep(i - 1, factor);
            let next = factor.next;
            let scaled = next.map(|column| times(factor.inverse, column));
            pivot = [
                end[0] - dot(next[0], scaled[0]),
                end[1] - dot(next[1], scaled[1]),
                end[2] - dot(next[0], scaled[1]),
            ];
        }
        pivot[0] -= shift * self.tip[0];
        pivot[1] -= shift * self.tip[1];
        let last = Factor {
            inverse: inverse(pivot),
            ..Factor::default()
        };
        keep(ELEMENTS - 1, last);
        negative + negative_values(pivot)
    }
}

/// Search for `MODES` successive modes in one workspace.
struct Search<'a, const MODES: usize> {
    bender: &'a Bender,
    first: usize,
    /// Closest shifts known below and above each squared angular frequency, with their
    /// numbers of lower modes. Every count narrows all of them.
    bounds: [[(f64, usize); 2]; MODES],
    /// Order of the lowest squared angular frequency.
    scale: f64,
    /// Factors of the free nodes.
    factors: Vec<Factor>,
    shape: Vec<[f64; 2]>,
    load: Vec<[f64; 2]>,
}

impl<'a, const MODES: usize> Search<'a, MODES> {
    fn new(bender: &'a Bender, first: usize) -> Self {
        let line: f64 = bender.elements.iter().flat_map(|e| e.line).sum();
        let rigidity = bender.beam.section(0.).flexural_rigidity.into_base();
        let length = bender.beam.length().into_base();
        Self {
            bender,
            first,
            bounds: [[(0., 0), (f64::INFINITY, usize::MAX)]; MODES],
            scale: rigidity / ((line + bender.tip[0]) * length.powi(3)),
            factors: vec![Factor::default(); ELEMENTS],
            shape: vec![[0.; 2]; ELEMENTS + 1],
            load: vec![[0.; 2]; ELEMENTS + 1],
        }
    }

    /// Count the modes below a shift and narrow the bounds of all modes.
    fn count(&mut self, shift: f64) {
        let count = self.bender.eliminate(shift, |_, _| ());
        for (i, [low, high]) in self.bounds.iter_mut().enumerate() {
            if count <= self.first + i {
                if shift > low.0 {
                    *low = (shift, count);
                }
            } else if shift < high.0 {
                *high = (shift, count);
            }
        }
    }

    /// Leave the shape of mode `first + i` at all nodes in `self.shape`, the clamp first.
    fn shape(&mut self, i: usize) -> Result<(), BenderError> {
        let index = self.first + i;
        let shift = loop {
            let [(low, below), (high, above)] = self.bounds[i];
            let middle = if high.is_finite() {
                0.5 * (low + high)
            } else {
                (4. * low).max(self.scale)
            };
            if below == index && above == index + 1 && high - low <= 0.02 * high {
                break middle;
            }
            if !middle.is_finite() || middle <= low || middle >= high {
                return Err(BeamError::DynamicRange.into());
            }
            self.count(middle);
        };
        // Inverse iteration beside the only mode in the interval gains two digits per
        // step in the shape and four in the frequency.
        let factors = &mut self.factors;
        self.bender
            .eliminate(shift, |i, factor| factors[i] = factor);
        self.shape.fill([1., 0.]);
        let mut last = 0.;
        for _ in 0..40 {
            self.step();
            let [stiffness, mass, _] = self.energies();
            let square = stiffness / mass;
            if (square - last).abs() <= 1e-9 * square {
                // The frequency has converged and the shape follows with this step.
                self.step();
                return Ok(());
            }
            last = square;
        }
        Err(BeamError::DynamicRange.into())
    }

    /// Energies and charge of the present shape. Sums over the elements keep the digits
    /// that a product with the assembled stiffness would lose.
    fn energies(&self) -> [f64; 3] {
        let mut sum = [0.; 3];
        for (element, ends) in self.bender.elements.iter().zip(self.shape.windows(2)) {
            let [[w1, t1], [w2, t2]] = [ends[0], ends[1]];
            for (sum, part) in sum.iter_mut().zip(element.energies([w1, t1, w2, t2])) {
                *sum += part;
            }
        }
        let ([mass, inertia], [w, t]) = (self.bender.tip, self.shape[ELEMENTS]);
        sum[1] += mass * w * w + inertia * t * t;
        sum
    }

    /// Replace the shape by `(K - shift M)^-1 M shape` for the shift of the factors, scaled
    /// to a largest value of one.
    fn step(&mut self) {
        let Self {
            bender,
            factors,
            shape,
            load,
            ..
        } = self;
        load[0] = [0.; 2];
        for (i, element) in bender.elements.iter().enumerate() {
            let ([w1, t1], [w2, t2]) = (shape[i], shape[i + 1]);
            let force = element.inertia([w1, t1, w2, t2]);
            load[i][0] += force[0];
            load[i][1] += force[1];
            load[i + 1] = [force[2], force[3]];
        }
        for (k, tip) in bender.tip.iter().enumerate() {
            load[ELEMENTS][k] += tip * shape[ELEMENTS][k];
        }
        for (i, factor) in factors.iter().enumerate().take(ELEMENTS - 1) {
            let solved = times(factor.inverse, load[i + 1]);
            load[i + 2][0] -= dot(factor.next[0], solved);
            load[i + 2][1] -= dot(factor.next[1], solved);
        }
        let mut later = [0.; 2];
        for (i, factor) in factors.iter().enumerate().rev() {
            let [first, second] = factor.next;
            let rest = std::array::from_fn(|k| {
                load[i + 1][k] - first[k] * later[0] - second[k] * later[1]
            });
            later = times(factor.inverse, rest);
            shape[i + 1] = later;
        }
        shape[0] = [0.; 2];
        let largest = shape.iter().fold(0_f64, |top, x| top.max(x[0].abs()));
        shape
            .iter_mut()
            .flatten()
            .for_each(|value| *value /= largest);
    }
}

impl Wiring {
    /// Part of the terminal voltage across each layer, and of the summed charge of both
    /// layers at the terminals.
    fn coupling_share(self) -> f64 {
        match self {
            Self::Series => 0.5,
            Self::Parallel => 1.,
        }
    }
}

/// Points and weights of the four-point Gauss rule on the unit interval.
const GAUSS: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872692),
    (0.33000947820757187, 0.32607257743127307),
    (0.6699905217924281, 0.32607257743127307),
    (0.9305681557970263, 0.17392742256872692),
];

/// Shape functions of a cubic element at the Gauss points.
const SHAPES: [Ends; 4] = {
    let mut shapes = [[0.; 4]; 4];
    let mut i = 0;
    while i < 4 {
        let xi = GAUSS[i].0;
        shapes[i] = [
            1. + xi * xi * (2. * xi - 3.),
            xi * (1. + xi * (xi - 2.)),
            xi * xi * (3. - 2. * xi),
            xi * xi * (xi - 1.),
        ];
        i += 1;
    }
    shapes
};

/// Entries of the symmetric element matrices: start node, coupling, end node.
const PAIRS: [(usize, usize); 10] = [
    (0, 0),
    (1, 1),
    (1, 0),
    (2, 0),
    (2, 1),
    (3, 0),
    (3, 1),
    (2, 2),
    (3, 3),
    (3, 2),
];

/// Every entry of [`PAIRS`] per rigidity moment and per mass at a Gauss point.
const ENTRIES: [[f64; 10]; 7] = {
    // Curvature at the start of the element and its slope for each displacement.
    let (start, slope) = ([-6., -4., 6., -2.], [12., 6., -12., 6.]);
    let mut entries = [[0.; 10]; 7];
    let mut i = 0;
    while i < 10 {
        let (j, k) = PAIRS[i];
        entries[0][i] = start[j] * start[k];
        entries[1][i] = start[j] * slope[k] + slope[j] * start[k];
        entries[2][i] = slope[j] * slope[k];
        let mut g = 0;
        while g < 4 {
            entries[3 + g][i] = SHAPES[g][j] * SHAPES[g][k];
            g += 1;
        }
        i += 1;
    }
    entries
};

#[cfg(test)]
mod tests {
    use super::{inverse, negative_values};

    #[test]
    fn negative_values_handles_singular_and_extreme_pivots() {
        assert_eq!(negative_values([0., -1., 0.]), 1);
        assert_eq!(negative_values([-1., 0., 0.]), 1);
        assert_eq!(negative_values([-1., -1., 1.]), 1);
        assert_eq!(negative_values([0., 0., 0.]), 0);
        assert_eq!(negative_values([1., 0., 0.]), 0);
        assert_eq!(negative_values([0., 1., 0.]), 0);
        assert_eq!(negative_values([1., 1., 1.]), 0);
        assert_eq!(negative_values([-2., -3., 1.]), 2);
        assert_eq!(negative_values([2., 3., 1.]), 0);
        assert_eq!(negative_values([1., -1., 0.]), 1);
        assert_eq!(negative_values([0., 0., 1.]), 1);
        assert_eq!(negative_values([1e200, 1e200, 1e200]), 0);
        assert_eq!(negative_values([-1e-200, -1e-200, 0.]), 2);
    }

    #[test]
    fn inverse_scales_extreme_pivots_without_overflow() {
        let inv = inverse([2e200, 3e200, 1e200]);
        // det = 5e400; inverse = [3/5, 2/5, -1/5] * 1e-200.
        assert!((inv[0] / 0.6e-200 - 1.0).abs() < 1e-14);
        assert!((inv[1] / 0.4e-200 - 1.0).abs() < 1e-14);
        assert!((inv[2] / -0.2e-200 - 1.0).abs() < 1e-14);
    }
}
