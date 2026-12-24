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
    Capacitance, Dimensionless, ElectricPotential, ElectricalImpedance, Force, Frequency,
    Inductance, Permittivity, Torque, pdn::BankError,
};
use aequitas::systems::si::quantities::{
    ElectricCharge, Mass, MassDensity, MomentOfInertia, SpringStiffness,
};
use std::f64::consts::TAU;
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
#[derive(Clone, Copy, Debug)]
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
}

/// Elements of the dynamic model.
const ELEMENTS: usize = 200;

/// Stiffness and mass of one beam element for the displacement and the slope times the
/// element length at both ends, and the charge per displacement.
#[derive(Clone, Copy, Debug, Default)]
struct Element {
    stiffness: [[f64; 4]; 4],
    mass: [[f64; 4]; 4],
    charge: [f64; 4],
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
            beam,
        };
        let strain_free = bender.beam.clamped_permittivity(spec.permittivity);
        for (i, element) in bender.elements.iter_mut().enumerate() {
            for (xi, weight) in GAUSS {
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
                let shape = [
                    1. + xi * xi * (2. * xi - 3.),
                    xi * (1. + xi * (xi - 2.)),
                    xi * xi * (3. - 2. * xi),
                    xi * xi * (xi - 1.),
                ];
                let bend =
                    [12. * xi - 6., 6. * xi - 4., 6. - 12. * xi, 6. * xi - 2.].map(|v| v / (h * h));
                for j in 0..4 {
                    element.charge[j] += weight * coupling * bend[j];
                    for k in 0..4 {
                        element.stiffness[j][k] += weight * rigidity * bend[j] * bend[k];
                        element.mass[j][k] += weight * line * shape[j] * shape[k];
                    }
                }
            }
        }
        if let Some(last) = bender.elements.last_mut() {
            last.mass[2][2] += tip[0];
            last.mass[3][3] += tip[1] / (h * h);
        }
        let statics = [
            bender.clamped,
            bender.compliant,
            bender.per_force,
            bender.per_moment,
        ];
        if statics.iter().all(|v| v.is_finite()) {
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
        let bending = shape.integrate(|s_bar| {
            let moment = self.beam.section(s_bar).piezo_moment_per_field.quantity();
            moment.into_base() / self.beam.piezo_thickness(s_bar).into_base() * share
        });
        ElectricCharge::from_base(self.clamped * volts.into_base() + bending)
    }

    /// Bending mode `index`, counted from zero, with the mechanical quality factor
    /// `quality`.
    pub fn mode(&self, index: usize, quality: Dimensionless) -> Result<BenderMode, BenderError> {
        let shape = self.shape(index)?;
        let [stiffness, mass, charge] = self.energies(&shape);
        // Refer all three to the motion of the tip.
        let tip = shape[ELEMENTS][0];
        let (stiffness, mass, factor) = (stiffness / tip / tip, mass / tip / tip, charge / tip);
        let frequency = Frequency::from_base((stiffness / mass).sqrt() / TAU);
        let compliance = Capacitance::from_base(factor * factor / stiffness);
        Ok(BenderMode {
            branch: MotionalBranch::resonant(compliance, frequency, quality.into_base())?,
            frequency,
            mass: Mass::from_base(mass),
            stiffness: SpringStiffness::from_base(stiffness),
            force_factor: ForceFactor::from_base(factor),
        })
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
        let zero = MotionalBranch {
            resistance: ElectricalImpedance::default(),
            inductance: Inductance::default(),
            capacitance: Capacitance::default(),
        };
        let mut modes = [zero; MODES];
        let mut rest = self.clamped + self.compliant;
        for (index, slot) in modes.iter_mut().enumerate() {
            *slot = self.mode(index, quality)?.branch;
            rest -= slot.capacitance.into_base();
        }
        Ok(BvdLoad::with_modes(Capacitance::from_base(rest), modes)?)
    }

    /// Twice the strain energy, twice the kinetic energy at unit angular frequency and
    /// the charge of a shape. Sums over the elements keep the digits that a product with
    /// the assembled stiffness would lose.
    fn energies(&self, shape: &[[f64; 2]]) -> [f64; 3] {
        let mut sum = [0.; 3];
        for (element, ends) in self.elements.iter().zip(shape.windows(2)) {
            let x = [ends[0][0], ends[0][1], ends[1][0], ends[1][1]];
            let form = |matrix: &[[f64; 4]; 4]| -> f64 {
                matrix
                    .iter()
                    .zip(x)
                    .map(|(row, x_j)| x_j * row.iter().zip(x).map(|(m, x_k)| m * x_k).sum::<f64>())
                    .sum()
            };
            sum[0] += form(&element.stiffness);
            sum[1] += form(&element.mass);
            sum[2] += element
                .charge
                .iter()
                .zip(x)
                .map(|(g, x)| g * x)
                .sum::<f64>();
        }
        sum
    }

    /// Shape of a mode at all nodes, the clamp first.
    fn shape(&self, index: usize) -> Result<Vec<[f64; 2]>, BenderError> {
        let mut factors = vec![Factor::default(); ELEMENTS];
        // The number of negative pivots of K - s M is the number of modes below s.
        let mut shape = vec![[1., 0.]; ELEMENTS + 1];
        // Rigid motion gives the whole mass, and with it the order of the first mode.
        let [_, mass, _] = self.energies(&shape);
        let rigidity = self.beam.section(0.).flexural_rigidity.into_base();
        let length = self.beam.length().into_base();
        let (mut low, mut high) = (0., rigidity / (mass * length.powi(3)));
        while self.factor(high, &mut factors) <= index {
            low = high;
            high *= 4.;
            if !high.is_finite() {
                return Err(BeamError::DynamicRange.into());
            }
        }
        let (mut below, mut above) = (self.factor(low, &mut factors), usize::MAX);
        while below != index || above != index + 1 || high - low > 0.02 * high {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
                return Err(BeamError::DynamicRange.into());
            }
            let count = self.factor(middle, &mut factors);
            if count <= index {
                (low, below) = (middle, count);
            } else {
                (high, above) = (middle, count);
            }
        }
        // Inverse iteration beside the only mode in the interval gains two digits per
        // step in the shape and four in the frequency.
        self.factor(0.5 * (low + high), &mut factors);
        let mut load = vec![[0.; 2]; ELEMENTS + 1];
        let mut last = 0.;
        for _ in 0..40 {
            self.inverse_step(&factors, &mut shape, &mut load);
            let [stiffness, mass, _] = self.energies(&shape);
            let square = stiffness / mass;
            if (square - last).abs() <= 1e-9 * square {
                // The frequency has converged and the shape follows with this step.
                self.inverse_step(&factors, &mut shape, &mut load);
                return Ok(shape);
            }
            last = square;
        }
        Err(BeamError::DynamicRange.into())
    }

    /// Block factors of `K - shift M` without the clamp and the number of negative pivots.
    fn factor(&self, shift: f64, factors: &mut [Factor]) -> usize {
        let mut negative = 0;
        let mut carry = [[0.; 2]; 2];
        for (i, factor) in factors.iter_mut().enumerate() {
            let entry = |e: usize, j: usize, k: usize| {
                self.elements[e].stiffness[j][k] - shift * self.elements[e].mass[j][k]
            };
            // Second end of element i and first end of the next one.
            let pivot: [[f64; 2]; 2] = std::array::from_fn(|j| {
                std::array::from_fn(|k| {
                    let next = if i + 1 < ELEMENTS {
                        entry(i + 1, j, k)
                    } else {
                        0.
                    };
                    entry(i, j + 2, k + 2) + next - carry[j][k]
                })
            });
            let [[a, b], [_, d]] = pivot;
            let determinant = a * d - b * b;
            negative += if determinant < 0. {
                1
            } else if a < 0. {
                2
            } else {
                0
            };
            factor.inverse = [
                [d / determinant, -b / determinant],
                [-b / determinant, a / determinant],
            ];
            if i + 1 < ELEMENTS {
                factor.upper =
                    std::array::from_fn(|j| std::array::from_fn(|k| entry(i + 1, j, k + 2)));
                let scaled = product(factor.inverse, factor.upper);
                carry = std::array::from_fn(|j| {
                    std::array::from_fn(|k| {
                        factor.upper[0][j] * scaled[0][k] + factor.upper[1][j] * scaled[1][k]
                    })
                });
            }
        }
        negative
    }

    /// Replace a shape by `(K - shift M)^-1 M shape`, scaled to a largest value of one.
    fn inverse_step(&self, factors: &[Factor], shape: &mut [[f64; 2]], load: &mut [[f64; 2]]) {
        load.fill([0.; 2]);
        for (i, element) in self.elements.iter().enumerate() {
            let x = [shape[i][0], shape[i][1], shape[i + 1][0], shape[i + 1][1]];
            for (j, row) in element.mass.iter().enumerate() {
                load[i + j / 2][j % 2] += row.iter().zip(x).map(|(m, x)| m * x).sum::<f64>();
            }
        }
        for (i, factor) in factors.iter().enumerate().take(ELEMENTS - 1) {
            let y = apply(factor.inverse, load[i + 1]);
            for (k, value) in load[i + 2].iter_mut().enumerate() {
                *value -= factor.upper[0][k] * y[0] + factor.upper[1][k] * y[1];
            }
        }
        shape[0] = [0.; 2];
        let mut next = [0.; 2];
        for (i, factor) in factors.iter().enumerate().rev() {
            let back = apply(factor.upper, next);
            let rest = [load[i + 1][0] - back[0], load[i + 1][1] - back[1]];
            next = apply(factor.inverse, rest);
            shape[i + 1] = next;
        }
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

/// Inverse pivot and coupling to the next node of a block factorization.
#[derive(Clone, Copy, Default)]
struct Factor {
    inverse: [[f64; 2]; 2],
    upper: [[f64; 2]; 2],
}

fn apply(a: [[f64; 2]; 2], x: [f64; 2]) -> [f64; 2] {
    a.map(|row| row[0] * x[0] + row[1] * x[1])
}

fn product(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    a.map(|row| std::array::from_fn(|k| row[0] * b[0][k] + row[1] * b[1][k]))
}

/// Points and weights of the four-point Gauss rule on the unit interval.
const GAUSS: [(f64, f64); 4] = [
    (0.06943184420297371, 0.17392742256872692),
    (0.33000947820757187, 0.32607257743127307),
    (0.6699905217924281, 0.32607257743127307),
    (0.9305681557970263, 0.17392742256872692),
];
