//! Large-deflection model of a tapered piezoelectric bimorph cantilever.
//!
//! The beam is a symmetric sandwich: a substrate layer of thickness
//! `t_s(s)` between two piezoelectric layers of thickness `t_p(s)` each,
//! of constant width `b`, clamped at `s = 0` and free at `s = L`. Either
//! layer thickness may taper along the span (the two configurations of
//! Ray & Pandit 2026); setting both tapers uniform recovers the prismatic
//! bimorph of Pandit, Mukherjee & Ray 2024.
//!
//! # Formulation
//!
//! Kinematics are the inextensible elastica of Euler–Bernoulli theory:
//! the slope `phi(s)` obeys `kappa = dphi/ds` with `s` the arc length of
//! the deformed centreline, so rotations may be finite while strains stay
//! small. Moment equilibrium with a vertical dead tip force `P`, a tip
//! moment `M_0` and the piezoelectric eigenmoment gives, per station,
//!
//! ```text
//! (YI)(s) phi'(s) = P (x_tip - x(s)) + M_0 + M_p(s) E(s)
//! ```
//!
//! with the composite flexural rigidity and the piezoelectric moment
//! coefficient (moment per unit electric field) of the sandwich section
//!
//! ```text
//! (YI)(s) = Y_s b t_s^3 / 12 + Y_p b [ t_p^3 / 6 + t_p (t_s + t_p)^2 / 2 ]
//! M_p(s)  = Y_p b d_31 t_p (t_s + t_p)
//! ```
//!
//! Differentiating eliminates the tip position:
//!
//! ```text
//! d/ds [ (YI) phi' ] + P cos phi = d/ds [ M_p E ],   phi(0) = 0,
//! (YI)(L) phi'(L) = M_0 + M_p(L) E(L).
//! ```
//!
//! With `n = (YI) phi' - M_p E`, the moment without its piezoelectric part, the
//! problem needs no derivative of the piezoelectric moment:
//!
//! ```text
//! phi' = (n + M_p E) / (YI),   n' = -P cos phi,   phi(0) = 0,   n(L) = M_0
//! x' = cos phi,                w' = sin phi
//! ```
//!
//! The solver applies Newton's method to the state at all stations at once. Classical
//! fourth-order Runge–Kutta carries the state and its exact derivative over each
//! interval, and one sweep from the tip with one back to the clamp solves for the
//! correction. Both sweeps are stable however strong the load is, unlike shooting from
//! the clamp, whose errors grow like `exp(L sqrt(P / YI))`.
//!
//! Loads are raised from zero in as few increments as they need. The backward sweep
//! also gives the second variation of the energy, and only stable equilibria are
//! accepted. A step that is unstable, does not settle or turns the tip by more than
//! 1.5 radians is halved. The solver thus follows the stable branch from the straight
//! beam. Where this branch folds back and a real beam would snap, it returns
//! [`BeamError::Config`], or a stable equilibrium beyond the fold if one lies within
//! 1.5 radians.
//!
//! The source papers ramp the load through linearised increments instead, which leaves
//! an error of first order in the increment.
//!
//! # Electrical drive: voltage is not field
//!
//! [`ElectricalDrive`] distinguishes the two quantities a tapered
//! bimorph keeps apart. With `VoltagePerLayer(V)` the electrodes impose
//! `V` across each piezoelectric layer, so the field `E(s) = V / t_p(s)`
//! *varies along the span* wherever the piezoelectric layer tapers.
//! `UniformField(E)` holds the field itself constant. For a prismatic
//! beam the two coincide; for a tapered piezoelectric layer they give
//! materially different responses, and the physically controlled
//! quantity in an experiment is the voltage.
//!
//! # Validity regime
//!
//! Slender Euler–Bernoulli beams (span/thickness large, shear
//! deformation neglected), inextensible centreline, linear elastic and
//! linear piezoelectric constitutive behaviour (the nonlinearity is
//! purely geometric), perfect interlayer bonding, quasi-static loading,
//! constant width, symmetric layup (no bending–extension coupling), no
//! tip mass or rotary inertia. Material nonlinearity, depoling at high
//! field, dynamics and shear deformation are outside the model.
//!
//! # References
//!
//! - S. Ray, D. Pandit, "Numerical modelling of tapered piezoelectric
//!   beams undergoing large deflection", J. Intell. Mater. Syst. Struct.
//!   (2026), doi:10.1177/1045389X261512869.
//! - D. Pandit, I. Mukherjee, S. Ray, "A Simple Numerical Framework for
//!   Finite Deflection of Piezoelectric Beams", J. Aerosp. Eng. (2024),
//!   doi:10.1061/JAEEEZ.ASENG-5144 — source of the prismatic formulation,
//!   the section coefficients and the worked validation values the tests
//!   in this crate reproduce.
//! - D. J. Leo, "Engineering Analysis of Smart Material Systems"
//!   (2007) — small-deflection bimorph results used as anchors.

use aequitas::systems::si::quantities::{
    Angle, BeamFlexuralRigidity, ElasticModulus, ElectricDipoleMoment, ElectricFieldStrength,
    ElectricPotential, Energy, Force, Length, LengthPerElectricPotential, Permittivity,
    SecondMomentOfArea, Torque,
};
use core::fmt;

/// Invalid physical input, solver configuration or unrepresentable result
/// in a bimorph beam evaluation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BeamError {
    /// A length, thickness, width or material constant is not finite and positive
    /// (the substrate may have zero thickness; see
    /// [`BimorphSpec::substrate_root`]).
    Geometry,
    /// A taper ratio or sampled taper value is not finite and positive.
    Taper,
    /// A load or drive value is not finite.
    Load,
    /// The solver grid or load-step count is unusable, the grid is too coarse for the
    /// load, or the load increments do not suffice to follow the beam to this load.
    Config,
    /// Not returned any more: the blocked force is solved directly instead of
    /// bracketed.
    NotBracketed,
    /// No buckling sign change was found in the scanned load range.
    BucklingNotFound,
    /// An intermediate or final value exceeded the scalar range.
    DynamicRange,
}

impl fmt::Display for BeamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Geometry => "beam geometry and moduli must be finite and positive",
            Self::Taper => "taper values must be finite and positive",
            Self::Load => "beam loads must be finite",
            Self::Config => {
                "solver stations must be even and at least 4, load steps at least 1, both enough for the load"
            }
            Self::NotBracketed => "blocked-force search did not bracket a root",
            Self::BucklingNotFound => "no buckling load found in the scanned range",
            Self::DynamicRange => "beam arithmetic exceeded the numeric range",
        })
    }
}
impl std::error::Error for BeamError {}

/// Thickness profile of one layer along the span, as a multiplier of the
/// layer's root (clamped-end) thickness.
#[derive(Clone, Debug, PartialEq)]
pub enum Taper {
    /// Constant thickness along the span.
    Uniform,
    /// Linear variation from the root thickness to `tip_ratio` times the
    /// root thickness at the free end.
    Linear {
        /// Tip-to-root thickness ratio, finite and positive. Values below
        /// one taper towards the tip; above one flare.
        tip_ratio: f64,
    },
    /// Multipliers at evenly spaced stations from root (first) to tip
    /// (last), linearly interpolated between stations. At least two
    /// finite, positive values are required.
    Sampled(Vec<f64>),
}

impl Taper {
    /// Thickness multiplier at normalised station `s_bar` in `[0, 1]`.
    pub fn at(&self, s_bar: f64) -> f64 {
        match self {
            Self::Uniform => 1.0,
            Self::Linear { tip_ratio } => 1.0 + (tip_ratio - 1.0) * s_bar,
            Self::Sampled(values) => {
                if values.is_empty() {
                    return 1.0;
                }
                if values.len() == 1 {
                    return values[0];
                }
                let pos = s_bar.clamp(0.0, 1.0) * (values.len() - 1) as f64;
                let lo = pos.floor() as usize;
                let hi = (lo + 1).min(values.len() - 1);
                let frac = pos - lo as f64;
                values[lo] * (1.0 - frac) + values[hi] * frac
            }
        }
    }

    fn validate(&self) -> Result<(), BeamError> {
        let ok = match self {
            Self::Uniform => true,
            Self::Linear { tip_ratio } => tip_ratio.is_finite() && *tip_ratio > 0.0,
            Self::Sampled(values) => {
                values.len() >= 2 && values.iter().all(|v| v.is_finite() && *v > 0.0)
            }
        };
        if ok { Ok(()) } else { Err(BeamError::Taper) }
    }
}

/// Bending moment that a piezoelectric section develops per unit electric
/// field, in N·m²/V = C·m.
///
/// It has the dimension of a dipole moment but is a coupling coefficient of
/// the section, so it keeps its own type.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(transparent)]
pub struct PiezoMomentCoefficient(ElectricDipoleMoment);

impl PiezoMomentCoefficient {
    /// The coefficient as an SI quantity.
    pub fn quantity(self) -> ElectricDipoleMoment {
        self.0
    }

    /// Piezoelectric eigenmoment at a local electric field.
    pub fn moment(self, field: ElectricFieldStrength) -> Torque {
        self.0.torque(field)
    }
}

/// Composite section properties at one station of the bimorph.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SectionProperties {
    /// Flexural rigidity `(YI)(s)` of the sandwich section, in N·m².
    pub flexural_rigidity: BeamFlexuralRigidity,
    /// Piezoelectric moment coefficient `M_p(s)`: bending moment per
    /// unit electric field. [`PiezoMomentCoefficient::moment`] of the local
    /// field gives the piezoelectric eigenmoment at the station.
    pub piezo_moment_per_field: PiezoMomentCoefficient,
}

/// Root (clamped-end) geometry and materials of a [`Bimorph`]. Named fields
/// keep the two moduli, the two thicknesses and the two tapers from being
/// exchanged at a call site.
#[derive(Clone, Debug, PartialEq)]
pub struct BimorphSpec {
    /// Beam length from the clamp to the free end.
    pub length: Length,
    /// Beam width.
    pub width: Length,
    /// Young's modulus of the piezoelectric layers along the beam.
    pub piezo_modulus: ElasticModulus,
    /// Young's modulus of the substrate. Unused but still finite and
    /// nonnegative when the substrate thickness is zero.
    pub substrate_modulus: ElasticModulus,
    /// Transverse strain coefficient `d_31`, taken as a magnitude with the
    /// layer polarities arranged for bending. A negative value flips the
    /// bending direction.
    pub piezo_strain_coefficient: LengthPerElectricPotential,
    /// Thickness of each piezoelectric layer at the clamp.
    pub piezo_layer_root: Length,
    /// Substrate thickness at the clamp. Zero models two piezoelectric
    /// layers alone.
    pub substrate_root: Length,
    /// Thickness profile of each piezoelectric layer.
    pub piezo_taper: Taper,
    /// Thickness profile of the substrate.
    pub substrate_taper: Taper,
}

/// A symmetric piezoelectric bimorph: substrate between two piezoelectric
/// layers, each layer's thickness following its own taper.
#[derive(Clone, Debug, PartialEq)]
pub struct Bimorph {
    length: f64,
    width: f64,
    piezo_modulus: ElasticModulus,
    substrate_modulus: ElasticModulus,
    d31: f64,
    piezo_root: f64,
    substrate_root: f64,
    piezo_taper: Taper,
    substrate_taper: Taper,
    /// `k^2 / (1 - k^2)` of the layers, zero while their permittivity is unknown.
    stiffening: f64,
}

impl Bimorph {
    /// Construct a bimorph from its root geometry and material data.
    pub fn new(spec: BimorphSpec) -> Result<Self, BeamError> {
        let beam = Self {
            length: spec.length.into_base(),
            width: spec.width.into_base(),
            piezo_modulus: spec.piezo_modulus,
            substrate_modulus: spec.substrate_modulus,
            d31: spec.piezo_strain_coefficient.into_base(),
            piezo_root: spec.piezo_layer_root.into_base(),
            substrate_root: spec.substrate_root.into_base(),
            piezo_taper: spec.piezo_taper,
            substrate_taper: spec.substrate_taper,
            stiffening: 0.,
        };
        let positive = |v: f64| v.is_finite() && v > 0.0;
        if !positive(beam.length)
            || !positive(beam.width)
            || !positive(beam.piezo_modulus.into_base())
            || !positive(beam.piezo_root)
            || !beam.d31.is_finite()
            || beam.d31 == 0.0
            || !beam.substrate_modulus.into_base().is_finite()
            || beam.substrate_modulus.into_base() < 0.0
            || !beam.substrate_root.is_finite()
            || beam.substrate_root < 0.0
        {
            return Err(BeamError::Geometry);
        }
        beam.piezo_taper.validate()?;
        beam.substrate_taper.validate()?;
        Ok(beam)
    }

    /// The same beam with the permittivity of its piezoelectric layers at constant
    /// stress.
    ///
    /// The electrodes fix the mean field of a layer. Bending strains one side of the
    /// layer more than the other, and the field varies across it to keep the electric
    /// displacement uniform. This stiffens each layer against bending about its own
    /// middle by `1 / (1 - k^2)` with `k^2 = d_31^2 Y_p / eps`. The source papers take
    /// the field as uniform. For two bare layers with `k^2 = 0.15` the rigidity rises
    /// by 4 %.
    pub fn with_permittivity(mut self, permittivity: Permittivity) -> Result<Self, BeamError> {
        let coupling =
            self.d31 * self.d31 * self.piezo_modulus.into_base() / permittivity.into_base();
        if !(coupling > 0. && coupling < 1.) {
            return Err(BeamError::Geometry);
        }
        self.stiffening = coupling / (1. - coupling);
        Ok(self)
    }

    /// Beam length.
    pub fn length(&self) -> Length {
        Length::from_base(self.length)
    }

    /// Beam width.
    pub fn width(&self) -> Length {
        Length::from_base(self.width)
    }

    /// Permittivity of the layers at constant strain along the beam, in F/m, for the
    /// permittivity at constant stress.
    pub(super) fn clamped_permittivity(&self, free: Permittivity) -> f64 {
        free.into_base() - self.d31 * self.d31 * self.piezo_modulus.into_base()
    }

    /// Piezoelectric layer thickness at normalised station `s_bar`.
    pub fn piezo_thickness(&self, s_bar: f64) -> Length {
        Length::from_base(self.piezo_root * self.piezo_taper.at(s_bar.clamp(0.0, 1.0)))
    }

    /// Substrate thickness at normalised station `s_bar`.
    pub fn substrate_thickness(&self, s_bar: f64) -> Length {
        Length::from_base(self.substrate_root * self.substrate_taper.at(s_bar.clamp(0.0, 1.0)))
    }

    /// Composite section properties at normalised station `s_bar`:
    /// the flexural rigidity and piezoelectric moment coefficient of the
    /// module documentation.
    pub fn section(&self, s_bar: f64) -> SectionProperties {
        let s_bar = s_bar.clamp(0.0, 1.0);
        let tp = self.piezo_root * self.piezo_taper.at(s_bar);
        let ts = self.substrate_root * self.substrate_taper.at(s_bar);
        // Second moments of area about the shared neutral axis.
        let substrate = SecondMomentOfArea::from_base(self.width * ts.powi(3) / 12.0);
        let piezo = SecondMomentOfArea::from_base(
            self.width
                * (tp.powi(3) / 6.0 * (1.0 + self.stiffening) + tp * (ts + tp).powi(2) / 2.0),
        );
        // Each layer pushes with Y d31 E b tp at the arm (ts + tp) / 2.
        let moment = self.piezo_modulus.into_base() * self.width * self.d31 * tp * (ts + tp);
        SectionProperties {
            flexural_rigidity: self.substrate_modulus.beam_flexural_rigidity(substrate)
                + self.piezo_modulus.beam_flexural_rigidity(piezo),
            piezo_moment_per_field: PiezoMomentCoefficient(ElectricDipoleMoment::from_base(moment)),
        }
    }
}

/// How the bimorph is electrically driven. The distinction matters
/// wherever the piezoelectric layer tapers: see the module docs.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum ElectricalDrive {
    /// No applied voltage or field.
    #[default]
    Off,
    /// A voltage imposed across each piezoelectric layer; the field
    /// `E(s) = V / t_p(s)` then varies along a tapered layer.
    VoltagePerLayer(ElectricPotential),
    /// A spatially uniform electric field in the piezoelectric layers.
    UniformField(ElectricFieldStrength),
}

impl ElectricalDrive {
    /// Local electric field at a station with piezoelectric thickness `tp`.
    fn field_at(&self, tp: Length) -> ElectricFieldStrength {
        match self {
            Self::Off => ElectricFieldStrength::default(),
            Self::VoltagePerLayer(v) => *v / tp,
            Self::UniformField(e) => *e,
        }
    }

    fn validate(&self) -> Result<(), BeamError> {
        let finite = match self {
            Self::Off => true,
            Self::VoltagePerLayer(v) => v.into_base().is_finite(),
            Self::UniformField(e) => e.into_base().is_finite(),
        };
        if finite { Ok(()) } else { Err(BeamError::Load) }
    }
}

/// Combined mechanical and electrical loading of the cantilever.
///
/// Sign convention: a positive tip force acts in the `+w` direction, a
/// positive axial force is a compressive dead load acting in the `-x`
/// direction (negative is tensile), and a positive tip moment, voltage or
/// field is taken with the sign that produces positive curvature (positive
/// slope growth) in the formulation of the module documentation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BeamLoad {
    /// Vertical dead force at the free end.
    pub tip_force: Force,
    /// Compressive axial dead force at the free end (positive compresses the
    /// beam along `-x`; negative is tension along `+x`).
    pub axial_force: Force,
    /// Moment applied at the free end.
    pub tip_moment: Torque,
    /// Electrical drive of the piezoelectric layers.
    pub drive: ElectricalDrive,
}

impl BeamLoad {
    fn validate(&self) -> Result<(), BeamError> {
        if !self.tip_force.into_base().is_finite()
            || !self.axial_force.into_base().is_finite()
            || !self.tip_moment.into_base().is_finite()
        {
            return Err(BeamError::Load);
        }
        self.drive.validate()
    }
}

/// Numerical controls of the solver.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SolverConfig {
    /// Number of arc-length intervals (stations are `intervals + 1`).
    /// Must be even and at least 4. The error falls with its fourth power
    /// where the thickness is smooth.
    pub intervals: usize,
    /// Largest number of load increments, with those that had to be halved. The
    /// solver chooses the increments from the load alone and brings each into
    /// equilibrium. A load that needs more of them than this returns
    /// [`BeamError::Config`].
    pub load_steps: usize,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            intervals: 200,
            load_steps: 100,
        }
    }
}

impl SolverConfig {
    fn validate(&self) -> Result<(), BeamError> {
        if self.intervals < 4 || !self.intervals.is_multiple_of(2) || self.load_steps == 0 {
            return Err(BeamError::Config);
        }
        Ok(())
    }
}

/// One station of a solved deformed centreline.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StationSample {
    /// Arc length from the clamped end.
    pub s: Length,
    /// Horizontal coordinate of the centreline.
    pub x: Length,
    /// Vertical coordinate of the centreline (deflection).
    pub w: Length,
    /// Centreline slope angle.
    pub slope: Angle,
}

/// The deformed shape of the bimorph under a [`BeamLoad`].
#[derive(Clone, Debug, PartialEq)]
pub struct BeamSolution {
    stations: Vec<StationSample>,
    length: f64,
    /// Loads at the tip, which give the bending moment at every station.
    tip_force: f64,
    axial_force: f64,
    tip_moment: f64,
}

impl BeamSolution {
    /// Centreline stations from clamped end to free end.
    pub fn stations(&self) -> &[StationSample] {
        &self.stations
    }

    /// Integral over the arc of a function of the normalised station and the moment of
    /// the tip loads there, by Simpson's rule.
    pub(super) fn integrate(&self, mut value: impl FnMut(f64, f64) -> f64) -> f64 {
        let last = self.stations.len() - 1;
        let tip_x = self.tip_horizontal().into_base();
        let tip_w = self.tip_vertical().into_base();
        let sum: f64 = self
            .stations
            .iter()
            .enumerate()
            .map(|(i, station)| {
                let weight = match i {
                    0 => 1.,
                    _ if i == last => 1.,
                    _ if i % 2 == 1 => 4.,
                    _ => 2.,
                };
                let moment = self.tip_moment
                    + self.tip_force * (tip_x - station.x.into_base())
                    + self.axial_force * (tip_w - station.w.into_base());
                weight * value(i as f64 / last as f64, moment)
            })
            .sum();
        sum * self.length / (3. * last as f64)
    }

    /// Vertical tip displacement (the free displacement when the only
    /// load is the electrical drive).
    pub fn tip_vertical(&self) -> Length {
        Length::from_base(self.stations.last().map_or(0.0, |s| s.w.into_base()))
    }

    /// Horizontal tip coordinate; the tip shortening is
    /// `length - tip_horizontal`.
    pub fn tip_horizontal(&self) -> Length {
        Length::from_base(self.stations.last().map_or(0.0, |s| s.x.into_base()))
    }

    /// Horizontal tip shortening `L - x_tip`, the finite-deflection
    /// effect small-deflection theory misses.
    pub fn tip_shortening(&self) -> Length {
        Length::from_base(self.length - self.tip_horizontal().into_base())
    }

    /// Tip slope angle.
    pub fn tip_slope(&self) -> Angle {
        Angle::from_base(self.stations.last().map_or(0.0, |s| s.slope.into_base()))
    }
}

/// Compliance `1 / (YI)` and piezoelectric moment `M_p E` at every station and
/// halfway between neighbouring stations.
fn sections(beam: &Bimorph, drive: ElectricalDrive, intervals: usize) -> Vec<[f64; 2]> {
    let last = 2 * intervals;
    (0..=last)
        .map(|i| {
            let s_bar = i as f64 / last as f64;
            let section = beam.section(s_bar);
            let field = drive.field_at(beam.piezo_thickness(s_bar));
            [
                section.flexural_rigidity.into_base().recip(),
                section.piezo_moment_per_field.moment(field).into_base(),
            ]
        })
        .collect()
}

/// Zero of `f` in a bracket whose ends have values of opposite sign, by
/// Chandrupatla's method (Advances in Engineering Software 28, 145, 1997):
/// inverse quadratic interpolation where the last three points allow it and
/// bisection elsewhere. The result lies within `tolerance` times its size of a
/// sign change.
fn root(
    [mut a, mut b]: [(f64, f64); 2],
    tolerance: f64,
    mut f: impl FnMut(f64) -> Result<f64, BeamError>,
) -> Result<f64, BeamError> {
    let mut t = 0.5;
    for _ in 0..200 {
        let best = if a.1.abs() < b.1.abs() { a } else { b };
        // Smallest useful step as a fraction of the bracket.
        let least = 0.5 * tolerance * best.0.abs() / (b.0 - a.0).abs();
        if best.1 == 0.0 || least > 0.5 {
            return Ok(best.0);
        }
        let x = a.0 + f64::clamp(t, least, 1.0 - least) * (b.0 - a.0);
        let new = (x, f(x)?);
        // `a` is the newest point, `b` the other end and `c` the point left behind.
        let c = if new.1.signum() == a.1.signum() {
            a
        } else {
            std::mem::replace(&mut b, a)
        };
        a = new;
        let position = (a.0 - b.0) / (c.0 - b.0);
        let height = (a.1 - b.1) / (c.1 - b.1);
        let monotone =
            height * height < position && (1.0 - height) * (1.0 - height) < 1.0 - position;
        t = if monotone {
            a.1 / (b.1 - a.1) * c.1 / (b.1 - c.1)
                + (c.0 - a.0) / (b.0 - a.0) * a.1 / (c.1 - a.1) * b.1 / (c.1 - b.1)
        } else {
            0.5
        };
    }
    Ok(0.5 * (a.0 + b.0))
}

/// Slope and moment `n` at one station, and the elimination of its Newton correction:
/// `d_n = r d_phi + g + g_p d_p` here and `d_phi = a d_phi + b + b_p d_p` at the next station.
#[derive(Clone, Copy, Default)]
struct Node {
    phi: f64,
    n: f64,
    r: f64,
    g: f64,
    g_p: f64,
    a: f64,
    b: f64,
    b_p: f64,
}

/// Loads during a solution.
#[derive(Clone, Copy)]
struct Loads {
    /// Fraction of the drive and the tip moment.
    level: f64,
    /// Vertical dead tip force (`+w` direction).
    force: f64,
    /// Compressive axial dead tip force (`-x` direction).
    axial: f64,
}

/// Which scalar load parameter row 3 of `step`/`sweep` differentiates with respect to.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sensitivity {
    None,
    TipForce,
    AxialForce,
}

/// Hyperplane constraint for Keller pseudo-arc-length continuation in `(phi(L), P_ax / p_scale)`.
#[derive(Clone, Copy)]
struct ArcConstraint {
    p_scale: f64,
    pred: [f64; 2],
    tangent: [f64; 2],
}
/// Outcome of a backward sweep.
struct Sweep {
    /// Tip displacement after the correction, and its derivative to the tip force.
    tip: f64,
    compliance: f64,
    /// Free tip-slope correction at fixed parameter, and tip-slope derivative `d(phi_tip)/d(param)`.
    tip_dphi: f64,
    tip_dphi_param: f64,
    /// Negative directions of the second variation of the energy (conjugate-point count).
    unstable: u32,
}

/// Condition at the tip while the drive and the tip moment rise.
#[derive(Clone, Copy)]
enum Tip {
    /// The given vertical and axial forces rise in proportion.
    Loaded { force: f64, axial: f64 },
    /// The vertical displacement stays zero. The vertical force follows from the solution.
    Held { axial: f64 },
}

/// Loads and tip displacement of an equilibrium.
#[derive(Clone, Copy)]
struct Reached {
    loads: Loads,
    tip: f64,
}

/// Newton solver of one beam under one drive and tip moment.
struct Equilibrium {
    config: SolverConfig,
    h: f64,
    sections: Vec<[f64; 2]>,
    nodes: Vec<Node>,
    /// External moment at the tip.
    tip_moment: f64,
    /// Rotation of a linear beam by the drive and tip moment, and per tip force.
    turn: [f64; 2],
}

impl Equilibrium {
    fn new(beam: &Bimorph, load: &BeamLoad, config: &SolverConfig) -> Result<Self, BeamError> {
        config.validate()?;
        load.validate()?;
        let sections = sections(beam, load.drive, config.intervals);
        let tip_moment = load.tip_moment.into_base();
        let h = beam.length / config.intervals as f64;
        let mut turn = [0.; 2];
        for (i, [c, q]) in sections.iter().enumerate() {
            let step = if i == 0 || i + 1 == sections.len() {
                0.25
            } else {
                0.5
            };
            turn[0] += step * h * c * (tip_moment.abs() + q.abs());
            turn[1] += step * h * c * (beam.length - 0.5 * h * i as f64);
        }
        Ok(Self {
            config: *config,
            h,
            nodes: vec![Node::default(); config.intervals + 1],
            sections,
            tip_moment,
            turn,
        })
    }

    /// Runge–Kutta step over interval `i`. The first row holds the slope, the moment and
    /// the rise `w` over the interval, the others their derivatives with respect to the
    /// slope and the moment at its start and, in a fourth row, to the chosen load parameter.
    fn step<const ROWS: usize>(
        &self,
        i: usize,
        loads: Loads,
        sensitivity: Sensitivity,
    ) -> [[f64; 3]; ROWS] {
        let Loads {
            level,
            force,
            axial,
        } = loads;
        let slope = |y: &[[f64; 3]; ROWS], [c, q]: [f64; 2]| -> [[f64; 3]; ROWS] {
            let (sin, cos) = y[0][0].sin_cos();
            std::array::from_fn(|row| {
                let [phi, n, _] = y[row];
                if row == 0 {
                    return [(n + level * q) * c, -force * cos - axial * sin, sin];
                }
                let pull = if row == 3 {
                    match sensitivity {
                        Sensitivity::None => 0.,
                        Sensitivity::TipForce => cos,
                        Sensitivity::AxialForce => sin,
                    }
                } else {
                    0.
                };
                [n * c, (force * sin - axial * cos) * phi - pull, cos * phi]
            })
        };
        let ahead = |y: &[[f64; 3]; ROWS], h: f64, k: &[[f64; 3]; ROWS]| -> [[f64; 3]; ROWS] {
            std::array::from_fn(|row| std::array::from_fn(|j| y[row][j] + h * k[row][j]))
        };
        let node = &self.nodes[i];
        let mut y = [[0.; 3]; ROWS];
        y[0] = [node.phi, node.n, 0.];
        for (row, start) in y.iter_mut().skip(1).zip([[1., 0., 0.], [0., 1., 0.]]) {
            *row = start;
        }
        let (h, section) = (self.h, &self.sections[2 * i..2 * i + 3]);
        let k1 = slope(&y, section[0]);
        let k2 = slope(&ahead(&y, 0.5 * h, &k1), section[1]);
        let k3 = slope(&ahead(&y, 0.5 * h, &k2), section[1]);
        let k4 = slope(&ahead(&y, h, &k3), section[2]);
        std::array::from_fn(|row| {
            std::array::from_fn(|j| {
                y[row][j] + h / 6. * (k1[row][j] + 2. * (k2[row][j] + k3[row][j]) + k4[row][j])
            })
        })
    }

    /// Eliminate the correction of every station from the tip to the clamp. Three rows
    /// leave out the derivative to the scalar load parameter.
    fn sweep<const ROWS: usize>(&mut self, loads: Loads, sensitivity: Sensitivity) -> Sweep {
        let last = self.config.intervals;
        let (mut r, mut g) = (0., loads.level * self.tip_moment - self.nodes[last].n);
        (self.nodes[last].r, self.nodes[last].g, self.nodes[last].g_p) = (0., g, 0.);
        // Moment correction per load parameter, and the rise from here to the tip as
        // `per_slope * d_phi + tip + compliance * d_param`.
        let mut g_p = 0.;
        let (mut per_slope, mut tip, mut compliance) = (0., 0., 0.);
        let mut unstable = 0;
        for i in (0..last).rev() {
            let rows = self.step::<ROWS>(i, loads, sensitivity);
            let (end, by_phi, by_n) = (rows[0], rows[1], rows[2]);
            let by_p = rows.get(3).copied().unwrap_or_default();
            let gap = [end[0] - self.nodes[i + 1].phi, end[1] - self.nodes[i + 1].n];
            // A positive pivot means that no beam from here to the tip has a neutral
            // rotation (Jacobi's conjugate-point condition).
            let pivot = by_n[1] - r * by_n[0];
            unstable += u32::from(pivot <= 0.);
            let inverse = pivot.recip();
            g = (r * gap[0] + g - gap[1]) * inverse;
            g_p = (r * by_p[0] + g_p - by_p[1]) * inverse;
            r = (r * by_phi[0] - by_phi[1]) * inverse;
            let a = by_phi[0] + by_n[0] * r;
            let b = by_n[0] * g + gap[0];
            let b_p = by_n[0] * g_p + by_p[0];
            tip += end[2] + by_n[2] * g + per_slope * b;
            compliance += by_p[2] + by_n[2] * g_p + per_slope * b_p;
            per_slope = by_phi[2] + by_n[2] * r + per_slope * a;
            let node = &mut self.nodes[i];
            (node.r, node.g, node.g_p, node.a, node.b, node.b_p) = (r, g, g_p, a, b, b_p);
        }
        // Forward-propagate the free tip-slope correction and parameter sensitivity from clamp (d_phi = 0).
        let (mut dphi, mut dphi_p) = (0., 0.);
        for i in 0..last {
            let node = &self.nodes[i];
            dphi = node.a * dphi + node.b;
            dphi_p = node.a * dphi_p + node.b_p;
        }
        Sweep {
            tip,
            compliance,
            tip_dphi: dphi,
            tip_dphi_param: dphi_p,
            unstable,
        }
    }

    /// Apply the correction from the clamp to the tip for a parameter increment `d_param`
    /// and return the largest rotation.
    fn correct_with(&mut self, d_param: f64) -> f64 {
        let (mut turn, mut largest) = (0., 0_f64);
        for node in &mut self.nodes {
            node.phi += turn;
            node.n += node.r * turn + node.g + node.g_p * d_param;
            // `f64::max` would drop a NaN.
            if turn.abs() > largest || turn.is_nan() {
                largest = turn.abs();
            }
            turn = node.a * turn + node.b + node.b_p * d_param;
        }
        largest
    }

    /// Newton iteration at one load from the present state, until a correction rotates no
    /// station by more than `tolerance`. The remaining error is of second order in it.
    /// For a held tip the force is adjusted. Returns `None` if the iteration does not
    /// settle at a stable equilibrium.
    fn balance(&mut self, mut loads: Loads, held: bool, tolerance: f64) -> Option<Reached> {
        for _ in 0..15 {
            let sweep = if held {
                self.sweep::<4>(loads, Sensitivity::TipForce)
            } else {
                self.sweep::<3>(loads, Sensitivity::None)
            };
            // Holding the tip suppresses one unstable direction, which shows as a
            // negative compliance against the force.
            let stable =
                sweep.unstable == 0 || (held && sweep.unstable == 1 && sweep.compliance < 0.);
            if !stable {
                return None;
            }
            let d_force = if held {
                -sweep.tip / sweep.compliance
            } else {
                0.
            };
            let mut turn = self.correct_with(d_force);
            if !turn.is_finite() || !d_force.is_finite() {
                return None;
            }
            if held {
                loads.force += d_force;
                turn = turn.max((d_force * self.turn[1]).abs());
            }
            if turn <= tolerance {
                return Some(Reached {
                    loads,
                    tip: sweep.tip,
                });
            }
        }
        None
    }

    /// Follow the beam from the straight state to the full drive and tip loads.
    fn solve(&mut self, tip: Tip) -> Result<Reached, BeamError> {
        self.nodes.fill(Node::default());
        let held = matches!(tip, Tip::Held { .. });
        let axial = match tip {
            Tip::Loaded { axial, .. } | Tip::Held { axial } => axial,
        };
        // Force at the full drive. For a held tip small deflection gives the first estimate.
        let mut force = match tip {
            Tip::Loaded { force, .. } => force,
            Tip::Held { .. } => {
                let free = self.sweep::<4>(
                    Loads {
                        level: 1.,
                        force: 0.,
                        axial: 0.,
                    },
                    Sensitivity::TipForce,
                );
                -free.tip / free.compliance
            }
        };
        let bend = self.turn[0];
        let turn = bend + force.hypot(axial) * self.turn[1];
        if !turn.is_finite() {
            return Err(BeamError::DynamicRange);
        }
        // A moment turns the tip in proportion, a force ever less.
        let largest = (0.9 * MAX_TURN / bend).min(1.);
        let (mut done, mut size) = (0., largest.min(MAX_TURN / turn));
        // Slopes and moments of the last equilibrium, empty for the straight beam.
        let mut saved: Vec<[f64; 2]> = Vec::new();
        for _ in 0..self.config.load_steps {
            let level = if done + size < 1. { done + size } else { 1. };
            let loads = Loads {
                level,
                force: level * force,
                axial: level * axial,
            };
            let tolerance = if level == 1. { 1e-7 } else { 1e-3 };
            let found = self.balance(loads, held, tolerance);
            let before = saved.last().map_or(0., |state| state[0]);
            let phi = self.nodes[self.config.intervals].phi;
            match found {
                Some(found) if (phi - before).abs() <= MAX_TURN => {
                    if level == 1. {
                        return if self.resolves(found.loads) {
                            Ok(found)
                        } else {
                            Err(BeamError::Config)
                        };
                    }
                    if held {
                        force = found.loads.force / level;
                    }
                    done = level;
                    size = (2. * size).min(largest);
                    saved.clear();
                    saved.extend(self.nodes.iter().map(|node| [node.phi, node.n]));
                }
                _ => {
                    size *= 0.5;
                    for (i, node) in self.nodes.iter_mut().enumerate() {
                        [node.phi, node.n] = saved.get(i).copied().unwrap_or_default();
                    }
                }
            }
        }
        Err(BeamError::Config)
    }

    /// Whether the grid resolves the decay length `sqrt(YI / |F_tip|)` of the deformation.
    fn resolves(&self, loads: Loads) -> bool {
        let softest = self.sections.iter().fold(0_f64, |top, s| top.max(s[0]));
        self.h * self.h * loads.force.hypot(loads.axial) * softest < 1.
    }

    /// Snapshot the shape of the beam at the present state without consuming `self`.
    fn snapshot_stations(&self, loads: Loads) -> Vec<StationSample> {
        let (h, mut x, mut w) = (self.h, 0., 0.);
        self.nodes
            .iter()
            .enumerate()
            .map(|(i, node)| {
                let station = StationSample {
                    s: Length::from_base(i as f64 * h),
                    x: Length::from_base(x),
                    w: Length::from_base(w),
                    slope: Angle::from_base(node.phi),
                };
                let Some(section) = self.sections.get(2 * i..2 * i + 3) else {
                    return station;
                };
                let slope = |phi: f64, n: f64, [c, q]: [f64; 2]| {
                    let (sin, cos) = phi.sin_cos();
                    [
                        (n + loads.level * q) * c,
                        -loads.force * cos - loads.axial * sin,
                        sin,
                        cos,
                    ]
                };
                let ahead = |step: f64, k: [f64; 4]| (node.phi + step * k[0], node.n + step * k[1]);
                let k1 = slope(node.phi, node.n, section[0]);
                let (phi, n) = ahead(0.5 * h, k1);
                let k2 = slope(phi, n, section[1]);
                let (phi, n) = ahead(0.5 * h, k2);
                let k3 = slope(phi, n, section[1]);
                let (phi, n) = ahead(h, k3);
                let k4 = slope(phi, n, section[2]);
                w += h / 6. * (k1[2] + 2. * (k2[2] + k3[2]) + k4[2]);
                x += h / 6. * (k1[3] + 2. * (k2[3] + k3[3]) + k4[3]);
                station
            })
            .collect()
    }

    /// Shape of the beam in the present state.
    fn into_stations(self, loads: Loads) -> Vec<StationSample> {
        self.snapshot_stations(loads)
    }

    /// Constrained Newton solve for `(nodes, P_ax)` obeying the Keller pseudo-arc-length equation
    /// `t_alpha * (phi_tip - alpha_pred) + t_p * (P_ax / p_scale - p_pred) = 0`.
    /// Setting `tangent = [1, 0]` fixes the tip slope `phi_tip = pred[0]`;
    /// setting `tangent = [0, 1]` fixes the axial load `P_ax = pred[1] * p_scale`.
    ///
    /// Returns `Some((loads, stable, tip_dphi_daxial))` when converged.
    fn balance_arclength(
        &mut self,
        mut loads: Loads,
        arc: ArcConstraint,
        tolerance: f64,
    ) -> Option<(Loads, bool, f64)> {
        let last = self.config.intervals;
        let [alpha_pred, p_pred] = arc.pred;
        let [t_alpha, t_p] = arc.tangent;
        let p_scale = arc.p_scale;
        for _ in 0..25 {
            let sweep = self.sweep::<4>(loads, Sensitivity::AxialForce);
            let phi_tip = self.nodes[last].phi;
            let denom = t_alpha * sweep.tip_dphi_param + t_p / p_scale;
            if !denom.is_finite() || denom.abs() < 1e-30 {
                return None;
            }
            let residual = t_alpha * (phi_tip + sweep.tip_dphi - alpha_pred)
                + t_p * (loads.axial / p_scale - p_pred);
            let d_axial = -residual / denom;
            if !d_axial.is_finite() {
                return None;
            }
            let turn = self.correct_with(d_axial);
            loads.axial += d_axial;
            if !turn.is_finite() || !loads.axial.is_finite() {
                return None;
            }
            let step_err = turn.max((d_axial / p_scale).abs());
            if step_err <= tolerance {
                let verify = self.sweep::<4>(loads, Sensitivity::AxialForce);
                return Some((loads, verify.unstable == 0, verify.tip_dphi_param));
            }
        }
        None
    }
}

/// Largest rotation of the tip in one load increment, in radians.
const MAX_TURN: f64 = 1.5;

/// Solve the large-deflection response of `beam` under `load` as described in the
/// module documentation. The result is a stable equilibrium under the whole load, to
/// the accuracy of the grid.
pub fn solve(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<BeamSolution, BeamError> {
    let mut equilibrium = Equilibrium::new(beam, load, config)?;
    let loads = equilibrium
        .solve(Tip::Loaded {
            force: load.tip_force.into_base(),
            axial: load.axial_force.into_base(),
        })?
        .loads;
    Ok(BeamSolution {
        length: beam.length,
        tip_force: loads.force,
        axial_force: loads.axial,
        tip_moment: equilibrium.tip_moment,
        stations: equilibrium.into_stations(loads),
    })
}

/// Blocked force: the tip force that holds the tip at zero vertical
/// displacement under the drive and tip moment in `load` (whose own
/// `tip_force` is ignored and treated as zero).
///
/// The tip stays at zero displacement while the drive rises, and the force
/// is solved together with the shape. It opposes the free displacement: it
/// has the opposite sign of the unloaded response. A drive that would turn
/// the free tip by more than about half a turn has several such shapes. The
/// result belongs to the one that the held beam reaches, or is
/// [`BeamError::Config`] where that beam would snap.
pub fn blocked_force(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Force, BeamError> {
    let mut equilibrium = Equilibrium::new(beam, load, config)?;
    let blocked = equilibrium.solve(Tip::Held {
        axial: load.axial_force.into_base(),
    })?;
    // A beam without drive gives a zero without sign.
    Ok(Force::from_base(blocked.loads.force + 0.))
}

/// Peak energy of the bimorph under the drive and tip moment in `load`:
/// half the product of free displacement and blocked force, the
/// single-figure actuator metric of the source papers.
pub fn peak_energy(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Energy, BeamError> {
    let mut equilibrium = Equilibrium::new(beam, load, config)?;
    let axial = load.axial_force.into_base();
    let free = equilibrium.solve(Tip::Loaded { force: 0., axial })?;
    let blocked = equilibrium.solve(Tip::Held { axial })?;
    Ok(Energy::from_base(
        0.5 * (blocked.loads.force * free.tip).abs(),
    ))
}

/// Branch direction selected at a symmetric pitchfork buckling bifurcation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BucklingBranch {
    /// Positive deflection / tip slope (`+w`, `+phi`).
    #[default]
    Positive,
    /// Negative deflection / tip slope (`-w`, `-phi`).
    Negative,
}

impl BucklingBranch {
    fn sign(self) -> f64 {
        match self {
            Self::Positive => 1.0,
            Self::Negative => -1.0,
        }
    }
}

/// Configuration for pseudo-arc-length post-buckling continuation via [`post_buckling_path`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PostBucklingConfig {
    /// Underlying elastica station discretization and load-step settings.
    pub solver: SolverConfig,
    /// Target maximum compressive axial load `P_ax` (`> 0`).
    pub max_axial_load: Force,
    /// Stop bound on the tip slope magnitude `|phi(L)|`, in `(0, pi)`.
    pub max_tip_slope: Angle,
    /// Dimensionless pseudo-arc-length increment in `(phi(L), P_ax / P_cr)`.
    pub arc_step: f64,
    /// Maximum number of continuation steps.
    pub max_points: usize,
    /// Branch sign chosen at a symmetric pitchfork bifurcation (`base_load` unloaded).
    pub branch: BucklingBranch,
}

impl PostBucklingConfig {
    /// Default continuation settings targeting `max_axial_load` with a `160°` tip-slope cap.
    pub fn with_max_load(max_axial_load: Force) -> Self {
        Self {
            solver: SolverConfig::default(),
            max_axial_load,
            max_tip_slope: Angle::from_base(2.8),
            arc_step: 0.08,
            max_points: 200,
            branch: BucklingBranch::Positive,
        }
    }

    fn validate(&self) -> Result<(), BeamError> {
        self.solver.validate()?;
        let p_max = self.max_axial_load.into_base();
        let phi_max = self.max_tip_slope.into_base();
        if !(p_max.is_finite() && p_max > 0.0) {
            return Err(BeamError::Load);
        }
        if !(phi_max.is_finite()
            && phi_max > 0.0
            && phi_max < std::f64::consts::PI
            && self.arc_step.is_finite()
            && self.arc_step > 0.0
            && self.max_points > 0)
        {
            return Err(BeamError::Config);
        }
        Ok(())
    }
}

/// One equilibrium point along a post-buckling continuation path.
#[derive(Clone, Debug, PartialEq)]
pub struct PostBucklingPoint {
    /// Compressive axial load `P_ax` at this equilibrium point.
    pub axial_load: Force,
    /// Deformed elastica shape at this equilibrium point.
    pub solution: BeamSolution,
    /// Whether this equilibrium has zero Jacobi conjugate points (locally stable).
    pub stable: bool,
}

/// Traced post-buckling equilibrium path returned by [`post_buckling_path`].
#[derive(Clone, Debug, PartialEq)]
pub struct PostBucklingPath {
    /// Linearised first critical axial buckling load `P_cr` of the unloaded beam.
    pub critical_load: Force,
    /// Ordered equilibrium points along the traced branch.
    pub points: Vec<PostBucklingPoint>,
}

/// Integrate the linearised buckling eigenmode `(v(s), m(s))` at `p_cr`, normalised so `v(L) = 1`.
fn buckling_eigenmode(beam: &Bimorph, p_cr: f64, intervals: usize) -> Vec<[f64; 2]> {
    let h = beam.length / intervals as f64;
    let sections = sections(beam, ElectricalDrive::Off, intervals);
    let mut mode = Vec::with_capacity(intervals + 1);
    let (mut v, mut m) = (0.0_f64, 1.0_f64);
    mode.push([v, m]);
    for section in sections.windows(3).step_by(2) {
        let rhs = |v: f64, m: f64, [c, _]: [f64; 2]| (m * c, -p_cr * v);
        let (a1, b1) = rhs(v, m, section[0]);
        let (a2, b2) = rhs(v + 0.5 * h * a1, m + 0.5 * h * b1, section[1]);
        let (a3, b3) = rhs(v + 0.5 * h * a2, m + 0.5 * h * b2, section[1]);
        let (a4, b4) = rhs(v + h * a3, m + h * b3, section[2]);
        v += h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
        m += h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
        mode.push([v, m]);
    }
    let scale = mode.last().map_or(1.0, |end| end[0]);
    if scale != 0.0 && scale.is_finite() {
        for pair in &mut mode {
            pair[0] /= scale;
            pair[1] /= scale;
        }
    }
    mode
}

/// Trace the finite-deflection post-buckling equilibrium path under combined compressive
/// axial load and optional piezoelectric / transverse loading (`base_load`, whose own
/// `axial_force` is ignored in favour of the continuation parameter).
///
/// - When `base_load` is unloaded (`tip_force == 0`, `tip_moment == 0`, `drive == Off`),
///   the path starts at the pitchfork bifurcation `(P_cr, phi = 0)` computed by
///   [`critical_axial_load`], seeds the first buckling eigenmode on `config.branch`, and
///   follows the supercritical buckled branch via Keller pseudo-arc-length continuation.
/// - When `base_load` carries piezoelectric drive or transverse tip loads, the pitchfork
///   unfolds into a smooth primary branch starting from `P_ax = 0` and continuing smoothly
///   past `P_cr` up to `config.max_axial_load` (or `config.max_tip_slope`).
///
/// Every point on the path is checked with the exact Jacobi conjugate-point guard
/// (`unstable == 0` in the backward Riccati sweep); continuation stops cleanly if the
/// branch loses stability (e.g. a fold or snap-through bifurcation).
pub fn post_buckling_path(
    beam: &Bimorph,
    base_load: &BeamLoad,
    config: &PostBucklingConfig,
) -> Result<PostBucklingPath, BeamError> {
    config.validate()?;
    base_load.validate()?;
    let critical_load = critical_axial_load(beam, &config.solver)?;
    let p_cr = critical_load.into_base();
    let p_max = config.max_axial_load.into_base();
    let phi_max = config.max_tip_slope.into_base();

    let mut eq = Equilibrium::new(beam, base_load, &config.solver)?;
    let tip_force = base_load.tip_force.into_base();
    let tip_moment = base_load.tip_moment.into_base();
    let has_drive = match base_load.drive {
        ElectricalDrive::Off => false,
        ElectricalDrive::VoltagePerLayer(v) => v.into_base() != 0.0,
        ElectricalDrive::UniformField(e) => e.into_base() != 0.0,
    };
    let symmetric = tip_force == 0.0 && tip_moment == 0.0 && !has_drive;
    let last = config.solver.intervals;

    let make_solution = |eq: &Equilibrium, loads: Loads| BeamSolution {
        length: beam.length,
        tip_force: loads.force,
        axial_force: loads.axial,
        tip_moment: eq.tip_moment,
        stations: eq.snapshot_stations(loads),
    };

    let mut points = Vec::new();
    let mut cur_loads;
    let mut tangent: [f64; 2];

    if symmetric {
        // Point 0: the critical pitchfork bifurcation point (straight beam at P = P_cr).
        eq.nodes.fill(Node::default());
        let crit_loads = Loads {
            level: 1.0,
            force: 0.0,
            axial: p_cr,
        };
        points.push(PostBucklingPoint {
            axial_load: critical_load,
            solution: make_solution(&eq, crit_loads),
            stable: true,
        });
        if p_max <= p_cr {
            return Ok(PostBucklingPath {
                critical_load,
                points,
            });
        }

        // Seed the first post-buckled point along the linearised buckling eigenmode using
        // tip-slope-constrained Newton (`t_alpha = 1, t_p = 0`).
        let sign = config.branch.sign();
        let mode = buckling_eigenmode(beam, p_cr, last);
        let alpha_seed = sign * config.arc_step.min(0.12).min(0.5 * phi_max);
        for (node, &[v, m]) in eq.nodes.iter_mut().zip(&mode) {
            node.phi = alpha_seed * v;
            node.n = alpha_seed * m;
        }
        let seed_loads = Loads {
            level: 1.0,
            force: 0.0,
            axial: p_cr * (1.0 + 0.125 * alpha_seed * alpha_seed),
        };
        let (reached_loads, stable, dphi_dp) = eq
            .balance_arclength(
                seed_loads,
                ArcConstraint {
                    p_scale: p_cr,
                    pred: [alpha_seed, 0.0],
                    tangent: [1.0, 0.0],
                },
                1e-10,
            )
            .ok_or(BeamError::Config)?;
        if !stable || !eq.resolves(reached_loads) {
            return Err(BeamError::Config);
        }
        cur_loads = reached_loads;
        // If `p_max` already lies between `p_cr` and the seeded load, snap directly to `p_max`.
        if cur_loads.axial >= p_max {
            let (final_loads, final_stable, _) = eq
                .balance_arclength(
                    Loads {
                        axial: p_max,
                        ..cur_loads
                    },
                    ArcConstraint {
                        p_scale: p_cr,
                        pred: [0.0, p_max / p_cr],
                        tangent: [0.0, 1.0],
                    },
                    1e-10,
                )
                .ok_or(BeamError::Config)?;
            points.push(PostBucklingPoint {
                axial_load: Force::from_base(final_loads.axial),
                solution: make_solution(&eq, final_loads),
                stable: final_stable,
            });
            return Ok(PostBucklingPath {
                critical_load,
                points,
            });
        }
        points.push(PostBucklingPoint {
            axial_load: Force::from_base(cur_loads.axial),
            solution: make_solution(&eq, cur_loads),
            stable,
        });
        let raw_ta = dphi_dp * p_cr;
        let norm = raw_ta.hypot(1.0);
        let mut t = [raw_ta / norm, 1.0 / norm];
        if t[0] * sign < 0.0 {
            t = [-t[0], -t[1]];
        }
        tangent = t;
    } else {
        // Unfolded / imperfect bifurcation: start at P_ax = 0 under the full `base_load`.
        let start = eq.solve(Tip::Loaded {
            force: tip_force,
            axial: 0.0,
        })?;
        cur_loads = start.loads;
        let sw = eq.sweep::<4>(cur_loads, Sensitivity::AxialForce);
        points.push(PostBucklingPoint {
            axial_load: Force::from_base(0.0),
            solution: make_solution(&eq, cur_loads),
            stable: sw.unstable == 0,
        });
        let raw_ta = sw.tip_dphi_param * p_cr;
        let norm = raw_ta.hypot(1.0);
        // Orient initial tangent in the increasing compressive axial load direction (`t_p > 0`).
        tangent = [raw_ta / norm, 1.0 / norm];
    }

    // Keller pseudo-arc-length continuation along `(phi(L), P_ax / P_cr)`.
    let mut ds = config.arc_step;
    let ds_max = config.arc_step * 2.0;
    let ds_min = config.arc_step * 1e-4;
    let mut prev_state: Vec<[f64; 2]> = eq.nodes.iter().map(|n| [n.phi, n.n]).collect();
    let mut prev_alpha = eq.nodes[last].phi;
    let mut prev_p_bar = cur_loads.axial / p_cr;

    for _ in 0..config.max_points {
        if prev_alpha.abs() >= phi_max || cur_loads.axial >= p_max {
            break;
        }
        let mut accepted = None;
        for _ in 0..16 {
            let alpha_pred = prev_alpha + ds * tangent[0];
            let p_bar_pred = prev_p_bar + ds * tangent[1];
            let trial_loads = Loads {
                axial: p_bar_pred * p_cr,
                ..cur_loads
            };
            // Linear secant predictor in tip slope on the symmetric unloaded branch where n(L) = 0.
            if symmetric && prev_alpha.abs() > 1e-9 && alpha_pred * prev_alpha > 0.0 {
                let ratio = (alpha_pred / prev_alpha).clamp(0.5, 1.5);
                for (node, &[phi0, n0]) in eq.nodes.iter_mut().zip(&prev_state) {
                    node.phi = phi0 * ratio;
                    node.n = n0 * ratio;
                }
            }
            if let Some((next_loads, stable, dphi_dp)) = eq.balance_arclength(
                trial_loads,
                ArcConstraint {
                    p_scale: p_cr,
                    pred: [alpha_pred, p_bar_pred],
                    tangent,
                },
                1e-10,
            ) && (eq.nodes[last].phi - prev_alpha).abs() <= MAX_TURN
                && eq.resolves(next_loads)
            {
                accepted = Some((next_loads, stable, dphi_dp));
                break;
            }
            // Restore state and halve the arc-length step.
            for (node, &[phi0, n0]) in eq.nodes.iter_mut().zip(&prev_state) {
                node.phi = phi0;
                node.n = n0;
            }
            ds *= 0.5;
            if ds < ds_min {
                break;
            }
        }

        let Some((next_loads, stable, dphi_dp)) = accepted else {
            return Err(BeamError::Config);
        };

        // If this step crossed `p_max`, solve cleanly onto the exact target `p_max`, restoring
        // the accepted `next_loads` state if the snap fails so `eq.nodes` is never corrupted.
        if next_loads.axial > p_max && cur_loads.axial < p_max {
            let accepted_state: Vec<[f64; 2]> = eq.nodes.iter().map(|n| [n.phi, n.n]).collect();
            if let Some((exact_loads, exact_stable, _)) = eq.balance_arclength(
                Loads {
                    axial: p_max,
                    ..next_loads
                },
                ArcConstraint {
                    p_scale: p_cr,
                    pred: [0.0, p_max / p_cr],
                    tangent: [0.0, 1.0],
                },
                1e-10,
            ) && eq.resolves(exact_loads)
            {
                points.push(PostBucklingPoint {
                    axial_load: Force::from_base(exact_loads.axial),
                    solution: make_solution(&eq, exact_loads),
                    stable: exact_stable,
                });
                break;
            }
            for (node, &[phi0, n0]) in eq.nodes.iter_mut().zip(&accepted_state) {
                node.phi = phi0;
                node.n = n0;
            }
        }

        let next_alpha = eq.nodes[last].phi;
        let next_p_bar = next_loads.axial / p_cr;
        points.push(PostBucklingPoint {
            axial_load: Force::from_base(next_loads.axial),
            solution: make_solution(&eq, next_loads),
            stable,
        });

        // Stop cleanly if the Jacobi conjugate-point guard detects loss of stability (fold/snap).
        if !stable {
            break;
        }

        // Update unit tangent continuously along the branch.
        let mut next_t = if dphi_dp.is_finite() && (dphi_dp * p_cr).abs() < 1e12 {
            let raw_ta = dphi_dp * p_cr;
            let norm = raw_ta.hypot(1.0);
            [raw_ta / norm, 1.0 / norm]
        } else {
            [dphi_dp.signum(), 0.0]
        };
        if next_t[0] * tangent[0] + next_t[1] * tangent[1] < 0.0 {
            next_t = [-next_t[0], -next_t[1]];
        }
        tangent = next_t;
        cur_loads = next_loads;
        prev_alpha = next_alpha;
        prev_p_bar = next_p_bar;
        prev_state.clear();
        prev_state.extend(eq.nodes.iter().map(|n| [n.phi, n.n]));
        ds = (ds * 1.25).min(ds_max);
    }

    Ok(PostBucklingPath {
        critical_load,
        points,
    })
}

/// Critical axial (buckling) load of the cantilever under a compressive
/// dead end load along the beam axis, from the linearised elastica
/// about the straight configuration: the load at which
/// `(YI v')' + P v = 0` with `v(0) = 0`, `v'(L) = 0` first admits a
/// nontrivial solution. For a prismatic beam this is the Euler load
/// `pi^2 (YI) / (4 L^2)`; tapering shifts it through the rigidity
/// distribution. Use [`post_buckling_path`] to trace the finite-deflection
/// equilibrium branch beyond this load.
pub fn critical_axial_load(beam: &Bimorph, config: &SolverConfig) -> Result<Force, BeamError> {
    config.validate()?;
    let intervals = config.intervals;
    let h = beam.length / intervals as f64;
    let sections = sections(beam, ElectricalDrive::Off, intervals);
    // Determinant: integrate v' = m/(YI), m' = -P v with v(0) = 0,
    // m(0) = 1; a buckling load has m(L) = 0.
    let determinant = |p: f64| -> f64 {
        let (mut v, mut m) = (0.0_f64, 1.0_f64);
        for section in sections.windows(3).step_by(2) {
            let rhs = |v: f64, m: f64, [c, _]: [f64; 2]| (m * c, -p * v);
            let (a1, b1) = rhs(v, m, section[0]);
            let (a2, b2) = rhs(v + 0.5 * h * a1, m + 0.5 * h * b1, section[1]);
            let (a3, b3) = rhs(v + 0.5 * h * a2, m + 0.5 * h * b2, section[1]);
            let (a4, b4) = rhs(v + h * a3, m + h * b3, section[2]);
            v += h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
            m += h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
        }
        m
    };
    let scale = (sections[0][0] * beam.length * beam.length).recip();
    let mut prev_p = scale * 1e-6;
    let mut prev_d = determinant(prev_p);
    let mut probe = prev_p;
    for _ in 0..200 {
        probe *= 1.6;
        let d = determinant(probe);
        if !d.is_finite() {
            return Err(BeamError::DynamicRange);
        }
        if d == 0.0 {
            return Ok(Force::from_base(probe));
        }
        if d.signum() != prev_d.signum() {
            return root([(prev_p, prev_d), (probe, d)], 5e-13, |p| {
                Ok(determinant(p))
            })
            .map(Force::from_base);
        }
        prev_p = probe;
        prev_d = d;
        if probe > scale * 1e6 {
            break;
        }
    }
    Err(BeamError::BucklingNotFound)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn taper_sampled_empty_does_not_panic() {
        let empty = Taper::Sampled(Vec::new());
        assert_eq!(empty.at(0.0), 1.0);
        assert_eq!(empty.at(0.5), 1.0);
        assert_eq!(empty.at(1.0), 1.0);
        assert_eq!(empty.validate(), Err(BeamError::Taper));

        let single = Taper::Sampled(vec![2.5]);
        assert_eq!(single.at(0.5), 2.5);
        assert_eq!(single.validate(), Err(BeamError::Taper));

        let pair = Taper::Sampled(vec![1.0, 3.0]);
        assert_eq!(pair.at(0.5), 2.0);
        assert_eq!(pair.validate(), Ok(()));
    }
}
