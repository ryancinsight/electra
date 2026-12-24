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
//! The solver shoots for the one unknown `n(0) = M_0 + P x_tip` with Newton's method
//! on the exact variational equations and classical fourth-order Runge–Kutta over
//! the grid. Strong loads are ramped in increments of about one radian, each in
//! equilibrium, which keeps the solution on the branch that starts from the straight
//! beam. A step that turns the tip by more than 1.5 radians is halved. Where this
//! branch folds back and a real beam would snap, the solver returns an equilibrium
//! beyond the fold or [`BeamError::Config`]. The source papers ramp the load through
//! linearised increments instead, which leaves an error of first order in the
//! increment.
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
    /// The solver grid or load-step count is unusable, or allows too few load
    /// increments to follow the beam to this load.
    Config,
    /// The blocked-force search could not bracket a sign change of the
    /// tip displacement.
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
                "solver stations must be even and at least 4, load steps at least 1 and enough for the load"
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
/// Sign convention: a positive tip force acts in the `+w` direction and
/// a positive tip moment, voltage or field is taken with the sign that
/// produces positive curvature (positive slope growth) in the
/// formulation of the module documentation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BeamLoad {
    /// Vertical dead force at the free end.
    pub tip_force: Force,
    /// Moment applied at the free end.
    pub tip_moment: Torque,
    /// Electrical drive of the piezoelectric layers.
    pub drive: ElectricalDrive,
}

impl BeamLoad {
    fn validate(&self) -> Result<(), BeamError> {
        if !self.tip_force.into_base().is_finite() || !self.tip_moment.into_base().is_finite() {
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
    /// Largest number of load increments. The solver takes as few as the load
    /// needs and brings each into equilibrium, so this bounds the work for
    /// extreme loads and does not change the result.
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
    /// Curvature at each station.
    curvature: Vec<f64>,
    length: f64,
}

impl BeamSolution {
    /// Centreline stations from clamped end to free end.
    pub fn stations(&self) -> &[StationSample] {
        &self.stations
    }

    /// Integral of a section value times the curvature over the arc, by Simpson's rule.
    pub(super) fn integrate(&self, mut value: impl FnMut(f64) -> f64) -> f64 {
        let last = self.curvature.len() - 1;
        let sum: f64 = (0..=last)
            .map(|i| {
                let weight = match i {
                    0 => 1.,
                    _ if i == last => 1.,
                    _ if i % 2 == 1 => 4.,
                    _ => 2.,
                };
                weight * value(i as f64 / last as f64) * self.curvature[i]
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

/// Beam state along the arc: slope, moment `n`, coordinates `x` and `w`, and the
/// derivatives of slope, moment, `x` and `w` with respect to `n(0)`.
type State = [f64; 8];

/// Loads and clamp moment of an equilibrium.
#[derive(Clone, Copy)]
struct Balance {
    /// Fraction of the drive and the tip moment.
    level: f64,
    force: f64,
    /// Unknown of the shooting method, `n(0)`.
    clamp: f64,
    /// Slope and coordinates of the tip.
    phi: f64,
    x: f64,
    w: f64,
}

/// Shooting solver of one beam under one drive and tip moment. Only the tip force
/// changes between solves, so a force search reuses the section data and starts from
/// the last equilibrium.
struct Shooting {
    config: SolverConfig,
    length: f64,
    sections: Vec<[f64; 2]>,
    /// External moment at the tip.
    tip_moment: f64,
    /// Largest compliance and piezoelectric moment of any section.
    compliance: f64,
    piezo_moment: f64,
    last: Balance,
}

impl Shooting {
    fn new(beam: &Bimorph, load: &BeamLoad, config: &SolverConfig) -> Result<Self, BeamError> {
        config.validate()?;
        load.validate()?;
        let sections = sections(beam, load.drive, config.intervals);
        let largest = |i: usize| sections.iter().fold(0_f64, |top, s| top.max(s[i].abs()));
        Ok(Self {
            config: *config,
            length: beam.length,
            tip_moment: load.tip_moment.into_base(),
            compliance: largest(0),
            piezo_moment: largest(1),
            sections,
            last: Balance {
                level: 0.,
                force: 0.,
                clamp: 0.,
                phi: 0.,
                x: beam.length,
                w: 0.,
            },
        })
    }

    /// Integrate from the clamp to the tip and report every station.
    fn integrate(
        &self,
        level: f64,
        force: f64,
        clamp: f64,
        mut station: impl FnMut(usize, &State, f64),
    ) -> State {
        let h = self.length / self.config.intervals as f64;
        let slope = |[phi, n, _, _, phi_c, n_c, _, _]: State, [c, q]: [f64; 2]| -> State {
            let (sin, cos) = phi.sin_cos();
            [
                (n + level * q) * c,
                -force * cos,
                cos,
                sin,
                n_c * c,
                force * sin * phi_c,
                -sin * phi_c,
                cos * phi_c,
            ]
        };
        let ahead =
            |y: &State, h: f64, k: &State| -> State { std::array::from_fn(|i| y[i] + h * k[i]) };
        let mut y: State = [0., clamp, 0., 0., 0., 1., 0., 0.];
        station(
            0,
            &y,
            (clamp + level * self.sections[0][1]) * self.sections[0][0],
        );
        for (i, section) in self.sections.windows(3).step_by(2).enumerate() {
            let k1 = slope(y, section[0]);
            let k2 = slope(ahead(&y, 0.5 * h, &k1), section[1]);
            let k3 = slope(ahead(&y, 0.5 * h, &k2), section[1]);
            let k4 = slope(ahead(&y, h, &k3), section[2]);
            y = std::array::from_fn(|j| y[j] + h / 6. * (k1[j] + 2. * (k2[j] + k3[j]) + k4[j]));
            let [c, q] = section[2];
            station(i + 1, &y, (y[1] + level * q) * c);
        }
        y
    }

    /// Newton iteration for the clamp moment from a trial value, until a step rotates
    /// the tip by less than `tolerance` in radians. `None` if it does not settle.
    fn balance(&self, level: f64, force: f64, mut clamp: f64, tolerance: f64) -> Option<Balance> {
        let target = level * self.tip_moment;
        for _ in 0..12 {
            let end = self.integrate(level, force, clamp, |_, _, _| ());
            let [phi, n, x, w, phi_c, n_c, x_c, w_c] = end;
            let step = (target - n) / n_c;
            if !step.is_finite() {
                return None;
            }
            clamp += step;
            let rotation = phi_c.abs() + w_c.abs() / self.length + self.length * self.compliance;
            if step.abs() * rotation <= tolerance {
                // The rest of the correction is of second order in this step.
                return Some(Balance {
                    level,
                    force,
                    clamp,
                    phi: phi + step * phi_c,
                    x: x + step * x_c,
                    w: w + step * w_c,
                });
            }
        }
        None
    }

    /// Equilibrium under the full drive and tip moment and the tip force `force`.
    fn solve(&mut self, force: f64) -> Result<Balance, BeamError> {
        if !force.is_finite() {
            return Err(BeamError::Load);
        }
        let from = self.last;
        let (rise, pull) = (1. - from.level, force - from.force);
        // Increments of about one radian of rotation from the moment or the force.
        let bend = self.length * self.compliance;
        let turn = (rise * (self.tip_moment.abs() + self.piezo_moment) * bend)
            .max(pull.abs() * self.length * bend);
        if !turn.is_finite() {
            return Err(BeamError::DynamicRange);
        }
        let largest = turn.ceil().max(1.).recip();
        let (mut done, mut size) = (0., largest);
        let (mut state, mut before) = (from, None);
        for _ in 0..self.config.load_steps {
            let next = if done + size < 1. { done + size } else { 1. };
            // The end takes the exact loads, so that a repeated solve starts from them.
            let (level, force, tolerance) = if next == 1. {
                (1., force, 1e-7)
            } else {
                (from.level + next * rise, from.force + next * pull, 1e-3)
            };
            let guess = match before {
                Some((part, clamp)) => {
                    state.clamp + (state.clamp - clamp) * (next - done) / (done - part)
                }
                None => level * self.tip_moment + force * state.x,
            };
            // Other equilibria of a strong load lie several radians away.
            match self.balance(level, force, guess, tolerance) {
                Some(found) if (found.phi - state.phi).abs() < 1.5 => {
                    before = Some((done, state.clamp));
                    state = found;
                    done = next;
                    if done == 1. {
                        self.last = state;
                        return Ok(state);
                    }
                    size = (2. * size).min(largest);
                }
                _ => size *= 0.5,
            }
        }
        Err(BeamError::Config)
    }
}

/// Solve the large-deflection response of `beam` under `load` as described in the
/// module documentation. The result is the equilibrium under the whole load, to the
/// accuracy of the grid.
pub fn solve(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<BeamSolution, BeamError> {
    let mut shooting = Shooting::new(beam, load, config)?;
    let end = shooting.solve(load.tip_force.into_base())?;
    let h = beam.length / config.intervals as f64;
    let mut stations = Vec::with_capacity(config.intervals + 1);
    let mut curvature = Vec::with_capacity(config.intervals + 1);
    shooting.integrate(end.level, end.force, end.clamp, |i, state, bend| {
        curvature.push(bend);
        stations.push(StationSample {
            s: Length::from_base(i as f64 * h),
            x: Length::from_base(state[2]),
            w: Length::from_base(state[3]),
            slope: Angle::from_base(state[0]),
        });
    });
    Ok(BeamSolution {
        stations,
        curvature,
        length: beam.length,
    })
}

/// Blocked force: the tip force that holds the tip at zero vertical
/// displacement under the drive and tip moment in `load` (whose own
/// `tip_force` is ignored and treated as zero).
///
/// Found by bracketing the zero of the tip displacement, each
/// evaluation a full large-deflection solve. The blocked force opposes
/// the free displacement: it has the opposite sign of the unloaded
/// response.
pub fn blocked_force(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Force, BeamError> {
    free_and_blocked(beam, load, config).map(|(_, blocked)| Force::from_base(blocked))
}

/// Free tip displacement and blocked force in SI base units.
fn free_and_blocked(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<(f64, f64), BeamError> {
    let load = BeamLoad {
        tip_force: Force::from_base(0.0),
        ..*load
    };
    let mut shooting = Shooting::new(beam, &load, config)?;
    let free = shooting.solve(0.0)?.w;
    if free == 0.0 {
        return Ok((free, 0.0));
    }
    // Force scale of the problem: the drive moment acting over the span,
    // with the elastic tip-load scale as a floor.
    let moment = shooting.tip_moment + shooting.sections[2 * config.intervals][1];
    let scale = (moment.abs() / beam.length)
        .max(beam.section(0.0).flexural_rigidity.into_base() / (beam.length * beam.length) * 1e-3);
    let direction = -free.signum();
    let (mut lo, mut f_lo) = (0.0_f64, free);
    let mut hi = direction * scale;
    let mut f_hi = shooting.solve(hi)?.w;
    let mut expansions = 0;
    while f_hi.signum() == free.signum() && f_hi != 0.0 {
        (lo, f_lo) = (hi, f_hi);
        hi *= 4.0;
        f_hi = shooting.solve(hi)?.w;
        expansions += 1;
        if expansions > 40 || !hi.is_finite() {
            return Err(BeamError::NotBracketed);
        }
    }
    let force = root([(lo, f_lo), (hi, f_hi)], 5e-11, |force| {
        Ok(shooting.solve(force)?.w)
    })?;
    Ok((free, force))
}

/// Peak energy of the bimorph under the drive and tip moment in `load`:
/// half the product of free displacement and blocked force, the
/// single-figure actuator metric of the source papers.
pub fn peak_energy(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Energy, BeamError> {
    let (free, blocked) = free_and_blocked(beam, load, config)?;
    Ok(Energy::from_base(0.5 * (blocked * free).abs()))
}

/// Critical axial (buckling) load of the cantilever under a compressive
/// dead end load along the beam axis, from the linearised elastica
/// about the straight configuration: the load at which
/// `(YI v')' + P v = 0` with `v(0) = 0`, `v'(L) = 0` first admits a
/// nontrivial solution. For a prismatic beam this is the Euler load
/// `pi^2 (YI) / (4 L^2)`; tapering shifts it through the rigidity
/// distribution. Only the critical load is reported, not a
/// post-buckling path.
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
