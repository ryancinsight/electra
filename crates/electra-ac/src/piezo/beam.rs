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
//! The nonlinear boundary-value problem is solved exactly as in the
//! source papers: the loads are ramped in pseudo-time steps, each step
//! solves the linearised problem for the slope increment `Dphi`,
//!
//! ```text
//! d/ds [ (YI) Dphi' ] - P sin(phi) Dphi = -DP cos phi + d/ds [ D(M_p E) ],
//! Dphi(0) = 0,   (YI)(L) Dphi'(L) = DM_0 + D(M_p(L) E(L)),
//! ```
//!
//! by shooting: `Dphi = u + c v` with `u`, `v` initial-value problems
//! (particular with unit forcing data zeroed, homogeneous with unit
//! initial moment) integrated with classical fourth-order Runge–Kutta,
//! and `c` chosen to meet the tip-moment condition. Centreline
//! coordinates follow from `x' = cos phi`, `w' = sin phi` by Simpson
//! quadrature, as in the papers.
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
    ElectricPotential, Energy, Force, Length, LengthPerElectricPotential, SecondMomentOfArea,
    Torque,
};
use core::fmt;

/// Invalid physical input, solver configuration or unrepresentable result
/// in a bimorph beam evaluation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BeamError {
    /// A length, thickness, width or modulus is not finite and positive
    /// (the substrate may have zero thickness; see
    /// [`BimorphSpec::substrate_root`]).
    Geometry,
    /// A taper ratio or sampled taper value is not finite and positive.
    Taper,
    /// A load or drive value is not finite.
    Load,
    /// The solver grid or load-step count is unusable.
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
            Self::Config => "solver stations must be even and at least 4, load steps at least 1",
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

    /// Beam length.
    pub fn length(&self) -> Length {
        Length::from_base(self.length)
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
            self.width * (tp.powi(3) / 6.0 + tp * (ts + tp).powi(2) / 2.0),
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

/// Numerical controls for the pseudo-time shooting solver.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SolverConfig {
    /// Number of arc-length intervals (stations are `intervals + 1`).
    /// Must be even (Simpson quadrature) and at least 4.
    pub intervals: usize,
    /// Number of pseudo-time load increments. The source papers use
    /// 100; accuracy depends on the increment size, so raise this for
    /// strongly deflected cases.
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
}

impl BeamSolution {
    /// Centreline stations from clamped end to free end.
    pub fn stations(&self) -> &[StationSample] {
        &self.stations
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

/// Station-grid section data for one solve: rigidity, the piezoelectric
/// moment distribution `Q(s) = M_p(s) E(s)` and its arc-length
/// derivative, all at the `intervals + 1` stations.
struct Grid {
    yi: Vec<f64>,
    q: Vec<f64>,
    dq: Vec<f64>,
}

impl Grid {
    fn build(beam: &Bimorph, drive: ElectricalDrive, intervals: usize) -> Grid {
        let n = intervals + 1;
        let h_bar = 1.0 / intervals as f64;
        let mut yi = Vec::with_capacity(n);
        let mut q = Vec::with_capacity(n);
        for i in 0..n {
            let s_bar = i as f64 * h_bar;
            let section = beam.section(s_bar);
            yi.push(section.flexural_rigidity.into_base());
            let field = drive.field_at(beam.piezo_thickness(s_bar));
            q.push(section.piezo_moment_per_field.moment(field).into_base());
        }
        // Fourth-order centred differences of Q over arc length; the
        // moment distribution of a tapered bimorph is smooth, and its
        // gradient is a genuine distributed load in the governing
        // equation, so it is computed to the grid's full order.
        let h = beam.length / intervals as f64;
        let mut dq = vec![0.0; n];
        for i in 0..n {
            dq[i] = match i {
                0 => {
                    (-25.0 * q[0] + 48.0 * q[1] - 36.0 * q[2] + 16.0 * q[3] - 3.0 * q[4])
                        / (12.0 * h)
                }
                1 => (-3.0 * q[0] - 10.0 * q[1] + 18.0 * q[2] - 6.0 * q[3] + q[4]) / (12.0 * h),
                _ if i == n - 2 => {
                    (3.0 * q[n - 1] + 10.0 * q[n - 2] - 18.0 * q[n - 3] + 6.0 * q[n - 4] - q[n - 5])
                        / (12.0 * h)
                }
                _ if i == n - 1 => {
                    (25.0 * q[n - 1] - 48.0 * q[n - 2] + 36.0 * q[n - 3] - 16.0 * q[n - 4]
                        + 3.0 * q[n - 5])
                        / (12.0 * h)
                }
                _ => (q[i - 2] - 8.0 * q[i - 1] + 8.0 * q[i + 1] - q[i + 2]) / (12.0 * h),
            };
        }
        Grid { yi, q, dq }
    }
}

/// Values of a station-grid function halfway between neighbouring stations, by
/// linear interpolation.
fn midpoints(grid: &[f64]) -> Vec<f64> {
    grid.windows(2).map(|w| w[0] * 0.5 + w[1] * 0.5).collect()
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

/// Pseudo-time shooting solver of one beam under one drive and tip moment. Only
/// the tip force changes between solves, so a force search reuses the section
/// data and the work arrays.
struct Shooting {
    config: SolverConfig,
    /// Arc length between stations.
    h: f64,
    /// Rigidity at the stations and between them.
    yi: Vec<f64>,
    yi_mid: Vec<f64>,
    /// Increment of the distributed load per pseudo-time step.
    dq: Vec<f64>,
    dq_mid: Vec<f64>,
    /// Boundary value of the internal moment at the tip, `M_0 + Q(L)`.
    tip_moment: f64,
    /// Shape of the last solve.
    phi: Vec<f64>,
    sin: Vec<f64>,
    cos: Vec<f64>,
    /// Particular and homogeneous slope increments of the present step.
    increment: Vec<[f64; 2]>,
}

impl Shooting {
    fn new(beam: &Bimorph, load: &BeamLoad, config: &SolverConfig) -> Result<Self, BeamError> {
        config.validate()?;
        load.validate()?;
        let n = config.intervals + 1;
        let Grid { yi, q, mut dq } = Grid::build(beam, load.drive, config.intervals);
        let steps = config.load_steps as f64;
        dq.iter_mut().for_each(|v| *v /= steps);
        Ok(Self {
            config: *config,
            h: beam.length / config.intervals as f64,
            yi_mid: midpoints(&yi),
            yi,
            dq_mid: midpoints(&dq),
            dq,
            tip_moment: load.tip_moment.into_base() + q[n - 1],
            phi: vec![0.; n],
            sin: vec![0.; n],
            cos: vec![1.; n],
            increment: vec![[0.; 2]; n],
        })
    }

    /// Ramp all loads together from zero to the tip force `force`.
    fn solve(&mut self, force: f64) -> Result<(), BeamError> {
        if !force.is_finite() {
            return Err(BeamError::Load);
        }
        self.phi.fill(0.);
        self.sin.fill(0.);
        self.cos.fill(1.);
        let h = self.h;
        let steps = self.config.load_steps as f64;
        let dp = force / steps;
        let dm_tip = self.tip_moment / steps;
        for step in 0..self.config.load_steps {
            // Current (pre-increment) tip force of this pseudo-time step.
            let p_now = force * step as f64 / steps;
            // Integrate the particular and homogeneous shooting systems together,
            // slopes `a` and moments `m`:
            // a' = m / (YI), m' = P sin(phi) a - DP cos(phi) + DQ' (particular only).
            let bend = |m: [f64; 2], yi: f64| m.map(|m| m / yi);
            let turn = |a: [f64; 2], sin: f64, cos: f64, dq: f64| {
                let pull = p_now * sin;
                [pull * a[0] - dp * cos + dq, pull * a[1]]
            };
            let ahead = |x: [f64; 2], h: f64, k: [f64; 2]| [x[0] + h * k[0], x[1] + h * k[1]];
            let mut a = [0.; 2];
            // The homogeneous system carries unit initial moment.
            let mut m = [0., 1.];
            for i in 0..self.config.intervals {
                let (sin, cos) = (&self.sin[i..i + 2], &self.cos[i..i + 2]);
                let (yi, dq) = (&self.yi[i..i + 2], &self.dq[i..i + 2]);
                let (yi_mid, dq_mid) = (self.yi_mid[i], self.dq_mid[i]);
                let sin_mid = sin[0] * 0.5 + sin[1] * 0.5;
                let cos_mid = cos[0] * 0.5 + cos[1] * 0.5;
                let (a1, m1) = (bend(m, yi[0]), turn(a, sin[0], cos[0], dq[0]));
                let (at, mt) = (ahead(a, 0.5 * h, a1), ahead(m, 0.5 * h, m1));
                let (a2, m2) = (bend(mt, yi_mid), turn(at, sin_mid, cos_mid, dq_mid));
                let (at, mt) = (ahead(a, 0.5 * h, a2), ahead(m, 0.5 * h, m2));
                let (a3, m3) = (bend(mt, yi_mid), turn(at, sin_mid, cos_mid, dq_mid));
                let (at, mt) = (ahead(a, h, a3), ahead(m, h, m3));
                let (a4, m4) = (bend(mt, yi[1]), turn(at, sin[1], cos[1], dq[1]));
                for j in 0..2 {
                    a[j] += h / 6.0 * (a1[j] + 2.0 * a2[j] + 2.0 * a3[j] + a4[j]);
                    m[j] += h / 6.0 * (m1[j] + 2.0 * m2[j] + 2.0 * m3[j] + m4[j]);
                }
                self.increment[i + 1] = a;
            }
            if !a.iter().chain(&m).all(|v| v.is_finite()) {
                return Err(BeamError::DynamicRange);
            }
            // Shooting constant from the tip-moment increment; at a
            // conjugate point the homogeneous moment vanishes at the tip
            // and the papers' guard (c = 0) is applied.
            let c = if m[1].abs() > 1e-12 * (1.0 + m[0].abs()) {
                (dm_tip - m[0]) / m[1]
            } else {
                0.0
            };
            for (((phi, sin), cos), [u, v]) in self
                .phi
                .iter_mut()
                .zip(&mut self.sin)
                .zip(&mut self.cos)
                .zip(&self.increment)
            {
                *phi += u + c * v;
                (*sin, *cos) = phi.sin_cos();
            }
        }
        Ok(())
    }

    /// Centreline coordinates by cumulative Simpson quadrature: over each
    /// double interval the quadratic interpolant of cos/sin(phi) gives both the
    /// mid-station integral `h (5 f0 + 8 f1 - f2) / 12` and the full Simpson
    /// panel `h (f0 + 4 f1 + f2) / 3`. Reports every station after the clamp and
    /// returns the vertical tip displacement.
    fn trace(&self, mut station: impl FnMut(usize, f64, f64)) -> f64 {
        let h = self.h;
        let (mut x, mut w) = (0.0_f64, 0.0_f64);
        for i in (0..self.config.intervals).step_by(2) {
            let (c0, c1, c2) = (self.cos[i], self.cos[i + 1], self.cos[i + 2]);
            let (s0, s1, s2) = (self.sin[i], self.sin[i + 1], self.sin[i + 2]);
            x += h / 12.0 * (5.0 * c0 + 8.0 * c1 - c2);
            w += h / 12.0 * (5.0 * s0 + 8.0 * s1 - s2);
            station(i + 1, x, w);
            x += h / 12.0 * (-c0 + 8.0 * c1 + 5.0 * c2);
            w += h / 12.0 * (-s0 + 8.0 * s1 + 5.0 * s2);
            station(i + 2, x, w);
        }
        w
    }

    /// Vertical tip displacement under the tip force `force`.
    fn tip(&mut self, force: f64) -> Result<f64, BeamError> {
        self.solve(force)?;
        Ok(self.trace(|_, _, _| ()))
    }
}

/// Solve the large-deflection response of `beam` under `load` with the
/// pseudo-time shooting method of the module documentation.
///
/// All load components ramp together from zero in
/// `config.load_steps` equal increments (the papers' scheme); the
/// linearised increment problem at each step is solved by shooting with
/// fourth-order Runge–Kutta integration over `config.intervals`
/// arc-length intervals.
pub fn solve(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<BeamSolution, BeamError> {
    let mut shooting = Shooting::new(beam, load, config)?;
    shooting.solve(load.tip_force.into_base())?;
    let sample = |i: usize, x: f64, w: f64| StationSample {
        s: Length::from_base(i as f64 * shooting.h),
        x: Length::from_base(x),
        w: Length::from_base(w),
        slope: Angle::from_base(shooting.phi[i]),
    };
    let mut stations = Vec::with_capacity(config.intervals + 1);
    stations.push(sample(0, 0., 0.));
    shooting.trace(|i, x, w| stations.push(sample(i, x, w)));
    Ok(BeamSolution {
        stations,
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
    let free = shooting.tip(0.0)?;
    if free == 0.0 {
        return Ok((free, 0.0));
    }
    // Force scale of the problem: the drive moment acting over the span,
    // with the elastic tip-load scale as a floor.
    let scale = (shooting.tip_moment.abs() / beam.length)
        .max(beam.section(0.0).flexural_rigidity.into_base() / (beam.length * beam.length) * 1e-3);
    let direction = -free.signum();
    let (mut lo, mut f_lo) = (0.0_f64, free);
    let mut hi = direction * scale;
    let mut f_hi = shooting.tip(hi)?;
    let mut expansions = 0;
    while f_hi.signum() == free.signum() && f_hi != 0.0 {
        (lo, f_lo) = (hi, f_hi);
        hi *= 4.0;
        f_hi = shooting.tip(hi)?;
        expansions += 1;
        if expansions > 40 || !hi.is_finite() {
            return Err(BeamError::NotBracketed);
        }
    }
    let force = root([(lo, f_lo), (hi, f_hi)], 5e-11, |force| shooting.tip(force))?;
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
    let grid = Grid::build(beam, ElectricalDrive::Off, intervals);
    let yi_mid = midpoints(&grid.yi);
    // Determinant: integrate v' = m/(YI), m' = -P v with v(0) = 0,
    // m(0) = 1; a buckling load has m(L) = 0.
    let determinant = |p: f64| -> f64 {
        let (mut v, mut m) = (0.0_f64, 1.0_f64);
        for (yi, &middle) in grid.yi.windows(2).zip(&yi_mid) {
            let rhs = |v: f64, m: f64, yi: f64| (m / yi, -p * v);
            let (a1, b1) = rhs(v, m, yi[0]);
            let (a2, b2) = rhs(v + 0.5 * h * a1, m + 0.5 * h * b1, middle);
            let (a3, b3) = rhs(v + 0.5 * h * a2, m + 0.5 * h * b2, middle);
            let (a4, b4) = rhs(v + h * a3, m + h * b3, yi[1]);
            v += h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
            m += h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
        }
        m
    };
    let root_rigidity = grid.yi[0];
    let scale = root_rigidity / (beam.length * beam.length);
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
