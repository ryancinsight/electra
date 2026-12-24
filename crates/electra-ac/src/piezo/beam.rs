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
    /// (substrate thickness and modulus may be zero only as a pair limit;
    /// see [`Bimorph::new`]).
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

/// Linear interpolation of a station-grid function at fractional index
/// `pos` in `[0, n - 1]`.
fn interp(grid: &[f64], pos: f64) -> f64 {
    let pos = pos.clamp(0.0, (grid.len() - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(grid.len() - 1);
    let frac = pos - lo as f64;
    grid[lo] * (1.0 - frac) + grid[hi] * frac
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
    config.validate()?;
    load.validate()?;
    let intervals = config.intervals;
    let n = intervals + 1;
    let h = beam.length / intervals as f64;
    let grid = Grid::build(beam, load.drive, intervals);

    let p_total = load.tip_force.into_base();
    // Tip-moment boundary value of the internal moment, ramped with the
    // other loads: m(L) = M_0 + Q(L).
    let m_tip_total = load.tip_moment.into_base() + grid.q[n - 1];
    let steps = config.load_steps as f64;
    let dp = p_total / steps;
    let dm_tip = m_tip_total / steps;
    let dq_step: Vec<f64> = grid.dq.iter().map(|v| v / steps).collect();

    let mut phi = vec![0.0_f64; n];
    let mut sin_phi = vec![0.0_f64; n];
    let mut cos_phi = vec![1.0_f64; n];

    // Coefficient access for the linearised increment system at
    // fractional station positions.
    let coeff = |sin_phi: &[f64], cos_phi: &[f64], pos: f64| {
        (
            interp(&grid.yi, pos),
            interp(sin_phi, pos),
            interp(cos_phi, pos),
            interp(&dq_step, pos),
        )
    };

    for step in 0..config.load_steps {
        // Current (pre-increment) tip force of this pseudo-time step.
        let p_now = p_total * step as f64 / steps;
        // Integrate the particular (u) and homogeneous (v) shooting
        // systems together. State: [a_u, m_u, a_v, m_v] with
        // a' = m / (YI), m' = P sin(phi) a - DP cos(phi) + DQ' (u only).
        let deriv = |state: &[f64; 4], pos: f64, sin_phi: &[f64], cos_phi: &[f64]| -> [f64; 4] {
            let (yi, s, c, dq) = coeff(sin_phi, cos_phi, pos);
            [
                state[1] / yi,
                p_now * s * state[0] - dp * c + dq,
                state[3] / yi,
                p_now * s * state[2],
            ]
        };
        let mut state = [0.0_f64; 4];
        state[3] = 1.0; // v carries unit initial moment; u starts at zero.
        let mut a_u = vec![0.0_f64; n];
        let mut a_v = vec![0.0_f64; n];
        for i in 0..intervals {
            let pos = i as f64;
            let k1 = deriv(&state, pos, &sin_phi, &cos_phi);
            let s2: [f64; 4] = core::array::from_fn(|j| state[j] + 0.5 * h * k1[j]);
            let k2 = deriv(&s2, pos + 0.5, &sin_phi, &cos_phi);
            let s3: [f64; 4] = core::array::from_fn(|j| state[j] + 0.5 * h * k2[j]);
            let k3 = deriv(&s3, pos + 0.5, &sin_phi, &cos_phi);
            let s4: [f64; 4] = core::array::from_fn(|j| state[j] + h * k3[j]);
            let k4 = deriv(&s4, pos + 1.0, &sin_phi, &cos_phi);
            for j in 0..4 {
                state[j] += h / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            }
            a_u[i + 1] = state[0];
            a_v[i + 1] = state[2];
        }
        if !state.iter().all(|v| v.is_finite()) {
            return Err(BeamError::DynamicRange);
        }
        // Shooting constant from the tip-moment increment; at a
        // conjugate point the homogeneous moment vanishes at the tip
        // and the papers' guard (c = 0) is applied.
        let m_u_tip = state[1];
        let m_v_tip = state[3];
        let c = if m_v_tip.abs() > 1e-12 * (1.0 + m_u_tip.abs()) {
            (dm_tip - m_u_tip) / m_v_tip
        } else {
            0.0
        };
        for i in 0..n {
            phi[i] += a_u[i] + c * a_v[i];
            sin_phi[i] = phi[i].sin();
            cos_phi[i] = phi[i].cos();
        }
    }

    // Centreline coordinates by cumulative Simpson quadrature: over
    // each double interval the quadratic interpolant of cos/sin(phi)
    // gives both the mid-station integral h(5 f0 + 8 f1 - f2)/12 and
    // the full Simpson panel h(f0 + 4 f1 + f2)/3.
    let mut stations = Vec::with_capacity(n);
    let mut x = 0.0_f64;
    let mut w = 0.0_f64;
    let push = |stations: &mut Vec<StationSample>, i: usize, x: f64, w: f64| {
        stations.push(StationSample {
            s: Length::from_base(i as f64 * h),
            x: Length::from_base(x),
            w: Length::from_base(w),
            slope: Angle::from_base(phi[i]),
        });
    };
    push(&mut stations, 0, x, w);
    let mut i = 0;
    while i + 2 < n {
        let (c0, c1, c2) = (cos_phi[i], cos_phi[i + 1], cos_phi[i + 2]);
        let (s0, s1, s2) = (sin_phi[i], sin_phi[i + 1], sin_phi[i + 2]);
        x += h / 12.0 * (5.0 * c0 + 8.0 * c1 - c2);
        w += h / 12.0 * (5.0 * s0 + 8.0 * s1 - s2);
        push(&mut stations, i + 1, x, w);
        x += h / 12.0 * (-c0 + 8.0 * c1 + 5.0 * c2);
        w += h / 12.0 * (-s0 + 8.0 * s1 + 5.0 * s2);
        push(&mut stations, i + 2, x, w);
        i += 2;
    }
    Ok(BeamSolution {
        stations,
        length: beam.length,
    })
}

/// Blocked force: the tip force that holds the tip at zero vertical
/// displacement under the drive and tip moment in `load` (whose own
/// `tip_force` is ignored and treated as zero).
///
/// Found by bracketing and bisection on the tip displacement, each
/// evaluation a full large-deflection solve. The blocked force opposes
/// the free displacement: it has the opposite sign of the unloaded
/// response.
pub fn blocked_force(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Force, BeamError> {
    let tip_at = |p: f64| -> Result<f64, BeamError> {
        let trial = BeamLoad {
            tip_force: Force::from_base(p),
            ..*load
        };
        Ok(solve(beam, &trial, config)?.tip_vertical().into_base())
    };
    let free = tip_at(0.0)?;
    if free == 0.0 {
        return Ok(Force::from_base(0.0));
    }
    // Force scale of the problem: the drive moment acting over the span,
    // with the elastic tip-load scale as a floor.
    let grid = Grid::build(beam, load.drive, config.intervals.max(4));
    let moment_scale = (load.tip_moment.into_base() + grid.q[grid.q.len() - 1]).abs();
    let scale = (moment_scale / beam.length)
        .max(beam.section(0.0).flexural_rigidity.into_base() / (beam.length * beam.length) * 1e-3);
    let direction = -free.signum();
    let mut lo = 0.0_f64;
    let mut hi = direction * scale;
    let mut f_hi = tip_at(hi)?;
    let mut expansions = 0;
    while f_hi.signum() == free.signum() && f_hi != 0.0 {
        lo = hi;
        hi *= 4.0;
        f_hi = tip_at(hi)?;
        expansions += 1;
        if expansions > 40 || !hi.is_finite() {
            return Err(BeamError::NotBracketed);
        }
    }
    let mut f_lo = free;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if (hi - lo).abs() <= 1e-10 * mid.abs() {
            return Ok(Force::from_base(mid));
        }
        let f_mid = tip_at(mid)?;
        if f_mid == 0.0 {
            return Ok(Force::from_base(mid));
        }
        if f_mid.signum() == f_lo.signum() {
            lo = mid;
            f_lo = f_mid;
        } else {
            hi = mid;
        }
    }
    Ok(Force::from_base(0.5 * (lo + hi)))
}

/// Peak energy of the bimorph under the drive and tip moment in `load`:
/// half the product of free displacement and blocked force, the
/// single-figure actuator metric of the source papers.
pub fn peak_energy(
    beam: &Bimorph,
    load: &BeamLoad,
    config: &SolverConfig,
) -> Result<Energy, BeamError> {
    let free_load = BeamLoad {
        tip_force: Force::from_base(0.0),
        ..*load
    };
    let free = solve(beam, &free_load, config)?.tip_vertical().into_base();
    let blocked = blocked_force(beam, load, config)?.into_base();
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
    // Determinant: integrate v' = m/(YI), m' = -P v with v(0) = 0,
    // m(0) = 1; a buckling load has m(L) = 0.
    let determinant = |p: f64| -> f64 {
        let (mut v, mut m) = (0.0_f64, 1.0_f64);
        for i in 0..intervals {
            let pos = i as f64;
            let rhs = |v: f64, m: f64, pos: f64| (m / interp(&grid.yi, pos), -p * v);
            let (a1, b1) = rhs(v, m, pos);
            let (a2, b2) = rhs(v + 0.5 * h * a1, m + 0.5 * h * b1, pos + 0.5);
            let (a3, b3) = rhs(v + 0.5 * h * a2, m + 0.5 * h * b2, pos + 0.5);
            let (a4, b4) = rhs(v + h * a3, m + h * b3, pos + 1.0);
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
            let (mut lo, mut hi) = (prev_p, probe);
            let mut f_lo = prev_d;
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if hi - lo <= 1e-12 * mid {
                    return Ok(Force::from_base(mid));
                }
                let f_mid = determinant(mid);
                if f_mid.signum() == f_lo.signum() {
                    lo = mid;
                    f_lo = f_mid;
                } else {
                    hi = mid;
                }
            }
            return Ok(Force::from_base(0.5 * (lo + hi)));
        }
        prev_p = probe;
        prev_d = d;
        if probe > scale * 1e6 {
            break;
        }
    }
    Err(BeamError::BucklingNotFound)
}
