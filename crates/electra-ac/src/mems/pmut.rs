//! Piezoelectric Micromachined Ultrasonic Transducer (PMUT) 2D clamped membrane model.
//!
//! Models circular and square clamped unimorph or bimorph laminated membranes with:
//! - Multi-layer neutral-plane and flexural rigidity `D = sum E'_i (t_i^3/12 + t_i (z_i - z_0)^2)`
//!   using biaxial plate modulus `E'_i = E_i / (1 - nu_i^2)`.
//! - Uniform residual in-plane stress resultant `N_r = sum sigma_{0,i} t_i` (tensile stiffening
//!   and compressive softening up to buckling detection):
//!   - Circular clamped plate solves the exact Bessel–modified-Bessel characteristic equation
//!     `k_1 J_1(k_1 a) I_0(k_2 a) + k_2 J_0(k_1 a) I_1(k_2 a) = 0`, matching both Leissa's
//!     pure-plate eigenvalue (`lambda_p^2 = 10.215826`) and the pure-membrane Bessel zero
//!     (`j_{0,1} = 2.4048256`).
//!   - Square clamped plate matches Leissa's pure-plate eigenvalue (`lambda_sq^2 = 35.9852`)
//!     and the pure square-membrane eigenvalue (`2 pi^2`).
//! - Partial top-electrode coverage `gamma = r_e / a` (`0 < gamma <= 1`) through the curvature
//!   of the exact circular shape under the residual stress; the force is largest where the slope
//!   is, and the charge cancels at `gamma = 1`.
//! - Fluid loading through the added mass of that same shape (Lamb 1921, Kwak 1991) and baffled
//!   radiation impedance.
//! - The coupling that the layers allow at most, [`PmutMembrane::stack_limit`].
//! - Direct conversion to a Butterworth–Van Dyke [`BvdLoad<1>`] electrical port.
//!
//! References:
//! - A. W. Leissa, *Vibration of Plates*, NASA SP-160 (1969).
//! - H. Lamb, *Proc. R. Soc. Lond. A* 98:205–216 (1921).
//! - P. Muralt et al., *IEEE Trans. UFFC* 52(12):2276–2288 (2005).
//! - K. Smyth & S.-G. Kim, *IEEE Trans. UFFC* 62(4):744–765 (2015).
use super::plate_array::{PlateMode, Shape};
use super::special::{
    bessel_i0_scaled, bessel_i1_scaled, bessel_j0, bessel_j1, piston_r1, piston_x1,
};
use crate::{
    Capacitance, Complex64, Dimensionless, ElasticModulus, ElectricalImpedance, Frequency,
    Inductance, Length, Permittivity, PortImpedance,
    pdn::BankError,
    piezo::{BvdLoad, MotionalBranch},
};
use aequitas::systems::si::quantities::{
    Area, FlexuralRigidity, Mass, MassDensity, SpringStiffness, Stress, SurfaceDensity, Velocity,
};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

/// Invalid PMUT layer stack, geometry, electrode coverage, or fluid specification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PmutError {
    /// Stack has no layers, no piezoelectric layer, or invalid layer parameters.
    InvalidStack,
    /// Membrane radius/side or electrode coverage is out of range.
    InvalidGeometry,
    /// Compressive residual stress exceeds the critical buckling load of the clamped plate.
    Buckled,
    /// Fluid density, sound speed, or quality factor is invalid.
    InvalidFluid,
    /// Resulting BVD electrical port is out of numerical range.
    Port(BankError),
}

impl From<BankError> for PmutError {
    fn from(error: BankError) -> Self {
        Self::Port(error)
    }
}

impl fmt::Display for PmutError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidStack => {
                "PMUT stack must have valid positive layer properties and at least one piezo layer"
            }
            Self::InvalidGeometry => {
                "PMUT geometry and electrode coverage must be finite and positive"
            }
            Self::Buckled => "compressive residual stress exceeds the clamped-plate buckling limit",
            Self::InvalidFluid => "fluid properties and mechanical quality factor must be valid",
            Self::Port(e) => return e.fmt(f),
        })
    }
}

impl Error for PmutError {}

/// Planform geometry of a 2D clamped PMUT membrane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PmutGeometry {
    /// Circular clamped diaphragm of radius `a`.
    Circular {
        /// Diaphragm radius `a`.
        radius: Length,
    },
    /// Square clamped diaphragm of side length `L`.
    Square {
        /// Diaphragm side length `L`.
        side: Length,
    },
}

/// Piezoelectric properties of an active layer in a PMUT stack.
#[derive(Clone, Copy, Debug)]
pub struct PiezoLayerSpec {
    /// Effective transverse piezoelectric stress constant `e_{31,f}` in `C/m^2` (`N/(V·m)`).
    /// Positive or negative sign encodes poling/wiring orientation (for anti-parallel bimorphs,
    /// use opposite signs on layers on opposite sides of the neutral plane so moments add).
    pub e31_f_c_per_m2: f64,
    /// Clamped out-of-plane permittivity `eps_{33,f}` of the piezoelectric layer.
    pub permittivity: Permittivity,
}

/// One structural or active piezoelectric layer in a laminated PMUT stack (ordered bottom to top).
#[derive(Clone, Copy, Debug)]
pub struct PmutLayer {
    /// Layer thickness `t_i`.
    pub thickness: Length,
    /// Young's modulus `E_i`.
    pub youngs_modulus: ElasticModulus,
    /// Poisson's ratio `nu_i` in `[0, 0.5)`.
    pub poisson_ratio: Dimensionless,
    /// Mass density `rho_i`.
    pub density: MassDensity,
    /// Uniform biaxial in-plane residual stress `sigma_{0,i}` (`> 0` tensile, `< 0` compressive).
    pub residual_stress: Stress,
    /// Active piezoelectric specification, or `None` for passive elastic/electrode layers.
    pub piezo: Option<PiezoLayerSpec>,
}

/// Acoustic fluid loading on one or both faces of the PMUT membrane.
#[derive(Clone, Copy, Debug)]
pub struct PmutFluidLoad {
    /// Fluid mass density `rho_f` (`0` for vacuum).
    pub density: MassDensity,
    /// Fluid speed of sound `c_f` (`0` for vacuum).
    pub sound_speed: Velocity,
    /// Whether fluid loads both faces (`true`) or only the front radiating face (`false`).
    pub double_sided: bool,
}

impl PmutFluidLoad {
    /// Vacuum (unloaded membrane).
    #[must_use]
    pub fn vacuum() -> Self {
        Self {
            density: MassDensity::from_base(0.0),
            sound_speed: Velocity::from_base(0.0),
            double_sided: false,
        }
    }

    /// Water at 20 °C (`rho = 998 kg/m^3`, `c = 1482 m/s`), single-sided front loading.
    #[must_use]
    pub fn water() -> Self {
        Self {
            density: MassDensity::from_base(998.0),
            sound_speed: Velocity::from_base(1482.0),
            double_sided: false,
        }
    }

    /// Air at 20 °C (`rho = 1.204 kg/m^3`, `c = 343 m/s`), single-sided front loading.
    #[must_use]
    pub fn air() -> Self {
        Self {
            density: MassDensity::from_base(1.204),
            sound_speed: Velocity::from_base(343.0),
            double_sided: false,
        }
    }
}

/// Wiring configuration when a bimorph stack contains two piezoelectric layers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BimorphWiring {
    /// Piezoelectric layers driven in parallel (capacitances add, voltage shared).
    Parallel,
    /// Piezoelectric layers driven in series (capacitances combine in series, voltage splits).
    Series,
}

/// Validated laminated 2D clamped PMUT membrane (unimorph or bimorph).
#[derive(Clone, Debug)]
pub struct PmutMembrane {
    geometry: PmutGeometry,
    electrode_coverage: f64,
    /// Inner edge of a second electrode that reaches to the clamp, driven with the opposite sign.
    outer_from: Option<f64>,
    mechanical_q: f64,
    wiring: BimorphWiring,
    neutral_plane_z0: f64,
    flexural_rigidity: f64,
    areal_mass: f64,
    stress_resultant: f64,
    clamped_capacitance: f64,
    /// Electromechanical coupling moment per volt (sum of `e_{31,f} * (z_i - z_0)` scaled by wiring).
    piezo_moment_per_volt: f64,
    /// Exact fundamental vacuum angular frequency `omega_vac` (rad/s).
    omega_vac: f64,
    fundamental: Fundamental,
}

/// Integrals of the fundamental shape with `W(0) = 1`.
#[derive(Clone, Copy, Debug)]
struct Fundamental {
    /// `int W^2 dS / A`.
    mass: f64,
    /// `int lap W dS` over the electrode.
    curvature: f64,
    /// `int W dS / A`.
    volume: f64,
    /// Added fluid mass on one face over `rho a_eq A mass`.
    added_mass: f64,
}

impl Fundamental {
    fn of(geometry: PmutGeometry, gamma: f64, d: f64, stress: f64) -> Result<Self, PmutError> {
        match geometry {
            // The exact shape under the residual stress, so that mass, stiffness, force, volume
            // and fluid mass all belong to one motion.
            PmutGeometry::Circular { radius } => {
                let a = radius.into_base();
                let [shape] = Shape::first::<1>(stress * a * a / d)?;
                Ok(Self {
                    mass: shape.mass(),
                    curvature: shape.curvature(gamma),
                    volume: shape.volume(),
                    added_mass: shape.added_mass(),
                })
            }
            // W(x,y) = cos^2(pi x / L) cos^2(pi y / L): int cos^4(pi u / L) du = (3/8) L,
            // int cos^2 = L / 2, and the curvature integral over the electrode of side g L is
            // -2 pi sin(pi g) (g + sin(pi g) / pi). Kwak (1996) for the fluid mass.
            PmutGeometry::Square { .. } => {
                let s = (PI * gamma).sin();
                Ok(Self {
                    mass: 9.0 / 64.0,
                    curvature: -2.0 * PI * s * (gamma + s / PI),
                    volume: 0.25,
                    added_mass: 0.675,
                })
            }
        }
    }
}

/// Lumped modal parameters of the fundamental PMUT flexural mode in a specified fluid.
#[derive(Clone, Copy, Debug)]
pub struct PmutModalSummary {
    /// Vacuum fundamental resonant frequency `f_vac`.
    pub vacuum_frequency: Frequency,
    /// Fluid-loaded fundamental resonant frequency `f_fluid`.
    pub loaded_frequency: Frequency,
    /// Effective modal mass (plate + fluid virtual added mass) referenced to center deflection.
    pub effective_mass: Mass,
    /// Effective modal stiffness referenced to center deflection.
    pub effective_stiffness: SpringStiffness,
    /// Electromechanical transformer ratio `eta` (`N/V` = `C/m`).
    pub transformer_ratio_n_per_v: f64,
    /// Clamped electrical capacitance `C_0`.
    pub clamped_capacitance: Capacitance,
    /// Effective electromechanical coupling squared `k_eff^2 = eta^2 / (C_0 k_eff + eta^2)`.
    pub coupling_squared: Dimensionless,
}

impl PmutMembrane {
    /// Construct a validated PMUT membrane from its geometry, layer stack (bottom to top),
    /// partial electrode coverage ratio `electrode_coverage` in `(0, 1]`, intrinsic structural
    /// quality factor `mechanical_q > 0`, and bimorph wiring.
    pub fn new(
        geometry: PmutGeometry,
        layers: &[PmutLayer],
        electrode_coverage: Dimensionless,
        mechanical_q: Dimensionless,
        wiring: BimorphWiring,
    ) -> Result<Self, PmutError> {
        let gamma = electrode_coverage.into_base();
        let qm = mechanical_q.into_base();
        if !(gamma.is_finite() && gamma > 0.0 && gamma <= 1.0) {
            return Err(PmutError::InvalidGeometry);
        }
        if !(qm.is_finite() && qm > 0.0) {
            return Err(PmutError::InvalidFluid);
        }
        let char_len = match geometry {
            PmutGeometry::Circular { radius } => radius.into_base(),
            PmutGeometry::Square { side } => side.into_base(),
        };
        if !(char_len.is_finite() && char_len > 0.0) {
            return Err(PmutError::InvalidGeometry);
        }
        if layers.is_empty() {
            return Err(PmutError::InvalidStack);
        }

        // 1. Validate layers and compute neutral plane z_0, areal mass mu, stress resultant N_r.
        let mut z_cursor = 0.0;
        let mut sum_et = 0.0;
        let mut sum_etz = 0.0;
        let mut areal_mass = 0.0;
        let mut stress_resultant = 0.0;
        let mut layer_midpoints = Vec::with_capacity(layers.len());
        let mut plate_moduli = Vec::with_capacity(layers.len());
        let mut piezo_count = 0usize;

        for layer in layers {
            let t = layer.thickness.into_base();
            let e = layer.youngs_modulus.into_base();
            let nu = layer.poisson_ratio.into_base();
            let rho = layer.density.into_base();
            let sig = layer.residual_stress.into_base();
            if !(t.is_finite()
                && t > 0.0
                && e.is_finite()
                && e > 0.0
                && nu.is_finite()
                && (0.0..0.5).contains(&nu)
                && rho.is_finite()
                && rho > 0.0
                && sig.is_finite())
            {
                return Err(PmutError::InvalidStack);
            }
            if let Some(p) = layer.piezo {
                let eps = p.permittivity.into_base();
                if !(p.e31_f_c_per_m2.is_finite() && eps.is_finite() && eps > 0.0) {
                    return Err(PmutError::InvalidStack);
                }
                piezo_count += 1;
            }
            let e_prime = e / (1.0 - nu * nu);
            let z_mid = z_cursor + 0.5 * t;
            z_cursor += t;
            sum_et += e_prime * t;
            sum_etz += e_prime * t * z_mid;
            areal_mass += rho * t;
            stress_resultant += sig * t;
            layer_midpoints.push(z_mid);
            plate_moduli.push(e_prime);
        }
        if piezo_count == 0 {
            return Err(PmutError::InvalidStack);
        }
        let z0 = sum_etz / sum_et;

        // 2. Flexural rigidity D = sum E'_i (t_i^3 / 12 + t_i (z_i - z_0)^2).
        let mut d_rigidity = 0.0;
        for ((layer, &z_mid), &e_prime) in layers.iter().zip(&layer_midpoints).zip(&plate_moduli) {
            let t = layer.thickness.into_base();
            let dz = z_mid - z0;
            d_rigidity += e_prime * (t.powi(3) / 12.0 + t * dz * dz);
        }

        // 3. Electrode area, clamped capacitance, and piezoelectric bending moment per volt.
        let area_elec = match geometry {
            PmutGeometry::Circular { radius } => {
                let re = gamma * radius.into_base();
                PI * re * re
            }
            PmutGeometry::Square { side } => {
                let le = gamma * side.into_base();
                le * le
            }
        };

        let mut piezo_caps = Vec::with_capacity(piezo_count);
        let mut piezo_moments = Vec::with_capacity(piezo_count);
        for (layer, &z_mid) in layers.iter().zip(&layer_midpoints) {
            if let Some(p) = layer.piezo {
                let t = layer.thickness.into_base();
                let c_i = p.permittivity.into_base() * area_elec / t;
                // Bending moment per unit width per volt across this layer:
                // M_p / V_i = -e_{31,f} * (z_mid - z_0).
                let m_i = -p.e31_f_c_per_m2 * (z_mid - z0);
                piezo_caps.push(c_i);
                piezo_moments.push(m_i);
            }
        }
        let (clamped_capacitance, piezo_moment_per_volt) = match wiring {
            BimorphWiring::Parallel => (piezo_caps.iter().sum(), piezo_moments.iter().sum()),
            BimorphWiring::Series => {
                let inv_c: f64 = piezo_caps.iter().map(|c| c.recip()).sum();
                let c_tot = inv_c.recip();
                // Voltage across layer i is V * (C_tot / C_i).
                let m_tot: f64 = piezo_caps
                    .iter()
                    .zip(&piezo_moments)
                    .map(|(c_i, m_i)| m_i * (c_tot / c_i))
                    .sum();
                (c_tot, m_tot)
            }
        };

        // 4. Solve exact fundamental vacuum angular frequency with residual stress.
        let omega_vac = solve_vacuum_omega(geometry, d_rigidity, areal_mass, stress_resultant)?;

        Ok(Self {
            geometry,
            electrode_coverage: gamma,
            outer_from: None,
            mechanical_q: qm,
            wiring,
            neutral_plane_z0: z0,
            flexural_rigidity: d_rigidity,
            areal_mass,
            stress_resultant,
            clamped_capacitance,
            piezo_moment_per_volt,
            omega_vac,
            fundamental: Fundamental::of(geometry, gamma, d_rigidity, stress_resultant)?,
        })
    }

    /// Planform geometry.
    #[must_use]
    pub const fn geometry(&self) -> PmutGeometry {
        self.geometry
    }

    /// Bimorph wiring mode.
    #[must_use]
    pub const fn wiring(&self) -> BimorphWiring {
        self.wiring
    }

    /// Neutral-plane height `z_0` measured from the bottom of layer 0.
    #[must_use]
    pub fn neutral_plane(&self) -> Length {
        Length::from_base(self.neutral_plane_z0)
    }

    /// Equivalent laminated flexural rigidity `D` (`N·m`).
    #[must_use]
    pub fn flexural_rigidity(&self) -> FlexuralRigidity {
        FlexuralRigidity::from_base(self.flexural_rigidity)
    }

    /// Total areal mass density `mu = sum rho_i t_i` (`kg/m^2`).
    #[must_use]
    pub fn areal_mass(&self) -> SurfaceDensity {
        SurfaceDensity::from_base(self.areal_mass)
    }

    /// Net in-plane residual stress resultant `N_r = sum sigma_{0,i} t_i` (`N/m`).
    #[must_use]
    pub fn stress_resultant(&self) -> aequitas::systems::si::quantities::ForcePerLength {
        aequitas::systems::si::quantities::ForcePerLength::from_base(self.stress_resultant)
    }

    /// Total membrane area `A`.
    #[must_use]
    pub fn membrane_area(&self) -> Area {
        let a = match self.geometry {
            PmutGeometry::Circular { radius } => PI * radius.into_base().powi(2),
            PmutGeometry::Square { side } => side.into_base().powi(2),
        };
        Area::from_base(a)
    }

    /// Clamped electrical capacitance `C_0`.
    #[must_use]
    pub fn clamped_capacitance(&self) -> Capacitance {
        Capacitance::from_base(self.clamped_capacitance)
    }

    /// Fundamental flexural resonant frequency in vacuum (`Hz`).
    #[must_use]
    pub fn vacuum_frequency(&self) -> Frequency {
        Frequency::from_base(self.omega_vac / TAU)
    }

    /// Add a second electrode from `from` radii to the clamp of a circular plate, at the voltage of
    /// the first one with the opposite sign. The curvature changes its sign near 0.7 radii, so
    /// both electrodes push the same way. Capacitance and force then count both electrodes.
    ///
    /// # Errors
    ///
    /// A square plate, a second call, or an edge inside the first electrode or beyond the clamp.
    pub fn with_outer_electrode(mut self, from: Dimensionless) -> Result<Self, PmutError> {
        let from = from.into_base();
        let PmutGeometry::Circular { radius } = self.geometry else {
            return Err(PmutError::InvalidGeometry);
        };
        if self.outer_from.is_some() || !(from > self.electrode_coverage && from < 1.0) {
            return Err(PmutError::InvalidGeometry);
        }
        let before = self.electrode_share();
        self.outer_from = Some(from);
        self.clamped_capacitance *= self.electrode_share() / before;
        let a = radius.into_base();
        let [shape] = Shape::first::<1>(self.stress_resultant * a * a / self.flexural_rigidity)?;
        self.fundamental.curvature = self.driven_curvature(&shape);
        Ok(self)
    }

    /// Electrode area over plate area.
    fn electrode_share(&self) -> f64 {
        self.electrode_coverage.powi(2) + self.outer_from.map_or(0.0, |s| 1.0 - s * s)
    }

    /// Curvature over the electrodes, each with its sign. Over the whole clamped plate it is zero,
    /// so the outer electrode adds minus the integral outside `from`, the one inside `from`.
    fn driven_curvature(&self, shape: &Shape) -> f64 {
        shape.curvature(self.electrode_coverage)
            + self.outer_from.map_or(0.0, |s| shape.curvature(s))
    }

    /// Largest `eta^2 / (C K)` that any electrode and any mode of a clamped plate without
    /// residual stress can reach with these layers: `M^2 / (c D)`, `M` the piezoelectric moment
    /// per volt and `c` the capacitance per area. It holds neither radius nor frequency. The
    /// proof stands in [`super::plate_array`].
    #[must_use]
    pub fn stack_limit(&self) -> Dimensionless {
        let per_area =
            self.clamped_capacitance / (self.electrode_share() * self.membrane_area().into_base());
        Dimensionless::from_base(
            self.piezo_moment_per_volt.powi(2) / (per_area * self.flexural_rigidity),
        )
    }

    /// The first `N` clamped shapes of a circular plate and their constants.
    pub(crate) fn modes<const N: usize>(&self) -> Result<([Shape; N], [PlateMode; N]), PmutError> {
        let PmutGeometry::Circular { radius } = self.geometry else {
            return Err(PmutError::InvalidGeometry);
        };
        let a = radius.into_base();
        let tau = self.stress_resultant * a * a / self.flexural_rigidity;
        let shapes = Shape::first::<N>(tau)?;
        let modes = shapes.map(|s| {
            let mass = PI * a * a * self.areal_mass * s.mass();
            let square = s.eigenvalue() * self.flexural_rigidity / (self.areal_mass * a.powi(4));
            PlateMode {
                mass: Mass::from_base(mass),
                stiffness: SpringStiffness::from_base(mass * square),
                force_n_per_v: self.piezo_moment_per_volt * self.driven_curvature(&s),
            }
        });
        Ok((shapes, modes))
    }

    /// Loss factor of the plate itself, `1 / Q`.
    pub(crate) fn loss_factor(&self) -> f64 {
        self.mechanical_q.recip()
    }

    /// Equivalent radius `a_eq` having the same area as the membrane.
    fn equivalent_radius(&self) -> f64 {
        match self.geometry {
            PmutGeometry::Circular { radius } => radius.into_base(),
            PmutGeometry::Square { side } => side.into_base() / PI.sqrt(),
        }
    }

    /// Modal mass without fluid and curvature integral over the electrode, referred to the centre.
    fn modal_integrals(&self) -> (f64, f64) {
        let area = self.membrane_area().into_base();
        (
            self.fundamental.mass * self.areal_mass * area,
            self.fundamental.curvature,
        )
    }

    /// Compute fluid-loaded modal summary (Lamb 1921 / Kwak 1991 virtual added mass).
    pub fn modal_summary(&self, fluid: PmutFluidLoad) -> Result<PmutModalSummary, PmutError> {
        let rho_f = fluid.density.into_base();
        let c_f = fluid.sound_speed.into_base();
        if !(rho_f.is_finite() && rho_f >= 0.0 && c_f.is_finite() && c_f >= 0.0)
            || (rho_f > 0.0 && c_f == 0.0)
        {
            return Err(PmutError::InvalidFluid);
        }
        let (m_vac, i_curv) = self.modal_integrals();
        let k_eff = m_vac * self.omega_vac * self.omega_vac;

        // Added mass of the fluid for this shape: Lamb (1921), Kwak (1991).
        let sides = if fluid.double_sided { 2.0 } else { 1.0 };
        let beta = sides
            * self.fundamental.added_mass
            * (rho_f * self.equivalent_radius() / self.areal_mass);
        let m_tot = m_vac * (1.0 + beta);
        let omega_fluid = self.omega_vac / (1.0 + beta).sqrt();

        // Modal transformer ratio eta = |piezo_moment_per_volt * I_curv| (N/V = C/m).
        let eta = (self.piezo_moment_per_volt * i_curv).abs();
        let kt2 = if k_eff > 0.0 {
            let e2 = eta * eta;
            e2 / (self.clamped_capacitance * k_eff + e2)
        } else {
            0.0
        };

        Ok(PmutModalSummary {
            vacuum_frequency: Frequency::from_base(self.omega_vac / TAU),
            loaded_frequency: Frequency::from_base(omega_fluid / TAU),
            effective_mass: Mass::from_base(m_tot),
            effective_stiffness: SpringStiffness::from_base(k_eff),
            transformer_ratio_n_per_v: eta,
            clamped_capacitance: Capacitance::from_base(self.clamped_capacitance),
            coupling_squared: Dimensionless::from_base(kt2),
        })
    }

    /// Frequency-dependent electrical input impedance of the PMUT in `fluid`, including
    /// baffled acoustic radiation resistance and reactance.
    pub fn impedance(
        &self,
        frequency: Frequency,
        fluid: PmutFluidLoad,
    ) -> Result<PortImpedance, PmutError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f >= 0.0) {
            return Err(BankError::Frequency.into());
        }
        let summary = self.modal_summary(fluid)?;
        if f == 0.0 {
            return Ok(PortImpedance::Open);
        }
        let omega = TAU * f;
        let (m_vac, _) = self.modal_integrals();
        let k_eff = summary.effective_stiffness.into_base();
        let b_mech = (m_vac * self.omega_vac) / self.mechanical_q;

        // The volume of the motion is A times the mean of the shape, and the radiation impedance
        // referred to the velocity of the centre goes with the square of that mean.
        let area_factor = self.fundamental.volume;
        let a_rad = self.membrane_area().into_base() * (area_factor * area_factor);
        let rho_f = fluid.density.into_base();
        let c_f = fluid.sound_speed.into_base();
        let sides = if fluid.double_sided { 2.0 } else { 1.0 };

        let (r_rad, x_rad) = if rho_f > 0.0 && c_f > 0.0 {
            let k_ac = omega / c_f;
            let ka2 = 2.0 * k_ac * self.equivalent_radius();
            let z0_ac = sides * rho_f * c_f * a_rad;
            // Smoothly roll off Lamb's low-ka virtual added mass using the normalized
            // baffled-piston reactance factor phi_X(2ka) = (3 pi / 4) * X_1(2ka) / (2ka),
            // which equals 1.0 as ka -> 0 and decays smoothly as ka -> infinity without jumps.
            let m_added = summary.effective_mass.into_base() - m_vac;
            let phi_x = if ka2 < 1e-4 {
                1.0 - (ka2 * ka2) / 15.0
            } else {
                (0.75 * PI) * piston_x1(ka2) / ka2
            };
            (z0_ac * piston_r1(ka2), omega * m_added * phi_x)
        } else {
            (0.0, 0.0)
        };

        let z_mech = Complex64::new(b_mech + r_rad, omega * m_vac - k_eff / omega + x_rad);
        let y_c = Complex64::new(0.0, omega * self.clamped_capacitance);
        let eta = summary.transformer_ratio_n_per_v;
        let y_mot = if eta > 0.0 {
            if z_mech.norm_sqr() == 0.0 {
                return Err(BankError::DynamicRange.into());
            }
            Complex64::new(eta * eta, 0.0) / z_mech
        } else {
            Complex64::new(0.0, 0.0)
        };
        let z_in = Complex64::new(1.0, 0.0) / (y_c + y_mot);
        if z_in.re.is_finite() && z_in.im.is_finite() {
            Ok(PortImpedance::Finite(ElectricalImpedance::from_base(z_in)))
        } else {
            Err(BankError::DynamicRange.into())
        }
    }

    /// Equivalent single-mode Butterworth–Van Dyke [`BvdLoad<1>`] evaluated at the
    /// fluid-loaded fundamental resonance.
    pub fn to_bvd(&self, fluid: PmutFluidLoad) -> Result<BvdLoad<1>, PmutError> {
        let summary = self.modal_summary(fluid)?;
        let eta = summary.transformer_ratio_n_per_v;
        if !(eta > 0.0 && eta.is_finite()) {
            return Err(PmutError::InvalidGeometry);
        }
        let (m_vac, _) = self.modal_integrals();
        let b_mech = (m_vac * self.omega_vac) / self.mechanical_q;
        let omega_r = TAU * summary.loaded_frequency.into_base();

        let area_factor = self.fundamental.volume;
        let a_rad = self.membrane_area().into_base() * (area_factor * area_factor);
        let rho_f = fluid.density.into_base();
        let c_f = fluid.sound_speed.into_base();
        let sides = if fluid.double_sided { 2.0 } else { 1.0 };
        let r_rad = if rho_f > 0.0 && c_f > 0.0 {
            let ka2 = 2.0 * (omega_r / c_f) * self.equivalent_radius();
            sides * rho_f * c_f * a_rad * piston_r1(ka2)
        } else {
            0.0
        };

        let eta2 = eta * eta;
        let rm = (b_mech + r_rad) / eta2;
        let lm = summary.effective_mass.into_base() / eta2;
        let cm = eta2 / summary.effective_stiffness.into_base();
        Ok(BvdLoad::with_modes(
            summary.clamped_capacitance,
            [MotionalBranch {
                resistance: ElectricalImpedance::from_base(rm),
                inductance: Inductance::from_base(lm),
                capacitance: Capacitance::from_base(cm),
            }],
        )?)
    }
}

/// Solve exact fundamental vacuum angular frequency `omega_vac` with uniform in-plane
/// stress resultant `N_r`.
fn solve_vacuum_omega(geometry: PmutGeometry, d: f64, mu: f64, n_r: f64) -> Result<f64, PmutError> {
    match geometry {
        PmutGeometry::Circular { radius } => {
            let a = radius.into_base();
            // Dimensionless tension parameter tau = N_r a^2 / D.
            // Critical buckling load for a clamped circular plate is tau_crit = -j_{1,1}^2 = -14.68197.
            let tau = n_r * a * a / d;
            const BUCKLE_CIRC: f64 = -14.681_970_642;
            if tau <= BUCKLE_CIRC + 1e-6 {
                return Err(PmutError::Buckled);
            }
            // Exact characteristic equation:
            //   x1 = k1 * a, x2 = k2 * a, with x2^2 - x1^2 = tau, and x1^2 * x2^2 = mu omega^2 a^4 / D.
            //   f(x1) = x1 J_1(x1) (e^{-x2} I_0(x2)) + x2 J_0(x1) (e^{-x2} I_1(x2)) = 0
            // Note: for tau >= 0, x1 in (2.4048255577, 3.1962206165].
            // For BUCKLE_CIRC < tau < 0, x1^2 > -tau so x2 = sqrt(x1^2 + tau) > 0, and
            // x1 lies in (sqrt(-tau), 3.8317059702).
            let eval_char = |x1: f64| -> f64 {
                let x2_sq = x1 * x1 + tau;
                if x2_sq <= 0.0 {
                    // Below buckling cutoff: imaginary x2 => I_n(j y) = j^n J_n(y).
                    let y = (-x2_sq).sqrt();
                    x1 * bessel_j1(x1) * bessel_j0(y) - y * bessel_j0(x1) * bessel_j1(y)
                } else {
                    let x2 = x2_sq.sqrt();
                    x1 * bessel_j1(x1) * bessel_i0_scaled(x2)
                        + x2 * bessel_j0(x1) * bessel_i1_scaled(x2)
                }
            };

            // For tau >= 0: at x1 = j_{0,1} = 2.4048255577, J_0 = 0 and J_1 > 0 => f > 0.
            // At x1 = 3.1962206166 (pure plate root for tau = 0), J_0 < 0 and f <= 0.
            // For BUCKLE_CIRC < tau < 0: physical omega^2 > 0 requires x1 > sqrt(-tau),
            // where f(sqrt(-tau)) > 0 and f(j_{1,1}) < 0 strictly!
            let mut lo = if tau < 0.0 {
                (-tau).sqrt().max(3.196_220_616_5)
            } else {
                2.404_825_557_695_773
            };
            let mut hi = if tau >= 0.0 {
                3.196_220_616_6
            } else {
                3.831_705_970_207_512
            };
            // Ensure bracket contains sign change (handles tau == 0 cleanly).
            let f_lo = eval_char(lo);
            let f_hi = eval_char(hi);
            let x1 = if f_lo.abs() < 1e-13 {
                lo
            } else if f_hi.abs() < 1e-13 {
                hi
            } else {
                if f_lo * f_hi > 0.0 {
                    // Fallback scan strictly within the physical omega^2 > 0 interval (scan_lo, j_{1,1}).
                    let scan_lo = if tau < 0.0 {
                        (-tau).sqrt() + 1e-12
                    } else {
                        0.05
                    };
                    let mut found = None;
                    let steps = 200;
                    let mut prev_x = scan_lo;
                    let mut prev_f = eval_char(prev_x);
                    for i in 1..=steps {
                        let x = scan_lo + (3.8317 - scan_lo) * (i as f64 / steps as f64);
                        let fx = eval_char(x);
                        if prev_f * fx <= 0.0 {
                            found = Some((prev_x, x));
                            break;
                        }
                        prev_x = x;
                        prev_f = fx;
                    }
                    let (a_b, b_b) = found.ok_or(PmutError::Buckled)?;
                    lo = a_b;
                    hi = b_b;
                }
                let sign_lo = eval_char(lo).signum();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    if eval_char(mid) * sign_lo > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                0.5 * (lo + hi)
            };
            let x2_sq = x1 * x1 + tau;
            let lambda4 = x1 * x1 * x2_sq;
            if !(lambda4.is_finite() && lambda4 > 0.0) {
                return Err(PmutError::Buckled);
            }
            Ok((lambda4 * d / (mu * a.powi(4))).sqrt())
        }
        PmutGeometry::Square { side } => {
            let l = side.into_base();
            // Dimensionless biaxial tension parameter tau = N_r L^2 / D.
            // Solve exact 2D symmetric clamped-plate Galerkin eigenproblem
            //   (K_b + tau K_g) c = lambda^4 M c
            // on [-1/2, 1/2]^2 using clamped polynomial basis phi_m(xi) = (1/4 - xi^2)^2 xi^(2m)
            // (exact closed-form Beta-function rational integrals, 1D Cholesky mass orthonormalization,
            // and symmetric Jacobi eigensolver).
            let tau = n_r * l * l / d;
            let lambda4 = solve_square_clamped_galerkin_lambda4(tau)?;
            if !(lambda4.is_finite() && lambda4 > 0.0) {
                return Err(PmutError::Buckled);
            }
            Ok((lambda4 * d / (mu * l.powi(4))).sqrt())
        }
    }
}

/// Exact rational Beta-function integral `int_{-1}^1 (1 - t^2)^q t^p dt` for even `p >= 0`
/// and `q in 0..=4`: `q! * 2^(q + 1) / prod_{j=0}^q (p + 1 + 2j)` (zero subtraction error).
fn beta_even_integral(p: usize, q: usize) -> f64 {
    debug_assert!(p.is_multiple_of(2));
    const NUM: [f64; 5] = [2.0, 4.0, 16.0, 96.0, 768.0];
    let mut denom = 1.0;
    for j in 0..=q {
        denom *= (p + 1 + 2 * j) as f64;
    }
    NUM[q] / denom
}

/// Solve the fundamental eigenvalue `lambda^4 = mu omega^2 L^4 / D` of a clamped square plate
/// under uniform biaxial tension `tau = N_r L^2 / D` via a pure-Rust symmetric 2D Galerkin
/// formulation on `[-1/2, 1/2]^2` using clamped basis functions `phi_m(xi) = (1/4 - xi^2)^2 xi^(2m)`
/// (equivalently `psi_m(t) = (1 - t^2)^2 t^(2m)` on `t = 2 xi in [-1, 1]`).
#[allow(clippy::needless_range_loop)]
fn solve_square_clamped_galerkin_lambda4(tau: f64) -> Result<f64, PmutError> {
    if !tau.is_finite() {
        return Err(PmutError::InvalidStack);
    }
    // 7 even 1D basis functions -> 28 D_4-symmetric 2D basis functions (polynomial degree up to 16).
    const P: usize = 7;
    const N: usize = P * (P + 1) / 2;

    // 1. Exact closed-form 1D mass A, gradient B, and curvature C matrices on t in [-1, 1].
    let mut a_mat = [[0.0_f64; P]; P];
    let mut b_mat = [[0.0_f64; P]; P];
    let mut c_mat = [[0.0_f64; P]; P];

    // Represent psi''_m(t) = sum_k coeff * (1 - t^2)^q * t^p (3 terms per basis function).
    let d2_terms = |m: usize| -> [(f64, usize, usize); 3] {
        let mf = m as f64;
        let c0 = if m >= 1 {
            2.0 * mf * (2.0 * mf - 1.0)
        } else {
            0.0
        };
        let p0 = if m >= 1 { 2 * m - 2 } else { 0 };
        [
            (c0, 2, p0),
            (-4.0 * (4.0 * mf + 1.0), 1, 2 * m),
            (8.0, 0, 2 * m + 2),
        ]
    };

    for m in 0..P {
        for n in m..P {
            let s = 2 * (m + n);
            let a_mn = beta_even_integral(s, 4);
            let b_mn = (if m >= 1 && n >= 1 {
                4.0 * (m * n) as f64 * beta_even_integral(s - 2, 4)
            } else {
                0.0
            }) - 8.0 * (m + n) as f64 * beta_even_integral(s, 3)
                + 16.0 * beta_even_integral(s + 2, 2);

            let tm = d2_terms(m);
            let tn = d2_terms(n);
            let mut c_mn = 0.0;
            for &(cm, qm, pm) in &tm {
                if cm == 0.0 {
                    continue;
                }
                for &(cn, qn, pn) in &tn {
                    if cn == 0.0 {
                        continue;
                    }
                    c_mn += cm * cn * beta_even_integral(pm + pn, qm + qn);
                }
            }

            a_mat[m][n] = a_mn;
            a_mat[n][m] = a_mn;
            b_mat[m][n] = b_mn;
            b_mat[n][m] = b_mn;
            c_mat[m][n] = c_mn;
            c_mat[n][m] = c_mn;
        }
    }

    // 2. Cholesky factorization A = L L^T of the 1D mass matrix and congruence transforms
    //    B_hat = L^{-1} B L^{-T}, C_hat = L^{-1} C L^{-T}, making 2D mass M_hat = I_N exactly!
    let mut l_chol = [[0.0_f64; P]; P];
    for i in 0..P {
        for j in 0..=i {
            let mut sum = a_mat[i][j];
            for k in 0..j {
                sum -= l_chol[i][k] * l_chol[j][k];
            }
            if i == j {
                if !(sum > 0.0 && sum.is_finite()) {
                    return Err(PmutError::InvalidStack);
                }
                l_chol[i][j] = sum.sqrt();
            } else {
                l_chol[i][j] = sum / l_chol[j][j];
            }
        }
    }

    // Compute L^{-1} (lower triangular).
    let mut l_inv = [[0.0_f64; P]; P];
    for i in 0..P {
        l_inv[i][i] = 1.0 / l_chol[i][i];
        for j in 0..i {
            let mut sum = 0.0;
            for k in j..i {
                sum += l_chol[i][k] * l_inv[k][j];
            }
            l_inv[i][j] = -sum / l_chol[i][i];
        }
    }

    let congruence = |mat: &[[f64; P]; P]| -> [[f64; P]; P] {
        let mut tmp = [[0.0_f64; P]; P];
        for i in 0..P {
            for j in 0..P {
                let mut s = 0.0;
                for k in 0..=i {
                    s += l_inv[i][k] * mat[k][j];
                }
                tmp[i][j] = s;
            }
        }
        let mut out = [[0.0_f64; P]; P];
        for i in 0..P {
            for j in i..P {
                let mut s = 0.0;
                for k in 0..=j {
                    s += tmp[i][k] * l_inv[j][k];
                }
                out[i][j] = s;
                out[j][i] = s;
            }
        }
        out
    };

    let b_hat = congruence(&b_mat);
    let c_hat = congruence(&c_mat);

    // 3. Assemble D_4-symmetric N x N Galerkin stiffness matrix H = K_b_hat + tau * K_g_hat.
    let mut pairs = [(0usize, 0usize); N];
    let mut idx = 0;
    for m in 0..P {
        for n in m..P {
            pairs[idx] = (m, n);
            idx += 1;
        }
    }

    let k_raw = |a: usize, b: usize, c: usize, d: usize| -> f64 {
        let dac = if a == c { 1.0 } else { 0.0 };
        let dbd = if b == d { 1.0 } else { 0.0 };
        let kb = 16.0 * (c_hat[a][c] * dbd + 2.0 * b_hat[a][c] * b_hat[b][d] + dac * c_hat[b][d]);
        let kg = 4.0 * (b_hat[a][c] * dbd + dac * b_hat[b][d]);
        kb + tau * kg
    };

    let mut h_mat = [[0.0_f64; N]; N];
    let sqrt2 = std::f64::consts::SQRT_2;
    for i in 0..N {
        let (m, n) = pairs[i];
        for j in i..N {
            let (p, q) = pairs[j];
            let val = match (m == n, p == q) {
                (true, true) => k_raw(m, m, p, p),
                (true, false) => sqrt2 * k_raw(m, m, p, q),
                (false, true) => sqrt2 * k_raw(m, n, p, p),
                (false, false) => k_raw(m, n, p, q) + k_raw(m, n, q, p),
            };
            h_mat[i][j] = val;
            h_mat[j][i] = val;
        }
    }

    // 4. Symmetric cyclic Jacobi eigenvalue solver to extract minimum eigenvalue lambda^4.
    for _sweep in 0..50 {
        let mut converged = true;
        for p in 0..N {
            for q in (p + 1)..N {
                let apq = h_mat[p][q];
                let app = h_mat[p][p];
                let aqq = h_mat[q][q];
                let pair_tol = 1e-14 * (app.abs() + aqq.abs()).max(1e-12);
                if apq.abs() <= pair_tol {
                    continue;
                }
                converged = false;
                let tau_j = (aqq - app) / (2.0 * apq);
                let t = if tau_j >= 0.0 {
                    1.0 / (tau_j + tau_j.hypot(1.0))
                } else {
                    -1.0 / (-tau_j + tau_j.hypot(1.0))
                };
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                let rho = s / (1.0 + c);

                h_mat[p][p] = app - t * apq;
                h_mat[q][q] = aqq + t * apq;
                h_mat[p][q] = 0.0;
                h_mat[q][p] = 0.0;

                for r in 0..N {
                    if r != p && r != q {
                        let arp = h_mat[r][p];
                        let arq = h_mat[r][q];
                        let nrp = arp - s * (arq + rho * arp);
                        let nrq = arq + s * (arp - rho * arq);
                        h_mat[r][p] = nrp;
                        h_mat[p][r] = nrp;
                        h_mat[r][q] = nrq;
                        h_mat[q][r] = nrq;
                    }
                }
            }
        }
        if converged {
            break;
        }
    }

    let mut min_eig = f64::INFINITY;
    for (i, row) in h_mat.iter().enumerate() {
        let e = row[i];
        if e < min_eig {
            min_eig = e;
        }
    }
    if !(min_eig.is_finite() && min_eig > 1e-6) {
        return Err(PmutError::Buckled);
    }
    Ok(min_eig)
}
