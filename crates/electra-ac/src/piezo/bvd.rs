//! Butterworth–Van Dyke electrical port with one or more motional modes and optional
//! electromechanical two-port coupling.
use super::bender::{BenderMode, ForceFactor};
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Force, Frequency, Inductance, PortImpedance,
    pdn::{BankError, SeriesCapacitor, parallel_impedance, series_admittance},
};
use aequitas::systems::si::quantities::{
    AngularFrequency, Area, DampingCoefficient, Length, Mass, SpringStiffness, Velocity,
};
use std::f64::consts::TAU;

/// Lossless series resonance of the motional branch in a BVD equivalent circuit.
///
/// # Errors
/// Returns a component error for nonpositive or nonfinite inputs, or a frequency
/// error for an unrepresentable result.
pub fn bvd_series_resonance(l: Inductance, c: Capacitance) -> Result<Frequency, BankError> {
    let (l, c) = (l.into_base(), c.into_base());
    if !l.is_finite() || l <= 0.0 {
        return Err(BankError::Inductance);
    }
    if !c.is_finite() || c <= 0.0 {
        return Err(BankError::Capacitance);
    }
    // Taking square roots first avoids overflow or underflow of the LC product.
    let hz = TAU.recip() / l.sqrt() / c.sqrt();
    if !hz.is_finite() || hz <= 0.0 {
        return Err(BankError::Frequency);
    }
    Ok(Frequency::from_base(hz))
}

/// Lossless single-mode BVD antiresonance with the clamped capacitance in
/// parallel with the series branch. The square of this frequency is the sum
/// of the squared resonance frequencies computed with each capacitance.
///
/// # Errors
/// Returns the same errors as [`bvd_series_resonance`].
pub fn bvd_anti_resonance(
    l: Inductance,
    c: Capacitance,
    clamped: Capacitance,
) -> Result<Frequency, BankError> {
    let series = bvd_series_resonance(l, c)?.into_base();
    let shunt = bvd_series_resonance(l, clamped)?.into_base();
    let hz = series.hypot(shunt);
    if !hz.is_finite() {
        return Err(BankError::Frequency);
    }
    Ok(Frequency::from_base(hz))
}

/// Series resistance, inductance and capacitance of one motional mode.
#[derive(Clone, Copy, Debug, Default)]
pub struct MotionalBranch {
    /// Mechanical and radiation loss.
    pub resistance: ElectricalImpedance,
    /// Modal mass in electrical units.
    pub inductance: Inductance,
    /// Modal compliance in electrical units.
    pub capacitance: Capacitance,
}

impl MotionalBranch {
    /// Branch from its compliance, series resonance and quality factor:
    /// `L = 1 / (w^2 C)` and `R = w L / Q`. All three must be positive and finite;
    /// a quality factor that is not returns [`BankError::Resistance`].
    pub fn resonant(
        capacitance: Capacitance,
        series: Frequency,
        quality: f64,
    ) -> Result<Self, BankError> {
        let (c, w) = (
            capacitance.into_base(),
            crate::angular::angular(series).into_base(),
        );
        if !(c.is_finite() && c > 0.) {
            return Err(BankError::Capacitance);
        }
        if !(w.is_finite() && w > 0.) {
            return Err(BankError::Frequency);
        }
        let l = 1. / (w * w * c);
        let r = w * l / quality;
        if !(l.is_normal() && l > 0.) {
            return Err(BankError::Inductance);
        }
        if !(r.is_normal() && r > 0.) {
            return Err(BankError::Resistance);
        }
        let branch = Self {
            resistance: ElectricalImpedance::from_base(r),
            inductance: Inductance::from_base(l),
            capacitance,
        };
        branch.series()?;
        Ok(branch)
    }

    /// The same mode in a fluid, from its loaded resonance and quality factor.
    ///
    /// The compliance stays. The added mass scales the inductance with the
    /// square of the frequency ratio, `L' = L (f / f')^2`.
    pub fn immersed(self, series: Frequency, quality: f64) -> Result<Self, BankError> {
        Self::resonant(self.capacitance, series, quality)
    }

    fn series(self) -> Result<SeriesCapacitor, BankError> {
        if self.inductance.into_base() <= 0. {
            return Err(BankError::Inductance);
        }
        SeriesCapacitor::new(self.capacitance, self.resistance, self.inductance)
    }
}

/// `MODES` motional branches in parallel with one clamped capacitance.
///
/// The current of each branch is proportional to the velocity of its mode, so
/// [`Self::motional_admittance`] gives the modal motion per unit voltage.
#[derive(Clone, Copy, Debug)]
pub struct BvdLoad<const MODES: usize = 1> {
    clamped: Capacitance,
    modes: [MotionalBranch; MODES],
}

impl BvdLoad<1> {
    /// Element from a measured impedance sweep: the clamped capacitance, the series
    /// and parallel resonances of the lossless port and the motional resistance.
    /// `Cm = C0 ((fp / fs)^2 - 1)`, so `parallel` must exceed `series`.
    pub fn from_resonances(
        clamped: Capacitance,
        series: Frequency,
        parallel: Frequency,
        resistance: ElectricalImpedance,
    ) -> Result<Self, BankError> {
        let (fs, fp) = (series.into_base(), parallel.into_base());
        if !(fs > 0. && fp > fs && fp.is_finite()) {
            return Err(BankError::Frequency);
        }
        let c = clamped.into_base() * (fp - fs) * (fp + fs) / (fs * fs);
        let l = 1. / ((crate::angular::angular(series).into_base()).powi(2) * c);
        Self::new(
            resistance,
            Inductance::from_base(l),
            Capacitance::from_base(c),
            clamped,
        )
    }

    /// Construct a single-mode load. Motional inductance and both capacitances must be positive.
    pub fn new(
        r: ElectricalImpedance,
        l: Inductance,
        c: Capacitance,
        clamped: Capacitance,
    ) -> Result<Self, BankError> {
        Self::with_modes(
            clamped,
            [MotionalBranch {
                resistance: r,
                inductance: l,
                capacitance: c,
            }],
        )
    }
}

impl<const MODES: usize> BvdLoad<MODES> {
    /// Construct a load with a shared clamped capacitance. Every inductance and
    /// capacitance must be positive and every resistance nonnegative.
    pub fn with_modes(
        clamped: Capacitance,
        modes: [MotionalBranch; MODES],
    ) -> Result<Self, BankError> {
        let load = Self { clamped, modes };
        load.clamped_branch()?;
        for mode in modes {
            mode.series()?;
        }
        Ok(load)
    }
    fn clamped_branch(&self) -> Result<SeriesCapacitor, BankError> {
        SeriesCapacitor::new(
            self.clamped,
            ElectricalImpedance::default(),
            Inductance::default(),
        )
    }
    /// Clamped capacitance between the electrodes.
    pub fn clamped(&self) -> Capacitance {
        self.clamped
    }
    /// Motional branches in construction order.
    pub fn modes(&self) -> &[MotionalBranch; MODES] {
        &self.modes
    }
    /// Electrical input impedance at the electrodes, including the open DC limit.
    pub fn at(&self, frequency: Frequency) -> Result<PortImpedance, BankError> {
        let modes = self.modes.iter().map(|mode| mode.series());
        parallel_impedance(modes.chain([self.clamped_branch()]), frequency)
    }
    /// Current of each motional branch per volt across the electrodes, zero at DC.
    /// A lossless branch driven at its series resonance returns
    /// [`BankError::DynamicRange`].
    pub fn motional_admittance(
        &self,
        frequency: Frequency,
    ) -> Result<[ElectricConductance<Complex64>; MODES], BankError> {
        let mut out = [ElectricConductance::from_base(Complex64::new(0., 0.)); MODES];
        for (value, mode) in out.iter_mut().zip(&self.modes) {
            *value = ElectricConductance::from_base(series_admittance(mode.series()?, frequency)?);
        }
        Ok(out)
    }
}

/// Mechanical parameters of one piezoelectric vibration mode coupled to the electrodes via
/// an electromechanical transformer of ratio `η_m` (`N/V = A·s/m`).
///
/// The mode obeys the Garroni et al. / Mason modal equation of motion:
///
/// ```text
/// m_m q_m'' + b_m q_m' + k_m q_m = η_m V - F_load,m,
/// I_m = η_m q_m'
/// ```
///
/// yielding the exact electrical BVD motional branch:
/// `R_m = b_m / η_m²`, `L_m = m_m / η_m²`, `C_m = η_m² / k_m`.
#[derive(Clone, Copy, Debug)]
pub struct MechanicalMode {
    /// Modal mass `m_m > 0`.
    pub mass: Mass,
    /// Mechanical and/or radiation damping `b_m >= 0`.
    pub damping: DampingCoefficient,
    /// Modal stiffness `k_m > 0`.
    pub stiffness: SpringStiffness,
    /// Electromechanical force factor `η_m != 0` (`N/V = A/(m/s)`).
    pub force_factor: ForceFactor,
    /// Effective radiating surface area `A_eff,m >= 0` converting surface pressure `p` into
    /// modal load force `F_load,m = A_eff,m * p`.
    pub effective_area: Area,
}

impl MechanicalMode {
    /// Convert this mechanical mode to its equivalent electrical [`MotionalBranch`]
    /// (`R_m = b_m / η_m²`, `L_m = m_m / η_m²`, `C_m = η_m² / k_m`).
    pub fn to_motional_branch(&self) -> Result<MotionalBranch, BankError> {
        let m = self.mass.into_base();
        let b = self.damping.into_base();
        let k = self.stiffness.into_base();
        let eta = self.force_factor.into_base();
        let area = self.effective_area.into_base();
        if !(m.is_finite() && m > 0.0) {
            return Err(BankError::Inductance);
        }
        if !(k.is_finite() && k > 0.0) {
            return Err(BankError::Capacitance);
        }
        if !(b.is_finite() && b >= 0.0) {
            return Err(BankError::Resistance);
        }
        if !(eta.is_finite() && eta != 0.0 && area.is_finite() && area >= 0.0) {
            return Err(BankError::Resistance);
        }
        let eta2 = eta * eta;
        let branch = MotionalBranch {
            resistance: ElectricalImpedance::from_base(b / eta2),
            inductance: Inductance::from_base(m / eta2),
            capacitance: Capacitance::from_base(eta2 / k),
        };
        branch.series()?;
        Ok(branch)
    }

    /// Reconstruct a [`MechanicalMode`] from an electrical [`MotionalBranch`], force factor `η_m`,
    /// and effective radiating area `A_eff,m`:
    /// `m_m = L_m η_m²`, `b_m = R_m η_m²`, `k_m = η_m² / C_m`.
    pub fn from_motional_branch(
        branch: MotionalBranch,
        force_factor: ForceFactor,
        effective_area: Area,
    ) -> Result<Self, BankError> {
        branch.series()?;
        let eta = force_factor.into_base();
        let area = effective_area.into_base();
        if !(eta.is_finite() && eta != 0.0 && area.is_finite() && area >= 0.0) {
            return Err(BankError::Resistance);
        }
        let eta2 = eta * eta;
        let mode = Self {
            mass: Mass::from_base(branch.inductance.into_base() * eta2),
            damping: DampingCoefficient::from_base(branch.resistance.into_base() * eta2),
            stiffness: SpringStiffness::from_base(eta2 / branch.capacitance.into_base()),
            force_factor,
            effective_area,
        };
        mode.to_motional_branch()?;
        Ok(mode)
    }

    /// Convert a [`BenderMode`] (from [`super::Bender::bvd`]) into a [`MechanicalMode`].
    pub fn from_bender_mode(mode: &BenderMode, effective_area: Area) -> Result<Self, BankError> {
        let eta = mode.force_factor.into_base();
        let eta2 = eta * eta;
        let mech = Self {
            mass: mode.mass,
            damping: DampingCoefficient::from_base(mode.branch.resistance.into_base() * eta2),
            stiffness: mode.stiffness,
            force_factor: mode.force_factor,
            effective_area,
        };
        mech.to_motional_branch()?;
        Ok(mech)
    }

    /// Short-circuit undamped natural angular frequency `ω_m = sqrt(k_m / m_m)`.
    #[must_use]
    pub fn angular_frequency(&self) -> AngularFrequency {
        AngularFrequency::from_base((self.stiffness.into_base() / self.mass.into_base()).sqrt())
    }

    /// Short-circuit undamped natural frequency `f_m = ω_m / (2π)`.
    #[must_use]
    pub fn resonant_frequency(&self) -> Frequency {
        Frequency::from_base(self.angular_frequency().into_base() / TAU)
    }

    /// Dimensionless modal damping ratio `ζ_m = b_m / (2 sqrt(k_m m_m))`.
    #[must_use]
    pub fn damping_ratio(&self) -> Dimensionless {
        let denom = 2.0 * (self.stiffness.into_base() * self.mass.into_base()).sqrt();
        Dimensionless::from_base(self.damping.into_base() / denom)
    }

    /// Complex mechanical impedance `Z_mech,m(ω) = b_m + j (ω m_m - k_m / ω)` (`N·s/m`).
    pub fn mechanical_impedance(&self, frequency: Frequency) -> Result<Complex64, BankError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0) {
            return Err(BankError::Frequency);
        }
        let omega = crate::angular::angular(frequency).into_base();
        if !omega.is_finite() {
            return Err(BankError::DynamicRange);
        }
        let re = self.damping.into_base();
        let im = omega * self.mass.into_base() - self.stiffness.into_base() / omega;
        if !(re.is_finite() && im.is_finite()) {
            return Err(BankError::DynamicRange);
        }
        Ok(Complex64::new(re, im))
    }
}

/// Frequency-domain electromechanical state of an [`ElectromechanicalBvd`] transducer under
/// simultaneous electrical voltage excitation `V` and external modal acoustic load forces `F_load`.
#[derive(Clone, Copy, Debug)]
pub struct ElectromechanicalFrequencyPoint<const MODES: usize = 1> {
    /// Total electrical terminal current `I = jω C_0 V + Σ_m η_m v_m`.
    pub terminal_current: ElectricCurrent<Complex64>,
    /// Modal velocities `v_m = (η_m V - F_load,m) / Z_mech,m(ω)`.
    pub modal_velocities: [Velocity<Complex64>; MODES],
    /// Modal displacements `q_m = v_m / (jω)`.
    pub modal_displacements: [Length<Complex64>; MODES],
}

/// Multi-mode electromechanical Butterworth–Van Dyke transducer combining an electrical
/// [`BvdLoad<MODES>`] port with per-mode mechanical parameters (`m_m, b_m, k_m, η_m, A_eff,m`).
///
/// Unlike impedance-only [`BvdLoad`], this type exposes both sides of the electromechanical
/// transformer so external acoustic loads `F_load,m` act in series with each motional branch
/// (`V_mech,m = F_load,m / η_m`) and modal velocities/displacements can be read back directly.
#[derive(Clone, Copy, Debug)]
pub struct ElectromechanicalBvd<const MODES: usize = 1> {
    electrical: BvdLoad<MODES>,
    mechanical: [MechanicalMode; MODES],
}

impl<const MODES: usize> ElectromechanicalBvd<MODES> {
    /// Construct a validated `MODES`-mode electromechanical BVD model from clamped capacitance
    /// `C_0` and per-mode mechanical parameters.
    pub fn new(clamped: Capacitance, modes: [MechanicalMode; MODES]) -> Result<Self, BankError> {
        let mut branches = [MotionalBranch::default(); MODES];
        for (dst, mode) in branches.iter_mut().zip(&modes) {
            *dst = mode.to_motional_branch()?;
        }
        let electrical = BvdLoad::with_modes(clamped, branches)?;
        Ok(Self {
            electrical,
            mechanical: modes,
        })
    }

    /// Construct from an existing [`BvdLoad<MODES>`] and per-mode force factors `η_m` and
    /// effective radiating areas `A_eff,m`.
    pub fn from_bvd(
        electrical: BvdLoad<MODES>,
        force_factors: [ForceFactor; MODES],
        effective_areas: [Area; MODES],
    ) -> Result<Self, BankError> {
        let mut mechanical = [MechanicalMode {
            mass: Mass::default(),
            damping: DampingCoefficient::default(),
            stiffness: SpringStiffness::default(),
            force_factor: ForceFactor::default(),
            effective_area: Area::default(),
        }; MODES];
        for i in 0..MODES {
            mechanical[i] = MechanicalMode::from_motional_branch(
                electrical.modes()[i],
                force_factors[i],
                effective_areas[i],
            )?;
        }
        Ok(Self {
            electrical,
            mechanical,
        })
    }

    /// Equivalent electrical-side [`BvdLoad<MODES>`].
    #[must_use]
    pub fn electrical(&self) -> &BvdLoad<MODES> {
        &self.electrical
    }

    /// Clamped electrical capacitance `C_0`.
    #[must_use]
    pub fn clamped(&self) -> Capacitance {
        self.electrical.clamped()
    }

    /// Per-mode mechanical parameters in mode order.
    #[must_use]
    pub fn mechanical(&self) -> &[MechanicalMode; MODES] {
        &self.mechanical
    }

    /// Evaluate the coupled two-port response at `frequency` for terminal voltage phasor `voltage`
    /// and opposing external modal load forces `external_forces` (`F_load,m`).
    pub fn evaluate(
        &self,
        frequency: Frequency,
        voltage: ElectricPotential<Complex64>,
        external_forces: &[Force<Complex64>; MODES],
    ) -> Result<ElectromechanicalFrequencyPoint<MODES>, BankError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0) {
            return Err(BankError::Frequency);
        }
        let omega = crate::angular::angular(frequency).into_base();
        if !omega.is_finite() {
            return Err(BankError::DynamicRange);
        }
        let v = voltage.into_base();
        if !(v.re.is_finite() && v.im.is_finite()) {
            return Err(BankError::DynamicRange);
        }
        let jw = Complex64::new(0.0, omega);
        let mut i_total = jw * self.clamped().into_base() * v;
        if !(i_total.re.is_finite() && i_total.im.is_finite()) {
            return Err(BankError::DynamicRange);
        }
        let mut modal_velocities = [Velocity::from_base(Complex64::new(0.0, 0.0)); MODES];
        let mut modal_displacements = [Length::from_base(Complex64::new(0.0, 0.0)); MODES];
        for i in 0..MODES {
            let mode = &self.mechanical[i];
            let f_load = external_forces[i].into_base();
            if !(f_load.re.is_finite() && f_load.im.is_finite()) {
                return Err(BankError::DynamicRange);
            }
            let z_m = mode.mechanical_impedance(frequency)?;
            if z_m.re == 0.0 && z_m.im == 0.0 {
                return Err(BankError::DynamicRange);
            }
            let eta = mode.force_factor.into_base();
            let drive = v * eta - f_load;
            if !(drive.re.is_finite() && drive.im.is_finite()) {
                return Err(BankError::DynamicRange);
            }
            let vel = scaled_div(drive, z_m)?;
            let disp = Complex64::new(vel.im / omega, -vel.re / omega);
            if !(disp.re.is_finite() && disp.im.is_finite()) {
                return Err(BankError::DynamicRange);
            }
            modal_velocities[i] = Velocity::from_base(vel);
            modal_displacements[i] = Length::from_base(disp);
            i_total += vel * eta;
            if !(i_total.re.is_finite() && i_total.im.is_finite()) {
                return Err(BankError::DynamicRange);
            }
        }
        Ok(ElectromechanicalFrequencyPoint {
            terminal_current: ElectricCurrent::from_base(i_total),
            modal_velocities,
            modal_displacements,
        })
    }
}

/// Scale the denominator before squaring so finite complex numbers around `1e±200` divide cleanly.
fn scaled_div(num: Complex64, den: Complex64) -> Result<Complex64, BankError> {
    let scale = den.re.abs().max(den.im.abs());
    if !scale.is_finite() || scale == 0.0 {
        return Err(BankError::DynamicRange);
    }
    let u = den.re / scale;
    let v = den.im / scale;
    let norm = u.mul_add(u, v * v);
    let nr = (num.re / scale) / norm;
    let ni = (num.im / scale) / norm;
    let q = Complex64::new(nr.mul_add(u, ni * v), ni.mul_add(u, -(nr * v)));
    if !(q.re.is_finite() && q.im.is_finite()) {
        return Err(BankError::DynamicRange);
    }
    Ok(q)
}
