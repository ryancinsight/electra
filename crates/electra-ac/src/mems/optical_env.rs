//! Optical MEMS (MOEMS), environmental/pressure/gas/microfluidic MEMS, and
//! power/energy-harvesting MEMS (`VibrationHarvester`, `MicroTeg`).
use crate::{
    Angle, AngularFrequency, Capacitance, Dimensionless, ElasticModulus, ElectricPotential,
    ElectricalImpedance, Frequency, Length, Power, Pressure, Time, Torque,
};
use aequitas::systems::si::quantities::{
    Acceleration, Area, DampingCoefficient, Mass, MomentOfInertia, SpringStiffness,
    TemperatureDifference, ThermalConductivity, Velocity,
};
use std::f64::consts::{PI, TAU};

/// Torsional spring stiffness (`N·m / rad`), defined as `Torque / Angle`.
pub type TorsionalStiffness = <Torque as std::ops::Div<Angle>>::Output;

/// Torsional viscous damping (`N·m·s / rad`), defined as `TorsionalStiffness * Time`.
pub type TorsionalDamping = <TorsionalStiffness as std::ops::Mul<Time>>::Output;

/// 1D/2D torsional scanning micromirror (DMD / LiDAR / AR-VR MOEMS).
#[derive(Clone, Copy, Debug)]
pub struct ScanningMicromirror {
    /// Mirror plate moment of inertia `J`.
    pub inertia: MomentOfInertia,
    /// Torsional spring stiffness `k_theta` (`N·m/rad`).
    pub torsional_stiffness: TorsionalStiffness,
    /// Torsional viscous damping `b_theta` (`N·m·s/rad`).
    pub torsional_damping: TorsionalDamping,
    /// Mirror plate diameter `D`.
    pub diameter: Length,
}

impl ScanningMicromirror {
    /// Torsional resonant frequency `f_0 = sqrt(k_theta / J) / (2 pi)`.
    #[must_use]
    pub fn resonant_frequency(&self) -> Frequency {
        AngularFrequency::from_base(
            (self.torsional_stiffness.into_base() / self.inertia.into_base()).sqrt(),
        )
        .frequency()
    }

    /// Mechanical quality factor `Q = sqrt(k_theta J) / b_theta`.
    #[must_use]
    pub fn quality_factor(&self) -> Dimensionless {
        Dimensionless::from_base(
            (self.torsional_stiffness.into_base() * self.inertia.into_base()).sqrt()
                / self.torsional_damping.into_base().max(1e-30),
        )
    }

    /// Peak optical scan angle (`2 * theta_mech`) under sinusoidal torque amplitude `torque` at resonance.
    #[must_use]
    pub fn optical_scan_angle_at_resonance(&self, torque: Torque) -> Angle {
        let theta_mech = (torque.into_base() / self.torsional_stiffness.into_base())
            * self.quality_factor().into_base();
        Angle::from_base(2.0 * theta_mech)
    }
}

/// Tunable MEMS Fabry–Pérot optical interferometer filter.
#[derive(Clone, Copy, Debug)]
pub struct FabryPerotMems {
    /// Mirror power reflectance `R in (0, 1)`.
    pub reflectance: Dimensionless,
    /// Cavity medium refractive index `n`.
    pub refractive_index: Dimensionless,
}

impl FabryPerotMems {
    /// Coefficient of finesse `F = 4 R / (1 - R)^2`.
    #[must_use]
    pub fn finesse_coefficient(&self) -> f64 {
        let r = self.reflectance.into_base().clamp(0.0, 0.999_999);
        4.0 * r / (1.0 - r).powi(2)
    }

    /// Exact Airy optical power transmittance `T(lambda, gap) = 1 / (1 + F sin^2(2 pi n g / lambda))`.
    #[must_use]
    pub fn transmittance(&self, wavelength: Length, gap: Length) -> Dimensionless {
        let f_coeff = self.finesse_coefficient();
        let phase =
            TAU * self.refractive_index.into_base() * gap.into_base() / wavelength.into_base();
        let s = phase.sin();
        Dimensionless::from_base(1.0 / (1.0 + f_coeff * s * s))
    }

    /// Free spectral range (FSR) in meters around wavelength `lambda` at gap `g`.
    #[must_use]
    pub fn free_spectral_range(&self, wavelength: Length, gap: Length) -> Length {
        let lam = wavelength.into_base();
        Length::from_base((lam * lam) / (2.0 * self.refractive_index.into_base() * gap.into_base()))
    }
}

/// Pressure sensor reference mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PressureMode {
    /// Sealed vacuum cavity reference.
    Absolute,
    /// Ambient atmospheric reference.
    Gauge,
    /// Two-port differential pressure reference.
    Differential,
}

/// Clamped diaphragm MEMS pressure sensor (capacitive and piezoresistive readout).
#[derive(Clone, Copy, Debug)]
pub struct MemsPressureSensor {
    /// Absolute, gauge, or differential mode.
    pub mode: PressureMode,
    /// Circular diaphragm radius `a`.
    pub radius: Length,
    /// Diaphragm thickness `h`.
    pub thickness: Length,
    /// Young's modulus `E`.
    pub youngs_modulus: ElasticModulus,
    /// Poisson's ratio `nu`.
    pub poisson_ratio: Dimensionless,
    /// Nominal gap `g_0` (for capacitive readout).
    pub gap: Length,
    /// Piezoresistive Wheatstone gauge factor sensitivity (`V / (V·Pa)`).
    pub bridge_sensitivity_per_pa: f64,
}

impl MemsPressureSensor {
    /// Center deflection `w_0 = 3 (1 - nu^2) P a^4 / (16 E h^3)` under small-deflection Kirchhoff theory.
    #[must_use]
    pub fn center_deflection(&self, pressure: Pressure) -> Length {
        let a = self.radius.into_base();
        let h = self.thickness.into_base();
        let p = pressure.into_base();
        let nu = self.poisson_ratio.into_base();
        let w = 3.0 * (1.0 - nu * nu) * p * a.powi(4)
            / (16.0 * self.youngs_modulus.into_base() * h.powi(3));
        Length::from_base(w)
    }

    /// Approximate capacitive change `Delta_C` for uniform diaphragm pressure `pressure`
    /// using the exact clamped profile `w(r) = w_0 (1 - r^2/a^2)^2`.
    #[must_use]
    pub fn capacitance(&self, pressure: Pressure) -> Capacitance {
        let a = self.radius.into_base();
        let g = self.gap.into_base();
        let w0 = self
            .center_deflection(pressure)
            .into_base()
            .clamp(-0.9 * g, 0.9 * g);
        let c0 = 8.854_187_812_8e-12 * PI * a * a / g;
        // First-order exact spatial average of 1/(1 - u(1-r^2/a^2)^2) = 1 + u/3 + u^2/5 + u^3/7.
        let u = w0 / g;
        let factor = 1.0 + u / 3.0 + u * u / 5.0 + u.powi(3) / 7.0;
        Capacitance::from_base(c0 * factor)
    }

    /// Piezoresistive Wheatstone bridge differential output voltage for supply `v_exc`.
    #[must_use]
    pub fn bridge_output(&self, pressure: Pressure, v_exc: ElectricPotential) -> ElectricPotential {
        ElectricPotential::from_base(
            v_exc.into_base() * self.bridge_sensitivity_per_pa * pressure.into_base(),
        )
    }
}

/// MOX micro-hotplate gas sensor / Pirani vacuum gauge thermal model.
#[derive(Clone, Copy, Debug)]
pub struct MicroHotplate {
    /// Solid-leg conductive thermal conductance `G_cond` (`W/K`).
    pub solid_conductance_w_per_k: f64,
    /// High-pressure continuum gas thermal conductance `G_gas` (`W/K`).
    pub gas_conductance_w_per_k: f64,
    /// Pirani transition pressure `P_0` where gas conductance reaches half maximum (`Pa`).
    pub transition_pressure: Pressure,
}

impl MicroHotplate {
    /// Pressure-dependent total thermal conductance `G(P) = G_cond + G_gas * P / (P + P_0)`.
    #[must_use]
    pub fn thermal_conductance_w_per_k(&self, pressure: Pressure) -> f64 {
        let p = pressure.into_base().max(0.0);
        let p0 = self.transition_pressure.into_base().max(1e-12);
        self.solid_conductance_w_per_k + self.gas_conductance_w_per_k * (p / (p + p0))
    }

    /// Steady-state temperature rise `Delta_T = P_heat / G(P)` above ambient.
    #[must_use]
    pub fn temperature_rise(
        &self,
        heating_power: Power,
        pressure: Pressure,
    ) -> TemperatureDifference {
        TemperatureDifference::from_base(
            heating_power.into_base() / self.thermal_conductance_w_per_k(pressure),
        )
    }
}

/// Piezoelectric / thermal microfluidic inkjet actuator.
#[derive(Clone, Copy, Debug)]
pub struct MicrofluidicActuator {
    /// Chamber diaphragm area `A`.
    pub area: Area,
    /// Nozzle orifice area `A_noz`.
    pub nozzle_area: Area,
    /// Effective center stroke `w_pk`.
    pub stroke: Length,
    /// Volumetric shape factor (`1/3` for clamped circular plate).
    pub shape_factor: Dimensionless,
}

impl MicrofluidicActuator {
    /// Displaced fluid droplet volume (`m^3`).
    #[must_use]
    pub fn displaced_volume_m3(&self) -> f64 {
        self.area.into_base() * self.stroke.into_base() * self.shape_factor.into_base()
    }

    /// Estimated average droplet ejection velocity for actuation pulse duration `pulse`.
    #[must_use]
    pub fn ejection_velocity(&self, pulse: Time) -> Velocity {
        Velocity::from_base(
            self.displaced_volume_m3()
                / (self.nozzle_area.into_base() * pulse.into_base().max(1e-12)),
        )
    }
}

/// Resonant piezoelectric / electrostatic MEMS vibration energy harvester.
#[derive(Clone, Copy, Debug)]
pub struct VibrationHarvester {
    /// Proof mass `m`.
    pub mass: Mass,
    /// Suspension stiffness `k`.
    pub stiffness: SpringStiffness,
    /// Parasitic mechanical damping `b_m`.
    pub mechanical_damping: DampingCoefficient,
    /// Electrical damping equivalent `b_e` at optimal load matching.
    pub electrical_damping: DampingCoefficient,
}

impl VibrationHarvester {
    /// Resonant frequency `f_0 = sqrt(k / m) / (2 pi)`.
    #[must_use]
    pub fn resonant_frequency(&self) -> Frequency {
        AngularFrequency::from_base((self.stiffness.into_base() / self.mass.into_base()).sqrt())
            .frequency()
    }

    /// Harvested average electrical power at resonance for base acceleration amplitude `base_acceleration`.
    #[must_use]
    pub fn harvested_power(&self, base_acceleration: Acceleration) -> Power {
        let m = self.mass.into_base();
        let bm = self.mechanical_damping.into_base();
        let be = self.electrical_damping.into_base();
        let f_eq = m * base_acceleration.into_base();
        Power::from_base(0.5 * be * (f_eq / (bm + be)).powi(2))
    }

    /// Theoretical maximum harvested power when `b_e == b_m`: `P_max = (m a)^2 / (8 b_m)`.
    #[must_use]
    pub fn max_power(&self, base_acceleration: Acceleration) -> Power {
        let m = self.mass.into_base();
        let bm = self.mechanical_damping.into_base().max(1e-30);
        Power::from_base((m * base_acceleration.into_base()).powi(2) / (8.0 * bm))
    }
}

/// Micro-thermoelectric generator (`uTEG`) Seebeck & `ZT` model.
#[derive(Clone, Copy, Debug)]
pub struct MicroTeg {
    /// Number of thermocouple pairs `N`.
    pub couples: usize,
    /// Effective Seebeck coefficient per couple `alpha` (`V/K`).
    pub seebeck_v_per_k: f64,
    /// Total internal electrical resistance `R_int`.
    pub internal_resistance: ElectricalImpedance,
    /// Thermal conductivity `k` of the thermopile material.
    pub thermal_conductivity: ThermalConductivity,
}

impl MicroTeg {
    /// Open-circuit Seebeck voltage `V_oc = N * alpha * dT`.
    #[must_use]
    pub fn open_circuit_voltage(&self, delta_t: TemperatureDifference) -> ElectricPotential {
        ElectricPotential::from_base(
            self.couples as f64 * self.seebeck_v_per_k * delta_t.into_base(),
        )
    }

    /// Maximum matched-load electrical output power `P_max = V_oc^2 / (4 R_int)`.
    #[must_use]
    pub fn max_power(&self, delta_t: TemperatureDifference) -> Power {
        let voc = self.open_circuit_voltage(delta_t).into_base();
        Power::from_base((voc * voc) / (4.0 * self.internal_resistance.into_base().max(1e-30)))
    }

    /// Dimensionless thermoelectric figure of merit `Z T = S^2 * T / (rho * k)`.
    #[must_use]
    pub fn figure_of_merit_zt(&self, resistivity_ohm_m: f64, temp_k: f64) -> Dimensionless {
        let s = self.seebeck_v_per_k;
        let k = self.thermal_conductivity.into_base().max(1e-30);
        Dimensionless::from_base((s * s * temp_k) / (resistivity_ohm_m.max(1e-30) * k))
    }
}
