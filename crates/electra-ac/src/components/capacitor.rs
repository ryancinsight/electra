//! Realistic capacitor technologies (ceramic, film, mica/glass, vacuum/gas, electrolytic,
//! tantalum, niobium, varactor) and multi-branch supercapacitors (EDLC, pseudocapacitor, LIC).
//!
//! [`RealCapacitor`] implements [`CapacitorBranch`] so every technology plugs directly into
//! [`crate::pdn::CapacitorBank`] and [`crate::pdn::parallel_impedance_of`].
use crate::{
    Capacitance, Complex64, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Energy, Frequency, Inductance, PortImpedance, Power, ReciprocalTemperature,
    ThermodynamicTemperature, Time,
    pdn::{BankError, CapacitorBranch},
};
use aequitas::systems::si::quantities::{Mass, SpecificEnergy, TemperatureDifference};
use std::error::Error;
use std::f64::consts::TAU;
use std::fmt;

/// Thermal resistance (`K / W`), defined as `TemperatureDifference / Power`.
pub type ThermalResistance = <TemperatureDifference as std::ops::Div<Power>>::Output;

/// Invalid capacitor or supercapacitor parameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CapacitorError {
    /// Capacitance, ESR, ESL, voltage rating, or branch parameter is invalid.
    InvalidParameter,
    /// Temperature, frequency, or bias voltage is invalid.
    InvalidOperatingPoint,
    /// Underlying PDN bank error.
    Bank(BankError),
}

impl From<BankError> for CapacitorError {
    fn from(e: BankError) -> Self {
        Self::Bank(e)
    }
}

impl fmt::Display for CapacitorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter => f.write_str("capacitor parameters must be finite and valid"),
            Self::InvalidOperatingPoint => {
                f.write_str("capacitor operating temperature, frequency, or bias is invalid")
            }
            Self::Bank(e) => e.fmt(f),
        }
    }
}

impl Error for CapacitorError {}

/// Comprehensive capacitor dielectric and construction taxonomy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CapacitorTechnology {
    /// Class 1 ceramic (C0G / NP0): ultra-stable, negligible DC-bias derating.
    C0gNp0,
    /// Class 2 ceramic (X7R): moderate density, notable DC-bias derating.
    X7r,
    /// Class 2 ceramic (X5R): high density, strong DC-bias derating.
    X5r,
    /// Class 2 ceramic (Y5V): very high density, severe DC-bias & temperature rolloff.
    Y5v,
    /// Polyester (Mylar / PET) film capacitor.
    Polyester,
    /// Polypropylene (PP) low-loss film capacitor.
    Polypropylene,
    /// Polystyrene (PS) precision film capacitor.
    Polystyrene,
    /// Polycarbonate (PC) film capacitor.
    Polycarbonate,
    /// PTFE (Teflon) high-temperature low-loss film capacitor.
    Ptfe,
    /// Polyphenylene sulfide (PPS) film capacitor.
    Pps,
    /// Silver mica precision RF capacitor.
    SilverMica,
    /// Glass dielectric capacitor.
    Glass,
    /// Vacuum or compressed-gas high-power RF capacitor.
    VacuumGas,
    /// Wet/liquid aluminum electrolytic capacitor.
    WetAluminum,
    /// Solid polymer aluminum electrolytic (OS-CON) capacitor.
    PolymerAluminum,
    /// Hybrid polymer-liquid aluminum electrolytic capacitor.
    HybridAluminum,
    /// Solid manganese dioxide tantalum capacitor.
    TantalumMnO2,
    /// Solid polymer tantalum capacitor.
    TantalumPolymer,
    /// Hermetic wet-slug tantalum capacitor.
    WetTantalum,
    /// Niobium oxide (NbO) capacitor.
    NiobiumOxide,
    /// Voltage-variable varactor / varicap diode capacitance.
    Varactor,
}

impl CapacitorTechnology {
    /// Typical `(v_bias_scale_fraction, bias_exponent_p)` for `C(V) = C0 / (1 + (V/V0)^2)^p`
    /// where `V0 = v_bias_scale_fraction * rated_voltage`.
    #[must_use]
    pub const fn default_bias_model(self) -> (f64, f64) {
        match self {
            Self::C0gNp0
            | Self::Polyester
            | Self::Polypropylene
            | Self::Polystyrene
            | Self::Polycarbonate
            | Self::Ptfe
            | Self::Pps
            | Self::SilverMica
            | Self::Glass
            | Self::VacuumGas
            | Self::WetAluminum
            | Self::PolymerAluminum
            | Self::HybridAluminum
            | Self::TantalumMnO2
            | Self::TantalumPolymer
            | Self::WetTantalum
            | Self::NiobiumOxide => (1.0, 0.0),
            Self::X7r => (0.65, 0.35),
            Self::X5r => (0.45, 0.45),
            Self::Y5v => (0.28, 0.65),
            Self::Varactor => (0.25, 0.35),
        }
    }

    /// Typical linear temperature coefficient of capacitance (`1/K`), loss tangent `tan delta`,
    /// Arrhenius ESR activation parameter `B_esr` (K), and maximum rated temperature (K).
    #[must_use]
    pub const fn default_thermal_loss(self) -> (f64, f64, f64, f64) {
        match self {
            Self::C0gNp0 => (0.0, 0.0005, 0.0, 398.15),
            Self::X7r => (-0.0008, 0.015, 0.0, 398.15),
            Self::X5r => (-0.0012, 0.025, 0.0, 358.15),
            Self::Y5v => (-0.005, 0.05, 0.0, 358.15),
            Self::Polyester => (0.0002, 0.005, 0.0, 378.15),
            Self::Polypropylene => (-0.0002, 0.0003, 0.0, 378.15),
            Self::Polystyrene => (-0.00012, 0.0002, 0.0, 358.15),
            Self::Polycarbonate => (0.00005, 0.001, 0.0, 398.15),
            Self::Ptfe => (-0.0002, 0.0001, 0.0, 473.15),
            Self::Pps => (-0.00005, 0.0005, 0.0, 423.15),
            Self::SilverMica => (0.00002, 0.0005, 0.0, 398.15),
            Self::Glass => (0.00008, 0.0004, 0.0, 473.15),
            Self::VacuumGas => (0.0, 0.00005, 0.0, 473.15),
            Self::WetAluminum => (0.0005, 0.08, 1200.0, 378.15),
            Self::PolymerAluminum => (0.0003, 0.02, 200.0, 378.15),
            Self::HybridAluminum => (0.0004, 0.04, 600.0, 398.15),
            Self::TantalumMnO2 => (0.0004, 0.05, 350.0, 398.15),
            Self::TantalumPolymer => (0.0003, 0.02, 200.0, 398.15),
            Self::WetTantalum => (0.0003, 0.04, 800.0, 398.15),
            Self::NiobiumOxide => (0.0004, 0.05, 350.0, 378.15),
            Self::Varactor => (0.0002, 0.002, 0.0, 398.15),
        }
    }

    /// Whether this technology is polarized.
    #[must_use]
    pub const fn is_polarized(self) -> bool {
        matches!(
            self,
            Self::WetAluminum
                | Self::PolymerAluminum
                | Self::HybridAluminum
                | Self::TantalumMnO2
                | Self::TantalumPolymer
                | Self::WetTantalum
                | Self::NiobiumOxide
                | Self::Varactor
        )
    }
}

/// Complete physical specification of a realistic capacitor.
#[derive(Clone, Copy, Debug)]
pub struct CapacitorSpec {
    /// Dielectric / construction family.
    pub technology: CapacitorTechnology,
    /// Nominal zero-bias capacitance `C_0` at `ref_temp`.
    pub nominal_capacitance: Capacitance,
    /// Equivalent series resistance `ESR` at `ref_temp`.
    pub esr: ElectricalImpedance,
    /// Equivalent series inductance `ESL`.
    pub esl: Inductance,
    /// Parallel DC leakage resistance `R_leak` (`f64::INFINITY` for ideal open).
    pub leakage_resistance: ElectricalImpedance,
    /// Maximum rated DC working voltage `V_rated`.
    pub rated_voltage: ElectricPotential,
    /// Reference temperature `T_ref` (typically `298.15 K`).
    pub ref_temp: ThermodynamicTemperature,
    /// Maximum rated operating temperature `T_max`.
    pub max_temp: ThermodynamicTemperature,
    /// Rated lifetime `L_0` at `T_max` (e.g. `2000 h` = `7.2e6 s` for wet Al electrolytic).
    pub rated_life: Time,
    /// Package thermal resistance `R_theta` (`K/W`) for ripple self-heating.
    pub thermal_resistance: ThermalResistance,
    /// Linear temperature coefficient of capacitance `TCC` (`1/K`).
    pub tcc: ReciprocalTemperature,
    /// Dielectric loss tangent `tan delta`.
    pub loss_tangent: Dimensionless,
    /// Arrhenius ESR activation temperature `B_esr` (`K`): `ESR(T) = ESR_ref * exp(B_esr * (1/T - 1/T_ref))`.
    pub esr_activation: TemperatureDifference,
    /// DC-bias rolloff scale voltage `V_0` (`C(V) = C0 / (1 + (V/V0)^2)^p`).
    pub bias_scale_voltage: ElectricPotential,
    /// DC-bias rolloff exponent `p >= 0` (`0` disables derating).
    pub bias_exponent: f64,
}

impl CapacitorSpec {
    /// Construct a realistic preset for `technology` with nominal `(C_0, ESR, ESL, V_rated)`.
    #[must_use]
    pub fn preset(
        technology: CapacitorTechnology,
        nominal_capacitance: Capacitance,
        esr: ElectricalImpedance,
        esl: Inductance,
        rated_voltage: ElectricPotential,
    ) -> Self {
        let (v_frac, p) = technology.default_bias_model();
        let (tcc, tan_d, b_esr, t_max) = technology.default_thermal_loss();
        Self {
            technology,
            nominal_capacitance,
            esr,
            esl,
            leakage_resistance: ElectricalImpedance::from_base(if technology.is_polarized() {
                1e6
            } else {
                1e11
            }),
            rated_voltage,
            ref_temp: ThermodynamicTemperature::from_base(298.15),
            max_temp: ThermodynamicTemperature::from_base(t_max),
            rated_life: Time::from_base(
                if matches!(technology, CapacitorTechnology::WetAluminum) {
                    2000.0 * 3600.0
                } else {
                    50_000.0 * 3600.0
                },
            ),
            thermal_resistance: ThermalResistance::from_base(25.0),
            tcc: ReciprocalTemperature::from_base(tcc),
            loss_tangent: Dimensionless::from_base(tan_d),
            esr_activation: TemperatureDifference::from_base(b_esr),
            bias_scale_voltage: ElectricPotential::from_base(
                (v_frac * rated_voltage.into_base()).max(1e-6),
            ),
            bias_exponent: p,
        }
    }
}

/// Validated real capacitor evaluated at a DC bias voltage and operating temperature.
#[derive(Clone, Copy, Debug)]
pub struct RealCapacitor {
    spec: CapacitorSpec,
    effective_c: f64,
    effective_esr: f64,
    esl: f64,
    bias_v: f64,
    temp_k: f64,
}

impl RealCapacitor {
    /// Validate `spec` and evaluate effective capacitance/ESR at `(bias_voltage, temperature)`.
    pub fn new(
        spec: CapacitorSpec,
        bias_voltage: ElectricPotential,
        temperature: ThermodynamicTemperature,
    ) -> Result<Self, CapacitorError> {
        let c0 = spec.nominal_capacitance.into_base();
        let esr = spec.esr.into_base();
        let esl = spec.esl.into_base();
        let r_leak = spec.leakage_resistance.into_base();
        let v_rat = spec.rated_voltage.into_base();
        let t_ref = spec.ref_temp.into_base();
        let t_max = spec.max_temp.into_base();
        let v0 = spec.bias_scale_voltage.into_base();
        let v = bias_voltage.into_base();
        let t = temperature.into_base();

        if !(c0.is_finite()
            && c0 > 0.0
            && esr.is_finite()
            && esr >= 0.0
            && esl.is_finite()
            && esl >= 0.0
            && (r_leak.is_finite() || r_leak == f64::INFINITY)
            && r_leak > 0.0
            && v_rat.is_finite()
            && v_rat > 0.0
            && t_ref.is_finite()
            && t_ref > 0.0
            && t_max.is_finite()
            && t_max > 0.0
            && spec.rated_life.into_base().is_finite()
            && spec.rated_life.into_base() > 0.0
            && spec.thermal_resistance.into_base().is_finite()
            && spec.thermal_resistance.into_base() >= 0.0
            && spec.tcc.into_base().is_finite()
            && spec.loss_tangent.into_base().is_finite()
            && spec.loss_tangent.into_base() >= 0.0
            && spec.esr_activation.into_base().is_finite()
            && spec.esr_activation.into_base() >= 0.0
            && v0.is_finite()
            && v0 > 0.0
            && spec.bias_exponent.is_finite()
            && spec.bias_exponent >= 0.0)
        {
            return Err(CapacitorError::InvalidParameter);
        }
        if !(v.is_finite() && t.is_finite() && t > 0.0) {
            return Err(CapacitorError::InvalidOperatingPoint);
        }

        let temp_factor = (1.0 + spec.tcc.into_base() * (t - t_ref)).clamp(0.15, 2.0);
        let bias_factor = if spec.bias_exponent > 0.0 {
            let r = v / v0;
            (1.0 + r * r).powf(-spec.bias_exponent)
        } else {
            1.0
        };
        let effective_c = c0 * temp_factor * bias_factor;

        let b_esr = spec.esr_activation.into_base();
        let esr_scale = if b_esr > 0.0 {
            (b_esr * (1.0 / t - 1.0 / t_ref)).clamp(-10.0, 12.0).exp()
        } else {
            1.0
        };
        let effective_esr = esr * esr_scale;

        Ok(Self {
            spec,
            effective_c,
            effective_esr,
            esl,
            bias_v: v,
            temp_k: t,
        })
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &CapacitorSpec {
        &self.spec
    }

    /// Differential capacitance `C(V, T)` at the operating point.
    #[must_use]
    pub fn effective_capacitance(&self) -> Capacitance {
        Capacitance::from_base(self.effective_c)
    }

    /// Zero-bias temperature-adjusted capacitance `C_T(T)` before DC-bias derating.
    #[must_use]
    pub fn zero_bias_capacitance(&self) -> Capacitance {
        let temp_factor = (1.0
            + self.spec.tcc.into_base() * (self.temp_k - self.spec.ref_temp.into_base()))
        .clamp(0.15, 2.0);
        Capacitance::from_base(self.spec.nominal_capacitance.into_base() * temp_factor)
    }

    /// Temperature-adjusted equivalent series resistance `ESR(T)`.
    #[must_use]
    pub fn effective_esr(&self) -> ElectricalImpedance {
        ElectricalImpedance::from_base(self.effective_esr)
    }

    /// DC bias capacitance retention ratio `C(V, T) / C_0`.
    #[must_use]
    pub fn retention_ratio(&self) -> Dimensionless {
        Dimensionless::from_base(self.effective_c / self.spec.nominal_capacitance.into_base())
    }

    /// Stored charge `Q(V) = int_0^V C(u, T) du` (exact via 16-point Gauss–Legendre when `p > 0`).
    #[must_use]
    pub fn stored_charge(
        &self,
        voltage: ElectricPotential,
    ) -> aequitas::systems::si::quantities::ElectricCharge {
        let v = voltage.into_base();
        let c_t = self.spec.nominal_capacitance.into_base()
            * (1.0 + self.spec.tcc.into_base() * (self.temp_k - self.spec.ref_temp.into_base()))
                .clamp(0.15, 2.0);
        let p = self.spec.bias_exponent;
        let q = if p == 0.0 || v == 0.0 {
            c_t * v
        } else {
            let v0 = self.spec.bias_scale_voltage.into_base();
            integrate_gl16(0.0, v, |u| {
                let r = u / v0;
                c_t * (1.0 + r * r).powf(-p)
            })
        };
        aequitas::systems::si::quantities::ElectricCharge::from_base(q)
    }

    /// Stored electrical energy `E(V) = int_0^V u C(u, T) du` (exact closed form for `p != 1`!).
    #[must_use]
    pub fn stored_energy(&self, voltage: ElectricPotential) -> Energy {
        let v = voltage.into_base();
        let c_t = self.spec.nominal_capacitance.into_base()
            * (1.0 + self.spec.tcc.into_base() * (self.temp_k - self.spec.ref_temp.into_base()))
                .clamp(0.15, 2.0);
        let p = self.spec.bias_exponent;
        let e = if p == 0.0 {
            0.5 * c_t * v * v
        } else {
            let v0 = self.spec.bias_scale_voltage.into_base();
            let s = 1.0 + (v / v0).powi(2);
            if (p - 1.0).abs() < 1e-12 {
                0.5 * c_t * v0 * v0 * s.ln()
            } else {
                0.5 * c_t * v0 * v0 * (s.powf(1.0 - p) - 1.0) / (1.0 - p)
            }
        };
        Energy::from_base(e)
    }

    /// Self-resonant frequency `f_srf = 1 / (2 pi sqrt(ESL * C(V, T)))` (`infinity` if `ESL == 0`).
    #[must_use]
    pub fn self_resonant_frequency(&self) -> Frequency {
        if self.esl == 0.0 {
            Frequency::from_base(f64::INFINITY)
        } else {
            Frequency::from_base(1.0 / (TAU * (self.esl * self.effective_c).sqrt()))
        }
    }

    /// Steady-state ripple-current self-heating temperature rise `dT = I_rms^2 * ESR * R_theta`.
    #[must_use]
    pub fn ripple_temperature_rise(&self, i_rms: ElectricCurrent) -> TemperatureDifference {
        let i = i_rms.into_base();
        TemperatureDifference::from_base(
            i * i * self.effective_esr * self.spec.thermal_resistance.into_base(),
        )
    }

    /// Arrhenius capacitor lifetime estimate `L(T) = L_0 * 2^((T_max - T) / 10 K)`.
    #[must_use]
    pub fn estimated_life(&self, i_rms: ElectricCurrent) -> Time {
        let dt = self.ripple_temperature_rise(i_rms).into_base();
        let t_core = self.temp_k + dt;
        let t_max = self.spec.max_temp.into_base();
        let exp = ((t_max - t_core) / 10.0).clamp(-20.0, 20.0);
        Time::from_base(self.spec.rated_life.into_base() * exp.exp2())
    }

    /// Operating DC bias voltage stored in this evaluated snapshot.
    #[must_use]
    pub fn bias_voltage(&self) -> ElectricPotential {
        ElectricPotential::from_base(self.bias_v)
    }

    /// Evaluate the exact complex impedance including frequency-dependent dielectric loss
    /// `tan(delta) / (w C)` in parallel with `R_leak` in series with `ESR + j w ESL`.
    pub fn impedance_with_leakage(
        &self,
        frequency: Frequency,
    ) -> Result<ElectricalImpedance<Complex64>, CapacitorError> {
        Ok(CapacitorBranch::impedance(*self, frequency)?)
    }
}

impl CapacitorBranch for RealCapacitor {
    #[inline]
    fn impedance(self, frequency: Frequency) -> Result<ElectricalImpedance<Complex64>, BankError> {
        let f = frequency.into_base();
        if !(f.is_finite() && f > 0.0) {
            return Err(BankError::Frequency);
        }
        let omega = TAU * f;
        let wc = omega * self.effective_c;
        let tan_d = self.spec.loss_tangent.into_base();
        let r_leak = self.spec.leakage_resistance.into_base();
        let z_shunt = if r_leak.is_finite() {
            // Admittance of the lossy capacitor branch `Z_cap = (tan_d - j) / (w C)` evaluated
            // directly without inverting `Z_cap` (avoids overflow as `f -> 0`):
            //   Y_cap = (w C) * (tan_d + j) / (1 + tan_d^2)
            let denom = 1.0 + tan_d * tan_d;
            let y_cap = Complex64::new(wc * tan_d / denom, wc / denom);
            let y = Complex64::new(1.0 / r_leak, 0.0) + y_cap;
            Complex64::new(1.0, 0.0) / y
        } else {
            Complex64::new(tan_d / wc, -1.0 / wc)
        };
        let z = z_shunt + Complex64::new(self.effective_esr, omega * self.esl);
        if z.re.is_finite() && z.im.is_finite() {
            Ok(ElectricalImpedance::from_base(z))
        } else {
            Err(BankError::DynamicRange)
        }
    }
}

/// Supercapacitor (ultracapacitor) family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SupercapacitorKind {
    /// Symmetric Electric Double-Layer Capacitor (activated carbon).
    Edlc,
    /// Pseudocapacitor (RuO2 / MnO2 / conducting polymer redox).
    Pseudocapacitor,
    /// Asymmetric Lithium-Ion Capacitor (LIC).
    LithiumIonHybrid,
    /// Composite carbon + metal-oxide/polymer hybrid supercapacitor.
    CompositeHybrid,
}

/// Zubieta–Bonert multi-branch physical model of a supercapacitor.
#[derive(Clone, Copy, Debug)]
pub struct SupercapacitorSpec {
    /// Electrochemistry family.
    pub kind: SupercapacitorKind,
    /// Immediate voltage-independent capacitance `C_0` (`F`).
    pub immediate_c0: Capacitance,
    /// Immediate voltage-proportional capacitance coefficient `k_v` (`F/V`).
    pub immediate_kv_f_per_v: f64,
    /// Immediate fast-access ESR `R_i` (`Ohm`).
    pub immediate_r: ElectricalImpedance,
    /// Delayed pore-diffusion / redox resistance `R_d` (`Ohm`).
    pub delayed_r: ElectricalImpedance,
    /// Delayed pore-diffusion / redox capacitance `C_d` (`F`).
    pub delayed_c: Capacitance,
    /// Long-term charge-redistribution resistance `R_l` (`Ohm`).
    pub longterm_r: ElectricalImpedance,
    /// Long-term charge-redistribution capacitance `C_l` (`F`).
    pub longterm_c: Capacitance,
    /// Parallel self-discharge leakage resistance `R_leak` (`Ohm`).
    pub leakage_r: ElectricalImpedance,
    /// Rated maximum cell voltage `V_rated`.
    pub rated_voltage: ElectricPotential,
    /// Cell mass for Ragone specific energy/power metrics.
    pub mass: Mass,
}

/// Validated Zubieta–Bonert multi-branch supercapacitor model.
#[derive(Clone, Copy, Debug)]
pub struct Supercapacitor(SupercapacitorSpec);

impl Supercapacitor {
    /// Validate supercapacitor parameters.
    pub fn new(spec: SupercapacitorSpec) -> Result<Self, CapacitorError> {
        let pos = [
            spec.immediate_c0.into_base(),
            spec.immediate_r.into_base(),
            spec.delayed_r.into_base(),
            spec.delayed_c.into_base(),
            spec.longterm_r.into_base(),
            spec.longterm_c.into_base(),
            spec.leakage_r.into_base(),
            spec.rated_voltage.into_base(),
            spec.mass.into_base(),
        ];
        if !pos.iter().all(|v| v.is_finite() && *v > 0.0)
            || !spec.immediate_kv_f_per_v.is_finite()
            || spec.immediate_kv_f_per_v < 0.0
        {
            return Err(CapacitorError::InvalidParameter);
        }
        Ok(Self(spec))
    }

    /// Underlying specification.
    #[must_use]
    pub const fn spec(&self) -> &SupercapacitorSpec {
        &self.0
    }

    /// Total low-frequency differential capacitance `C_0 + k_v V + C_d + C_l`.
    #[must_use]
    pub fn total_capacitance(&self, voltage: ElectricPotential) -> Capacitance {
        let v = voltage.into_base().abs();
        Capacitance::from_base(
            self.0.immediate_c0.into_base()
                + self.0.immediate_kv_f_per_v * v
                + self.0.delayed_c.into_base()
                + self.0.longterm_c.into_base(),
        )
    }

    /// Multi-branch complex impedance at `frequency` and DC bias `voltage`.
    pub fn impedance(
        &self,
        frequency: Frequency,
        voltage: ElectricPotential,
    ) -> Result<PortImpedance, CapacitorError> {
        let f = frequency.into_base();
        let v_raw = voltage.into_base();
        if !(f.is_finite() && f >= 0.0 && v_raw.is_finite()) {
            return Err(CapacitorError::InvalidOperatingPoint);
        }
        if f == 0.0 {
            return Ok(PortImpedance::Finite(ElectricalImpedance::from_base(
                Complex64::new(self.0.leakage_r.into_base(), 0.0),
            )));
        }
        let w = TAU * f;
        let v = v_raw.abs();
        let ci = self.0.immediate_c0.into_base() + self.0.immediate_kv_f_per_v * v;
        let zi = Complex64::new(self.0.immediate_r.into_base(), -1.0 / (w * ci));
        let zd = Complex64::new(
            self.0.delayed_r.into_base(),
            -1.0 / (w * self.0.delayed_c.into_base()),
        );
        let zl = Complex64::new(
            self.0.longterm_r.into_base(),
            -1.0 / (w * self.0.longterm_c.into_base()),
        );
        let y_leak = Complex64::new(1.0 / self.0.leakage_r.into_base(), 0.0);
        let y_tot = y_leak
            + Complex64::new(1.0, 0.0) / zi
            + Complex64::new(1.0, 0.0) / zd
            + Complex64::new(1.0, 0.0) / zl;
        let z = Complex64::new(1.0, 0.0) / y_tot;
        Ok(PortImpedance::Finite(ElectricalImpedance::from_base(z)))
    }

    /// Total stored energy `E(V) = 0.5 (C_0 + C_d + C_l) V^2 + (1/3) k_v V^3`.
    #[must_use]
    pub fn stored_energy(&self, voltage: ElectricPotential) -> Energy {
        let v = voltage.into_base().abs();
        let c_lin = self.0.immediate_c0.into_base()
            + self.0.delayed_c.into_base()
            + self.0.longterm_c.into_base();
        Energy::from_base(
            0.5 * c_lin * v * v + (1.0 / 3.0) * self.0.immediate_kv_f_per_v * v.powi(3),
        )
    }

    /// Maximum matched-load peak power `P_max = V_rated^2 / (4 R_i)`.
    #[must_use]
    pub fn max_power(&self) -> Power {
        let v = self.0.rated_voltage.into_base();
        Power::from_base((v * v) / (4.0 * self.0.immediate_r.into_base()))
    }

    /// Specific energy at rated voltage (`J/kg`).
    #[must_use]
    pub fn specific_energy(&self) -> SpecificEnergy {
        SpecificEnergy::from_base(
            self.stored_energy(self.0.rated_voltage).into_base() / self.0.mass.into_base(),
        )
    }

    /// Specific peak power in W/kg.
    #[must_use]
    pub fn specific_power_w_per_kg(&self) -> f64 {
        self.max_power().into_base() / self.0.mass.into_base()
    }

    /// Open-circuit self-discharge voltage after `duration` starting from `v0` (exponential
    /// leakage approximation across the total equilibrium capacitance).
    #[must_use]
    pub fn self_discharge_voltage(
        &self,
        v0: ElectricPotential,
        duration: Time,
    ) -> ElectricPotential {
        let v_init = v0.into_base().abs();
        let t = duration.into_base().max(0.0);
        let c_eq = self.total_capacitance(v0).into_base();
        let tau = self.0.leakage_r.into_base() * c_eq;
        ElectricPotential::from_base(v_init * (-t / tau).exp())
    }
}

fn integrate_gl16(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const X: [f64; 16] = [
        -0.989_400_934_991_649_9,
        -0.944_575_023_073_232_6,
        -0.865_631_202_387_831_8,
        -0.755_404_408_355_003,
        -0.617_876_244_402_643_8,
        -0.458_016_777_657_227_4,
        -0.281_603_550_779_258_9,
        -0.095_012_509_837_637_44,
        0.095_012_509_837_637_44,
        0.281_603_550_779_258_9,
        0.458_016_777_657_227_4,
        0.617_876_244_402_643_8,
        0.755_404_408_355_003,
        0.865_631_202_387_831_8,
        0.944_575_023_073_232_6,
        0.989_400_934_991_649_9,
    ];
    const W: [f64; 16] = [
        0.027_152_459_411_754_095,
        0.062_253_523_938_647_89,
        0.095_158_511_682_492_78,
        0.124_628_971_255_533_87,
        0.149_595_988_816_576_73,
        0.169_156_519_395_002_54,
        0.182_603_415_044_923_59,
        0.189_450_610_455_068_5,
        0.189_450_610_455_068_5,
        0.182_603_415_044_923_59,
        0.169_156_519_395_002_54,
        0.149_595_988_816_576_73,
        0.124_628_971_255_533_87,
        0.095_158_511_682_492_78,
        0.062_253_523_938_647_89,
        0.027_152_459_411_754_095,
    ];
    let half = 0.5 * (b - a);
    let mid = 0.5 * (a + b);
    let mut sum = 0.0;
    for (&x, &w) in X.iter().zip(&W) {
        sum += w * f(mid + half * x);
    }
    sum * half
}
