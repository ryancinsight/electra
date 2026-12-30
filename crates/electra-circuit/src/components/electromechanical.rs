//! Electromechanical, motor/actuator, standalone sensor, circuit protection, and
//! frequency-control components.
use super::vdiff;
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency, Inductance, Time,
};
use aequitas::systems::si::quantities::{
    Force, MomentOfInertia, TemperatureDifference, ThermodynamicTemperature, Torque,
};
use aequitas::systems::si::units::DegreeCelsius;
use electra_ac::piezo::{BvdLoad, MotionalBranch};
use std::f64::consts::TAU;
use std::ops::Div;

/// Electromagnetic actuator force constant (`N / A`).
pub type ForcePerCurrent = <Force as Div<ElectricCurrent>>::Output;

/// Mechanical / reed / latching relay with coil `(R_c, L_c)` and smooth contact switch.
#[derive(Clone, Copy, Debug)]
pub struct ElectromechanicalRelay {
    /// Coil DC resistance.
    pub coil_r: ElectricalImpedance,
    /// Coil inductance.
    pub coil_l: Inductance,
    /// Pull-in coil current threshold.
    pub pull_in_current: ElectricCurrent,
    /// Closed contact resistance `R_on`.
    pub contact_r_on: ElectricalImpedance,
    /// Open contact resistance `R_off`.
    pub contact_r_off: ElectricalImpedance,
}

impl ElectromechanicalRelay {
    /// Stamp coil `[coil_p, coil_n]` and contacts `[com, no]` into a [`NonlinearCircuit`].
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [coil_p, coil_n]: [&str; 2],
        [com, no]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let mid = format!("{name}_cmid");
        circuit.add_resistor(&format!("{name}_Rc"), [coil_p, &mid], self.coil_r)?;
        circuit.add_inductor(&format!("{name}_Lc"), [&mid, coil_n], self.coil_l)?;
        let v_th = self.pull_in_current.into_base() * self.coil_r.into_base();
        let g_on = self.contact_r_on.into_base().max(1e-4).recip();
        let g_off = self.contact_r_off.into_base().max(1.0).recip();
        let vc = vdiff(coil_p, &mid);
        let vx = vdiff(com, no);
        let expr_str = format!(
            "({g_off:.17e} + ({g_on:.17e} - {g_off:.17e}) * (0.5 + 0.5 * tanh(10 * (abs({vc}) - {v_th:.17e})))) * ({vx})"
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bsw"), [com, no], expr)
    }
}

/// Solid-State Relay (`SSR`) summary model.
#[derive(Clone, Copy, Debug)]
pub struct SolidStateRelay {
    /// LED trigger forward voltage.
    pub trigger_vf: ElectricPotential,
    /// On-state load resistance.
    pub r_on: ElectricalImpedance,
}

/// Coupled electromechanical brushed DC motor (armature `R_a, L_a`, back-EMF `K_e`, inertia `J`).
#[derive(Clone, Copy, Debug)]
pub struct DcMotor {
    /// Armature resistance `R_a`.
    pub r_a: ElectricalImpedance,
    /// Armature inductance `L_a`.
    pub l_a: Inductance,
    /// Back-EMF constant `K_e` (`V·s/rad`, equals torque constant `K_t` in SI!).
    pub k_e_vs_per_rad: f64,
    /// Rotor inertia `J` (`kg·m^2`).
    pub inertia: MomentOfInertia,
    /// Viscous friction coefficient `B` (`N·m·s/rad`).
    pub friction_nms_per_rad: f64,
}

impl DcMotor {
    /// Steady-state no-load angular speed `omega_nl = V / K_e`.
    #[must_use]
    pub fn no_load_speed_rad_per_s(&self, voltage: ElectricPotential) -> f64 {
        voltage.into_base() / self.k_e_vs_per_rad.max(1e-12)
    }

    /// Stamp the coupled electromechanical DC motor between `[pos, neg]` returning the
    /// angular-velocity node name (`V(w_node) = omega` in rad/s).
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [pos, neg]: [&str; 2],
    ) -> Result<String, NonlinearError> {
        let mid_l = format!("{name}_l");
        let mid_e = format!("{name}_emf");
        let w_node = format!("{name}_omega");
        circuit.add_resistor(&format!("{name}_Ra"), [pos, &mid_l], self.r_a)?;
        circuit.add_inductor(&format!("{name}_La"), [&mid_l, &mid_e], self.l_a)?;
        let sense = circuit.add_voltage_source(
            &format!("{name}_Vs"),
            [&mid_e, &format!("{name}_emfb")],
            ElectricPotential::from_base(0.0),
        )?;
        let ke = self.k_e_vs_per_rad;
        let bemf = BehavioralExpr::parse(&format!("{ke:.17e} * V({w_node})"))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(
            &format!("{name}_Bemf"),
            [&format!("{name}_emfb"), neg],
            bemf,
        )?;
        // Mechanical equation: J d(omega)/dt + B * omega = K_t * I_a
        circuit.add_capacitor(
            &format!("{name}_Cj"),
            [&w_node, "0"],
            Capacitance::from_base(self.inertia.into_base()),
        )?;
        circuit.add_resistor(
            &format!("{name}_Rb#load"),
            [&w_node, "0"],
            ElectricalImpedance::from_base(self.friction_nms_per_rad.max(1e-12).recip()),
        )?;
        circuit.add_cccs(
            &format!("{name}_Ftq"),
            ["0", &w_node],
            sense,
            Dimensionless::from_base(ke),
        )?;
        Ok(w_node)
    }
}

/// Stepper motor step-angle & holding-torque summary.
#[derive(Clone, Copy, Debug)]
pub struct StepperMotor {
    /// Full steps per revolution (e.g. `200` for `1.8°`).
    pub steps_per_rev: u32,
    /// Holding torque.
    pub holding_torque: Torque,
}

/// AC Induction Motor Steinmetz exact slip-dependent equivalent circuit.
#[derive(Clone, Copy, Debug)]
pub struct InductionMotor {
    /// Stator resistance `R_1`.
    pub r1: f64,
    /// Stator leakage reactance `X_1`.
    pub x1: f64,
    /// Referred rotor resistance `R_2'`.
    pub r2_prime: f64,
    /// Referred rotor leakage reactance `X_2'`.
    pub x2_prime: f64,
    /// Synchronous angular speed `omega_s` (rad/s).
    pub sync_omega_rad_per_s: f64,
}

impl InductionMotor {
    /// Breakdown (pull-out) slip `s_max = R_2' / sqrt(R_1^2 + (X_1 + X_2')^2)`.
    #[must_use]
    pub fn breakdown_slip(&self) -> f64 {
        self.r2_prime / self.r1.hypot(self.x1 + self.x2_prime).max(1e-12)
    }

    /// Electromagnetic torque (`N·m`) at slip `s in (0, 1]` and phase RMS voltage `v_phase`.
    #[must_use]
    pub fn torque_nm(&self, slip: f64, v_phase: ElectricPotential) -> f64 {
        let s = slip.clamp(1e-4, 2.0);
        let v = v_phase.into_base();
        let r_tot = self.r1 + self.r2_prime / s;
        let x_tot = self.x1 + self.x2_prime;
        let i2_sq = (v * v) / (r_tot * r_tot + x_tot * x_tot);
        (3.0 * i2_sq * (self.r2_prime / s)) / self.sync_omega_rad_per_s.max(1e-6)
    }
}

/// Voice coil actuator / solenoid summary.
#[derive(Clone, Copy, Debug)]
pub struct VoiceCoilActuator {
    /// Force constant `K_f`.
    pub force_constant: ForcePerCurrent,
    /// Coil resistance.
    pub coil_r: ElectricalImpedance,
}

/// Standard thermocouple type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThermocoupleType {
    /// Type K (Chromel–Alumel, ~41 uV/K).
    K,
    /// Type J (Iron–Constantan, ~50 uV/K).
    J,
    /// Type T (Copper–Constantan, ~40 uV/K).
    T,
    /// Type E (Chromel–Constantan, ~59 uV/K).
    E,
    /// Type S (Pt/Rh–Pt, ~6 uV/K).
    S,
}

/// Seebeck thermocouple sensor with cold-junction compensation.
#[derive(Clone, Copy, Debug)]
pub struct Thermocouple {
    /// Standard IEC 60584 type.
    pub kind: ThermocoupleType,
}

impl Thermocouple {
    /// Nominal Seebeck coefficient (`V / K`) around room temperature.
    #[must_use]
    pub const fn seebeck_v_per_k(&self) -> f64 {
        match self.kind {
            ThermocoupleType::K => 40.96e-6,
            ThermocoupleType::J => 50.38e-6,
            ThermocoupleType::T => 40.69e-6,
            ThermocoupleType::E => 58.67e-6,
            ThermocoupleType::S => 6.45e-6,
        }
    }

    /// Output thermoelectric voltage for hot junction `t_hot` and cold junction `t_cold`.
    #[must_use]
    pub fn voltage(
        &self,
        t_hot: ThermodynamicTemperature,
        t_cold: ThermodynamicTemperature,
    ) -> ElectricPotential {
        ElectricPotential::from_base(
            self.seebeck_v_per_k() * (t_hot.into_base() - t_cold.into_base()),
        )
    }
}

/// IEC 60751 Callendar–Van Dusen Platinum RTD (`PT100` / `PT1000`).
#[derive(Clone, Copy, Debug)]
pub struct RtdSensor {
    /// Nominal resistance at `0 °C` (`100 Ω` for PT100, `1000 Ω` for PT1000).
    pub r0: ElectricalImpedance,
}

impl RtdSensor {
    const A: f64 = 3.9083e-3;
    const B: f64 = -5.775e-7;
    const C: f64 = -4.183e-12;

    /// Exact IEC 60751 resistance `R(T)` for `-200 °C <= T <= 850 °C`.
    #[must_use]
    pub fn resistance_at(&self, temperature: ThermodynamicTemperature) -> ElectricalImpedance {
        let r0 = self.r0.into_base();
        let t = temperature.in_affine_unit::<DegreeCelsius>();
        let factor = if t >= 0.0 {
            1.0 + Self::A * t + Self::B * t * t
        } else {
            1.0 + Self::A * t + Self::B * t * t + Self::C * (t - 100.0) * t * t * t
        };
        ElectricalImpedance::from_base(r0 * factor)
    }

    /// High-precision inverse temperature `T(R)` via Newton iteration.
    #[must_use]
    pub fn temperature_from_r(&self, r: ElectricalImpedance) -> ThermodynamicTemperature {
        let target = r.into_base();
        let r0 = self.r0.into_base();
        if !(target.is_finite() && r0.is_finite() && r0 > 0.0) {
            return ThermodynamicTemperature::from_base(f64::NAN);
        }
        // Initial linear guess clamped to the physical Callendar-Van Dusen domain (°C).
        let mut t = ((target / r0 - 1.0) / Self::A).clamp(-250.0, 1000.0);
        for _ in 0..16 {
            let f = self
                .resistance_at(ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(
                    t,
                ))
                .into_base()
                - target;
            let df = if t >= 0.0 {
                r0 * (Self::A + 2.0 * Self::B * t)
            } else {
                r0 * (Self::A + 2.0 * Self::B * t + Self::C * (4.0 * t * t * t - 300.0 * t * t))
            };
            if !df.is_finite() || df.abs() < 1e-12 {
                break;
            }
            let next = (t - f / df).clamp(-250.0, 1000.0);
            if !next.is_finite() {
                break;
            }
            let converged = (next - t).abs() < 1e-10;
            t = next;
            if converged {
                break;
            }
        }
        ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(t)
    }
}

/// Hall-effect magnetic field sensor.
#[derive(Clone, Copy, Debug)]
pub struct HallSensor {
    /// Sensitivity (`V / T`).
    pub sensitivity_v_per_t: f64,
}

/// Pyroelectric (PIR) thermal IR motion sensor responsivity model.
#[derive(Clone, Copy, Debug)]
pub struct PyroelectricSensor {
    /// Thermal time constant `tau_th` (s).
    pub thermal_tau_s: f64,
    /// Electrical time constant `tau_e` (s).
    pub electrical_tau_s: f64,
}

/// CCD / CMOS image sensor pixel SNR & dynamic range metrics.
#[derive(Clone, Copy, Debug)]
pub struct ImageSensorPixel {
    /// Full-well electron capacity.
    pub full_well_e: f64,
    /// Read noise in electrons RMS.
    pub read_noise_e: f64,
    /// Quantum efficiency in `(0, 1]`.
    pub quantum_efficiency: f64,
}

impl ImageSensorPixel {
    /// Dynamic range `20 log10(full_well / read_noise)` in dB.
    #[must_use]
    pub fn dynamic_range_db(&self) -> f64 {
        20.0 * (self.full_well_e / self.read_noise_e.max(1e-6)).log10()
    }
}

/// Adiabatic melting fuse (`I^2 t`).
#[derive(Clone, Copy, Debug)]
pub struct Fuse {
    /// Melting integral `I^2 t` (`A^2·s`).
    pub i2t_rating: f64,
    /// Continuous rated current `I_rated`.
    pub rated_current: ElectricCurrent,
}

impl Fuse {
    /// Estimated adiabatic clear/blow time at fault current `i_fault` (`infinity` if `<= I_rated`).
    #[must_use]
    pub fn blow_time(&self, i_fault: ElectricCurrent) -> Time {
        let i = i_fault.into_base().abs();
        if i <= self.rated_current.into_base() {
            Time::from_base(f64::INFINITY)
        } else {
            Time::from_base(self.i2t_rating / (i * i))
        }
    }
}

/// Resettable Polymeric PTC (`PPTC`) polyfuse.
#[derive(Clone, Copy, Debug)]
pub struct PptcPolyfuse {
    /// Hold current `I_hold`.
    pub i_hold: ElectricCurrent,
    /// Trip current `I_trip > I_hold`.
    pub i_trip: ElectricCurrent,
    /// Normal low resistance.
    pub r_cold: ElectricalImpedance,
    /// Tripped high resistance.
    pub r_tripped: ElectricalImpedance,
}

/// Gas Discharge Tube (`GDT`) / Spark Gap surge arrester with Paschen breakdown & glow-to-arc transition.
#[derive(Clone, Copy, Debug)]
pub struct GasDischargeTube {
    /// DC spark-over breakdown voltage `V_br`.
    pub breakdown_voltage: ElectricPotential,
    /// Arc sustaining voltage `V_arc << V_br`.
    pub arc_voltage: ElectricPotential,
    /// On-state arc resistance `R_arc`.
    pub arc_resistance: ElectricalImpedance,
}

impl GasDischargeTube {
    /// Stamp the GDT between `[a, b]`.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [a, b]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let v = vdiff(a, b);
        let vbr = self.breakdown_voltage.into_base().max(10.0);
        let varc = self.arc_voltage.into_base().min(0.5 * vbr);
        let g_arc = self.arc_resistance.into_base().max(1e-3).recip();
        let act = format!("(0.5 + 0.5 * tanh(0.3 * (abs({v}) - {vbr:.17e})))");
        let excess = format!(
            "(0.5 * ((abs({v}) - {varc:.17e}) + sqrt((abs({v}) - {varc:.17e})*(abs({v}) - {varc:.17e}) + 1.0)))"
        );
        let expr_str = format!(
            "1e-11 * ({v}) + {g_arc:.17e} * {act} * {excess} * ({v} / sqrt(({v})*({v}) + 1.0))"
        );
        let expr = BehavioralExpr::parse(&expr_str).map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Bgdt"), [a, b], expr)
    }
}

/// Precision frequency-reference device category.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrequencyReferenceKind {
    /// AT-cut quartz crystal (cubic temperature curve).
    QuartzAtCut,
    /// SC-cut stress-compensated quartz crystal.
    QuartzScCut,
    /// Temperature-Compensated Crystal Oscillator (TCXO).
    Tcxo,
    /// Oven-Controlled Crystal Oscillator (OCXO).
    Ocxo,
    /// Voltage-Controlled Crystal Oscillator (VCXO).
    Vcxo,
    /// Ceramic resonator.
    CeramicResonator,
    /// Chip-Scale Atomic Clock (CSAC).
    Csac,
}

/// Quartz crystal / precision resonator with AT-cut temperature curve, mBVD port, and `C_L` pullability.
#[derive(Clone, Copy, Debug)]
pub struct QuartzCrystal {
    /// Resonator family.
    pub kind: FrequencyReferenceKind,
    /// Nominal series resonance `f_0`.
    pub frequency: Frequency,
    /// Static shunt capacitance `C_0`.
    pub c0: Capacitance,
    /// Motional capacitance `C_1`.
    pub c1: Capacitance,
    /// Quality factor `Q`.
    pub q: f64,
    /// Turnover temperature `T_0` (typically `298.15 K` for AT-cut).
    pub turnover_temp: ThermodynamicTemperature,
    /// Cubic temperature coefficient (`1 / K^3`, `~ -1.0e-10` for AT-cut).
    pub a3_per_k3: f64,
    /// Linear temperature coefficient (`1 / K`).
    pub a1_per_k: f64,
}

impl QuartzCrystal {
    /// Convert to an equivalent [`BvdLoad<1>`] electrical port.
    pub fn to_bvd(&self) -> Result<BvdLoad<1>, electra_ac::pdn::BankError> {
        let branch = MotionalBranch::resonant(self.c1, self.frequency, self.q)?;
        BvdLoad::with_modes(self.c0, [branch])
    }

    /// Fractional load-capacitance pulling `df / f_0 = C_1 / (2 * (C_0 + C_L))`.
    #[must_use]
    pub fn pull_fraction(&self, load_capacitance: Capacitance) -> Dimensionless {
        Dimensionless::from_base(
            self.c1.into_base() / (2.0 * (self.c0.into_base() + load_capacitance.into_base())),
        )
    }

    /// AT-cut cubic temperature drift `df / f_0 = a_1 * dT + a_3 * dT^3`.
    #[must_use]
    pub fn temp_drift_fraction(&self, delta_t: TemperatureDifference) -> Dimensionless {
        let dt = delta_t.into_base();
        Dimensionless::from_base(self.a1_per_k * dt + self.a3_per_k3 * dt * dt * dt)
    }
}

/// Allan deviation stability profile for `TCXO` / `OCXO` / `CSAC`.
#[derive(Clone, Copy, Debug)]
pub struct FrequencyStability {
    /// Family.
    pub kind: FrequencyReferenceKind,
    /// Short-term Allan deviation at `tau = 1 s`.
    pub adev_1s: f64,
    /// Frequency accuracy in `ppm`.
    pub accuracy_ppm: f64,
}

impl FrequencyStability {
    /// Representative `tau = 1 s` Allan deviation & accuracy preset.
    #[must_use]
    pub const fn preset(kind: FrequencyReferenceKind) -> Self {
        match kind {
            FrequencyReferenceKind::CeramicResonator => Self {
                kind,
                adev_1s: 1e-6,
                accuracy_ppm: 1000.0,
            },
            FrequencyReferenceKind::QuartzAtCut | FrequencyReferenceKind::Vcxo => Self {
                kind,
                adev_1s: 1e-8,
                accuracy_ppm: 20.0,
            },
            FrequencyReferenceKind::QuartzScCut => Self {
                kind,
                adev_1s: 1e-10,
                accuracy_ppm: 5.0,
            },
            FrequencyReferenceKind::Tcxo => Self {
                kind,
                adev_1s: 2e-9,
                accuracy_ppm: 0.5,
            },
            FrequencyReferenceKind::Ocxo => Self {
                kind,
                adev_1s: 1e-11,
                accuracy_ppm: 0.01,
            },
            FrequencyReferenceKind::Csac => Self {
                kind,
                adev_1s: 3e-10,
                accuracy_ppm: 0.000_05,
            },
        }
    }

    /// Typical phase-noise floor scaling check using `TAU`.
    #[must_use]
    pub fn jitter_1s_s(&self) -> Time {
        Time::from_base(self.adev_1s / TAU.max(1.0))
    }
}
