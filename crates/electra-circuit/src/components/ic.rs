//! Integrated circuits (ICs): Op-Amp/InAmp/Comparator/Analog-Switch behavioral macros,
//! LDO, averaged Buck/Boost/Buck-Boost DC-DC converters, bandgap reference, ADC/DAC, PLL, DDS,
//! CMOS/TTL/ECL logic gates, compute PDN power profiles, and SRAM/DRAM/Flash/FRAM/MRAM/RRAM/PCM
//! memory cells.
use super::vdiff;
use crate::nonlinear::{NonlinearCircuit, NonlinearError};
use crate::{
    BehavioralExpr, Capacitance, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Frequency,
};
use aequitas::systems::si::quantities::Power;
use std::f64::consts::TAU;

/// Behavioral Op-Amp macromodel (DC gain, dominant pole GBW, rail saturation, `R_in`/`R_out`).
#[derive(Clone, Copy, Debug)]
pub struct OpAmpMacro {
    /// Open-loop DC voltage gain `A_0` (linear, e.g. `1e5`).
    pub dc_gain: f64,
    /// Gain-bandwidth product `GBW`.
    pub gbw: Frequency,
    /// Input-referred offset voltage `V_os`.
    pub v_os: ElectricPotential,
    /// Differential input resistance `R_in`.
    pub r_in: ElectricalImpedance,
    /// Output resistance `R_out`.
    pub r_out: ElectricalImpedance,
    /// Positive supply rail clamp `V_rail_pos`.
    pub v_rail_pos: ElectricPotential,
    /// Negative supply rail clamp `V_rail_neg`.
    pub v_rail_neg: ElectricPotential,
    /// Input voltage noise density (`V / sqrt(Hz)`).
    pub voltage_noise_v_per_rt_hz: f64,
    /// Quiescent supply current `I_q`.
    pub quiescent_current: ElectricCurrent,
}

impl Default for OpAmpMacro {
    fn default() -> Self {
        Self {
            dc_gain: 1e5,
            gbw: Frequency::from_base(10e6),
            v_os: ElectricPotential::from_base(1e-3),
            r_in: ElectricalImpedance::from_base(1e9),
            r_out: ElectricalImpedance::from_base(50.0),
            v_rail_pos: ElectricPotential::from_base(14.0),
            v_rail_neg: ElectricPotential::from_base(-14.0),
            voltage_noise_v_per_rt_hz: 5e-9,
            quiescent_current: ElectricCurrent::from_base(1.5e-3),
        }
    }
}

impl OpAmpMacro {
    /// Dominant open-loop pole frequency `f_p1 = GBW / A_0`.
    #[must_use]
    pub fn dominant_pole(&self) -> Frequency {
        Frequency::from_base(self.gbw.into_base() / self.dc_gain.max(1.0))
    }

    /// Stamp this Op-Amp between `[inp, inn, out]` with dominant pole and smooth rail clipping.
    pub fn stamp(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [inp, inn, out]: [&str; 3],
    ) -> Result<(), NonlinearError> {
        circuit.add_resistor(&format!("{name}_Rin"), [inp, inn], self.r_in)?;
        let p_node = format!("{name}_pole");
        let v_mid = 0.5 * (self.v_rail_pos.into_base() + self.v_rail_neg.into_base());
        let v_half = (0.5 * (self.v_rail_pos.into_base() - self.v_rail_neg.into_base())).max(0.1);
        let wp = TAU * self.dominant_pole().into_base();
        let c_p = 1e-9;
        let r_p = (wp * c_p).recip();
        circuit.add_resistor(
            &format!("{name}_Rp#load"),
            [&p_node, "0"],
            ElectricalImpedance::from_base(r_p),
        )?;
        circuit.add_capacitor(
            &format!("{name}_Cp"),
            [&p_node, "0"],
            Capacitance::from_base(c_p),
        )?;

        let v_diff = vdiff(inp, inn);
        let gm_p = self.dc_gain / r_p;
        let drive_expr = BehavioralExpr::parse(&format!(
            "{gm_p:.17e} * ({v_diff} - ({:.17e}))",
            self.v_os.into_base()
        ))
        .map_err(NonlinearError::Source)?;
        circuit.behavioral_current(&format!("{name}_Gdrv"), ["0", &p_node], drive_expr)?;

        let out_int = format!("{name}_oint");
        let sat_expr = BehavioralExpr::parse(&format!(
            "{v_mid:.17e} + {v_half:.17e} * tanh((V({p_node}) - {v_mid:.17e}) / {v_half:.17e})"
        ))
        .map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Bsat"), [&out_int, "0"], sat_expr)?;
        circuit.add_resistor(&format!("{name}_Rout"), [&out_int, out], self.r_out)
    }
}

/// Instrumentation Amplifier (`InAmp`) macromodel with fixed gain `G`.
#[derive(Clone, Copy, Debug)]
pub struct InAmpMacro {
    /// Differential voltage gain `G`.
    pub gain: f64,
    /// Common-mode rejection ratio in dB.
    pub cmrr_db: f64,
    /// Reference input voltage offset.
    pub core: OpAmpMacro,
}

/// Schmitt-trigger comparator macromodel with hysteresis band `v_hyst`.
#[derive(Clone, Copy, Debug)]
pub struct ComparatorMacro {
    /// Output high voltage.
    pub v_high: ElectricPotential,
    /// Output low voltage.
    pub v_low: ElectricPotential,
    /// Transition sharpness scale (V).
    pub transition_v: f64,
    /// Hysteresis half-band (V).
    pub hysteresis_v: f64,
}

/// Voltage-dependent analog switch / multiplexer.
#[derive(Clone, Copy, Debug)]
pub struct AnalogSwitch {
    /// Closed on-resistance `R_on`.
    pub r_on: ElectricalImpedance,
    /// Open off-resistance `R_off`.
    pub r_off: ElectricalImpedance,
    /// Off-state feedthrough capacitance `C_off`.
    pub c_off: Capacitance,
}

/// Linear Low-Dropout (LDO) regulator model.
#[derive(Clone, Copy, Debug)]
pub struct LdoRegulator {
    /// Regulated output voltage.
    pub v_out: ElectricPotential,
    /// Dropout voltage `V_do`.
    pub dropout: ElectricPotential,
    /// Quiescent ground current `I_q`.
    pub i_q: ElectricCurrent,
    /// Low-frequency PSRR in dB.
    pub psrr_dc_db: f64,
}

impl LdoRegulator {
    /// Power efficiency `eta = (V_out * I_load) / (V_in * (I_load + I_q))`.
    #[must_use]
    pub fn efficiency(&self, v_in: ElectricPotential, i_load: ElectricCurrent) -> Dimensionless {
        let il = i_load.into_base().max(0.0);
        let pin = v_in.into_base() * (il + self.i_q.into_base());
        let pout = self.v_out.into_base() * il;
        Dimensionless::from_base(if pin > 0.0 {
            (pout / pin).clamp(0.0, 1.0)
        } else {
            0.0
        })
    }
}

/// Non-isolated switching DC-DC converter topology.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConverterKind {
    /// Step-down Buck converter (`M(D) = D`).
    Buck,
    /// Step-up Boost converter (`M(D) = 1 / (1 - D)`).
    Boost,
    /// Inverting Buck-Boost converter (`M(D) = -D / (1 - D)`).
    BuckBoost,
}

/// State-space averaged switching regulator model (CCM).
#[derive(Clone, Copy, Debug)]
pub struct SwitchingRegulator {
    /// Topology.
    pub kind: ConverterKind,
    /// Steady-state duty cycle `D in (0, 1)`.
    pub duty: Dimensionless,
    /// Switching frequency `f_sw`.
    pub switching_frequency: Frequency,
    /// Switch effective on-resistance `R_ds_on`.
    pub r_sw: ElectricalImpedance,
    /// Inductor DCR `R_L`.
    pub r_l: ElectricalImpedance,
}

impl SwitchingRegulator {
    /// Ideal CCM voltage conversion ratio `M(D) = V_out / V_in`.
    #[must_use]
    pub fn ideal_ratio(&self) -> f64 {
        let d = self.duty.into_base().clamp(0.01, 0.99);
        match self.kind {
            ConverterKind::Buck => d,
            ConverterKind::Boost => 1.0 / (1.0 - d),
            ConverterKind::BuckBoost => -d / (1.0 - d),
        }
    }

    /// Stamp an ideal averaged CCM transformer + loss model between `[vin, gnd]` and `[vout, gnd]`.
    pub fn stamp_averaged(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [vin, vout]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let m = self.ideal_ratio();
        let ref_node = format!("{name}_ref");
        let r_loss = ElectricalImpedance::from_base(self.r_sw.into_base() + self.r_l.into_base());
        let sense = circuit.add_voltage_source(
            &format!("{name}_Vs"),
            [&format!("{name}_r2"), &ref_node],
            ElectricPotential::from_base(0.0),
        )?;
        let e = BehavioralExpr::parse(&format!("{m:.17e} * V({vin})"))
            .map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Em"), [&format!("{name}_r2"), "0"], e)?;
        circuit.add_resistor(&format!("{name}_Rloss"), [&ref_node, vout], r_loss)?;
        circuit.add_cccs(
            &format!("{name}_Fm"),
            [vin, "0"],
            sense,
            Dimensionless::from_base(m),
        )
    }
}

/// Bandgap / buried-Zener precision voltage reference.
#[derive(Clone, Copy, Debug)]
pub struct VoltageReference {
    /// Nominal output voltage.
    pub v_ref: ElectricPotential,
    /// Temperature coefficient in `ppm/K`.
    pub tempco_ppm_per_k: f64,
}

/// Data converter architecture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AdcArchitecture {
    /// Successive Approximation Register (SAR).
    Sar,
    /// Oversampled Delta-Sigma modulator.
    DeltaSigma,
    /// Flash parallel comparator ADC.
    Flash,
    /// Pipelined multi-stage ADC.
    Pipeline,
}

/// ADC dynamic performance model (SQNR, thermal noise, aperture jitter, ENOB).
#[derive(Clone, Copy, Debug)]
pub struct AdcModel {
    /// Architecture.
    pub architecture: AdcArchitecture,
    /// Nominal bit resolution `N`.
    pub bits: u8,
    /// Full-scale sinusoidal RMS voltage `V_fs_rms`.
    pub full_scale_rms: ElectricPotential,
    /// Input-referred thermal RMS noise.
    pub thermal_noise_rms: ElectricPotential,
    /// Aperture clock jitter RMS (seconds).
    pub jitter_s_rms: f64,
    /// Oversampling ratio `OSR` (`1` for Nyquist converters).
    pub oversampling_ratio: f64,
    /// Modulator order (for Delta-Sigma noise shaping).
    pub modulator_order: u32,
}

impl AdcModel {
    /// Theoretical quantization SQNR in dB (including Delta-Sigma noise shaping when `OSR > 1`).
    #[must_use]
    pub fn sqnr_db(&self) -> f64 {
        let base = 6.0206 * self.bits as f64 + 1.7609;
        let osr = self.oversampling_ratio.max(1.0);
        if self.architecture == AdcArchitecture::DeltaSigma && osr > 1.0 {
            let l = self.modulator_order as f64;
            base + 10.0
                * ((2.0 * l + 1.0) * osr.powf(2.0 * l + 1.0) / std::f64::consts::PI.powf(2.0 * l))
                    .log10()
        } else {
            base + 10.0 * osr.log10()
        }
    }

    /// Effective Number of Bits (ENOB) at signal frequency `f_sig`.
    #[must_use]
    pub fn enob(&self, f_sig: Frequency) -> f64 {
        let sqnr_lin = 10.0_f64.powf(-self.sqnr_db() / 10.0);
        let th_lin = (self.thermal_noise_rms.into_base()
            / self.full_scale_rms.into_base().max(1e-12))
        .powi(2);
        let jit_lin = (TAU * f_sig.into_base() * self.jitter_s_rms).powi(2);
        let sinad_db = -10.0 * (sqnr_lin + th_lin + jit_lin).max(1e-30).log10();
        (sinad_db - 1.7609) / 6.0206
    }
}

/// R-2R or Sigma-Delta Digital-to-Analog Converter (`DAC`) model.
#[derive(Clone, Copy, Debug)]
pub struct DacModel {
    /// Nominal resolution `N`.
    pub bits: u8,
    /// Full-scale output voltage.
    pub full_scale: ElectricPotential,
}

impl DacModel {
    /// Least-significant-bit voltage step `V_lsb = V_fs / 2^N`.
    #[must_use]
    pub fn lsb(&self) -> ElectricPotential {
        ElectricPotential::from_base(
            self.full_scale.into_base() / (1u64 << self.bits.min(32)) as f64,
        )
    }
}

/// Type-II charge-pump Phase-Locked Loop (`PLL`) stability & phase-noise summary.
#[derive(Clone, Copy, Debug)]
pub struct PllModel {
    /// Charge-pump current `I_cp`.
    pub i_cp: ElectricCurrent,
    /// VCO gain `K_vco` (`Hz / V`).
    pub k_vco_hz_per_v: f64,
    /// Feedback divider ratio `N`.
    pub divider_n: f64,
    /// Loop filter resistor `R_1`.
    pub r1: ElectricalImpedance,
    /// Primary loop filter capacitor `C_1`.
    pub c1: Capacitance,
}

impl PllModel {
    /// Approximate open-loop unity-gain bandwidth `f_u = I_cp * R_1 * K_vco / (2 pi N)`.
    #[must_use]
    pub fn loop_bandwidth(&self) -> Frequency {
        Frequency::from_base(
            (self.i_cp.into_base() * self.r1.into_base() * self.k_vco_hz_per_v)
                / (TAU * self.divider_n.max(1.0)),
        )
    }

    /// Damping factor `zeta = (R_1 / 2) * sqrt(I_cp * C_1 * K_vco / N)`.
    #[must_use]
    pub fn damping_factor(&self) -> Dimensionless {
        Dimensionless::from_base(
            0.5 * self.r1.into_base()
                * (self.i_cp.into_base() * self.c1.into_base() * self.k_vco_hz_per_v
                    / self.divider_n.max(1.0))
                .sqrt(),
        )
    }
}

/// Direct Digital Synthesis (`DDS`) spur-free dynamic range summary.
#[derive(Clone, Copy, Debug)]
pub struct DdsModel {
    /// Phase-truncated bit width `P`.
    pub phase_bits: u8,
    /// DAC resolution bits `B`.
    pub dac_bits: u8,
}

impl DdsModel {
    /// Worst-case phase-truncation SFDR estimate (`~6.02 * P` dBc).
    #[must_use]
    pub fn sfdr_dbc(&self) -> f64 {
        6.0206 * self.phase_bits.min(self.dac_bits.saturating_add(2)) as f64
    }
}

/// Digital logic family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogicFamily {
    /// Complementary MOS (rail-to-rail, capacitive dynamic power).
    Cmos,
    /// Transistor-Transistor Logic (TTL).
    Ttl,
    /// Emitter-Coupled Logic (ECL, high-speed differential).
    Ecl,
}

/// Digital gate behavioral & power model.
#[derive(Clone, Copy, Debug)]
pub struct DigitalGate {
    /// Logic family.
    pub family: LogicFamily,
    /// Supply voltage `V_dd`.
    pub v_dd: ElectricPotential,
    /// Load capacitance `C_load`.
    pub c_load: Capacitance,
    /// Static leakage current `I_leak`.
    pub i_leak: ElectricCurrent,
}

impl DigitalGate {
    /// Dynamic + static switching power `P = alpha * C * V^2 * f + I_leak * V`.
    #[must_use]
    pub fn total_power(&self, toggle_rate_hz: f64, activity: f64) -> Power {
        let v = self.v_dd.into_base();
        let p_dyn =
            activity.clamp(0.0, 1.0) * self.c_load.into_base() * v * v * toggle_rate_hz.max(0.0);
        let p_stat = self.i_leak.into_base() * v;
        Power::from_base(p_dyn + p_stat)
    }

    /// Stamp a smooth inverting gate between `[input, output]`.
    pub fn stamp_inverter(
        &self,
        circuit: &mut NonlinearCircuit<'_>,
        name: &str,
        [input, output]: [&str; 2],
    ) -> Result<(), NonlinearError> {
        let vdd = self.v_dd.into_base();
        let v_mid = 0.5 * vdd;
        let slope = 12.0 / vdd.max(0.1);
        let expr = BehavioralExpr::parse(&format!(
            "{v_mid:.17e} * (1 - tanh({slope:.17e} * (V({input}) - {v_mid:.17e})))"
        ))
        .map_err(NonlinearError::Source)?;
        circuit.behavioral_voltage(&format!("{name}_Binv"), [output, "0"], expr)?;
        circuit.add_capacitor(&format!("{name}_Cl"), [output, "0"], self.c_load)
    }
}

/// Compute / programmable logic IC (`MCU`/`CPU`/`GPU`/`NPU`/`DSP`/`FPGA`/`CPLD`/`ASIC`/`SoC`)
/// PDN power & transient `di/dt` load profile.
#[derive(Clone, Copy, Debug)]
pub struct ComputePowerProfile {
    /// Idle static power.
    pub static_power: Power,
    /// Peak active dynamic power.
    pub peak_dynamic_power: Power,
    /// Nominal core supply voltage.
    pub v_core: ElectricPotential,
    /// Worst-case step edge time (s).
    pub step_rise_time_s: f64,
}

impl ComputePowerProfile {
    /// Worst-case transient current slew rate `di/dt` (A/s) for PDN decoupling sizing.
    #[must_use]
    pub fn peak_di_dt_a_per_s(&self) -> f64 {
        let di = self.peak_dynamic_power.into_base() / self.v_core.into_base().max(0.1);
        di / self.step_rise_time_s.max(1e-12)
    }
}

/// Volatile & non-volatile memory cell family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MemoryTechnology {
    /// 6-transistor static RAM.
    Sram6T,
    /// 1T1C dynamic RAM (DDR/HBM).
    Dram1T1C,
    /// Floating-gate / charge-trap Flash (NAND/NOR/3D V-NAND).
    Flash,
    /// Ferroelectric RAM (FRAM).
    Fram,
    /// Spin-Transfer-Torque Magnetoresistive RAM (STT-MRAM).
    Mram,
    /// Resistive RAM (RRAM / ReRAM).
    Rram,
    /// Phase-Change Memory (PCM).
    Pcm,
}

/// Analytical bit-cell metrics for all major memory technologies.
#[derive(Clone, Copy, Debug)]
pub struct MemoryCell {
    /// Technology family.
    pub technology: MemoryTechnology,
    /// Low-resistance / '0' state resistance (Ohm).
    pub r_low: ElectricalImpedance,
    /// High-resistance / '1' state resistance (Ohm).
    pub r_high: ElectricalImpedance,
    /// Cell capacitance (F, for DRAM / FRAM / SRAM).
    pub capacitance: Capacitance,
    /// Endurance cycles.
    pub endurance_cycles: u64,
}

impl MemoryCell {
    /// Resistance on/off ratio (`R_high / R_low`) or TMR percentage `100 * (R_high - R_low) / R_low`.
    #[must_use]
    pub fn resistance_ratio(&self) -> Dimensionless {
        Dimensionless::from_base(self.r_high.into_base() / self.r_low.into_base().max(1e-12))
    }

    /// Tunnel magnetoresistance ratio (`TMR = (R_ap - R_p) / R_p`) for MRAM.
    #[must_use]
    pub fn tmr_ratio(&self) -> Dimensionless {
        let rl = self.r_low.into_base().max(1e-12);
        Dimensionless::from_base((self.r_high.into_base() - rl) / rl)
    }
}
