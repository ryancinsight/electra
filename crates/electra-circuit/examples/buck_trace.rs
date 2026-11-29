//! Trace the 5 V, 40% synchronous buck used by `examples/power/buck.cir`.
//!
//! The executable is intentionally independent of ngspice: it drives the same
//! piecewise-constant switch pole through the production typed transient model
//! and emits signed inductor current and instantaneous branch powers.

use std::error::Error;

use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance,
    transient::{Capacitance, Inductance, RlcState, Time, power::SynchronousBuck},
};

const BUS_VOLTAGE: f64 = 5.0;
const HIGH_STEPS: usize = 400;
const PERIOD_STEPS: usize = 1_000;
const STEP_SECONDS: f64 = 1e-7;
const STEPS: usize = 20_000;
const MEAN_REFERENCE: f64 = 1.999_998;
const RIPPLE_REFERENCE: f64 = 1.876_973;
// The ngspice reference and this implicit-midpoint model differ by less than
// this bound over the recorded final millisecond. It is a qualification bound,
// not a numerical algorithm tolerance.
const QUALIFICATION_RELATIVE_BOUND: f64 = 0.02;

fn main() -> Result<(), Box<dyn Error>> {
    let stage = SynchronousBuck::new(
        Inductance::from_base(100e-6),
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(5.0),
    )?;
    let mut state = RlcState {
        voltage: ElectricPotential::default(),
        current: ElectricCurrent::default(),
    };
    let (mut sum, mut low, mut peak) = (0., f64::INFINITY, f64::NEG_INFINITY);

    println!("step,phase,voltage_v,inductor_current_a,load_current_a,source_power_w,load_power_w");
    for step in 0..STEPS {
        let high = step % PERIOD_STEPS < HIGH_STEPS;
        state = stage.advance(
            state,
            ElectricPotential::from_base(BUS_VOLTAGE),
            high,
            Time::from_base(STEP_SECONDS),
        )?;
        let voltage = state.voltage.into_base();
        let current = state.current.into_base();
        let load_current = voltage / 5.0;
        let source_power = if high { BUS_VOLTAGE * current } else { 0.0 };
        let load_power = voltage * load_current;
        // Sample the middle of each switch phase, away from the 1 ns deck edges.
        let tick = step + 1;
        if matches!(tick % PERIOD_STEPS, 200 | 700) {
            println!(
                "{tick},{},{voltage:.16e},{current:.16e},{load_current:.16e},{source_power:.16e},{load_power:.16e}",
                if high { "high" } else { "low" }
            );
        }
        if step >= STEPS / 2 {
            sum += voltage;
            low = low.min(voltage);
            peak = peak.max(voltage);
        }
    }

    let sample_count = u32::try_from(STEPS - STEPS / 2)?;
    let mean = sum / f64::from(sample_count);
    let ripple = peak - low;
    let mean_error = (mean / MEAN_REFERENCE - 1.0).abs();
    let ripple_error = (ripple / RIPPLE_REFERENCE - 1.0).abs();
    if mean_error >= QUALIFICATION_RELATIVE_BOUND || ripple_error >= QUALIFICATION_RELATIVE_BOUND {
        return Err(format!("buck qualification failed: mean={mean:.9} ripple={ripple:.9}").into());
    }
    eprintln!("buck qualification: mean={mean:.9} V ripple={ripple:.9} V");
    Ok(())
}
