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
    let mut samples = Vec::with_capacity(STEPS);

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
        if step % PERIOD_STEPS == 0 || step + 1 == STEPS {
            println!(
                "{step},{},{voltage:.9},{current:.9},{load_current:.9},{source_power:.9},{load_power:.9}",
                if high { "high" } else { "low" }
            );
        }
        if step >= STEPS / 2 {
            samples.push(voltage);
        }
    }

    let sample_count = u32::try_from(samples.len())?;
    let mean = samples.iter().sum::<f64>() / f64::from(sample_count);
    let (low, high) = samples
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), value| {
            (low.min(*value), high.max(*value))
        });
    let ripple = high - low;
    let mean_error = (mean / MEAN_REFERENCE - 1.0).abs();
    let ripple_error = (ripple / RIPPLE_REFERENCE - 1.0).abs();
    if mean_error >= QUALIFICATION_RELATIVE_BOUND || ripple_error >= QUALIFICATION_RELATIVE_BOUND {
        return Err(format!("buck qualification failed: mean={mean:.9} ripple={ripple:.9}").into());
    }
    eprintln!("buck qualification: mean={mean:.9} V ripple={ripple:.9} V");
    Ok(())
}
