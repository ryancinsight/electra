//! DC bias and incremental gain of a resistively loaded, saturated level-1 NMOS.
//! Inputs are supply V, gate V, drain load Ω, threshold V and KP × W/L in A/V².
use electra_circuit::{
    ElectricConductance, ElectricPotential, ElectricalImpedance, semiconductor::LongChannelNmos,
};
use std::{env, error::Error};

fn main() -> Result<(), Box<dyn Error>> {
    let inputs = env::args()
        .skip(1)
        .map(|arg| arg.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()?;
    let &[supply, gate, load, threshold, beta] = inputs.as_slice() else {
        return Err("expected supply_V gate_V load_ohm threshold_V beta_A_per_V2".into());
    };
    if !supply.is_finite() || supply <= 0. || !load.is_finite() || load <= 0. {
        return Err("supply and drain load must be positive and finite".into());
    }
    let supply = ElectricPotential::from_base(supply);
    let gate = ElectricPotential::from_base(gate);
    let load = ElectricalImpedance::from_base(load);
    let model = LongChannelNmos::new(
        ElectricPotential::from_base(threshold),
        ElectricPotential::from_base(1.),
        ElectricConductance::from_base(beta),
    )
    .ok_or("invalid threshold or channel coefficient")?;
    // In saturation Id is independent of Vds. Check that the resulting bias
    // remains in that region before using this one-step load-line solution.
    let saturated = model.at(gate, supply).ok_or("invalid forward bias")?;
    let drain = supply - load * saturated.drain;
    let bias = model
        .at(gate, drain)
        .ok_or("drain outside forward channel")?;
    if bias.gds.into_base() != 0. || bias.gm.into_base() <= 0. {
        return Err("this reference requires a conducting saturated channel".into());
    }
    let current = bias.drain;
    let gain = -(bias.gm * load).into_base();
    let supply_power = (supply * current).into_base();
    let load_power = ((supply - drain) * current).into_base();
    let device_power = (drain * current).into_base();
    if ![gain, supply_power, load_power, device_power]
        .into_iter()
        .all(f64::is_finite)
    {
        return Err("nonfinite amplifier response".into());
    }
    println!("drain_V,drain_A,supply_A,supply_delivered_W,load_W,device_W,gain_V_per_V");
    println!(
        "{:.17e},{:.17e},{:.17e},{supply_power:.17e},{load_power:.17e},{device_power:.17e},{gain:.17e}",
        drain.into_base(),
        current.into_base(),
        -current.into_base()
    );
    Ok(())
}
