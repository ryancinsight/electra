//! Time a transfer curve of a square grid with a diode from every node to the reference.
//! Usage: nonlinear_profile SIDE [POINTS|deck]. With `deck` it prints the ngspice deck.
use electra_circuit::nonlinear::NonlinearCircuit;
use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, LinearSweep,
    SweepRange, parse,
};
use std::{env, error::Error, fmt::Write, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let side: usize = env::args().nth(1).ok_or("side of the grid")?.parse()?;
    let mode = env::args().nth(2).unwrap_or_else(|| "31".to_owned());
    let mut grid = String::from("V1 n0_0 0 1\n");
    for i in 0..side {
        for j in 0..side {
            if i + 1 < side {
                writeln!(grid, "RA{i}_{j} n{i}_{j} n{}_{j} 0.1", i + 1)?;
            }
            if j + 1 < side {
                writeln!(grid, "RB{i}_{j} n{i}_{j} n{i}_{} 0.1", j + 1)?;
            }
        }
    }
    let places = || (0..side).flat_map(|i| (0..side).map(move |j| format!("{i}_{j}")));
    if mode == "deck" {
        println!("Grid of diodes\n{grid}.model part D(IS=1e-12 N=1.5 RS=0.2)");
        places().for_each(|at| println!("D{at} n{at} 0 part"));
        println!(".control\ndc V1 0 1.5 0.05\nprint i(V1)[30]\nrusage time\nquit\n.endc\n.end");
        return Ok(());
    }
    let points: u32 = mode.parse()?;
    let junction = JunctionDiode::new(
        ElectricCurrent::from_base(1e-12),
        Dimensionless::from_base(1.5),
        ThermodynamicTemperature::from_base(300.15),
    );
    let part = DiodeModel::new(junction.ok_or("junction")?)
        .with_series(ElectricalImpedance::from_base(0.2))
        .ok_or("series resistance")?;
    let mut net = NonlinearCircuit::new(parse(&grid)?);
    for at in places() {
        net.diode(&format!("D{at}"), [&format!("n{at}"), "0"], &part)?;
    }
    let volt = ElectricPotential::from_base;
    let range = LinearSweep {
        start: volt(0.),
        stop: volt(1.5),
        step: volt(1.5 / f64::from(points.max(2) - 1)),
    };
    let start = Instant::now();
    let mut sweep = net.sweep_source("V1", SweepRange::Voltage(range), Default::default())?;
    let (mut iterations, mut current) = (0, 0.);
    while let Some(sample) = sweep.next_point()? {
        let point = &sample.result.linear;
        iterations += point.iterations;
        current = point.probes.amperes[0].1.into_base();
    }
    println!(
        "{} nodes, {iterations} iterations, {:.3} ms, {current:.12e} A",
        side * side,
        start.elapsed().as_secs_f64() * 1e3
    );
    Ok(())
}
