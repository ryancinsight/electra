//! Time a pulse on a line whose capacitors are reverse-biased diodes, which sharpen its edge.
//! Usage: transient_profile SECTIONS [deck|packed]. With `deck` it prints the ngspice deck.
use electra_circuit::nonlinear::NonlinearCircuit;
use electra_circuit::semiconductor::{
    Depletion, DepletionSpec, DiodeModel, JunctionDiode, ThermodynamicTemperature,
};
use electra_circuit::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    SampleRows, TransientRun, parse,
};
use std::{env, error::Error, fmt::Write, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let sections: usize = env::args().nth(1).ok_or("number of sections")?.parse()?;
    let mut line = String::from("V1 in 0 PULSE(1 11 5n 10n 10n 40n 1u)\nR1 in n0 30\n");
    for k in 0..sections {
        writeln!(line, "L{k} n{k} n{} 100n", k + 1)?;
    }
    writeln!(line, "R2 n{sections} 0 30")?;
    let mode = env::args().nth(2);
    if mode.is_some() && mode.as_deref() != Some("packed") {
        println!("Line of diodes\n{line}.model part D(IS=1e-14 CJO=200p VJ=0.7 M=0.5 RS=0.5)");
        (1..=sections).for_each(|k| println!("D{k} 0 n{k} part"));
        println!(
            ".control\ntran 1n 200n\nprint v(n{sections})[length(time)-1]\nrusage\nquit\n.endc\n.end"
        );
        return Ok(());
    }
    line += ".tran 1n 200n\n";
    let room = ThermodynamicTemperature::from_base(300.15);
    let one = Dimensionless::from_base(1.);
    let junction = JunctionDiode::new(ElectricCurrent::from_base(1e-14), one, room);
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: Capacitance::from_base(200e-12),
        built_in: ElectricPotential::from_base(0.7),
        ..Default::default()
    });
    let part = DiodeModel::new(junction.ok_or("junction")?)
        .with_series(ElectricalImpedance::from_base(0.5))
        .ok_or("series resistance")?
        .with_depletion(layer.ok_or("depletion layer")?);
    let mut net = NonlinearCircuit::new(parse(&line)?);
    for k in 1..=sections {
        net.diode(&format!("D{k}"), ["0", &format!("n{k}")], &part)?;
    }
    let start = Instant::now();
    if mode.as_deref() == Some("packed") {
        report(sections, start, net.transient_packed(Default::default())?)
    } else {
        report(sections, start, net.transient(Default::default())?)
    }
}

fn report(
    sections: usize,
    start: Instant,
    run: TransientRun<impl SampleRows>,
) -> Result<(), Box<dyn Error>> {
    let elapsed = start.elapsed().as_secs_f64() * 1e3;
    let last = run.samples.rows().next_back().ok_or("no sample")?;
    let (_, end) = last.volts.iter().next_back().ok_or("no node")?;
    println!(
        "{sections} sections, {} outputs, {elapsed:.1} ms, {:.9} V, {:.1e} A left over",
        run.samples.rows().len(),
        end.into_base(),
        run.residual_amperes.into_base()
    );
    Ok(())
}
