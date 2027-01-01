//! Time `.tran` runs on 1,000-node RC and 500-section RLC ladders over 1,000 steps.
//! Usage: tran_profile [rc|rlc|all] [STEPS]
use electra_circuit::parse;
use std::{env, error::Error, fmt::Write, time::Instant};

fn rc_ladder(nodes: usize, steps: usize) -> Result<String, std::fmt::Error> {
    let dt = 1e-6;
    let stop = dt * steps as f64;
    let mut deck = format!("* {nodes}-node RC ladder\nV1 n0 0 SIN(0 5 1k)\n");
    for i in 0..nodes {
        writeln!(deck, "R{i} n{i} n{} 100", i + 1)?;
        writeln!(deck, "C{i} n{} 0 10n", i + 1)?;
    }
    writeln!(deck, ".tran {dt:e} {stop:e}")?;
    Ok(deck)
}

fn rlc_ladder(sections: usize, steps: usize) -> Result<String, std::fmt::Error> {
    let dt = 1e-6;
    let stop = dt * steps as f64;
    let mut deck =
        format!("* {sections}-section RLC ladder\nV1 n0 0 PULSE(0 5 10u 10u 10u 100u 250u)\n");
    for i in 0..sections {
        writeln!(deck, "R{i} n{i} m{i} 10")?;
        writeln!(deck, "L{i} m{i} n{} 10u", i + 1)?;
        writeln!(deck, "C{i} n{} 0 10n", i + 1)?;
    }
    writeln!(deck, ".tran {dt:e} {stop:e}")?;
    Ok(deck)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let kind = args.next().unwrap_or_else(|| "all".to_owned());
    let steps: usize = args.next().map(|s| s.parse()).transpose()?.unwrap_or(1000);

    if kind == "rc" || kind == "all" {
        let circuit = parse(&rc_ladder(1000, steps)?)?;
        let start = Instant::now();
        let tr = circuit.transient()?;
        let elapsed = start.elapsed().as_secs_f64() * 1e3;
        let last = tr
            .samples
            .last()
            .ok_or("missing sample")?
            .volts
            .iter()
            .next_back()
            .ok_or("missing node")?
            .1
            .into_base();
        println!(
            "rc 1000 nodes, {steps} steps: {elapsed:.3} ms, {} samples, max_kcl={:.3e} A, last={last:.9e} V",
            tr.samples.len(),
            tr.residual_amperes.into_base()
        );
    }
    if kind == "rlc" || kind == "all" {
        let circuit = parse(&rlc_ladder(500, steps)?)?;
        let start = Instant::now();
        let tr = circuit.transient()?;
        let elapsed = start.elapsed().as_secs_f64() * 1e3;
        let last = tr
            .samples
            .last()
            .ok_or("missing sample")?
            .volts
            .iter()
            .next_back()
            .ok_or("missing node")?
            .1
            .into_base();
        println!(
            "rlc 500 sections, {steps} steps: {elapsed:.3} ms, {} samples, max_kcl={:.3e} A, max_v={:.3e} V, last={last:.9e} V",
            tr.samples.len(),
            tr.residual_amperes.into_base(),
            tr.residual_volts.into_base()
        );
    }
    Ok(())
}
