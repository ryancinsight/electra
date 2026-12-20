//! Time passive AC solves on one parsed deck (no parse or CSV time in samples).
use electra_ac::Frequency;
use electra_circuit::parse_ac;
use electra_leto_direct::ac;
use std::{
    error::Error,
    hint::black_box,
    io::{self, Write},
    time::Instant,
};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 5 {
        return Err("usage: ac-tree-benchmark FILE FREQUENCY_HZ WARMUPS REPETITIONS".into());
    }
    let deck = parse_ac(&std::fs::read_to_string(&args[1])?)?;
    let frequency = Frequency::from_base(args[2].parse()?);
    let warmups: usize = args[3].parse()?;
    let repeats: usize = args[4].parse()?;
    if repeats == 0 {
        return Err("at least one measured solve is required".into());
    }
    let total = warmups.checked_add(repeats).ok_or("too many iterations")?;
    for i in 0..total {
        let start = Instant::now();
        let result = black_box(ac::solve(black_box(&deck), frequency));
        let elapsed = start.elapsed().as_nanos();
        if i >= warmups {
            eprintln!("solver_ns={elapsed}");
        }
        let point = result?;
        if i + 1 == total {
            let mut out = io::BufWriter::new(io::stdout().lock());
            writeln!(out, "node,real_V,imag_V")?;
            for (name, v) in deck.nodes().iter().zip(point.volts) {
                let z = v.into_base();
                writeln!(out, "\"{}\",{},{}", name.replace('"', "\"\""), z.re, z.im)?;
            }
            out.flush()?;
            eprintln!("max_kcl_A={}", point.residual.into_base());
        }
    }
    Ok(())
}
