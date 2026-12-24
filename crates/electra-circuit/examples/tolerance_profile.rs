//! Time a Monte Carlo run of a square resistor grid in which every resistor varies.
//! Usage: tolerance_profile SIDE DRAWS [decks]. With `decks` each draw reads a new deck and
//! solves it on its own, which is the only way without a study.
use electra_circuit::nonlinear::NonlinearCircuit;
use electra_circuit::tolerance::{Spread, Study};
use electra_circuit::{Dimensionless, direct::SparseLu, parse};
use std::{env, error::Error, fmt::Write, time::Instant};

/// Deck of the grid with a factor on each resistor, and the number of resistors.
fn grid(side: usize, mut factor: impl FnMut() -> f64) -> Result<(String, usize), std::fmt::Error> {
    let mut deck = String::from("V1 n0_0 0 1\n");
    let mut count = 0;
    let mut add = |a: String, b: &str, ohms: f64| {
        count += 1;
        writeln!(deck, "R{count} {a} {b} {}", ohms * factor())
    };
    for i in 0..side {
        for j in 0..side {
            add(format!("n{i}_{j}"), "0", 50.)?;
            if i + 1 < side {
                add(format!("n{i}_{j}"), &format!("n{}_{j}", i + 1), 0.1)?;
            }
            if j + 1 < side {
                add(format!("n{i}_{j}"), &format!("n{i}_{}", j + 1), 0.1)?;
            }
        }
    }
    Ok((deck, count))
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let side: usize = args.next().ok_or("side of the grid")?.parse()?;
    let draws: usize = args.next().ok_or("number of draws")?.parse()?;
    let corner = format!("n{0}_{0}", side - 1);
    let (deck, count) = grid(side, || 1.)?;
    let mean = if args.next().is_some() {
        let mut state = 1_u64;
        let mut factor = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            1. + 0.05 * (2. * (state >> 11) as f64 / (1_u64 << 53) as f64 - 1.)
        };
        let start = Instant::now();
        let mut sum = 0.;
        for _ in 0..draws {
            let circuit = parse(&grid(side, &mut factor)?.0)?;
            let point = circuit.operating_point_direct::<SparseLu>(Default::default())?;
            let mut volts = point.probes.volts.iter();
            let (_, v) = volts.find(|(name, _)| *name == corner).ok_or("corner")?;
            sum += v.into_base();
        }
        println!(
            "{count} resistors, {:.1} us per draw",
            per_draw(start, draws)
        );
        sum / draws as f64
    } else {
        let net = NonlinearCircuit::new(parse(&deck)?);
        let mut study = Study::new(&net, Default::default());
        for k in 1..=count {
            let half = Dimensionless::from_base(0.05);
            study.vary(&[&format!("R{k}")], half, Spread::Uniform)?;
        }
        let probe = study.voltage(&corner)?;
        let start = Instant::now();
        let samples = study.monte_carlo(1, draws)?;
        println!(
            "{count} resistors, {:.1} us per draw",
            per_draw(start, draws)
        );
        samples.mean(probe).into_base()
    };
    println!("mean voltage of the far corner {mean:.6} V");
    Ok(())
}

fn per_draw(start: Instant, draws: usize) -> f64 {
    start.elapsed().as_secs_f64() * 1e6 / draws as f64
}
