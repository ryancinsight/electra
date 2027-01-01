//! Time for each event of a ripple of random gates, for work on the engine.
use aequitas::systems::si::quantities::Time;
use electra_logic::{Delay, FlipFlop, Gate, Level, Logic, Simulation};
use std::time::Instant;

fn main() -> Result<(), electra_logic::LogicError> {
    let ps = |x: usize| Time::from_base(x as f64 * 1e-12);
    for width in [16, 256, 4096] {
        // Registers whose next state mixes three bits of the present one, so that about half of
        // them change with each clock.
        let mut logic = Logic::new();
        let (clock, start) = (logic.net("clock"), logic.net("start"));
        logic.clock("clock", clock, ps(1000), ps(500), ps(500))?;
        logic.stimulus(
            "start",
            start,
            &[(ps(0), Level::High), (ps(100), Level::Low)],
        )?;
        let state = logic.bus("q", width);
        for bit in 0..width {
            let (sum, data) = (logic.net(&format!("s{bit}")), logic.net(&format!("d{bit}")));
            let from = [1, 5, 11].map(|step| state[(bit * 7 + step) % width]);
            let delay = Delay::both(ps(30 + bit % 17));
            logic.gate("sum", Gate::Xor, &from, sum, delay)?;
            let gate = if bit % 3 == 0 {
                Gate::Not
            } else {
                Gate::Buffer
            };
            logic.gate("turn", gate, &[sum], data, delay)?;
            logic.flip_flop(
                "bit",
                FlipFlop {
                    clock,
                    data,
                    reset: Some(start),
                    output: state[bit],
                    delay: Delay::both(ps(50)),
                    setup: ps(20),
                    hold: ps(10),
                },
            )?;
        }
        let mut run = Simulation::watching(logic, &state);
        let cycles = 4_000_000 / width;
        let begin = Instant::now();
        run.advance(electra_logic::Instant::new(ps(1000 * cycles)).unwrap())?;
        let spent = begin.elapsed();
        let changes: usize = state.iter().map(|net| run.wave(*net).len()).sum();
        println!(
            "{width} bits, {cycles} cycles: {spent:?}, {:.0} ns for each register and clock, {changes} changes",
            spent.as_nanos() as f64 / (width * cycles) as f64
        );
    }
    Ok(())
}
