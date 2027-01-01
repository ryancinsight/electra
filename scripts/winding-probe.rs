//! Same source linked against both revisions. The harness lives outside the
//! package so the base never needs a Cargo manifest change.
use electra_circuit::{
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse_nonlinear,
};
use std::{hint::black_box, time::Instant};

fn measure(iterations: usize, run: impl Fn()) {
    run();
    let start = Instant::now();
    for _ in 0..iterations {
        run();
    }
    println!("{}", start.elapsed().as_nanos() / iterations as u128);
}

fn main() {
    let mut args = std::env::args().skip(1);
    let case = args.next().unwrap();
    let repeats = args.next().unwrap().parse().unwrap();
    if case == "bank128" {
        let mut text = String::from("* independent transformers\n");
        for i in 0..128 {
            text.push_str(&format!(
                "Lp{i} a{i} 0 150u\nLs{i} b{i} 0 600u\nK{i} Lp{i} Ls{i} 0.975\n"
            ));
        }
        measure(repeats, || {
            black_box(parse_nonlinear(black_box(&text)).unwrap());
        });
        return;
    }
    if case == "group32" {
        let mut text = String::from("* 32 windings\nK1");
        for i in 0..32 {
            text.push_str(&format!(" L{i}"));
        }
        text.push_str(" 0.4\n");
        for i in 0..32 {
            text.push_str(&format!("L{i} n{i} 0 1u\nR{i} n{i} 0 50\n"));
        }
        measure(repeats, || {
            black_box(parse_nonlinear(black_box(&text)).unwrap());
        });
        return;
    }
    let text = match case.as_str() {
        "match180" => include_str!("../examples/nonlinear/match180.cir"),
        "match220" => include_str!("../examples/nonlinear/match220.cir"),
        "match1meg" => include_str!("../examples/nonlinear/match1meg.cir"),
        "kpulse" | "pair" => include_str!("../examples/nonlinear/kpulse.cir"),
        _ => panic!("unknown case"),
    };
    if case == "pair" {
        measure(repeats, || {
            black_box(parse_nonlinear(black_box(text)).unwrap());
        });
        return;
    }
    let deck = parse_nonlinear(text).unwrap();
    if case == "match180" {
        measure(repeats, || {
            black_box(deck.ac_sweep(NewtonOptions::default()).unwrap());
        });
        return;
    }
    let solve = || {
        deck.transient(NewtonOptions::default(), TransientAccuracy::default())
            .unwrap()
    };
    if repeats == 0 {
        let run = solve();
        let stats = &run.stats;
        println!(
            "{} {} {} {}",
            stats.accepted, stats.rejected_lte, stats.rejected_newton, stats.newton_iterations
        );
        for sample in run.samples {
            print!("{}", sample.time.into_base());
            for (_, voltage) in sample.volts {
                print!(" {}", voltage.into_base());
            }
            for (_, current) in sample.amperes {
                print!(" {}", current.into_base());
            }
            println!();
        }
        return;
    }
    measure(repeats, || {
        black_box(solve());
    });
}
