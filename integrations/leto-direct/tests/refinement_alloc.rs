//! Counting-allocator and KCL convergence tests for AC refinement caching (P1)
//! and constant-allocation switching-time Newton solves (P5).
use electra_ac::Frequency;
use electra_circuit::{
    ElectricCurrent, ElectricPotential, ElectricalImpedance, parse, parse_ac,
    transient::{
        Capacitance, Condition, Inductance, LinearMode, Pattern, Periodicity, Stage, Start, Time,
        TimingOptions,
        circuit::{CapacitanceCurve, GROUND, InductanceCurve, SwitchedNetlist},
    },
};
use electra_leto_direct::ac;
use std::{
    alloc::{GlobalAlloc, Layout, System},
    fmt::Write,
    sync::atomic::{AtomicUsize, Ordering},
};

struct CountingAlloc;

static ALLOC_CALLS: AtomicUsize = AtomicUsize::new(0);
static ALLOC_BYTES: AtomicUsize = AtomicUsize::new(0);

#[global_allocator]
static ALLOC: CountingAlloc = CountingAlloc;

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOC_CALLS.fetch_add(1, Ordering::Relaxed);
        ALLOC_BYTES.fetch_add(layout.size(), Ordering::Relaxed);
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        ALLOC_CALLS.fetch_add(1, Ordering::Relaxed);
        ALLOC_BYTES.fetch_add(new_size, Ordering::Relaxed);
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

fn count_allocs<T>(f: impl FnOnce() -> T) -> (usize, usize, T) {
    let c0 = ALLOC_CALLS.load(Ordering::Relaxed);
    let b0 = ALLOC_BYTES.load(Ordering::Relaxed);
    let out = std::hint::black_box(f());
    let c1 = ALLOC_CALLS.load(Ordering::Relaxed);
    let b1 = ALLOC_BYTES.load(Ordering::Relaxed);
    (c1 - c0, b1 - b0, out)
}

fn stiff_dense_deck() -> String {
    let mut text = String::from("V1 in 0 AC 1\nCstiff in n0 1\n");
    for i in 0..100 {
        text.push_str(&format!("R{i} n{i} n{} 1\nRg{i} n{i} 0 1k\n", i + 1));
    }
    text.push_str("Rclose n100 n0 1\n");
    text
}

fn stiff_tree_deck() -> String {
    let mut text = String::from("V1 in 0 AC 1\nCstiff in n0 1\n");
    for i in 0..200 {
        text.push_str(&format!("R{i} n{i} n{} 1\nRg{i} n{i} 0 1k\n", i + 1));
    }
    text
}

fn stiff_ring_deck() -> String {
    let mut text = stiff_tree_deck();
    text.push_str("Rclose n200 n0 1\n");
    text
}

fn stiff_reduction_core_deck() -> String {
    let mut text = String::from(
        "V1 drive 0 AC 1\nCstiff drive a 1\nRin drive a 4\nRac a c 2\nRbc b c 3\n\
         Rad a d 5\nRbd b d 7\nRcd c d 9\nRload b 0 1\nCload d 0 0.1\n",
    );
    let mut last = String::from("a");
    for i in 1..=150 {
        let next = if i == 150 {
            "b".to_owned()
        } else {
            format!("n{i}")
        };
        text.push_str(&format!("Rs{i} {last} {next} 1\n"));
        last = next;
    }
    text
}

#[test]
fn prepared_ac_refinement_and_timing_newton_steps_perform_zero_per_round_allocations() {
    let f = Frequency::from_base(1e8);
    for (label, text) in [
        ("dense100", stiff_dense_deck()),
        ("tree201", stiff_tree_deck()),
        ("ring201", stiff_ring_deck()),
        ("core150", stiff_reduction_core_deck()),
    ] {
        let deck = parse_ac(&text).unwrap();
        let point = ac::solve(&deck, f).unwrap();
        assert!(
            point.residual.into_base() < 1e-14,
            "{label} residual {:e}",
            point.residual.into_base()
        );

        let mut prepared = ac::Prepared::new(&deck, f).unwrap();
        let system = deck.assemble(f).unwrap();
        let currents: Vec<_> = system.currents().collect();
        let mut volts: Vec<_> = deck
            .boundary()
            .iter()
            .map(|v| v.unwrap_or_default())
            .collect();

        // Warmup once, then assert strictly zero heap allocations on repeated solves.
        prepared.solve_currents(&currents, &mut volts).unwrap();
        for round in 0..4 {
            let (calls, bytes, res) =
                count_allocs(|| prepared.solve_currents(&currents, &mut volts));
            res.unwrap();
            assert_eq!(
                (calls, bytes),
                (0, 0),
                "{label} round {round} allocated {calls} times ({bytes} bytes)"
            );
        }
    }

    // Verify P5 Pattern::solve performs zero per-iteration allocations across Newton steps.
    let l = 470e-9_f64;
    let c = 580e-12_f64;
    let bridge = |held: bool| -> LinearMode<3> {
        let (load, on, wire) = (2e3, 0.1, 1.);
        let g = if held { 1. / on } else { 0. };
        LinearMode::new(
            [
                [-(g + 1. / load) / c, -1. / c, 0.],
                [1. / l, -wire / l, 0.],
                [-g, 0., 0.],
            ],
            [g * 40. / c, 0., g * 40.],
        )
        .unwrap()
    };
    let (held, open) = (bridge(true), bridge(false));
    let stages = [
        Stage::<3, 2>::new(&held, Time::from_base(250e-9), [-1., -1.]),
        Stage::free(&open, 0),
        Stage::free(&held, 1),
    ];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Periodic {
            periodicity: Periodicity::HalfWave,
            sums: [false, false, true],
        },
    };
    let conditions = [
        Condition {
            after: 2,
            weight: [1., 0., 0.],
            offset: 40.,
            scale: 40.,
        },
        Condition {
            after: 3,
            weight: [0., 1., 0.],
            offset: 0.,
            scale: 1.,
        },
    ];
    let (calls_1step, _, res_1step) = count_allocs(|| {
        pattern
            .solve(
                &conditions,
                [Time::from_base(12e-9), Time::from_base(30e-9)],
                TimingOptions {
                    tolerance: 1e9,
                    iterations: 1,
                    reach: Time::from_base(20e-9),
                },
            )
            .unwrap()
    });
    let (calls_many, _, timed) = count_allocs(|| {
        pattern
            .solve(
                &conditions,
                [Time::from_base(12e-9), Time::from_base(30e-9)],
                TimingOptions {
                    tolerance: 1e-11,
                    iterations: 40,
                    reach: Time::from_base(20e-9),
                },
            )
            .unwrap()
    });
    assert!(res_1step.residual > 1e-3);
    assert!(timed.residual <= 1e-11);
    assert_eq!(
        calls_many, 8,
        "expected fixed 8 workspace/output allocations, got {calls_many}"
    );
    assert!(
        calls_1step <= calls_many,
        "unexpected extra allocations: 1step={calls_1step}, many={calls_many}"
    );

    // Verify P2 Circuit::transient performs 0 heap allocations per internal timestep.
    let rc_deck = |stop: &str| {
        let mut d = String::from("V1 n0 0 SIN(0 5 1k)\n");
        for i in 0..200 {
            writeln!(d, "R{i} n{i} n{} 100", i + 1).unwrap();
            writeln!(d, "C{i} n{} 0 10n", i + 1).unwrap();
        }
        writeln!(d, ".tran {stop} {stop} 0 1u").unwrap();
        parse(&d).unwrap()
    };
    let rc_100 = rc_deck("100u");
    let rc_500 = rc_deck("500u");
    let (calls_100, bytes_100, tr_100) = count_allocs(|| rc_100.transient().unwrap());
    let (calls_500, bytes_500, tr_500) = count_allocs(|| rc_500.transient().unwrap());
    assert_eq!(tr_100.samples.len(), 2);
    assert_eq!(tr_500.samples.len(), 2);
    assert_eq!(
        (calls_100, bytes_100),
        (calls_500, bytes_500),
        "per-step transient allocations detected: 100u=({calls_100}, {bytes_100}), 500u=({calls_500}, {bytes_500})"
    );

    // Verify P6 steady-state switched-circuit intervals perform 0 heap allocations once phases are cached.
    let ohm = ElectricalImpedance::from_base;
    let volt = ElectricPotential::from_base;
    let amp = ElectricCurrent::from_base;
    let farad = Capacitance::from_base;
    let henry = Inductance::from_base;
    let sec = Time::from_base;
    let mut snet = SwitchedNetlist::new();
    let (rail, node, out) = (snet.node(), snet.node(), snet.node());
    snet.voltage(rail, GROUND, volt(24.)).unwrap();
    let high_sw = snet.switch(rail, node, ohm(0.05)).unwrap();
    snet.diode(node, rail, volt(0.7), ohm(0.05)).unwrap();
    let low_sw = snet.switch(node, GROUND, ohm(0.05)).unwrap();
    snet.diode(GROUND, node, volt(0.7), ohm(0.05)).unwrap();
    let curve = CapacitanceCurve::tabulated(
        &[
            (volt(0.), farad(2e-9)),
            (volt(5.), farad(5e-10)),
            (volt(24.), farad(1e-10)),
        ],
        8,
    )
    .unwrap();
    let c_upper = snet.nonlinear_capacitor(rail, node, &curve).unwrap();
    snet.nonlinear_capacitor(node, GROUND, &curve).unwrap();
    let core = InductanceCurve::saturating(henry(4e-6), henry(5e-7), amp(1.), amp(20.), 8).unwrap();
    let l_out = snet.nonlinear_inductor(node, out, &core).unwrap();
    let c_out = snet.capacitor(out, GROUND, farad(1e-7)).unwrap();
    snet.resistor(out, GROUND, ohm(5.)).unwrap();
    let scircuit = snet.prepare::<3>().unwrap();
    let spattern = [
        (scircuit.gates(&[high_sw]), sec(400e-9)),
        (scircuit.gates(&[]), sec(50e-9)),
        (scircuit.gates(&[low_sw]), sec(500e-9)),
        (scircuit.gates(&[]), sec(50e-9)),
    ];
    let sstart = scircuit
        .state(
            &[(c_upper, volt(12.)), (c_out, volt(12.))],
            &[(l_out, amp(0.))],
        )
        .unwrap();
    let mut srun = scircuit.run(sstart).unwrap();
    for (gates, dt) in spattern.iter().cycle().take(40) {
        srun.advance(gates, *dt, |_| {}).unwrap();
    }
    let (scalls, sbytes, sres) = count_allocs(|| {
        for (gates, dt) in spattern.iter().cycle().take(80) {
            srun.advance(gates, *dt, |_| {})?;
        }
        Ok::<(), electra_circuit::transient::circuit::CircuitError>(())
    });
    sres.unwrap();
    assert_eq!(
        (scalls, sbytes),
        (0, 0),
        "steady-state switched advance allocated {scalls} times ({sbytes} bytes)"
    );
}
