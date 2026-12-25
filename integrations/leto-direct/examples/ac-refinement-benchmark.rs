//! Benchmark AC solves and cached refinement-loop RHS solves on stiff bridges.
use electra_ac::{Complex64, Frequency};
use electra_circuit::parse_ac;
use electra_leto_direct::ac;
use std::{
    alloc::{GlobalAlloc, Layout, System},
    error::Error,
    hint::black_box,
    sync::atomic::{AtomicUsize, Ordering},
    time::Instant,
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

fn measure<T>(warmups: usize, runs: usize, mut f: impl FnMut() -> T) -> (u128, usize, usize, T) {
    for _ in 0..warmups {
        black_box(f());
    }
    let mut times = Vec::with_capacity(runs);
    let mut last = None;
    let mut calls = 0;
    let mut bytes = 0;
    for _ in 0..runs {
        let c0 = ALLOC_CALLS.load(Ordering::Relaxed);
        let b0 = ALLOC_BYTES.load(Ordering::Relaxed);
        let start = Instant::now();
        let out = black_box(f());
        let elapsed = start.elapsed().as_nanos();
        let c1 = ALLOC_CALLS.load(Ordering::Relaxed);
        let b1 = ALLOC_BYTES.load(Ordering::Relaxed);
        times.push(elapsed);
        calls = c1 - c0;
        bytes = b1 - b0;
        last = Some(out);
    }
    times.sort_unstable();
    (times[runs / 2], calls, bytes, last.unwrap())
}

fn main() -> Result<(), Box<dyn Error>> {
    let f = Frequency::from_base(1e8);
    let mut dense100 = String::from("V1 in 0 AC 1\nCstiff in n0 1\n");
    for i in 0..100 {
        dense100.push_str(&format!("R{i} n{i} n{} 1\nRg{i} n{i} 0 1k\n", i + 1));
    }
    dense100.push_str("Rclose n100 n0 1\n");

    let mut tree201 = String::from("V1 in 0 AC 1\nCstiff in n0 1\n");
    for i in 0..200 {
        tree201.push_str(&format!("R{i} n{i} n{} 1\nRg{i} n{i} 0 1k\n", i + 1));
    }
    let mut ring201 = tree201.clone();
    ring201.push_str("Rclose n200 n0 1\n");

    for (label, text) in [
        ("dense100", dense100),
        ("tree201", tree201),
        ("ring201", ring201),
    ] {
        let deck = parse_ac(&text)?;
        let (med, calls, bytes, pt) = measure(2, 7, || ac::solve(&deck, f).unwrap());
        let mut prepared = ac::Prepared::new(&deck, f)?;
        let sys = deck.assemble(f)?;
        let currents: Vec<Complex64> = sys.currents().map(|i| i.into_base()).collect();
        let mut volts: Vec<_> = deck
            .boundary()
            .iter()
            .map(|v| v.unwrap_or_default())
            .collect();
        let (rhs_med, rhs_calls, rhs_bytes, _) = measure(2, 7, || {
            prepared.solve_currents(&currents, &mut volts).unwrap();
        });
        println!(
            "{label}: solve median={med} ns (allocs={calls}, bytes={bytes}, res={:e}) | \
             cached_rhs median={rhs_med} ns (allocs={rhs_calls}, bytes={rhs_bytes})",
            pt.residual.into_base()
        );
    }
    Ok(())
}
