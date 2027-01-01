//! Standalone probe linked against both builds. Instrumented binaries measure
//! requested heap in a single-threaded solve. Timing binaries use the default allocator.
use electra_circuit::nonlinear::NonlinearCircuit;
use electra_circuit::semiconductor::{
    Depletion, DepletionSpec, DiodeModel, JunctionDiode, ThermodynamicTemperature,
};
use electra_circuit::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, parse,
};
use std::{env, error::Error, fmt::Write, time::Instant};

// Independent test executable only. No allocator changes inside Electra.
#[cfg(heap)]
mod meter {
    use std::{
        alloc::{GlobalAlloc, Layout, System},
        sync::atomic::{AtomicUsize, Ordering::Relaxed},
    };
    static LIVE: AtomicUsize = AtomicUsize::new(0);
    static PEAK: AtomicUsize = AtomicUsize::new(0);
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    static GROWS: AtomicUsize = AtomicUsize::new(0);
    static BLOCKS: AtomicUsize = AtomicUsize::new(0);
    static BYTES: AtomicUsize = AtomicUsize::new(0);
    struct Count;
    #[global_allocator]
    static ALLOC: Count = Count;
    fn add(n: usize) {
        BYTES.fetch_add(n, Relaxed);
        let now = LIVE.fetch_add(n, Relaxed) + n;
        PEAK.fetch_max(now, Relaxed);
    }
    // Each request is passed to System unchanged. Only successful calls update counters.
    // SAFETY: System owns every block. All calls preserve its pointer and layout
    // contracts, and accounting only uses non-allocating atomic operations.
    unsafe impl GlobalAlloc for Count {
        unsafe fn alloc(&self, l: Layout) -> *mut u8 {
            // SAFETY: Forward the caller’s valid nonzero layout unchanged.
            let p = unsafe { System.alloc(l) };
            if !p.is_null() {
                CALLS.fetch_add(1, Relaxed);
                BLOCKS.fetch_add(1, Relaxed);
                add(l.size());
            }
            p
        }
        unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
            // SAFETY: Forward the valid layout and preserve zero initialization.
            let p = unsafe { System.alloc_zeroed(l) };
            if !p.is_null() {
                CALLS.fetch_add(1, Relaxed);
                BLOCKS.fetch_add(1, Relaxed);
                add(l.size());
            }
            p
        }
        unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
            // SAFETY: The original System allocation and layout are passed back together.
            unsafe { System.dealloc(p, l) };
            LIVE.fetch_sub(l.size(), Relaxed);
            BLOCKS.fetch_sub(1, Relaxed);
        }
        unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
            // SAFETY: Forward the live System block, its original layout and valid new size.
            let q = unsafe { System.realloc(p, l, n) };
            if !q.is_null() {
                GROWS.fetch_add(1, Relaxed);
                LIVE.fetch_sub(l.size(), Relaxed);
                add(n);
            }
            q
        }
    }
    pub fn reset() -> (usize, usize) {
        let l = LIVE.load(Relaxed);
        PEAK.store(l, Relaxed);
        CALLS.store(0, Relaxed);
        GROWS.store(0, Relaxed);
        BYTES.store(0, Relaxed);
        (l, BLOCKS.load(Relaxed))
    }
    pub fn read((l, b): (usize, usize)) -> [usize; 6] {
        [
            CALLS.load(Relaxed),
            GROWS.load(Relaxed),
            BYTES.load(Relaxed),
            PEAK.load(Relaxed) - l,
            LIVE.load(Relaxed) - l,
            BLOCKS.load(Relaxed) - b,
        ]
    }
}
use std::hint::black_box;
#[cfg(packed)]
type ResultRun = electra_circuit::PackedTransient;
#[cfg(not(packed))]
type ResultRun = electra_circuit::Transient;
fn perform(solve: impl Fn() -> ResultRun) {
    let dump = env::args().nth(2).as_deref() == Some("dump");
    let n: usize = if dump {
        1
    } else {
        env::args().nth(2).unwrap().parse().unwrap()
    };
    #[cfg(heap)]
    let before = meter::reset();
    let r = black_box(solve());
    #[cfg(heap)]
    let heap = meter::read(before);
    #[cfg(heap)]
    {
        let check = meter::reset();
        for s in r.samples.iter() {
            black_box(s.time);
            for (_, v) in s.volts.iter() {
                black_box(v.into_base());
            }
            for (_, i) in s.amperes.iter() {
                black_box(i.into_base());
            }
        }
        assert_eq!(meter::read(check), [0; 6]);
        println!(
            "{} {} {} {} {} {} {}",
            r.samples.len(),
            heap[0],
            heap[1],
            heap[2],
            heap[3],
            heap[4],
            heap[5]
        );
    }
    if dump {
        println!(
            "{:?} {:x} {:x} {:x}",
            r.stats,
            r.step.into_base().to_bits(),
            r.residual_volts.into_base().to_bits(),
            r.residual_amperes.into_base().to_bits()
        );
        for s in r.samples.iter() {
            print!("{:x}", s.time.into_base().to_bits());
            for (key, v) in s.volts.iter() {
                print!(" v{key}={:x}", v.into_base().to_bits());
            }
            for (key, i) in s.amperes.iter() {
                print!(" i{key}={:x}", i.into_base().to_bits());
            }
            println!();
        }
        return;
    }
    drop(r);
    if cfg!(heap) {
        return;
    }
    let mut total = 0u128;
    let start = Instant::now();
    for _ in 0..n {
        let t = Instant::now();
        let r = black_box(solve());
        total += t.elapsed().as_nanos();
        drop(r);
    }
    println!(
        "{} {}",
        total / n as u128,
        start.elapsed().as_nanos() / n as u128
    );
}
fn main() -> Result<(), Box<dyn Error>> {
    let case = env::args().nth(1).unwrap();
    if case == "rc" {
        let net =
            parse("V1 in 0 PULSE(0 1 0 1n 1n 10u 20u)\nR1 in out 1k\nC1 out 0 1n\n.tran 1n 10u")?;
        #[cfg(packed)]
        perform(|| net.transient_packed().unwrap());
        #[cfg(not(packed))]
        perform(|| net.transient().unwrap());
    } else if case.starts_with("match") || case == "kpulse" {
        let deck = electra_circuit::parse_nonlinear(&std::fs::read_to_string(format!(
            "examples/nonlinear/{case}.cir"
        ))?)?;
        #[cfg(packed)]
        perform(|| {
            deck.transient_packed(Default::default(), Default::default())
                .unwrap()
        });
        #[cfg(not(packed))]
        perform(|| {
            deck.transient(Default::default(), Default::default())
                .unwrap()
        });
    } else {
        let sections = case.trim_start_matches('w').parse::<usize>()?;
        let mut line = String::from("V1 in 0 PULSE(1 11 5n 10n 10n 40n 1u)\nR1 in n0 30\n");
        for k in 0..sections {
            writeln!(line, "L{k} n{k} n{} 100n", k + 1)?;
        }
        writeln!(line, "R2 n{sections} 0 30")?;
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
        let parsed = parse(&line)?;
        let spec = parsed.tran_spec().unwrap();
        let mut net = NonlinearCircuit::new(parsed);
        for k in 1..=sections {
            net.diode(&format!("D{k}"), ["0", &format!("n{k}")], &part)?;
        }

        if case.starts_with('w') {
            use electra_circuit::TranSignal;
            let watch = [
                TranSignal::Voltage(format!("n{sections}")),
                TranSignal::Current("V1".into()),
            ];
            #[cfg(packed)]
            perform(|| {
                net.transient_packed_watching(spec, Default::default(), Default::default(), &watch)
                    .unwrap()
            });
            #[cfg(not(packed))]
            perform(|| {
                net.transient_watching(spec, Default::default(), Default::default(), &watch)
                    .unwrap()
            });
        } else {
            #[cfg(packed)]
            perform(|| net.transient_packed(Default::default()).unwrap());
            #[cfg(not(packed))]
            perform(|| net.transient(Default::default()).unwrap());
        }
    }
    Ok(())
}
