//! Standalone external consumer. Timing uses the normal allocator.
use electra_circuit::semiconductor::CompactModelPlugin;
#[cfg(feature = "embedded")]
use electra_circuit::semiconductor::VaCompactPlugin as Plugin;
use electra_va::{VaCompiledModule as Module, VaEvalResult};
#[cfg(not(feature = "embedded"))]
use electra_va_circuit::VaCompactPlugin as Plugin;
#[cfg(feature = "meter")]
use stats_alloc::{INSTRUMENTED_SYSTEM, Region, StatsAlloc};
#[cfg(feature = "meter")]
use std::alloc::System;
#[cfg(feature = "meter")]
#[global_allocator]
static GLOBAL: &StatsAlloc<System> = &INSTRUMENTED_SYSTEM;
fn plugin(n: usize, i: usize) -> Plugin {
    let args = (0..n)
        .map(|i| format!("n{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let source = format!(
        "module m{i}({args}); inout {args}; electrical {args}; real u; analog begin u=V(n0,n1); I(n0,n1)<+u*u+ddt(2.0*u); I(n0,n1)<+white_noise(abs(u), \"shot{i}\"); end endmodule"
    );
    Plugin::new(
        Module::compile_str(&source)
            .unwrap()
            .instantiate_default(300.)
            .unwrap(),
    )
}
fn measure<F: FnMut(usize)>(name: &str, mut f: F) {
    let _case = tracing::info_span!("measure", name).entered();
    tracing::info_span!("arrange").in_scope(|| f(0));
    #[cfg(feature = "meter")]
    {
        let _act = tracing::info_span!("act").entered();
        let reg = Region::new(GLOBAL);
        for i in 1..=1000 {
            f(i)
        }
        let x = reg.change();
        drop(_act);
        let _check = tracing::info_span!("assert").entered();
        if !name.contains("labels") && std::env::var_os("VA_BASELINE").is_none() {
            // Each returned noise vector and its owned source label escape.
            let owned = if name == "noise" { 2000 } else { 0 };
            assert_eq!(
                (x.allocations, x.reallocations, x.deallocations),
                (owned, 0, owned)
            );
        }
        println!(
            "{name} over 1000 calls: {} alloc, {} free, {} realloc, {} bytes retained",
            x.allocations,
            x.deallocations,
            x.reallocations,
            x.bytes_allocated as i64 - x.bytes_deallocated as i64
        );
    }
    #[cfg(not(feature = "meter"))]
    {
        let _phase = tracing::info_span!("act").entered();
        let mut runs = [0u128; 9];
        for t in &mut runs {
            let now = std::time::Instant::now();
            for i in 1..=10000 {
                f(std::hint::black_box(i))
            }
            *t = now.elapsed().as_nanos();
        }
        runs.sort_unstable();
        println!("{name} median_ns={:.1}", runs[4] as f64 / 10000.);
    }
}
fn parameters(n: usize) {
    let _case = tracing::info_span!("parameters", n).entered();
    let m=tracing::info_span!("arrange").in_scope(||{
        let pins=(0..n).map(|i|format!("n{i}")).collect::<Vec<_>>().join(",");
        Module::compile_str(&format!("module m({pins}); inout {pins}; electrical {pins}; parameter integer A=1; parameter real P=1.0+(A/2) from [-4:4]; analog I(n0,n1)<+P; endmodule")).unwrap()
    });
    for (a, expected) in [(1, 1.), (-7, -2.), (5, 3.)] {
        let result = tracing::info_span!("act", a).in_scope(|| {
            m.instantiate(300., &[("A", electra_va::ParamValue::Int(a))])
                .unwrap()
                .eval(&vec![0.; n])
                .unwrap()
        });
        tracing::info_span!("assert", expected)
            .in_scope(|| assert_eq!(&result.currents[..2], &[expected, -expected]));
    }
}
fn main() {
    tracing_subscriber::fmt()
        .with_writer(std::io::stderr)
        .with_ansi(false)
        .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
        .init();
    for n in [2, 17] {
        println!("{n} nodes");
        if std::env::var_os("VA_BASELINE").is_none() {
            parameters(n);
        }
        let p = plugin(n, 0);
        let mut volts = vec![0.; n];
        let mut v = VaEvalResult::default();
        p.instance().eval_into(&volts, &mut v).unwrap();
        let mut l = p.load(&volts).unwrap();
        let mut q = p.stored(&volts).unwrap();
        measure("eval_into", |i| {
            volts[0] = i as f64;
            p.instance().eval_into(&volts, &mut v).unwrap();
            assert_eq!(v.currents[0], volts[0] * volts[0]);
        });
        measure("load_into", |i| {
            volts[0] = i as f64;
            p.load_into(&volts, &mut l).unwrap();
            assert_eq!(l.jacobian[0], volts[0] * 2.);
        });
        measure("stored_into", |i| {
            volts[0] = i as f64;
            p.stored_into(&volts, &mut q).unwrap();
            assert_eq!(q.charges[0], volts[0] * 2.);
        });
        measure("noise", |i| {
            volts[0] = -(i as f64);
            let samples = p.instance().eval_noise(&volts).unwrap();
            assert_eq!(samples[0].white_psd, i as f64);
        });
        measure("paired", |i| {
            volts[0] = i as f64;
            p.load_into(&volts, &mut l).unwrap();
            p.stored_into(&volts, &mut q).unwrap();
            assert_eq!(
                (l.currents[0], l.jacobian[0], q.charges[0], q.gradient[0]),
                (volts[0] * volts[0], volts[0] * 2., volts[0] * 2., 2.)
            );
        });
        measure("unchanged", |_| {
            volts[0] = -3.;
            p.load_into(&volts, &mut l).unwrap();
            p.stored_into(&volts, &mut q).unwrap();
            assert_eq!((l.currents[0], q.charges[0]), (9., -6.));
        });
    }
    #[cfg(feature = "meter")]
    measure("unique labels", |i| {
        drop(plugin(2, i));
    });
}
