//! Standalone allocation and numerical regression gate, compiled outside the library.
use electra_ac::matching::{ComponentQuality, varactor_l_bank};
use electra_ac::{
    Capacitance, Complex64, ElectricPotential, ElectricalImpedance, Frequency, Inductance,
    Pressure, Time,
};
use electra_circuit::Instant;
use electra_circuit::piezo::{SampledDriveView, WaveformBoundary};
use electra_circuit::receiver::{AdcQuantizer, AdcResolution, BackgroundRail};
use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

struct Meter;
#[global_allocator]
static ALLOCATOR: Meter = Meter;
static CALLS: AtomicUsize = AtomicUsize::new(0);

// SAFETY: All layouts and pointers pass unchanged to the system allocator.
// Atomic counters do not allocate or log during allocation callbacks.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        CALLS.fetch_add(1, Relaxed);
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

fn measure(name: &str, mut run: impl FnMut()) -> usize {
    run();
    let before = CALLS.load(Relaxed);
    for _ in 0..100 {
        run();
    }
    let count = CALLS.load(Relaxed) - before;
    println!("{name}: {count} allocations in 100 warmed calls");
    count
}

fn main() {
    let rail = BackgroundRail::explicit(Pressure::from_base(1.)).unwrap();
    let adc = AdcQuantizer::new(AdcResolution::Bits(12), rail).unwrap();
    let bypass = AdcQuantizer::new(AdcResolution::Unquantized, rail).unwrap();
    let mut samples = [Pressure::from_base(0.); 4096];
    for (x, code) in samples
        .iter_mut()
        .zip([-2049., -1.5, -0.5, 0.5, 1.5, 2048.])
    {
        *x = Pressure::from_base(code / 2048.);
    }
    let mut reconstructed = [Pressure::from_base(0.); 4096];
    let mut codes = [0_i64; 4096];

    // Deliberately allocating control prevents a disabled meter from passing.
    assert!(
        measure("owned ADC control", || {
            black_box(adc.quantize(black_box(&samples)).unwrap());
        }) >= 100
    );
    assert_eq!(
        measure("borrowed ADC bypass", || {
            let record = bypass
                .quantize_into(black_box(&samples), &mut [], &mut [])
                .unwrap();
            assert!(std::ptr::eq(black_box(record.samples), &samples[..]));
            assert!(record.codes.is_none());
        }),
        0
    );
    assert_eq!(
        measure("12-bit ADC into", || {
            let record = adc
                .quantize_into(black_box(&samples), &mut reconstructed, &mut codes)
                .unwrap();
            let codes = black_box(record.codes.unwrap());
            assert_eq!(&codes[..6], &[-2048, -2, 0, 0, 2, 2047]);
            assert_eq!(record.clipped_samples, 2);
            assert_eq!(black_box(record.samples)[4].into_base(), 2. / 2048.);
        }),
        0
    );

    let t = |s| Instant::new(Time::from_base(s)).unwrap();
    let times = [t(0.), t(1e-6), t(2e-6)];
    let volts = [0., 50., 0.].map(ElectricPotential::from_base);
    let r = ElectricalImpedance::from_base(5.);
    let view = SampledDriveView::new(&times, &volts, r).unwrap();
    assert_eq!(
        measure("sampled drive", || {
            let (v, rs) = view
                .sample(black_box(t(0.5e-6)), WaveformBoundary::Reject)
                .unwrap();
            assert_eq!(v.into_base(), 25.);
            assert_eq!(rs, r);
            assert!(SampledDriveView::new(black_box(&times), &volts[..2], r).is_err());
        }),
        0
    );

    let bank = varactor_l_bank::<4>(
        Inductance::from_base(1e-6),
        Capacitance::from_base(1e-10),
        Capacitance::from_base(1e-9),
        Frequency::from_base(1e6),
        ComponentQuality::lossless(),
    )
    .unwrap();
    let corners = std::array::from_fn::<_, 16, _>(|i| {
        (
            Frequency::from_base(925000. + 10000. * i as f64),
            Complex64::new(50., 0.),
            Complex64::new(25., 0.),
        )
    });
    let mut bad = corners;
    bad[7].2.re = f64::NAN;
    assert_eq!(
        measure("matching bank 4x16", || {
            let choice = bank.select_robust(black_box(&corners)).unwrap();
            // Independent series/parallel reduction: Zin=jωL+1/(1/25+jωC).
            assert_eq!(choice.state_index, 1);
            assert!((choice.worst_reflection.into_base() - 0.34134732062945095).abs() < 1e-12);
            assert!((choice.min_transducer_gain.into_base() - 0.8834820066990948).abs() < 1e-12);
            assert!(bank.select_robust(black_box(&bad)).is_err());
        }),
        0
    );
}
