//! Release microbenchmark for `SeriesLoop::new` and `SeriesLoop::at` across filament counts.
use electra_ac::{Frequency, Length, ThermodynamicTemperature, conductor::Metal};
use electra_board_field::trace::{Bar, SeriesLoop};
use std::{hint::black_box, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let copper = Metal::annealed_copper(ThermodynamicTemperature::from_base(293.15))?;
    let bar = |bottom_um: f64, width_um: f64, thickness_um: f64| Bar {
        bottom: Length::from_base(bottom_um * 1e-6),
        width: Length::from_base(width_um * 1e-6),
        thickness: Length::from_base(thickness_um * 1e-6),
    };
    for (label, track, plane, f_max) in [
        (
            "500um_100MHz",
            bar(235., 500., 35.),
            bar(0., 10_000., 35.),
            1e8,
        ),
        (
            "500um_1GHz",
            bar(235., 500., 35.),
            bar(0., 10_000., 35.),
            1e9,
        ),
        (
            "2000um_10GHz",
            bar(235., 2000., 70.),
            bar(0., 10_000., 70.),
            1e10,
        ),
    ] {
        black_box(SeriesLoop::new(
            track,
            &[plane],
            copper,
            Frequency::from_base(f_max),
        )?);
        let mut times = [0_u128; 5];
        let mut route = None;
        for slot in &mut times {
            let start = Instant::now();
            let built = black_box(SeriesLoop::new(
                track,
                &[plane],
                copper,
                Frequency::from_base(f_max),
            )?);
            *slot = start.elapsed().as_nanos();
            route = Some(built);
        }
        times.sort_unstable();
        let route = route.unwrap();
        let start = Instant::now();
        let mut sum = 0.0;
        for k in 0..=100 {
            let f = Frequency::from_base(1e3 * 10_f64.powf(0.05 * f64::from(k)));
            if let Some(pt) = route.at(f) {
                sum += pt.resistance.into_base();
            }
        }
        let sweep_ns = start.elapsed().as_nanos();
        println!(
            "{label}: new median={:.3} ms, at(101)={} ns, check={sum:.6}",
            times[2] as f64 / 1e6,
            sweep_ns
        );
    }
    Ok(())
}
