//! High-frequency and multi-return monotonicity tests for `SeriesLoop`.
use electra_ac::{
    Frequency, Length,
    conductor::{Metal, Resistivity},
};
use electra_board_field::trace::{Bar, SeriesLoop};

const RHO: f64 = 1.7241e-8;

fn bar(bottom_um: f64, width_um: f64, thickness_um: f64) -> Bar {
    let [bottom, width, thickness] =
        [bottom_um, width_um, thickness_um].map(|um| Length::from_base(um * 1e-6));
    Bar {
        bottom,
        width,
        thickness,
    }
}

#[test]
fn wide_high_frequency_trace_stays_monotonic_from_dc_to_skin_limit() {
    let copper = Metal::from_resistivity(Resistivity::from_base(RHO)).unwrap();
    let track = bar(235., 1_000., 35.);
    let planes = [bar(0., 10_000., 35.), bar(500., 10_000., 35.)];
    let f_max = 5e8;
    let route = SeriesLoop::new(track, &planes, copper, Frequency::from_base(f_max)).unwrap();

    let dc = route.at(Frequency::default()).unwrap();
    let mut prev = dc;
    for step in 0..=40 {
        let hz = 1e3 * 10_f64.powf(0.14 * f64::from(step));
        if hz > f_max {
            break;
        }
        let next = route.at(Frequency::from_base(hz)).unwrap();
        assert!(
            next.resistance.into_base() > prev.resistance.into_base(),
            "resistance did not rise at {hz} Hz"
        );
        assert!(
            next.inductance.into_base() < prev.inductance.into_base(),
            "inductance did not fall at {hz} Hz"
        );
        prev = next;
    }
}
