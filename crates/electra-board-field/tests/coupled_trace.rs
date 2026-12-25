//! Tests for coupled even/odd-mode microstrip and stripline RLGC and crosstalk.
use electra_ac::{
    Complex64, Dimensionless, Frequency, Length, ThermodynamicTemperature, Time, conductor::Metal,
};
use electra_board_field::trace::{Bar, CoupledSeries, CoupledShunt, SeriesLoop, ShuntSection};
use std::f64::consts::{PI, TAU};

const EPSILON: f64 = 8.854_187_818_8e-12;

fn copper() -> Metal {
    Metal::annealed_copper(ThermodynamicTemperature::from_base(293.15)).unwrap()
}

fn relative(value: f64, exact: f64) -> f64 {
    ((value - exact) / exact).abs()
}

/// Lower plane, centred track and upper plane at a spacing of 1 mm.
fn between(width_mm: f64, thick_mm: f64) -> [Bar; 3] {
    let bottom = 1. + 0.5 * (1. - thick_mm);
    [
        bar(0., 1., 1.),
        bar(bottom, width_mm, thick_mm),
        bar(2., 1., 1.),
    ]
}

/// Cohn's fringing capacitance of one corner of a wide strip with its thickness, which is exact.
#[test]
fn wide_striplines_reach_the_plate_capacitor_with_its_exact_edge() {
    let unity = Dimensionless::from_base(1.);
    for thick in [0.02, 0.2, 0.5] {
        let x: f64 = 1. / (1. - thick);
        let corner = (2. * x * (x + 1.).ln() - (x - 1.) * (x * x - 1.).ln()) / PI;
        for width in [2., 10., 50., 200., 1_000.] {
            let [lower, track, upper] = between(width, thick);
            let section = ShuntSection::stripline(track, lower, upper, unity).unwrap();
            let found = section.capacitance_per_length.into_base() / EPSILON;
            let exact = 4. * width * x + 4. * corner;
            assert!(
                relative(found, exact) < 2e-3,
                "{thick} {width} {found} {exact}"
            );
        }
    }
}

/// Cohn's edge capacitances of thin coupled strips, exact for strips wider than the spacing.
#[test]
fn wide_coupled_striplines_match_cohn() {
    let unity = Dimensionless::from_base(1.);
    for width in [2., 50., 200.] {
        for gap in [0.2, 0.5, 2.] {
            let [lower, track, upper] = between(width, 1e-3);
            let gap_length = Length::from_base(gap * 1e-3);
            let pair = CoupledShunt::stripline(track, gap_length, lower, upper, unity).unwrap();
            let turn = (0.5 * PI * gap).tanh();
            for (mode, inner) in [(pair.even, turn), (pair.odd, 1. / turn)] {
                let found = mode.capacitance_per_length.into_base() / EPSILON;
                let exact = 4. * width + 4. / PI * (2_f64.ln() + (1. + inner).ln());
                assert!(
                    relative(found, exact) < 4e-3,
                    "{width} {gap} {found} {exact}"
                );
            }
        }
    }
}

#[test]
fn modes_of_a_pair_have_their_own_series_impedance() {
    let (plane, track) = (bar(0., 10., 0.035), bar(0.235, 0.35, 0.035));
    let gap = Length::from_base(0.15e-3);
    let highest = Frequency::from_base(50e6);
    let series = CoupledSeries::new(track, gap, &[plane], copper(), highest).unwrap();
    // At direct current, a track in the odd mode has the other track for its whole return.
    let direct = |route: &SeriesLoop| {
        let point = route.at(Frequency::default()).unwrap();
        point.resistance.into_base()
    };
    let rho = copper().conductivity().into_base().recip();
    let own = rho / (0.35e-3 * 35e-6);
    let half_plane = rho / (5e-3 * 35e-6);
    assert!(relative(direct(&series.odd), own) < 1e-9);
    assert!(relative(direct(&series.even), own + half_plane) < 1e-9);
    // With a thin skin, the field outside of the copper is that of the static charges.
    let shunt = CoupledShunt::microstrip(track, gap, plane, Dimensionless::from_base(4.3)).unwrap();
    for (series, shunt) in [(&series.even, &shunt.even), (&series.odd, &shunt.odd)] {
        let point = series.at(highest).unwrap();
        let inside = point.resistance.into_base() / (TAU * highest.into_base());
        let outside = point.inductance.into_base() - inside;
        let exact = shunt.external_inductance_per_length.into_base();
        assert!(relative(outside, exact) < 0.02, "{outside} {exact}");
    }
    let line = shunt
        .line(
            &series,
            Dimensionless::from_base(0.02),
            Length::from_base(0.1),
            highest,
        )
        .unwrap();
    for (line, shunt) in [(line.even, shunt.even), (line.odd, shunt.odd)] {
        // Each mode hardly reflects between ports of its own ideal impedance.
        let port = line.at(highest, shunt.characteristic_impedance()).unwrap();
        let echo = port.terminated(Complex64::new(0., 0.)).unwrap();
        assert!(echo.re.hypot(echo.im) < 0.03, "{echo:?}");
        assert!(port.maximum_gain() < 1.);
    }
}

#[test]
fn distant_tracks_have_the_loop_of_a_single_track() {
    let (plane, track) = (bar(0., 60., 0.035), bar(0.235, 0.35, 0.035));
    let highest = Frequency::from_base(5e6);
    let single = SeriesLoop::new(track, &[plane], copper(), highest).unwrap();
    let gap = Length::from_base(20e-3);
    let pair = CoupledSeries::new(track, gap, &[plane], copper(), highest).unwrap();
    let single = single.at(highest).unwrap();
    for mode in [&pair.even, &pair.odd] {
        let mode = mode.at(highest).unwrap();
        let [found, exact] = [mode, single].map(|p| p.inductance.into_base());
        assert!(relative(found, exact) < 5e-3, "{found} {exact}");
        let [found, exact] = [mode, single].map(|p| p.resistance.into_base());
        assert!(relative(found, exact) < 0.02, "{found} {exact}");
    }
}

#[test]
fn crosstalk_never_exceeds_the_edge() {
    let (plane, track) = (bar(0., 10., 0.035), bar(0.235, 0.35, 0.035));
    let er = Dimensionless::from_base(4.3);
    let pair = CoupledShunt::microstrip(track, Length::from_base(1e-6), plane, er).unwrap();
    let far = |length| {
        let length = Length::from_base(length);
        let edge = Time::from_base(50e-12);
        pair.far_end_crosstalk(length, edge).unwrap().into_base()
    };
    assert_eq!(far(100.), -0.5);
    assert!(relative(far(2e-3), 2. * far(1e-3)) < 1e-12);
    let [even, odd] = [pair.even, pair.odd].map(|m| m.characteristic_impedance().into_base());
    // Divider of each mode with the matched source.
    let source = (even * odd).sqrt();
    let exact = even / (even + source) - odd / (odd + source);
    assert!(relative(pair.near_end_crosstalk().into_base(), exact) < 1e-12);
}

fn bar(bottom_mm: f64, width_mm: f64, thick_mm: f64) -> Bar {
    Bar {
        bottom: Length::from_base(bottom_mm * 1e-3),
        width: Length::from_base(width_mm * 1e-3),
        thickness: Length::from_base(thick_mm * 1e-3),
    }
}

#[test]
fn wide_spacing_converges_to_isolated_shunt_section() {
    let plane = bar(0., 10., 0.035);
    let track = bar(0.235, 0.35, 0.035);
    let er = Dimensionless::from_base(4.3);
    let single = ShuntSection::microstrip(track, plane, er).unwrap();
    let coupled = CoupledShunt::microstrip(track, Length::from_base(10e-3), plane, er).unwrap();

    let z0 = single.characteristic_impedance().into_base();
    let ze = coupled.even.characteristic_impedance().into_base();
    let zo = coupled.odd.characteristic_impedance().into_base();
    assert!(((ze - z0) / z0).abs() < 2e-3, "ze={ze} z0={z0}");
    assert!(((zo - z0) / z0).abs() < 2e-3, "zo={zo} z0={z0}");
    assert!(coupled.near_end_crosstalk().into_base().abs() < 2e-3);
}

#[test]
fn stripline_satisfies_tem_coupling_and_zero_fext() {
    let lower = bar(0., 10., 0.035);
    let track = bar(0.235, 0.2, 0.035);
    let upper = bar(0.470, 10., 0.035);
    let er = Dimensionless::from_base(4.0);
    let coupled =
        CoupledShunt::stripline(track, Length::from_base(0.2e-3), lower, upper, er).unwrap();

    let kc = coupled.capacitive_coupling().into_base();
    let kl = coupled.inductive_coupling().into_base();
    assert!(kc > 0.05 && kc < 0.8, "kc={kc}");
    assert!((kc - kl).abs() < 1e-12, "TEM invariant: kc={kc} kl={kl}");
    let fext = coupled
        .far_end_crosstalk(Length::from_base(0.05), Time::from_base(100e-12))
        .unwrap()
        .into_base();
    assert!(fext.abs() < 1e-12, "expected zero FEXT, got {fext}");
}

#[test]
fn microstrip_ordering_negative_fext_and_monotonic_coupling() {
    let plane = bar(0., 10., 0.035);
    let track = bar(0.235, 0.35, 0.035);
    let er = Dimensionless::from_base(4.3);
    let single = ShuntSection::microstrip(track, plane, er).unwrap();
    let z0 = single.characteristic_impedance().into_base();

    let tight = CoupledShunt::microstrip(track, Length::from_base(0.15e-3), plane, er).unwrap();
    let loose = CoupledShunt::microstrip(track, Length::from_base(0.6e-3), plane, er).unwrap();

    let ze = tight.even.characteristic_impedance().into_base();
    let zo = tight.odd.characteristic_impedance().into_base();
    assert!(ze > z0 && z0 > zo, "expected {ze} > {z0} > {zo}");
    assert!((tight.differential_impedance().into_base() - 2. * zo).abs() < 1e-12);
    assert!((tight.common_impedance().into_base() - 0.5 * ze).abs() < 1e-12);

    let kc = tight.capacitive_coupling().into_base();
    let kl = tight.inductive_coupling().into_base();
    assert!(kl > kc, "microstrip requires kl={kl} > kc={kc}");

    let fext = tight
        .far_end_crosstalk(Length::from_base(0.05), Time::from_base(200e-12))
        .unwrap()
        .into_base();
    assert!(fext < 0., "microstrip FEXT must be negative, got {fext}");

    assert!(
        tight.near_end_crosstalk().into_base() > loose.near_end_crosstalk().into_base(),
        "coupling must grow as spacing shrinks"
    );
    assert!(
        tight
            .far_end_crosstalk(Length::from_base(0.05), Time::from_base(0.))
            .is_err(),
        "zero rise time must fail"
    );
}
