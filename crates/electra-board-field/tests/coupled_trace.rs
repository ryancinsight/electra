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

#[test]
fn end_to_end_si_pipeline_4p_touchstone_v2_vector_fit_and_eye() {
    use electra_ac::{
        ElectricalImpedance, Frequency, ThermodynamicTemperature,
        conductor::Metal,
        eye::{EyeSpec, analyze_rational_channel},
        touchstone::{DataFormat, FreqUnit, MatrixFormat, TouchstoneNP},
        vector_fit::{VectorFitOptions, fit_rational},
    };

    let plane = bar(0., 10., 0.035);
    let track = bar(0.235, 0.35, 0.035);
    let er = Dimensionless::from_base(4.3);
    let coupled = CoupledShunt::microstrip(track, Length::from_base(0.25e-3), plane, er).unwrap();
    let copper = Metal::annealed_copper(ThermodynamicTemperature::from_base(293.15)).unwrap();
    let spacing = Length::from_base(0.25e-3);
    let series =
        CoupledSeries::new(track, spacing, &[plane], copper, Frequency::from_base(5e9)).unwrap();

    let freqs: Vec<Frequency> = (0..60)
        .map(|i| Frequency::from_base(10e6 * 10_f64.powf(2.5 * (i as f64) / 59.)))
        .collect();
    let z0 = ElectricalImpedance::from_base(50.);
    let s4p = coupled
        .to_lossy_touchstone_4p(
            &series,
            Dimensionless::from_base(0.02),
            Length::from_base(0.03),
            &freqs,
            z0,
        )
        .unwrap();
    assert!(s4p.is_passive(1e-9), "4-port coupled trace must be passive");
    assert!(s4p.max_reciprocity_error() < 1e-14);

    // Round-trip through Touchstone v2.0 Lower triangular format.
    let mut buf = Vec::new();
    s4p.write_v2(FreqUnit::GHz, DataFormat::Ri, MatrixFormat::Lower, &mut buf)
        .unwrap();
    let reparsed = TouchstoneNP::parse(std::str::from_utf8(&buf).unwrap(), 0).unwrap();
    assert_eq!(reparsed.ports, 4);
    assert_eq!(reparsed.points.len(), freqs.len());

    // Fit rational macromodel to thru transmission S21 and verify open statistical eye.
    let s21_samples: Vec<_> = reparsed
        .points
        .iter()
        .map(|(f, mat)| (*f, mat[4]))
        .collect();
    let fit = fit_rational(
        &s21_samples,
        VectorFitOptions {
            order: 6,
            iterations: 8,
            relax: true,
            enforce_stability: true,
            fit_constant: true,
            fit_proportional: false,
        },
    )
    .unwrap();
    assert!(fit.is_stable());
    let eye = analyze_rational_channel(
        &fit,
        &EyeSpec {
            bit_rate: Frequency::from_base(1e9),
            swing: electra_ac::ElectricPotential::from_base(1.0),
            rms_noise: electra_ac::ElectricPotential::from_base(0.01),
            target_ber: Dimensionless::from_base(1e-6),
            samples_per_ui: 24,
            pre_cursors: 2,
            post_cursors: 6,
        },
    )
    .unwrap();
    assert!(eye.main_cursor.into_base() > 0.3, "{eye:?}");
    assert!(eye.statistical_height.into_base() > 0.1, "{eye:?}");
}

/// The magnetic field couples about as much as the electric one, so the inductance of each mode
/// has to reach the ports. With little loss they meet the lines without any.
#[test]
fn the_four_port_with_losses_keeps_the_coupling_of_both_fields() {
    let (plane, track) = (bar(0., 10., 0.035), bar(0.235, 0.35, 0.035));
    let gap = Length::from_base(0.25e-3);
    let unity = Dimensionless::from_base(4.3);
    let highest = Frequency::from_base(2e9);
    let pair = CoupledShunt::microstrip(track, gap, plane, unity).unwrap();
    let series = CoupledSeries::new(track, gap, &[plane], copper(), highest).unwrap();
    let (length, reference) = (
        Length::from_base(0.03),
        electra_ac::ElectricalImpedance::from_base(50.),
    );
    let points = [0.5e9, 1e9, 2e9].map(Frequency::from_base);
    let ideal = pair.to_touchstone_4p(length, &points, reference).unwrap();
    let lossy = pair
        .to_lossy_touchstone_4p(
            &series,
            Dimensionless::default(),
            length,
            &points,
            reference,
        )
        .unwrap();
    for ((_, ideal), (_, lossy)) in ideal.points.iter().zip(&lossy.points) {
        // To the near end and to the far end of the other track.
        for port in [8, 12] {
            let error = (lossy[port] - ideal[port]).norm() / ideal[port].norm();
            assert!(error < 0.04, "{port} {} {}", ideal[port], lossy[port]);
        }
    }
}

#[test]
fn coupled_trace_4p_mixed_mode_cascade_deembed_and_renorm() {
    use electra_ac::{ElectricalImpedance, Frequency};
    let plane = bar(0., 10., 0.035);
    let track = bar(0.235, 0.35, 0.035);
    let gap = Length::from_base(0.25e-3);
    let er = Dimensionless::from_base(4.3);
    let pair = CoupledShunt::microstrip(track, gap, plane, er).unwrap();
    let series =
        CoupledSeries::new(track, gap, &[plane], copper(), Frequency::from_base(5e9)).unwrap();
    let freqs: Vec<Frequency> = (1..=8)
        .map(|k| Frequency::from_base(500e6 * f64::from(k)))
        .collect();
    let z0 = ElectricalImpedance::from_base(50.);

    let s4_half = pair
        .to_lossy_touchstone_4p(
            &series,
            Dimensionless::from_base(0.02),
            Length::from_base(0.015),
            &freqs,
            z0,
        )
        .unwrap();
    let s4_full = pair
        .to_lossy_touchstone_4p(
            &series,
            Dimensionless::from_base(0.02),
            Length::from_base(0.030),
            &freqs,
            z0,
        )
        .unwrap();

    let mm_half = s4_half.to_mixed_mode((0, 2), (1, 3)).unwrap();
    let mm_full = s4_full.to_mixed_mode((0, 2), (1, 3)).unwrap();
    for pt in &mm_full.points {
        assert!(pt.scd[1][0].norm() < 1e-12, "SCD21={}", pt.scd[1][0]);
        assert!(pt.sdc[1][0].norm() < 1e-12, "SDC21={}", pt.sdc[1][0]);
    }
    let il = mm_full.differential_insertion_loss_db();
    assert!(il.iter().all(|(_, db)| *db > 0.));

    let diff_half = mm_half.to_differential_2p();
    let diff_full = mm_full.to_differential_2p();
    let cascaded = diff_half.cascade(&diff_half).unwrap();
    for ((_, got), (_, want)) in cascaded.points.iter().zip(&diff_full.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-11);
            }
        }
    }
    let recovered = diff_full.deembed_left(&diff_half).unwrap();
    for ((_, got), (_, want)) in recovered.points.iter().zip(&diff_half.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-10);
            }
        }
    }
    let z85 = ElectricalImpedance::from_base(85.);
    let renorm = diff_full.renormalize(z85).unwrap();
    assert!(renorm.is_passive(1e-9));
    let round_trip = renorm.renormalize(diff_full.reference).unwrap();
    for ((_, got), (_, want)) in round_trip.points.iter().zip(&diff_full.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-12);
            }
        }
    }
}
