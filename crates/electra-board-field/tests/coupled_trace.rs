//! Tests for coupled even/odd-mode microstrip and stripline RLGC and crosstalk.
use electra_ac::{Dimensionless, Length, Time};
use electra_board_field::trace::{Bar, CoupledShunt, ShuntSection};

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
    use electra_board_field::trace::SeriesLoop;

    let plane = bar(0., 10., 0.035);
    let track = bar(0.235, 0.35, 0.035);
    let er = Dimensionless::from_base(4.3);
    let coupled = CoupledShunt::microstrip(track, Length::from_base(0.25e-3), plane, er).unwrap();
    let copper = Metal::annealed_copper(ThermodynamicTemperature::from_base(293.15)).unwrap();
    let series = SeriesLoop::new(track, &[plane], copper, Frequency::from_base(5e9)).unwrap();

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
