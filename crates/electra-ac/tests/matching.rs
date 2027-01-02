//! Validation tests for impedance matching synthesis, Bode–Fano bounds,
//! cable co-matching, Touchstone round-trip, and adaptive banks (#569).

use electra_ac::interconnect::{CoaxSection, Line};
use electra_ac::matching::{
    ComponentQuality, ElectricalAbcd, LPlacement, MatchError, bode_fano_parallel_rc,
    bode_fano_series_rlc, line_transformed_impedance, synthesize_l_all, synthesize_l_highpass,
    synthesize_l_lowpass, synthesize_l_placement, synthesize_multi_section_lowpass,
    synthesize_pi_highpass, synthesize_pi_lowpass, synthesize_series_inductor,
    synthesize_shunt_inductor, synthesize_t_highpass, synthesize_t_lowpass, synthesize_transformer,
    varactor_l_bank,
};
use electra_ac::touchstone::{DataFormat, FreqUnit, Touchstone2P};
use electra_ac::{
    Capacitance, Complex64, Decibel, Dimensionless, ElectricalImpedance, Frequency, Inductance,
    Length, MagneticPermeability, Permittivity,
};
use std::f64::consts::PI;

#[test]
fn l_section_achieves_exact_conjugate_match_across_all_four_smith_quadrants() {
    let f0 = Frequency::from_base(5.0e6);
    let lossless = ComponentQuality::lossless();

    // Test all four Smith-chart quadrants + complex source impedance.
    let cases = [
        (Complex64::new(50.0, 0.0), Complex64::new(20.0, 30.0)), // Q1: R_L < R_s, X_L > 0
        (Complex64::new(50.0, 0.0), Complex64::new(120.0, 60.0)), // Q2: R_L > R_s, X_L > 0
        (Complex64::new(50.0, 0.0), Complex64::new(120.0, -80.0)), // Q3: R_L > R_s, X_L < 0
        (Complex64::new(50.0, 0.0), Complex64::new(15.0, -45.0)), // Q4: R_L < R_s, X_L < 0
        (Complex64::new(50.0, 15.0), Complex64::new(35.0, -90.0)), // Complex source & piezo load
    ];

    for (z_s, z_l) in cases {
        let sols = synthesize_l_all(z_s, z_l, f0, lossless).unwrap();
        assert!(
            !sols.is_empty(),
            "expected at least one L-section for {z_s:?} -> {z_l:?}"
        );
        for (_, net) in sols.iter() {
            let pt = net.evaluate(f0, z_s, z_l);
            assert!(
                pt.reflection.norm() < 1e-12,
                "L-section |S11| = {:.3e} for {z_s:?} -> {z_l:?}",
                pt.reflection.norm()
            );
            assert!(
                (pt.transducer_power_gain.into_base() - 1.0).abs() < 1e-12,
                "L-section G_T = {:.12}",
                pt.transducer_power_gain.into_base()
            );
        }
    }

    // Pure LowPass and HighPass synthesis on real step-up / step-down loads.
    let lp = synthesize_l_lowpass(
        Complex64::new(50.0, 0.0),
        Complex64::new(200.0, 0.0),
        f0,
        lossless,
    )
    .unwrap();
    assert!(
        lp.evaluate(f0, Complex64::new(50.0, 0.0), Complex64::new(200.0, 0.0))
            .reflection
            .norm()
            < 1e-12
    );

    let hp = synthesize_l_highpass(
        Complex64::new(50.0, 0.0),
        Complex64::new(200.0, 0.0),
        f0,
        lossless,
    )
    .unwrap();
    assert!(
        hp.evaluate(f0, Complex64::new(50.0, 0.0), Complex64::new(200.0, 0.0))
            .reflection
            .norm()
            < 1e-12
    );

    // Verify typed ForbiddenRegion error on both Smith-chart forbidden circles:
    // R_Lp = 10 < R_s = 50 forbids ShuntLoad; R_sp = 50 < R_L = 200 forbids ShuntSource.
    assert_eq!(
        synthesize_l_placement(
            Complex64::new(50.0, 0.0),
            Complex64::new(10.0, 0.0),
            f0,
            LPlacement::ShuntLoad,
            lossless,
        )
        .unwrap_err(),
        MatchError::ForbiddenRegion
    );
    assert_eq!(
        synthesize_l_placement(
            Complex64::new(50.0, 0.0),
            Complex64::new(200.0, 0.0),
            f0,
            LPlacement::ShuntSource,
            lossless,
        )
        .unwrap_err(),
        MatchError::ForbiddenRegion
    );
}

#[test]
fn pi_and_t_sections_match_exactly_and_enforce_minimum_q() {
    let f0 = Frequency::from_base(3.5e6);
    let z_s = Complex64::new(50.0, 0.0);
    let z_l = Complex64::new(180.0, -70.0);
    let q = Dimensionless::from_base(5.0);
    let lossless = ComponentQuality::lossless();

    let pi_lp = synthesize_pi_lowpass(z_s, z_l, f0, q, lossless).unwrap();
    let pi_hp = synthesize_pi_highpass(z_s, z_l, f0, q, lossless).unwrap();
    let t_lp = synthesize_t_lowpass(z_s, z_l, f0, q, lossless).unwrap();
    let t_hp = synthesize_t_highpass(z_s, z_l, f0, q, lossless).unwrap();

    for (name, pt) in [
        ("Pi-LP", pi_lp.evaluate(f0, z_s, z_l)),
        ("Pi-HP", pi_hp.evaluate(f0, z_s, z_l)),
        ("T-LP", t_lp.evaluate(f0, z_s, z_l)),
        ("T-HP", t_hp.evaluate(f0, z_s, z_l)),
    ] {
        assert!(
            pt.reflection.norm() < 1e-12,
            "{name} |S11| = {:.3e}",
            pt.reflection.norm()
        );
        assert!(
            (pt.transducer_power_gain.into_base() - 1.0).abs() < 1e-12,
            "{name} G_T = {:.12}",
            pt.transducer_power_gain.into_base()
        );
    }

    // Q below minimum must return InsufficientQ.
    let err =
        synthesize_t_lowpass(z_s, z_l, f0, Dimensionless::from_base(1.0), lossless).unwrap_err();
    assert!(matches!(err, MatchError::InsufficientQ { .. }));

    // Finite component loss produces passive G_T < 1.
    let lossy = ComponentQuality::new(60.0, 200.0).unwrap();
    let pi_lossy = synthesize_pi_lowpass(z_s, z_l, f0, q, lossy).unwrap();
    let pt_lossy = pi_lossy.evaluate(f0, z_s, z_l);
    let gt = pt_lossy.transducer_power_gain.into_base();
    assert!(
        gt > 0.7 && gt < 0.99,
        "expected realistic lossy G_T, got {gt:.4}"
    );
}

#[test]
fn reactive_tuning_inductors_and_transformer_match_exactly() {
    let f0 = Frequency::from_base(2.5e6);
    let c0 = Capacitance::from_base(1.2e-9);
    let w0 = 2.0 * PI * f0.into_base();
    let lossless = ComponentQuality::lossless();

    // Series inductor cancels -j / (w0 C0) exactly.
    let ser = synthesize_series_inductor(c0, f0, lossless).unwrap();
    let z_cap = Complex64::new(50.0, -1.0 / (w0 * c0.into_base()));
    let z_in_ser = ser.input_impedance(f0, z_cap);
    assert!((z_in_ser - Complex64::new(50.0, 0.0)).norm() < 1e-11);

    // Shunt inductor cancels +j w0 C0 in parallel with 50 ohm.
    let sh = synthesize_shunt_inductor(c0, f0, lossless).unwrap();
    let y_cap = Complex64::new(1.0 / 50.0, w0 * c0.into_base());
    let z_par = Complex64::new(1.0, 0.0) / y_cap;
    let z_in_sh = sh.input_impedance(f0, z_par);
    assert!((z_in_sh - Complex64::new(50.0, 0.0)).norm() < 1e-11);

    // Transformer + series reactance cancels complex load and transforms resistance.
    let z_load = Complex64::new(12.5, -85.0);
    let xfmr =
        synthesize_transformer(ElectricalImpedance::from_base(50.0), z_load, f0, lossless).unwrap();
    let pt = xfmr.evaluate(f0, Complex64::new(50.0, 0.0), z_load);
    assert!(pt.reflection.norm() < 1e-12);
}

#[test]
fn multi_section_broadband_ladder_beats_single_l_section_bandwidth() {
    let f0 = Frequency::from_base(5.0e6);
    let rs = ElectricalImpedance::from_base(50.0);
    let rl = ElectricalImpedance::from_base(500.0);
    let zs = Complex64::new(50.0, 0.0);
    let zl = Complex64::new(500.0, 0.0);
    let lossless = ComponentQuality::lossless();

    let single = synthesize_l_lowpass(zs, zl, f0, lossless).unwrap();
    let triple = synthesize_multi_section_lowpass::<3, 6>(rs, rl, f0, lossless).unwrap();

    // Both match exactly at f0.
    assert!(single.evaluate(f0, zs, zl).reflection.norm() < 1e-12);
    assert!(triple.evaluate(f0, zs, zl).reflection.norm() < 1e-12);

    // Count frequency points in [2.5 MHz, 7.5 MHz] with return loss >= 10 dB.
    let mut single_pass = 0usize;
    let mut triple_pass = 0usize;
    for i in 0..=200 {
        let f = Frequency::from_base(2.5e6 + 5.0e6 * (i as f64 / 200.0));
        if single.evaluate(f, zs, zl).return_loss.in_unit::<Decibel>() >= 10.0 {
            single_pass += 1;
        }
        if triple.evaluate(f, zs, zl).return_loss.in_unit::<Decibel>() >= 10.0 {
            triple_pass += 1;
        }
    }
    assert!(
        triple_pass > single_pass * 2,
        "3-section broadband passband ({triple_pass} pts) should far exceed 1-section ({single_pass} pts)"
    );
}

#[test]
fn bode_fano_bounds_match_closed_form_integrals() {
    // Parallel RC: integral = pi / (R C).
    let r = ElectricalImpedance::from_base(100.0);
    let c = Capacitance::from_base(1.0e-9);
    let bw = Frequency::from_base(2.0e6);
    let bf_rc = bode_fano_parallel_rc(r, c, bw).unwrap();
    let expected_int = PI / (100.0 * 1.0e-9);
    assert!((bf_rc.integral_limit_rad_per_s - expected_int).abs() / expected_int < 1e-14);
    let expected_gamma = (-expected_int / (2.0 * PI * 2.0e6)).exp();
    assert!((bf_rc.min_reflection.into_base() - expected_gamma).abs() < 1e-14);
    // max_bandwidth at max_return_loss must recover bw exactly.
    let recovered_bw = bf_rc.max_bandwidth(bf_rc.max_return_loss).unwrap();
    assert!((recovered_bw.into_base() - bw.into_base()).abs() / bw.into_base() < 1e-13);

    // Series RLC: integral = pi R / L.
    let l = Inductance::from_base(5.0e-6);
    let bf_rlc = bode_fano_series_rlc(r, l, bw).unwrap();
    let expected_rlc = PI * 100.0 / 5.0e-6;
    assert!((bf_rlc.integral_limit_rad_per_s - expected_rlc).abs() / expected_rlc < 1e-14);
}

#[test]
fn abcd_s_parameter_and_touchstone_round_trip() {
    let f0 = Frequency::from_base(4.0e6);
    let r0 = ElectricalImpedance::from_base(50.0);
    let net = synthesize_pi_lowpass(
        Complex64::new(50.0, 0.0),
        Complex64::new(150.0, -60.0),
        f0,
        Dimensionless::from_base(4.0),
        ComponentQuality::lossless(),
    )
    .unwrap();

    // ABCD -> S -> ABCD round-trip.
    let abcd = net.abcd(f0);
    assert!((abcd.determinant() - Complex64::new(1.0, 0.0)).norm() < 1e-13);
    let s = abcd.to_s_parameters(r0, r0);
    let recovered = ElectricalAbcd::from_s_parameters(s, r0, r0).unwrap();
    assert!((recovered.a - abcd.a).norm() < 1e-12);
    assert!((recovered.b - abcd.b).norm() < 1e-11);
    assert!((recovered.c - abcd.c).norm() < 1e-13);
    assert!((recovered.d - abcd.d).norm() < 1e-12);

    // Touchstone2P export -> passivity check -> write -> parse round-trip.
    let freqs = [
        Frequency::from_base(2.0e6),
        Frequency::from_base(4.0e6),
        Frequency::from_base(6.0e6),
    ];
    let ts = net.to_touchstone(&freqs, r0).unwrap();
    assert!(ts.is_passive(1e-12));
    let mut bytes = Vec::new();
    ts.write(FreqUnit::MHz, DataFormat::Ri, &mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let parsed = Touchstone2P::parse(&text).unwrap();
    assert_eq!(parsed.points.len(), 3);
    for (orig, reparsed) in ts.points.iter().zip(&parsed.points) {
        assert!((orig.0.into_base() - reparsed.0.into_base()).abs() < 1.0);
        for r in 0..2 {
            for c in 0..2 {
                assert!((orig.1[r][c] - reparsed.1[r][c]).norm() < 1e-6);
            }
        }
    }
}

#[test]
fn cable_plus_transducer_co_matching_and_adaptive_varactor_bank() {
    let f0 = Frequency::from_base(3.0e6);
    // 50-ohm micro-coax line, 1.5 m long.
    let eps = Permittivity::from_base(2.3 * 8.854_187_817e-12);
    let mu = MagneticPermeability::from_base(4.0 * PI * 1e-7);
    let section = CoaxSection::new(
        Length::from_base(0.25e-3),
        Length::from_base(0.88e-3),
        eps,
        mu,
    )
    .unwrap();
    let line = Line::from_section(section, Length::from_base(1.5)).unwrap();

    // Capacitive ultrasound element impedance at 3 MHz.
    let z_probe = Complex64::new(35.0, -95.0);
    let z_cable_in = line_transformed_impedance(&line, f0, z_probe).unwrap();
    assert!(z_cable_in.re > 0.0 && z_cable_in.re.is_finite());

    // Co-match the cable-transformed impedance to 50 ohm.
    let sols = synthesize_l_all(
        Complex64::new(50.0, 0.0),
        z_cable_in,
        f0,
        ComponentQuality::lossless(),
    )
    .unwrap();
    let (_, best_net) = sols.iter().next().unwrap();
    let pt = best_net.evaluate(f0, Complex64::new(50.0, 0.0), z_cable_in);
    assert!(pt.reflection.norm() < 1e-12);

    // Adaptive varactor bank for shifting acoustic load corners.
    let z_nom = Complex64::new(150.0, 0.0);
    let nom = synthesize_l_lowpass(
        Complex64::new(50.0, 0.0),
        z_nom,
        f0,
        ComponentQuality::lossless(),
    )
    .unwrap();
    let l_val = match nom.elements()[0] {
        electra_ac::matching::MatchElement::SeriesInductor { inductance, .. } => inductance,
        _ => panic!("expected series inductor"),
    };
    let c_val = match nom.elements()[1] {
        electra_ac::matching::MatchElement::ShuntCapacitor { capacitance, .. } => capacitance,
        _ => panic!("expected shunt capacitor"),
    };

    let bank = varactor_l_bank::<16>(
        l_val,
        Capacitance::from_base(0.3 * c_val.into_base()),
        Capacitance::from_base(2.5 * c_val.into_base()),
        f0,
        ComponentQuality::lossless(),
    )
    .unwrap();

    // Shifted capacitive load corner: adaptive selection beats fixed nominal state.
    let z_shifted = Complex64::new(150.0, -90.0);
    let fixed_gamma = nom
        .evaluate(f0, Complex64::new(50.0, 0.0), z_shifted)
        .reflection
        .norm();
    let sel = bank
        .select_best(f0, Complex64::new(50.0, 0.0), z_shifted)
        .unwrap();
    assert!(
        sel.worst_reflection.into_base() < fixed_gamma * 0.65,
        "adaptive bank ({:.3}) should beat fixed match ({:.3})",
        sel.worst_reflection.into_base(),
        fixed_gamma
    );

    // Robust minimax selection across 3 load corners.
    let corners = [
        (f0, Complex64::new(50.0, 0.0), Complex64::new(130.0, -30.0)),
        (f0, Complex64::new(50.0, 0.0), Complex64::new(150.0, -60.0)),
        (f0, Complex64::new(50.0, 0.0), Complex64::new(170.0, -90.0)),
    ];
    let robust = bank.select_robust(&corners).unwrap();
    assert!(robust.worst_return_loss.in_unit::<Decibel>() > 10.0);
    assert_eq!(bank.select_robust(&[]).unwrap_err(), MatchError::EmptyBank);
}

use electra_ac::matching::{
    AdaptiveBank, LowPass, MatchElement, MatchingNetwork, SeriesInductor,
    control::{Action, Controller, Corner, Limits, Policy},
};
use electra_ac::{ElectricCurrent, ElectricPotential, Power, Time};

fn corner(x: f64) -> Corner {
    Corner {
        frequency: Frequency::from_base(1e6),
        source: ElectricalImpedance::from_base(Complex64::new(50., 0.)),
        load: ElectricalImpedance::from_base(Complex64::new(25., x)),
        source_rms: ElectricPotential::from_base(10.),
    }
}
fn limits() -> Limits {
    Limits {
        reflection: Dimensionless::from_base(0.4),
        input_current: ElectricCurrent::from_base(0.2),
        load_voltage: ElectricPotential::from_base(100.),
        network_loss: Power::from_base(0.3),
        delivered_floor: Power::from_base(0.1),
    }
}
fn coil(x: f64, q: f64) -> MatchingNetwork<SeriesInductor, LowPass, 1> {
    MatchingNetwork::new([MatchElement::SeriesInductor {
        inductance: Inductance::from_base(x / (2. * PI * 1e6)),
        quality: Some(Dimensionless::from_base(q)),
        ref_freq: Frequency::from_base(1e6),
    }])
}

#[test]
fn invalid_readings_never_win_and_perfect_match_remains_distinct() {
    let bank = AdaptiveBank::new([coil(250., 10.)]).unwrap();
    let c = corner(-250.);
    let (f, s, l) = (c.frequency, c.source.into_base(), c.load.into_base());
    let perfect = bank.select_best(f, s, l).unwrap();
    assert!(perfect.worst_return_loss.in_unit::<Decibel>().is_infinite());
    let nan = Complex64::new(f64::NAN, 0.);
    assert!(
        bank.states()[0]
            .evaluate(f, s, nan)
            .return_loss
            .in_unit::<Decibel>()
            .is_nan()
    );
    assert_eq!(
        bank.select_best(f, s, nan).unwrap_err(),
        MatchError::InvalidImpedance
    );
    for i in 0..3 {
        let mut corners = [(f, s, l); 3];
        corners[i].2 = nan;
        assert_eq!(
            bank.select_robust(&corners).unwrap_err(),
            MatchError::InvalidImpedance
        );
    }
    for invalid in [coil(f64::NAN, 10.), coil(-1., 1.), coil(1., 0.)] {
        assert!(AdaptiveBank::new([invalid, coil(250., 10.)]).is_err());
    }
    // Positive finite parts can still overflow at the requested frequency.
    let invalid = coil(250., f64::from_bits(1));
    assert!(
        AdaptiveBank::new([invalid])
            .unwrap()
            .select_best(f, s, l)
            .is_err()
    );
    assert_eq!(
        AdaptiveBank::new([invalid, coil(250., 10.)])
            .unwrap()
            .select_best(f, s, l)
            .unwrap()
            .state_index,
        1
    );
    assert!(bank.select_best(Frequency::from_base(0.), s, l).is_err());
}

#[test]
fn conjugate_match_is_scale_invariant_and_log_bounds_survive_underflow() {
    let f = Frequency::from_base(1e6);
    for scale in [1e-18, 1e-6, 1., 1e6, 1e18] {
        for (a, b) in [(100., 50.), (50., 100.)] {
            let s = Complex64::new(a * scale, 0.);
            let l = Complex64::new(b * scale, 0.);
            let net = synthesize_l_lowpass(s, l, f, ComponentQuality::lossless()).unwrap();
            assert!(net.evaluate(f, s, l).reflection.norm() < 1e-12);
            for (_, n) in synthesize_l_all(s, l, f, ComponentQuality::lossless())
                .unwrap()
                .iter()
            {
                assert!(n.evaluate(f, s, l).reflection.norm() < 1e-12);
            }
        }
    }
    let r = ElectricalImpedance::from_base(50.);
    let bw = Frequency::from_base(1e4);
    for bound in [
        bode_fano_parallel_rc(r, Capacitance::from_base(1e-9), bw).unwrap(),
        bode_fano_series_rlc(r, Inductance::from_base(2.5e-6), bw).unwrap(),
    ] {
        assert_eq!(bound.min_reflection.into_base(), 0.);
        assert!((bound.max_return_loss.in_unit::<Decibel>() - 20000. / 10f64.ln()).abs() < 1e-9);
        assert!(
            (bound
                .max_bandwidth(bound.max_return_loss)
                .unwrap()
                .into_base()
                - 1e4)
                .abs()
                < 1e-9
        );
    }
}

#[test]
fn robust_load_power_rejects_dissipative_match_and_obeys_each_limit() {
    let b = AdaptiveBank::new([coil(250., 10.), coil(250., 100.)]).unwrap();
    let c = corner(-250.);
    let p = b.optimize(&[c], limits()).unwrap().unwrap();
    assert_eq!(p.state, 1);
    assert!((p.delivered.into_base() - 25. * (10f64 / 77.5).powi(2)).abs() < 1e-13);
    assert!((p.dissipation.into_base() - 2.5 * (10f64 / 77.5).powi(2)).abs() < 1e-13);
    let l = Limits {
        reflection: Dimensionless::from_base(0.01),
        ..limits()
    };
    assert_eq!(b.optimize(&[c], l).unwrap().unwrap().state, 0);
    for constraint in [
        Limits {
            network_loss: Power::from_base(0.03),
            ..limits()
        },
        Limits {
            input_current: ElectricCurrent::from_base(0.09),
            ..limits()
        },
        Limits {
            load_voltage: ElectricPotential::from_base(20.),
            ..limits()
        },
        Limits {
            delivered_floor: Power::from_base(0.45),
            ..limits()
        },
    ] {
        assert_eq!(b.optimize(&[c], constraint).unwrap(), None);
    }
    assert!(b.optimize(&[c, corner(f64::NAN)], limits()).is_err());
    assert_eq!(b.optimize(&[c, corner(-100.)], limits()).unwrap(), None);
}

#[test]
fn controller_blocks_dropouts_stale_samples_and_unsafe_dwell() {
    let b = AdaptiveBank::new([coil(250., 100.), coil(100., 100.)]).unwrap();
    let t = Time::from_base;
    let policy = Policy {
        dwell: t(5.),
        blanking: t(2.),
        max_age: t(1.),
        hysteresis: Power::from_base(0.02),
    };
    let mut ctl = Controller::new(&b, limits(), policy).unwrap();
    let first = [corner(-250.)];
    let second = [corner(-100.)];
    assert_eq!(
        ctl.update(t(0.), Some((t(0.), &first))).unwrap(),
        Action::Switch(0)
    );
    assert_eq!(
        ctl.update(t(1.), Some((t(1.), &first))).unwrap(),
        Action::Inhibit
    );
    assert!(matches!(
        ctl.update(t(2.), Some((t(2.), &first))).unwrap(),
        Action::Drive(_)
    ));
    assert_eq!(
        ctl.update(t(3.), Some((t(3.), &second))).unwrap(),
        Action::Inhibit
    );
    assert_eq!(
        ctl.update(t(5.), Some((t(5.), &second))).unwrap(),
        Action::Switch(1)
    );
    assert_eq!(
        ctl.update(t(7.), Some((t(6.), &second))).unwrap(),
        Action::Inhibit
    );
    assert_eq!(ctl.update(t(8.), None).unwrap(), Action::Inhibit);
    assert_eq!(
        ctl.update(t(9.), Some((t(7.), &second))).unwrap(),
        Action::Inhibit
    );
    assert!(ctl.update(t(8.), Some((t(8.), &second))).is_err());
    assert!(
        ctl.update(t(10.), Some((t(10.), &[corner(f64::NAN)])))
            .is_err()
    );
}

#[test]
fn correlated_coil_variation_improves_yield_with_factory_trim() {
    let corners = [corner(-250.), corner(-251.)];
    let samples = [0.95, 1., 1.05].into_iter().map(|factor| {
        let b = AdaptiveBank::new([coil(250. * factor, 100.), coil(265. * factor, 100.)]).unwrap();
        (b, &corners[..])
    });
    let report = AdaptiveBank::manufacturing_yield(
        samples,
        Limits {
            reflection: Dimensionless::from_base(0.31),
            ..limits()
        },
    )
    .unwrap();
    assert_eq!(report.total, 3);
    assert_eq!(report.fixed, [1, 1]);
    assert_eq!(report.calibrated, 2);
}

#[test]
fn power_hysteresis_prevents_unnecessary_switching() {
    let b = AdaptiveBank::new([coil(250., 100.), coil(260., 100.)]).unwrap();
    let t = Time::from_base;
    let policy = Policy {
        dwell: t(0.),
        blanking: t(0.),
        max_age: t(1.),
        hysteresis: Power::from_base(0.01),
    };
    let mut ctl = Controller::new(&b, limits(), policy).unwrap();
    assert_eq!(
        ctl.update(t(0.), Some((t(0.), &[corner(-250.)]))).unwrap(),
        Action::Switch(0)
    );
    let shifted = [corner(-260.)];
    assert_eq!(b.optimize(&shifted, limits()).unwrap().unwrap().state, 1);
    let Action::Drive(active) = ctl.update(t(1.), Some((t(1.), &shifted))).unwrap() else {
        panic!("expected hold")
    };
    assert_eq!(active.state, 0);
}
