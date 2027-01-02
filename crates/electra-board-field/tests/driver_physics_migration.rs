//! Differential parity tests for physics slices migrated from `kwavers-driver`.
use aequitas::systems::si::levels::Decibel;
use aequitas::systems::si::quantities::{Area, ElectricCharge};
use aequitas::systems::si::{
    quantities::{CurrentDensity, Energy},
    units::{ElectronVolt, Millimeter},
};
use electra_ac::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, Length, TemperatureDifference, ThermodynamicTemperature, Time,
    conductor::ANNEALED_COPPER_RESISTIVITY,
};
use electra_board::{
    board::{Board, LayerId, NetClassKind, Track},
    geom::{GridSpec, Nm, Point},
};
use electra_board_field::ampacity::CopperWeight;
use electra_board_field::{
    ampacity, dielectric, pdn_budget, si_emi,
    trace::{Bar, ShuntSection},
};

#[test]
fn ampacity_skin_electromigration_and_via_mechanics_match_driver_formulas() {
    // 1 A, 10 C rise, 1 oz external copper -> ~0.299 mm.
    let w_ext = ampacity::ipc2221_min_width(
        ElectricCurrent::from_base(1.),
        TemperatureDifference::from_base(10.),
        CopperWeight::from_oz_per_ft2(1.),
        false,
    );
    let w_int = ampacity::ipc2221_min_width(
        ElectricCurrent::from_base(1.),
        TemperatureDifference::from_base(10.),
        CopperWeight::from_oz_per_ft2(1.),
        true,
    );
    assert!(
        w_ext.in_unit::<Millimeter>() > 0.25 && w_ext.in_unit::<Millimeter>() < 0.35,
        "w_ext={}",
        w_ext.in_unit::<Millimeter>()
    );
    assert!(
        w_int > w_ext * 2.,
        "internal tracks must be substantially wider"
    );
    assert_eq!(
        ampacity::ipc2221_min_width(
            ElectricCurrent::from_base(0.),
            TemperatureDifference::from_base(10.),
            CopperWeight::from_oz_per_ft2(1.),
            false
        ),
        Length::default()
    );

    let spec = GridSpec::cover(Nm::from_mm(10.), Nm::from_mm(10.), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let n_thin = board.add_net("N_THIN", NetClassKind::Power);
    let n_ok = board.add_net("N_OK", NetClassKind::Power);
    board.tracks.push(Track {
        start: Point::new(Nm(0), Nm(0)),
        end: Point::new(Nm::from_mm(5.), Nm(0)),
        width: Nm::from_mm(0.15),
        layer: LayerId(0),
        net: n_thin,
    });
    board.tracks.push(Track {
        start: Point::new(Nm(0), Nm::from_mm(2.)),
        end: Point::new(Nm::from_mm(5.), Nm::from_mm(2.)),
        width: Nm::from_mm(1.0),
        layer: LayerId(0),
        net: n_ok,
    });
    let deficits = ampacity::ampacity_check(
        &board,
        |_| ElectricCurrent::from_base(1.),
        TemperatureDifference::from_base(10.),
        CopperWeight::from_oz_per_ft2(1.),
    );
    assert_eq!(deficits.len(), 1);
    assert_eq!(deficits[0].net, n_thin);
    assert!(deficits[0].actual.into_base() < deficits[0].required.into_base());

    // Skin depth of copper at 2 MHz is ~46.7 um (IACS 1.7241e-8).
    let d2m = ampacity::copper_skin_depth(Frequency::from_base(2e6)).into_base();
    assert!((d2m - 46.7e-6).abs() < 1e-6, "d2m={d2m}");
    let d100m = ampacity::copper_skin_depth(Frequency::from_base(100e6)).into_base();
    assert!(d100m < d2m / 7.);

    // AC resistance ratio limits.
    let low = ampacity::foil_ac_resistance_factor(
        Length::from_base(35e-6),
        Frequency::from_base(10.),
        ANNEALED_COPPER_RESISTIVITY,
    )
    .into_base();
    assert!((low - 1.).abs() < 1e-12);
    let high = ampacity::foil_ac_resistance_factor(
        Length::from_base(35e-6),
        Frequency::from_base(100e6),
        ANNEALED_COPPER_RESISTIVITY,
    )
    .into_base();
    assert!(high > 2.5, "high={high}");

    // Black's equation: halving J at fixed T with n=2 quadruples MTTF.
    let mttf = ampacity::black_mttf_relative(
        CurrentDensity::from_base(20e6),
        ThermodynamicTemperature::from_base(358.15),
        CurrentDensity::from_base(10e6),
        ThermodynamicTemperature::from_base(358.15),
        2.,
        Energy::from_unit::<ElectronVolt>(0.9),
    )
    .into_base();
    assert!((mttf - 4.).abs() < 1e-12);

    assert!(
        (ampacity::annular_ring(Length::from_base(0.6e-3), Length::from_base(0.3e-3)).into_base()
            - 0.15e-3)
            .abs()
            < 1e-12
    );
    assert!(
        (ampacity::pth_aspect_ratio(Length::from_base(1.6e-3), Length::from_base(0.2e-3))
            .into_base()
            - 8.)
            .abs()
            < 1e-12
    );
}

#[test]
fn dielectric_ipc2221_paschen_and_caf_match_driver_contracts() {
    let cases = [
        (15., 0.1e-3),
        (30., 0.1e-3),
        (50., 0.6e-3),
        (100., 0.6e-3),
        (150., 0.6e-3),
        (170., 1.25e-3),
        (250., 1.25e-3),
        (300., 1.25e-3),
        (500., 2.5e-3),
        (1000., 5.0e-3),
    ];
    for (v, want_m) in cases {
        let got = dielectric::ipc2221_min_spacing(ElectricPotential::from_base(v)).into_base();
        assert!(
            (got - want_m).abs() < 1e-12,
            "v={v} got={got} want={want_m}"
        );
    }

    let (vmin, pd_min) = dielectric::paschen_min_air();
    // Analytic minimum for A=15, B=365, gamma=0.01: pd* = e*ln(101)/15, V_min = 365*pd*.
    let want_pd = std::f64::consts::E * 101_f64.ln() / 15.;
    let want_vmin = 365. * want_pd;
    assert!(
        (vmin.into_base() - want_vmin).abs() < 1e-12,
        "vmin={vmin:?} want={want_vmin}"
    );
    assert!(
        (pd_min.into_base() - want_pd * 101325. / 76000.).abs() < 1e-12,
        "pd_min={pd_min:?} want={want_pd}"
    );
    assert!(!dielectric::air_breakdown_possible(
        ElectricPotential::from_base(150.)
    ));
    assert!(dielectric::air_breakdown_possible(
        ElectricPotential::from_base(400.)
    ));

    let caf = dielectric::caf_ttf_relative(
        Length::from_base(0.5e-3),
        ElectricPotential::from_base(100.),
        Length::from_base(1.0e-3),
        ElectricPotential::from_base(200.),
    )
    .into_base();
    assert!((caf - 2.).abs() < 1e-12);
}

#[test]
fn pdn_budget_resonance_holdup_and_cavity_modes() {
    let zt = pdn_budget::target_impedance(
        ElectricPotential::from_base(0.05),
        ElectricCurrent::from_base(2.),
    )
    .into_base();
    assert!((zt - 0.025).abs() < 1e-12);

    let c_hold = pdn_budget::holdup_capacitance(
        ElectricCurrent::from_base(1.5),
        Time::from_base(10e-6),
        ElectricPotential::from_base(0.5),
    )
    .into_base();
    assert!((c_hold - 30e-6).abs() < 1e-12);

    let srf = pdn_budget::self_resonant_frequency(
        Inductance::from_base(0.5e-9),
        Capacitance::from_base(100e-9),
    )
    .into_base();
    assert!((srf - 22.5079e6).abs() < 1e4, "srf={srf}");

    let far = pdn_budget::anti_resonance_frequency(
        Inductance::from_base(10e-9),
        Capacitance::from_base(100e-9),
    )
    .into_base();
    assert!((far - 5.0329e6).abs() < 1e3, "far={far}");

    let d_max = pdn_budget::max_decoupling_distance(
        Capacitance::from_base(100e-9),
        Frequency::from_base(10e6),
        Inductance::from_base(0.5e-9) / Length::from_unit::<Millimeter>(1.), // 0.5 nH/mm
        Inductance::from_base(0.5e-9),
    )
    .into_base();
    assert!(d_max > 0.003 && d_max < 0.006, "d_max={d_max}");

    let f10 = pdn_budget::plane_resonance(
        Length::from_base(0.1),
        Length::from_base(0.08),
        Dimensionless::from_base(4.3),
        1,
        0,
    )
    .into_base();
    assert!((f10 - 722.8e6).abs() < 1e6, "f10={f10}");
}

#[test]
fn si_and_emi_models_match_bem_and_closed_forms() {
    let w = Length::from_base(0.35e-3);
    let h = Length::from_base(0.20e-3);
    let er = Dimensionless::from_base(4.3);
    let z_hammerstad = si_emi::microstrip_impedance(w, h, er).into_base();

    let plane = Bar {
        bottom: Length::from_base(0.),
        width: Length::from_base(10e-3),
        thickness: Length::from_base(0.035e-3),
    };
    let track = Bar {
        bottom: Length::from_base(0.235e-3),
        width: w,
        thickness: Length::from_base(0.035e-3),
    };
    let z_bem = ShuntSection::microstrip(track, plane, er)
        .unwrap()
        .characteristic_impedance()
        .into_base();
    assert!(
        ((z_hammerstad - z_bem) / z_bem).abs() < 0.12,
        "z_h={z_hammerstad} z_bem={z_bem}"
    );

    let z_sl = si_emi::stripline_impedance(
        Length::from_base(0.2e-3),
        Length::from_base(0.035e-3),
        Length::from_base(0.5e-3),
        er,
    )
    .into_base();
    assert!(z_sl > 30. && z_sl < 70., "z_sl={z_sl}");

    let k = si_emi::crosstalk_coupling(Length::from_base(0.4e-3), h).into_base();
    assert!((k - 0.2).abs() < 1e-12);
    let z_diff =
        si_emi::differential_microstrip_impedance(w, h, Length::from_base(0.4e-3), er).into_base();
    assert!(
        z_diff > 1.5 * z_hammerstad && z_diff < 2. * z_hammerstad,
        "z_diff={z_diff}, z0={z_hammerstad}"
    );

    let zm = si_emi::branch_match_impedance(
        ElectricalImpedance::from_base(50.),
        Dimensionless::from_base(0.2),
    )
    .into_base();
    assert!((zm - 75.).abs() < 1e-12);

    assert!(
        (si_emi::channel_operating_margin(
            ElectricPotential::from_base(10.),
            ElectricPotential::from_base(1.)
        )
        .square_law_power()
        .in_unit::<Decibel>()
            - 20.)
            .abs()
            < 1e-12
    );
    assert!(si_emi::within_skew(
        Length::from_base(0.006),
        Length::from_base(0.0063),
        w,
        h,
        er,
        Time::from_base(5e-12)
    ));
    let deg = si_emi::risetime_degradation(
        Length::from_base(0.3e-3),
        Length::from_base(1.0e-3),
        er,
        Dimensionless::from_base(0.02),
        Frequency::from_base(1e9),
        CopperWeight::from_oz_per_ft2(1.),
    );
    assert!(
        deg.into_base() > 100e-12 && deg.into_base() < 1000e-12,
        "deg={deg:?}"
    );

    // 50 pF * 150 V / 5 ns = 1.5 A.
    let i_cap = si_emi::capacitive_drive_current(
        Capacitance::from_base(50e-12),
        ElectricPotential::from_base(150.),
        Time::from_base(5e-9),
    )
    .into_base();
    assert!((i_cap - 1.5).abs() < 1e-12);
    let v_ov = si_emi::inductive_overshoot(
        Inductance::from_base(10e-9),
        ElectricCurrent::from_base(1.5),
        Time::from_base(5e-9),
    )
    .into_base();
    assert!((v_ov - 3.).abs() < 1e-12);

    let p_sw = si_emi::switching_loss(
        Frequency::from_base(2e6),
        Capacitance::from_base(50e-12),
        ElectricPotential::from_base(150.),
    )
    .into_base();
    assert!((p_sw - 2.25).abs() < 1e-12);
    let p_gate = si_emi::gate_drive_power(
        ElectricCharge::from_base(10e-9),
        ElectricPotential::from_base(10.),
        Frequency::from_base(2e6),
    )
    .into_base();
    assert!((p_gate - 0.2).abs() < 1e-12);
    let p_rr = si_emi::reverse_recovery_loss(
        ElectricCharge::from_base(5e-9),
        ElectricPotential::from_base(150.),
        Frequency::from_base(2e6),
    )
    .into_base();
    assert!((p_rr - 1.5).abs() < 1e-12);

    let emi = si_emi::radiated_emi(
        Frequency::from_base(2e6),
        Area::from_base(100e-6),
        ElectricCurrent::from_base(1.5),
        Length::from_base(3.),
    );
    let emi = emi.square_law_power().in_unit::<Decibel>();
    assert!(emi.is_finite() && emi > 0. && emi < 80., "emi={emi}");
}

#[test]
fn differential_microstrip_impedance_matches_kirschning_jansen_and_bem() {
    use electra_board_field::trace::CoupledShunt;

    let w = Length::from_base(0.2e-3);
    let h = Length::from_base(0.2e-3);
    let er = Dimensionless::from_base(4.4);
    let z0 = si_emi::microstrip_impedance(w, h, er).into_base();

    // Standard 1:1:1 pair (w = h = s = 0.2 mm, er = 4.4): Z_diff ~ 118 Ohm (not 72 Ohm).
    let z_111 = si_emi::differential_microstrip_impedance(w, h, h, er).into_base();
    assert!(
        (z_111 - 118.0).abs() < 5.0,
        "1:1:1 Z_diff={z_111} Ohm (expected ~118 Ohm)"
    );

    // Tightly coupled pair (s = 0.5 h): stays ~95-108 Ohm (old heuristic gave ~28.8 Ohm).
    let z_tight =
        si_emi::differential_microstrip_impedance(w, h, Length::from_base(0.1e-3), er).into_base();
    assert!(
        z_tight > 85.0 && z_tight < z_111,
        "s=0.5h Z_diff={z_tight} Ohm"
    );

    // Limits: s -> 0 stays finite and positive; s -> large approaches 2 * Z0.
    let z_zero = si_emi::differential_microstrip_impedance(w, h, Length::default(), er).into_base();
    assert!(
        z_zero.is_finite() && z_zero > 20.0 && z_zero < z_tight,
        "s->0 Z_diff={z_zero}"
    );
    let z_far =
        si_emi::differential_microstrip_impedance(w, h, Length::from_base(20e-3), er).into_base();
    assert!(
        ((z_far - 2. * z0) / (2. * z0)).abs() < 1e-3,
        "s->inf Z_diff={z_far}, 2*Z0={}",
        2. * z0
    );

    // Cross-validate against 2D BEM CoupledShunt::microstrip across s/h in [0.25, 3.0]
    // using a thin trace (1 um) to match the zero-thickness analytical assumption.
    let plane = Bar {
        bottom: Length::from_base(0.),
        width: Length::from_base(20e-3),
        thickness: Length::from_base(0.035e-3),
    };
    let track = Bar {
        bottom: Length::from_base(0.235e-3),
        width: w,
        thickness: Length::from_base(1e-6),
    };
    for ratio in [0.25, 0.5, 1.0, 2.0, 3.0] {
        let s = Length::from_base(ratio * h.into_base());
        let z_kj = si_emi::differential_microstrip_impedance(w, h, s, er).into_base();
        let bem = CoupledShunt::microstrip(track, s, plane, er).unwrap();
        let z_bem = 2. * bem.odd.characteristic_impedance().into_base();
        let rel_err = ((z_kj - z_bem) / z_bem).abs();
        assert!(
            rel_err < 0.05,
            "s/h={ratio}: z_kj={z_kj:.2} Ohm, z_bem={z_bem:.2} Ohm, rel_err={rel_err:.4}"
        );
    }
}

#[test]
fn risetime_degradation_includes_microstrip_dielectric_filling_factor() {
    use aequitas::systems::si::constants::SPEED_OF_LIGHT;
    use std::f64::consts::PI;

    let w = Length::from_base(0.3e-3);
    let h = Length::from_base(1.0e-3);
    let er = Dimensionless::from_base(4.4);
    let freq = Frequency::from_base(1e9);
    let copper = CopperWeight::from_oz_per_ft2(1.);

    // Difference between tan_delta = 0.02 and tan_delta = 0 isolates the dielectric term alpha_d * edge.
    let deg_lossy =
        si_emi::risetime_degradation(w, h, er, Dimensionless::from_base(0.02), freq, copper)
            .into_base();
    let deg_lossless =
        si_emi::risetime_degradation(w, h, er, Dimensionless::from_base(0.0), freq, copper)
            .into_base();
    let eeff = si_emi::microstrip_effective_er(w, h, er).into_base();
    let c = *SPEED_OF_LIGHT.as_base();
    let expected_alpha_d =
        PI * freq.into_base() * (4.4 / 3.4) * ((eeff - 1.) / eeff.sqrt()) * 0.02 / c;
    let edge = 0.35 / 1e9;
    let got_dielectric = deg_lossy - deg_lossless;
    let expected_dielectric = expected_alpha_d * edge;
    assert!(
        ((got_dielectric - expected_dielectric) / expected_dielectric).abs() < 1e-12,
        "got={got_dielectric}, expected={expected_dielectric}"
    );

    // For air/vacuum (er = 1), dielectric loss must vanish cleanly (no 0/0 NaN).
    let deg_air_lossy = si_emi::risetime_degradation(
        w,
        h,
        Dimensionless::from_base(1.0),
        Dimensionless::from_base(0.02),
        freq,
        copper,
    )
    .into_base();
    let deg_air_zero = si_emi::risetime_degradation(
        w,
        h,
        Dimensionless::from_base(1.0),
        Dimensionless::from_base(0.0),
        freq,
        copper,
    )
    .into_base();
    assert!(deg_air_lossy.is_finite());
    assert!((deg_air_lossy - deg_air_zero).abs() < 1e-18);
}

#[test]
fn foil_ac_resistance_factor_matches_dowell_analytical_limits() {
    use aequitas::systems::si::constants::VACUUM_PERMEABILITY;
    use std::f64::consts::PI;

    let t = Length::from_base(35e-6);
    let rho = ANNEALED_COPPER_RESISTIVITY;
    let mu0 = *VACUUM_PERMEABILITY.as_base();
    let freq_for_u = |u: f64| -> Frequency {
        // u = t / (2 * delta), delta = sqrt(rho / (pi * f * mu0))
        // => f = 4 * u^2 * rho / (pi * mu0 * t^2)
        let t_m = t.into_base();
        Frequency::from_base(4. * u * u * rho.into_base() / (PI * mu0 * t_m * t_m))
    };

    // Low-u fourth-order Maclaurin scaling: 1 + (4/45) u^4 (not O(u^2)).
    for u in [1e-3, 1e-2] {
        let got = ampacity::foil_ac_resistance_factor(t, freq_for_u(u), rho).into_base();
        let expected = 1. + (4. / 45.) * u.powi(4);
        assert!(
            (got - expected).abs() < 1e-12,
            "u={u}: got={got}, expected={expected}"
        );
    }

    // Mid-band analytical values: u * (sinh(2u) + sin(2u)) / (cosh(2u) - cos(2u)).
    for u in [0.5, 1.0, 2.0] {
        let got = ampacity::foil_ac_resistance_factor(t, freq_for_u(u), rho).into_base();
        let two_u = 2. * u;
        let expected = u * (two_u.sinh() + two_u.sin()) / (two_u.cosh() - two_u.cos());
        assert!(
            (got - expected).abs() < 1e-12,
            "u={u}: got={got}, expected={expected}"
        );
    }
    // Check specific reference values cited in Dowell (1966).
    let at_half = ampacity::foil_ac_resistance_factor(t, freq_for_u(0.5), rho).into_base();
    assert!((at_half - 1.005_542_3).abs() < 1e-6, "u=0.5: {at_half}");
    let at_one = ampacity::foil_ac_resistance_factor(t, freq_for_u(1.0), rho).into_base();
    assert!((at_one - 1.085_635_7).abs() < 1e-6, "u=1.0: {at_one}");

    // High-u asymptotic limit: R_ac / R_dc -> u without hyperbolic overflow.
    for u in [50.0, 1000.0] {
        let got = ampacity::foil_ac_resistance_factor(t, freq_for_u(u), rho).into_base();
        assert!(got.is_finite(), "u={u}: non-finite {got}");
        assert!(
            ((got - u) / u).abs() < 1e-12,
            "u={u}: got={got}, expected={u}"
        );
    }
}

#[test]
fn ampacity_check_classifies_external_and_internal_layers_per_track() {
    let spec = GridSpec::cover(Nm::from_mm(20.), Nm::from_mm(20.), Nm::from_mm(0.5), 4).unwrap();
    let mut board = Board::new(spec);
    let current = ElectricCurrent::from_base(1.);
    let temp_rise = TemperatureDifference::from_base(10.);
    let copper = CopperWeight::from_oz_per_ft2(1.);

    let w_ext_req = ampacity::ipc2221_min_width(current, temp_rise, copper, false);
    let w_int_req = ampacity::ipc2221_min_width(current, temp_rise, copper, true);
    // Pick a track width strictly between external (~0.30 mm) and internal (~0.78 mm) limits.
    let mid_width = Nm::from_mm(0.45);
    assert!(mid_width.length() > w_ext_req && mid_width.length() < w_int_req);

    let n_top = board.add_net("TOP_OK", NetClassKind::Power);
    let n_bot = board.add_net("BOT_OK", NetClassKind::Power);
    let n_inner_fail = board.add_net("INNER_FAIL", NetClassKind::Power);
    let n_inner_ok = board.add_net("INNER_OK", NetClassKind::Power);
    let n_mixed_fail = board.add_net("MIXED_FAIL", NetClassKind::Power);

    let seg = |y_mm: f64, width: Nm, layer: u16, net| Track {
        start: Point::new(Nm(0), Nm::from_mm(y_mm)),
        end: Point::new(Nm::from_mm(5.), Nm::from_mm(y_mm)),
        width,
        layer: LayerId(layer),
        net,
    };

    board.tracks.push(seg(1., mid_width, 0, n_top));
    board.tracks.push(seg(2., mid_width, 3, n_bot));
    board.tracks.push(seg(3., mid_width, 1, n_inner_fail));
    board.tracks.push(seg(4., Nm::from_mm(1.0), 2, n_inner_ok));
    // Mixed net: outer segment passes, inner segment is too narrow for internal IPC-2221.
    board.tracks.push(seg(5., mid_width, 0, n_mixed_fail));
    board.tracks.push(seg(6., mid_width, 1, n_mixed_fail));

    let deficits = ampacity::ampacity_check(&board, |_| current, temp_rise, copper);
    assert_eq!(deficits.len(), 2, "deficits={deficits:?}");
    assert_eq!(deficits[0].net, n_inner_fail);
    assert_eq!(deficits[0].required, w_int_req);
    assert_eq!(deficits[1].net, n_mixed_fail);
    assert_eq!(deficits[1].required, w_int_req);
}
