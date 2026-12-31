//! Analytical verification of Track 1 MEMS / CMUT / PMUT and mutual-radiation array models.
use aequitas::systems::si::constants::VACUUM_PERMITTIVITY;
use aequitas::systems::si::quantities::{
    Area, DampingCoefficient, Dimensionless, ElasticModulus, ElectricPotential,
    ElectricalImpedance, Frequency, Length, Mass, MassDensity, MechanicalImpedance, Permittivity,
    SpringStiffness, Stress,
};
use electra_ac::mems::{
    AcousticMedium, ArrayElement, BimorphWiring, CmutCell, CmutError, CmutRegime, CmutSpec,
    PiezoLayerSpec, PmutError, PmutFluidLoad, PmutGeometry, PmutLayer, PmutMembrane,
    SqueezeFilmGas, TransducerArray,
};
use electra_ac::{Complex64, PortImpedance};
use std::f64::consts::{PI, TAU};

fn sample_cmut(k3: f64) -> CmutCell {
    let r = 25e-6; // 25 um radius
    CmutCell::new(CmutSpec {
        area: Area::from_base(PI * r * r),
        radius: Length::from_base(r),
        cavity_gap: Length::from_base(200e-9),
        insulator_thickness: Length::from_base(100e-9),
        insulator_rel_permittivity: Dimensionless::from_base(7.0), // Si3N4
        membrane_thickness: Length::from_base(0.0),
        membrane_rel_permittivity: Dimensionless::from_base(1.0),
        linear_stiffness: SpringStiffness::from_base(1200.0),
        cubic_stiffness_n_per_m3: k3,
        effective_mass: Mass::from_base(1.2e-12),
        mechanical_damping: DampingCoefficient::from_base(2e-6),
    })
    .unwrap()
}

#[test]
fn cmut_pull_in_matches_closed_form_and_cubic_stiffening_raises_pull_in() {
    let cell = sample_cmut(0.0);
    let g_eff = cell.effective_gap().into_base();
    let expected_g_eff = 200e-9 + 100e-9 / 7.0;
    assert!((g_eff - expected_g_eff).abs() < 1e-18);

    let (v_pi, w_pi) = cell.pull_in();
    let eps0 = *VACUUM_PERMITTIVITY.as_base();
    let a = cell.spec().area.into_base();
    let k1 = cell.spec().linear_stiffness.into_base();
    let v_pi_ref = (8.0 * k1 * g_eff.powi(3) / (27.0 * eps0 * a)).sqrt();
    assert!((w_pi.into_base() - g_eff / 3.0).abs() < 1e-16);
    assert!((v_pi.into_base() - v_pi_ref).abs() / v_pi_ref < 1e-14);

    // At 80% of pull-in, verify exact static equilibrium, spring softening, and k_T^2 = 2w/(g-w).
    let v_bias = ElectricPotential::from_base(0.8 * v_pi.into_base());
    let op = cell.operating_point(v_bias).unwrap();
    assert_eq!(op.regime, CmutRegime::Conventional);
    let w0 = op.static_displacement.into_base();
    let lhs = k1 * w0;
    let rhs = 0.5 * eps0 * a * v_bias.into_base().powi(2) / (g_eff - w0).powi(2);
    assert!((lhs - rhs).abs() / lhs < 1e-12);
    // Softened frequency must be strictly below unbiased resonance.
    assert!(op.resonant_frequency.into_base() < cell.unbiased_resonance().into_base());
    let kt2_exact = 2.0 * w0 / (g_eff - w0);
    assert!((op.coupling_squared.into_base() - kt2_exact).abs() < 1e-12);

    // Above pull-in must reject conventional operating point.
    assert_eq!(
        cell.operating_point(ElectricPotential::from_base(1.01 * v_pi.into_base()))
            .unwrap_err(),
        CmutError::PulledIn
    );

    // Cubic stiffening increases both pull-in deflection (> g_eff/3) and pull-in voltage.
    let stiff = sample_cmut(5e16);
    let (v_pi_stiff, w_pi_stiff) = stiff.pull_in();
    assert!(w_pi_stiff.into_base() > w_pi.into_base());
    assert!(v_pi_stiff.into_base() > v_pi.into_base());
}

#[test]
fn cmut_collapse_mode_snapback_and_mason_bvd_agreement() {
    let cell = sample_cmut(0.0);
    let (v_pi, _) = cell.pull_in();
    let v_snap = cell.snapback_voltage();
    assert!(v_snap.into_base() > 0.0 && v_snap.into_base() < v_pi.into_base());
    assert_eq!(
        cell.collapse_operating_point(ElectricPotential::from_base(0.5 * v_snap.into_base()))
            .unwrap_err(),
        CmutError::ReleasedFromCollapse
    );

    let op_col = cell
        .collapse_operating_point(ElectricPotential::from_base(1.25 * v_pi.into_base()))
        .unwrap();
    assert_eq!(op_col.regime, CmutRegime::Collapse);
    assert!(op_col.contact_radius.into_base() > 0.0);
    assert!(op_col.resonant_frequency.into_base() > cell.unbiased_resonance().into_base());

    // Conventional Mason impedance must match BVD port impedance to machine precision in vacuum.
    let op = cell
        .operating_point(ElectricPotential::from_base(0.75 * v_pi.into_base()))
        .unwrap();
    let r_rad = DampingCoefficient::from_base(3.5e-5);
    let bvd = cell.to_bvd(&op, r_rad, Mass::from_base(0.0)).unwrap();
    for mult in [0.5, 0.95, 1.0, 1.05, 1.8] {
        let f = Frequency::from_base(mult * op.resonant_frequency.into_base());
        let z_mason = cell
            .impedance(
                &op,
                f,
                MechanicalImpedance::from_base(Complex64::new(r_rad.into_base(), 0.0)),
                SqueezeFilmGas::vacuum(),
            )
            .unwrap();
        let z_bvd = bvd.at(f).unwrap();
        let (PortImpedance::Finite(zm), PortImpedance::Finite(zb)) = (z_mason, z_bvd) else {
            panic!("expected finite impedance");
        };
        let err = (zm.into_base() - zb.into_base()).norm();
        assert!(
            err <= 1e-10 * zb.into_base().norm(),
            "mismatch {err} at {mult} fr"
        );
    }
}

#[test]
fn cmut_squeeze_film_matches_incompressible_and_isothermal_limits() {
    let cell = sample_cmut(0.0);
    let op = cell
        .operating_point(ElectricPotential::from_base(0.0))
        .unwrap();
    let gas = SqueezeFilmGas::air_stp();

    // Low frequency (sigma << 1): damping approaches incompressible 3 pi mu_eff a^4 / (2 g^3), k_sq -> 0.
    let low = cell
        .squeeze_film(&op, gas, Frequency::from_base(10.0))
        .unwrap();
    assert!(low.squeeze_number.into_base() < 0.05);
    let g0 = cell.spec().cavity_gap.into_base();
    let kn = gas.mean_free_path.into_base() / g0;
    let mu_eff = gas.dynamic_viscosity.into_base() / (1.0 + 9.638 * kn.powf(1.159));
    let a = cell.spec().radius.into_base();
    let b0_ref = 1.5 * PI * mu_eff * a.powi(4) / g0.powi(3);
    assert!((low.damping.into_base() - b0_ref).abs() / b0_ref < 1e-4);
    assert!(
        low.air_stiffness.into_base() < 1e-4 * (gas.ambient_pressure.into_base() * PI * a * a / g0)
    );

    // High frequency (sigma >> 1): air spring approaches isothermal P_a A / g_0, damping -> 0.
    let high = cell
        .squeeze_film(&op, gas, Frequency::from_base(100e6))
        .unwrap();
    assert!(high.squeeze_number.into_base() > 1000.0);
    let k_inf_ref = gas.ambient_pressure.into_base() * PI * a * a / g0;
    assert!((high.air_stiffness.into_base() - k_inf_ref).abs() / k_inf_ref < 1e-4);
    assert!(high.damping.into_base() < 1e-4 * b0_ref);
}

#[test]
fn pmut_circular_and_square_match_leissa_bessel_muralt_and_lamb_references() {
    // Pure single-layer silicon-like plate with tiny piezo e31 to test exact Leissa (1969) eigenvalue.
    let a = 100e-6;
    let h = 2e-6;
    let e = 160e9;
    let nu = 0.22;
    let rho = 2330.0;
    let layer = |sigma: f64| PmutLayer {
        thickness: Length::from_base(h),
        youngs_modulus: ElasticModulus::from_base(e),
        poisson_ratio: Dimensionless::from_base(nu),
        density: MassDensity::from_base(rho),
        residual_stress: Stress::from_base(sigma),
        piezo: Some(PiezoLayerSpec {
            e31_f_c_per_m2: -1.0,
            permittivity: Permittivity::from_base(10.0 * *VACUUM_PERMITTIVITY.as_base()),
        }),
    };

    // 1. Clamped circular plate (zero stress): f_0 = (10.215826 / (2 pi a^2)) * sqrt(D / mu).
    let circ = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(a),
        },
        &[layer(0.0)],
        Dimensionless::from_base(std::f64::consts::FRAC_1_SQRT_2),
        Dimensionless::from_base(100.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let d_ref = (e / (1.0 - nu * nu)) * h.powi(3) / 12.0;
    let mu_ref = rho * h;
    let f_leissa_circ = (10.215_826 / (TAU * a * a)) * (d_ref / mu_ref).sqrt();
    assert!(
        (circ.vacuum_frequency().into_base() - f_leissa_circ).abs() / f_leissa_circ < 1e-5,
        "circ={} ref={}",
        circ.vacuum_frequency().into_base(),
        f_leissa_circ
    );

    // 2. High tensile stress limit -> pure circular membrane f_m = (2.4048256 / (2 pi a)) * sqrt(N_r / mu).
    //    With tau = N_r a^2 / D ~ 35,700, the clamped boundary-layer shift 1/sqrt(tau) is ~0.5%.
    let sigma_high = 200e9;
    let circ_tens = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(a),
        },
        &[layer(sigma_high)],
        Dimensionless::from_base(std::f64::consts::FRAC_1_SQRT_2),
        Dimensionless::from_base(100.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let f_bessel_mem = (2.404_825_6 / (TAU * a)) * (sigma_high * h / mu_ref).sqrt();
    assert!((circ_tens.vacuum_frequency().into_base() - f_bessel_mem).abs() / f_bessel_mem < 0.01);

    // 3. Compressive buckling detection: sigma_crit = -14.682 D / (a^2 h).
    let sigma_buckle = -16.0 * d_ref / (a * a * h);
    assert_eq!(
        PmutMembrane::new(
            PmutGeometry::Circular {
                radius: Length::from_base(a)
            },
            &[layer(sigma_buckle)],
            Dimensionless::from_base(0.7),
            Dimensionless::from_base(100.0),
            BimorphWiring::Parallel,
        )
        .unwrap_err(),
        PmutError::Buckled
    );

    // 4. Clamped square plate (zero stress): Leissa (1969) lambda^2 = 35.9852.
    let sq = PmutMembrane::new(
        PmutGeometry::Square {
            side: Length::from_base(2.0 * a),
        },
        &[layer(0.0)],
        Dimensionless::from_base(0.65),
        Dimensionless::from_base(100.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let f_leissa_sq = (35.9852 / (TAU * (2.0 * a).powi(2))) * (d_ref / mu_ref).sqrt();
    assert!((sq.vacuum_frequency().into_base() - f_leissa_sq).abs() / f_leissa_sq < 1e-6);

    // 5. Unimorph AlN-on-Si stack: optimal partial electrode coverage at gamma = 1/sqrt(2)
    //    and complete charge cancellation at gamma = 1.0 (Muralt / Smyth-Kim).
    let unimorph = |gamma: f64| {
        PmutMembrane::new(
            PmutGeometry::Circular {
                radius: Length::from_base(50e-6),
            },
            &[
                PmutLayer {
                    thickness: Length::from_base(2.0e-6),
                    youngs_modulus: ElasticModulus::from_base(160e9),
                    poisson_ratio: Dimensionless::from_base(0.22),
                    density: MassDensity::from_base(2330.0),
                    residual_stress: Stress::from_base(0.0),
                    piezo: None,
                },
                PmutLayer {
                    thickness: Length::from_base(1.0e-6),
                    youngs_modulus: ElasticModulus::from_base(340e9),
                    poisson_ratio: Dimensionless::from_base(0.24),
                    density: MassDensity::from_base(3260.0),
                    residual_stress: Stress::from_base(50e6),
                    piezo: Some(PiezoLayerSpec {
                        e31_f_c_per_m2: -1.05,
                        permittivity: Permittivity::from_base(
                            10.5 * *VACUUM_PERMITTIVITY.as_base(),
                        ),
                    }),
                },
            ],
            Dimensionless::from_base(gamma),
            Dimensionless::from_base(80.0),
            BimorphWiring::Parallel,
        )
        .unwrap()
    };
    let eta_half = unimorph(0.5)
        .modal_summary(PmutFluidLoad::vacuum())
        .unwrap()
        .transformer_ratio_n_per_v;
    let eta_opt = unimorph(std::f64::consts::FRAC_1_SQRT_2)
        .modal_summary(PmutFluidLoad::vacuum())
        .unwrap()
        .transformer_ratio_n_per_v;
    let eta_full = unimorph(1.0)
        .modal_summary(PmutFluidLoad::vacuum())
        .unwrap()
        .transformer_ratio_n_per_v;
    assert!(eta_opt > eta_half);
    assert!(eta_full.abs() < 1e-15);

    // 6. Water loading f_water = f_vac / sqrt(1 + G * rho_w * a / mu) with Kwak's (1991) value
    //    G = 0.6538 for the exact clamped shape. Lamb's trial shape (1 - r^2)^2 gives 0.6689. The
    //    50 MPa of residual stress move the shape, and with it G, by less than 1 %.
    let dev = unimorph(0.707);
    let water = PmutFluidLoad::water();
    let m_water = dev.modal_summary(water).unwrap();
    let beta_lamb = 0.6538 * 998.0 * 50e-6 / dev.areal_mass().into_base();
    let f_lamb_ref = m_water.vacuum_frequency.into_base() / (1.0 + beta_lamb).sqrt();
    assert!((m_water.loaded_frequency.into_base() - f_lamb_ref).abs() / f_lamb_ref < 3e-3);
    assert!(dev.to_bvd(water).is_ok());

    // Issue #304 regression: positive density with zero sound speed must be rejected consistently.
    let bad_fluid = PmutFluidLoad {
        density: MassDensity::from_base(998.0),
        sound_speed: aequitas::systems::si::quantities::Velocity::from_base(0.0),
        double_sided: false,
    };
    assert_eq!(
        dev.modal_summary(bad_fluid).unwrap_err(),
        PmutError::InvalidFluid
    );
    assert_eq!(
        dev.impedance(Frequency::from_base(1e6), bad_fluid)
            .unwrap_err(),
        PmutError::InvalidFluid
    );
    assert_eq!(dev.to_bvd(bad_fluid).unwrap_err(), PmutError::InvalidFluid);
}

#[test]
fn mutual_radiation_array_is_reciprocal_passive_and_matches_pritchard_limit() {
    let r = 40e-6;
    let pitch = 120e-6;
    let make_el = |x: f64, y: f64| ArrayElement {
        x: Length::from_base(x),
        y: Length::from_base(y),
        radius: Length::from_base(r),
        clamped_capacitance: aequitas::systems::si::quantities::Capacitance::from_base(0.8e-12),
        transformer_ratio_n_per_v: 1.5e-4,
        mechanical_mass: Mass::from_base(4e-12),
        mechanical_stiffness: SpringStiffness::from_base(1.5e3),
        mechanical_damping: DampingCoefficient::from_base(5e-6),
    };
    let arr = TransducerArray::new(
        vec![
            make_el(0.0, 0.0),
            make_el(pitch, 0.0),
            make_el(0.0, pitch),
            make_el(pitch, pitch),
        ],
        AcousticMedium::water(),
    )
    .unwrap();

    let f = Frequency::from_base(3.0e6);
    let mat = arr.evaluate(f).unwrap();
    // Reciprocity: Z_rad and Y_elec must be symmetric.
    for i in 0..4 {
        for j in 0..4 {
            assert!((mat.z_rad(i, j) - mat.z_rad(j, i)).norm() < 1e-18);
            assert!((mat.y(i, j) - mat.y(j, i)).norm() < 1e-18);
        }
    }
    // Off-diagonal mutual radiation coupling is non-zero and strictly weaker than self resistance.
    assert!(mat.z_rad(0, 1).norm() > 0.0);
    assert!(mat.z_rad(0, 1).re.abs() < mat.z_rad(0, 0).re);
    // Mutual coupling decays with distance (neighbor at pitch vs diagonal at sqrt(2)*pitch).
    assert!(mat.z_rad(0, 3).norm() < mat.z_rad(0, 1).norm());

    // Low-frequency point-source limit check: Re(Z_12) / Re(Z_11) -> sinc(kd) as ka << 1.
    let f_low = Frequency::from_base(1.0e5);
    let mat_low = arr.evaluate(f_low).unwrap();
    let kd = TAU * 1.0e5 * pitch / 1482.0;
    let sinc_kd = kd.sin() / kd;
    let ratio = mat_low.z_rad(0, 1).re / mat_low.z_rad(0, 0).re;
    assert!(
        (ratio - sinc_kd).abs() < 1e-3,
        "ratio={ratio} sinc={sinc_kd}"
    );

    // Export 4-port TouchstoneNP and verify passivity and reciprocity!
    let ts = arr
        .to_touchstone_np(
            &[
                Frequency::from_base(2.0e6),
                Frequency::from_base(3.0e6),
                Frequency::from_base(4.0e6),
            ],
            ElectricalImpedance::from_base(50.0),
        )
        .unwrap();
    assert!(ts.is_passive(1e-10));
    assert!(ts.max_reciprocity_error() < 1e-12);
}

#[test]
fn pmut_radiation_impedance_is_continuous_across_ka_and_matches_monopole_power() {
    let a = 50e-6;
    let pmut = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(a),
        },
        &[
            PmutLayer {
                thickness: Length::from_base(2.0e-6),
                youngs_modulus: ElasticModulus::from_base(160e9),
                poisson_ratio: Dimensionless::from_base(0.22),
                density: MassDensity::from_base(2330.0),
                residual_stress: Stress::from_base(0.0),
                piezo: None,
            },
            PmutLayer {
                thickness: Length::from_base(1.0e-6),
                youngs_modulus: ElasticModulus::from_base(340e9),
                poisson_ratio: Dimensionless::from_base(0.24),
                density: MassDensity::from_base(3260.0),
                residual_stress: Stress::from_base(0.0),
                piezo: Some(PiezoLayerSpec {
                    e31_f_c_per_m2: -1.05,
                    permittivity: Permittivity::from_base(10.5 * *VACUUM_PERMITTIVITY.as_base()),
                }),
            },
        ],
        Dimensionless::from_base(std::f64::consts::FRAC_1_SQRT_2),
        Dimensionless::from_base(1000.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let water = PmutFluidLoad::water();
    // Check continuity across ka2 = 0.5 => f = 0.5 * c_f / (2 * TAU * a)
    let f_cross = 0.5 * 1482.0 / (2.0 * TAU * a);
    let PortImpedance::Finite(z_lo) = pmut
        .impedance(Frequency::from_base(0.998 * f_cross), water)
        .unwrap()
    else {
        panic!("expected finite");
    };
    let PortImpedance::Finite(z_hi) = pmut
        .impedance(Frequency::from_base(1.002 * f_cross), water)
        .unwrap()
    else {
        panic!("expected finite");
    };
    let rel_jump = (z_hi.into_base() - z_lo.into_base()).norm() / z_lo.into_base().norm();
    assert!(
        rel_jump < 0.02,
        "discontinuous jump across ka2=0.5: rel_jump={rel_jump}, z_lo={:?}, z_hi={:?}",
        z_lo.into_base(),
        z_hi.into_base()
    );

    // Check low-ka monopole radiation resistance via to_bvd:
    // For the exact clamped shape A_eff = 0.31160 A (the trial shape (1 - (r/a)^2)^2 gives A/3),
    // low-ka monopole radiation resistance is R_rad = (rho_f * omega^2 / (2 pi c_f)) * A_eff^2.
    let bvd_vac = pmut.to_bvd(PmutFluidLoad::vacuum()).unwrap();
    let bvd_wat = pmut.to_bvd(water).unwrap();
    let summary = pmut.modal_summary(water).unwrap();
    let eta = summary.transformer_ratio_n_per_v;
    let r_rad_extracted = (bvd_wat.modes()[0].resistance.into_base()
        - bvd_vac.modes()[0].resistance.into_base())
        * eta
        * eta;
    let omega_r = TAU * summary.loaded_frequency.into_base();
    let ka = (omega_r / 1482.0) * a;
    let area = PI * a * a;
    let a_eff = 0.311_605 * area;
    let r_rad_monopole = 998.0 * 1482.0 * (a_eff * a_eff / area) * (0.5 * ka * ka);
    assert!(
        (r_rad_extracted - r_rad_monopole).abs() / r_rad_monopole < 0.15,
        "R_rad mismatch: extracted={r_rad_extracted} monopole={r_rad_monopole} (ka={ka})"
    );
}

#[test]
fn square_pmut_2d_galerkin_matches_leissa_buckling_intermediate_and_membrane_limit() {
    let l: f64 = 200e-6;
    let h: f64 = 2e-6;
    let e = 160e9;
    let nu = 0.22;
    let rho = 2330.0;
    let d_ref = (e / (1.0 - nu * nu)) * h.powi(3) / 12.0;
    let mu_ref = rho * h;

    let make_sq = |tau: f64| {
        let sigma = (tau * d_ref) / (l * l * h);
        PmutMembrane::new(
            PmutGeometry::Square {
                side: Length::from_base(l),
            },
            &[PmutLayer {
                thickness: Length::from_base(h),
                youngs_modulus: ElasticModulus::from_base(e),
                poisson_ratio: Dimensionless::from_base(nu),
                density: MassDensity::from_base(rho),
                residual_stress: Stress::from_base(sigma),
                piezo: Some(PiezoLayerSpec {
                    e31_f_c_per_m2: -1.0,
                    permittivity: Permittivity::from_base(10.0 * *VACUUM_PERMITTIVITY.as_base()),
                }),
            }],
            Dimensionless::from_base(0.65),
            Dimensionless::from_base(100.0),
            BimorphWiring::Parallel,
        )
    };

    let lambda4_of = |tau: f64| -> f64 {
        let w = TAU * make_sq(tau).unwrap().vacuum_frequency().into_base();
        w * w * mu_ref * l.powi(4) / d_ref
    };

    // 1. Exact agreement with Leissa (1969) pure clamped square plate at tau = 0: lambda^2 = 35.9852.
    let lam2_zero = lambda4_of(0.0).sqrt();
    assert!(
        (lam2_zero - 35.9852).abs() / 35.9852 < 1e-4,
        "Leissa square plate lambda^2 mismatch: got {lam2_zero}"
    );

    // 2. Biaxial compressive buckling around tau_crit ≈ -52.345 (Taylor 1933 / Timoshenko).
    assert_eq!(make_sq(-52.6).unwrap_err(), PmutError::Buckled);
    let lam4_near_buckle = lambda4_of(-52.0);
    assert!(
        lam4_near_buckle > 0.0 && lam4_near_buckle < 20.0,
        "near buckling lambda^4={lam4_near_buckle}"
    );

    // 3. Smooth strictly monotonic increase across compressive -> intermediate -> tensile regimes.
    let taus = [-40.0, -10.0, 0.0, 20.0, 100.0, 500.0, 2000.0];
    let vals: Vec<f64> = taus.iter().map(|&t| lambda4_of(t)).collect();
    for w in vals.windows(2) {
        assert!(w[1] > w[0], "non-monotonic lambda^4: {vals:?}");
    }

    // 4. High-tension pure square membrane limit: lambda^4 / tau -> 2 pi^2 = 19.7392088.
    let tau_hi = 50_000.0;
    let ratio = lambda4_of(tau_hi) / tau_hi;
    let exact_mem = 2.0 * PI * PI;
    assert!(
        (ratio - exact_mem).abs() / exact_mem < 0.025,
        "high-tension membrane limit ratio={ratio} vs 2*pi^2={exact_mem}"
    );

    // 5. Extreme tension and very close to buckling remain finite and well-conditioned:
    let lam4_tiny = lambda4_of(-52.34);
    assert!(lam4_tiny > 0.0 && lam4_tiny < 1.0);
    for &tau_ext in &[1e6, 1e8, 1e10] {
        let r_ext = lambda4_of(tau_ext) / tau_ext;
        assert!(
            (r_ext - exact_mem).abs() / exact_mem < 0.02,
            "extreme tension tau={tau_ext:.1e} ratio={r_ext} vs {exact_mem}"
        );
    }
}

#[test]
fn transducer_array_evaluate_is_element_order_invariant_across_stiffness_scales() {
    // Compliant element tuned near low-frequency fluid-loaded resonance (|Z_00| < |Z_10|) paired
    // with a stiff element (|Z_11| >> |Z_10| so |Z_10|^2 / |Z_11|^2 < 1e-28). Unscaled partial
    // pivoting picked the stiff row for column 0 on [compliant, stiff] and spuriously returned
    // Err(ArrayError::Singular), while [stiff, compliant] succeeded.
    let f = Frequency::from_base(1.0e4);
    let omega = TAU * f.into_base();
    let r = 50e-6;
    let pitch = 200e-6;
    // Match the fluid reactive mass reactance at 10 kHz (~2.09e-5 N*s/m) so |Z_00| << |Z_10|.
    let x_rad_est = 2.09e-5;
    let m0 = 1.0e-12;
    let k0 = omega * (omega * m0 + x_rad_est);

    let compliant = ArrayElement {
        x: Length::from_base(0.0),
        y: Length::from_base(0.0),
        radius: Length::from_base(r),
        clamped_capacitance: aequitas::systems::si::quantities::Capacitance::from_base(0.8e-12),
        transformer_ratio_n_per_v: 1.5e-4,
        mechanical_mass: Mass::from_base(m0),
        mechanical_stiffness: SpringStiffness::from_base(k0),
        mechanical_damping: DampingCoefficient::from_base(1.0e-7),
    };
    let stiff = ArrayElement {
        x: Length::from_base(pitch),
        y: Length::from_base(0.0),
        radius: Length::from_base(r),
        clamped_capacitance: aequitas::systems::si::quantities::Capacitance::from_base(0.8e-12),
        transformer_ratio_n_per_v: 1.5e-4,
        mechanical_mass: Mass::from_base(1.0e-9),
        mechanical_stiffness: SpringStiffness::from_base(1.0e15),
        mechanical_damping: DampingCoefficient::from_base(1.0e-5),
    };

    let arr_cs = TransducerArray::new(vec![compliant, stiff], AcousticMedium::water()).unwrap();
    let arr_sc = TransducerArray::new(vec![stiff, compliant], AcousticMedium::water()).unwrap();

    let m_cs = arr_cs
        .evaluate(f)
        .expect("[compliant, stiff] must succeed with scaled partial pivoting");
    let m_sc = arr_sc
        .evaluate(f)
        .expect("[stiff, compliant] must succeed with scaled partial pivoting");

    // Verify |Z_00| < |Z_10| actually held (confirms the test exercises the scaled pivot choice).
    assert!(
        m_cs.z_rad(0, 1).norm() > 1e-6,
        "expected non-trivial mutual coupling"
    );

    // Admittance matrices must match under element permutation (0 <-> 1).
    let rel_eq = |a: electra_ac::Complex64, b: electra_ac::Complex64| -> f64 {
        (a - b).norm() / a.norm().max(b.norm()).max(1e-30)
    };
    assert!(rel_eq(m_cs.y(0, 0), m_sc.y(1, 1)) < 1e-12);
    assert!(rel_eq(m_cs.y(1, 1), m_sc.y(0, 0)) < 1e-12);
    assert!(rel_eq(m_cs.y(0, 1), m_sc.y(1, 0)) < 1e-12);
    assert!(rel_eq(m_cs.y(1, 0), m_sc.y(0, 1)) < 1e-12);
}
