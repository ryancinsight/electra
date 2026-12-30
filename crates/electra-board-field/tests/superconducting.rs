//! Analytical verification of Track 2 superconducting CPW/CPWG, Mattis–Bardeen, and TLS models.
use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, PLANCK_CONSTANT};
use aequitas::systems::si::quantities::{
    Dimensionless, Frequency, Inductance, Length, ThermodynamicTemperature,
};
use electra_board_field::superconducting::{
    CpwGeometry, CpwKind, CpwSection, MattisBardeenSurface, SuperconductorSpec, TlsLossSpec,
    complete_elliptic_k, elliptic_ratio,
};

#[test]
fn cpw_and_cpwg_elliptic_integrals_match_analytical_references_and_kinetic_inductance() {
    // K(0) = pi/2, K(1/sqrt(2)) = 1.8540746773013719, and K(1/sqrt(2))/K'(1/sqrt(2)) = 1.0 exact!
    assert!((complete_elliptic_k(0.0) - std::f64::consts::FRAC_PI_2).abs() < 1e-15);
    assert!(
        (complete_elliptic_k(std::f64::consts::FRAC_1_SQRT_2) - 1.854_074_677_301_371_9).abs()
            < 1e-13
    );
    assert!((elliptic_ratio(std::f64::consts::FRAC_1_SQRT_2) - 1.0).abs() < 1e-14);

    // Thick-substrate limit (h >> w + 2s): eps_eff -> (eps_r + 1) / 2, Z_0 = 30 pi / sqrt(eps_eff) * K'(k0)/K(k0).
    let thick_si = CpwGeometry {
        center_width: Length::from_base(10e-6),
        slot_gap: Length::from_base(6e-6),
        substrate_thickness: Length::from_base(500e-6),
        film_thickness: Length::from_base(100e-9),
        relative_permittivity: Dimensionless::from_base(11.45),
        kind: CpwKind::Unbacked,
    };
    let sec = CpwSection::solve(thick_si, Inductance::from_base(0.0)).unwrap();
    let eps_inf = 0.5 * (11.45 + 1.0);
    assert!(
        (sec.effective_permittivity.into_base() - eps_inf).abs() / eps_inf < 1e-3,
        "eps_eff={}",
        sec.effective_permittivity.into_base()
    );
    // Classic 10 um / 6 um CPW on cryogenic Si is ~50 Ohm!
    let z0 = sec.characteristic_impedance.into_base();
    assert!(
        (48.0..52.5).contains(&z0),
        "expected ~50 Ohm Si CPW, got {z0}"
    );
    assert_eq!(sec.kinetic_fraction.into_base(), 0.0);

    // Adding kinetic inductance increases Z_0 and lowers phase velocity v_p.
    let sec_kin = CpwSection::solve(thick_si, Inductance::from_base(20e-12)).unwrap();
    assert!(sec_kin.kinetic_fraction.into_base() > 0.1);
    assert!(sec_kin.characteristic_impedance.into_base() > z0);
    assert!(sec_kin.phase_velocity.into_base() < sec.phase_velocity.into_base());
    // Quarter-wave length at 6 GHz must shorten due to kinetic inductance.
    let f6 = Frequency::from_base(6e9);
    assert!(sec_kin.quarter_wave_length(f6).into_base() < sec.quarter_wave_length(f6).into_base());

    // Conductor-backed CPWG on thin substrate has higher capacitance, lower Z_0, and higher eps_eff.
    let cpwg = CpwGeometry {
        substrate_thickness: Length::from_base(20e-6),
        kind: CpwKind::ConductorBacked,
        ..thick_si
    };
    let sec_cpwg = CpwSection::solve(cpwg, Inductance::from_base(0.0)).unwrap();
    assert!(sec_cpwg.effective_permittivity.into_base() > sec.effective_permittivity.into_base());
    assert!(sec_cpwg.characteristic_impedance.into_base() < z0);

    // Issue #302 regression: thin-substrate / wide-trace CPWG (pi * w / (4 h) >= 19) must not NaN
    // and must approach the parallel-plate capacitance eps_0 * eps_r * w / h (+ fringing) and eps_r.
    let eps0 = *aequitas::systems::si::constants::VACUUM_PERMITTIVITY.as_base();
    let c0 = *aequitas::systems::si::constants::SPEED_OF_LIGHT.as_base();
    for h_sub in [20e-6, 5e-6] {
        let wide_cpwg = CpwGeometry {
            center_width: Length::from_base(500e-6),
            slot_gap: Length::from_base(50e-6),
            substrate_thickness: Length::from_base(h_sub),
            film_thickness: Length::from_base(100e-9),
            relative_permittivity: Dimensionless::from_base(11.45),
            kind: CpwKind::ConductorBacked,
        };
        let sec_wide = CpwSection::solve(wide_cpwg, Inductance::from_base(0.0)).unwrap();
        let eps_eff = sec_wide.effective_permittivity.into_base();
        let z_wide = sec_wide.characteristic_impedance.into_base();
        let c_wide = sec_wide.capacitance.into_base();
        let l_wide = sec_wide.geometric_inductance.into_base();
        assert!(
            eps_eff.is_finite() && z_wide.is_finite() && c_wide.is_finite() && l_wide.is_finite()
        );
        assert!(
            eps_eff > 10.0 && eps_eff <= 11.45,
            "eps_eff={eps_eff} at h={h_sub}"
        );
        let c_pp = eps0 * 11.45 * 500e-6 / h_sub;
        assert!(
            c_wide >= c_pp && (c_wide - c_pp) / c_pp < 0.25,
            "c_wide={c_wide} vs c_pp={c_pp} at h={h_sub}"
        );
        let c_air = CpwSection::solve(
            CpwGeometry {
                relative_permittivity: Dimensionless::from_base(1.0),
                ..wide_cpwg
            },
            Inductance::from_base(0.0),
        )
        .unwrap()
        .capacitance
        .into_base();
        assert!((l_wide - 1.0 / (c0 * c0 * c_air)).abs() / l_wide < 1e-12);
    }
}

#[test]
fn mattis_bardeen_matches_low_temp_bcs_limit_pair_breaking_and_normal_state() {
    let al = SuperconductorSpec::aluminum(Length::from_base(50e-9));
    let f_ghz = Frequency::from_base(6e9);
    let t_cold = ThermodynamicTemperature::from_base(0.05); // T << T_c = 1.2 K

    let mb = MattisBardeenSurface::evaluate(&al, f_ghz, t_cold).unwrap();
    let delta = mb.gap_energy.into_base();
    let h = *PLANCK_CONSTANT.as_base();
    let kb = *BOLTZMANN_CONSTANT.as_base();
    // Gap at 50 mK is very close to 1.764 k_B T_c.
    assert!((delta - 1.764 * kb * 1.2).abs() / delta < 1e-4);

    // Low-T sub-gap Mattis-Bardeen analytical limit: sigma_2 / sigma_n -> pi * Delta / (h f), sigma_1 -> 0!
    let s2_ref = std::f64::consts::PI * delta / (h * 6e9);
    let s2 = -mb.normalized_conductivity.im;
    let s1 = mb.normalized_conductivity.re;
    assert!((s2 - s2_ref).abs() / s2_ref < 0.02, "s2={s2} ref={s2_ref}");
    assert!(
        s1 < 1e-6 * s2,
        "expected exponentially suppressed sigma_1 at 50 mK, got {s1}"
    );
    assert!(mb.sheet_kinetic_inductance.into_base() > 0.0);
    assert!(mb.quasiparticle_q > 1e6);

    // Pair-breaking onset above 2 Delta / h (~88 GHz for Al): sigma_1 jumps to O(1)!
    let f_gap = Frequency::from_base(2.5 * delta / h);
    let mb_pb = MattisBardeenSurface::evaluate(&al, f_gap, t_cold).unwrap();
    assert!(
        mb_pb.normalized_conductivity.re > 0.1,
        "expected strong pair-breaking sigma_1 above 2 Delta, got {}",
        mb_pb.normalized_conductivity.re
    );

    // Above T_c: recovers normal state sigma_1/sigma_n = 1, sigma_2 = 0.
    let mb_norm =
        MattisBardeenSurface::evaluate(&al, f_ghz, ThermodynamicTemperature::from_base(2.0))
            .unwrap();
    assert!((mb_norm.normalized_conductivity.re - 1.0).abs() < 1e-12);
    assert!(mb_norm.normalized_conductivity.im.abs() < 1e-12);
}

#[test]
fn tls_loss_saturates_with_photon_number_and_shifts_frequency_with_temperature() {
    let tls = TlsLossSpec {
        filling_loss_product: Dimensionless::from_base(1e-5),
        critical_photons: 10.0,
        saturation_exponent: Dimensionless::from_base(0.8),
    };
    let f = Frequency::from_base(6e9);
    let t_cold = ThermodynamicTemperature::from_base(0.015);
    let t_warm = ThermodynamicTemperature::from_base(0.5);

    // Single-photon loss at 15 mK (h f >> 2 k_B T => tanh ~ 1) is near F tan delta_0.
    let tan_low_p = tls.loss_tangent(f, t_cold, 0.0).unwrap().into_base();
    assert!((tan_low_p - 1e-5).abs() / 1e-5 < 1e-3);

    // High drive power saturates TLS -> Q_TLS rises sharply.
    let q_low_p = tls.quality_factor(f, t_cold, 1.0).unwrap();
    let q_high_p = tls.quality_factor(f, t_cold, 1e5).unwrap();
    assert!(q_high_p > 10.0 * q_low_p);

    // Thermal saturation at 0.5 K reduces loss tangent compared to 15 mK.
    let tan_warm = tls.loss_tangent(f, t_warm, 0.0).unwrap().into_base();
    assert!(tan_warm < tan_low_p);

    // Dispersive TLS frequency shift exhibits characteristic temperature dependence (log + digamma).
    let df_15mk = tls
        .fractional_frequency_shift(f, t_cold)
        .unwrap()
        .into_base();
    let df_500mk = tls
        .fractional_frequency_shift(f, t_warm)
        .unwrap()
        .into_base();
    assert!(df_15mk.is_finite() && df_500mk.is_finite());
    assert!(
        df_500mk > df_15mk,
        "TLS frequency shift increases from 15 mK to 500 mK"
    );
}
