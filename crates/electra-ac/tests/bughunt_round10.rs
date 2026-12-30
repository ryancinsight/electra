//! Regression tests for Round-10 bug hunt in `electra-ac` (R10-2, R10-14).
use aequitas::systems::si::levels::{Decibel, PowerLevel};
use aequitas::systems::si::quantities::{
    Angle, Capacitance, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, ThermodynamicTemperature,
};
use electra_ac::components::{
    BalunTopology, CapacitorSpec, CapacitorTechnology, ChokeSpec, CommonModeChoke, MagneticsError,
    RealCapacitor, RfBalun,
};
use electra_ac::pdn::CapacitorBranch;

#[test]
fn r10_2_real_capacitor_dc_limit_bounded_by_leakage_plus_esr() {
    let mut spec = CapacitorSpec::preset(
        CapacitorTechnology::X7r,
        Capacitance::from_base(10e-6),
        ElectricalImpedance::from_base(0.05),
        Inductance::from_base(1e-9),
        ElectricPotential::from_base(25.0),
    );
    spec.loss_tangent = Dimensionless::from_base(0.025);
    spec.leakage_resistance = ElectricalImpedance::from_base(1e6);

    let cap = RealCapacitor::new(
        spec,
        ElectricPotential::from_base(0.0),
        ThermodynamicTemperature::from_base(298.15),
    )
    .unwrap();

    // Very low frequency: previously r_diel = tan_d/(w C) was outside the R_leak shunt, causing
    // Re(Z) to diverge as 1/f (~4e9 Ohm at 1e-7 Hz) instead of approaching R_leak + ESR (~1e6 Ohm).
    let z_low = cap
        .impedance(Frequency::from_base(1e-7))
        .unwrap()
        .into_base();
    let expected_dc = 1e6 + cap.effective_esr().into_base();
    assert!(
        (z_low.re - expected_dc).abs() / expected_dc < 1e-4,
        "Re(Z(1e-7 Hz)) = {}, expected ~{expected_dc}",
        z_low.re
    );
    assert!(z_low.im.abs() < 1e3, "Im(Z(1e-7 Hz)) = {}", z_low.im);

    // Extremely tiny frequency (would overflow 1/(w C) if computed via z_cap inversion):
    let z_tiny = cap
        .impedance(Frequency::from_base(1e-300))
        .unwrap()
        .into_base();
    assert!(z_tiny.re.is_finite() && z_tiny.im.is_finite());
    assert!((z_tiny.re - expected_dc).abs() / expected_dc < 1e-12);

    // Infinite leakage resistance preserves exact series dielectric loss `tan(delta)/(w C) + ESR`.
    spec.leakage_resistance = ElectricalImpedance::from_base(f64::INFINITY);
    let cap_inf = RealCapacitor::new(
        spec,
        ElectricPotential::from_base(0.0),
        ThermodynamicTemperature::from_base(298.15),
    )
    .unwrap();
    let f = 1e3;
    let z_inf = cap_inf
        .impedance(Frequency::from_base(f))
        .unwrap()
        .into_base();
    let wc = std::f64::consts::TAU * f * cap_inf.effective_capacitance().into_base();
    let expected_re = cap_inf.effective_esr().into_base() + 0.025 / wc;
    assert!((z_inf.re - expected_re).abs() / expected_re < 1e-12);
}

#[test]
fn r10_14_magnetics_touchstone_validates_grid_and_balun_fields() {
    let choke = CommonModeChoke::new(ChokeSpec {
        cm_inductance: Inductance::from_base(1e-3),
        leakage_inductance: Inductance::from_base(1e-6),
        r_dc: ElectricalImpedance::from_base(0.2),
        r_core: ElectricalImpedance::from_base(2e3),
        interwinding_c: Capacitance::from_base(5e-12),
    })
    .unwrap();
    let z0 = ElectricalImpedance::from_base(50.0);
    let hz = Frequency::from_base;

    // Empty, negative, non-finite, duplicate, and decreasing grids must be rejected.
    for bad_grid in [
        vec![],
        vec![hz(-1.0)],
        vec![hz(f64::NAN)],
        vec![hz(f64::INFINITY)],
        vec![hz(1e6), hz(1e6)],
        vec![hz(2e6), hz(1e6)],
    ] {
        assert_eq!(
            choke.to_touchstone_4p(&bad_grid, z0),
            Err(MagneticsError::InvalidOperatingPoint),
            "choke grid {bad_grid:?}"
        );
    }

    // Valid strictly increasing grid starting at DC (0 Hz) succeeds.
    assert!(
        choke
            .to_touchstone_4p(&[hz(0.0), hz(1e6), hz(1e7)], z0)
            .is_ok()
    );

    let valid_balun = RfBalun::new(
        BalunTopology::Ratio1To1Guanella,
        PowerLevel::from_unit::<Decibel>(0.5),
        PowerLevel::from_unit::<Decibel>(0.1),
        Angle::from_base(0.01),
    )
    .unwrap();
    for bad_grid in [
        vec![],
        vec![hz(-10.0)],
        vec![hz(f64::NAN)],
        vec![hz(f64::INFINITY)],
        vec![hz(1e6), hz(1e6)],
        vec![hz(1e7), hz(1e6)],
    ] {
        assert_eq!(
            valid_balun.to_touchstone_3p(&bad_grid, z0),
            Err(MagneticsError::InvalidOperatingPoint),
            "balun grid {bad_grid:?}"
        );
    }

    // Public-field struct literals with invalid balun parameters must be rejected.
    let good_grid = [hz(1e6), hz(1e7)];
    for bad_balun in [
        RfBalun {
            topology: BalunTopology::Ratio1To1Guanella,
            insertion_loss: PowerLevel::from_unit::<Decibel>(-1.0),
            amplitude_imbalance: PowerLevel::from_unit::<Decibel>(0.0),
            phase_imbalance: Angle::from_base(0.0),
        },
        RfBalun {
            topology: BalunTopology::Ratio1To1Guanella,
            insertion_loss: PowerLevel::from_unit::<Decibel>(f64::NAN),
            amplitude_imbalance: PowerLevel::from_unit::<Decibel>(0.0),
            phase_imbalance: Angle::from_base(0.0),
        },
        RfBalun {
            topology: BalunTopology::Ratio1To4Ruthroff,
            insertion_loss: PowerLevel::from_unit::<Decibel>(0.5),
            amplitude_imbalance: PowerLevel::from_unit::<Decibel>(f64::INFINITY),
            phase_imbalance: Angle::from_base(0.0),
        },
        RfBalun {
            topology: BalunTopology::Ratio1To4Ruthroff,
            insertion_loss: PowerLevel::from_unit::<Decibel>(0.5),
            amplitude_imbalance: PowerLevel::from_unit::<Decibel>(0.0),
            phase_imbalance: Angle::from_base(f64::NAN),
        },
    ] {
        assert_eq!(
            bad_balun.to_touchstone_3p(&good_grid, z0),
            Err(MagneticsError::InvalidParameter),
            "balun {bad_balun:?}"
        );
    }
}
