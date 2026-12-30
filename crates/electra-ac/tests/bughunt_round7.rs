//! Round-7 bug hunt regression tests for `electra-ac` (`R7-12`).

use aequitas::systems::si::quantities::{
    Capacitance, DampingCoefficient, Dimensionless, ElectricalImpedance, Frequency, Length, Mass,
    MassDensity, SpringStiffness, Velocity,
};
use electra_ac::mems::{
    AcousticMedium, AcousticResonator, AcousticResonatorKind, ArrayElement, ArrayError,
    LadderAcousticFilter, RfMemsError, TransducerArray,
};

fn sample_element(x_m: f64, y_m: f64, radius_m: f64) -> ArrayElement {
    ArrayElement {
        x: Length::from_base(x_m),
        y: Length::from_base(y_m),
        radius: Length::from_base(radius_m),
        clamped_capacitance: Capacitance::from_base(5e-12),
        transformer_ratio_n_per_v: 1e-3,
        mechanical_mass: Mass::from_base(1e-9),
        mechanical_stiffness: SpringStiffness::from_base(1e4),
        mechanical_damping: DampingCoefficient::from_base(1e-5),
    }
}

/// R7-12 (#368): `LadderAcousticFilter::s_parameters` rejects `NaN`/`+inf` `z0`;
/// `TransducerArray` rejects overlapping disks, avoids `0/0` at ultra-low `kd`, and validates
/// strictly increasing frequencies in `to_touchstone_np`.
#[test]
fn r7_12_rf_mems_z0_and_array_overlap_small_kd_monotonic_freq() {
    let res = AcousticResonator {
        kind: AcousticResonatorKind::Fbar,
        series_frequency: Frequency::from_base(2.0e9),
        parallel_frequency: Frequency::from_base(2.06e9),
        clamped_capacitance: Capacitance::from_base(2e-12),
        quality_factor: Dimensionless::from_base(1200.0),
        electrode_resistance: ElectricalImpedance::from_base(0.5),
    };
    let filter = LadderAcousticFilter {
        series_resonator: res,
        shunt_resonator: res,
        stages: 1,
    };
    for bad_z0 in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -50.0] {
        assert_eq!(
            filter.s_parameters(
                Frequency::from_base(2.0e9),
                ElectricalImpedance::from_base(bad_z0),
            ),
            Err(RfMemsError::InvalidParameter),
            "z0={bad_z0} must be rejected"
        );
    }

    let water = AcousticMedium {
        density: MassDensity::from_base(1000.0),
        sound_speed: Velocity::from_base(1500.0),
    };

    // Overlapping disks (d = 150 um < a_1 + a_2 = 200 um) must be rejected.
    let overlapping = TransducerArray::new(
        vec![
            sample_element(0.0, 0.0, 100e-6),
            sample_element(150e-6, 0.0, 100e-6),
        ],
        water,
    );
    assert!(matches!(overlapping, Err(ArrayError::InvalidGeometry)));

    // Tangent (non-overlapping) disks (d = 200 um == a_1 + a_2) are valid.
    let arr = TransducerArray::new(
        vec![
            sample_element(0.0, 0.0, 100e-6),
            sample_element(200e-6, 0.0, 100e-6),
        ],
        water,
    )
    .expect("tangent disks are valid");

    // Ultra-low frequency where kd ~ 1e-18 must remain finite (no 0/0 underflow).
    let low = arr
        .evaluate(Frequency::from_base(1e-12))
        .expect("ultra-low frequency evaluation succeeds");
    assert!(
        low.z_rad_mech
            .iter()
            .all(|z| z.re.is_finite() && z.im.is_finite()),
        "z_rad_mech must be finite at tiny kd: {:?}",
        low.z_rad_mech
    );

    // `to_touchstone_np` must reject empty, duplicate, and descending frequency grids.
    let z0 = ElectricalImpedance::from_base(50.0);
    assert_eq!(
        arr.to_touchstone_np(&[], z0).unwrap_err(),
        ArrayError::InvalidFluid
    );
    assert_eq!(
        arr.to_touchstone_np(&[Frequency::from_base(1e6), Frequency::from_base(1e6)], z0)
            .unwrap_err(),
        ArrayError::InvalidFluid
    );
    assert_eq!(
        arr.to_touchstone_np(&[Frequency::from_base(2e6), Frequency::from_base(1e6)], z0)
            .unwrap_err(),
        ArrayError::InvalidFluid
    );
    let ts = arr
        .to_touchstone_np(&[Frequency::from_base(1e6), Frequency::from_base(2e6)], z0)
        .expect("strictly increasing frequencies succeed");
    assert_eq!(ts.points.len(), 2);
}
