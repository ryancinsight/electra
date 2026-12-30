//! Round-9 bug-hunt regression tests for `electra-ac` (#390):
//! - R9-5: `LadderAcousticFilter::to_touchstone_2p` validates `stages`, `z0`, and frequency grid.

use electra_ac::mems::{
    AcousticResonator, AcousticResonatorKind, LadderAcousticFilter, RfMemsError,
};
use electra_ac::touchstone::TouchstoneError;
use electra_ac::{Capacitance, Dimensionless, ElectricalImpedance, Frequency};

fn sample_filter(stages: usize) -> LadderAcousticFilter {
    let series_resonator = AcousticResonator {
        kind: AcousticResonatorKind::Fbar,
        series_frequency: Frequency::from_base(2.45e9),
        parallel_frequency: Frequency::from_base(2.50e9),
        clamped_capacitance: Capacitance::from_base(1.5e-12),
        quality_factor: Dimensionless::from_base(1500.0),
        electrode_resistance: ElectricalImpedance::from_base(1.0),
    }
    .new()
    .unwrap();
    let shunt_resonator = AcousticResonator {
        kind: AcousticResonatorKind::Fbar,
        series_frequency: Frequency::from_base(2.40e9),
        parallel_frequency: Frequency::from_base(2.45e9),
        clamped_capacitance: Capacitance::from_base(1.5e-12),
        quality_factor: Dimensionless::from_base(1500.0),
        electrode_resistance: ElectricalImpedance::from_base(1.0),
    }
    .new()
    .unwrap();
    LadderAcousticFilter {
        series_resonator,
        shunt_resonator,
        stages,
    }
}

#[test]
fn r9_5_ladder_acoustic_filter_to_touchstone_2p_validates_inputs() {
    let z0 = ElectricalImpedance::from_base(50.0);
    let good_freqs = [
        Frequency::from_base(2.35e9),
        Frequency::from_base(2.45e9),
        Frequency::from_base(2.55e9),
    ];

    // Invalid stages == 0 rejected even with empty frequencies.
    let zero_stage = sample_filter(0);
    assert_eq!(
        zero_stage.to_touchstone_2p(&[], z0),
        Err(RfMemsError::InvalidParameter)
    );
    assert_eq!(
        zero_stage.to_touchstone_2p(&good_freqs, z0),
        Err(RfMemsError::InvalidParameter)
    );

    // Invalid z0 (zero, negative, NaN, inf) rejected even with empty frequencies.
    let f = sample_filter(2);
    for bad_z0 in [0.0, -50.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            f.to_touchstone_2p(&[], ElectricalImpedance::from_base(bad_z0)),
            Err(RfMemsError::InvalidParameter),
            "expected InvalidParameter for z0={bad_z0}"
        );
    }

    // Empty frequency grid rejected.
    assert_eq!(
        f.to_touchstone_2p(&[], z0),
        Err(RfMemsError::Touchstone(TouchstoneError::Empty))
    );

    // Zero, negative, NaN, or infinite frequencies rejected.
    for bad_f in [0.0, -1.0e9, f64::NAN, f64::INFINITY] {
        assert_eq!(
            f.to_touchstone_2p(&[Frequency::from_base(bad_f)], z0),
            Err(RfMemsError::Touchstone(TouchstoneError::NegativeFrequency)),
            "expected NegativeFrequency for f={bad_f}"
        );
    }

    // Duplicate and decreasing frequency grids rejected.
    assert_eq!(
        f.to_touchstone_2p(
            &[Frequency::from_base(2.4e9), Frequency::from_base(2.4e9)],
            z0
        ),
        Err(RfMemsError::Touchstone(
            TouchstoneError::NonIncreasingFrequency
        ))
    );
    assert_eq!(
        f.to_touchstone_2p(
            &[Frequency::from_base(2.5e9), Frequency::from_base(2.4e9)],
            z0
        ),
        Err(RfMemsError::Touchstone(
            TouchstoneError::NonIncreasingFrequency
        ))
    );

    // Valid grid exports cleanly and matches `s_parameters`.
    let ts = f.to_touchstone_2p(&good_freqs, z0).unwrap();
    assert_eq!(ts.points.len(), good_freqs.len());
    for (idx, &freq) in good_freqs.iter().enumerate() {
        let [s11, s21, s12, s22] = f.s_parameters(freq, z0).unwrap();
        assert_eq!(ts.points[idx].0, freq);
        assert_eq!(ts.points[idx].1, [[s11, s12], [s21, s22]]);
    }
}
