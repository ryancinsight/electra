//! Regression tests for Round 18 `electra-ac` numerical guards (R17-10/11/12 + CoaxCable).

use aequitas::systems::si::quantities::{Area, ElectricalConductivity, Force};
use electra_ac::conductor::{Metal, RoundWire, Tube};
use electra_ac::dielectric::DielectricLoss;
use electra_ac::interconnect::CoaxCable;
use electra_ac::pdn::{
    BankError, CapacitorBank, CapacitorBranch, DissipativeCapacitor, SeriesCapacitor,
};
use electra_ac::piezo::{ElectromechanicalBvd, ForceFactor, MechanicalMode, MotionalBranch};
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricPotential, ElectricalImpedance, Frequency,
    Inductance, Length, Permittivity,
};

#[derive(Clone, Copy)]
struct NonFiniteBranch(Complex64);

impl CapacitorBranch for NonFiniteBranch {
    fn impedance(self, _frequency: Frequency) -> Result<ElectricalImpedance<Complex64>, BankError> {
        Ok(ElectricalImpedance::from_base(self.0))
    }
}

fn motional(r: f64, l: f64, c: f64) -> MotionalBranch {
    MotionalBranch {
        resistance: ElectricalImpedance::from_base(r),
        inductance: Inductance::from_base(l),
        capacitance: Capacitance::from_base(c),
    }
}

#[test]
fn r17_10_dissipative_capacitor_and_single_branch_bank_reject_non_finite_impedance() {
    // SeriesCapacitor::impedance succeeds (1/(2*pi*1*1e-304) ≈ 1.59e303 is finite),
    // while adding dielectric loss resistance to f64::MAX overflows to +inf -> DynamicRange.
    let cap = SeriesCapacitor::new(
        Capacitance::from_base(1e-304),
        ElectricalImpedance::from_base(f64::MAX),
        Inductance::from_base(0.0),
    )
    .unwrap();
    let loss = DielectricLoss::new(
        Dimensionless::from_base(0.015),
        Frequency::from_base(1e3),
        [Frequency::from_base(1.0), Frequency::from_base(1e10)],
    )
    .unwrap();
    let diss = DissipativeCapacitor::new(cap, loss);
    assert!(cap.impedance(Frequency::from_base(1.0)).is_ok());
    assert!(matches!(
        diss.impedance(Frequency::from_base(1.0)),
        Err(BankError::DynamicRange)
    ));

    // Single-branch fast path in CapacitorBank::at must reject non-finite branch outputs.
    let nan_branch = [NonFiniteBranch(Complex64::new(f64::NAN, 0.0))];
    assert!(matches!(
        CapacitorBank::of(&nan_branch).at(Frequency::from_base(1e3)),
        Err(BankError::DynamicRange)
    ));
    let inf_branch = [NonFiniteBranch(Complex64::new(0.0, f64::INFINITY))];
    assert!(matches!(
        CapacitorBank::of(&inf_branch).at(Frequency::from_base(1e3)),
        Err(BankError::DynamicRange)
    ));
}

#[test]
fn r17_12_mechanical_mode_and_bvd_evaluate_handle_overflow_and_extreme_scales() {
    let mode = MechanicalMode::from_motional_branch(
        motional(10.0, 1e-2, 1e-10),
        ForceFactor::from_base(1e-2),
        Area::from_base(1e-4),
    )
    .unwrap();

    // Frequency near f64::MAX causes omega = TAU * f to overflow -> DynamicRange.
    assert!(matches!(
        mode.mechanical_impedance(Frequency::from_base(f64::MAX)),
        Err(BankError::DynamicRange)
    ));

    // Extreme mass * omega overflow -> DynamicRange.
    let heavy = MechanicalMode::from_motional_branch(
        motional(1.0, 1e200, 1.0),
        ForceFactor::from_base(1.0),
        Area::from_base(1.0),
    )
    .unwrap();
    assert!(matches!(
        heavy.mechanical_impedance(Frequency::from_base(1e150)),
        Err(BankError::DynamicRange)
    ));

    // BVD evaluate: omega overflow returns DynamicRange.
    let bvd = ElectromechanicalBvd::new(Capacitance::from_base(1e-9), [mode]).unwrap();
    assert!(matches!(
        bvd.evaluate(
            Frequency::from_base(f64::MAX),
            ElectricPotential::from_base(Complex64::new(1.0, 0.0)),
            &[Force::from_base(Complex64::new(0.0, 0.0))],
        ),
        Err(BankError::DynamicRange)
    ));

    // Small |z_m| ~ 1e-200 where z_m.norm_sqr() underflowed to 0.0 must SUCCEED with scaled division!
    // Lm = 1, Rm = 1, Cm = 1, eta = 1e-100 -> m = 1e-200, b = 1e-200, k = 1e-200.
    let tiny_mode = MechanicalMode::from_motional_branch(
        motional(1.0, 1.0, 1.0),
        ForceFactor::from_base(1e-100),
        Area::from_base(1e-4),
    )
    .unwrap();
    let tiny_bvd = ElectromechanicalBvd::new(Capacitance::from_base(1e-12), [tiny_mode]).unwrap();
    let f_res = tiny_mode.resonant_frequency();
    // At resonance, z_m = b = 1e-200 + j0, so z_m.norm_sqr() == 0.0 in f64!
    // With V = 1e-100 V, drive = V * eta = 1e-200 N -> vel = 1.0 m/s (completely finite!).
    let pt_tiny = tiny_bvd
        .evaluate(
            f_res,
            ElectricPotential::from_base(Complex64::new(1e-100, 0.0)),
            &[Force::from_base(Complex64::new(0.0, 0.0))],
        )
        .expect("tiny z_m with scaled division must not fail with underflow");
    let v_tiny = pt_tiny.modal_velocities[0].into_base();
    assert!(v_tiny.re.is_finite() && v_tiny.im.is_finite());
    assert!(
        (v_tiny.re - 1.0).abs() < 1e-12,
        "expected vel ≈ 1.0, got {v_tiny:?}"
    );

    // Huge |z_m| ~ 1e200 where z_m.norm_sqr() overflowed to inf must SUCCEED with scaled division!
    // Lm = 1, Rm = 1, Cm = 1, eta = 1e100 -> m = 1e200, b = 1e200, k = 1e200.
    let huge_mode = MechanicalMode::from_motional_branch(
        motional(1.0, 1.0, 1.0),
        ForceFactor::from_base(1e100),
        Area::from_base(1e-4),
    )
    .unwrap();
    let huge_bvd = ElectromechanicalBvd::new(Capacitance::from_base(1e-12), [huge_mode]).unwrap();
    let f_huge = huge_mode.resonant_frequency();
    // With V = 1e100 V, drive = V * eta = 1e200 N -> vel = 1.0 m/s, i_total += vel * eta = 1e100.
    let pt_huge = huge_bvd
        .evaluate(
            f_huge,
            ElectricPotential::from_base(Complex64::new(1e100, 0.0)),
            &[Force::from_base(Complex64::new(0.0, 0.0))],
        )
        .expect("huge z_m with scaled division must not NaN");
    let v_huge = pt_huge.modal_velocities[0].into_base();
    assert!(v_huge.re.is_finite() && v_huge.im.is_finite());
    assert!(
        (v_huge.re - 1.0).abs() < 1e-12,
        "expected vel ≈ 1.0, got {v_huge:?}"
    );

    // Overflowing terminal current (vel * eta > f64::MAX) must return DynamicRange.
    assert!(matches!(
        huge_bvd.evaluate(
            f_huge,
            ElectricPotential::from_base(Complex64::new(1e250, 0.0)),
            &[Force::from_base(Complex64::new(0.0, 0.0))],
        ),
        Err(BankError::DynamicRange)
    ));
}

#[test]
fn coax_cable_coefficients_rejects_non_finite_outputs() {
    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    let mm = |v: f64| Length::from_base(v * 1e-3);
    let loss = DielectricLoss::new(
        Dimensionless::from_base(0.01),
        Frequency::from_base(1e6),
        [Frequency::from_base(1.0), Frequency::from_base(1e12)],
    )
    .unwrap();
    let cable = CoaxCable::new(
        RoundWire::new(mm(0.455), copper).unwrap(),
        Tube::new(mm(1.475), mm(0.1), copper).unwrap(),
        Permittivity::from_base(2.25 * 8.854e-12),
        loss,
    )
    .unwrap();

    // Valid midband frequency returns finite coefficients.
    let ok = cable.coefficients(Frequency::from_base(1e6)).unwrap();
    assert!(ok.resistance.into_base().is_finite());
    assert!(ok.inductance.into_base().is_finite());
    assert!(ok.conductance.into_base().is_finite());
    assert!(ok.capacitance.into_base().is_finite());

    // Extreme frequency where TAU * f overflows or conductance overflows returns None.
    assert!(cable.coefficients(Frequency::from_base(f64::MAX)).is_none());
    assert!(cable.coefficients(Frequency::from_base(1e307)).is_none());
}
