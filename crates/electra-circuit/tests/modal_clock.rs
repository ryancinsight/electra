//! Positive step lengths must advance the stored clock before any physics or commit.
use aequitas::systems::si::quantities::{
    AngularFrequency, Area, Capacitance, Dimensionless, ElectricPotential, Force, Mass, Time,
};
use electra_ac::piezo::ForceFactor;
use electra_circuit::{
    Instant,
    piezo::{
        ElementDrive, FixedModalElement, ModalElement, ModalError, ModalModeEntry, ModalPiezoArray,
        ModalTable, RadiationImpedanceChannel,
    },
};
fn table() -> std::sync::Arc<ModalTable> {
    ModalTable::new(
        Capacitance::from_base(1.),
        vec![ModalModeEntry {
            mode_shape_id: "one".into(),
            angular_frequency: AngularFrequency::from_base(1.),
            damping_ratio: Dimensionless::from_base(0.),
            modal_mass: Mass::from_base(1.),
            force_factor: ForceFactor::from_base(1.),
            effective_area: Area::from_base(1.),
        }],
    )
    .unwrap()
    .into_shared()
}

// At t=1 the low bit is even, so 1 + half an ulp rounds down.
// The adjacent larger step rounds to the very next instant.
fn steps() -> [Time; 3] {
    let tie = f64::EPSILON / 2.;
    [tie.next_down(), tie, tie.next_up()].map(Time::from_base)
}
fn next() -> Instant {
    Instant::new(Time::from_base(1.0_f64.next_up())).unwrap()
}

#[test]
fn dynamic_clock() {
    let mut el = ModalElement::new(table());
    let f = [Force::default()];
    let drive = ElectricPotential::from_base(1.);
    el.step_forces(Time::from_base(1.), ElectricPotential::default(), &f, None)
        .unwrap();
    let before = el.state().clone();
    let [below, tie, above] = steps();
    for dt in [below, tie] {
        assert!(matches!(
            el.step_forces(dt, drive, &f, None),
            Err(ModalError::InvalidStep(_))
        ));
        assert_eq!(el.state(), &before);
        assert!(matches!(
            el.norton_companion(dt, &f, None),
            Err(ModalError::InvalidStep(_))
        ));
    }
    let out = el.step_forces(above, drive, &f, None).unwrap();
    assert_eq!(out.time, next());
    assert!(out.surface_velocity.into_base() > 0.);
}
#[test]
fn fixed_clock() {
    let mut el = FixedModalElement::<1>::from_table(&table()).unwrap();
    let f = [Force::default()];
    let drive = ElectricPotential::from_base(1.);
    el.step_forces(Time::from_base(1.), ElectricPotential::default(), &f, None)
        .unwrap();
    let before = *el.state();
    let [below, tie, above] = steps();
    for dt in [below, tie] {
        assert!(matches!(
            el.step_forces(dt, drive, &f, None),
            Err(ModalError::InvalidStep(_))
        ));
        assert_eq!(el.state(), &before);
    }
    let out = el.step_forces(above, drive, &f, None).unwrap();
    assert_eq!(out.time, next());
    assert!(out.surface_velocity.into_base() > 0.);
}
#[test]
fn array_clock() {
    let mut array = ModalPiezoArray::new(
        table(),
        vec![ElementDrive::Constant(ElectricPotential::default())],
    )
    .unwrap();
    let mut ch =
        RadiationImpedanceChannel::new(1, 1, vec![Mass::default()], vec![1.], vec![0.]).unwrap();
    let mut ws = array.workspace();
    let initial = array
        .step_into(Time::from_base(1.), &mut ch, &mut ws)
        .unwrap();
    array.drives_mut()[0] = ElementDrive::Constant(ElectricPotential::from_base(1.));
    let before = array.elements()[0].state().clone();
    let [below, tie, above] = steps();
    for dt in [below, tie] {
        assert!(matches!(
            array.step_into(dt, &mut ch, &mut ws),
            Err(ModalError::InvalidStep(_))
        ));
        assert_eq!(array.elements()[0].state(), &before);
        assert_eq!(ch.committed_time(), Some(initial.time));
    }
    let result = array.step_into(above, &mut ch, &mut ws).unwrap();
    assert_eq!(result.time, next());
    assert_eq!(ch.committed_time(), Some(next()));
    assert!(array.elements()[0].state().velocity(0).into_base() > 0.);
}
