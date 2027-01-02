//! Regression values from a separate 60-digit decimal calculation using
//! forward-model bisection for IPC width and numerical minimization for Paschen.
use aequitas::systems::si::{
    levels::{AmplitudeLevel, Decibel},
    quantities::*,
    units::{ElectronVolt, Millimeter, StandardAtmosphere},
};
use electra_board::{
    geom::{GridSpec, Nm},
    place::{Component, FootprintDef, Role},
};
use electra_board_field::{
    ampacity::*,
    dielectric::*,
    pdn_budget::*,
    pipeline::{density_potential, role_footprint_dissipation},
    si_emi::*,
    thermal::{HeatTransferCoefficient, power_source, solve_board},
    validate::{Bound, Check, PhysicsReport},
};

fn close(x: f64, y: f64) {
    assert!(
        (x - y).abs() <= y.abs() * 2e-13,
        "got {x:e}, expected {y:e}"
    );
}
fn mm(x: f64) -> Length {
    Length::from_unit::<Millimeter>(x)
}
fn db(level: AmplitudeLevel) -> f64 {
    level.square_law_power().in_unit::<Decibel>()
}

#[test]
fn one_interior_cell_separates_area_and_heat() {
    let spec = GridSpec::cover(Nm::from_mm(10.), Nm::from_mm(10.), Nm::from_mm(5.), 2).unwrap();
    let mut part = Component::default();
    part.placement.pos = spec.point_of(1, 1);
    let lib = [FootprintDef::new(
        "R",
        (Nm::from_mm(4.), Nm::from_mm(4.)),
        Role::Passive,
        vec![],
    )];
    let parts = [part];
    let field: Vec<Dimensionless> = density_potential(spec, &parts, &lib);
    // Exactly one unknown. The 16 units of area weight act only on the centre.
    close(field[4].into_base(), 124.513_618_677_042_8);
    assert_eq!(field.iter().filter(|x| x.into_base() != 0.).count(), 1);
    assert!(
        power_source(spec, &parts, &lib, role_footprint_dissipation, mm(1.6))
            .iter()
            .all(|q| q.into_base() == 0.)
    );
    let heat = |p| {
        solve_board(
            spec,
            &parts,
            &lib,
            |_| Power::from_base(p),
            ThermalConductivity::from_base(20.),
            mm(1.6),
            HeatTransferCoefficient::from_base(10.),
            150,
        )
        .peak()
        .into_base()
    };
    close(heat(2.), 15.564_202_334_630_35);
    close(heat(4.), 2. * heat(2.));
    let mut half = lib.clone();
    half[0].courtyard.1 = Nm::from_mm(2.);
    close(
        density_potential(spec, &parts, &half)[4].into_base(),
        field[4].into_base() / 2.,
    );
    let both = [parts[0].clone(), parts[0].clone()];
    close(
        density_potential(spec, &both, &lib)[4].into_base(),
        field[4].into_base() * 2.,
    );
    let mut bad = parts[0].clone();
    bad.fp = 10;
    assert!(
        density_potential(spec, &[bad], &lib)
            .iter()
            .all(|x| x.into_base() == 0.)
    );
    assert!(density_potential(GridSpec { nx: 0, ..spec }, &parts, &lib).is_empty());
    assert!(
        density_potential(GridSpec { ny: 2, ..spec }, &parts, &lib)
            .iter()
            .all(|x| x.into_base() == 0.)
    );
}

#[test]
fn copper_and_nonisothermal_activation() {
    let foil = CopperWeight::from_oz_per_ft2(1.);
    let width = |inner| {
        ipc2221_min_width(
            ElectricCurrent::from_base(1.),
            TemperatureDifference::from_base(10.),
            foil,
            inner,
        )
    };
    close(width(false).into_base(), 0.000_302_112_880_148_438_8);
    close(width(true).into_base(), 0.000_785_928_482_810_401_6);
    let j: CurrentDensity = current_density(ElectricCurrent::from_base(2.), mm(0.25), foil);
    close(j.into_base(), 229_885_057.471_264_36);
    let lifetime = black_mttf_relative(
        j,
        ThermodynamicTemperature::from_base(300.),
        j * 0.5,
        ThermodynamicTemperature::from_base(330.),
        2.,
        Energy::from_unit::<ElectronVolt>(0.9),
    );
    close(lifetime.into_base(), 0.168_878_760_080_396_56);
    assert!(
        current_density(ElectricCurrent::from_base(1.), mm(0.), foil)
            .into_base()
            .is_infinite()
    );
    assert_eq!(
        copper_thickness(CopperWeight::from_oz_per_ft2(f64::NAN)),
        Length::default()
    );
}

#[test]
fn paschen_in_si_and_atmospheres() {
    let pd = Pressure::from_base(1000.) * mm(1.);
    close(paschen_breakdown(pd).into_base(), 307.225_573_507_514_36);
    close(
        paschen_breakdown(
            Pressure::from_unit::<StandardAtmosphere>(1.) * Length::from_base(1. / 101325.),
        )
        .into_base(),
        307.225_573_507_514_36,
    );
    let (v, minimum) = paschen_min_air();
    close(minimum.into_base(), 1.115_037_027_519_245_4);
    close(v.into_base(), 305.266_490_435_567_4);
    assert!(paschen_breakdown(pd * 0.1).into_base().is_infinite());
    close(
        ipc2221_min_spacing(ElectricPotential::from_base(-501.)).into_base(),
        0.002505,
    );
}

#[test]
fn amplitude_and_pdn_references() {
    let v = ElectricPotential::from_base;
    let z = ElectricalImpedance::from_base;
    close(db(channel_operating_margin(v(10.), v(1.))), 20.);
    close(db(channel_operating_margin(v(1.), v(10.))), -20.);
    close(db(return_loss(z(50.), z(75.))), 13.979_400_086_720_377);
    assert_eq!(db(return_loss(z(50.), z(50.))), f64::INFINITY);
    assert_eq!(
        db(channel_operating_margin(v(0.), v(1.))),
        f64::NEG_INFINITY
    );
    let area: Area = mm(10.) * mm(10.);
    close(
        db(radiated_emi(
            Frequency::from_base(2e6),
            area,
            ElectricCurrent::from_base(1.5),
            Length::from_base(3.),
        )),
        8.411_380_587_898_853,
    );
    let rise: TimePerLength = risetime_degradation(
        mm(0.3),
        mm(1.),
        Dimensionless::from_base(4.3),
        Dimensionless::from_base(0.02),
        Frequency::from_base(1e9),
        CopperWeight::from_oz_per_ft2(1.),
    );
    // 70-digit reference at w/h=0.3. With filling (1+1/√41)/2,
    // αc = 0.1065543506794931/m, αd = 0.3055251240761254/m.
    // The previous value assumed the whole field traversed dielectric.
    close(rise.into_base(), 1.442_278_161_644_664_8e-10);
    let c = Capacitance::from_base(100e-9);
    let l = Inductance::from_base(0.5e-9);
    close(
        self_resonant_frequency(l, c).into_base(),
        22_507_907.903_927_65,
    );
    let distance = |esl| max_decoupling_distance(c, Frequency::from_base(10e6), l / mm(1.), esl);
    close(distance(l).into_base(), 0.004_066_059_182_116_889);
    assert_eq!(distance(l * 10.), Length::default());
}

#[test]
fn typed_checks_compare_before_display() {
    let b = Bound::lower("margin", mm(0.25), Length::from_base(0.0005));
    let margin: Length = b.margin();
    close(margin.into_base(), -0.00025);
    let check = Check::Length(b);
    assert_eq!(check.readout().unit, "mm");
    close(check.readout().margin, -0.25);
    assert!(!PhysicsReport::new(vec![check]).all_pass);
    assert!(!Bound::upper("NaN", mm(f64::NAN), mm(0.)).passes());
    let count = Bound::upper("vias", usize::MAX, usize::MAX - 1);
    assert!(!count.passes());
    assert_eq!(count.margin(), -1);
}

#[test]
fn substrate_filling_survives_next_permittivity_above_vacuum() {
    let loss = |er, delta| {
        risetime_degradation(
            mm(0.3),
            mm(1.),
            Dimensionless::from_base(er),
            Dimensionless::from_base(delta),
            Frequency::from_base(1e9),
            CopperWeight::from_oz_per_ft2(1.),
        )
        .into_base()
    };
    // Effective permittivity is affine in er. Its derivative is the
    // substrate filling fraction (1+1/sqrt(41))/2 for this geometry.
    let er = 1.0_f64.next_up();
    let fraction = (1. + 41_f64.sqrt().recip()) / 2.;
    let expected = 0.35 * std::f64::consts::PI * 0.02 * fraction / 299_792_458.;
    close(loss(er, 0.02) - loss(er, 0.), expected);
    assert_eq!(loss(1., 0.02), loss(1., 0.));
    close(loss(4.3, 0.), 3.729_402_273_782_259e-11);
}
