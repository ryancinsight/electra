//! Independent iterative copper heat-balance checks.
use electra_ac::*;
use electra_board::{
    board::{LayerId, NetId, Track},
    geom::{Nm, Point},
};
use electra_board_field::rail::{Resistivity, ThermalResistance, solve};
#[test]
fn compare_hot_rail_with_iterative_heat_balance_and_reject_runaway() {
    let track = Track {
        start: Point::default(),
        end: Point::new(Nm::from_mm(60.), Nm::from_mm(80.)),
        width: Nm::from_mm(0.5),
        layer: LayerId(0),
        net: NetId(7),
    };
    for amps in [-2., 0., 2.] {
        let eval = |theta| {
            solve(
                &track,
                Length::from_base(35e-6),
                Resistivity::from_base(1.724e-8),
                ReciprocalTemperature::from_base(0.00393),
                ThermalResistance::from_base(theta),
                ElectricCurrent::from_base(amps),
            )
        };
        let hot = eval(60.).unwrap();
        let cold = 1.724e-8 * 0.1 / (0.0005 * 35e-6);
        let mut rise = 0.;
        for _ in 0..100 {
            rise = 60. * amps * amps * cold * (1. + 0.00393 * rise);
        }
        let drop = amps * cold * (1. + 0.00393 * rise);
        assert!((hot.rise.into_base() - rise).abs() < 1e-10);
        assert!((hot.drop.into_base() - drop).abs() < 1e-10);
        assert!((hot.power.into_base() - amps * drop).abs() < 1e-10);
        if amps != 0. {
            assert!(eval(1000.).is_none());
        }
    }
}

#[test]
fn copper_values_refer_to_any_ambient() {
    use electra_board_field::copper::Material;
    let kelvin = ThermodynamicTemperature::from_base;
    let copper = Material::ANNEALED_COPPER;
    let (cold, _) = copper.at(kelvin(293.15)).unwrap();
    assert_eq!(cold.into_base(), 1.7241e-8);
    // NBS Handbook 100, table 3 note: the coefficient at t °C is 1/(234.5 + t).
    let (warm, coefficient) = copper.at(kelvin(273.15 + 70.)).unwrap();
    assert!((coefficient.into_base() - 1. / 304.5).abs() < 1e-6);
    assert!((warm.into_base() / 1.7241e-8 - 304.5 / 254.5).abs() < 1e-4);
    // Two steps give the same resistance as one.
    let direct = copper.at(kelvin(400.)).unwrap().0.into_base();
    let step = warm.into_base() * (1. + coefficient.into_base() * (400. - 343.15));
    assert!((step / direct - 1.).abs() < 1e-14);
    assert_eq!(copper.at(kelvin(30.)), None);
    assert_eq!(
        Material::new(cold, ReciprocalTemperature::from_base(-1e-3), kelvin(300.)),
        None
    );
}
