//! Independent parallel conductance check for the MEMS plate kernels.
use aequitas::systems::si::quantities::Area;
use electra_ac::{
    Dimensionless, ElectricPotential, Frequency, Length, Permittivity,
    mems::{dielectric_loss_power, parallel_plate_capacitance},
};

#[test]
fn parallel_plate_loss_matches_rms_shunt_conductance() {
    let c = parallel_plate_capacitance(
        Permittivity::from_base(1e-10),
        Area::from_base(2e-6),
        Length::from_base(1e-6),
    );
    assert!((c.into_base() / 200e-12 - 1.).abs() < 1e-14);
    let volts_rms = 5.;
    let peak = ElectricPotential::from_base(volts_rms * std::f64::consts::SQRT_2);
    let tangent = Dimensionless::from_base(0.003);
    for hz in [220e3, 1e6, 2e6, 4e6] {
        let conductance = std::f64::consts::TAU * hz * 200e-12 * 0.003;
        let actual = dielectric_loss_power(Frequency::from_base(hz), c, peak, tangent);
        assert!((actual.into_base() / (volts_rms * volts_rms * conductance) - 1.).abs() < 1e-14);
    }
}
