//! Junction currents against ngspice 42 operating points from -40 °C to 150 °C.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential,
    semiconductor::{JunctionDiode, Npn, SaturationLaw, ThermodynamicTemperature},
};

const ZERO_CELSIUS: f64 = 273.15;

fn close(got: f64, want: f64) {
    assert!((got / want - 1.).abs() < 5e-5, "{got} {want}");
}
fn kelvin(celsius: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(celsius + ZERO_CELSIUS)
}
fn number(value: f64) -> Dimensionless {
    Dimensionless::from_base(value)
}

/// `D(is=1e-14 n=1.5 eg=1.11 xti=3)` at 0.6 V.
#[test]
fn diode_follows_ngspice_over_temperature() {
    for (celsius, current) in [
        (-40., 7.184_304_808_084_0e-10),
        (0., 1.175_352_161_618_1e-8),
        (27., 5.204_131_600_237_9e-8),
        (85., 6.227_563_081_062_0e-7),
        (150., 4.721_696_128_431_3e-6),
    ] {
        let diode = JunctionDiode::at_temperature(
            ElectricCurrent::from_base(1e-14),
            number(1.5),
            kelvin(celsius),
            &SaturationLaw::silicon(),
        )
        .unwrap();
        let point = diode.at(ElectricPotential::from_base(0.6)).unwrap();
        close(point.current.into_base(), current);
    }
}

/// `NPN(is=2e-15 bf=120 br=3 eg=1.17 xti=3.2 xtb=1.5)` at 0.62 V and 0.4 V to the emitter.
#[test]
fn npn_follows_ngspice_over_temperature() {
    let law = SaturationLaw {
        gap: ElectricPotential::from_base(1.17),
        exponent: number(3.2),
        ..SaturationLaw::silicon()
    };
    for (celsius, base, collector) in [
        (-40., 6.192_276_568_929_0e-10, 5.087_180_634_729_9e-8),
        (0., 4.464_247_597_649_1e-8, 4.650_750_662_656_9e-6),
        (27., 4.287_380_568_848_3e-7, 5.144_815_828_654_9e-5),
        (85., 1.812_207_396_945_5e-5, 2.834_242_215_871_8e-3),
        (150., 3.719_193_037_704_2e-4, 7.465_463_210_075_2e-2),
    ] {
        let npn = Npn::at_temperature(
            ElectricCurrent::from_base(2e-15),
            number(120.),
            number(3.),
            kelvin(celsius),
            &law,
            number(1.5),
        )
        .unwrap();
        let point = npn
            .at(
                ElectricPotential::from_base(0.62),
                ElectricPotential::from_base(0.62 - 0.4),
            )
            .unwrap();
        close(point.base.into_base(), base);
        close(point.collector.into_base(), collector);
    }
}

/// At constant current a silicon junction loses about 2 mV per kelvin.
#[test]
fn forward_voltage_falls_with_temperature() {
    let forward = |celsius: f64| {
        let diode = JunctionDiode::at_temperature(
            ElectricCurrent::from_base(1e-14),
            number(1.),
            kelvin(celsius),
            &SaturationLaw::silicon(),
        )
        .unwrap();
        let (mut low, mut high) = (0., 1.);
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            let point = diode.at(ElectricPotential::from_base(middle)).unwrap();
            if point.current.into_base() < 1e-3 {
                low = middle;
            } else {
                high = middle;
            }
        }
        low
    };
    let slope = (forward(85.) - forward(25.)) / 60.;
    assert!((-2.3e-3..-1.5e-3).contains(&slope), "{slope}");
}

#[test]
fn invalid_laws_are_rejected() {
    let build = |law: &SaturationLaw, kelvin: f64| {
        JunctionDiode::at_temperature(
            ElectricCurrent::from_base(1e-14),
            number(1.),
            ThermodynamicTemperature::from_base(kelvin),
            law,
        )
        .is_some()
    };
    let silicon = SaturationLaw::silicon();
    assert!(build(&silicon, 300.15));
    assert!(!build(&silicon, 0.) && !build(&silicon, f64::NAN) && !build(&silicon, 1.));
    let negative = SaturationLaw {
        gap: ElectricPotential::from_base(-1.),
        ..silicon
    };
    assert!(!build(&negative, 300.));
}
