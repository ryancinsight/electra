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

/// `D(is=2e-14 n=1.2 bv=5.1 ibv=5m nbv=2.5)` at 27 °C.
#[test]
fn breakdown_follows_ngspice() {
    let diode = JunctionDiode::new(ElectricCurrent::from_base(2e-14), number(1.2), kelvin(27.))
        .unwrap()
        .with_breakdown(
            ElectricPotential::from_base(5.1),
            ElectricCurrent::from_base(5e-3),
            number(2.5),
        )
        .unwrap();
    for (volts, current, slope) in [
        (-5.3, -1.102_147_385_759_07e-1, 1.704_466_920_120_52),
        (-5.1, -4.999_999_997_388_7e-3, 7.732_481_795_329_26e-2),
        (-5.0, -1.064_964_592_402_5e-3, 1.646_963_865_544_68e-2),
        (-4.9, -2.268_299_167_326_77e-4, 3.507_916_405_375_02e-3),
        (0.65, 2.489_344_815_209_4e-5, 8.020_338_954_758_97e-4),
    ] {
        let point = diode.at(ElectricPotential::from_base(volts)).unwrap();
        close(point.current.into_base(), current);
        close(point.conductance.into_base(), slope);
    }
    // Between the two regions only the saturation current flows.
    let idle = diode.at(ElectricPotential::from_base(-1.)).unwrap();
    close(idle.current.into_base(), -2e-14);
    // A voltage far beyond breakdown has no finite current.
    assert!(diode.at(ElectricPotential::from_base(-1e3)).is_none());
    let plain = JunctionDiode::new(ElectricCurrent::from_base(2e-14), number(1.2), kelvin(27.));
    let zero = ElectricPotential::from_base(0.);
    assert!(
        plain
            .unwrap()
            .with_breakdown(zero, ElectricCurrent::from_base(5e-3), number(1.))
            .is_none()
    );
}

/// Without bias no current flows, and the junction never delivers power.
#[test]
fn a_soft_breakdown_is_passive() {
    let diode = JunctionDiode::new(ElectricCurrent::from_base(1e-14), number(1.), kelvin(27.))
        .unwrap()
        .with_breakdown(
            ElectricPotential::from_base(2.4),
            ElectricCurrent::from_base(5e-3),
            number(10.),
        )
        .unwrap();
    let at = |volts| {
        let point = diode.at(ElectricPotential::from_base(volts)).unwrap();
        (point.current.into_base(), point.conductance.into_base())
    };
    assert_eq!(at(0.).0, 0.);
    // The added current reaches 5 mA at the breakdown voltage.
    close(at(-2.4).0, -5e-3 - 1e-14);
    let mut last = f64::NEG_INFINITY;
    for step in -300..=70 {
        let volts = 0.01 * f64::from(step);
        let (current, slope) = at(volts);
        assert!(
            current > last && current * volts >= 0. && slope > 0.,
            "{volts}"
        );
        let near = 1e-6;
        let secant = (at(volts + near).0 - at(volts - near).0) / (2. * near);
        assert!(
            (secant / slope - 1.).abs() < 1e-6,
            "{volts} {secant} {slope}"
        );
        last = current;
    }
}
