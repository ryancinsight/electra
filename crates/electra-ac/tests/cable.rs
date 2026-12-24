//! Lossy coaxial cable against 40-digit Bessel functions and hyperbolic lines.
use aequitas::systems::si::quantities::ElectricalConductivity;
use electra_ac::{
    Complex64, Dimensionless, ElectricalImpedance, Frequency, Length, Permittivity,
    conductor::{Metal, RoundWire, Tube},
    dielectric::DielectricLoss,
    interconnect::CoaxCable,
};

fn cable(radius: f64, bore: f64, loss: DielectricLoss) -> Option<CoaxCable> {
    let copper = Metal::new(ElectricalConductivity::from_base(5.8e7)).unwrap();
    CoaxCable::new(
        RoundWire::new(Length::from_base(radius), copper).unwrap(),
        Tube::new(Length::from_base(bore), Length::from_base(0.1e-3), copper).unwrap(),
        Permittivity::from_base(1.99215e-11),
        loss,
    )
}

/// Frequency and length, then R, L, G and C per metre, then reflection and
/// transmission in 50 ohm. mpmath, 40 digits, from I and K Bessel functions, the
/// dispersive logarithm and the chain matrix in cosh and sinh.
type Case = ([f64; 2], [f64; 4], [f64; 4]);
const CASES: [Case; 5] = [
    (
        [1e3, 100.],
        [
            0.04450439095089973,
            2.8973979723896113e-7,
            1.3382538759703138e-10,
            1.0660492605227637e-10,
        ],
        [
            0.042607948776203095,
            -6.900459109390365e-6,
            0.9573856906993272,
            -0.0033421835228181207,
        ],
    ),
    (
        [1e5, 30.],
        [
            0.05370966043284837,
            2.8138544850496204e-7,
            2.6594689753156975e-8,
            1.0648943712110146e-10,
        ],
        [
            0.01601380124917189,
            0.0011728986819197857,
            0.9788869246964738,
            -0.10136645882720675,
        ],
    ),
    (
        [2e6, 2.],
        [
            0.17366832682687955,
            2.4867946423073097e-7,
            5.351304777409937e-7,
            1.0640819812860353e-10,
        ],
        [
            0.00283836402023983,
            -0.004736168549574922,
            0.988173439478039,
            -0.12856082819217193,
        ],
    ),
    (
        [1e8, 20.],
        [
            1.2001316492018177,
            2.371235756240099e-7,
            2.676320324395657e-5,
            1.0630210917974792e-10,
        ],
        [
            -0.013430636310442437,
            -0.009233288640992625,
            0.7398574204877132,
            -0.19682463682944165,
        ],
    ),
    (
        [3e9, 5.],
        [
            6.546346454624888,
            2.3557014554349857e-7,
            0.0008014186348311613,
            1.0620987327272916e-10,
        ],
        [
            -0.01837740112730723,
            -0.004688897954634855,
            0.6312250298337548,
            -0.11975907372283037,
        ],
    ),
];

#[test]
fn coefficients_and_scattering_match_the_exact_line() {
    let hz = Frequency::from_base;
    let loss =
        DielectricLoss::new(Dimensionless::from_base(4e-4), hz(1e6), [hz(1e3), hz(1e12)]).unwrap();
    let cable = cable(0.455e-3, 1.475e-3, loss).unwrap();
    for ([f, length], expected, [re, im, forward_re, forward_im]) in CASES {
        let line = cable.coefficients(hz(f)).unwrap();
        let actual = [
            line.resistance.into_base(),
            line.inductance.into_base(),
            line.conductance.into_base(),
            line.capacitance.into_base(),
        ];
        for (a, e) in actual.iter().zip(expected) {
            assert!((a / e - 1.).abs() < 1e-13, "{f} Hz: {a:e} for {e:e}");
        }
        let s = cable
            .at(
                Length::from_base(length),
                hz(f),
                ElectricalImpedance::from_base(50.),
            )
            .unwrap();
        // The electrical length multiplies the rounding of the coefficients.
        assert!((s.reflection - Complex64::new(re, im)).norm() < 1e-12);
        assert!((s.transmission - Complex64::new(forward_re, forward_im)).norm() < 1e-12);
        assert!(s.maximum_gain() < 1.);
    }
}

#[test]
fn the_wire_must_fit_into_the_bore() {
    assert!(cable(1e-3, 1e-3, DielectricLoss::default()).is_none());
    assert!(cable(1.1e-3, 1e-3, DielectricLoss::default()).is_none());
    let tight = cable(1e-3, 1.0001e-3, DielectricLoss::default()).unwrap();
    assert!(tight.coefficients(Frequency::from_base(0.)).is_none());
    assert!(tight.coefficients(Frequency::from_base(-1.)).is_none());
}
