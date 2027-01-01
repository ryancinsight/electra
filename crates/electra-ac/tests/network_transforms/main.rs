//! Measured-network contracts at the public Touchstone boundary.
mod sections;
use electra_ac::{
    Complex64, ElectricalImpedance, Frequency,
    touchstone::{Touchstone1P, Touchstone2P, TouchstoneError, TouchstoneNP},
};

fn ohms(r: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(r)
}

fn pair(record: &str) -> Touchstone2P {
    Touchstone2P::parse(&format!("# MHz S RI R 50\n1 {record}\n")).unwrap()
}

#[test]
fn remove_either_fixture_at_a_transmission_zero() {
    // S21=0 at the DUT. A matched fixture has S21=i/2 and S12=-i/4,
    // hence reflection is multiplied by 1/8 and S12 by -i/4.
    let fixture = pair("0 0 0 .5 0 -.25 0 0");
    let dut = pair(".25 0 0 0 .5 0 -.5 0");
    let left = pair(".03125 0 0 0 0 -.125 -.5 0");
    let right = pair(".25 0 0 0 0 -.125 -.0625 0");
    assert_eq!(left.deembed_left(&fixture), Ok(dut.clone()));
    assert_eq!(right.deembed_right(&fixture), Ok(dut.clone()));
    assert_eq!(fixture.cascade(&dut), Ok(left));
    assert_eq!(dut.cascade(&fixture), Ok(right));
    assert!(fixture.deembed_left(&dut).is_err());
    assert!(fixture.deembed_right(&dut).is_err());
}

#[test]
fn reflective_fixture_preserves_reverse_isolation_at_small_forward_gain() {
    // Matched input, matched output DUT. Fixture port 2 reflects 1/2.
    // S22 of the composite is zero because S12 of the DUT is zero.
    let fixture = pair(".25 0 .5 0 .25 0 .5 0");
    for exponent in [-70, -52, -20, -1] {
        let gain = 2_f64.powi(exponent);
        let dut = pair(&format!("0 0 {gain} 0 0 0 0 0"));
        let measured = pair(&format!(".25 0 {} 0 0 0 0 0", gain / 2.));
        assert_eq!(measured.deembed_left(&fixture), Ok(dut));
    }
}

#[test]
fn invalid_public_tables_cannot_certify_a_network() {
    let good = pair("0 0 .25 0 .5 0 0 0");
    let mut bad = good.clone();
    bad.points[0].0 = Frequency::from_base(-1.);
    assert!(!bad.is_passive(0.));
    assert!(bad.max_reciprocity_error().is_nan());
    assert!(bad.cascade(&bad).is_err());
    assert!(bad.deembed_right(&bad).is_err());
    bad = good.clone();
    bad.points[0].1[0][0].im = f64::NAN;
    assert!(bad.deembed_left(&good).is_err());
    assert!(good.cascade(&bad).is_err());
    assert!(bad.renormalize(ohms(75.)).is_none());
    let mut one = Touchstone1P::parse("# Hz S RI R 50\n1 0 0").unwrap();
    one.points.clear();
    assert!(!one.is_passive(0.));
    assert!(one.renormalize(ohms(75.)).is_none());
    assert!(!TouchstoneNP::from(one).is_passive(0.));
}

#[test]
fn invalid_shape_is_rejected_before_matrix_indexing() {
    let mut n = TouchstoneNP::from(pair("0 0 .25 0 .5 0 0 0"));
    for len in [1, 3, 5] {
        n.points[0].1.resize(len, Complex64::from(0.));
        assert!(n.to_y_parameters().is_none());
        assert!(n.to_z_parameters().is_none());
        assert!(n.renormalize(&n.references).is_none());
        assert!(n.max_reciprocity_error().is_nan());
        assert!(n.max_singular_value().is_none());
    }
}

#[test]
fn invalid_reference_and_unrepresentable_immittance_are_rejected() {
    let mut n = TouchstoneNP::from(pair(".5 0 0 0 0 0 -.5 0"));
    for r in [0., -1., f64::INFINITY, f64::NAN] {
        n.references[0] = ohms(r);
        assert!(n.to_z_parameters().is_none());
        assert!(n.to_y_parameters().is_none());
        assert!(!n.is_passive(0.));
    }
    n.references = vec![ohms(f64::MAX), ohms(f64::from_bits(1))];
    assert!(n.to_z_parameters().is_none()); // 3R
    assert!(n.to_y_parameters().is_none()); // 3/R
}

#[test]
fn mixed_mode_requires_one_consistent_physical_reference() {
    let mut n = TouchstoneNP {
        ports: 4,
        references: vec![ohms(50.); 4],
        points: vec![(Frequency::from_base(2.), vec![Complex64::from(0.25); 16])],
    };
    let convert = |n: &TouchstoneNP| n.to_mixed_mode((0, 1), (2, 3));
    let mut mm = convert(&n).unwrap();
    assert_eq!(mm.differential_reference, ohms(100.));
    assert_eq!(mm.common_reference, ohms(25.));
    let mut tiny = mm.clone();
    tiny.differential_reference = ohms(f64::from_bits(5));
    tiny.common_reference = ohms(f64::from_bits(1));
    assert_eq!(
        tiny.to_single_ended((0, 1), (2, 3)),
        Err(TouchstoneError::InvalidReference)
    );
    mm.common_reference = ohms(50.);
    assert_eq!(
        mm.to_single_ended((0, 1), (2, 3)),
        Err(TouchstoneError::InvalidReference)
    );
    n.references.fill(ohms(f64::MAX));
    assert_eq!(convert(&n), Err(TouchstoneError::InvalidReference));
    n.references.fill(ohms(50.));
    n.points[0].1.pop();
    assert_eq!(convert(&n), Err(TouchstoneError::MalformedData));
}

#[test]
fn scaled_reference_preserves_physical_load_and_ideal_terminations() {
    // With Z=Z_old and Z_new=Z_old/2 the reflection is 1/3 at every scale.
    for old in [f64::MAX, 2., f64::MIN_POSITIVE] {
        let mut one = Touchstone1P::parse("# Hz S RI R 50\n1 0 0\n2 1 0\n3 -1 0").unwrap();
        one.reference = ohms(old);
        let new = ohms(old / 2.);
        let single = one.renormalize(new).unwrap();
        let general = TouchstoneNP::from(one).renormalize(&[new]).unwrap();
        for (i, want) in [1. / 3., 1., -1.].into_iter().enumerate() {
            for z in [single.points[i].1, general.points[i].1[0]] {
                // Real scalar ratio and the two power-wave scale operations.
                assert!((z.re - want).abs() <= 4. * f64::EPSILON, "{old} {z:?}");
                assert_eq!(z.im, 0.);
            }
        }
    }
}

#[test]
fn matched_fixture_property_over_signed_binary_gains() {
    // A matched fixture scales reflections by the transmission product,
    // through terms by their respective gains and leaves the far end alone.
    // Every product, sum and quotient below is exactly representable.
    for a in [-0.5, 0.25, 1.] {
        for b in [-1., 0.5, 0.125] {
            let f = pair(&format!("0 0 {a} 0 {b} 0 0 0"));
            for c in [0., -0.25, 2_f64.powi(-60), 0.5] {
                for d in [-0.5, 0., 0.125] {
                    let dut = pair(&format!("0 .25 {c} 0 0 {d} -.125 0"));
                    let left = pair(&format!("0 {} {} 0 0 {} -.125 0", a * b / 4., a * c, b * d));
                    let right = pair(&format!("0 .25 {} 0 0 {} {} 0", a * c, b * d, -a * b / 8.));
                    assert_eq!(left.deembed_left(&f), Ok(dut.clone()));
                    assert_eq!(right.deembed_right(&f), Ok(dut));
                }
            }
        }
    }
}

#[test]
fn invalid_tolerances_grids_and_singular_maps_are_rejected() {
    let two = pair("0 0 .5 0 .25 0 0 0");
    let general = TouchstoneNP::from(two.clone());
    let one = Touchstone1P::parse("# Hz S RI R 50\n0 0 0").unwrap();
    for tol in [f64::NAN, f64::INFINITY, -f64::from_bits(1)] {
        assert!(!one.is_passive(tol));
        assert!(!two.is_passive(tol));
        assert!(!general.is_passive(tol));
    }
    let mut repeated = two.clone();
    repeated.points.push(repeated.points[0]);
    assert_eq!(
        two.cascade(&repeated),
        Err(TouchstoneError::NonIncreasingFrequency)
    );
    assert!(repeated.renormalize(ohms(100.)).is_none());
    let singular = pair("1 0 0 0 0 0 1 0");
    assert!(singular.cascade(&singular).is_err());
    assert!(TouchstoneNP::from(singular).to_z_parameters().is_none());
    let fixture = pair("0 0 .5 0 .5 0 .5 0");
    let impossible = pair("-.5 0 1 0 1 0 0 0"); // k = 1 + .5 * (-.5/.25) = 0
    assert!(impossible.deembed_left(&fixture).is_err());
}

#[test]
fn adjacent_impedances_preserve_the_sign_of_reflection() {
    // At R=1 the next values are R+2^-52 and R-2^-53. Both sums
    // round to 2 (ties to even), leaving a signed half-difference.
    let one = Touchstone1P::parse("# Hz S RI R 1\n0 0 0").unwrap();
    for r in [1_f64.next_down(), 1_f64.next_up()] {
        let got = one.renormalize(ohms(r)).unwrap().points[0].1;
        assert_eq!(got.re, (1. - r) / 2.);
        assert_eq!(got.im, 0.);
    }
}

#[test]
fn singular_immittance_is_rejected_even_if_elimination_rounds_the_final_pivot() {
    // I-S = [15,11]^T [15,11]/256. Even though the entries are exact,
    // 11/15 in the elimination is rounded. Negating S makes I+S singular.
    let mut n = TouchstoneNP::from(pair(".12109375 0 -.64453125 0 -.64453125 0 .52734375 0"));
    assert!(n.to_z_parameters().is_none());
    for z in &mut n.points[0].1 {
        *z = -*z;
    }
    assert!(n.to_y_parameters().is_none());

    // A small diagonal on its own has no elimination cancellation.
    let mut diagonal = TouchstoneNP::from(pair("0 0 0 0 0 0 0 0"));
    diagonal.points[0].1[0] = Complex64::from(1_f64.next_down());
    let z = diagonal.to_z_parameters().unwrap()[0].1[0].into_base();
    let expected = 50. * 2_f64.powi(54);
    assert!((z.re - expected).abs() <= 2. * f64::EPSILON * expected);
    assert_eq!(z.im, 0.);
}

#[test]
fn impedance_reflection_scales_before_finite_sums_overflow() {
    let z = f64::MAX;
    let build = |load| {
        Touchstone1P::from_impedances(
            ohms(z),
            &[(
                Frequency::from_base(1.),
                ElectricalImpedance::from_base(load),
            )],
        )
    };
    for (load, want) in [
        (Complex64::from(z), Complex64::from(0.)),
        (Complex64::from(z / 2.), Complex64::from(-1. / 3.)),
        (Complex64::new(z, z), Complex64::new(0.2, 0.4)),
    ] {
        let got = build(load).unwrap().points[0].1;
        // Allow rounding in the denominator sum and final quotient
        // after the exact binary rescaling.
        assert!((got - want).norm() <= 2. * f64::EPSILON);
    }
    assert!(build(Complex64::from(-z)).is_err());
}

#[test]
fn an_exactly_singular_fixture_inverse_is_not_a_high_gain_device() {
    // q = F12 F21 + F22(M11-F11) = (1*49-49*1)/128^2.
    let fixture = pair("0 0 .3828125 0 .0078125 0 .3828125 0");
    let measured = pair("-.0078125 0 0 0 0 0 0 0");
    assert!(measured.deembed_left(&fixture).is_err());
}

#[test]
fn nearly_open_and_short_ports_retain_the_complement_of_reflection() {
    for sign in [-1., 1.] {
        let s = sign * 1_f64.next_down();
        let one = Touchstone1P {
            reference: ohms(1.),
            points: vec![(Frequency::from_base(1.), Complex64::from(s))],
        };
        for power in 50..=60 {
            let ratio = if sign > 0. {
                2_f64.powi(power)
            } else {
                2_f64.powi(-power)
            };
            let expected = ((1. + s) - ratio * (1. - s)) / ((1. + s) + ratio * (1. - s));
            let a = one.renormalize(ohms(ratio)).unwrap().points[0].1;
            let b = TouchstoneNP::from(one.clone())
                .renormalize(&[ohms(ratio)])
                .unwrap()
                .points[0]
                .1[0];
            // Powers of two scale exactly. Two rounded sums, a difference,
            // and a division on inputs of magnitude at most one after normalization.
            for z in [a, b] {
                assert!(
                    (z.re - expected).abs() <= 4. * f64::EPSILON,
                    "{s} {ratio} {z:?}"
                );
            }
        }
    }
}

#[test]
fn pole_of_negative_resistance_is_undefined() {
    // 24 (1+49)/(1-49) = -25 ohms.
    let one = Touchstone1P::parse("# Hz S RI R 24\n1 49 0").unwrap();
    assert!(one.renormalize(ohms(25.)).is_none());
    assert!(TouchstoneNP::from(one).renormalize(&[ohms(25.)]).is_none());
}

#[test]
fn repeated_singular_values_split_at_resolvable_gain() {
    let coupling = 2_f64.powi(-48);
    let two = pair(&format!("1 0 {coupling} 0 {coupling} 0 1 0"));
    assert!(!two.is_passive(0.));
    for ports in 2..=6 {
        let mut s = vec![Complex64::from(0.); ports * ports];
        s[0] = 1.0.into();
        s[ports + 1] = 1.0.into();
        s[1] = coupling.into();
        s[ports] = coupling.into();
        let n = TouchstoneNP {
            ports,
            references: vec![ohms(50.); ports],
            points: vec![(Frequency::from_base(1.), s)],
        };
        // Eigenvectors (1,±1) and the inactive ports give σ = 1±c and 0.
        assert!(!n.is_passive(0.));
        assert!(n.is_passive(coupling));
        assert_eq!(n.max_singular_value().unwrap().0, 1. + coupling);
    }
}
