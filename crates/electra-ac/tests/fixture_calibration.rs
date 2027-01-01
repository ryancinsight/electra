//! Exact dyadic standards avoid using a cascade for the calibration inputs.
use electra_ac::{
    Complex64, ElectricalImpedance, Frequency,
    touchstone::{Touchstone1P, Touchstone2P},
};
fn matched(t: f64) -> Touchstone2P {
    Touchstone2P::parse(&format!("# Hz S RI R 50\n0 0 0 {t} 0 {t} 0 0 0")).unwrap()
}

#[test]
fn identical_thru_does_not_identify_the_two_fixtures() {
    let thru = matched(0.25);
    let measured =
        Touchstone2P::parse("# Hz S RI R 50\n0 .0625 0 .125 0 .125 0 -.015625 0").unwrap();
    for (l, r, s11, s22) in [(0.5, 0.5, 0.25, -0.0625), (1., 0.25, 0.0625, -0.25)] {
        let (left, right) = (matched(l), matched(r));
        assert_eq!(left.cascade(&right).unwrap(), thru);
        let actual = measured
            .deembed_left(&left)
            .unwrap()
            .deembed_right(&right)
            .unwrap();
        assert!(actual.is_passive(0.));
        assert_eq!(
            actual.points[0].1,
            [[s11, 0.5], [0.5, s22]].map(|r| r.map(Complex64::from))
        );
    }
}

use electra_ac::touchstone::SolStandards;

fn sol(square: f64) -> [Touchstone1P; 3] {
    [-square, square, 0.].map(|g| Touchstone1P::parse(&format!("# Hz S RI R 50\n0 {g} 0")).unwrap())
}
fn standards([short, open, load]: &[Touchstone1P; 3]) -> SolStandards<'_> {
    SolStandards { short, open, load }
}
#[test]
fn standards_resolve_distinct_splits_and_a_transmission_zero() {
    let thru = matched(0.25);
    for (l, r) in [(0.5, 0.5), (1., 0.25)] {
        let (left, right) = thru
            .extract_fixtures(standards(&sol(l * l)), standards(&sol(r * r)), 0.)
            .unwrap();
        assert_eq!((left.clone(), right.clone()), (matched(l), matched(r)));
        let mut measured = matched(0.);
        measured.points[0].1[0][0] = Complex64::from(l * l * 0.25);
        measured.points[0].1[1][1] = Complex64::from(-r * r * 0.5);
        let actual = measured
            .deembed_left(&left)
            .unwrap()
            .deembed_right(&right)
            .unwrap();
        assert_eq!(
            actual.points[0].1,
            [[0.25, 0.], [0., -0.5]].map(|r| r.map(Complex64::from))
        );
    }
}
#[test]
fn misaligned_unresolved_or_inconsistent_observations_fail() {
    let thru = matched(0.25);
    let rejects = |s: &[Touchstone1P; 3], tol| {
        assert!(
            thru.extract_fixtures(standards(s), standards(&sol(0.25)), tol)
                .is_err()
        )
    };
    for tol in [-1., f64::INFINITY, f64::NAN, 0.125] {
        rejects(&sol(0.25), tol);
    }
    for s in [sol(0.), sol(0.0625), sol(2.)] {
        rejects(&s, 0.);
    }
    let mut s = sol(0.25);
    s[0].points[0].0 = Frequency::from_base(0_f64.next_up());
    rejects(&s, 0.);
    let mut s = sol(0.25);
    s[1].reference = ElectricalImpedance::from_base(50_f64.next_up());
    rejects(&s, 0.);
    let mut s = sol(0.25);
    s[2].points.clear();
    rejects(&s, 0.);
    let mut s = sol(0.25);
    s[0].points[0].1.im = f64::NAN;
    rejects(&s, 0.);
}
#[test]
fn unresolved_quarter_turn_cannot_choose_a_sign() {
    let mut thru = matched(0.25);
    thru.points
        .push((Frequency::from_base(1.), matched(-0.25).points[0].1));
    let mut s = sol(0.25);
    for standard in &mut s {
        standard
            .points
            .push((Frequency::from_base(1.), -standard.points[0].1));
    }
    assert!(
        thru.extract_fixtures(standards(&s), standards(&s), 0.)
            .is_err()
    );
}
#[test]
fn squaring_small_sol_contrasts_must_not_erase_transmission() {
    let t = 2_f64.powi(-275);
    let thru = matched(t);
    let (left, right) = thru
        .extract_fixtures(standards(&sol(t * t)), standards(&sol(1.)), 0.)
        .unwrap();
    assert_eq!(left, matched(t));
    assert_eq!(right, matched(1.));
}

#[test]
fn transmission_squared_at_the_last_subnormal() {
    let t = 2_f64.powi(-537);
    let least = f64::from_bits(1);
    assert_eq!(t * t, least);
    let extract = |t, sq| matched(t).extract_fixtures(standards(&sol(sq)), standards(&sol(1.)), 0.);
    assert_eq!(extract(t, least), Ok((matched(t), matched(1.))));
    assert!(extract(2. * t, 3. * least).is_err());
}

#[test]
fn near_pole_requires_replay_of_both_standards() {
    for sign in [1., -1.] {
        let t = 43. * 2_f64.powi(-24);
        let b = sign * (1. - 2_f64.powi(-36));
        let mut thru = matched(t);
        thru.points[0].1[1][1] = Complex64::from(b);
        let mut observed = sol(0.);
        observed[0].points[0].1.re = -t * t / (1. + b);
        observed[1].points[0].1.re = t * t / (1. - b);
        let (left, _) = thru
            .extract_fixtures(standards(&observed), standards(&sol(1.)), 1e-12)
            .unwrap();
        assert_eq!(left.points[0].1[1][1].re, b);
        let mut impossible = matched(2_f64.powi(-27));
        impossible.points[0].1[1][1] = Complex64::from(sign);
        let (p, q) = if sign > 0. {
            (0.5, 2_f64.powi(-55))
        } else {
            (2_f64.powi(-55), 0.5)
        };
        observed[0].points[0].1.re = -q;
        observed[1].points[0].1.re = p;
        assert!(
            impossible
                .extract_fixtures(standards(&observed), standards(&sol(1.)), 0.)
                .is_err()
        );
    }
}
