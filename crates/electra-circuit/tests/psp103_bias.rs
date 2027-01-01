//! Public regressions for the local, uniformly doped PSP 103.6 transport subset.
use aequitas::systems::si::quantities::{ElectricPotential, ThermodynamicTemperature};
use electra_circuit::{
    Dimensionless,
    nonlinear::NewtonOptions,
    parse_nonlinear,
    semiconductor::{PerVolt, Polarity, Psp103, Psp103Spec},
};

fn at(t: f64) -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(t)
}

fn channel(polarity: Polarity) -> Psp103Spec {
    Psp103Spec {
        polarity,
        velocity_saturation: PerVolt::from_base(0.8),
        mobility_reduction: PerVolt::from_base(0.),
        channel_length_modulation: Dimensionless::from_base(0.),
        dibl: Dimensionless::from_base(0.),
        ..Default::default()
    }
}

#[test]
fn exchange_reverses_current_and_gate_slope() {
    for (polarity, sign) in [(Polarity::N, 1.), (Polarity::P, -1.)] {
        let spec = channel(polarity);
        for b in [-0.5, 0.15, 1.] {
            for g in [0., 0.4, -0.5] {
                let model = spec
                    .with_thesatb(b)
                    .with_thesatg(g)
                    .build(at(300.15))
                    .unwrap();
                let eval = |bias: [f64; 3]| {
                    model.evaluate(bias.map(|v| ElectricPotential::from_base(v * sign)))
                };
                // Dyadic potentials make the exchanged local biases exact.
                let a = eval([1.5, 0.5, -0.25]);
                let r = eval([1., -0.5, -0.75]);
                assert!(a.drain_current.into_base() * sign > 0.);
                assert!(a.transconductance.into_base() > 0.);
                assert_eq!(a.drain_current.into_base(), -r.drain_current.into_base());
                assert_eq!(
                    a.transconductance.into_base(),
                    -r.transconductance.into_base()
                );
            }
        }
    }
}

#[test]
fn body_factor_enters_only_through_gate_saturation() {
    for polarity in [Polarity::N, Polarity::P] {
        let spec = channel(polarity);
        let current = |b, g| {
            spec.with_thesatb(b)
                .with_thesatg(g)
                .build(at(300.15))
                .unwrap()
                .evaluate([1.5, 0.5, -0.25].map(|v| {
                    ElectricPotential::from_base(if polarity == Polarity::N { v } else { -v })
                }))
                .drain_current
                .into_base()
                .abs()
        };
        assert_eq!(current(0., 0.), current(1., 0.));
        assert!(current(1., 0.5) < current(0., 0.5));
        assert!(current(1., -0.5) > current(0., -0.5));
    }
}

#[test]
fn saturation_limits_include_endpoints_only() {
    let spec = channel(Polarity::N);
    for x in [-0.5, 1.] {
        assert!(spec.with_thesatb(x).build(at(300.15)).is_some());
        assert!(spec.with_thesatg(x).build(at(300.15)).is_some());
    }
    for x in [(-0.5_f64).next_down(), 1_f64.next_up(), f64::NAN] {
        assert!(spec.with_thesatb(x).build(at(300.15)).is_none());
    }
    assert!(
        spec.with_thesatg((-0.5_f64).next_down())
            .build(at(300.15))
            .is_none()
    );
}

#[test]
fn unbiased_body_has_unit_mobility_correction() {
    let gd = |x| {
        channel(Polarity::N)
            .with_xcor(x)
            .build(at(300.15))
            .unwrap()
            .evaluate([1.5, 0., 0.].map(ElectricPotential::from_base))
            .output_conductance
            .into_base()
    };
    assert!(gd(0.) > 0.);
    assert_eq!(gd(0.), gd(1.));
}

#[test]
fn classical_bulk_potential_from_intrinsic_density() {
    for t in [250., 275., 300.15, 350., 400.] {
        let spec = channel(Polarity::N);
        let model = Psp103::new(&spec, at(t)).unwrap();
        let vt = model.thermal_voltage().into_base();
        // PSP 103.6 Eqs. 4.9–12, independent carrier-density form.
        let eg = 1.179 - t * (9.025e-5 + 3.05e-7 * t);
        let mass = (1.045 + 4.5e-4 * t) * (0.523 + t * (1.4e-3 - 1.48e-6 * t));
        let ni = 2.5e25 * mass.powf(0.75) * (t / 300.).powf(1.5) * (-eg / (2. * vt)).exp();
        let expected = 2. * vt * (spec.substrate_doping_m3 / ni).ln();
        // Fewer than 32 unit-scale operations, including the exp/log round trip.
        assert!((model.bulk_fermi_potential().into_base() - expected).abs() < 32. * f64::EPSILON);
    }
}

fn drain(params: &str) -> f64 {
    let src = format!(
        ".model M0 PSP103(BETN=.002 TOX=2.2n {params})\nVdd vdd 0 1.2\nVg g 0 1.1\nRd vdd d 1k\nM1 d g 0 0 M0\n.end"
    );
    let deck = parse_nonlinear(&src).unwrap();
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    op.volts
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case("d"))
        .unwrap()
        .1
        .into_base()
}

#[test]
fn dibl_does_not_borrow_the_clm_voltage() {
    let a = drain("CF=.1 VP=.05 ALP=0");
    assert_ne!(a, drain("CF=0 VP=.05 ALP=0"));
    assert_eq!(a, drain("CF=.1 VP=.5 ALP=0"));
}

#[test]
fn explicitly_supplied_mobility_uses_default_field_exponent() {
    let m = drain("MUE=.45");
    assert_ne!(m, drain("MUE=.45 THEMU=1.2"));
    assert_eq!(m, drain("MUE=.45 THEMU=1.5"));
}

#[test]
fn vertical_field_uses_polarity_and_respects_explicit_weight() {
    let spec = channel(Polarity::P);
    let sample = |m: Psp103| {
        m.evaluate([-1., 0., 0.].map(ElectricPotential::from_base))
            .output_conductance
            .into_base()
    };
    let default = spec.with_mue_override(0.45);
    let slope = sample(default.build(at(300.15)).unwrap());
    assert_eq!(
        slope,
        sample(default.with_etamu(1. / 3.).build(at(300.15)).unwrap())
    );
    assert!(slope > sample(default.with_etamu(0.5).build(at(300.15)).unwrap()));
    assert_eq!(
        drain("TYPE=-1 MUE=.45"),
        drain("TYPE=-1 MUE=.45 ETAMU=.3333333333333333")
    );
}

#[test]
fn unsupported_polarity_is_not_silently_coerced() {
    for typ in [-2., 0., 2.] {
        let src = format!(".model P PSP103(TYPE={typ})\nVdd d 0 1\nM1 d d 0 0 P\n.end");
        assert!(parse_nonlinear(&src).is_err());
    }
}

#[test]
fn mobility_pole_is_outside_the_admissible_parameter_domain() {
    for (polarity, sign) in [(Polarity::N, 1.), (Polarity::P, -1.)] {
        let spec = channel(polarity);
        for x in [3., 8.] {
            // At +0.4 V forward body bias these cards produced negative gds.
            assert!(spec.with_xcor(x).build(at(300.15)).is_none());
        }
        let safe = spec.with_xcor(1.).build(at(300.15)).unwrap();
        for drain in [0., 0.01] {
            let point =
                safe.evaluate([1.5, drain, 0.4].map(|x| ElectricPotential::from_base(x * sign)));
            assert!(point.output_conductance.into_base() > 0.);
            assert!(sign * point.drain_current.into_base() >= 0.);
        }
        assert!(
            spec.with_cmc(
                electra_circuit::semiconductor::Psp103CmcParams::default()
                    .with_xcor(1.)
                    .with_stxcor(2.)
            )
            .build(at(200.))
            .is_none()
        );
    }
}

#[test]
fn reversed_high_drain_trial_cannot_source_power() {
    // A false DC root in a 1.8 V inverter had output at 5.66777 V.
    for (polarity, sign) in [(Polarity::N, 1.), (Polarity::P, -1.)] {
        let mut spec = channel(polarity);
        spec.velocity_saturation = PerVolt::from_base(0.);
        let device = spec.with_mue_override(0.).build(at(300.15)).unwrap();
        for v in [
            [-1.0895582592039514, -6.757327394119021, 0.],
            [-1., -6., 0.],
            [5., 6., 6.],
        ] {
            let point = device.evaluate(v.map(|x| ElectricPotential::from_base(x * sign)));
            let power = point.drain_current.into_base() * v[1] * sign;
            assert!(power.is_finite() && power > 0., "{point:?}");
        }
    }
}
