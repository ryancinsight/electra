//! Gummel–Poon currents, conductances and charges against ngspice 42.
//! `examples/semiconductor/gummel-poon.cir` writes the reference.
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, DepletionSpec, Polarity, SaturationLaw, ThermodynamicTemperature,
};
mod ngspice;
use ngspice::{ampere, error, farad, kelvin, number, ohm, rows, second, volt};

fn real() -> BipolarSpec {
    let layer = |size: f64, built_in: f64, grading: f64| DepletionSpec {
        zero_bias: farad(size),
        built_in: volt(built_in),
        grading: number(grading),
        forward: number(0.5),
    };
    BipolarSpec {
        saturation: ampere(2e-15),
        gain: [number(120.), number(3.)],
        emission: [number(1.02), number(1.01)],
        early: [volt(80.), volt(12.)],
        knee: [ampere(0.05), ampere(0.02)],
        leakage: [ampere(1e-13), ampere(5e-13)],
        leakage_emission: [number(1.6), number(1.8)],
        base_resistance: [ohm(40.), ohm(6.)],
        crowding: ampere(1e-4),
        emitter_resistance: ohm(0.4),
        collector_resistance: ohm(1.5),
        depletion: [layer(20e-12, 0.75, 0.35), layer(8e-12, 0.6, 0.4)],
        inner_collector: number(0.7),
        transit: [second(400e-12), second(30e-9)],
        transit_growth: number(2.),
        transit_voltage: volt(3.),
        transit_current: ampere(0.1),
        gain_exponent: number(1.5),
        law: SaturationLaw {
            reference: kelvin(50.),
            gap: volt(1.17),
            exponent: number(3.2),
        },
        ..Default::default()
    }
}

#[test]
fn every_output_follows_ngspice() {
    let mut worst = [0_f64; 11];
    let mut count = 0;
    let reference = include_str!("../../../examples/semiconductor/gummel-poon.dat");
    for polarity in [Polarity::N, Polarity::P] {
        let sign = if polarity == Polarity::N { 1. } else { -1. };
        for [
            celsius,
            vbe,
            vbc,
            ic,
            ib,
            gm,
            gpi,
            gmu,
            go,
            cpi,
            cmu,
            cbx,
            gx,
        ] in rows(reference)
        {
            let model = Bipolar::new(&BipolarSpec { polarity, ..real() }, kelvin(celsius)).unwrap();
            let v = (volt(sign * vbe), volt(sign * vbc));
            let point = model.at(v.0, v.1).unwrap();
            let charge = model.charge(v.0, v.1).unwrap();
            // The outer part of the collector charge sits before the base resistance.
            let outer = volt(sign * (vbc + ib / gx));
            let got = [
                sign * point.collector.into_base(),
                sign * point.base.into_base(),
                point.transfer.into_base(),
                point.input.into_base(),
                point.feedback.into_base(),
                point.output.into_base(),
                charge.emitter.capacitance.into_base(),
                charge.collector.capacitance.into_base(),
                model.outer_charge(outer).unwrap().capacitance.into_base(),
                point.base_resistance.into_base().recip(),
                -sign * point.emitter.into_base(),
            ];
            let want = [ic, ib, gm, gpi, gmu, go, cpi, cmu, cbx, gx, ic + ib];
            // Below these sizes ngspice replaces the exponential of a reverse junction by a
            // cubic, and its own current floor of 1e-20 S counts.
            let floor = [1e-7, 1e-7, 1e-6, 1e-6, 1e-6, 1e-6, 0., 0., 0., 0., 1e-7];
            for (k, (got, want)) in got.into_iter().zip(want).enumerate() {
                worst[k] = worst[k].max(error(got, want, floor[k]));
            }
            count += 1;
        }
    }
    println!("largest errors {worst:?}");
    assert_eq!(count, 144);
    assert!(worst.iter().all(|&e| e < 1e-7), "{worst:?}");
}

/// Central differences of the currents and charges reproduce the returned derivatives.
#[test]
fn derivatives_match_the_currents_and_charges() {
    let model = Bipolar::new(&real(), kelvin(60.)).unwrap();
    let h = 1e-5;
    let slope = |up: f64, down: f64| (up - down) / (2. * h);
    for vbe in [-0.4, 0.2, 0.45, 0.6, 0.72, 0.85] {
        for vbc in [-20., -3., -0.2, 0.3, 0.55, 0.7] {
            let at = |a: f64, b: f64| model.at(volt(vbe + a), volt(vbc + b)).unwrap();
            let point = at(0., 0.);
            let currents = |p: electra_circuit::semiconductor::BipolarPoint| {
                (
                    p.collector.into_base(),
                    p.base.into_base(),
                    p.emitter.into_base(),
                )
            };
            let (c_up, b_up, _) = currents(at(h, 0.));
            let (c_down, b_down, _) = currents(at(-h, 0.));
            let (c_open, b_open, _) = currents(at(0., h));
            let (c_shut, b_shut, _) = currents(at(0., -h));
            let [gm, gpi, gmu, go] =
                [point.transfer, point.input, point.feedback, point.output].map(|g| g.into_base());
            let (c, b, e) = currents(point);
            let size = c.abs() + b.abs() + e.abs();
            assert!((c + b + e).abs() <= 1e-15 * size);
            let scale = gm.abs() + gpi + gmu + go;
            let near = |got: f64, want: f64| {
                // Differences lose digits of the larger current.
                let noise = 1e-15 * size / h;
                assert!(
                    (got - want).abs() <= 1e-6 * scale + noise,
                    "{vbe} {vbc} {got} {want}"
                );
            };
            near(slope(c_up, c_down), gm + go);
            near(slope(b_up, b_down), gpi);
            near(slope(c_open, c_shut), -go - gmu);
            near(slope(b_open, b_shut), gmu);

            let stored = |a: f64, b: f64| model.charge(volt(vbe + a), volt(vbc + b)).unwrap();
            let here = stored(0., 0.);
            let emitter = |a, b| stored(a, b).emitter.charge.into_base();
            let collector = |b| stored(0., b).collector.charge.into_base();
            let total = here.emitter.capacitance.into_base();
            let close = |got: f64, want: f64, scale: f64| {
                assert!(
                    (got - want).abs() <= 1e-6 * scale,
                    "{vbe} {vbc} {got} {want}"
                );
            };
            close(slope(emitter(h, 0.), emitter(-h, 0.)), total, total);
            let transfer = here.emitter_transfer.into_base();
            close(slope(emitter(0., h), emitter(0., -h)), transfer, total);
            let inner = here.collector.capacitance.into_base();
            close(slope(collector(h), collector(-h)), inner, inner);
        }
    }
}

/// The defaults are the ideal transistor that [`Npn`] computes.
#[test]
fn default_card_is_the_ideal_transistor() {
    use electra_circuit::semiconductor::Npn;
    let temperature = ThermodynamicTemperature::from_base(330.);
    let law = SaturationLaw::silicon();
    let (gain, reverse) = (number(100.), number(1.));
    let ideal =
        Npn::at_temperature(ampere(1e-16), gain, reverse, temperature, &law, number(0.)).unwrap();
    let model = Bipolar::new(&BipolarSpec::default(), temperature).unwrap();
    for (vbe, vbc) in [(0.7, -5.), (0.7, 0.6), (-1., 0.6), (0., 0.), (0.2, -0.1)] {
        let a = ideal.at(volt(vbe), volt(vbc)).unwrap();
        let b = model.at(volt(vbe), volt(vbc)).unwrap();
        for (a, b) in [
            (a.collector, b.collector),
            (a.base, b.base),
            (a.emitter, b.emitter),
        ] {
            let (a, b) = (a.into_base(), b.into_base());
            assert!((a - b).abs() <= 1e-14 * a.abs(), "{vbe} {vbc} {a} {b}");
        }
        assert_eq!(b.base_resistance.into_base(), 0.);
    }
}

#[test]
fn unphysical_parameters_are_refused() {
    let good = real();
    let make = |spec: BipolarSpec| Bipolar::new(&spec, kelvin(27.)).is_some();
    assert!(make(good));
    assert!(!make(BipolarSpec {
        saturation: ampere(0.),
        ..good
    }));
    assert!(!make(BipolarSpec {
        gain: [number(0.), number(1.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        early: [volt(-1.), volt(10.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        early: [volt(f64::NAN), volt(10.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        knee: [ampere(0.), ampere(1.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        leakage: [ampere(-1.), ampere(0.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        base_resistance: [ohm(1.), ohm(2.)],
        ..good
    }));
    assert!(!make(BipolarSpec {
        inner_collector: number(1.1),
        ..good
    }));
    assert!(!make(BipolarSpec {
        crowding: ampere(0.),
        ..good
    }));
    assert!(!make(BipolarSpec {
        roll_off: number(0.),
        ..good
    }));
    assert!(!make(BipolarSpec {
        transit: [second(f64::INFINITY); 2],
        ..good
    }));
    assert!(Bipolar::new(&good, ThermodynamicTemperature::from_base(-3.)).is_none());
}

#[test]
fn round14_spreading_high_current_and_charge_tiny_vbe() {
    // R14-4a: At high |I_B|/IRB (> 5.7845e9), truncated constants previously flipped R_B negative
    // (when RBM = 0) or below RBM, and overflowed to NaN above ~1.2e307.
    let spec_rb = BipolarSpec {
        base_resistance: [ohm(100.), ohm(0.)],
        crowding: ampere(1e-12),
        saturation: ampere(1e-12),
        gain: [number(100.), number(1.)],
        ..real()
    };
    let model = Bipolar::new(&spec_rb, kelvin(27.)).unwrap();
    // Sweep forward Vbe into extreme base current regimes where |I_B|/IRB >> 5.7845e9.
    for vbe in [0.7, 0.9, 1.1, 1.5, 2.0, 3.0] {
        let pt = model
            .at(volt(vbe), volt(0.))
            .expect("finite operating point");
        let rb = pt.base_resistance.into_base();
        assert!(
            (0.0..=100.0 + 1e-12).contains(&rb),
            "R14-4a: R_B must stay within [RBM=0, RB=100] at vbe={vbe}, I_B={:?}, got {rb}",
            pt.base.into_base()
        );
    }

    // Extreme crowding ratio > 1.2e307 (`|I_B| / IRB` overflows `root`): must return finite RBM, not NaN.
    let spec_overflow = BipolarSpec {
        base_resistance: [ohm(100.), ohm(5.)],
        crowding: ampere(1e-305),
        saturation: ampere(1e-12),
        gain: [number(100.), number(1.)],
        ..real()
    };
    let model_ovf = Bipolar::new(&spec_overflow, kelvin(27.)).unwrap();
    let pt_ovf = model_ovf
        .at(volt(0.9), volt(0.))
        .expect("extreme |I_B|/IRB > 1e307 must remain finite");
    assert!(
        (pt_ovf.base_resistance.into_base() - 5.0).abs() < 1e-12,
        "expected RBM=5.0 at overflow crowding ratio, got {}",
        pt_ovf.base_resistance.into_base()
    );
    assert!(model_ovf.at(volt(f64::NAN), volt(0.)).is_none());

    // R14-4b: Bipolar::charge with XTF > 0, ITF = 0 and tiny positive vbe = 1e-315 V must not
    // evaluate 0.0 / (0.0 + 0.0) = NaN.
    let spec_q = BipolarSpec {
        transit: [second(1e-9), second(0.)],
        transit_growth: number(10.0),
        transit_current: ampere(0.0),
        transit_voltage: volt(10.0),
        ..BipolarSpec::default()
    };
    let model_q = Bipolar::new(&spec_q, kelvin(27.)).unwrap();
    let ch = model_q.charge(volt(1e-315), volt(0.));
    assert!(
        ch.is_some(),
        "R14-4b: Bipolar::charge must succeed at vbe=1e-315 V when XTF > 0 and ITF = 0"
    );
}
