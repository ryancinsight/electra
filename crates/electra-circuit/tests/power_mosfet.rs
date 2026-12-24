//! Power MOSFET against the VDMOS model of ngspice 42. The decks `power-mosfet.cir` and
//! `gate-charge.cir` in `examples/semiconductor` write the references.
use electra_circuit::semiconductor::{
    ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, PerVolt, Polarity,
    PowerMosfet, PowerMosfetSpec, SaturationLaw, ThermodynamicTemperature, VoltPerKelvin,
};
mod ngspice;
use ngspice::{ampere, error, farad, kelvin, number, ohm, rows, second, volt};

fn body(temperature: ThermodynamicTemperature, series: f64) -> DiodeModel {
    let reference = kelvin(27.);
    let law = SaturationLaw {
        reference,
        ..SaturationLaw::silicon()
    };
    let layer = DepletionSpec {
        zero_bias: farad(1.9e-9),
        built_in: volt(0.75),
        grading: number(0.42),
        forward: number(0.5),
    };
    JunctionDiode::at_temperature(ampere(4e-12), number(1.08), temperature, &law)
        .map(DiodeModel::new)
        .unwrap()
        .with_series(ohm(series))
        .unwrap()
        .with_depletion(Depletion::at_temperature(&layer, temperature, reference).unwrap())
        .with_transit(second(60e-9))
        .unwrap()
}

fn spec(resistances: bool) -> PowerMosfetSpec {
    let series = |r: f64| ohm(if resistances { r } else { 0. });
    PowerMosfetSpec {
        threshold: volt(3.1),
        gain: ChannelGain::from_base(45.),
        modulation: PerVolt::from_base(0.015),
        mobility: PerVolt::from_base(0.03),
        triode: number(0.7),
        transition: volt(0.12),
        drain_resistance: series(6e-3),
        source_resistance: series(2e-3),
        gate_source: farad(3.1e-9),
        gate_drain: [farad(0.06e-9), farad(2.4e-9)],
        gate_drain_slope: PerVolt::from_base(0.35),
        threshold_drift: VoltPerKelvin::from_base(6e-3),
        gain_exponent: number(-1.4),
        drain_exponent: number(1.7),
        reference: kelvin(27.),
        ..Default::default()
    }
}

#[test]
fn currents_slopes_and_capacitances_follow_ngspice() {
    let reference = include_str!("../../../examples/semiconductor/power-mosfet.dat");
    let mut worst = [0_f64; 6];
    let mut count = 0;
    for polarity in [Polarity::N, Polarity::P] {
        let sign = if polarity == Polarity::N { 1. } else { -1. };
        for [celsius, vgs, vds, id, gm, gds, cgs, cgd, cds] in rows(reference) {
            let t = kelvin(celsius);
            let make = |resistances: bool| {
                let spec = PowerMosfetSpec {
                    polarity,
                    ..spec(resistances)
                };
                PowerMosfet::new(&spec, body(t, if resistances { 3e-3 } else { 0. }), t).unwrap()
            };
            let v = [volt(sign * vgs), volt(sign * vds)];
            let point = make(true).at(v[0], v[1]).unwrap();
            let charge = make(false).charge(v).unwrap();
            let got = [
                sign * point.drain.into_base(),
                point.gm.into_base(),
                point.gds.into_base(),
                charge.gate_source.capacitance.into_base(),
                charge.gate_drain.capacitance.into_base(),
                charge.drain_source.capacitance.into_base(),
            ];
            // ngspice has a cubic in place of the exponential of a reverse junction.
            let floor = [1e-2, 1e-2, 0.1, 0., 0., 0.];
            for (k, (got, want)) in got
                .into_iter()
                .zip([id, gm, gds, cgs, cgd, cds])
                .enumerate()
            {
                // With a negative drain voltage the slopes of ngspice are not those of its own
                // current: they miss a part of LAMBDA and THETA.
                if vds >= 0. || !(1..=2).contains(&k) {
                    worst[k] = worst[k].max(error(got, want, floor[k]));
                }
            }
            count += 1;
        }
    }
    println!("largest errors {worst:?}");
    assert_eq!(count, 80);
    assert!(worst.iter().all(|&e| e < 2e-6), "{worst:?}");
}

/// The gate charge curve against a transient analysis with 1 mA into the gate, a 20 A load
/// and a 48 V supply.
#[test]
fn gate_charge_follows_the_transient_of_ngspice() {
    let t = kelvin(27.);
    let part = PowerMosfet::new(&spec(true), body(t, 0.), t).unwrap();
    let (supply, load) = (volt(48.), ampere(20.));
    let reference = include_str!("../../../examples/semiconductor/gate-charge.dat");
    let mut worst = 0_f64;
    for [time, gate, _] in rows::<3>(reference) {
        let charge = part
            .gate_charge(volt(gate), supply, load)
            .unwrap()
            .into_base();
        worst = worst.max((charge - 1e-3 * time).abs());
    }
    println!("largest difference {worst:e} C of 8e-8 C");
    // The load line of ngspice moves by the 9 mV of its clamp and by the current that
    // charges the output capacitance. On the plateau either shifts the charge a little.
    assert!(worst < 1.5e-10, "{worst:e}");

    // The plateau is where the drain leaves the supply.
    let plateau = part.plateau(supply, load).unwrap();
    let there = part.at(plateau, supply).unwrap().drain.into_base();
    assert!((there / 20. - 1.).abs() < 1e-12);
    assert!(
        (3.8..3.95).contains(&plateau.into_base()),
        "{}",
        plateau.into_base()
    );
}

#[test]
fn slopes_and_capacitances_are_derivatives() {
    let t = kelvin(80.);
    let part = PowerMosfet::new(&spec(true), body(t, 3e-3), t).unwrap();
    let h = 1e-6;
    for vgs in [-1., 0., 2.6, 3.3, 5., 12.] {
        for vds in [-0.9, -0.3, 1e-3, 0.04, 0.6, 3., 60.] {
            let at = |a: f64, b: f64| part.at(volt(vgs + a), volt(vds + b)).unwrap();
            let current = |a: f64, b: f64| at(a, b).drain.into_base();
            let p = at(0., 0.);
            let scale = 1e-7 * (p.gm.into_base().abs() + p.gds.into_base() + 0.01);
            let gm = (current(h, 0.) - current(-h, 0.)) / (2. * h);
            let gds = (current(0., h) - current(0., -h)) / (2. * h);
            assert!((gm - p.gm.into_base()).abs() < scale, "{vgs} {vds} {gm}");
            assert!((gds - p.gds.into_base()).abs() < scale, "{vgs} {vds} {gds}");
            // The voltages lost in the resistances belong to the channel current.
            let channel = (p.drain + p.body).into_base();
            let [gate, drain] = p.channel.map(|v| v.into_base());
            assert!((vgs - gate - 2e-3 * channel).abs() < 1e-12);
            let drift = 6e-3 * (353.15_f64 / 300.15).powf(1.7);
            assert!((vds - drain - (drift + 2e-3) * channel).abs() < 1e-9);

            let stored = |a: f64, b: f64| part.charge([volt(vgs + a), volt(vds + b)]).unwrap();
            let q = stored(0., 0.);
            let slope = |up: f64, down: f64| (up - down) / (2. * h);
            let miller = |a: f64| stored(a, 0.).gate_drain.charge.into_base();
            let output = |b: f64| stored(0., b).drain_source.charge.into_base();
            assert!(
                error(
                    slope(miller(h), miller(-h)),
                    q.gate_drain.capacitance.into_base(),
                    0.
                ) < 1e-6
            );
            assert!(
                error(
                    slope(output(h), output(-h)),
                    q.drain_source.capacitance.into_base(),
                    0.
                ) < 1e-6
            );
        }
    }
}

/// With the gate on, reverse current flows through the channel and the diode stays off.
#[test]
fn third_quadrant_splits_between_channel_and_body_diode() {
    let t = kelvin(27.);
    let part = PowerMosfet::new(&spec(true), body(t, 3e-3), t).unwrap();
    let on = part.at(volt(10.), volt(-0.2)).unwrap();
    let off = part.at(volt(0.), volt(-0.2)).unwrap();
    assert!(on.drain.into_base() < -13. && on.body.into_base() < 1e-6);
    assert!((off.drain.into_base() / -off.body.into_base() - 1.).abs() < 1e-9);
    // Small signals see the same resistance on both sides of zero.
    let [up, down] = [1e-6, -1e-6].map(|v| part.at(volt(10.), volt(v)).unwrap());
    assert!((up.gds.into_base() / down.gds.into_base() - 1.).abs() < 1e-5);
    // Far below zero the prefactor of the channel stays positive.
    let deep = part.at(volt(10.), volt(-200.)).unwrap();
    assert!(deep.drain.into_base() < -1000. && deep.gds.into_base() > 0.);
}

#[test]
fn unphysical_parameters_are_refused() {
    let t = kelvin(27.);
    let make = |spec: PowerMosfetSpec| PowerMosfet::new(&spec, body(t, 0.), t).is_some();
    let good = spec(true);
    assert!(make(good));
    assert!(!make(PowerMosfetSpec {
        gain: ChannelGain::from_base(-1.),
        ..good
    }));
    assert!(!make(PowerMosfetSpec {
        triode: number(0.),
        ..good
    }));
    assert!(!make(PowerMosfetSpec {
        drain_resistance: ohm(-1e-3),
        ..good
    }));
    assert!(!make(PowerMosfetSpec {
        gate_drain: [farad(2e-9), farad(1e-9)],
        ..good
    }));
    assert!(!make(PowerMosfetSpec {
        gate_drain_slope: PerVolt::from_base(0.),
        ..good
    }));
    assert!(!make(PowerMosfetSpec {
        transition: volt(f64::NAN),
        ..good
    }));
    let part = PowerMosfet::new(&good, body(t, 0.), t).unwrap();
    assert!(part.at(volt(f64::NAN), volt(1.)).is_none());
    assert!(part.plateau(volt(-48.), ampere(20.)).is_none());
    assert!(part.gate_charge(volt(10.), volt(48.), ampere(0.)).is_none());
}
