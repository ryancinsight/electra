//! Power MOSFET against the VDMOS model of ngspice 42. The decks `power-mosfet.cir` and
//! `gate-charge.cir` in `examples/semiconductor` write the references.
use electra_circuit::ElectricPotential;
use electra_circuit::semiconductor::{
    ChannelGain, Depletion, DepletionSpec, DiodeModel, ElectricCharge, JunctionDiode, PerVolt,
    Polarity, PowerMosfet, PowerMosfetSpec, SaturationLaw, ThermodynamicTemperature, VoltPerKelvin,
};
use electra_circuit::transient::Capacitance;
mod ngspice;
use ngspice::{ampere, error, farad, kelvin, number, ohm, rows, second, volt};

/// Temperature in °C at which the data of the part hold in both decks.
const NOMINAL: f64 = 60.;

fn body(temperature: ThermodynamicTemperature, series: f64) -> DiodeModel {
    let reference = kelvin(NOMINAL);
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
        reference: kelvin(NOMINAL),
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
        (4.0..4.1).contains(&plateau.into_base()),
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
            let drift = 6e-3 * (353.15_f64 / (NOMINAL + 273.15)).powf(1.7);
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

/// The series resistances can raise the current: with a reversed drain through the channel
/// length modulation, and in a depletion part through the mobility.
/// `examples/semiconductor/reverse-channel.cir` writes the reference.
#[test]
fn resistances_that_raise_the_current_follow_ngspice() {
    let t = kelvin(27.);
    let blocked = || {
        let junction = JunctionDiode::new(ampere(1e-30), number(50.), t).unwrap();
        DiodeModel::new(junction)
    };
    let plain = PowerMosfetSpec {
        transition: volt(0.1),
        reference: t,
        ..Default::default()
    };
    let first = PowerMosfetSpec {
        threshold: volt(3.632),
        gain: ChannelGain::from_base(17.76),
        modulation: PerVolt::from_base(0.084),
        triode: number(2.564),
        drain_resistance: ohm(0.275e-3),
        source_resistance: ohm(8.4e-3),
        ..plain
    };
    let second = PowerMosfetSpec {
        threshold: volt(-8.),
        gain: ChannelGain::from_base(0.5),
        modulation: PerVolt::from_base(0.02),
        mobility: PerVolt::from_base(0.5),
        drain_resistance: ohm(10e-3),
        source_resistance: ohm(50e-3),
        ..plain
    };
    let bare = |spec: PowerMosfetSpec| PowerMosfetSpec {
        drain_resistance: ohm(0.),
        source_resistance: ohm(0.),
        ..spec
    };
    let build = |spec| PowerMosfet::new(&spec, blocked(), t).unwrap();
    let parts = [first, second].map(build);
    let channels = [first, second].map(|spec| build(bare(spec)));
    let reference = include_str!("../../../examples/semiconductor/reverse-channel.dat");
    let (mut worst, mut raised) = (0_f64, [0; 2]);
    for [_, vg1, vd1, id1, vg2, vd2, id2] in rows(reference) {
        for (k, [gate, drain, want]) in [[vg1, vd1, id1], [vg2, vd2, id2]].into_iter().enumerate() {
            let point = parts[k].at(volt(gate), volt(drain)).unwrap();
            let got = point.drain.into_base();
            worst = worst.max(error(got, want, 1e-3));
            // The channel alone carries the same current at the voltages inside.
            let [inner_gate, inner_drain] = point.channel;
            let inside = channels[k]
                .at(inner_gate, inner_drain)
                .unwrap()
                .drain
                .into_base();
            assert!(
                (inside - got).abs() <= 1e-10 * got.abs(),
                "{gate} {drain}: {got} {inside}"
            );
            let ideal = channels[k]
                .at(volt(gate), volt(drain))
                .unwrap()
                .drain
                .into_base();
            raised[k] += usize::from(got.abs() > 1.001 * ideal.abs());
        }
    }
    println!("largest error {worst:e}, raised {raised:?}");
    assert!(worst < 1e-8, "{worst:e}");
    assert!(raised.iter().all(|&n| n > 0), "{raised:?}");
}

/// The charges are typed functions of one voltage that rise, as a capacitor with a curve
/// needs them, and make up the charges of the whole part.
#[test]
fn charges_are_curves_over_their_own_voltage() {
    /// Capacitance between the ends of equal pieces, from the difference of the charge.
    fn slopes(
        [low, high]: [ElectricPotential; 2],
        pieces: u32,
        mut stored: impl FnMut(ElectricPotential) -> ElectricCharge,
    ) -> Vec<Capacitance> {
        let step = (high - low) / f64::from(pieces);
        let at = |k: u32| low + step * f64::from(k);
        (0..pieces)
            .map(|k| (stored(at(k + 1)) - stored(at(k))) / step)
            .collect()
    }
    let t = kelvin(27.);
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(1e-9),
        ..Default::default()
    })
    .unwrap();
    for (polarity, sign) in [(Polarity::N, 1.), (Polarity::P, -1.)] {
        let spec = PowerMosfetSpec {
            polarity,
            ..spec(true)
        };
        let part = PowerMosfet::new(&spec, body(t, 0.), t).unwrap();
        // The junctions block below zero, and that of the part from drain to source above.
        let blocked = [volt(-40.), volt(0.5)];
        let drain = if sign > 0. {
            [volt(-0.5), volt(40.)]
        } else {
            blocked
        };
        let curves = [
            slopes(blocked, 81, |v| part.gate_drain_charge(v).unwrap().charge),
            slopes(drain, 81, |v| part.drain_source_charge(v).unwrap().charge),
            slopes(blocked, 81, |v| layer.at(v).unwrap().charge),
        ];
        assert!(curves.iter().flatten().all(|&c| c > farad(0.)));
        let whole = part.charge([volt(sign * 4.), volt(sign * 30.)]).unwrap();
        let gate_drain = part.gate_drain_charge(volt(sign * -26.)).unwrap();
        let drain_source = part.drain_source_charge(volt(sign * 30.)).unwrap();
        assert_eq!(
            (whole.gate_drain, whole.drain_source),
            (gate_drain, drain_source)
        );
        assert!(sign * drain_source.charge.into_base() > 0.);
        assert!(sign * gate_drain.charge.into_base() < 0.);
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

/// The output curve of a part in a switched circuit holds the charges of the model.
#[test]
fn output_curve_holds_the_charges_of_the_part() {
    use electra_circuit::transient::circuit::CapacitanceCurve;
    let t = kelvin(NOMINAL);
    let part = PowerMosfet::new(&spec(true), body(t, 3e-3), t).unwrap();
    let curve = CapacitanceCurve::output(&part, volt(60.), 200).unwrap();
    let total = curve.stored(volt(60.)).into_base();
    for v in [0.2, 1., 5., 20., 60.] {
        let charge = |p: Option<electra_circuit::semiconductor::ChargePoint>| p.unwrap();
        let own = charge(part.drain_source_charge(volt(v)));
        let gate = charge(part.gate_drain_charge(volt(-v)));
        let want = own.charge.into_base() - gate.charge.into_base();
        let got = curve.stored(volt(v)).into_base();
        assert!(
            (got - want).abs() < 2e-4 * total,
            "{got:e} C against {want:e} C at {v} V"
        );
        let want = own.capacitance.into_base() + gate.capacitance.into_base();
        let got = curve.slope(volt(v)).into_base();
        assert!(
            (got - want).abs() < 0.06 * want,
            "{got:e} F against {want:e} F at {v} V"
        );
    }
    let channel = PowerMosfetSpec {
        polarity: Polarity::P,
        ..spec(true)
    };
    let mirrored = PowerMosfet::new(&channel, body(t, 3e-3), t).unwrap();
    for (part, peak) in [(&part, f64::NAN), (&part, -60.), (&mirrored, 60.)] {
        assert!(CapacitanceCurve::output(part, volt(peak), 20).is_err());
    }
    assert!(CapacitanceCurve::output(&mirrored, volt(-60.), 20).is_ok());
}
