//! Level 1 MOSFET against ngspice 42, for both polarities and both signs of the drain voltage.
//! `examples/semiconductor/level1-mosfet.cir` writes the reference.
use electra_circuit::semiconductor::{
    ChannelGain, LongChannelNmos, Mosfet, MosfetPoint, MosfetSpec, PerVolt, Polarity,
    ThermodynamicTemperature,
};
mod ngspice;
use ngspice::{ampere, error, kelvin, rows, volt};

fn spec() -> MosfetSpec {
    MosfetSpec {
        threshold: volt(0.8),
        gain: ChannelGain::from_base(600e-6),
        modulation: PerVolt::from_base(0.03),
        body: volt(0.45 * 0.45),
        surface: volt(0.65),
        junctions: [ampere(2e-15); 2],
        reference: kelvin(15.),
        ..Default::default()
    }
}

#[test]
fn both_polarities_follow_ngspice() {
    let reference = include_str!("../../../examples/semiconductor/level1-mosfet.dat");
    let mut worst = [0_f64; 6];
    let mut count = 0;
    for row in rows::<16>(reference) {
        let [celsius, vgs, vds, vbs, ..] = row;
        for (polarity, sign, want) in [
            (Polarity::N, 1., &row[4..10]),
            (Polarity::P, -1., &row[10..16]),
        ] {
            let part = Mosfet::new(&MosfetSpec { polarity, ..spec() }, kelvin(celsius)).unwrap();
            let p = part
                .at(volt(sign * vgs), volt(sign * vds), volt(sign * vbs))
                .unwrap();
            let mut slopes = [p.gm, p.gds, p.gmb].map(|g| g.into_base());
            if vds < 0. {
                // ngspice reports the slopes with drain and source in exchanged places.
                let [gm, gds, gmb] = slopes;
                slopes = [-gm, gds + gm + gmb, -gmb];
            }
            let got = [
                sign * p.drain().into_base(),
                slopes[0],
                slopes[1],
                slopes[2],
                sign * p.source().into_base(),
                sign * p.bulk().into_base(),
            ];
            // ngspice has a cubic in place of the exponential of a reverse junction.
            let floor = [1e-5, 1e-5, 1e-6, 1e-6, 1e-5, 1e-5];
            for (k, (got, &want)) in got.into_iter().zip(want).enumerate() {
                // For a forward bulk junction gmbs of ngspice is not the slope of its own
                // current, whose threshold is a straight line there.
                if k != 3 || vbs <= vds.min(0.) {
                    worst[k] = worst[k].max(error(got, want, floor[k]));
                }
            }
            count += 1;
        }
    }
    println!("largest errors {worst:?}");
    assert_eq!(count, 96);
    assert!(worst.iter().all(|&e| e < 1e-6), "{worst:?}");
}

fn values(p: &MosfetPoint) -> [f64; 3] {
    [p.drain(), p.source(), p.bulk()].map(|i| i.into_base())
}

/// The returned slopes are the derivatives of the currents, also across zero drain voltage
/// and with a transition into weak inversion.
#[test]
fn slopes_are_derivatives_and_currents_balance() {
    for transition in [0., 0.08] {
        let part = Mosfet::new(
            &MosfetSpec {
                transition: volt(transition),
                ..spec()
            },
            kelvin(60.),
        )
        .unwrap();
        let at = |v: [f64; 3]| part.at(volt(v[0]), volt(v[1]), volt(v[2])).unwrap();
        for vgs in [0.31, 0.79, 1.4, 3.] {
            for vds in [-0.6, -0.1, 0., 0.3, 2.7] {
                for vbs in [-2., -0.1, 0.3] {
                    let v = [vgs, vds, vbs];
                    let p = at(v);
                    let sum: f64 = values(&p).iter().sum();
                    let size: f64 = values(&p).iter().map(|i| i.abs()).sum();
                    assert!(sum.abs() <= 1e-15 * size);
                    let h = 1e-6;
                    for (k, slope) in [p.gm, p.gds, p.gmb].into_iter().enumerate() {
                        let step = |d: f64| {
                            let mut v = v;
                            v[k] += d;
                            at(v).channel.into_base()
                        };
                        let difference = (step(h) - step(-h)) / (2. * h);
                        assert!(
                            (difference - slope.into_base()).abs() < 1e-8,
                            "{transition} {v:?} {k}: {difference} {}",
                            slope.into_base()
                        );
                    }
                }
            }
        }
    }
}

/// Below the threshold the current falls by a decade for each `ln(10) / 2` transition widths.
#[test]
fn weak_inversion_has_the_requested_slope() {
    let thermal = 0.0258649;
    let transition = volt(2. * 1.3 * thermal);
    let part = Mosfet::new(
        &MosfetSpec {
            transition,
            reference: kelvin(27.),
            ..spec()
        },
        kelvin(27.),
    )
    .unwrap();
    let current = |vgs: f64| {
        part.at(volt(vgs), volt(2.), volt(0.))
            .unwrap()
            .channel
            .into_base()
    };
    let decade = 1.3 * thermal * 10_f64.ln();
    assert!((current(0.2) / current(0.2 - decade) - 10.).abs() < 1e-3);
    // Far above the threshold nothing changes.
    let sharp = MosfetSpec {
        reference: kelvin(27.),
        ..spec()
    };
    let sharp = Mosfet::new(&sharp, kelvin(27.)).unwrap();
    let want = sharp
        .at(volt(3.), volt(2.), volt(0.))
        .unwrap()
        .channel
        .into_base();
    assert!((current(3.) / want - 1.).abs() < 1e-12);
}

#[test]
fn plain_card_is_the_long_channel_model() {
    let plain = MosfetSpec {
        threshold: volt(1.),
        gain: ChannelGain::from_base(1e-3),
        junctions: [ampere(0.); 2],
        ..Default::default()
    };
    let part = Mosfet::new(&plain, plain.reference).unwrap();
    let old = LongChannelNmos::new(
        volt(1.),
        volt(1.),
        electra_circuit::ElectricConductance::from_base(1e-3),
    )
    .unwrap();
    for (vgs, vds) in [(0.5, 1.), (2., 0.2), (2., 1.), (5., 3.), (1., 0.)] {
        let a = part.at(volt(vgs), volt(vds), volt(0.)).unwrap();
        let b = old.at(volt(vgs), volt(vds)).unwrap();
        assert_eq!((a.drain(), a.gm, a.gds), (b.drain, b.gm, b.gds));
        assert_eq!(a.bulk().into_base(), 0.);
    }
}

#[test]
fn unphysical_parameters_are_refused() {
    let make = |spec: MosfetSpec| Mosfet::new(&spec, kelvin(27.)).is_some();
    assert!(make(spec()));
    assert!(!make(MosfetSpec {
        gain: ChannelGain::from_base(0.),
        ..spec()
    }));
    assert!(!make(MosfetSpec {
        modulation: PerVolt::from_base(-0.1),
        ..spec()
    }));
    assert!(!make(MosfetSpec {
        body: volt(-0.1),
        ..spec()
    }));
    assert!(!make(MosfetSpec {
        surface: volt(0.),
        ..spec()
    }));
    assert!(!make(MosfetSpec {
        threshold: volt(f64::NAN),
        ..spec()
    }));
    assert!(!make(MosfetSpec {
        junctions: [ampere(-1e-15), ampere(0.)],
        ..spec()
    }));
    assert!(Mosfet::new(&spec(), ThermodynamicTemperature::from_base(0.)).is_none());
    let part = Mosfet::new(&spec(), kelvin(27.)).unwrap();
    assert!(part.at(volt(f64::NAN), volt(1.), volt(0.)).is_none());
    assert!(part.at(volt(1.), volt(1.), volt(100.)).is_none());
}
