//! Emit finite-Q matching cases for the independent ngspice replay.
use electra_ac::{
    Complex64, Dimensionless, Frequency, Inductance,
    matching::{LowPass, MatchElement, MatchingNetwork, SeriesInductor},
};
use std::f64::consts::TAU;
fn main() {
    for hz in [220e3, 1e6, 2e6, 4e6] {
        let f = Frequency::from_base(hz);
        for q in [10., 100.] {
            let net = MatchingNetwork::<SeriesInductor, LowPass, 1>::new([
                MatchElement::SeriesInductor {
                    inductance: Inductance::from_base(250. / (TAU * hz)),
                    quality: Some(Dimensionless::from_base(q)),
                    ref_freq: f,
                },
            ]);
            for ratio in [0.9, 1., 1.1] {
                let point = net.evaluate(
                    Frequency::from_base(hz * ratio),
                    Complex64::new(50., 0.),
                    Complex64::new(25., -250. / ratio),
                );
                println!(
                    "{hz} {q} {ratio} {:.17e}",
                    point.transducer_power_gain.into_base()
                );
            }
        }
    }
}
