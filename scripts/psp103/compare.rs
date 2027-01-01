//! Public model consumer, compiled separately from the production graph.
use aequitas::systems::si::quantities::{ElectricPotential, ThermodynamicTemperature};
use electra_circuit::{
    Dimensionless,
    semiconductor::{PerVolt, Polarity, Psp103Spec},
};
use tracing::info_span;

#[test]
fn compare() {
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .with_test_writer()
            .finish(),
    );
    let data = std::fs::read_to_string("vectors").unwrap();
    let mut values = Vec::new();
    for (index, line) in data.lines().enumerate() {
        let _span = info_span!("Psp103", index).entered();
        let [kind, g, d, s, b, x, sat, body, gate]: [f64; 9] = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let model = info_span!("arrange").in_scope(|| {
            Psp103Spec {
                polarity: if kind > 0. { Polarity::N } else { Polarity::P },
                mobility_reduction: PerVolt::from_base(0.),
                velocity_saturation: PerVolt::from_base(sat),
                dibl: Dimensionless::from_base(0.),
                channel_length_modulation: Dimensionless::from_base(0.),
                ..Default::default()
            }
            .with_xcor(x)
            .with_thesatb(body)
            .with_thesatg(gate)
            .build(ThermodynamicTemperature::from_base(300.15))
            .unwrap()
        });
        let point = info_span!("act")
            .in_scope(|| model.evaluate([g - s, d - s, b - s].map(ElectricPotential::from_base)));
        info_span!("assert").in_scope(|| {
            let current = point.drain_current.into_base();
            let slope = point.output_conductance.into_base();
            assert!(current.is_finite() && slope.is_finite());
            assert!(if s == d {
                current == 0. && slope > 0.
            } else {
                current * (d - s) > 0.
            });
            values.push(format!("{current} {slope}"));
        });
    }
    std::fs::write("native", values.join("\n")).unwrap();
}
