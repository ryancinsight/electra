#[test]
fn compare_networks() {
    use electra_ac::{
        Complex64, ElectricalImpedance,
        touchstone::{Touchstone2P, TouchstoneNP},
    };
    use tracing::info_span;
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .with_test_writer()
            .finish(),
    );
    let _scope = info_span!("scikit_rf", cases = 4096).entered();
    let (fixture, device, measured_left, measured_right, norm) =
        info_span!("arrange").in_scope(|| {
            let read = |name: &str| {
                Touchstone2P::parse(&std::fs::read_to_string(format!("{name}.s2p")).unwrap())
                    .unwrap()
            };
            (
                read("fixture"),
                read("dut"),
                read("left"),
                read("right"),
                std::fs::read_to_string("norm.txt").unwrap(),
            )
        });
    let (left, right, cascade_left, cascade_right, renormalized) =
        info_span!("act").in_scope(|| {
            (
                measured_left.deembed_left(&fixture).unwrap(),
                measured_right.deembed_right(&fixture).unwrap(),
                fixture.cascade(&device).unwrap(),
                device.cascade(&fixture).unwrap(),
                TouchstoneNP::from(device.clone())
                    .renormalize(&[25., 75.].map(ElectricalImpedance::from_base))
                    .unwrap(),
            )
        });
    info_span!("assert").in_scope(|| {
        // The fixture gains exceed 7/16 and |F22 D11| <= 6/256.
        // Thus 1/|1-F22 D11| < 1.025 and the inverse reflection
        // amplification is < 6. For 25/75 ohms, |Γ| <= 1/3 and
        // ||S||∞ <= 6 sqrt(2)/16, giving a solve condition < 1.44.
        // Budget 128 rounded real operations per component at unit
        // scale with up to 8x amplification, u = EPSILON/2.
        let mut peak = 0_f64;
        let mut check = |a: Complex64, b: Complex64| {
            let err = (a - b).norm();
            assert!(err < 512. * f64::EPSILON, "{a:?} vs {b:?}");
            peak = peak.max(err);
        };
        for (got, want) in [
            (&left, &device),
            (&right, &device),
            (&cascade_left, &measured_left),
            (&cascade_right, &measured_right),
        ] {
            assert_eq!((got.points.len(), want.points.len()), (4096, 4096));
            for ((freq, a), (other_freq, b)) in got.points.iter().zip(&want.points) {
                assert_eq!(freq, other_freq);
                for (z, w) in a.as_flattened().iter().zip(b.as_flattened()) {
                    check(*z, *w);
                }
            }
        }
        assert_eq!(renormalized.points.len(), 4096);
        let mut iter = norm.split_whitespace().map(|s| s.parse::<f64>().unwrap());
        for (_, m) in renormalized.points {
            assert_eq!(m.len(), 4);
            for z in m {
                check(
                    z,
                    Complex64::new(iter.next().unwrap(), iter.next().unwrap()),
                );
            }
        }
        assert!(iter.next().is_none());
        tracing::info!(peak, "max absolute error");
    });
}
