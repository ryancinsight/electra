use electra_ac::touchstone::{SolStandards, Touchstone1P, Touchstone2P};
use tracing::info_span;

fn load([s, o, m]: [&str; 3]) -> [Touchstone1P; 3] {
    [s, o, m].map(|name| Touchstone1P::parse(&std::fs::read_to_string(name).unwrap()).unwrap())
}

fn observations([short, open, load]: &[Touchstone1P; 3]) -> SolStandards<'_> {
    SolStandards { short, open, load }
}

#[test]
fn asymmetric_launches() {
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .with_test_writer()
            .finish(),
    );
    let _scope = info_span!("ABCD", samples = 401).entered();
    let (first, last, [thru, raw, launch, exit, target]) = info_span!("arrange").in_scope(|| {
        (
            load(["ls", "lo", "lm"]),
            load(["rs", "ro", "rm"]),
            ["thru", "raw", "launch", "exit", "target.s2p"]
                .map(|name| Touchstone2P::parse(&std::fs::read_to_string(name).unwrap()).unwrap()),
        )
    });
    // Bound the test condition explicitly. SOL contrasts above 1/8 and
    // transmission above 1/4 bound each division amplification by 8 and
    // each inverse pair by 16. Budget 256 unit-scale real roundings per
    // transform, and apply both inverse pair bounds to the DUT.
    let resolution = 256. * 8. * f64::EPSILON;
    let (l, r, dut) = info_span!("act").in_scope(|| {
        let (l, r) = thru
            .extract_fixtures(observations(&first), observations(&last), resolution)
            .unwrap();
        let dut = raw.deembed_left(&l).unwrap().deembed_right(&r).unwrap();
        (l, r, dut)
    });
    info_span!("assert").in_scope(|| {
        for [s, o, m] in [&first, &last] {
            for i in 0..401 {
                let [a, b, c] = [s, o, m].map(|table| table.points[i].1);
                for contrast in [a - b, b - c, c - a] {
                    assert!(contrast.norm() > 0.125);
                }
            }
        }
        let mut peak = 0_f64;
        let mut flips = 0;
        for (got, want, bound) in [
            (&l, &launch, resolution),
            (&r, &exit, resolution),
            (&dut, &target, resolution * 16. * 16.),
        ] {
            assert_eq!((got.points.len(), want.points.len()), (401, 401));
            assert_eq!(got.reference, want.reference);
            for ((f, a), (freq, b)) in got.points.iter().zip(&want.points) {
                assert_eq!(f, freq);
                assert!(b[1][0].norm() > 0.25);
                if b[1][0].re < 0. {
                    flips += 1;
                }
                for (x, y) in a.as_flattened().iter().zip(b.as_flattened()) {
                    let diff = (*x - *y).norm();
                    assert!(diff < bound, "{f:?} {x:?} vs {y:?}");
                    peak = peak.max(diff);
                }
            }
        }
        assert!(flips > 0);
        assert!(
            thru.extract_fixtures(observations(&first), observations(&first), resolution)
                .is_err()
        );
        tracing::info!(peak, flips, "calibration and independent DUT recovery");
    });
}
