//! Public facet parser contract. Keep this binary single-test so unrelated
//! harness threads cannot contribute to the measured allocation regions.
use electra_metis_probe::mechanical::FacetMesh;
use stats_alloc::{INSTRUMENTED_SYSTEM, Region, Stats, StatsAlloc};
use std::alloc::System;
use tracing::info_span;

#[global_allocator]
static GLOBAL: &StatsAlloc<System> = &INSTRUMENTED_SYSTEM;

fn rejected(input: &str, line: usize, reason: &str) -> Stats {
    let region = Region::new(GLOBAL);
    let error = FacetMesh::parse(input).expect_err("invalid record");
    let stats = region.change();
    assert_eq!(error.line(), line);
    assert_eq!(error.to_string(), format!("line {line}: {reason}"));
    stats
}

#[test]
fn facet_storage_and_exact_projection_contract() {
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .without_time()
            .with_ansi(false)
            .with_test_writer()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .finish(),
    );
    let (short, long) = info_span!("arrange").in_scope(|| {
        let short = "mesh mm 1\nbody board\ntri invalid 1 2 3 4 5 6 7 8 9";
        (short, format!("{short}{}", " 0".repeat(1 << 16)))
    });
    let [few, many] = info_span!("act").in_scope(|| {
        [short, long.as_str()].map(|s| rejected(s, 3, "triangle requires nine coordinates"))
    });
    info_span!("assert").in_scope(|| {
        tracing::info!(?few, ?many, "coordinate arity rejection");
        check_geometry();
        rejected(
            "mesh mm 1\nbody b\ntri bad 1",
            3,
            "triangle requires nine coordinates",
        );
        rejected(
            "mesh mm 1\nbody b\ntri bad 1 2 3 4 5 6 7 8",
            3,
            "invalid triangle coordinate",
        );
        rejected(
            "mesh mm 1\nbody b\ntri NaN 1 2 3 4 5 6 7 8",
            3,
            "triangle coordinates must be finite",
        );
        // The same error and partially parsed body require identical storage,
        // regardless of how many excess tokens follow the tenth coordinate.
        assert_eq!(many, few);
        assert_eq!(
            rejected("mesh mm 1\nend extra", 2, "unknown facet record"),
            Stats::default()
        );
    });
}

fn check_geometry() {
    for scale in [f64::from_bits(1), f64::MIN_POSITIVE, 1.0, f64::MAX] {
        for axis in 0..3 {
            // Only one of the three projected minors is nonzero, equal to
            // ±scale² over the reals, even outside the binary64 product range.
            let mut u = [0.0; 3];
            let mut v = u;
            u[axis] = scale;
            v[(axis + 1) % 3] = -scale;
            for [a, b] in [[u, v], [v, u]] {
                let fields = [a, b]
                    .concat()
                    .iter()
                    .map(|x| format!("{x:e}"))
                    .collect::<Vec<_>>();
                let input = format!("mesh mm 1\nbody mm\ntri 0 0 0 {}\nend", fields.join(" "));
                let mesh = FacetMesh::parse(&input).unwrap();
                let vertices = mesh.bodies[0].triangles[0].vertices;
                for (point, expected) in vertices[1..].iter().zip([a, b]) {
                    assert_eq!(
                        [point.x, point.y, point.z].map(|x| x.millimetres()),
                        expected
                    );
                }
            }
        }
        let input = format!(
            "mesh mm 1\nbody mm\ntri -{scale:e} -{scale:e} 0 0 0 0 {scale:e} {scale:e} 0\nend"
        );
        rejected(&input, 3, "triangle is degenerate");
    }
    // A single ULP moves the third point off y=x.
    for y in [2.0_f64.next_down(), 2.0_f64.next_up()] {
        let input = format!("mesh mm 1\nbody mm\ntri 0 0 0 1 1 0 2 {y} 0\nend");
        assert!(FacetMesh::parse(&input).is_ok());
    }
}
