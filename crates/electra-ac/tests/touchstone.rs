//! Tests for Touchstone v1 `.s1p` and `.s2p` parsing, writing, conversions, and checks.
use electra_ac::{
    Capacitance, Complex64, ElectricConductance, ElectricalImpedance, Frequency, Inductance,
    interconnect::Line,
    touchstone::{DataFormat, FreqUnit, Touchstone1P, Touchstone2P, TouchstoneError},
};

fn close_c(a: Complex64, b: Complex64, tol: f64) {
    let d = a - b;
    assert!(d.re.hypot(d.im) < tol, "expected {b:?}, got {a:?}");
}

#[test]
fn s1p_round_trips_all_formats_and_matches_analytical_impedance() {
    let z0 = ElectricalImpedance::from_base(50.);
    let samples = [
        (
            Frequency::from_base(1e6),
            ElectricalImpedance::from_base(Complex64::new(50., 0.)),
        ),
        (
            Frequency::from_base(1e7),
            ElectricalImpedance::from_base(Complex64::new(100., 50.)),
        ),
        (
            Frequency::from_base(1e8),
            ElectricalImpedance::from_base(Complex64::new(25., -25.)),
        ),
    ];
    let t1 = Touchstone1P::from_impedances(z0, &samples).unwrap();
    assert!(t1.is_passive(1e-12));
    close_c(t1.points[0].1, Complex64::new(0., 0.), 1e-15);
    // For Z = 100 + 50j, Z0 = 50: S11 = (50 + 50j)/(150 + 50j) = (1 + j)/(3 + j) = 0.4 + 0.2j
    close_c(t1.points[1].1, Complex64::new(0.4, 0.2), 1e-14);

    for unit in [FreqUnit::Hz, FreqUnit::KHz, FreqUnit::MHz, FreqUnit::GHz] {
        for fmt in [DataFormat::Ri, DataFormat::Ma, DataFormat::Db] {
            let mut buf = Vec::new();
            t1.write(unit, fmt, &mut buf).unwrap();
            let parsed = Touchstone1P::parse(std::str::from_utf8(&buf).unwrap()).unwrap();
            assert!((parsed.reference.into_base() - 50.).abs() < 1e-12);
            assert_eq!(parsed.points.len(), t1.points.len());
            for (&(f1, s1), &(f2, s2)) in t1.points.iter().zip(&parsed.points) {
                assert!(((f1.into_base() - f2.into_base()) / f1.into_base()).abs() < 1e-12);
                close_c(s1, s2, 1e-11);
            }
        }
    }
}

#[test]
fn s2p_exports_line_handles_comments_and_wrapping_and_checks_passivity() {
    let z0 = ElectricalImpedance::from_base(50.);
    let line = Line::new(
        ElectricalImpedance::from_base(0.5),
        Inductance::from_base(25e-9),
        ElectricConductance::from_base(1e-4),
        Capacitance::from_base(10e-12),
    )
    .unwrap();
    let freqs = [1e7, 1e8, 5e8, 1e9];
    let items: Vec<_> = freqs
        .iter()
        .map(|&f| (Frequency::from_base(f), line))
        .collect();
    let t2 = Touchstone2P::from_lines(z0, &items).unwrap();
    assert!(t2.is_passive(1e-12));
    assert!(t2.max_reciprocity_error() < 1e-15);

    let mut buf = Vec::new();
    t2.write(FreqUnit::MHz, DataFormat::Ma, &mut buf).unwrap();
    let reparsed = Touchstone2P::parse(std::str::from_utf8(&buf).unwrap()).unwrap();
    for (&(f1, s1), &(f2, s2)) in t2.points.iter().zip(&reparsed.points) {
        assert!(((f1.into_base() - f2.into_base()) / f1.into_base()).abs() < 1e-12);
        for r in 0..2 {
            for c in 0..2 {
                close_c(s1[r][c], s2[r][c], 1e-12);
            }
        }
    }

    // Comments and wrapped lines with default Touchstone option header (GHZ S MA R 50).
    let wrapped = r#"
! Leading comment
# ghz s ri r 50 ! inline comment
1.0  0.1 0.0   0.8 0.2
     0.8 0.2   0.1 0.0
2.0
     0.2 0.1   0.7 -0.3   0.7 -0.3   0.2 0.1
"#;
    let w = Touchstone2P::parse(wrapped).unwrap();
    assert_eq!(w.points.len(), 2);
    assert!((w.points[0].0.into_base() - 1e9).abs() < 1e-3);
    assert!((w.points[1].0.into_base() - 2e9).abs() < 1e-3);
    assert!(w.is_passive(1e-12));
    assert!(w.max_reciprocity_error() < 1e-15);

    // Active / gainful two-port fails passivity.
    let active = Touchstone2P::parse("# Hz S RI R 50\n1e6 0 0 2 0 0 0 0 0\n").unwrap();
    assert!(!active.is_passive(1e-6));
}

#[test]
fn rejects_malformed_touchstone_inputs() {
    assert_eq!(
        Touchstone1P::parse("! empty\n"),
        Err(TouchstoneError::Empty)
    );
    assert_eq!(
        Touchstone1P::parse("# GHz Y RI R 50\n1 0 0\n"),
        Err(TouchstoneError::UnsupportedParameter)
    );
    assert_eq!(
        Touchstone1P::parse("# GHz S RI R 0\n1 0 0\n"),
        Err(TouchstoneError::InvalidReference)
    );
    assert_eq!(
        Touchstone1P::parse("# GHz S RI R 50\n0 0 0\n"),
        Err(TouchstoneError::NonPositiveFrequency)
    );
    assert_eq!(
        Touchstone1P::parse("# GHz S RI R 50\n2 0 0\n1 0 0\n"),
        Err(TouchstoneError::NonIncreasingFrequency)
    );
    assert_eq!(
        Touchstone2P::parse("# GHz S RI R 50\n1 0 0 0 0\n"),
        Err(TouchstoneError::MalformedData)
    );
}
