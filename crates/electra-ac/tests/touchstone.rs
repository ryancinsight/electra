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
        Touchstone1P::parse("# GHz S RI R 50\n-1 0 0\n"),
        Err(TouchstoneError::NegativeFrequency)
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

#[test]
fn touchstone_v2_nport_triangular_passivity_and_z_y_inversion() {
    use electra_ac::touchstone::{MatrixFormat, TouchstoneNP};

    // Symmetric passive 3-port resistive star/divider written in v2.0 Lower and Upper formats.
    let z0 = ElectricalImpedance::from_base(50.);
    let s3 = vec![
        Complex64::new(0.2, -0.05),
        Complex64::new(0.4, 0.1),
        Complex64::new(0.35, -0.1),
        Complex64::new(0.4, 0.1),
        Complex64::new(0.15, 0.05),
        Complex64::new(0.3, 0.05),
        Complex64::new(0.35, -0.1),
        Complex64::new(0.3, 0.05),
        Complex64::new(0.1, -0.02),
    ];
    let net = TouchstoneNP {
        ports: 3,
        references: vec![z0, ElectricalImpedance::from_base(75.), z0],
        points: vec![(Frequency::from_base(1e9), s3.clone())],
    };
    assert!(net.is_passive(1e-12));
    assert!(net.max_reciprocity_error() < 1e-15);

    for mf in [MatrixFormat::Full, MatrixFormat::Lower, MatrixFormat::Upper] {
        let mut buf = Vec::new();
        net.write_v2(FreqUnit::GHz, DataFormat::Ri, mf, &mut buf)
            .unwrap();
        let reparsed = TouchstoneNP::parse(std::str::from_utf8(&buf).unwrap(), 0).unwrap();
        assert_eq!(reparsed.ports, 3);
        assert_eq!(reparsed.references.len(), 3);
        assert!((reparsed.references[1].into_base() - 75.).abs() < 1e-12);
        for (a, b) in net.points[0].1.iter().zip(&reparsed.points[0].1) {
            close_c(*a, *b, 1e-12);
        }
    }

    // Verify Z * Y = I.
    let z = &net.to_z_parameters().unwrap()[0].1;
    let y = &net.to_y_parameters().unwrap()[0].1;
    for i in 0..3 {
        for j in 0..3 {
            let mut sum = Complex64::new(0., 0.);
            for k in 0..3 {
                sum += z[i * 3 + k] * y[k * 3 + j];
            }
            let want = Complex64::new(if i == j { 1. } else { 0. }, 0.);
            close_c(sum, want, 1e-12);
        }
    }

    // Active 3-port fails passivity check.
    let mut bad = s3;
    bad[0] = Complex64::new(1.5, 0.);
    let active = TouchstoneNP {
        ports: 3,
        references: vec![z0; 3],
        points: vec![(Frequency::from_base(1e9), bad)],
    };
    assert!(!active.is_passive(1e-6));
}

/// Files that other programs write and that the format allows.
#[test]
fn reads_direct_current_noise_and_silence() {
    let direct = "# GHz S RI R 50\n0 1 0\n1 .5 .1\n";
    assert_eq!(Touchstone1P::parse(direct).unwrap().points.len(), 2);
    let noise = "# GHz S MA R 50\n1 .9 0 2 90 .1 0 .5 0\n2 .8 0 2 80 .1 0 .5 0\n\
                 ! noise\n1 .5 .3 20 .2\n1.5 .6 .3 25 .2\n";
    let network = Touchstone2P::parse(noise).unwrap();
    assert_eq!(network.points.len(), 2);
    let broken = noise.replace("1.5 .6 .3 25 .2", "0.5 .6 .3 25 .2");
    assert!(Touchstone2P::parse(&broken).is_err());
    let silent = Touchstone1P::parse("# Hz S DB R 50\n1 -inf 0\n2 -400 0\n").unwrap();
    assert_eq!(silent.points[0].1, Complex64::new(0., 0.));
    let mut text = Vec::new();
    silent
        .write(FreqUnit::Hz, DataFormat::Db, &mut text)
        .unwrap();
    let text = String::from_utf8(text).unwrap();
    assert!(text.contains("1 -inf 0"), "{text}");
    assert_eq!(Touchstone1P::parse(&text).unwrap(), silent);
    let turned = Touchstone1P::parse("# Hz S MA R 50\n1 -.5 0\n").unwrap();
    assert_eq!(turned.points[0].1, Complex64::new(-0.5, 0.));
    // Only the first option line holds.
    let twice = "# MHz S RI R 75\n# GHz S MA R 50\n1 .5 .1\n";
    let twice = Touchstone1P::parse(twice).unwrap();
    assert_eq!(twice.reference.into_base(), 75.);
    assert_eq!(twice.points[0].0.into_base(), 1e6);
}

/// A table with another number of ports has as many numbers, but other lines.
#[test]
fn refuses_records_that_do_not_begin_a_line() {
    for text in [
        "# GHz S RI R 50\n1 .1 .2\n2 .3 .4\n3 .5 .6\n",
        "# GHz S RI R 50\n1 0 0 1 0 1 0 0 0 2 0 0\n1 0 1 0 0 0\n",
    ] {
        let read = Touchstone2P::parse(text);
        // Three one-port records have the nine fields of a two-port record.
        assert!(read.is_err(), "{text}: {read:?}");
    }
    let late = "1 .5 90\n# MHz S RI R 75\n";
    assert_eq!(
        Touchstone1P::parse(late),
        Err(TouchstoneError::InvalidOption)
    );
}

#[test]
fn a_line_without_losses_is_passive() {
    let line = Line::new(
        ElectricalImpedance::from_base(0.),
        Inductance::from_base(25e-9),
        ElectricConductance::from_base(0.),
        Capacitance::from_base(5e-12),
    )
    .unwrap();
    let samples: Vec<_> = (1..=1000)
        .map(|k| (Frequency::from_base(1e7 * f64::from(k)), line))
        .collect();
    let table = Touchstone2P::from_lines(ElectricalImpedance::from_base(50.), &samples).unwrap();
    assert!(table.is_passive(1e-14));
    let general = electra_ac::touchstone::TouchstoneNP::from(table);
    assert!(general.is_passive(1e-13));
}

#[test]
fn frequencies_round_trip_exactly() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut frequency = 0.;
    let points: Vec<_> = (0..5000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            frequency += (state >> 40) as f64 / 977.;
            (Frequency::from_base(frequency), Complex64::new(0.1, 0.2))
        })
        .chain([1., 2.].map(|step| {
            let ulp = f64::from_bits(1e12_f64.to_bits() + step as u64);
            (Frequency::from_base(ulp), Complex64::new(0.1, 0.2))
        }))
        .collect();
    let table = Touchstone1P {
        reference: ElectricalImpedance::from_base(50.),
        points,
    };
    for unit in [FreqUnit::Hz, FreqUnit::KHz, FreqUnit::MHz, FreqUnit::GHz] {
        let mut text = Vec::new();
        table.write(unit, DataFormat::Ri, &mut text).unwrap();
        let back = Touchstone1P::parse(std::str::from_utf8(&text).unwrap()).unwrap();
        assert_eq!(back, table);
    }
}

#[test]
fn a_table_without_meaning_is_neither_written_nor_judged_sound() {
    let nan = Complex64::new(f64::NAN, 0.);
    let zero = Complex64::new(0., 0.);
    let table = Touchstone2P {
        reference: ElectricalImpedance::from_base(50.),
        points: vec![(Frequency::from_base(1.), [[zero, nan], [zero, zero]])],
    };
    assert!(table.max_reciprocity_error().is_nan());
    assert!(!table.is_passive(1.));
    let mut out = Vec::new();
    assert!(table.write(FreqUnit::Hz, DataFormat::Ri, &mut out).is_err());
    let general = electra_ac::touchstone::TouchstoneNP::from(table);
    assert!(general.max_reciprocity_error().is_nan());
    assert!(!general.is_passive(1.));
    let negative = Touchstone1P {
        reference: ElectricalImpedance::from_base(-5.),
        points: vec![(Frequency::from_base(1.), zero)],
    };
    assert!(
        negative
            .write(FreqUnit::Hz, DataFormat::Ri, &mut out)
            .is_err()
    );
    assert!(out.is_empty());
}

#[test]
fn version_2_keywords_without_support_are_refused() {
    use electra_ac::touchstone::TouchstoneNP;
    let text = |keyword: &str| {
        format!(
            "[Version] 2.0\n# GHz S RI R 50\n[Number of Ports] 1\n{keyword}\n\
             [Number of Frequencies] 1\n[Network Data]\n1 .1 .2\n[End]\n"
        )
    };
    assert!(TouchstoneNP::parse(&text("[Matrix Format] Full"), 0).is_ok());
    assert!(TouchstoneNP::parse(&text("[Mixed-Mode Order] S1"), 0).is_err());
}

/// Version 2 files as the format describes them, and what must not be read from them.
#[test]
fn version_2_sections_are_read_or_refused() {
    use electra_ac::touchstone::{MatrixFormat, TouchstoneNP};
    let read = |text: &str| TouchstoneNP::parse(text, 0);
    let good = "\u{feff}! made elsewhere\n[Version] 2.0\n# GHz S RI R 50\n[Number of Ports] 2\n\
        [Two-Port Data Order] 12_21\n[Number of Frequencies] 1\n[Reference] 50\n75\n\
        [Begin Information]\n[Manufacturer] Acme\n[Reference] 10 20\nany text\n\
        [End Information]\n[Network Data]\n1 .1 0 .2 0 .3 0 .4 0\n\
        [Noise Data]\n1 .5 .3 20 .2\n[End]\n";
    let network = read(good).unwrap();
    assert_eq!(network.references[1].into_base(), 75.);
    let real: Vec<f64> = network.points[0].1.iter().map(|z| z.re).collect();
    assert_eq!(real, [0.1, 0.2, 0.3, 0.4]);
    for (from, to) in [
        ("[Two-Port Data Order] 12_21\n", ""),
        ("[Network Data]\n1", "[Network Data] 1"),
        ("[Reference] 50\n75", "[Reference] 50"),
        ("1 .5 .3 20 .2", "1 .5 .3 20"),
        ("[Noise Data]", "# MHz S MA R 75\n[Noise Data]"),
        ("[Begin Information]", "stray"),
        ("[Number of Ports] 2", "[Number of Ports] 20000"),
        (
            "[Number of Ports] 2",
            "[Number of Ports] 18446744073709551615",
        ),
    ] {
        let text = good.replace(from, to);
        assert_ne!(text, good);
        // A second option line has no effect, and is no error.
        assert_eq!(read(&text).is_ok(), from == "[Noise Data]", "{to}");
    }
    assert_eq!(
        read(&good.replace("[Noise Data]", "# MHz S MA R 75\n[Noise Data]")).unwrap(),
        network
    );
    let mut out = Vec::new();
    let half = network.write_v2(FreqUnit::Hz, DataFormat::Ri, MatrixFormat::Upper, &mut out);
    assert!(half.is_err() && out.is_empty());
    let huge = Touchstone1P {
        reference: ElectricalImpedance::from_base(50.),
        points: vec![(Frequency::from_base(1.), Complex64::new(1.5e308, 1.5e308))],
    };
    assert!(huge.write(FreqUnit::Hz, DataFormat::Ma, &mut out).is_err());
    assert!(huge.write(FreqUnit::Hz, DataFormat::Ri, &mut out).is_ok());
}

#[test]
fn touchstone_2p_cascade_and_deembed_match_transmission_line() {
    use electra_ac::interconnect::Line;
    let z0 = ElectricalImpedance::from_base(50.);
    let line = |len_m: f64| {
        Line::new(
            electra_ac::ElectricalImpedance::from_base(0.5 * len_m),
            electra_ac::Inductance::from_base(300e-9 * len_m),
            electra_ac::ElectricConductance::from_base(1e-4 * len_m),
            electra_ac::Capacitance::from_base(120e-12 * len_m),
        )
        .unwrap()
    };
    let freqs: Vec<Frequency> = (1..=10)
        .map(|k| Frequency::from_base(500e6 * f64::from(k)))
        .collect();
    let sample = |len_m: f64| {
        let l = line(len_m);
        let pts: Vec<_> = freqs.iter().map(|&f| (f, l)).collect();
        Touchstone2P::from_lines(z0, &pts).unwrap()
    };
    let s_a = sample(0.02);
    let s_b = sample(0.03);
    let s_full = sample(0.05);

    let cascaded = s_a.cascade(&s_b).unwrap();
    for ((_, got), (_, want)) in cascaded.points.iter().zip(&s_full.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-12);
            }
        }
    }

    let left_de = s_full.deembed_left(&s_a).unwrap();
    let right_de = s_full.deembed_right(&s_b).unwrap();
    for ((_, got), (_, want)) in left_de.points.iter().zip(&s_b.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-11);
            }
        }
    }
    for ((_, got), (_, want)) in right_de.points.iter().zip(&s_a.points) {
        for r in 0..2 {
            for c in 0..2 {
                assert!((got[r][c] - want[r][c]).norm() < 1e-11);
            }
        }
    }
}

#[test]
fn touchstone_np_renormalize_and_mixed_mode_round_trip() {
    use electra_ac::touchstone::TouchstoneNP;
    let z50 = ElectricalImpedance::from_base(50.);
    let z75 = ElectricalImpedance::from_base(75.);
    // Reciprocal passive lossy transmission-line 2-port (well-conditioned Z and Y matrices).
    let line = electra_ac::interconnect::Line::new(
        electra_ac::ElectricalImpedance::from_base(1.0),
        electra_ac::Inductance::from_base(12e-9),
        electra_ac::ElectricConductance::from_base(1e-3),
        electra_ac::Capacitance::from_base(4e-12),
    )
    .unwrap();
    let s2 = Touchstone2P::from_lines(z50, &[(Frequency::from_base(1e9), line)]).unwrap();
    let np = TouchstoneNP::from(s2);
    let z_orig = np.to_z_parameters().unwrap();
    let asym = np.renormalize(&[z50, z75]).unwrap();
    assert!(
        asym.max_reciprocity_error() < 1e-13,
        "renormalized reciprocal network lost reciprocity: {}",
        asym.max_reciprocity_error()
    );
    let z_asym = asym.to_z_parameters().unwrap();
    for i in 0..4 {
        assert!((z_asym[0].1[i] - z_orig[0].1[i]).norm() < 1e-11);
    }
    let back = asym.renormalize(&[z50, z50]).unwrap();
    for i in 0..4 {
        assert!((back.points[0].1[i] - np.points[0].1[i]).norm() < 1e-12);
    }

    // 4-port symmetric mixed-mode round-trip.
    let s4_mat = vec![
        Complex64::new(0.05, -0.02),
        Complex64::new(0.75, -0.25),
        Complex64::new(0.04, 0.01),
        Complex64::new(0.02, -0.01),
        Complex64::new(0.75, -0.25),
        Complex64::new(0.05, -0.02),
        Complex64::new(0.02, -0.01),
        Complex64::new(0.04, 0.01),
        Complex64::new(0.04, 0.01),
        Complex64::new(0.02, -0.01),
        Complex64::new(0.05, -0.02),
        Complex64::new(0.75, -0.25),
        Complex64::new(0.02, -0.01),
        Complex64::new(0.04, 0.01),
        Complex64::new(0.75, -0.25),
        Complex64::new(0.05, -0.02),
    ];
    let s4 = TouchstoneNP {
        ports: 4,
        references: vec![z50; 4],
        points: vec![(Frequency::from_base(1e9), s4_mat.clone())],
    };
    let mm = s4.to_mixed_mode((0, 2), (1, 3)).unwrap();
    assert!((mm.differential_reference.into_base() - 100.).abs() < 1e-12);
    assert!((mm.common_reference.into_base() - 25.).abs() < 1e-12);
    assert!(mm.points[0].scd[1][0].norm() < 1e-14);
    let rt = mm.to_single_ended((0, 2), (1, 3)).unwrap();
    for (got, want) in rt.points[0].1.iter().zip(&s4_mat) {
        assert!((*got - *want).norm() < 1e-13);
    }
}
