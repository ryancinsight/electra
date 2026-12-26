//! Parameters of statistical analyses, and `.raw` files of ngspice.
use electra_circuit::nonlinear::NewtonOptions;
use electra_circuit::{
    CornerSpec, ElectricPotential, MonteCarloSpec, OwnedNonlinearPoint, ParamDistribution, RawData,
    RawFile, RawVariable, corner_analysis, dc_sensitivity, monte_carlo, parse_nonlinear,
};

const DECK: &str = "\
* a divider
.param vin=2 r1=1k
+ r2={3*r1} shift=0
V1 in 0 {vin+shift}
R1 in out {r1}
R2 out 0 {r2}
R3 warm 0 1k
I1 0 warm 1m
.options temp=27
.end ; the last card
";

fn volts(point: &OwnedNonlinearPoint, node: &str) -> f64 {
    let mut volts = point.volts.iter();
    let (_, volts) = volts.find(|(name, _)| name.as_ref() == node).unwrap();
    volts.into_base()
}

fn corner(params: &[(&str, f64)], celsius: Option<f64>) -> CornerSpec {
    CornerSpec {
        name: "corner".into(),
        params: params
            .iter()
            .map(|&(name, value)| (name.into(), value))
            .collect(),
        temp_celsius: celsius,
    }
}

#[test]
fn corners_reach_all_that_depends_on_a_parameter() {
    let deck = DECK.to_owned();
    let solve = |params: &[(&str, f64)], celsius| {
        let corners = [corner(params, celsius)];
        corner_analysis(&deck, &corners, NewtonOptions::default())
    };
    let out = |params: &[(&str, f64)]| volts(&solve(params, None).unwrap()[0].point, "out");
    assert!((out(&[]) - 1.5).abs() < 1e-12);
    // The other resistor follows the first one.
    assert!((out(&[("R1", 5.)]) - 1.5).abs() < 1e-12);
    assert!((out(&[("r2", 1e3), ("vin", 4.)]) - 2.).abs() < 1e-12);
    // Every digit of the value counts.
    let value = 2. + f64::EPSILON * 2.;
    let read = parse_nonlinear(&deck.replace("vin=2", &format!("vin={value:e}"))).unwrap();
    assert_eq!(read.parameter("VIN"), Some(value));
    for (params, part) in [
        (&[("r3", 1.)][..], "no parameter 'r3'"),
        (&[("vin", f64::NAN)], "not finite"),
        (&[("vin", 1.), ("VIN", 2.)], "two values"),
    ] {
        let error = solve(params, None).unwrap_err().to_string();
        assert!(error.contains(part), "{error}");
    }
    assert!(solve(&[], Some(-300.)).is_err());
}

#[test]
fn a_corner_replaces_the_temperature_of_the_options() {
    let deck = "I1 0 a 1m\nD1 a 0 DM\n.model DM D(IS=1e-14)\n.options temp=100\n.end\n";
    let solve = |deck: &str, celsius| {
        let corners = [corner(&[], celsius)];
        let found = corner_analysis(deck, &corners, NewtonOptions::default()).unwrap();
        volts(&found[0].point, "a")
    };
    let cold = solve(&deck.replace("100", "0"), None);
    assert!((solve(deck, None) - cold).abs() > 0.1);
    assert_eq!(solve(deck, Some(0.)), cold);
}

#[test]
fn trials_need_parameters_of_the_deck() {
    let deck = DECK.to_owned();
    let run = |name: &str| {
        let half_width = 1.;
        let spec = MonteCarloSpec {
            trials: 400,
            seed: 7,
            distributions: vec![(
                name.into(),
                ParamDistribution::Uniform {
                    nominal: 2.,
                    half_width,
                },
            )],
        };
        monte_carlo(&deck, &spec, NewtonOptions::default())
    };
    assert!(run("vni").unwrap_err().to_string().contains("'vni'"));
    let out = run("vin").unwrap().nodes["out"];
    // Three quarters of a uniform distribution with a deviation of 1 / √3, within 4 σ.
    assert!((out.mean.into_base() - 1.5).abs() < 0.09);
    assert!((out.std_dev.into_base() - 0.75 / 3_f64.sqrt()).abs() < 0.04);
    assert!(out.min.into_base() > 0.75 && out.max.into_base() < 2.25);
}

#[test]
fn sensitivities_match_their_derivatives() {
    let deck = DECK.to_owned().replace("r2={3*r1}", "r2=3k");
    let names = ["vin", "r1", "r2", "shift"];
    let found = dc_sensitivity(&deck, &names, NewtonOptions::default()).unwrap();
    let slope = |param: &str| {
        let mut found = found.iter();
        found.find(|e| e.param == param && e.node == "out").unwrap()
    };
    // The parameter of zero has a sensitivity too.
    for (param, exact) in [
        ("vin", 0.75),
        ("r1", -2. * 3e3 / 16e6),
        ("r2", 2. * 1e3 / 16e6),
        ("shift", 0.75),
    ] {
        let error = (slope(param).dv_dp / exact - 1.).abs();
        assert!(error < 1e-9, "{param} {error}");
    }
    assert!((slope("r1").normalized + 0.25).abs() < 1e-9);
    // The voltage of a diode by its current: Vt / I, and by an offset that is zero.
    let deck = "* d\n.param i=1m tiny=0\nI1 0 a {i+tiny}\nD1 a 0 DM\n.model DM D(IS=1e-14)\n.end\n";
    let options = NewtonOptions {
        leakage: electra_circuit::ElectricConductance::from_base(0.),
        ..Default::default()
    };
    let exact = 1.380_649e-23 * 300.15 / 1.602_176_634e-19 / (1e-3 + 1e-14);
    for entry in dc_sensitivity(deck, &["i", "tiny"], options).unwrap() {
        let error = (entry.dv_dp / exact - 1.).abs();
        assert!(error < 1e-7, "{entry:?} {exact}");
    }
}

#[test]
fn sensitivities_hold_at_any_size_of_the_parameter() {
    let options = NewtonOptions::default();
    let slope = |deck: &str| {
        let found = dc_sensitivity(deck, &["p"], options).unwrap();
        found.iter().find(|e| e.node == "b").unwrap().dv_dp
    };
    // A junction on top of a high voltage: r / (r + Vt / I), with the current of 100 V.
    let diode = |volts: f64| {
        let base = volts - 0.6;
        slope(&format!(
            "* j\n.param p={volts}\nV1 a 0 {{p}}\nV2 c 0 {base}\nD1 a b DM\nR1 b c 1\n\
             .model DM D(IS=1e-14)\n.end\n"
        ))
    };
    for volts in [1., 100., 1000., 5000.] {
        let error = (diode(volts) / 0.004_548_24 - 1.).abs();
        assert!(error < 1e-5, "{volts} {error}");
    }
    for value in [1e-15, 1e-30, -1e-9, 0.3, 1e6] {
        let found = slope(&format!(
            "* d\n.param p={value:e}\nV1 a 0 {{1+p}}\nR1 a b 1k\nR2 b 0 1k\n.end\n"
        ));
        assert!((found - 0.5).abs() < 1e-9, "{value} {found}");
    }
    // A small and steep signal beside a high voltage.
    let deck = "* s\n.param p=1\nV1 b 0 {1e-6*tanh(1e4*(p-1.00001))}\nR1 b 0 1k\nV2 c 0 1e4\n\
                R2 c 0 1k\n.end\n";
    let exact = 1e-2 / 0.1_f64.cosh().powi(2);
    let found = slope(deck);
    assert!((found / exact - 1.).abs() < 1e-6, "{found} {exact}");
    // Without influence.
    for value in [0., 1e-12, 5.] {
        let found = slope(&format!(
            "* d\n.param p={value:e}\nV1 a 0 3\nR1 a b 1.7k\nR2 b 0 1k\nC1 b 0 {{1+p}}\n.end\n"
        ));
        assert!(found.abs() < 1e-12, "{value} {found}");
    }
}

#[test]
fn an_override_can_mend_a_value() {
    let deck = "* m\n.param x=0 y={1/x}\nV1 a 0 {y}\nR1 a 0 1\n.end\n";
    let corners = [corner(&[("x", 2.)], None)];
    let found = corner_analysis(deck, &corners, NewtonOptions::default()).unwrap();
    assert_eq!(volts(&found[0].point, "a"), 0.5);
}

/// Two plots of ngspice 42 in one file, by `write` with `appendwrite`.
const NGSPICE: &str = "\
Title: * t
Date: Fri Dec 25 19:14:02  2026
Plotname: DC transfer characteristic
Flags: real
No. Variables: 2
No. Points: 2
Variables:
\t0\tv(v-sweep)\tvoltage
\t1\tv(out)\tvoltage
Values:
 0\t0.000000000000000e+00
\t0.000000000000000e+00

 1\t1.000000000000000e+00
\t5.000000000000000e-01

Title: * t
Date: Fri Dec 25 19:14:02  2026
Plotname: AC Analysis
Flags: complex
No. Variables: 2
No. Points: 1
Variables:
\t0\tfrequency\tfrequency grid=3
\t1\tv(out)\tvoltage
Values:
 0\t1.000000000000000e+03,0.000000000000000e+00
\t5.000000000000000e-01,-2.500000000000000e-01

";

#[test]
fn files_with_several_plots_are_read_whole() {
    let plots = RawFile::parse_all(NGSPICE.as_bytes()).unwrap();
    assert_eq!(plots.len(), 2);
    let sweep = RawData::Real(vec![vec![0., 0.], vec![1., 0.5]]);
    assert_eq!(plots[0].data, sweep);
    assert_eq!(plots[1].plotname, "AC Analysis");
    let RawData::Complex(rows) = &plots[1].data else {
        panic!("{plots:?}");
    };
    assert_eq!((rows[0][1].re, rows[0][1].im), (0.5, -0.25));
    let error = RawFile::parse(NGSPICE.as_bytes()).unwrap_err();
    assert!(error.contains("2 plots"), "{error}");
    // Binary plots follow each other without a gap, even if a number ends like a space.
    let mut bytes = Vec::new();
    for plot in &plots {
        plot.write_binary(&mut bytes).unwrap();
    }
    assert_eq!(RawFile::parse_all(&bytes).unwrap(), plots);
    bytes.push(b'x');
    assert!(RawFile::parse_all(&bytes).is_err());
}

#[test]
fn numbers_keep_their_digits_and_bad_files_are_errors() {
    let half = |v| ("out".to_owned(), ElectricPotential::from_base(v));
    let points = [
        (0.1 + 0.2, vec![half(1. / 3.)], vec![]),
        (f64::MIN_POSITIVE, vec![half(-1e300)], vec![]),
    ];
    let mut raw = RawFile::from_dc_sweep("t", "v(v-sweep)", "voltage", &points);
    let mut text = Vec::new();
    raw.write_ascii(&mut text).unwrap();
    assert_eq!(RawFile::parse(&text).unwrap(), raw);
    let text = String::from_utf8(text).unwrap();
    for (from, to) in [
        ("Flags: real", "Flags: real fastaccess"),
        ("\n 1\t", "\n 7\t"),
        ("Points: 2", "Points: 3"),
        ("Points: 2", "Points: 1"),
        ("Points: 2", "Points: 18446744073709551615"),
    ] {
        let changed = text.replace(from, to);
        assert_ne!(changed, text);
        assert!(RawFile::parse(changed.as_bytes()).is_err(), "{to}");
    }
    // Cut within the last number, and a title in Latin-1.
    assert!(RawFile::parse(&text.as_bytes()[..text.len() - 2]).is_err());
    let mut bytes = text.into_bytes();
    bytes[7] = 0xb5;
    assert!(RawFile::parse(&bytes).is_ok());
    raw.variables.push(RawVariable {
        name: "v(b)".into(),
        unit: "voltage".into(),
    });
    assert!(raw.write_ascii(&mut Vec::new()).is_err());
}

#[test]
fn every_solver_writes_the_file_that_was_asked_for() {
    let folder = std::env::temp_dir().join(format!("electra_raw_{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let linear = "* d\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.dc V1 0 2 1\n.end\n";
    let diode = linear.replace(".dc", "D1 0 out DM\n.model DM D(IS=1e-20)\n.dc");
    let decks = [
        (linear, &["reduced", "mna", "direct"][..]),
        (&diode, &["direct"]),
    ];
    let raw_path = folder.join("out.raw");
    for (deck, solvers) in decks {
        let path = folder.join("deck.cir");
        std::fs::write(&path, deck).unwrap();
        for solver in solvers {
            for (mode, exact) in [("op", &[0.5][..]), ("dc", &[0., 0.5, 1.])] {
                let _ = std::fs::remove_file(&raw_path);
                let mut run = std::process::Command::new(env!("CARGO_BIN_EXE_electra"));
                run.arg(mode).arg(&path).arg("--raw").arg(&raw_path);
                if deck == linear {
                    run.args(["--solver", solver]);
                }
                assert!(run.output().unwrap().status.success(), "{mode} {solver}");
                let raw = RawFile::parse(&std::fs::read(&raw_path).unwrap()).unwrap();
                let names = raw.variables.iter();
                let out = names
                    .map(|v| v.name.as_str())
                    .position(|name| name == "v(out)");
                let RawData::Real(rows) = raw.data else {
                    panic!("{mode} {solver}");
                };
                let found: Vec<f64> = rows.iter().map(|row| row[out.unwrap()]).collect();
                assert_eq!(found.len(), exact.len());
                for (found, exact) in found.iter().zip(exact) {
                    assert!(
                        (found - exact).abs() < 1e-6,
                        "{mode} {solver} {found} {exact}"
                    );
                }
            }
        }
    }
    std::fs::remove_dir_all(&folder).unwrap();
}
