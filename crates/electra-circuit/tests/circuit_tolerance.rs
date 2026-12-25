//! Tolerances of whole circuits against closed forms, ngspice 42 and full enumeration.
use electra_circuit::nonlinear::NonlinearCircuit;
use electra_circuit::parse;
use electra_circuit::semiconductor::{Bipolar, DiodeModel, JunctionDiode};
use electra_circuit::tolerance::{
    DividerSensitivity, DividerTolerance, ResistorRange, Samples, Spread, Study, StudyError,
};
use std::fmt::Write;
mod ngspice;
use ngspice::{ampere, amplifier, kelvin, linear, number, ohm, rows, volt};

const NORMAL: f64 = 2.;

fn normal() -> Spread {
    Spread::Normal {
        deviations: number(NORMAL),
    }
}

#[test]
fn divider_gives_its_closed_forms() {
    let net = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap());
    let mut study = Study::new(&net, Default::default());
    study.vary(&["r1"], number(0.05), Spread::Uniform).unwrap();
    study.vary(&["R2"], number(0.05), Spread::Uniform).unwrap();
    let tap = study.voltage("TAP").unwrap();
    let supply = study.current("V1").unwrap();
    let corners = study.corners().unwrap();
    let range = |low: f64, high: f64| ResistorRange::new(ohm(low), ohm(high)).unwrap();
    let closed = DividerTolerance::new(volt(9.), range(950., 1050.), range(1900., 2100.));
    // Bit 0 is the upper resistor here and the high digit there.
    let [ll, lh, hl, hh] = closed.unwrap().corners();
    for (got, want) in corners.values(tap).zip([ll, hl, lh, hh]) {
        assert!((got - want).abs() < volt(1e-14));
    }
    let [most, least] = corners.range(supply);
    assert!((most.into_base() + 9. / 2850.).abs() < 1e-17);
    assert!((least.into_base() + 9. / 3150.).abs() < 1e-17);

    let slopes = study.sensitivity(tap).unwrap();
    let want = DividerSensitivity::at(volt(9.), ohm(1000.), ohm(2000.)).unwrap();
    let want = [
        ("V1", volt(6.)),
        ("R1", want.upper * ohm(1000.)),
        ("R2", want.lower * ohm(2000.)),
    ];
    for (got, (part, change)) in slopes.iter().zip(want) {
        assert_eq!(got.part, part);
        assert!((got.change - change).abs() < volt(1e-13));
    }
}

/// `examples/nonlinear/sensitivity.cir` takes the slopes from two operating points for each
/// part. The `.sens` analysis of ngspice is less exact, because it leaves out the change of
/// the base resistance.
#[test]
fn amplifier_slopes_follow_ngspice() {
    let models = amplifier().map(|spec| Bipolar::new(&spec, kelvin(27.)).unwrap());
    let deck = include_str!("../../../examples/nonlinear/sensitivity.cir");
    let mut net = NonlinearCircuit::new(linear(deck));
    net.bipolar("Q1", ["mid", "base", "lead"], &models[0])
        .unwrap();
    net.bipolar("Q2", ["out", "mid", "top"], &models[1])
        .unwrap();
    let mut study = Study::new(&net, Default::default());
    let out = study.voltage("out").unwrap();
    let slopes = study.sensitivity(out).unwrap();
    let parts = ["R1", "R2", "RC", "RE", "RT", "RL", "VCC"];
    let reference = include_str!("../../../examples/nonlinear/sensitivity.dat");
    for (part, [_, want]) in parts.into_iter().zip(rows(reference)) {
        let got = slopes.iter().find(|s| s.part == part).unwrap();
        let got = got.change.into_base();
        assert!((got / want - 1.).abs() < 1e-6, "{part} {got} {want}");
    }
    assert_eq!(reference.lines().count(), 7);

    // The search along the slopes finds the extremes of all 128 corners.
    for part in parts {
        study.vary(&[part], number(0.05), normal()).unwrap();
    }
    let corners = study.corners().unwrap();
    let [low, high] = corners.range(out);
    let [least, most] = study.extremes(out).unwrap();
    assert!((least.value - low).abs() < volt(1e-9), "{least:?} {low:?}");
    assert!((most.value - high).abs() < volt(1e-9), "{most:?} {high:?}");
    let [lowest, highest] = [least, most].map(|end| end.upper.unwrap());
    assert!(lowest.iter().zip(&highest).all(|(a, b)| a != b));
    let corner = highest
        .iter()
        .rev()
        .fold(0, |n, &up| 2 * n + usize::from(up));
    assert_eq!(corners.values(out).nth(corner), Some(high));
}

/// Slopes of voltages and currents by every kind of part, against differences of two
/// circuits that were read with changed values.
#[test]
fn slopes_of_every_part_match_differences() {
    let values = [
        9., 1e3, 2.2e3, 470., 3e-3, 0.5, 4e-4, 0.2, 50., 1.5e3, 820., 5.1e3,
    ];
    let deck = |values: &[f64; 12]| {
        let [v, r1, r2, r3, i, e, g, f, h, r4, r5, r6] = values;
        format!(
            "V1 a 0 {v}\nR1 a b {r1}\nR2 b 0 {r2}\nR3 b c {r3}\nI1 0 c {i}\nE1 d 0 b c {e}\n\
             G1 c 0 a b {g}\nF1 0 b V1 {f}\nH1 h 0 E1 {h}\nR4 d c {r4}\nR5 h b {r5}\nR6 c 0 {r6}"
        )
    };
    let names = [
        "V1", "R1", "R2", "R3", "I1", "E1", "G1", "F1", "H1", "R4", "R5", "R6",
    ];
    let junction = || JunctionDiode::new(ampere(1e-12), number(1.4), kelvin(27.)).unwrap();
    let model = DiodeModel::new(junction()).with_series(ohm(3.)).unwrap();
    let solve = |values: &[f64; 12]| {
        let mut net = NonlinearCircuit::new(parse(&deck(values)).unwrap());
        net.diode("D1", ["b", "0"], &model).unwrap();
        let mut study = Study::new(&net, Default::default());
        let volts = ["b", "c", "d", "h"].map(|node| study.voltage(node).unwrap());
        let amperes = names.map(|part| study.current(part).unwrap());
        let nominal = study.corners().unwrap();
        let mut out: Vec<f64> = volts.iter().map(|p| nominal.mean(*p).into_base()).collect();
        out.extend(amperes.iter().map(|p| nominal.mean(*p).into_base()));
        let mut slopes: Vec<Vec<f64>> = Vec::new();
        for probe in volts {
            let row = study.sensitivity(probe).unwrap();
            slopes.push(row.iter().map(|s| s.change.into_base()).collect());
        }
        for probe in amperes {
            let row = study.sensitivity(probe).unwrap();
            slopes.push(row.iter().map(|s| s.change.into_base()).collect());
        }
        (out, slopes)
    };
    let (_, slopes) = solve(&values);
    let order: Vec<usize> = deck(&values)
        .lines()
        .map(|line| names.iter().position(|n| line.starts_with(n)).unwrap())
        .collect();
    let step = 1e-5;
    for (column, &part) in order.iter().enumerate() {
        let at = |factor: f64| {
            let mut values = values;
            values[part] *= factor;
            solve(&values).0
        };
        let (up, down) = (at(1. + step), at(1. - step));
        for (output, row) in slopes.iter().enumerate() {
            let want = (up[output] - down[output]) / (2. * step);
            let scale = row.iter().fold(0_f64, |m, s| m.max(s.abs()));
            assert!(
                (row[column] - want).abs() < 1e-7 * scale,
                "output {output} by {}: {} {want}",
                names[part],
                row[column]
            );
        }
    }
}

/// Current sources into one resistor add up, so the moments of the sum are known.
#[test]
fn moments_match_the_distributions() {
    let net = NonlinearCircuit::new(parse("I1 0 a 1m\nI2 0 a 2m\nI3 0 a 0\nR1 a 0 1k").unwrap());
    let mut study = Study::new(&net, Default::default());
    study.vary(&["I1"], number(0.3), Spread::Uniform).unwrap();
    study.vary(&["I2"], number(0.1), normal()).unwrap();
    study
        .vary_current("I3", ampere(0.25e-3), Spread::Uniform)
        .unwrap();
    let sum = study.voltage("a").unwrap();
    let draws = 40_000;
    let samples = study.monte_carlo(2026, draws).unwrap();
    // Variance of a normal distribution cut at two standard deviations, over that of the
    // whole one: 1 - 2 k p(k) / (P(k) - P(-k)).
    let cut = 1. - 4. * 0.053_990_966_513_188_06 / 0.954_499_736_103_641_6;
    let variance = 0.3_f64.powi(2) / 3. + 0.1_f64.powi(2) * cut + 0.25_f64.powi(2) / 3.;
    let deviation = samples.deviation(sum).into_base();
    let error = (variance / draws as f64).sqrt();
    assert!((samples.mean(sum).into_base() - 3.).abs() < 4. * error);
    assert!((deviation / variance.sqrt() - 1.).abs() < 4. / (2. * draws as f64).sqrt());
    let [low, high] = samples.range(sum);
    assert!(low > volt(3. - 0.75) && high < volt(3. + 0.75));

    let half = samples.quantile(sum, number(0.5)).unwrap();
    assert!((samples.share(sum, [low, half]).into_base() - 0.5).abs() < 1e-4);
    assert_eq!(samples.quantile(sum, number(1.)), Some(high));
    assert_eq!(samples.quantile(sum, number(1.1)), None);
}

fn first(samples: &Samples, probe: electra_circuit::tolerance::Probe<Volts>, n: usize) -> Vec<u64> {
    let values = samples.values(probe).take(n);
    values.map(|v| v.into_base().to_bits()).collect()
}
type Volts = aequitas::systems::si::dimensions::ElectricPotential;

/// A longer run continues a shorter one bit for bit, although several threads share it.
#[test]
fn a_seed_fixes_every_sample() {
    let junction = JunctionDiode::new(ampere(1e-14), number(1.), kelvin(27.)).unwrap();
    let model = DiodeModel::new(junction);
    let mut net = NonlinearCircuit::new(parse("V1 in 0 5\nR1 in a 1k\nR2 a 0 10k").unwrap());
    net.diode("D1", ["a", "0"], &model).unwrap();
    let mut study = Study::new(&net, Default::default());
    study.vary(&["V1"], number(0.1), Spread::Uniform).unwrap();
    study.vary(&["R1", "R2"], number(0.2), normal()).unwrap();
    let out = study.voltage("a").unwrap();
    let long = study.monte_carlo(7, 1000).unwrap();
    let short = study.monte_carlo(7, 50).unwrap();
    assert_eq!(long.values(out).len(), 1000);
    assert_eq!(first(&long, out, 50), first(&short, out, 50));
    let other = study.monte_carlo(8, 50).unwrap();
    assert_ne!(first(&short, out, 50), first(&other, out, 50));
    assert_eq!(study.monte_carlo(7, 0).unwrap().values(out).len(), 0);
}

/// The bits of a corner do not depend on the corners before it, also where some of them need
/// another pivot order.
#[test]
fn a_corner_does_not_depend_on_those_before() {
    let junction = JunctionDiode::new(ampere(1e-14), number(1.), kelvin(27.)).unwrap();
    let model = DiodeModel::new(junction);
    let decks = [
        (
            "V1 in 0 9\nR1 in a 100\nR2 a b 82k\nR3 b c 22\nG1 c b b a 68m",
            "b",
        ),
        (
            "V1 in 0 4\nR1 in a 6.8k\nR2 a b 1k\nR3 b c 180\nG1 a 0 b 0 680m",
            "a",
        ),
    ];
    for (deck, anode) in decks {
        let mut net = NonlinearCircuit::new(parse(deck).unwrap());
        net.diode("D1", [anode, "0"], &model).unwrap();
        let corners = |parts: [&str; 4]| {
            let mut study = Study::new(&net, Default::default());
            for part in parts {
                study.vary(&[part], number(0.3), Spread::Uniform).unwrap();
            }
            let out = study.voltage("b").unwrap();
            let mut values: Vec<_> = study.corners().unwrap().values(out).collect();
            values.sort_by(|a, b| a.partial_cmp(b).unwrap());
            values
        };
        assert_eq!(
            corners(["V1", "R1", "R2", "G1"]),
            corners(["G1", "R2", "R1", "V1"])
        );
    }
}

/// The voltage at the end is x / (1 + x)², which is largest at the nominal x = 1.
#[test]
fn the_nominal_value_can_be_an_extreme() {
    let deck = "V1 a 0 1\nR1 a b 1\nR2 b 0 1\nE1 e 0 b 0 1\nR3 e c 1\nR4 c 0 1";
    let net = NonlinearCircuit::new(parse(deck).unwrap());
    let mut study = Study::new(&net, Default::default());
    study
        .vary(&["R1", "R4"], number(0.5), Spread::Uniform)
        .unwrap();
    let out = study.voltage("c").unwrap();
    let [least, most] = study.extremes(out).unwrap();
    assert_eq!(most.upper, None);
    assert!((most.value - volt(0.25)).abs() < volt(1e-15));
    let corner = usize::from(least.upper.unwrap()[0]);
    let corners = study.corners().unwrap();
    assert_eq!(corners.values(out).nth(corner), Some(least.value));
}

#[test]
#[should_panic(expected = "after it took the samples")]
fn samples_do_not_have_a_later_probe() {
    let net = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap());
    let mut study = Study::new(&net, Default::default());
    study.voltage("tap").unwrap();
    let samples = study.monte_carlo(1, 10).unwrap();
    let supply = study.current("V1").unwrap();
    let _ = samples.mean(supply);
}

/// Resistors that move together leave their ratio alone, and tolerances of one part add up.
#[test]
fn common_and_separate_tolerances() {
    let net = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap());
    let mut study = Study::new(&net, Default::default());
    study
        .vary(&["R1", "R2"], number(0.2), Spread::Uniform)
        .unwrap();
    let tap = study.voltage("tap").unwrap();
    let supply = study.current("V1").unwrap();
    let corners = study.corners().unwrap();
    let [low, high] = corners.range(tap);
    assert!((high - low).abs() < volt(1e-14));
    let [most, least] = corners.range(supply);
    assert!((most / least).into_base() - 1.2 / 0.8 < 1e-12);

    study.vary(&["R1"], number(0.01), Spread::Uniform).unwrap();
    let [low, high] = study.corners().unwrap().range(tap);
    // The largest effect is that of 0.8 ± 0.01 of the upper resistor.
    let output = |upper: f64, lower: f64| 9. * lower / (upper + lower);
    assert!((low.into_base() - output(810., 1600.)).abs() < 1e-12);
    assert!((high.into_base() - output(790., 1600.)).abs() < 1e-12);
}

/// Extremes of ladders with many parts agree with every corner, also where a source with no
/// nominal value moves.
#[test]
fn extremes_agree_with_all_corners() {
    let mut deck = String::from("V1 n0 0 10\nVOS n5 m 0\nRM m 0 3.3k\n");
    let mut names = Vec::new();
    for k in 0..6 {
        writeln!(deck, "RS{k} n{k} n{} {}", k + 1, 1000 + 370 * k).unwrap();
        names.push(format!("RS{k}"));
        writeln!(deck, "RP{k} n{} 0 {}", k + 1, 4700 - 410 * k).unwrap();
        names.push(format!("RP{k}"));
    }
    let net = NonlinearCircuit::new(parse(&deck).unwrap());
    let mut study = Study::new(&net, Default::default());
    for name in &names[..11] {
        study.vary(&[name], number(0.1), Spread::Uniform).unwrap();
    }
    study
        .vary_voltage("VOS", volt(0.05), Spread::Uniform)
        .unwrap();
    let end = study.voltage("n6").unwrap();
    let middle = study.current("RS3").unwrap();
    let corners = study.corners().unwrap();
    let [low, high] = corners.range(end);
    let [least, most] = study.extremes(end).unwrap();
    assert!((least.value - low).abs() < volt(1e-12) && (most.value - high).abs() < volt(1e-12));
    let [low, high] = corners.range(middle);
    let [least, most] = study.extremes(middle).unwrap();
    assert!((least.value - low).abs() < ampere(1e-15));
    assert!((most.value - high).abs() < ampere(1e-15));
}

#[test]
fn unsuitable_requests_are_refused() {
    let net = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k").unwrap());
    let mut study = Study::new(&net, Default::default());
    let mut vary = |part: &str, half: f64, spread: Spread| {
        study.vary(&[part], number(half), spread).map(|_| ()).err()
    };
    assert!(matches!(
        vary("R9", 0.1, Spread::Uniform),
        Some(StudyError::UnknownName(name)) if name == "R9"
    ));
    for half in [-0.1, 1., f64::NAN] {
        assert!(matches!(
            vary("R1", half, Spread::Uniform),
            Some(StudyError::Tolerance(_))
        ));
    }
    let narrow = Spread::Normal {
        deviations: number(0.),
    };
    assert!(matches!(
        vary("R1", 0.1, narrow),
        Some(StudyError::Tolerance(_))
    ));
    assert!(vary("R1", 0.6, Spread::Uniform).is_none());
    // Together they could take the resistance to zero.
    assert!(matches!(
        vary("R1", 0.5, Spread::Uniform),
        Some(StudyError::Tolerance(_))
    ));
    assert!(
        study
            .vary(&["R2", "r2"], number(0.1), Spread::Uniform)
            .is_err()
    );
    assert!(
        study
            .vary_voltage("R1", volt(0.1), Spread::Uniform)
            .is_err()
    );
    assert!(
        study
            .vary_current("V1", ampere(0.1), Spread::Uniform)
            .is_err()
    );
    assert!(study.voltage("nowhere").is_err());
    for _ in 0..20 {
        study.vary(&["R2"], number(0.001), Spread::Uniform).unwrap();
    }
    assert!(matches!(
        study.corners(),
        Err(StudyError::TooManyCorners(21))
    ));

    // A sample without a solution is named by its number.
    let junction = JunctionDiode::new(ampere(1e-14), number(1.), kelvin(27.)).unwrap();
    let model = DiodeModel::new(junction);
    let mut shorted = NonlinearCircuit::new(parse("V1 a 0 0.6").unwrap());
    shorted.diode("D1", ["a", "0"], &model).unwrap();
    let mut study = Study::new(&shorted, Default::default());
    study
        .vary_voltage("V1", volt(30.), Spread::Uniform)
        .unwrap();
    study.current("V1").unwrap();
    assert!(matches!(study.corners(), Err(StudyError::Sample(1, _))));
}
