//! Pointwise ngspice 44.2 comparisons. Regenerate with scripts/k-reference.py.
use electra_ac::Complex64;
use electra_circuit::{
    Dimensionless,
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse_nonlinear,
};
use std::f64::consts::TAU;

fn rows<const N: usize>(text: &str) -> Vec<[f64; N]> {
    text.lines()
        .map(|line| {
            let mut values = line.split_whitespace();
            let row = std::array::from_fn(|_| values.next().unwrap().parse::<f64>().unwrap());
            assert!(values.next().is_none() && row.iter().all(|v| v.is_finite()));
            row
        })
        .collect()
}

#[test]
fn bvd_match_against_impedance_and_ngspice() {
    let deck = include_str!("../../../examples/nonlinear/match180.cir");
    let reference = rows::<5>(include_str!("../../../examples/nonlinear/match180.dat"));
    let points = parse_nonlinear(deck)
        .unwrap()
        .ac_sweep(NewtonOptions::default())
        .unwrap();
    assert_eq!((points.len(), reference.len()), (41, 41));
    let mut peak = [0f64; 4];
    for (i, (point, [hz, vr, vi, ir, ii])) in points.iter().zip(reference).enumerate() {
        assert!((point.frequency.into_base() - hz).abs() < 1e-6);
        assert!((hz - (160000. + 1000. * i as f64)).abs() < 1e-6);
        let v = |node: &str| {
            point
                .volts
                .iter()
                .find(|(n, _)| &**n == node)
                .unwrap()
                .1
                .into_base()
        };
        let actual = v("out");
        let current = (v("p") - v("src")) / 50.;
        // Reduce the secondary load first. Electra uses MNA instead.
        let s = Complex64::new(0., TAU * hz);
        let one = Complex64::from(1.);
        let branch = s * 6.514994e-3 + 200. + one / (s * 120e-12);
        let load = one / (s * 1.5e-9 + one / branch);
        let cross = s * (0.98 * 360e-6);
        let z2 = s * 720e-6 + load;
        let drive = one / (s * 180e-6 + 50. - cross * cross / z2);
        let secondary = load * cross * drive / z2;
        let diffs = [
            (actual - secondary).norm(),
            (current + drive).norm(),
            (actual - Complex64::new(vr, vi)).norm(),
            (current - Complex64::new(ir, ii)).norm(),
        ];
        for (j, err) in diffs.into_iter().enumerate() {
            assert!(err < [1e-10, 1e-12, 1e-9, 1e-11][j], "{hz} {j} {err:e}");
            peak[j] = peak[j].max(err);
        }
    }
    eprintln!("AC maximum complex errors [theory V,A, ngspice V,A] {peak:?}");
}

fn transient<const N: usize>(
    deck: &str,
    reference: &str,
    count: usize,
    nodes: &[&str],
    currents: &[&str],
    limits: [f64; N],
) {
    let run = parse_nonlinear(deck)
        .unwrap()
        .transient(
            NewtonOptions::default(),
            TransientAccuracy {
                relative: Dimensionless::from_base(1e-8),
                ..TransientAccuracy::LINEAR
            },
        )
        .unwrap();
    let data = rows::<N>(reference);
    assert_eq!((run.samples.len(), data.len()), (count, count));
    assert_eq!(nodes.len() + currents.len() + 1, N);
    let mut peak = [0f64; N];
    let mut last = -1.;
    for (sample, row) in run.samples.iter().zip(data) {
        assert!(row[0] > last);
        last = row[0];
        let values = std::iter::once(sample.time.into_base())
            .chain(nodes.iter().map(|node| {
                sample
                    .volts
                    .iter()
                    .find(|(n, _)| &**n == *node)
                    .unwrap()
                    .1
                    .into_base()
            }))
            .chain(currents.iter().map(|name| {
                sample
                    .amperes
                    .iter()
                    .find(|(n, _)| &**n == *name)
                    .unwrap()
                    .1
                    .into_base()
            }));
        for (j, (got, want)) in values.zip(row).enumerate() {
            let error = (got - want).abs();
            assert!(error.is_finite(), "{nodes:?} {last} {j}");
            peak[j] = peak[j].max(error);
        }
    }
    eprintln!("{nodes:?} {count} samples, max absolute errors [s,V...,A...] {peak:?}");
    for (observed, bound) in peak.into_iter().zip(limits) {
        assert!(observed <= bound, "{nodes:?} {observed:e} > {bound:e}");
    }
}

#[test]
fn reported_pulse_and_both_winding_currents() {
    transient(
        include_str!("../../../examples/nonlinear/kpulse.cir"),
        include_str!("../../../examples/nonlinear/kpulse.dat"),
        201,
        &["c"],
        &["L1", "L2"],
        [1e-18, 5e-6, 1e-7, 1e-7],
    );
}

#[test]
fn clamped_piezo_and_source_current() {
    transient(
        include_str!("../../../examples/nonlinear/match1meg.cir"),
        include_str!("../../../examples/nonlinear/match1meg.dat"),
        251,
        &["out"],
        &["V1"],
        [1e-17, 2e-4, 1e-5],
    );
}

#[test]
fn scoped_two_channel_match_and_source_currents() {
    transient(
        include_str!("../../../examples/nonlinear/match220.cir"),
        include_str!("../../../examples/nonlinear/match220.dat"),
        101,
        &["left", "right"],
        &["V1", "V2"],
        [1e-17, 2e-5, 2e-5, 5e-7, 5e-7],
    );
}
