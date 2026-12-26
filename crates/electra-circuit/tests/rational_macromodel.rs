//! Subcircuits of rational models give the response of the model.
use electra_ac::vector_fit::{RationalModel, VectorFitError, VectorFitOptions, fit_rational};
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, TransientAccuracy};
use electra_circuit::{ElectricPotential, parse_nonlinear};
use std::f64::consts::TAU;

fn model(terms: &[([f64; 2], [f64; 2])], constant: f64, proportional: f64) -> RationalModel {
    let (mut poles, mut residues) = (Vec::new(), Vec::new());
    for &([a, b], [c, d]) in terms {
        let (pole, residue) = (Complex64::new(a, b), Complex64::new(c, d));
        poles.push(pole);
        residues.push(residue);
        if b != 0. {
            poles.push(pole.conj());
            residues.push(residue.conj());
        }
    }
    RationalModel {
        poles,
        residues,
        constant,
        proportional,
        rms_error: 0.,
        max_error: 0.,
    }
}

/// Largest relative error of the subcircuit, between nodes that are not ground.
fn error_of(model: &RationalModel, frequencies: &[f64]) -> f64 {
    let subcircuit = model.to_spice_subckt("fit").unwrap();
    let deck = format!("Vr r 0 3\nV1 in r 0\nX1 in out r fit\nR1 out 0 50\n{subcircuit}.end\n");
    let deck = parse_nonlinear(&deck).unwrap();
    let net = deck.build().unwrap();
    let mut ac = net.small_signal(NewtonOptions::default()).unwrap();
    let one = ElectricPotential::from_base(Complex64::new(1., 0.));
    ac.set_source("V1", AcExcitation::Voltage(one)).unwrap();
    let error = |&frequency: &f64| {
        let frequency = Frequency::from_base(frequency);
        let point = ac.solve(frequency).unwrap();
        let exact = model.at(frequency);
        (point.voltage("out").unwrap().into_base() - exact).norm() / exact.norm()
    };
    frequencies.iter().map(error).fold(0., f64::max)
}

#[test]
fn the_subcircuit_has_the_response_of_the_model() {
    let w = TAU * 5e8;
    let all = [
        // Real residues, imaginary residues, both signs, and a real pole.
        model(&[([-0.1 * w, w], [0.2 * w, 0.])], 0., 0.),
        model(&[([-0.1 * w, w], [0., 0.2 * w])], 0., 0.),
        model(
            &[
                ([-0.5 * w, 0.], [0.3 * w, 0.]),
                ([-0.02 * w, 2. * w], [-0.1 * w, 0.07 * w]),
                ([-3. * w, 0.], [-w, 0.]),
            ],
            0.25,
            0.,
        ),
        model(&[([-w, w], [w, -w])], -0.5, 1e-10),
        model(&[([-w, 0.], [w, 0.])], 1., -1e-10),
        // Poles that do not decay: an oscillator without loss, and a growing one.
        model(&[([0., w], [w, 0.])], 0., 0.),
        model(&[([0.1 * w, w], [w, 0.3 * w]), ([w, 0.], [w, 0.])], 0., 0.),
        // The unit of time of a slow circuit.
        model(&[([-1e-3, 2e-3], [1e-3, 4e-4])], 1., 5.),
    ];
    for (i, model) in all.iter().enumerate() {
        let scale = model.poles[0].norm() / TAU;
        let frequencies = [0.01, 0.3, 0.9, 1.1, 2., 30.].map(|x| x * scale);
        let error = error_of(model, &frequencies);
        assert!(error < 1e-8, "{i} {error}");
    }
}

#[test]
fn the_subcircuit_has_the_step_response_of_the_model() {
    let w = TAU * 1e6;
    let (p, r) = (
        Complex64::new(-0.2 * w, w),
        Complex64::new(0.3 * w, -0.5 * w),
    );
    let model = model(&[([p.re, p.im], [r.re, r.im])], 0.1, 0.);
    let subcircuit = model.to_spice_subckt("fit").unwrap();
    let deck = format!(
        "V1 in 0 PWL(0 0 1p 1)\nX1 in out 0 fit\nR1 out 0 50\n{subcircuit}.tran 1n 3u\n.end\n"
    );
    let deck = parse_nonlinear(&deck).unwrap();
    let run = deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR);
    let run = run.unwrap();
    assert!(run.samples.len() > 100);
    for sample in run.samples.iter().filter(|s| s.time.into_base() > 1e-9) {
        // Twice the real part of r (exp(p t) - 1) / p, from the middle of the edge.
        let time = sample.time.into_base() - 0.5e-12;
        let exact = 0.1 + 2. * (r * ((p * time).exp() - 1.) / p).re;
        let mut volts = sample.volts.iter();
        let (_, found) = volts.find(|(node, _)| node.as_ref() == "out").unwrap();
        let error = (found.into_base() - exact).abs();
        assert!(error < 1e-5, "{time} {found:?} {exact}");
    }
}

#[test]
fn a_fit_through_zero_frequency_becomes_a_circuit() {
    let w = TAU * 1e6;
    for size in [1e-200, 1e-9, 1., 1e9, 1e200] {
        let terms = [
            ([-w, 0.], [size * w, 0.]),
            ([-0.1 * w, 3. * w], [0.2 * size * w, -0.4 * size * w]),
        ];
        let exact = model(&terms, 0.1 * size, 1e-8 * size);
        let samples: Vec<_> = (0..=60)
            .map(|i| Frequency::from_base(1e5 * f64::from(i)))
            .map(|frequency| (frequency, exact.at(frequency)))
            .collect();
        let options = VectorFitOptions {
            order: 3,
            fit_proportional: true,
            ..Default::default()
        };
        let fit = fit_rational(&samples, options).unwrap();
        assert!(fit.max_error < 1e-9 * size, "{size} {fit:?}");
        // No circuit holds parts of the outer sizes beside its own.
        if (1e-9..=1e9).contains(&size) {
            assert!(error_of(&fit, &[1e3, 1e6, 2.9e6]) < 1e-7);
        }
    }
}

#[test]
fn poles_without_conjugates_are_errors() {
    let mut lone = model(&[([-1., 2.], [1., 1.])], 0., 0.);
    lone.poles.pop();
    lone.residues.pop();
    assert_eq!(lone.to_spice_subckt("a"), Err(VectorFitError::NotReal));
    let mut uneven = model(&[([-1., 2.], [1., 1.])], 0., 0.);
    uneven.residues[1] = Complex64::new(1., 1.);
    assert_eq!(uneven.to_spice_subckt("a"), Err(VectorFitError::NotReal));
    let mut turned = model(&[([-1., 0.], [1., 0.])], 0., 0.);
    turned.residues[0].im = 0.1;
    assert_eq!(turned.to_spice_subckt("a"), Err(VectorFitError::NotReal));
    let tiny = model(&[([-1e-310, 0.], [1., 0.])], 0., 0.);
    assert_eq!(
        tiny.to_spice_subckt("a"),
        Err(VectorFitError::NonFiniteData)
    );
    turned.residues.clear();
    assert!(turned.to_spice_subckt("a").is_err());
}
