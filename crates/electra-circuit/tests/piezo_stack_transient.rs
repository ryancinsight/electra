//! Co-simulation of a heavily-backed multi-layer KLM acoustic stack in electra-circuit (#568).

use aequitas::systems::si::quantities::{AcousticImpedance, Area, MassDensity, Velocity};
use electra_ac::piezo::{
    AcousticAttenuation, AcousticLayer, AcousticStack, Faces, Plate, PlateSpec,
    desilets_double_matching,
};
use electra_ac::vector_fit::VectorFitOptions;
use electra_ac::{Complex64, Dimensionless, Frequency, Length, Permittivity, PortImpedance};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, TransientAccuracy};
use electra_circuit::{ElectricPotential, parse_nonlinear};

fn backed_broadband_stack() -> AcousticStack<2, 0> {
    let plate = Plate::new(PlateSpec {
        area: Area::from_base(1e-4),
        thickness: Length::from_base(1e-3),
        density: MassDensity::from_base(7500.0),
        velocity: Velocity::from_base(4560.0),
        permittivity: Permittivity::from_base(1470.0 * 8.854_187_817e-12),
        coupling: Dimensionless::from_base(0.505),
        quality: Dimensionless::from_base(65.0),
    })
    .unwrap();
    let z_w = AcousticImpedance::from_base(1.48e6);
    let f0 = plate.parallel_resonance();
    let [z1, z2] = desilets_double_matching(plate.acoustic_impedance(), z_w);
    let l1 = AcousticLayer::quarter_wave(
        z1,
        Velocity::from_base(3000.0),
        f0,
        AcousticAttenuation::from_db_per_cm_mhz(1.5, 1.0).unwrap(),
    )
    .unwrap();
    let l2 = AcousticLayer::quarter_wave(
        z2,
        Velocity::from_base(2200.0),
        f0,
        AcousticAttenuation::from_db_per_cm_mhz(2.5, 1.0).unwrap(),
    )
    .unwrap();
    AcousticStack::new(
        plate,
        Dimensionless::from_base(0.015),
        [l1, l2],
        [],
        Faces {
            front: z_w,
            back: AcousticImpedance::from_base(8.0e6),
        },
    )
    .unwrap()
}

#[test]
fn vector_fitted_klm_stack_matches_ac_impedance_and_runs_pulser_transient() {
    let stack = backed_broadband_stack();
    let opts = VectorFitOptions {
        order: 8,
        iterations: 12,
        fit_proportional: true,
        enforce_stability: true,
        ..Default::default()
    };
    let model = stack
        .fit_admittance_macromodel(
            Frequency::from_base(0.5e6),
            Frequency::from_base(4.0e6),
            120,
            opts,
        )
        .unwrap();
    assert!(model.is_passive);
    let subckt = model.to_spice_subckt("us_probe").unwrap();

    // 1. Verify AC port impedance inside electra-circuit matches exact AcousticStack::impedance.
    let ac_deck = format!("V1 src 0 0\nRs src probe 50\nXprobe probe 0 us_probe\n{subckt}.end\n");
    let deck = parse_nonlinear(&ac_deck).unwrap();
    let net = deck.build().unwrap();
    let mut ac = net.small_signal(NewtonOptions::default()).unwrap();
    ac.set_source(
        "V1",
        AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
    )
    .unwrap();

    for f_hz in [1.2e6, 2.0e6, 2.8e6] {
        let f = Frequency::from_base(f_hz);
        let pt = ac.solve(f).unwrap();
        let v_probe = pt.voltage("probe").unwrap().into_base();
        let v_src = Complex64::new(1.0, 0.0);
        let i_probe = (v_src - v_probe) / 50.0;
        let z_circuit = v_probe / i_probe;
        let PortImpedance::Finite(z_exact) = stack.impedance(f).unwrap() else {
            panic!();
        };
        let rel = (z_circuit - z_exact.into_base()).norm() / z_exact.into_base().norm();
        assert!(
            rel < 0.02,
            "SPICE macromodel AC impedance mismatch at {f_hz} Hz: {rel:.3e}"
        );
    }

    // 2. Run a transient simulation of a 100 V pulser + 50 ohm source + series tuning inductor
    //    driving the multi-layer KLM transducer macromodel.
    let tran_deck = format!(
        "Vpulse src 0 PWL(0 0 10n 100 220n 100 230n 0)\n         Rs src mid 50\n         Lmatch mid probe 4.5u\n         Xprobe probe 0 us_probe\n         {subckt}.tran 5n 2u\n.end\n"
    );
    let tran = parse_nonlinear(&tran_deck).unwrap();
    let run = tran
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    assert!(run.samples.len() > 100);

    // Peak voltage at the transducer should be significant (>30 V) and settle cleanly by 2 us.
    let mut peak_v = 0.0_f64;
    let mut tail_v = 0.0_f64;
    for s in &run.samples {
        let t = s.time.into_base();
        let (_, v) = s.volts.iter().find(|(n, _)| *n == "probe").unwrap();
        let mag = v.into_base().abs();
        assert!(mag.is_finite());
        if mag > peak_v {
            peak_v = mag;
        }
        if t > 1.8e-6 && mag > tail_v {
            tail_v = mag;
        }
    }
    assert!(
        peak_v > 30.0,
        "expected >30 V peak on probe, got {peak_v:.2}"
    );
    assert!(
        tail_v < 0.25 * peak_v,
        "expected damped ringdown by 1.8 us (tail={tail_v:.2} V, peak={peak_v:.2} V)"
    );
}
