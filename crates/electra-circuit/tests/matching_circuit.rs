//! Verify synthesized matching networks exported to electra-circuit AC & transient (#569).

use electra_ac::matching::{ComponentQuality, synthesize_l_lowpass, synthesize_pi_lowpass};
use electra_ac::{Complex64, Dimensionless, Frequency};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, TransientAccuracy};
use electra_circuit::{ElectricPotential, parse_nonlinear};
use std::f64::consts::TAU;

#[test]
fn exported_matching_subcircuit_matches_ac_and_runs_transient() {
    let f0 = Frequency::from_base(2.5e6);
    let w0 = TAU * f0.into_base();
    // Capacitive transducer model: 150 ohm in series with 1.2 nF capacitor.
    let r_load = 150.0;
    let c_load = 1.2e-9;
    let z_load = Complex64::new(r_load, -1.0 / (w0 * c_load));
    let z_src = Complex64::new(50.0, 0.0);

    let pi = synthesize_pi_lowpass(
        z_src,
        z_load,
        f0,
        Dimensionless::from_base(4.0),
        ComponentQuality::lossless(),
    )
    .unwrap();
    let subckt = pi.to_spice_subckt("pi_match");

    // 1. AC verification in electra-circuit: input impedance at f0 must equal 50 + 0j ohm.
    let ac_deck = format!(
        "V1 src 0 0\n         Rs src m_in 50\n         Xmatch m_in m_out 0 pi_match\n         Rload m_out cnode {r_load}\n         Cload cnode 0 {c_load:e}\n         {subckt}.end\n"
    );
    let deck = parse_nonlinear(&ac_deck).unwrap();
    let net = deck.build().unwrap();
    let mut ac = net.small_signal(NewtonOptions::default()).unwrap();
    ac.set_source(
        "V1",
        AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
    )
    .unwrap();
    let pt = ac.solve(f0).unwrap();
    let v_in = pt.voltage("m_in").unwrap().into_base();
    let i_in = (Complex64::new(1.0, 0.0) - v_in) / 50.0;
    let z_in_spice = v_in / i_in;
    let z_in_analytic = pi.input_impedance(f0, z_load);
    assert!(
        (z_in_spice - z_in_analytic).norm() / z_in_analytic.norm() < 1e-9,
        "SPICE Z_in={z_in_spice:?} vs analytic {z_in_analytic:?}"
    );
    let gamma = (z_in_spice - z_src.conj()) / (z_in_spice + z_src);
    assert!(
        gamma.norm() < 1e-9,
        "expected exact match in SPICE, |Gamma|={:.3e}",
        gamma.norm()
    );

    // 2. Transient verification with an L-section matching a 50 ohm pulser into a 200 ohm load.
    let l_net = synthesize_l_lowpass(
        z_src,
        Complex64::new(200.0, 0.0),
        f0,
        ComponentQuality::lossless(),
    )
    .unwrap();
    let l_sub = l_net.to_spice_subckt("l_match");
    let tran_deck = format!(
        "V1 src 0 SIN(0 10 2.5e6)\n         Rs src m_in 50\n         Xmatch m_in m_out 0 l_match\n         Rload m_out 0 200\n         {l_sub}.tran 5n 2u\n.end\n"
    );
    let tran = parse_nonlinear(&tran_deck).unwrap();
    let run = tran
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    assert!(run.samples.len() > 100);
    // Matched 10 Vpk source (50 ohm) into 200 ohm step-up load delivers ~10 Vpk at load
    // (since V_load = V_s/2 * sqrt(200/50) = 5 * 2 = 10 Vpk in steady state!).
    let mut steady_peak = 0.0_f64;
    for s in &run.samples {
        if s.time.into_base() > 1.2e-6 {
            let (_, v) = s.volts.iter().find(|(n, _)| *n == "m_out").unwrap();
            steady_peak = steady_peak.max(v.into_base().abs());
        }
    }
    assert!(
        (steady_peak - 10.0).abs() < 0.5,
        "expected ~10 Vpk steady-state matched load voltage, got {steady_peak:.3} V"
    );
}
