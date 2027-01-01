//! Integration tests for distributed lossless (`T`) and lossy RLGC (`O`/`LTRA`)
//! transmission-line elements across DC operating point, AC, transient, and `.pz`.

use aequitas::systems::si::quantities::Length;
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, CapacitancePerLength, ConductancePerLength, InductancePerLength,
    LosslessLineSpec, LossyLineSpec, NewtonOptions, NonlinearCircuit, NonlinearError,
    ResistancePerLength, TransientAccuracy, TransmissionLine,
};
use electra_circuit::{ElectricalImpedance, OwnedNonlinearPoint, Time, parse, parse_nonlinear};
use std::f64::consts::TAU;

fn node_idx(tr: &electra_circuit::Transient, name: &str) -> usize {
    tr.samples[0]
        .volts
        .iter()
        .position(|(n, _)| n.eq_ignore_ascii_case(name))
        .unwrap_or_else(|| panic!("node '{name}' not found in transient output"))
}

fn op_voltage(op: &OwnedNonlinearPoint, name: &str) -> f64 {
    op.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .unwrap_or_else(|| panic!("node '{name}' not found in DC OP"))
        .1
        .into_base()
}

fn sample_at(samples: &[electra_circuit::TranSample], node: usize, target_t: f64) -> f64 {
    assert!(!samples.is_empty());
    for pair in samples.windows(2) {
        let t0 = pair[0].time.into_base();
        let t1 = pair[1].time.into_base();
        if target_t >= t0 - 1e-18 && target_t <= t1 + 1e-18 {
            let v0 = pair[0].volts[node].into_base();
            let v1 = pair[1].volts[node].into_base();
            if (t1 - t0).abs() <= 1e-18 {
                return v1;
            }
            let alpha = ((target_t - t0) / (t1 - t0)).clamp(0.0, 1.0);
            return v0 + alpha * (v1 - v0);
        }
    }
    panic!(
        "target time {target_t} outside [{}, {}]",
        samples.first().unwrap().time.into_base(),
        samples.last().unwrap().time.into_base()
    );
}

/// Acceptance criterion (1): 50 Ω / 10 ns lossless line driven by a matched 50 Ω source
/// into a matched 50 Ω load launches 0.5000 V, delivers 0 V before 10 ns, and settles at
/// 0.5000 V after arrival.
#[test]
fn lossless_matched_50ohm_10ns_step_launch_and_arrival() {
    let deck = parse_nonlinear(
        "* Matched 50-ohm 10-ns lossless line
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
T1 in 0 out 0 Z0=50 TD=10n
Rl out 0 50
.tran 0.2n 30n
.end
",
    )
    .expect("matched T deck parses");

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("matched T transient converges");

    let idx_in = node_idx(&tr, "in");
    let idx_out = node_idx(&tr, "out");

    // Source end launches immediately to V_src * Z0 / (Rs + Z0) = 0.5000 V and stays flat.
    for &t in &[1.0e-9, 5.0e-9, 9.5e-9, 15.0e-9, 25.0e-9] {
        let vin = sample_at(&tr.samples, idx_in, t);
        assert!(
            (vin - 0.5).abs() < 1e-4,
            "V(in) at t={t:.2e} should be 0.5000 V, got {vin:.6}"
        );
    }

    // Load end stays strictly 0 V before t = 10 ns.
    for &t in &[0.0, 2.0e-9, 5.0e-9, 9.9e-9] {
        let vout = sample_at(&tr.samples, idx_out, t);
        assert!(
            vout.abs() < 1e-6,
            "V(out) at t={t:.2e} before arrival should be 0 V, got {vout:.6e}"
        );
    }

    // Load end arrives at t = 10 ns and settles at 0.5000 V with zero reflections.
    for &t in &[10.5e-9, 15.0e-9, 25.0e-9] {
        let vout = sample_at(&tr.samples, idx_out, t);
        assert!(
            (vout - 0.5).abs() < 1e-4,
            "V(out) at t={t:.2e} after arrival should be 0.5000 V, got {vout:.6}"
        );
    }
}

/// Acceptance criterion (3): Unmatched terminations (open circuit, short/low-R, and 150 Ω load)
/// reproduce exact reflection coefficients Γ = (R_L - Z0)/(R_L + Z0) and 2*TD round-trip timing.
#[test]
fn lossless_unmatched_reflections_and_round_trip_timing() {
    // Case A: Open-circuited load (Γ_L = +1, matched source Γ_S = 0):
    // - V(in) launches to 0.5 V at t=0+, jumps to 1.0 V at t = 2*TD = 20 ns.
    // - V(out) stays 0 V for t < 10 ns, jumps to 1.0 V at t = 10 ns and stays 1.0 V.
    let open_deck = parse_nonlinear(
        "Open-circuit reflection
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
T1 in 0 out 0 Z0=50 TD=10n
.tran 0.2n 35n
.end
",
    )
    .expect("open T deck parses");

    let tr_open = open_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("open T transient converges");

    let i_in = node_idx(&tr_open, "in");
    let i_out = node_idx(&tr_open, "out");
    assert!((sample_at(&tr_open.samples, i_in, 5e-9) - 0.5).abs() < 1e-4);
    assert!((sample_at(&tr_open.samples, i_in, 19.5e-9) - 0.5).abs() < 1e-4);
    assert!((sample_at(&tr_open.samples, i_in, 21.0e-9) - 1.0).abs() < 1e-4);
    assert!(sample_at(&tr_open.samples, i_out, 9.5e-9).abs() < 1e-6);
    assert!((sample_at(&tr_open.samples, i_out, 11.0e-9) - 1.0).abs() < 1e-4);
    assert!((sample_at(&tr_open.samples, i_out, 30.0e-9) - 1.0).abs() < 1e-4);

    // Case B: Short-circuited load (Γ_L = -1, matched source Γ_S = 0):
    // - V(in) launches to 0.5 V at t=0+, collapses to 0.0 V at t = 2*TD = 20 ns.
    let short_deck = parse_nonlinear(
        "Short-circuit reflection
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
T1 in 0 0 0 Z0=50 TD=10n
.tran 0.2n 35n
.end
",
    )
    .expect("short T deck parses");

    let tr_short = short_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("short T transient converges");

    let i_in_s = node_idx(&tr_short, "in");
    assert!((sample_at(&tr_short.samples, i_in_s, 5e-9) - 0.5).abs() < 1e-4);
    assert!((sample_at(&tr_short.samples, i_in_s, 19.5e-9) - 0.5).abs() < 1e-4);
    assert!(sample_at(&tr_short.samples, i_in_s, 21.0e-9).abs() < 1e-4);

    // Case C: Double mismatch (Rs = 150 Ω, Z0 = 50 Ω, RL = 150 Ω -> Γ_S = Γ_L = +0.5):
    // Bounce diagram for 1 V step:
    // - t in (0, 20 ns): V(in) = V0 = 1 * 50/(150+50) = 0.25 V
    // - t in (10, 30 ns): V(out) = V0 * (1 + Γ_L) = 0.375 V
    // - t in (20, 40 ns): V(in) = V0 + V0*Γ_L*(1 + Γ_S) = 0.25 + 0.1875 = 0.4375 V
    // - t in (30, 50 ns): V(out) = 0.375 + V0*Γ_L*Γ_S*(1 + Γ_L) = 0.375 + 0.09375 = 0.46875 V
    let mismatch_deck = parse_nonlinear(
        "Double mismatch bounce diagram
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 150
T1 in 0 out 0 Z0=50 TD=10n
Rl out 0 150
.tran 0.2n 45n
.end
",
    )
    .expect("mismatch T deck parses");

    let tr_mis = mismatch_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("mismatch T transient converges");

    let mi_in = node_idx(&tr_mis, "in");
    let mi_out = node_idx(&tr_mis, "out");
    assert!((sample_at(&tr_mis.samples, mi_in, 5e-9) - 0.25).abs() < 1e-4);
    assert!((sample_at(&tr_mis.samples, mi_out, 15e-9) - 0.375).abs() < 1e-4);
    assert!((sample_at(&tr_mis.samples, mi_in, 25e-9) - 0.4375).abs() < 1e-4);
    assert!((sample_at(&tr_mis.samples, mi_out, 35e-9) - 0.46875).abs() < 1e-4);
}

/// Lossless `T` card using SPICE `F` and `NL` (and default `NL=0.25`) syntax,
/// verified in AC against exact quarter-wave impedance inversion and half-wave pass-through.
#[test]
fn lossless_frequency_and_normalized_length_ac_exact() {
    let deck = parse_nonlinear(
        "Quarter-wave line AC
V1 src 0 DC 0 AC 1
Rs src in 50
T1 in 0 out 0 Z0=50 F=100Meg
Rl out 0 100
.ac LIN 5 10Meg 200Meg
.end
",
    )
    .expect("T card with F parses");

    let net = deck.build().expect("deck builds");
    let ac = net
        .small_signal(NewtonOptions::default())
        .expect("small signal builds")
        .with_source(
            "V1",
            AcExcitation::Voltage(electra_circuit::ElectricPotential::from_base(
                Complex64::new(1.0, 0.0),
            )),
        )
        .expect("AC excitation attaches");

    let z0 = 50.0;
    let rs = 50.0;
    let rl = 100.0;
    let td = 0.25 / 100e6;

    // Test across DC-adjacent, quarter-wave, half-wave (sin = 0, singular in Y-matrix!), and off-resonance.
    for &freq_hz in &[1.0, 50e6, 100e6, 200e6, 400e6, 731.5e6] {
        let pt = ac.solve(Frequency::from_base(freq_hz)).expect("AC solve");
        let vout = pt.voltage("out").unwrap().into_base();
        let theta = TAU * freq_hz * td;
        let a = Complex64::new(theta.cos(), 0.0);
        let b = Complex64::new(0.0, z0 * theta.sin());
        let c = Complex64::new(0.0, theta.sin() / z0);
        let d = a;
        let expected = Complex64::new(1.0, 0.0) / (a + b / rl + rs * (c + d / rl));
        assert!(
            (vout - expected).norm() < 1e-11,
            "at f={freq_hz:.3e} Hz: got {vout}, expected {expected}"
        );
    }
}

/// Acceptance criterion (2): Lossy RLGC `O` line AC transfer matches textbook hyperbolic ABCD
/// solution across multiple frequencies (including DC, low, resonant, and high frequency)
/// to machine precision.
#[test]
fn lossy_ltra_ac_matches_hyperbolic_abcd_exact() {
    let r: f64 = 12.0; // Ohm / m
    let l: f64 = 250e-9; // H / m
    let g: f64 = 2e-4; // S / m
    let c: f64 = 100e-12; // F / m
    let len: f64 = 1.5; // m
    let rs: f64 = 50.0;
    let rl: f64 = 75.0;

    let deck = parse_nonlinear(
        "Lossy LTRA AC verification
.model cable LTRA(R=12 L=250n G=2e-4 C=100p LEN=1.5)
V1 src 0 DC 1 AC 1
Rs src in 50
O1 in 0 out 0 cable
Rl out 0 75
.end
",
    )
    .expect("LTRA deck parses");

    // Verify exact DC operating point against hyperbolic DC limit:
    // gamma_0 = sqrt(R*G)*LEN, Z_c0 = sqrt(R/G).
    let op = deck
        .operating_point(NewtonOptions::default())
        .expect("LTRA DC OP");
    let g0 = (r * g).sqrt() * len;
    let zc0 = (r / g).sqrt();
    let a0 = g0.cosh();
    let b0 = zc0 * g0.sinh();
    let c0 = g0.sinh() / zc0;
    let expected_dc = 1.0 / (a0 + b0 / rl + rs * (c0 + a0 / rl));
    let got_dc = op_voltage(&op, "out");
    assert!(
        (got_dc - expected_dc).abs() < 1e-11,
        "DC OP V(out): got {got_dc:.12}, expected {expected_dc:.12}"
    );

    // Verify exact AC transfer against textbook hyperbolic ABCD across 6 decades.
    let net = deck.build().expect("LTRA deck builds");
    let ac = net
        .small_signal(NewtonOptions::default())
        .expect("LTRA small signal")
        .with_source(
            "V1",
            AcExcitation::Voltage(electra_circuit::ElectricPotential::from_base(
                Complex64::new(1.0, 0.0),
            )),
        )
        .expect("attach V1 AC");

    for &freq_hz in &[
        0.0,
        1e3,
        1e6,
        25e6,
        66.666_666_667e6,
        133.333_333_333e6,
        5e8,
        2e9,
    ] {
        let pt = ac.solve(Frequency::from_base(freq_hz)).expect("AC solve");
        let vout = pt.voltage("out").unwrap().into_base();
        let w = TAU * freq_hz;
        let z_line = Complex64::new(r, w * l);
        let y_line = Complex64::new(g, w * c);
        let gamma = (z_line * y_line).sqrt() * len;
        let zc = (z_line / y_line).sqrt();
        let a = gamma.cosh();
        let b = zc * gamma.sinh();
        let c_abcd = gamma.sinh() / zc;
        let expected = Complex64::new(1.0, 0.0) / (a + b / rl + rs * (c_abcd + a / rl));
        assert!(
            (vout - expected).norm() < 1e-11,
            "at f={freq_hz:.3e} Hz: got {vout}, expected {expected}, err={:.3e}",
            (vout - expected).norm()
        );
    }
}

/// Lossy LTRA transient verification:
/// 1) Heaviside distortionless line (`R/L == G/C`) has exact closed-form attenuation `exp(-sqrt(R*G)*LEN)`
///    and delay `TD = LEN * sqrt(L*C)`.
/// 2) General dispersive lossy line (`R > 0, G = 0`) exhibits causal delay `TD`, high-frequency edge
///    attenuation `exp(-R*LEN / (2*Z0))`, and relaxes smoothly toward the DC divider `RL/(Rs + R*LEN + RL)`.
#[test]
fn lossy_ltra_transient_distortionless_and_dispersive() {
    // 1) Distortionless line: Z0 = 50 Ω, TD = 10 ns, attenuation exp(-1).
    let dist_deck = parse_nonlinear(
        "Distortionless lossy line
.model dist LTRA(R=25 L=250n G=0.01 C=100p LEN=2)
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
O1 in 0 out 0 dist
Rl out 0 50
.tran 0.2n 30n
.end
",
    )
    .expect("distortionless deck parses");

    let tr_dist = dist_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("distortionless transient converges");

    let idx_in = node_idx(&tr_dist, "in");
    let idx_out = node_idx(&tr_dist, "out");
    let expected_atten = (-1.0_f64).exp();

    assert!((sample_at(&tr_dist.samples, idx_in, 5e-9) - 0.5).abs() < 1e-4);
    assert!(sample_at(&tr_dist.samples, idx_out, 9.5e-9).abs() < 1e-6);
    assert!(
        (sample_at(&tr_dist.samples, idx_out, 15e-9) - 0.5 * expected_atten).abs() < 2e-4,
        "distortionless output got {}, expected {}",
        sample_at(&tr_dist.samples, idx_out, 15e-9),
        0.5 * expected_atten
    );

    // 2) Dispersive copper line (R = 10 Ω/m, L = 250 nH/m, G = 0, C = 100 pF/m, LEN = 2 m):
    // Z_inf = 50 Ω, TD = 10 ns, R_tot = 20 Ω.
    // Instantaneous wave front at t = 10 ns+: 0.5 * exp(-R_tot / (2*Z_inf)) = 0.5 * exp(-0.2) ≈ 0.409365 V.
    // DC steady state (t >> TD): 1 * 50 / (50 + 20 + 50) = 50 / 120 = 0.416667 V.
    let disp_deck = parse_nonlinear(
        "Dispersive R-L-C lossy line
.model trace LTRA(R=10 L=250n G=0 C=100p LEN=2)
V1 src 0 PULSE(0 1 0 50p 50p 200n 400n)
Rs src in 50
O1 in 0 out 0 trace
Rl out 0 50
.tran 0.2n 60n
.end
",
    )
    .expect("dispersive deck parses");

    let tr_disp = disp_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("dispersive transient converges");

    let d_out = node_idx(&tr_disp, "out");
    // Strictly causal before 10 ns:
    assert!(
        sample_at(&tr_disp.samples, d_out, 9.5e-9).abs() < 1e-4,
        "dispersive line must be causal before 10 ns, got {}",
        sample_at(&tr_disp.samples, d_out, 9.5e-9)
    );
    // Wave front right after arrival (~10.5 ns) matches exp(-R_tot/(2*Z0)) attenuation:
    let front_expected = 0.5 * (-20.0_f64 / 100.0).exp();
    let front_got = sample_at(&tr_disp.samples, d_out, 10.5e-9);
    assert!(
        (front_got - front_expected).abs() < 0.01,
        "dispersive front got {front_got:.5}, expected ~{front_expected:.5}"
    );
    // Late time relaxes toward DC steady state 50/120 ≈ 0.4167 V:
    let dc_expected = 50.0 / 120.0;
    let late_got = sample_at(&tr_disp.samples, d_out, 55e-9);
    assert!(
        (late_got - dc_expected).abs() < 0.01,
        "dispersive late-time got {late_got:.5}, expected ~{dc_expected:.5}"
    );
}

/// Floating return ports (`n1- != n2-`) work in DC OP, AC, and transient.
#[test]
fn floating_return_ports_dc_ac_transient() {
    let deck = parse_nonlinear(
        "Floating return lossless line
V1 src 0 PULSE(0 1 0 10p 10p 100n 200n)
Rs src p1 50
Rret2 m2 0 100
T1 p1 0 p2 m2 Z0=50 TD=10n
Rl p2 m2 50
.tran 0.2n 25n
.end
",
    )
    .expect("floating return deck parses");

    let op = deck
        .operating_point(NewtonOptions::default())
        .expect("DC OP");
    assert!(op_voltage(&op, "p2").abs() < 1e-12);
    assert!(op_voltage(&op, "m2").abs() < 1e-12);

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("floating return transient");
    let ip2 = node_idx(&tr, "p2");
    let im2 = node_idx(&tr, "m2");
    let v_diff = sample_at(&tr.samples, ip2, 15e-9) - sample_at(&tr.samples, im2, 15e-9);
    assert!(
        (v_diff - 0.5).abs() < 1e-4,
        "differential port 2 voltage should be 0.5 V, got {v_diff:.6}"
    );
}

/// Pole-zero analysis must explicitly reject distributed transmission-line elements
/// (which have transcendental `exp(-s TD)` delays and infinitely many poles).
#[test]
fn pole_zero_rejects_transmission_line_explicitly() {
    let deck = parse_nonlinear(
        "PZ rejection
V1 src 0 DC 0
Rs src in 50
T1 in 0 out 0 Z0=50 TD=10n
Rl out 0 50
.pz src 0 out 0 vol pz
.end
",
    )
    .expect("deck parses");

    let err = deck
        .pole_zero(deck.pz_spec().unwrap(), NewtonOptions::default())
        .expect_err("PZ must reject transmission lines");
    assert!(
        matches!(err, NonlinearError::Source(ref msg) if msg.contains("transmission")),
        "unexpected PZ error: {err:?}"
    );
}

/// Invalid transmission-line specifications are rejected both in the library API and in SPICE decks.
#[test]
fn invalid_tline_specs_are_rejected() {
    assert!(
        LosslessLineSpec::new(ElectricalImpedance::from_base(0.0), Time::from_base(1e-9)).is_err()
    );
    assert!(
        LosslessLineSpec::new(ElectricalImpedance::from_base(50.0), Time::from_base(-1e-9))
            .is_err()
    );
    assert!(
        LosslessLineSpec::from_frequency(
            ElectricalImpedance::from_base(50.0),
            Frequency::from_base(0.0),
            0.25
        )
        .is_err()
    );
    let rpl = ResistancePerLength::from_base;
    let lpl = InductancePerLength::from_base;
    let gpl = ConductancePerLength::from_base;
    let cpl = CapacitancePerLength::from_base;
    let len = Length::from_base;
    assert!(LossyLineSpec::new(rpl(-1.0), lpl(250e-9), gpl(0.0), cpl(100e-12), len(1.0)).is_err());
    assert!(LossyLineSpec::new(rpl(0.0), lpl(0.0), gpl(0.0), cpl(100e-12), len(1.0)).is_err());
    assert!(LossyLineSpec::new(rpl(0.0), lpl(250e-9), gpl(-1e-4), cpl(100e-12), len(1.0)).is_err());
    assert!(LossyLineSpec::new(rpl(0.0), lpl(250e-9), gpl(0.0), cpl(100e-12), len(0.0)).is_err());
    assert!(
        LossyLineSpec::new(rpl(f64::NAN), lpl(250e-9), gpl(0.0), cpl(100e-12), len(1.0)).is_err()
    );

    // Deck parser rejections:
    assert!(parse_nonlinear("V1 a 0 1\nT1 a 0 b 0 Z0=50\n").is_err());
    assert!(parse_nonlinear("V1 a 0 1\nT1 a 0 b 0 Z0=50 TD=1n F=1G\n").is_err());
    assert!(parse_nonlinear("V1 a 0 1\nT1 a 0 b 0 Z0=-50 TD=1n\n").is_err());
    assert!(parse_nonlinear("V1 a 0 1\nO1 a 0 b 0 missing_model\n").is_err());
    assert!(parse_nonlinear(".model bad LTRA(R=1 C=1p)\nV1 a 0 1\nO1 a 0 b 0 bad\n").is_err());

    // Direct library API sanity check:
    let mut net = NonlinearCircuit::new(parse("V1 src 0 1\nRs src in 50\nRl out 0 50\n").unwrap());
    let spec = LosslessLineSpec::new(ElectricalImpedance::from_base(50.0), Time::from_base(10e-9))
        .unwrap();
    net.transmission_line(
        "T1",
        ["in", "0", "out", "0"],
        TransmissionLine::Lossless(spec),
    )
    .unwrap();
    let op = net.operating_point(NewtonOptions::default()).unwrap();
    assert!((op.voltage("out").unwrap().into_base() - 0.5).abs() < 1e-12);
}

/// Nonzero initial DC bias stays strictly steady before a delayed step and then launches
/// the exact incremental wave on both grounded and floating-return lines.
#[test]
fn nonzero_dc_bias_step_and_subckt_tline() {
    let deck = parse_nonlinear(
        "* Nonzero DC bias with subcircuit-wrapped T line
.subckt coax p1 m1 p2 m2 params: z=50 d=10n
Tline p1 m1 p2 m2 Z0={z} TD={d}
.ends
V1 src 0 PULSE(1 3 5n 10p 10p 100n 200n)
Rs src in 50
X1 in 0 out m2 coax z=50 d=10n
Rret m2 0 100
Rl out m2 50
.tran 0.2n 25n
.end
",
    )
    .expect("subckt T deck parses");

    let op = deck
        .operating_point(NewtonOptions::default())
        .expect("DC OP");
    let v_out_dc = op_voltage(&op, "out") - op_voltage(&op, "m2");
    assert!(
        (v_out_dc - 0.5).abs() < 1e-12,
        "initial DC diff voltage should be 0.5 V, got {v_out_dc}"
    );

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("transient converges");
    let i_in = node_idx(&tr, "in");
    let i_out = node_idx(&tr, "out");
    let i_m2 = node_idx(&tr, "m2");

    // Before step at t = 5 ns: steady at 0.5 V everywhere.
    assert!((sample_at(&tr.samples, i_in, 2e-9) - 0.5).abs() < 1e-5);
    assert!(
        ((sample_at(&tr.samples, i_out, 2e-9) - sample_at(&tr.samples, i_m2, 2e-9)) - 0.5).abs()
            < 1e-5
    );
    // After step (t = 5 ns) before arrival (t = 15 ns): V(in) = 1.5 V, V(out, m2) still 0.5 V.
    assert!((sample_at(&tr.samples, i_in, 10e-9) - 1.5).abs() < 1e-4);
    assert!(
        ((sample_at(&tr.samples, i_out, 14e-9) - sample_at(&tr.samples, i_m2, 14e-9)) - 0.5).abs()
            < 1e-4
    );
    // After arrival (t > 15 ns): V(out, m2) = 1.5 V.
    assert!(
        ((sample_at(&tr.samples, i_out, 20e-9) - sample_at(&tr.samples, i_m2, 20e-9)) - 1.5).abs()
            < 1e-4
    );
}

/// Lossless transmission line terminated in a nonlinear diode clamp verifies coupled
/// Newton-Raphson nonlinear solving and reflections back to the source.
#[test]
fn lossless_line_with_nonlinear_diode_clamp() {
    let deck = parse_nonlinear(
        "* Diode-clamped open transmission line
.model dclamp D(IS=1e-14 N=1 RS=1)
V1 src 0 PULSE(0 4 0 50p 50p 100n 200n)
Rs src in 50
T1 in 0 out 0 Z0=50 TD=10n
D1 out 0 dclamp
.tran 0.2n 30n
.end
",
    )
    .expect("diode-clamped T deck parses");

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("diode-clamped T transient converges");

    let i_in = node_idx(&tr, "in");
    let i_out = node_idx(&tr, "out");

    // Incident wave launches at V_inc = 2.0 V.
    assert!((sample_at(&tr.samples, i_in, 5e-9) - 2.0).abs() < 1e-3);
    assert!(sample_at(&tr.samples, i_out, 9.5e-9).abs() < 1e-5);
    // At t = 10 ns, open-circuit voltage would be 4 V, but diode clamps V(out) near ~0.75-0.85 V.
    let v_clamp = sample_at(&tr.samples, i_out, 15e-9);
    assert!(
        v_clamp > 0.6 && v_clamp < 1.0,
        "diode clamp voltage should be ~0.8 V, got {v_clamp:.4}"
    );
    // Negative reflection returns to source at t = 20 ns, pulling V(in) down to ~v_clamp.
    let v_in_reflected = sample_at(&tr.samples, i_in, 25e-9);
    assert!(
        (v_in_reflected - v_clamp).abs() < 0.05,
        "reflected V(in)={v_in_reflected:.4} should match clamped V(out)={v_clamp:.4}"
    );
}

/// General non-distortionless lossy line (`R > 0`, `G > 0`, `R/L != G/C`) with instance
/// `LEN=` override matches both DC steady state and causal wave arrival.
#[test]
fn lossy_ltra_general_rg_and_instance_len_override() {
    let deck = parse_nonlinear(
        "* General R>0 G>0 LTRA with instance LEN override
.model line_rg LTRA(R=10 L=250n G=4e-4 C=100p LEN=1)
V1 src 0 PULSE(0 1 0 50p 50p 200n 400n)
Rs src in 50
O1 in 0 out 0 line_rg LEN=2
Rl out 0 50
.tran 0.2n 60n
.end
",
    )
    .expect("general RG LTRA deck parses");

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("general RG transient converges");

    let i_out = node_idx(&tr, "out");
    // Causal before TD = 2 * sqrt(250n * 100p) = 10 ns.
    assert!(sample_at(&tr.samples, i_out, 9.5e-9).abs() < 1e-4);

    // Compute exact hyperbolic DC steady state for R_tot=20, G_tot=8e-4, Rs=50, RL=50:
    let gamma0 = (20.0_f64 * 8e-4).sqrt();
    let zc0 = (20.0_f64 / 8e-4).sqrt();
    let a = gamma0.cosh();
    let b = zc0 * gamma0.sinh();
    let c = gamma0.sinh() / zc0;
    let dc_exact = 1.0 / (a + b / 50.0 + 50.0 * (c + a / 50.0));
    let late = sample_at(&tr.samples, i_out, 55e-9);
    assert!(
        (late - dc_exact).abs() < 5e-3,
        "general RG late-time got {late:.5}, expected {dc_exact:.5}"
    );
}

/// Extreme RC-dominated lossy lines (`R*LEN >> Z0`, `G = 0`) remain strictly passive on open
/// circuits, hit the exact DC divider when loaded, and decay cleanly to 0 V on turn-off from a
/// nonzero DC operating point without any phantom DC bias or slow-pole trapping.
#[test]
fn lossy_ltra_extreme_rc_passivity_and_turn_off_zero_decay() {
    // 1) Extreme RC open circuit (R_tot = 4000 Ω = 80 * Z_inf) stays strictly passive (<= 1.001 V).
    let deck_ext = parse_nonlinear(
        "* Extreme RC-dominated open lossy line
.model ext_rc LTRA(R=2000 L=250n G=0 C=100p LEN=2)
V1 src 0 PULSE(0 1 0 10p 10p 5u 10u)
Rs src in 50
O1 in 0 out 0 ext_rc
.tran 20n 5u
.end
",
    )
    .unwrap();
    let tr_ext = deck_ext
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let io_ext = node_idx(&tr_ext, "out");
    let max_v = tr_ext
        .samples
        .iter()
        .map(|s| s.volts[io_ext].into_base())
        .fold(f64::NEG_INFINITY, f64::max);
    let min_v = tr_ext
        .samples
        .iter()
        .map(|s| s.volts[io_ext].into_base())
        .fold(f64::INFINITY, f64::min);
    assert!(
        max_v <= 1.002 && min_v >= -1e-3,
        "open RC-dominated line violated passivity: [{min_v:.5}, {max_v:.5}]"
    );
    let end_v = sample_at(&tr_ext.samples, io_ext, 4.9e-6);
    assert!((end_v - 1.0).abs() < 2e-3, "open RC late DC: {end_v:.5}");

    // 2) Turn-off from 10 V DC to 0 V on both moderate (R_tot=20) and RC-dominated (R_tot=400) lines
    //    must decay cleanly to 0.0000 V (no phantom dc_bias or fake millisecond slow pole).
    for (r_per_m, expected_v0) in [(10.0, 10.0 * 50.0 / 120.0), (200.0, 1.0)] {
        let deck_off = parse_nonlinear(&format!(
            "* Lossy line turn-off from 10 V DC to 0 V
.model lossy LTRA(R={r_per_m} L=250n G=0 C=100p LEN=2)
V1 src 0 DC 10 PULSE(10 0 10n 10p 10p 10u 20u)
Rs src in 50
O1 in 0 out 0 lossy
Rl out 0 50
.tran 5n 2000n
.end
"
        ))
        .unwrap();
        let tr_off = deck_off
            .transient(NewtonOptions::default(), TransientAccuracy::default())
            .unwrap();
        let io = node_idx(&tr_off, "out");
        assert!((sample_at(&tr_off.samples, io, 0.0) - expected_v0).abs() < 1e-4);
        assert!(
            sample_at(&tr_off.samples, io, 1.5e-6).abs() < 1e-4,
            "passive lossy line (R={r_per_m}) failed to decay to 0 V on turn-off: got {:.5}",
            sample_at(&tr_off.samples, io, 1.5e-6)
        );
    }
}

/// Cascaded transmission lines with disparate delays (`TD1 = 7 ns`, `TD2 = 13 ns`) propagate
/// multi-line sum delay breakpoints (`TD1 + TD2 = 20 ns`) so a narrow `0.4 ns` pulse is never
/// skipped on a coarse output grid; also verifies shared non-ground return nodes and behavioral
/// `I(V2)` sensing after a stripped `T` DC short.
#[test]
fn cascaded_tlines_delay_sum_breakpoints_shared_return_and_behavioral_sense() {
    // 1) Narrow 0.4 ns pulse through T1(7ns) + T2(13ns) into RC detector with coarse 2 ns output step.
    let deck_cas = parse_nonlinear(
        "* Cascaded T1(7ns) + T2(13ns) narrow 0.4ns pulse into RC detector
V1 src 0 PULSE(0 1 0 10p 10p 0.4n 200n)
Rs src n1 50
T1 n1 0 n2 0 Z0=50 TD=7n
T2 n2 0 out 0 Z0=50 TD=13n
Rl out 0 50
Rdet out cap 1k
Cdet cap 0 10p
.tran 2n 30n
.end
",
    )
    .unwrap();
    let tr_cas = deck_cas
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let i_cap = node_idx(&tr_cas, "cap");
    let v_cap_22 = sample_at(&tr_cas.samples, i_cap, 22e-9);
    assert!(
        (v_cap_22 - 0.0167).abs() < 2e-3,
        "cascaded T1+T2 missed narrow pulse at TD1+TD2=20ns: V(cap, 22ns)={v_cap_22:.6}"
    );

    // 2) Shared non-ground return node `m1 == m2 != 0` across DC, AC, and transient.
    let deck_ret = parse_nonlinear(
        "* T1 with shared non-ground return node
V1 src 0 DC 1 AC 1 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
T1 in ret out ret Z0=50 TD=10n
Rl out ret 50
Rret ret 0 10
.tran 0.2n 25n
.end
",
    )
    .unwrap();
    let op = deck_ret.operating_point(NewtonOptions::default()).unwrap();
    assert!((op_voltage(&op, "ret") - 10.0 / 110.0).abs() < 1e-10);
    assert!((op_voltage(&op, "out") - 60.0 / 110.0).abs() < 1e-10);
    let net_ret = deck_ret.build().unwrap();
    let ac = net_ret
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(electra_circuit::ElectricPotential::from_base(
                Complex64::new(1.0, 0.0),
            )),
        )
        .unwrap();
    let pt = ac.solve(Frequency::from_base(25e6)).unwrap();
    let diff = pt.voltage("out").unwrap().into_base() - pt.voltage("ret").unwrap().into_base();
    assert!((diff - Complex64::new(0.0, -50.0 / 110.0)).norm() < 1e-10);

    // 3) Behavioral B source sensing I(V2) declared after T1.
    let deck_b = parse_nonlinear(
        "* Behavioral I(V2) after T1
V1 src 0 DC 1 PULSE(0 1 0 10p 10p 100n 200n)
Rs src in 50
T1 in 0 out 0 Z0=50 TD=10n
V2 out out2 DC 0
Rl out2 0 50
B1 mon 0 V=100*I(V2)
Rmon mon 0 1k
.tran 0.5n 25n
.end
",
    )
    .unwrap();
    let tr_b = deck_b
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let im = node_idx(&tr_b, "mon");
    assert!(sample_at(&tr_b.samples, im, 5e-9).abs() < 1e-4);
    assert!((sample_at(&tr_b.samples, im, 15e-9) - 1.0).abs() < 1e-3);
}

/// An edge that is shorter than a step of the solver arrives straight, also if a fraction of it has
/// come at an output (#536).
#[test]
fn a_short_edge_keeps_its_shape() {
    for accuracy in [TransientAccuracy::default(), TransientAccuracy::LINEAR] {
        for delay in ["13.475n", "13.46n", "13.425n"] {
            let deck = format!(
                "* edge on a line
V1 s 0 PWL(0 0 4.45n 0 4.55n 1 1u 1)
R1 s a 50
T1 a 0 c 0 Z0=50 TD={delay}
R2 c 0 1g
.tran 1n 30n
.end
"
            );
            let run = parse_nonlinear(&deck)
                .unwrap()
                .transient(NewtonOptions::default(), accuracy)
                .unwrap();
            let node = node_idx(&run, "c");
            let delay: f64 = delay.trim_end_matches('n').parse().unwrap();
            for at in 0..=30 {
                let ns = f64::from(at);
                let expected = ((ns - delay - 4.45) / 0.1).clamp(0., 1.);
                let found = sample_at(&run.samples, node, ns * 1e-9);
                assert!(
                    (found - expected).abs() < 2e-4,
                    "{delay} {ns} {found} {expected}"
                );
            }
        }
    }
}

/// Voltage at the far end of a 50 Ω line between two resistors, as a sum of all its reflections.
fn bounced(source: impl Fn(f64) -> f64, [rs, rl, delay]: [f64; 3], t: f64) -> f64 {
    let [near, far] = [rs, rl].map(|r| (r - 50.) / (r + 50.));
    let mut sum = 0.;
    let mut size = 50. / (rs + 50.) * (1. + far);
    let mut at = t - delay;
    while at > 0. && size.abs() > 1e-15 {
        sum += size * source(at);
        size *= near * far;
        at -= 2. * delay;
    }
    sum
}

/// Edges of 0.1 ns on lines with outputs every nanosecond, over thousands of corners and with
/// reflections at both ends (#539).
#[test]
fn every_arrival_is_met() {
    let clock = |t: f64| {
        let at = (t - 1e-9).rem_euclid(10e-9);
        let high = (at / 1e-10).min((5.1e-9 - at) / 1e-10).clamp(0., 1.);
        if t < 1e-9 { 0. } else { high }
    };
    let edge = |t: f64| ((t - 4.45e-9) / 1e-10).clamp(0., 1.);
    let jump = |t: f64| f64::from(u8::from(t > 4.45e-9));
    type Wave<'a> = &'a dyn Fn(f64) -> f64;
    let waves: [(&str, Wave<'_>, f64); 3] = [
        ("PULSE(0 1 1n .1n .1n 4.9n 10n)", &clock, 3000.),
        ("PWL(0 0 4.45n 0 4.55n 1 1 1)", &edge, 1000.),
        ("PWL(0 0 4.45n 0 4.45n 1 1 1)", &jump, 1000.),
    ];
    for (shape, wave, stop) in waves {
        for [rs, rl] in [
            [10., 200.],
            [50., 1e6],
            [0.001, 1e9],
            [20., 1e9],
            [200., 1.],
        ] {
            let deck = format!(
                "* line\nV1 s 0 {shape}\nR1 s a {rs}\nT1 a 0 c 0 Z0=50 TD=13.375n\nR2 c 0 {rl}\n\
                 .tran 1n {stop}n\n.end\n"
            );
            let run = parse_nonlinear(&deck)
                .unwrap()
                .transient(NewtonOptions::default(), TransientAccuracy::default())
                .unwrap();
            let node = node_idx(&run, "c");
            let (mut worst, mut largest) = ((0_f64, 0.), 1_f64);
            for sample in &run.samples {
                let t = sample.time.into_base();
                let expected = bounced(wave, [rs, rl, 13.375e-9], t);
                largest = largest.max(expected.abs());
                let error = (sample.volts[node].into_base() - expected).abs();
                if error > worst.0 {
                    worst = (error, t);
                }
            }
            // Without losses the allowed errors of hundreds of reflections add up.
            let allowed = if rs < 1. { 1e-3 } else { 1e-4 };
            assert!(worst.0 < allowed * largest, "{shape} {rs} {rl}: {worst:?}");
        }
    }
}

/// A capacitor at one end bends the wave, which the resistor at the other end has to follow.
#[test]
fn a_resistor_follows_the_wave_that_arrives() {
    let run = |step: &str| {
        let deck = format!(
            "* line\nV1 s 0 PWL(0 0 1n 0 1.1n 1 1 1)\nR1 s a 10\nT1 a 0 c 0 Z0=50 TD=13.39n\n\
             C2 c 0 5p\nR2 c 0 1k\n.tran 1n 200n 0 {step}\n.end\n"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        deck.transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
            .unwrap()
    };
    let (coarse, fine) = (run("1n"), run("0.02n"));
    for (a, b) in coarse.samples.iter().zip(&fine.samples) {
        for ((name, a), (_, b)) in a.volts.iter().zip(&b.volts) {
            let error = (a - b).into_base().abs();
            assert!(error < 1e-4, "{name} {error}");
        }
    }
}

/// Lines of different delays make many corners out of each one. Their number stays within reason, and
/// the result that of short steps.
#[test]
fn corners_do_not_multiply_without_end() {
    let stubs = "V1 s 0 PULSE(0 1 1n .1n .1n 4.9n 10n)\nRS s n0 50\n\
        T9 n0 0 h 0 Z0=50 TD=2.1373n\nT0 h 0 e0 0 Z0=50 TD=1.3375123n\n\
        T1 h 0 e1 0 Z0=50 TD=0.38731931n\nRG0 e0 0 10k\nRG1 e1 0 10k";
    let ring = "V1 s 0 PWL(0 0 4.45n 0 4.55n 1 1 1)\nRS s a 1\n\
        T1 a 0 b 0 Z0=50 TD=13.375123n\nT2 b 0 c 0 Z0=75 TD=3.8731931n\n\
        T3 c 0 d 0 Z0=30 TD=7.3871771n\nRL d 0 1g";
    let sine = "V1 s 0 SIN(0 1 37meg)\nR1 s a 10\nT1 a 0 c 0 Z0=50 TD=13.375n\nR2 c 0 200";
    let (usual, fine) = (TransientAccuracy::default(), TransientAccuracy::LINEAR);
    for (name, deck, stop, accuracy, [most, allowed]) in [
        ("stubs", stubs, 200, usual, [30_000., 1e-3]),
        ("ring", ring, 1000, usual, [100_000., 3e-3]),
        ("sine", sine, 400, usual, [3_000., 3e-4]),
        ("sine", sine, 400, fine, [20_000., 1e-6]),
    ] {
        let run = |step: &str, accuracy| {
            let deck = format!("* lines\n{deck}\n.tran 1n {stop}n 0 {step}\n.end\n");
            let deck = parse_nonlinear(&deck).unwrap();
            deck.transient(NewtonOptions::default(), accuracy).unwrap()
        };
        let found = run("1n", accuracy);
        let short = run("0.01n", if name == "sine" { fine } else { usual });
        let mut worst = 0_f64;
        for (a, b) in found.samples.iter().zip(&short.samples) {
            for (a, b) in a.volts.values().iter().zip(b.volts.values()) {
                worst = worst.max((*a - *b).into_base().abs());
            }
        }
        let steps = found.stats.accepted + found.stats.rejected_lte;
        assert!(
            (steps as f64) < most && worst < allowed,
            "{name} {steps} {worst}"
        );
    }
}
