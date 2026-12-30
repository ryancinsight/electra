//! Integration tests for measured Touchstone N-port (`S`-parameter) MNA elements
//! across DC operating point, tabulated small-signal AC, passive rational-fit transient,
//! SPICE `S` deck cards, passivity enforcement, and out-of-band diagnostics.

use electra_ac::interconnect::Line;
use electra_ac::touchstone::{
    DataFormat, FreqUnit, MatrixFormat, Touchstone1P, Touchstone2P, TouchstoneNP,
};
use electra_ac::vector_fit::{VectorFitOptions, fit_rational_matrix};
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, NewtonOptions, NonlinearCircuit, NonlinearError, TouchstoneDcPolicy,
    TouchstoneNPortSpec, TransientAccuracy,
};
use electra_circuit::{
    Capacitance, ElectricConductance, ElectricPotential, ElectricalImpedance, Inductance,
    OwnedNonlinearPoint, parse, parse_nonlinear, parse_nonlinear_file,
};
use std::f64::consts::TAU;
use std::fs;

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
    for pair in samples.windows(2) {
        let t0 = pair[0].time.into_base();
        let t1 = pair[1].time.into_base();
        if target_t >= t0 - 1e-18 && target_t <= t1 + 1e-18 {
            let v0 = pair[0].volts[node].1.into_base();
            let v1 = pair[1].volts[node].1.into_base();
            if (t1 - t0).abs() <= 1e-18 {
                return v1;
            }
            let alpha = ((target_t - t0) / (t1 - t0)).clamp(0.0, 1.0);
            return v0 + alpha * (v1 - v0);
        }
    }
    panic!("target time {target_t} out of range");
}

/// Build a 1-port parallel R || C Touchstone table from `0 Hz` to `f_max`.
fn make_rc_1p(r_ohm: f64, c_f: f64, z0: f64, freqs: &[f64]) -> Touchstone1P {
    let samples: Vec<(Frequency, ElectricalImpedance<Complex64>)> = freqs
        .iter()
        .map(|&f| {
            let y = Complex64::new(1.0 / r_ohm, TAU * f * c_f);
            (
                Frequency::from_base(f),
                ElectricalImpedance::from_base(Complex64::new(1.0, 0.0) / y),
            )
        })
        .collect();
    Touchstone1P::from_impedances(ElectricalImpedance::from_base(z0), &samples).unwrap()
}

/// Build a 2-port uniform RLGC line Touchstone table from `0 Hz` to `f_max`.
fn make_line_2p(
    r_tot: f64,
    l_tot: f64,
    g_tot: f64,
    c_tot: f64,
    z0: f64,
    freqs: &[f64],
) -> Touchstone2P {
    let line = Line::new(
        ElectricalImpedance::from_base(r_tot),
        Inductance::from_base(l_tot),
        ElectricConductance::from_base(g_tot),
        Capacitance::from_base(c_tot),
    )
    .unwrap();
    let z0_qty = ElectricalImpedance::from_base(z0);
    let mut points = Vec::with_capacity(freqs.len());
    for &f in freqs {
        let (s11, s21) = if f == 0.0 {
            let gamma = (r_tot * g_tot).sqrt();
            let rise = -(-2.0 * gamma).exp_m1();
            let sinhc = if gamma == 0.0 {
                1.0
            } else {
                rise * 0.5 / gamma
            };
            let series = (r_tot / z0) * sinhc;
            let shunt = (g_tot * z0) * sinhc;
            let denom = 2.0 - rise + series + shunt;
            (
                Complex64::new((series - shunt) / denom, 0.0),
                Complex64::new((-gamma).exp() * 2.0 / denom, 0.0),
            )
        } else {
            let tp = line.at(Frequency::from_base(f), z0_qty).unwrap();
            (tp.reflection, tp.transmission)
        };
        points.push((Frequency::from_base(f), [[s11, s21], [s21, s11]]));
    }
    Touchstone2P {
        reference: z0_qty,
        points,
    }
}

/// Acceptance criterion (1): A one-port measured RC `.s1p` impedance reproduces the native
/// R/C circuit's AC response exactly at tabulated frequencies, within the tabulation's own
/// linear interpolation error between samples, and matches the native RC transient step.
#[test]
fn one_port_measured_rc_matches_native_ac_and_transient() {
    let r_load = 100.0;
    let c_load = 10e-9; // f_c = 1 / (2*pi*100*10n) ≈ 159.15 kHz
    let r_src = 50.0;
    // Tabulate from DC to 2 MHz in 10 kHz steps (201 points).
    let freqs: Vec<f64> = (0..=200).map(|k| k as f64 * 10e3).collect();
    let s1p = make_rc_1p(r_load, c_load, 50.0, &freqs);
    let spec = TouchstoneNPortSpec::from_1p(s1p.clone()).expect("passive 1-port builds");

    // Native RC reference circuit:
    let native_deck = parse_nonlinear(
        "* Native RC reference
V1 src 0 DC 1 AC 1 PULSE(0 1 0 10n 10n 20u 40u)
Rs src out 50
Rload out 0 100
Cload out 0 10n
.tran 50n 5u
.end
",
    )
    .unwrap();
    let native_net = native_deck.build().unwrap();
    let native_ac = native_net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();

    // Touchstone 1-port circuit via library API:
    let mut ts_net = NonlinearCircuit::new(
        parse("V1 src 0 DC 1 PULSE(0 1 0 10n 10n 20u 40u)\nRs src out 50\n.tran 50n 5u\n").unwrap(),
    );
    ts_net
        .touchstone_nport("S1", &[("out", "0")], spec.clone())
        .expect("1-port attaches");

    // Verify exact DC OP: V(out) = 100 / (50 + 100) = 2/3 V.
    let op = ts_net.operating_point(NewtonOptions::default()).unwrap();
    assert!((op.voltage("out").unwrap().into_base() - 100.0 / 150.0).abs() < 1e-12);

    let ts_ac = ts_net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();

    // 1) At exact tabulated frequencies, AC matches native RC to < 1e-11.
    for &f in &[0.0, 10e3, 100e3, 160e3, 500e3, 1.5e6, 2.0e6] {
        let v_native = native_ac
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        let v_ts = ts_ac
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        assert!(
            (v_ts - v_native).norm() < 1e-11,
            "at tabulated f={f:.1e} Hz: ts={v_ts}, native={v_native}"
        );
    }

    // 2) At mid-interval frequencies, AC matches the tabulation's linear interpolation to < 1e-11
    //    and reproduces the native RC curve within the grid's O(df^2) interpolation error (< 2e-3).
    for &f in &[15e3, 155e3, 425e3, 1.235e6] {
        let v_native = native_ac
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        let v_ts = ts_ac
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        // Exact analytical circuit response with the linearly interpolated S11:
        let s_interp = spec.s_at(Frequency::from_base(f)).unwrap()[0];
        let z_interp = Complex64::new(50.0, 0.0) * (Complex64::new(1.0, 0.0) + s_interp)
            / (Complex64::new(1.0, 0.0) - s_interp);
        let v_interp = z_interp / (z_interp + Complex64::new(r_src, 0.0));
        assert!(
            (v_ts - v_interp).norm() < 1e-11,
            "mid-interval f={f:.1e}: AC stamp must match tabulated interpolation"
        );
        assert!(
            (v_ts - v_native).norm() < 2e-3,
            "mid-interval f={f:.1e}: ts={v_ts}, native={v_native}"
        );
    }

    // 3) Transient step response matches native RC charging curve (tau = (Rs||Rload)*C = 333.3 ns).
    let tr_native = native_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let tr_ts = ts_net
        .transient_within(
            native_deck.tran_spec().unwrap(),
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .expect("1-port Touchstone transient converges");
    let i_nat = node_idx(&tr_native, "out");
    let i_ts = node_idx(&tr_ts, "out");
    for &t in &[0.1e-6, 0.33e-6, 1.0e-6, 3.0e-6] {
        let vn = sample_at(&tr_native.samples, i_nat, t);
        let vt = sample_at(&tr_ts.samples, i_ts, t);
        assert!(
            (vt - vn).abs() < 2e-3,
            "RC transient at t={t:.2e}: touchstone={vt:.5}, native={vn:.5}"
        );
    }
}

/// Acceptance criterion (2): A two-port transmission-line `.s2p` section reproduces the
/// exact analytic ABCD transfer in AC (including half-wave resonances where `I + S` is
/// singular) and reproduces the transmission-line propagation delay in transient.
#[test]
fn two_port_line_section_matches_analytic_abcd_in_ac_and_delay_in_transient() {
    // Slightly lossy 50 Ω, 2 ns line section:
    // L_tot = 100 nH, C_tot = 40 pF -> Z_inf = 50 Ω, TD = sqrt(100n * 40p) = 2.0 ns.
    // R_tot = 2 Ω, G_tot = 8e-4 S -> distortionless (R/L = G/C = 2e7), atten = exp(-0.04) ≈ 0.960789.
    let r_tot = 2.0;
    let l_tot = 100e-9;
    let g_tot = 8e-4;
    let c_tot = 40e-12;
    let z0 = 50.0;
    let rs = 50.0;
    let rl = 75.0;

    // 101 points from 0 Hz to 1.0 GHz (phase span = 2*pi*1G*2n = 4*pi rad = 2 full wavelengths!).
    let freqs: Vec<f64> = (0..=100).map(|k| k as f64 * 10e6).collect();
    let s2p = make_line_2p(r_tot, l_tot, g_tot, c_tot, z0, &freqs);

    // Write to a temporary `.s2p` file and exercise the SPICE `S` deck card with relative path!
    let tmp_dir =
        std::env::temp_dir().join(format!("electra_touchstone_2p_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);
    let s2p_path = tmp_dir.join("line_2ns.s2p");
    {
        let mut buf = Vec::new();
        s2p.write(FreqUnit::MHz, DataFormat::Ri, &mut buf).unwrap();
        fs::write(&s2p_path, buf).unwrap();
    }
    let deck_path = tmp_dir.join("line_test.cir");
    fs::write(
        &deck_path,
        "* Two-port Touchstone line section via S card
V1 src 0 DC 1 AC 1 PULSE(0 1 0 0.4n 0.4n 10n 20n)
Rs src in 50
S1 in 0 out 0 file=\"line_2ns.s2p\" order=16
Rl out 0 75
.tran 0.05n 8n
.end
",
    )
    .unwrap();

    let deck = parse_nonlinear_file(&deck_path).expect("S card deck parses");

    // 1) Verify exact AC transfer against analytic hyperbolic ABCD across the band,
    //    including DC (0 Hz), quarter-wave (125 MHz -> interpolated), half-wave (250 MHz), and 1 GHz.
    let net = deck.build().expect("deck builds");
    let ac = net
        .small_signal(NewtonOptions::default())
        .expect("small signal builds")
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();

    for &freq_hz in &[0.0, 50e6, 250e6, 500e6, 750e6, 1.0e9] {
        let vout = ac
            .solve(Frequency::from_base(freq_hz))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        let w = TAU * freq_hz;
        let z_line = Complex64::new(r_tot, w * l_tot);
        let y_line = Complex64::new(g_tot, w * c_tot);
        let gamma = (z_line * y_line).sqrt();
        let zc = (z_line / y_line).sqrt();
        let a = gamma.cosh();
        let b = zc * gamma.sinh();
        let c_abcd = gamma.sinh() / zc;
        let expected = Complex64::new(1.0, 0.0) / (a + b / rl + rs * (c_abcd + a / rl));
        assert!(
            (vout - expected).norm() < 1e-10,
            "2-port AC at f={freq_hz:.3e} Hz: got {vout}, expected {expected}"
        );
    }

    // 2) Verify transient transmission-line delay behavior (TD = 2.0 ns) with matched 50 Ω load:
    let matched_deck = parse_nonlinear(&format!(
        "* Matched 2-port Touchstone transient delay
V1 src 0 PULSE(0 1 0 0.5n 0.5n 10n 20n)
Rs src in 50
S1 in 0 out 0 file=\"{}\" order=16
Rl out 0 50
.tran 0.05n 8n
.end
",
        s2p_path.display()
    ))
    .unwrap();
    let tr = matched_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("2-port Touchstone transient converges");
    let i_in = node_idx(&tr, "in");
    let i_out = node_idx(&tr, "out");
    let expected_settled = 0.5 * (-0.04_f64).exp(); // ≈ 0.4804 V

    // Source end launches immediately to ~0.50 V by t = 1.0 ns.
    let vin_1ns = sample_at(&tr.samples, i_in, 1.0e-9);
    assert!(
        (vin_1ns - 0.5).abs() < 0.03,
        "V(in) at 1 ns should be ~0.50 V, got {vin_1ns:.4}"
    );
    // Load end stays near 0 V before the 2.0 ns flight time (e.g., t = 1.2 ns).
    let vout_before = sample_at(&tr.samples, i_out, 1.2e-9);
    assert!(
        vout_before.abs() < 0.03,
        "V(out) at 1.2 ns (before 2 ns delay) should be near 0 V, got {vout_before:.4}"
    );
    // Load end crosses half-height around t = TD + 0.5 * t_rise = 2.25 ns and settles at ~0.4804 V.
    let vout_mid = sample_at(&tr.samples, i_out, 2.25e-9);
    assert!(
        vout_mid > 0.15 && vout_mid < 0.35,
        "V(out) at midpoint 2.25 ns should be near half-height ~0.24 V, got {vout_mid:.4}"
    );
    let vout_settled = sample_at(&tr.samples, i_out, 5.0e-9);
    assert!(
        (vout_settled - expected_settled).abs() < 0.02,
        "V(out) settled at 5 ns should be ~{expected_settled:.4} V, got {vout_settled:.4}"
    );

    let _ = fs::remove_dir_all(&tmp_dir);
}

/// Acceptance criterion (3): Non-passive datasets and out-of-band extrapolations (both in AC
/// and at DC when `f_min > 0`) are reported as explicit errors, never silently stamped.
#[test]
fn non_passive_and_out_of_band_data_are_reported_never_silently_stamped() {
    // 1) Non-passive 1-port (|S11| = 1.05 > 1) rejected immediately on construction:
    let active_1p = Touchstone1P {
        reference: ElectricalImpedance::from_base(50.0),
        points: vec![
            (Frequency::from_base(0.0), Complex64::new(0.2, 0.0)),
            (Frequency::from_base(1e6), Complex64::new(1.05, 0.0)),
        ],
    };
    let err = TouchstoneNPortSpec::from_1p(active_1p).expect_err("non-passive 1P must fail");
    assert!(
        matches!(err, NonlinearError::Source(ref m) if m.contains("non-passive")),
        "unexpected error: {err:?}"
    );

    // 2) Non-passive 2-port where every individual |S_ij| < 1 (0.8), yet σ_max(S) > 1:
    let active_2p = Touchstone2P {
        reference: ElectricalImpedance::from_base(50.0),
        points: vec![
            (
                Frequency::from_base(0.0),
                [
                    [Complex64::new(0.8, 0.0), Complex64::new(0.8, 0.0)],
                    [Complex64::new(0.8, 0.0), Complex64::new(0.8, 0.0)],
                ],
            ),
            (
                Frequency::from_base(1e6),
                [
                    [Complex64::new(0.5, 0.0), Complex64::new(0.0, 0.0)],
                    [Complex64::new(0.0, 0.0), Complex64::new(0.5, 0.0)],
                ],
            ),
        ],
    };
    let err2 = TouchstoneNPortSpec::from_2p(active_2p).expect_err("non-passive 2P must fail");
    assert!(
        matches!(err2, NonlinearError::Source(ref m) if m.contains("non-passive")),
        "unexpected error: {err2:?}"
    );

    // 3) Band-limited dataset [1 MHz, 10 MHz] with NO 0 Hz point:
    //    - Default strict DC policy rejects silent DC extrapolation at build/OP time!
    let band_freqs: Vec<f64> = (1..=10).map(|k| k as f64 * 1e6).collect();
    let band_1p = make_rc_1p(100.0, 1e-9, 50.0, &band_freqs);
    let strict_spec = TouchstoneNPortSpec::from_1p(band_1p.clone()).unwrap();
    let mut strict_net = NonlinearCircuit::new(parse("V1 src 0 1\nRs src out 50\n").unwrap());
    let dc_err = strict_net
        .touchstone_nport("S1", &[("out", "0")], strict_spec)
        .expect_err("strict DC policy must forbid silent DC extrapolation");
    assert!(
        matches!(dc_err, NonlinearError::Source(ref m) if m.contains("DC extrapolation is forbidden")),
        "unexpected DC error: {dc_err:?}"
    );

    // 4) Even with explicit `FromRationalFit` DC opt-in, AC queries below f_min or above f_max
    //    are strictly reported as out-of-band errors!
    let fit_dc_spec = TouchstoneNPortSpec::from_1p(band_1p)
        .unwrap()
        .with_dc_policy(TouchstoneDcPolicy::FromRationalFit);
    let mut opt_net = NonlinearCircuit::new(parse("V1 src 0 1\nRs src out 50\n").unwrap());
    opt_net
        .touchstone_nport("S1", &[("out", "0")], fit_dc_spec)
        .expect("explicit dc=fit allows DC OP");
    let ac = opt_net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();

    // In-band succeeds:
    assert!(ac.solve(Frequency::from_base(5e6)).is_ok());
    // Below f_min (500 kHz < 1 MHz) fails explicitly:
    let lo_err = ac
        .solve(Frequency::from_base(500e3))
        .err()
        .expect("below f_min must fail");
    assert!(
        matches!(lo_err, NonlinearError::Source(ref m) if m.contains("out of band")),
        "unexpected low-band error: {lo_err:?}"
    );
    // Above f_max (15 MHz > 10 MHz) fails explicitly:
    let hi_err = ac
        .solve(Frequency::from_base(15e6))
        .err()
        .expect("above f_max must fail");
    assert!(
        matches!(hi_err, NonlinearError::Source(ref m) if m.contains("out of band")),
        "unexpected high-band error: {hi_err:?}"
    );
}

/// General 3-port Touchstone v2.0 resistor star/splitter, reference impedance renormalization
/// (`z0=75` on a 50 Ω file), subcircuit wrapping, and `.pz` explicit refusal.
#[test]
fn three_port_v2_renormalization_subckt_and_pz_refusal() {
    // 3-port symmetric 50 Ω resistive power splitter (three 50/3 Ω series branches in a Y):
    // Exact S-matrix at all frequencies (matched on all 3 ports): S_ii = 0, S_ij = 0.5 (i != j).
    // Check: sum_j |S_ij|^2 = 0 + 0.25 + 0.25 = 0.5 <= 1 -> passive!
    // Check: when port 2 and port 3 are terminated in 50 Ω, V2 = V3 = 0.5 * V1!
    let s_mat = vec![
        Complex64::new(0.0, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.0, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.5, 0.0),
        Complex64::new(0.0, 0.0),
    ];
    let np = TouchstoneNP {
        ports: 3,
        references: vec![ElectricalImpedance::from_base(50.0); 3],
        points: vec![
            (Frequency::from_base(0.0), s_mat.clone()),
            (Frequency::from_base(1e6), s_mat.clone()),
            (Frequency::from_base(1e9), s_mat),
        ],
    };

    let tmp_dir =
        std::env::temp_dir().join(format!("electra_touchstone_3p_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);
    let s3p_path = tmp_dir.join("splitter.s3p");
    {
        let mut buf = Vec::new();
        np.write_v2(FreqUnit::MHz, DataFormat::Ri, MatrixFormat::Full, &mut buf)
            .unwrap();
        fs::write(&s3p_path, buf).unwrap();
    }

    // Exercise v2.0 3-port parsing + z0=75 renormalization (physics must be invariant!) + .subckt!
    let deck = parse_nonlinear(&format!(
        "* 3-port splitter renormalized to 75 ohm inside subckt
.subckt split a b c
Ssplit a 0 b 0 c 0 file=\"{}\" z0=75
.ends
V1 src 0 DC 2 AC 2
Rs src p1 50
X1 p1 p2 p3 split
R2 p2 0 50
R3 p3 0 50
.pz src 0 p2 0 vol pz
.end
",
        s3p_path.display()
    ))
    .expect("3-port subckt deck parses");

    // DC OP: matched input V(p1) = 1.0 V, V(p2) = V(p3) = 0.5 V!
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    assert!((op_voltage(&op, "p1") - 1.0).abs() < 1e-11);
    assert!((op_voltage(&op, "p2") - 0.5).abs() < 1e-11);
    assert!((op_voltage(&op, "p3") - 0.5).abs() < 1e-11);

    // AC at 100 MHz: V(p2) = V(p3) = 0.5 V!
    let net = deck.build().unwrap();
    let ac = net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(2.0, 0.0))),
        )
        .unwrap();
    let pt = ac.solve(Frequency::from_base(100e6)).unwrap();
    assert!((pt.voltage("p2").unwrap().into_base() - Complex64::new(0.5, 0.0)).norm() < 1e-11);
    assert!((pt.voltage("p3").unwrap().into_base() - Complex64::new(0.5, 0.0)).norm() < 1e-11);

    // Pole-zero explicitly refuses tabulated Touchstone elements:
    let pz_err = deck
        .pole_zero(deck.pz_spec().unwrap(), NewtonOptions::default())
        .expect_err("PZ must reject Touchstone n-ports");
    assert!(
        matches!(pz_err, NonlinearError::Source(ref m) if m.contains("Touchstone")),
        "unexpected PZ error: {pz_err:?}"
    );

    let _ = fs::remove_dir_all(&tmp_dir);
}

/// Direct verification of common-pole matrix Vector Fitting + passivity enforcement in `electra-ac`.
#[test]
fn matrix_vector_fit_reciprocity_and_passivity_enforcement() {
    let freqs: Vec<f64> = (0..=80).map(|k| k as f64 * 10e6).collect();
    let s2p = make_line_2p(2.0, 100e-9, 8e-4, 40e-12, 50.0, &freqs);
    let np = TouchstoneNP::from(s2p);

    let opts = VectorFitOptions {
        order: 14,
        iterations: 10,
        relax: true,
        enforce_stability: true,
        fit_constant: true,
        fit_proportional: false,
    };
    let mut model = fit_rational_matrix(2, 2, &np.points, opts).expect("matrix VF converges");
    assert!(model.is_stable());
    assert!(
        model.rms_error < 1e-3,
        "matrix VF RMS error too large: {:.3e}",
        model.rms_error
    );
    // Exact reciprocity preserved:
    assert!((model.constant[1] - model.constant[2]).abs() == 0.0);
    for r in &model.residues {
        assert!((r[1] - r[2]).norm() == 0.0);
    }

    let check_freqs: Vec<Frequency> = np.points.iter().map(|(f, _)| *f).collect();
    let report = model.enforce_scattering_passivity(&check_freqs, 1e-6);
    assert!(
        report.is_passive && report.max_singular_value <= 1.0 + 1e-6,
        "passivity enforcement failed: {report:?}"
    );
}

/// SPICE `S` deck card edge cases: non-passive file rejected at parse time, port-count
/// mismatch rejected, invalid parameters rejected, and nonlinear diode termination converges
/// cleanly in transient with automatic order selection.
#[test]
fn spice_s_card_validation_and_nonlinear_diode_load() {
    let tmp_dir =
        std::env::temp_dir().join(format!("electra_touchstone_edge_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);

    // Write a non-passive .s1p file and verify SPICE S card rejects it:
    let bad_s1p = tmp_dir.join("active.s1p");
    fs::write(&bad_s1p, "# MHZ S RI R 50\n0.0 0.2 0.0\n10.0 1.2 0.0\n").unwrap();
    let err = parse_nonlinear(&format!(
        "V1 a 0 1\nR1 a b 50\nS1 b 0 file=\"{}\"\n",
        bad_s1p.display()
    ))
    .err()
    .expect("non-passive S card must fail");
    assert!(
        err.message.contains("non-passive"),
        "expected non-passive message, got: {}",
        err.message
    );

    // Write a passive .s2p (1 ns line) and verify port count mismatch + malformed S cards fail:
    let freqs: Vec<f64> = (0..=60).map(|k| k as f64 * 20e6).collect();
    let s2p = make_line_2p(1.0, 50e-9, 4e-4, 20e-12, 50.0, &freqs); // Z0 = 50, TD = 1 ns
    let good_s2p = tmp_dir.join("line_1ns.s2p");
    {
        let mut buf = Vec::new();
        s2p.write(FreqUnit::MHz, DataFormat::Ri, &mut buf).unwrap();
        fs::write(&good_s2p, buf).unwrap();
    }

    // Wrong port count (1 port given for a 2-port file):
    assert!(
        parse_nonlinear(&format!(
            "V1 a 0 1\nS1 a 0 file=\"{}\"\n",
            good_s2p.display()
        ))
        .is_err()
    );
    // Odd node count:
    assert!(
        parse_nonlinear(&format!(
            "V1 a 0 1\nS1 a 0 b file=\"{}\"\n",
            good_s2p.display()
        ))
        .is_err()
    );
    // Unsupported parameter:
    assert!(
        parse_nonlinear(&format!(
            "V1 a 0 1\nS1 a 0 b 0 file=\"{}\" bogus=1\n",
            good_s2p.display()
        ))
        .is_err()
    );
    // Negative z0:
    assert!(
        parse_nonlinear(&format!(
            "V1 a 0 1\nS1 a 0 b 0 file=\"{}\" z0=-50\n",
            good_s2p.display()
        ))
        .is_err()
    );
    // Invalid dc policy:
    assert!(
        parse_nonlinear(&format!(
            "V1 a 0 1\nS1 a 0 b 0 file=\"{}\" dc=magic\n",
            good_s2p.display()
        ))
        .is_err()
    );

    // Passive 2-port .s2p with auto-selected order terminated in a nonlinear diode clamp:
    let deck = parse_nonlinear(&format!(
        "* Touchstone 2-port with nonlinear diode clamp and auto fit order
.model dclamp D(IS=1e-14 N=1 RS=1)
V1 src 0 PULSE(0 3 0 0.3n 0.3n 10n 20n)
Rs src in 50
S1 in 0 out 0 file=\"{}\"
D1 out 0 dclamp
.tran 0.05n 5n
.end
",
        good_s2p.display()
    ))
    .expect("diode-clamped S card parses");

    let tr = deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("diode-clamped Touchstone transient converges");
    let i_out = node_idx(&tr, "out");
    let v_clamped = sample_at(&tr.samples, i_out, 3.5e-9);
    assert!(
        v_clamped > 0.6 && v_clamped < 1.0,
        "diode should clamp Touchstone line output around ~0.8 V, got {v_clamped:.4}"
    );

    let _ = fs::remove_dir_all(&tmp_dir);
}

/// Verifies TR-BDF2 adaptive LTE step-size control for Touchstone rational poles (matching native
/// RLC ringing even on a coarse output grid with no explicit C/L), clean zero decay on DC turn-off
/// (no phantom `dc_bias`), non-uniform v2.0 `[Reference] 50 75`, and shorted/open DC ports.
#[test]
fn touchstone_lte_step_control_turn_off_zero_decay_and_boundary_ports() {
    // 1) 5 MHz Q=10 series RLC 1-port with coarse 100 ns output step (half-period = 100 ns).
    //    LTE step control on SharedPole states must shrink h adaptively to match native RLC.
    let l_val = 10e-6;
    let c_val = 1.0 / ((TAU * 5e6).powi(2) * l_val);
    let r_ser = (TAU * 5e6 * l_val) / 10.0;
    let rlc_samples: Vec<(Frequency, ElectricalImpedance<Complex64>)> = (0..=400)
        .map(|k| {
            let f = k as f64 * 50e3;
            let w = TAU * f;
            let z = if f == 0.0 {
                Complex64::new(1e12, 0.0)
            } else {
                Complex64::new(r_ser, w * l_val - 1.0 / (w * c_val))
            };
            (Frequency::from_base(f), ElectricalImpedance::from_base(z))
        })
        .collect();
    let s1p_rlc =
        Touchstone1P::from_impedances(ElectricalImpedance::from_base(50.0), &rlc_samples).unwrap();
    let spec_rlc = TouchstoneNPortSpec::from_1p(s1p_rlc).unwrap();
    let deck_rlc_native = parse_nonlinear(&format!(
        "* Native RLC coarse tran
V1 src 0 PULSE(0 1 0 1n 1n 5u 10u)
Rs src out 50
Rser out n1 {r_ser}
L1 n1 n2 {l_val}
C1 n2 0 {c_val}
.tran 100n 2u
.end
"
    ))
    .unwrap();
    let mut ts_rlc = NonlinearCircuit::new(
        parse("V1 src 0 PULSE(0 1 0 1n 1n 5u 10u)\nRs src out 50\n.tran 100n 2u\n").unwrap(),
    );
    ts_rlc
        .touchstone_nport("S1", &[("out", "0")], spec_rlc)
        .unwrap();
    let tr_nat = deck_rlc_native
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .unwrap();
    let tr_ts = ts_rlc
        .transient_within(
            deck_rlc_native.tran_spec().unwrap(),
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    assert!(
        tr_ts.stats.accepted >= 100,
        "LTE step control should take adaptive sub-steps, took only {}",
        tr_ts.stats.accepted
    );
    let in_r = node_idx(&tr_nat, "out");
    let it_r = node_idx(&tr_ts, "out");
    for k in 1..=10 {
        let t = k as f64 * 100e-9;
        let vn = sample_at(&tr_nat.samples, in_r, t);
        let vt = sample_at(&tr_ts.samples, it_r, t);
        assert!(
            (vt - vn).abs() < 2e-3,
            "RLC LTE mismatch at t={t:.0e}: native={vn:.5}, ts={vt:.5}"
        );
    }

    // 2) Turn-off from 10 V DC to 0 V even with forced under-fitted order=1 must decay to 0.0000 V.
    let rc2_samples: Vec<(Frequency, ElectricalImpedance<Complex64>)> = (0..=100)
        .map(|k| {
            let f = k as f64 * 1e6;
            let w = TAU * f;
            let z1 = Complex64::new(1.0, 0.0) / Complex64::new(1.0 / 100.0, w * 1e-9);
            let z2 = Complex64::new(1.0, 0.0) / Complex64::new(1.0 / 50.0, w * 1e-10);
            (
                Frequency::from_base(f),
                ElectricalImpedance::from_base(z1 + z2),
            )
        })
        .collect();
    let s1p_rc2 =
        Touchstone1P::from_impedances(ElectricalImpedance::from_base(50.0), &rc2_samples).unwrap();
    let spec_rc2 = TouchstoneNPortSpec::from_1p(s1p_rc2)
        .unwrap()
        .with_fit_order(1)
        .unwrap();
    let mut net_off = NonlinearCircuit::new(
        parse("V1 src 0 DC 10 PULSE(10 0 10n 1n 1n 5u 10u)\nRs src out 50\n.tran 10n 2u\n")
            .unwrap(),
    );
    net_off
        .touchstone_nport("S1", &[("out", "0")], spec_rc2)
        .unwrap();
    let tr_off = net_off
        .transient_within(
            parse_nonlinear("* t\nV1 a 0 0\n.tran 10n 2u\n.end\n")
                .unwrap()
                .tran_spec()
                .unwrap(),
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let io_off = node_idx(&tr_off, "out");
    assert!((sample_at(&tr_off.samples, io_off, 0.0) - 7.5).abs() < 1e-4);
    assert!(
        sample_at(&tr_off.samples, io_off, 1.9e-6).abs() < 1e-4,
        "Touchstone NPort leaked phantom DC voltage on turn-off"
    );

    // 3) Non-uniform v2.0 [Reference] 50 75 + shorted S(0)=-I + open S(0)=+I + shared non-ground return.
    let s11 = 125.0 / 225.0;
    let s22 = 75.0 / 225.0;
    let s21 = 2.0 * (50.0_f64 * 75.0).sqrt() / 225.0;
    let mut s2p_v2 = String::from(
        "[Version] 2.0\n# MHz S RI R 50\n[Number of Ports] 2\n[Two-Port Data Order] 21_12\n[Number of Frequencies] 11\n[Reference] 50 75\n[Network Data]\n",
    );
    for k in 0..=10 {
        let f = k as f64 * 10.0;
        s2p_v2.push_str(&format!("{f} {s11} 0 {s21} 0 {s21} 0 {s22} 0\n"));
    }
    s2p_v2.push_str("[End]\n");
    let spec_v2 = TouchstoneNPortSpec::parse_str(&s2p_v2, 2, None).unwrap();
    let mut net_v2 = NonlinearCircuit::new(
        parse("V1 src 0 DC 1 PULSE(0 1 0 1n 1n 50n 100n)\nRs src in 25\nRl out ret 75\nRret ret 0 10\n.tran 1n 40n\n").unwrap(),
    );
    net_v2
        .touchstone_nport("S1", &[("in", "ret"), ("out", "ret")], spec_v2)
        .unwrap();
    // Series: Rs(25) + R(100) + Rl(75) + Rret(10) = 210 Ω -> V(ret)=10/210, V(out)=85/210
    let op_v2 = net_v2.operating_point(NewtonOptions::default()).unwrap();
    assert!((op_v2.voltage("ret").unwrap().into_base() - 10.0 / 210.0).abs() < 1e-10);
    assert!((op_v2.voltage("out").unwrap().into_base() - 85.0 / 210.0).abs() < 1e-10);
    let ac_v2 = net_v2
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
        )
        .unwrap();
    assert!(
        (ac_v2
            .solve(Frequency::from_base(50e6))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base()
            - Complex64::new(85.0 / 210.0, 0.0))
        .norm()
            < 1e-10
    );

    for (s0_val, exp_v) in [(-1.0, 0.0), (1.0, 1.0)] {
        let pts: Vec<_> = (0..=10)
            .map(|k| {
                (
                    Frequency::from_base(k as f64 * 1e6),
                    vec![Complex64::new(s0_val, 0.0)],
                )
            })
            .collect();
        let spec_b = TouchstoneNPortSpec::from_touchstone(TouchstoneNP {
            ports: 1,
            references: vec![ElectricalImpedance::from_base(50.0)],
            points: pts,
        })
        .unwrap();
        let mut net_b = NonlinearCircuit::new(
            parse("V1 src 0 DC 1 PULSE(0 1 0 1n 1n 50n 100n)\nRs src out 50\n.tran 1n 20n\n")
                .unwrap(),
        );
        net_b
            .touchstone_nport("S1", &[("out", "0")], spec_b)
            .unwrap();
        let op_b = net_b.operating_point(NewtonOptions::default()).unwrap();
        assert!((op_b.voltage("out").unwrap().into_base() - exp_v).abs() < 1e-10);
    }
}
