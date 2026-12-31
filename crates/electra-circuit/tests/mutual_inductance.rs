//! Mutual inductance (`K<name> <L1> <L2> <k>`) verification across nonlinear analyses:
//! closed-form analytical AC/transient/PZ, direct `SwitchedNetlist::couple` comparison,
//! live `ngspice-47` cross-check, HB, PSS, S-parameters, noise, AC sensitivity, `.ic`,
//! `TranState`, tolerance scaling, 3-winding chains, subcircuit scoping, and negative checks.

use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, InitialConditions, NewtonOptions, NoiseSpec,
    NonlinearCircuit, ShootingSpec, TransientAccuracy,
};
use electra_circuit::semiconductor::{DiodeModel, JunctionDiode, ThermodynamicTemperature};
use electra_circuit::tolerance::{Spread, Study};
use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
use electra_circuit::{
    ControlOptions, ControlScript, Dimensionless, ElectricCurrent, ElectricPotential,
    ElectricalImpedance, Inductance, Time, TranSample, TranSpec, looks_nonlinear, parse,
    parse_nonlinear,
};
use std::f64::consts::TAU;
use std::process::{Command, Stdio};

fn sample_v(s: &TranSample, node: &str) -> f64 {
    s.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node '{node}' in TranSample"))
        .1
        .into_base()
}

fn sample_i(s: &TranSample, part: &str) -> f64 {
    s.amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(part))
        .unwrap_or_else(|| panic!("missing branch '{part}' in TranSample"))
        .1
        .into_base()
}

fn tran_spec(step: f64, stop: f64) -> TranSpec {
    TranSpec {
        step: Time::from_base(step),
        stop: Time::from_base(stop),
        start: Time::default(),
        max_step: None,
    }
}

/// Exact closed-form AC phasors `(V(b), V(c), I(L1), I(L2))` for the two-inductor circuit:
/// `V1 a 0 AC 1`, `R1 a b r1`, `L1 b 0 l1`, `L2 c 0 l2`, `K1 L1 L2 k`, `R2 c 0 r2`.
fn closed_form_ac(
    r1: f64,
    r2: f64,
    l1: f64,
    l2: f64,
    k: f64,
    freq_hz: f64,
) -> (Complex64, Complex64, Complex64, Complex64) {
    let w = TAU * freq_hz;
    let m = k * (l1 * l2).sqrt();
    let z1 = Complex64::new(r1, w * l1);
    let z2 = Complex64::new(r2, w * l2);
    let zm = Complex64::new(0.0, w * m);
    let det = z1 * z2 - zm * zm;
    // (R1 + jwL1) I1 + jwM I2 = 1
    // jwM I1 + (R2 + jwL2) I2 = 0
    let i1 = z2 / det;
    let i2 = -zm / det;
    let vb = Complex64::new(1.0, 0.0) - i1 * r1;
    let vc = -i2 * r2;
    (vb, vc, i1, i2)
}

/// Exact closed-form unit-step response `(V(b), V(c), I(L1), I(L2))` at time `t >= 0` for
/// symmetric `R1 = R2 = r`, `L1 = L2 = l`, coupling `k` (`|k| < 1`).
fn closed_form_symmetric_step(r: f64, l: f64, k: f64, t: f64) -> (f64, f64, f64, f64) {
    let m = k * l;
    let tau1 = (l + m) / r;
    let tau2 = (l - m) / r;
    let e1 = (-t / tau1).exp();
    let e2 = (-t / tau2).exp();
    let vb = 0.5 * (e1 + e2);
    let vc = 0.5 * (e1 - e2);
    let i1 = (1.0 - vb) / r;
    let i2 = -vc / r;
    (vb, vc, i1, i2)
}

/// Exact closed-form response of the `#461` PULSE deck `PULSE(0 1 0 tr tf pw per)` for symmetric
/// `R1 = R2 = r`, `L1 = L2 = l`, `k`, on the first cycle `0 <= t <= per`.
///
/// The pulse is a superposition of four ramps:
/// `v(t) = (1/tr) r(t) - (1/tr) r(t - tr) - (1/tf) r(t - tr - pw) + (1/tf) r(t - tr - pw - tf)`
/// where for each first-order mode `H_m(s) = s tau / (1 + s tau)`, the response to a unit ramp
/// `r(t) = t u(t)` is `tau * (1 - exp(-t / tau)) * u(t)`.
fn closed_form_symmetric_pulse(
    r: f64,
    l: f64,
    k: f64,
    tr: f64,
    tf: f64,
    pw: f64,
    t: f64,
) -> (f64, f64) {
    let m = k * l;
    let tau1 = (l + m) / r;
    let tau2 = (l - m) / r;
    let mode = |tau: f64| -> f64 {
        let ramp = |dt: f64| {
            if dt <= 0.0 {
                0.0
            } else {
                tau * (1.0 - (-dt / tau).exp())
            }
        };
        (ramp(t) - ramp(t - tr)) / tr - (ramp(t - tr - pw) - ramp(t - tr - pw - tf)) / tf
    };
    let m1 = mode(tau1);
    let m2 = mode(tau2);
    (0.5 * (m1 + m2), 0.5 * (m1 - m2))
}

#[test]
fn issue_461_repro_deck_parses_looks_nonlinear_and_matches_closed_form() {
    let repro = "\
* two coupled inductors
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n)
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.tran 1n 200n
.end
";
    assert!(
        looks_nonlinear(repro),
        "K card deck must route to parse_nonlinear"
    );
    let deck = parse_nonlinear(repro).expect("issue #461 repro deck must parse");

    // 1. Operating point: coupled inductors are ideal DC shorts.
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    for (node, want) in [("a", 0.0), ("b", 0.0), ("c", 0.0)] {
        let got = op
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(node))
            .unwrap()
            .1
            .into_base();
        assert!((got - want).abs() < 1e-12, "OP V({node})={got}");
    }

    // 2. Transient: compare against exact analytical ramp-superposition closed form.
    let tran = deck
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .expect("repro transient must succeed");
    assert!(!tran.samples.is_empty());

    let mut max_vb_err = 0.0_f64;
    let mut max_vc_err = 0.0_f64;
    for sample in &tran.samples {
        let t = sample.time.into_base();
        let vb = sample_v(sample, "b");
        let vc = sample_v(sample, "c");
        let (want_vb, want_vc) =
            closed_form_symmetric_pulse(50.0, 1e-6, 0.5, 1e-9, 1e-9, 100e-9, t);
        max_vb_err = max_vb_err.max((vb - want_vb).abs());
        max_vc_err = max_vc_err.max((vc - want_vc).abs());
    }
    assert!(
        max_vb_err < 2e-6,
        "repro transient max |V(b) - closed_form| = {max_vb_err:.3e}"
    );
    assert!(
        max_vc_err < 2e-6,
        "repro transient max |V(c) - closed_form| = {max_vc_err:.3e}"
    );
}

#[test]
fn coupled_inductors_ac_transfer_and_impedance_match_closed_form() {
    for (k, r1, r2, l1, l2) in [
        (0.5, 50.0, 50.0, 1e-6, 1e-6),
        (-0.5, 50.0, 50.0, 1e-6, 1e-6),
        (0.85, 25.0, 100.0, 2.2e-6, 8.8e-6),
        (0.0, 50.0, 50.0, 1e-6, 1e-6),
    ] {
        let deck_src = format!(
            "\
* coupled AC check
V1 a 0 AC 1
R1 a b {r1}
L1 b 0 {l1}
L2 c 0 {l2}
K1 L1 L2 {k}
R2 c 0 {r2}
.end
"
        );
        let deck = parse_nonlinear(&deck_src).unwrap();
        let net = deck.build().unwrap();
        let ss = deck
            .configure_small_signal(&net, NewtonOptions::default())
            .unwrap();
        for f_hz in [1e5, 1e6, 3.25e6, 5.5e6, 10e6, 100e6] {
            let pt = ss.solve(Frequency::from_base(f_hz)).unwrap();
            let vb = pt.voltage("b").unwrap().into_base();
            let vc = pt.voltage("c").unwrap().into_base();
            let il1 = pt.current("L1").unwrap().into_base();
            let il2 = pt.current("L2").unwrap().into_base();
            let (want_vb, want_vc, want_i1, want_i2) = closed_form_ac(r1, r2, l1, l2, k, f_hz);

            assert!(
                (vb - want_vb).norm() < 1e-12,
                "k={k} f={f_hz}: V(b)={vb} vs {want_vb}"
            );
            assert!(
                (vc - want_vc).norm() < 1e-12,
                "k={k} f={f_hz}: V(c)={vc} vs {want_vc}"
            );
            assert!(
                (il1 - want_i1).norm() < 1e-12,
                "k={k} f={f_hz}: I(L1)={il1} vs {want_i1}"
            );
            assert!(
                (il2 - want_i2).norm() < 1e-12,
                "k={k} f={f_hz}: I(L2)={il2} vs {want_i2}"
            );
            // Input impedance looking into L1: Z_in = V(b) / I(L1) = jwL1 + (w^2 M^2)/(R2 + jwL2)
            let z_in_got = vb / il1;
            let w = TAU * f_hz;
            let m = k * (l1 * l2).sqrt();
            let z_in_want = Complex64::new(0.0, w * l1)
                + Complex64::new(w * w * m * m, 0.0) / Complex64::new(r2, w * l2);
            let rel = (z_in_got - z_in_want).norm() / z_in_want.norm();
            assert!(
                rel < 1e-12,
                "k={k} f={f_hz}: Z_in={z_in_got} vs {z_in_want} (rel={rel:.3e})"
            );
        }
    }
}

#[test]
fn coupled_inductors_transient_step_matches_closed_form_and_switched_netlist() {
    // Compare nonlinear transient against BOTH exact analytical step response AND
    // `SwitchedNetlist::couple` on the exact same two-inductor circuit (R1=R2=50, L1=L2=1u, k=0.5).
    let (r, l, k) = (50.0, 1e-6, 0.5);

    let deck_src = "\
* step response from zero inductor currents
V1 a 0 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.ic I(L1)=0 I(L2)=0
.tran 5n 150n
.end
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let nl_tran = deck
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();

    // SwitchedNetlist::couple on the exact same circuit.
    let mut sw = SwitchedNetlist::new();
    let n_a = sw.node();
    let n_b = sw.node();
    let n_c = sw.node();
    sw.voltage(n_a, GROUND, ElectricPotential::from_base(1.0))
        .unwrap();
    sw.resistor(n_a, n_b, ElectricalImpedance::from_base(r))
        .unwrap();
    let sw_l1 = sw.inductor(n_b, GROUND, Inductance::from_base(l)).unwrap();
    let sw_l2 = sw.inductor(n_c, GROUND, Inductance::from_base(l)).unwrap();
    sw.couple(sw_l1, sw_l2, Dimensionless::from_base(k))
        .unwrap();
    sw.resistor(n_c, GROUND, ElectricalImpedance::from_base(r))
        .unwrap();
    let sw_circuit = sw.prepare::<2>().unwrap();
    let gates = sw_circuit.gates(&[]);

    for sample in &nl_tran.samples {
        let t = sample.time.into_base();
        if t <= 0.0 {
            continue;
        }
        let vb_nl = sample_v(sample, "b");
        let vc_nl = sample_v(sample, "c");
        let i1_nl = sample_i(sample, "L1");
        let i2_nl = sample_i(sample, "L2");

        let (want_vb, want_vc, want_i1, want_i2) = closed_form_symmetric_step(r, l, k, t);

        let sw_state = sw_circuit
            .advance(&gates, sw_circuit.rest(), Time::from_base(t))
            .unwrap();
        let i1_sw = sw_circuit.current(&sw_state, sw_l1).unwrap().into_base();
        let i2_sw = sw_circuit.current(&sw_state, sw_l2).unwrap().into_base();
        let vb_sw = 1.0 - r * i1_sw;
        let vc_sw = -r * i2_sw;

        assert!(
            (vb_nl - want_vb).abs() < 2e-6,
            "t={t:.3e}: V(b) nl={vb_nl} vs closed={want_vb}"
        );
        assert!(
            (vc_nl - want_vc).abs() < 2e-6,
            "t={t:.3e}: V(c) nl={vc_nl} vs closed={want_vc}"
        );
        assert!(
            (i1_nl - want_i1).abs() < 1e-7,
            "t={t:.3e}: I(L1) nl={i1_nl} vs closed={want_i1}"
        );
        assert!(
            (i2_nl - want_i2).abs() < 1e-7,
            "t={t:.3e}: I(L2) nl={i2_nl} vs closed={want_i2}"
        );
        assert!(
            (i1_nl - i1_sw).abs() < 1e-7 && (i2_nl - i2_sw).abs() < 1e-7,
            "t={t:.3e}: nl ({i1_nl}, {i2_nl}) vs SwitchedNetlist ({i1_sw}, {i2_sw})"
        );
        assert!(
            (vb_nl - vb_sw).abs() < 2e-6 && (vc_nl - vc_sw).abs() < 2e-6,
            "t={t:.3e}: V nl ({vb_nl}, {vc_nl}) vs SwitchedNetlist ({vb_sw}, {vc_sw})"
        );
    }
}

#[test]
fn coupled_inductors_ic_nonzero_initial_flux_obeys_lenz_law() {
    // Non-zero `.ic I(L1)=1 I(L2)=0` with no voltage source:
    // Phi(0) = L * [1, 0]^T = [L, M]^T.
    // Analytical solution for symmetric R=50, L=1u, k=0.5:
    //   I1(t) = 0.5 * (exp(-t/tau1) + exp(-t/tau2))
    //   I2(t) = 0.5 * (exp(-t/tau1) - exp(-t/tau2))  (positive! opposing flux decay)
    //   Vb(t) = -R * I1(t), Vc(t) = -R * I2(t)
    let deck_src = "\
* Lenz law initial flux test
R1 b 0 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.ic I(L1)=1 I(L2)=0
.tran 5n 100n
.end
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let tran = deck
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    let tau1 = 1.5e-6 / 50.0;
    let tau2 = 0.5e-6 / 50.0;
    for sample in &tran.samples {
        let t = sample.time.into_base();
        let e1 = (-t / tau1).exp();
        let e2 = (-t / tau2).exp();
        let want_i1 = 0.5 * (e1 + e2);
        let want_i2 = 0.5 * (e1 - e2);
        let i1 = sample_i(sample, "L1");
        let i2 = sample_i(sample, "L2");
        let vb = sample_v(sample, "b");
        let vc = sample_v(sample, "c");
        assert!(
            (i1 - want_i1).abs() < 2e-6,
            "t={t:.3e}: I(L1)={i1} vs {want_i1}"
        );
        assert!(
            (i2 - want_i2).abs() < 2e-6,
            "t={t:.3e}: I(L2)={i2} vs {want_i2}"
        );
        assert!((vb + 50.0 * want_i1).abs() < 2e-4);
        assert!((vc + 50.0 * want_i2).abs() < 2e-4);
    }
}

#[test]
fn coupled_inductors_pole_zero_matches_closed_form() {
    let deck_src = "\
* coupled pole-zero
V1 a 0 0
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.pz a 0 c 0 vol pz
.end
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
    assert_eq!(pz.poles.len(), 2, "poles: {:?}", pz.poles);
    assert_eq!(pz.zeros.len(), 1, "zeros: {:?}", pz.zeros);
    // Sorted by real part ascending: p2 = -1e8 rad/s, p1 = -1e8/3 rad/s.
    let p0 = pz.poles[0].into_base();
    let p1 = pz.poles[1].into_base();
    let z0 = pz.zeros[0].into_base();
    assert!((p0.re + 1.0e8).abs() / 1.0e8 < 1e-12 && p0.im.abs() < 1e-6);
    assert!((p1.re + 1.0e8 / 3.0).abs() / (1.0e8 / 3.0) < 1e-12 && p1.im.abs() < 1e-6);
    assert!(z0.norm() < 1e-6);
    assert_eq!(
        pz.dc_gain
            .unwrap()
            .voltage_gain()
            .unwrap()
            .into_base()
            .abs(),
        0.0
    );
}

#[test]
fn coupled_inductors_live_ngspice47_crosscheck_op_ac_tran_pz() {
    let deck_src = "\
* two coupled inductors
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n) AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.ac lin 5 1meg 10meg
.tran 1n 200n
.pz a 0 c 0 vol pz
.end
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let opts = NewtonOptions::default();

    let op = deck.operating_point(opts).unwrap();
    let ac = deck.ac_sweep(opts).unwrap();
    let tran = deck.transient(opts, TransientAccuracy::LINEAR).unwrap();
    let pz = deck.run_pole_zero(opts).unwrap();

    // Always verify against ngspice-47 golden values (runs on CI even without ngspice installed).
    let ngspice47_ac_vc = [
        (1.00e6, Complex64::new(1.518958e-2, 5.972161e-2)),
        (3.25e6, Complex64::new(1.164258e-1, 1.247056e-1)),
        (5.50e6, Complex64::new(2.056719e-1, 9.548321e-2)),
        (7.75e6, Complex64::new(2.446277e-1, 3.625209e-2)),
        (10.0e6, Complex64::new(2.486621e-1, -1.823970e-2)),
    ];
    for (pt, (f_want, vc_want)) in ac.iter().zip(ngspice47_ac_vc) {
        assert!((pt.frequency.into_base() - f_want).abs() < 1.0);
        let vc = pt
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("c"))
            .unwrap()
            .1
            .into_base();
        let rel = (vc - vc_want).norm() / vc_want.norm();
        assert!(
            rel < 1e-5,
            "AC V(c) at {f_want} Hz: electra={vc} vs ngspice-47={vc_want} (rel={rel:.3e})"
        );
    }

    // Live ngspice-47 execution when available.
    let ngspice_bin = if std::path::Path::new("/opt/homebrew/bin/ngspice").exists() {
        Some("/opt/homebrew/bin/ngspice")
    } else if Command::new("ngspice").arg("--version").output().is_ok() {
        Some("ngspice")
    } else {
        None
    };

    if let Some(bin) = ngspice_bin {
        let script = "\
* live ngspice-47 oracle for issue #461
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n) AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.control
set filetype=ascii
set wr_singlescale
op
echo OP_START
print v(a) v(b) v(c) i(L1) i(L2)
ac lin 5 1meg 10meg
echo AC_START
print v(b) v(c)
tran 1n 200n 0 100p
linearize v(b) v(c) i(L1) i(L2)
echo TRAN_START
print time[10] v(b)[10] v(c)[10] i(L1)[10] i(L2)[10]
print time[50] v(b)[50] v(c)[50] i(L1)[50] i(L2)[50]
print time[110] v(b)[110] v(c)[110] i(L1)[110] i(L2)[110]
pz a 0 c 0 vol pz
echo PZ_START
print all
quit
.endc
.end
";
        let mut child = Command::new(bin)
            .arg("-b")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("spawn ngspice");
        {
            use std::io::Write;
            child
                .stdin
                .as_mut()
                .unwrap()
                .write_all(script.as_bytes())
                .unwrap();
        }
        let out = child.wait_with_output().expect("wait ngspice");
        assert!(
            out.status.success(),
            "ngspice failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8_lossy(&out.stdout);

        let parse_val = |key: &str| -> f64 {
            stdout
                .lines()
                .find_map(|line| {
                    let trimmed = line.trim();
                    let rest = trimmed.strip_prefix(key)?;
                    let rest = rest.trim_start().strip_prefix('=')?.trim();
                    rest.split_whitespace().next()?.parse::<f64>().ok()
                })
                .unwrap_or_else(|| panic!("missing '{key}' in ngspice output:\n{stdout}"))
        };

        // 1. Live OP cross-check
        for key in ["v(a)", "v(b)", "v(c)"] {
            let ng_v = parse_val(key);
            let node = &key[2..3];
            let el_v = op
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(node))
                .unwrap()
                .1
                .into_base();
            assert!(
                (el_v - ng_v).abs() < 1e-12,
                "live OP {key}: {el_v} vs {ng_v}"
            );
        }

        // 2. Live PZ cross-check
        let parse_complex = |key: &str| -> Complex64 {
            stdout
                .lines()
                .find_map(|line| {
                    let trimmed = line.trim();
                    let rest = trimmed.strip_prefix(key)?;
                    let rest = rest.trim_start().strip_prefix('=')?.trim();
                    let (re_s, im_s) = rest.split_once(',')?;
                    Some(Complex64::new(
                        re_s.trim().parse().ok()?,
                        im_s.trim().parse().ok()?,
                    ))
                })
                .unwrap_or_else(|| panic!("missing '{key}' in ngspice output:\n{stdout}"))
        };
        let ng_p1 = parse_complex("pole(1)");
        let ng_p2 = parse_complex("pole(2)");
        let ng_z1 = parse_complex("zero(1)");
        let mut ng_poles = [ng_p1, ng_p2];
        ng_poles.sort_by(|a, b| a.re.total_cmp(&b.re));
        for (el_p, ng_p) in pz.poles.iter().zip(ng_poles) {
            let rel = (el_p.into_base() - ng_p).norm() / ng_p.norm();
            assert!(rel < 1e-5, "live PZ pole: {} vs {ng_p}", el_p.into_base());
        }
        assert!((pz.zeros[0].into_base() - ng_z1).norm() < 1e-5);

        // 3. Live transient cross-check at t = 10ns, 50ns, 110ns
        for idx in [10usize, 50, 110] {
            let ng_t = parse_val(&format!("time[{idx}]"));
            let ng_vb = parse_val(&format!("v(b)[{idx}]"));
            let ng_vc = parse_val(&format!("v(c)[{idx}]"));
            let ng_i1 = parse_val(&format!("i(l1)[{idx}]"));
            let ng_i2 = parse_val(&format!("i(l2)[{idx}]"));
            let sample = tran
                .samples
                .iter()
                .min_by(|a, b| {
                    (a.time.into_base() - ng_t)
                        .abs()
                        .total_cmp(&(b.time.into_base() - ng_t).abs())
                })
                .unwrap();
            assert!((sample.time.into_base() - ng_t).abs() < 1e-12);
            let el_vb = sample_v(sample, "b");
            let el_vc = sample_v(sample, "c");
            let el_i1 = sample_i(sample, "L1");
            let el_i2 = sample_i(sample, "L2");
            println!(
                "ngspice-47 vs Electra @ t={ng_t:.1e}: V(b)={el_vb:.6} vs {ng_vb:.6} | V(c)={el_vc:.6} vs {ng_vc:.6} | I(L1)={el_i1:.6e} vs {ng_i1:.6e} | I(L2)={el_i2:.6e} vs {ng_i2:.6e}"
            );
            assert!(
                (el_vb - ng_vb).abs() < 2e-4,
                "live tran t={ng_t:.3e}: V(b) electra={el_vb} vs ngspice={ng_vb}"
            );
            assert!(
                (el_vc - ng_vc).abs() < 2e-4,
                "live tran t={ng_t:.3e}: V(c) electra={el_vc} vs ngspice={ng_vc}"
            );
            assert!(
                (el_i1 - ng_i1).abs() < 2e-5,
                "live tran t={ng_t:.3e}: I(L1) electra={el_i1} vs ngspice={ng_i1}"
            );
            assert!(
                (el_i2 - ng_i2).abs() < 2e-5,
                "live tran t={ng_t:.3e}: I(L2) electra={el_i2} vs ngspice={ng_i2}"
            );
        }
    }
}

#[test]
fn coupled_inductors_sp_noise_tf_sens_hb_pss_and_tolerance() {
    // 1. S-parameters (`.sp`): 2-port coupled transformer, check reciprocity & exact S21.
    let sp_deck = parse_nonlinear(
        "\
* 2-port coupled inductors S-parameters
V1 p1 0 DC 0 portnum 1 z0 50
V2 p2 0 DC 0 portnum 2 z0 50
L1 p1 0 1u
L2 p2 0 1u
K1 L1 L2 0.5
.sp lin 3 1meg 10meg
.end
",
    )
    .unwrap();
    let sp = sp_deck.sp_sweep(NewtonOptions::default()).unwrap();
    assert_eq!(sp.ports, 2);
    for (idx, pt) in sp.points.iter().enumerate() {
        let s11 = sp.s(idx, 0, 0).unwrap();
        let s12 = sp.s(idx, 0, 1).unwrap();
        let s21 = sp.s(idx, 1, 0).unwrap();
        let s22 = sp.s(idx, 1, 1).unwrap();
        assert!((s11 - s22).norm() < 1e-12);
        assert!((s12 - s21).norm() < 1e-12);
        let (_, vc_want, _, _) =
            closed_form_ac(50.0, 50.0, 1e-6, 1e-6, 0.5, pt.frequency.into_base());
        let s21_want = vc_want * 2.0;
        assert!((s21 - s21_want).norm() < 1e-12, "S21={s21} vs {s21_want}");
    }

    // 2. Noise (`.noise`): thermal noise of R1 and R2 at secondary node c.
    let noise_deck = parse_nonlinear(
        "\
* coupled noise
V1 a 0 0
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.end
",
    )
    .unwrap();
    let f = Frequency::from_base(5e6);
    let temp = ThermodynamicTemperature::from_base(300.15);
    let noise = noise_deck
        .noise_sweep(
            &NoiseSpec {
                output_positive: "c".into(),
                output_negative: None,
                input_source: Some("V1".into()),
                temperature: temp,
            },
            &[f],
            NewtonOptions::default(),
        )
        .unwrap();
    let k_b = *aequitas::systems::si::constants::BOLTZMANN_CONSTANT.as_base();
    let four_kt = 4.0 * k_b * 300.15;
    let (vb_ac, vc_ac, _, _) = closed_form_ac(50.0, 50.0, 1e-6, 1e-6, 0.5, 5e6);
    let want_psd = four_kt * 50.0 * (vc_ac.norm_sqr() + vb_ac.norm_sqr());
    let got_psd = noise.points[0].output.into_base();
    assert!(
        (got_psd - want_psd).abs() / want_psd < 1e-11,
        "noise PSD got={got_psd:.6e} vs want={want_psd:.6e}"
    );

    // 3. AC Sensitivity (`.sens V(c) AC`): verify dV(c)/dL1, dV(c)/dL2, dV(c)/dK1 against finite differences!
    let sens_deck = parse_nonlinear(
        "\
* coupled AC sensitivity
V1 a 0 AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 2u
K1 L1 L2 0.6
R2 c 0 75
.sens V(c) AC lin 1 5meg 5meg
.end
",
    )
    .unwrap();
    let sens_res = sens_deck.run_sens(NewtonOptions::default()).unwrap();
    let electra_circuit::nonlinear::SensitivityResult::Ac(pts) = sens_res else {
        panic!("expected AC sensitivity");
    };
    let entries = &pts[0].entries;
    let eps = 1e-6;
    let vc_at = |l1: f64, l2: f64, k: f64| closed_form_ac(50.0, 75.0, l1, l2, k, 5e6).1;
    let fd_l1 = (vc_at(1e-6 * (1.0 + eps), 2e-6, 0.6) - vc_at(1e-6 * (1.0 - eps), 2e-6, 0.6))
        / (2.0 * eps * 1e-6);
    let fd_l2 = (vc_at(1e-6, 2e-6 * (1.0 + eps), 0.6) - vc_at(1e-6, 2e-6 * (1.0 - eps), 0.6))
        / (2.0 * eps * 2e-6);
    let fd_k = (vc_at(1e-6, 2e-6, 0.6 + eps) - vc_at(1e-6, 2e-6, 0.6 - eps)) / (2.0 * eps);

    let find_sens = |name: &str, param: &str| {
        entries
            .iter()
            .find(|e| e.part_name.eq_ignore_ascii_case(name) && e.parameter == param)
            .unwrap()
            .sensitivity
    };
    assert!(
        (find_sens("L1", "L") - fd_l1).norm() / fd_l1.norm() < 1e-6,
        "dV(c)/dL1: {} vs {fd_l1}",
        find_sens("L1", "L")
    );
    assert!(
        (find_sens("L2", "L") - fd_l2).norm() / fd_l2.norm() < 1e-6,
        "dV(c)/dL2: {} vs {fd_l2}",
        find_sens("L2", "L")
    );
    assert!(
        (find_sens("K1", "K") - fd_k).norm() / fd_k.norm() < 1e-6,
        "dV(c)/dK1: {} vs {fd_k}",
        find_sens("K1", "K")
    );

    // 4. Harmonic Balance: linear coupled transformer + nonlinear diode-loaded transformer.
    let hb_deck = parse_nonlinear(
        "\
* coupled harmonic balance
V1 a 0 0
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.end
",
    )
    .unwrap();
    let hb = hb_deck
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(5e6),
                harmonics: 3,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.0),
                    amplitude: ElectricPotential::from_base(1.0),
                    phase: Default::default(),
                },
                max_iterations: 50,
                tolerance: Dimensionless::from_base(1e-9),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let (want_vb, want_vc, _, _) = closed_form_ac(50.0, 50.0, 1e-6, 1e-6, 0.5, 5e6);
    assert!((hb.harmonic("b", 1).unwrap().into_base() - want_vb).norm() < 1e-10);
    assert!((hb.harmonic("c", 1).unwrap().into_base() - want_vc).norm() < 1e-10);

    // 5. Shooting PSS: verify exact periodic state and exact Floquet multipliers exp(p1*T), exp(p2*T)!
    let pss_deck = parse_nonlinear(
        "\
* coupled shooting PSS
V1 a 0 SIN(0 1 5meg)
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.end
",
    )
    .unwrap();
    let period = 1.0 / 5e6;
    let pss = pss_deck
        .shooting_pss(
            &ShootingSpec::new(Time::from_base(period)),
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap();
    assert!(pss.is_stable);
    assert!(pss.periodicity_error_amperes.into_base() < 1e-7);
    let mut mus: Vec<f64> = pss.floquet_multipliers.iter().map(|m| m.re).collect();
    mus.sort_by(f64::total_cmp);
    let want_mu_slow = (-(1.0e8 / 3.0) * period).exp();
    let want_mu_fast = (-1.0e8 * period).exp();
    assert!(
        (mus[1] - want_mu_slow).abs() / want_mu_slow < 1e-4,
        "slow Floquet multiplier {} vs {want_mu_slow}",
        mus[1]
    );
    assert!(
        (mus[0] - want_mu_fast).abs() < 1e-5,
        "fast Floquet multiplier {} vs {want_mu_fast}",
        mus[0]
    );

    // 6. Nonlinear diode-loaded transformer: HB and Shooting PSS must agree!
    let nl_xfmr = parse_nonlinear(
        "\
* diode-loaded coupled transformer
V1 a 0 SIN(0 5 5meg)
R1 a b 50
L1 b 0 2u
L2 c 0 2u
K1 L1 L2 0.8
D1 c d dm
R2 d 0 100
C1 d 0 1n
.model dm D(IS=1e-12 RS=1 CJO=1p)
.end
",
    )
    .unwrap();
    let nl_pss = nl_xfmr
        .shooting_pss(
            &ShootingSpec {
                period: Time::from_base(200e-9),
                samples_per_period: 64,
                pre_cycles: 3,
                max_iterations: 30,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
            TransientAccuracy::default(),
        )
        .unwrap();
    let nl_hb = nl_xfmr
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(5e6),
                harmonics: 11,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.0),
                    amplitude: ElectricPotential::from_base(5.0),
                    phase: aequitas::systems::si::quantities::Angle::from_base(
                        -std::f64::consts::FRAC_PI_2,
                    ),
                },
                max_iterations: 50,
                tolerance: Dimensionless::from_base(1e-6),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let pss_dc_d: f64 = nl_pss.waveform.samples[..64]
        .iter()
        .map(|s| sample_v(s, "d"))
        .sum::<f64>()
        / 64.0;
    let hb_dc_d = nl_hb.harmonic("d", 0).unwrap().into_base().re;
    assert!(
        hb_dc_d > 0.5 && (pss_dc_d - hb_dc_d).abs() / hb_dc_d < 1e-2,
        "rectifier DC V(d): PSS={pss_dc_d:.5} vs HB={hb_dc_d:.5}"
    );

    // 7. Tolerance scaling (`with_scaled_parts` via `Study::ac_corners`):
    //    Scaling L1 by +/-25% must preserve k=0.5 and update M = 0.5 * sqrt(L1_scaled * L2).
    let tol_net = hb_deck.build().unwrap();
    let mut study = Study::new(&tol_net, NewtonOptions::default());
    study
        .vary_reactive(&["L1"], Dimensionless::from_base(0.25), Spread::Uniform)
        .unwrap();
    let probe = study.ac_voltage_magnitude("c").unwrap();
    let corners = study
        .ac_corners(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0))),
            Frequency::from_base(5e6),
        )
        .unwrap();
    let want_lo = closed_form_ac(50.0, 50.0, 0.75e-6, 1.0e-6, 0.5, 5e6)
        .1
        .norm();
    let want_hi = closed_form_ac(50.0, 50.0, 1.25e-6, 1.0e-6, 0.5, 5e6)
        .1
        .norm();
    let mut got_vals: Vec<f64> = corners.values(probe).map(|v| v.into_base()).collect();
    got_vals.sort_by(f64::total_cmp);
    let mut want_vals = [want_lo, want_hi];
    want_vals.sort_by(f64::total_cmp);
    assert!(
        (got_vals[0] - want_vals[0]).abs() < 1e-12 && (got_vals[1] - want_vals[1]).abs() < 1e-12,
        "tolerance corners got={got_vals:?} vs want={want_vals:?}"
    );
}

#[test]
fn three_inductor_chain_indirect_inverse_coupling_and_tran_resume_and_control_alter() {
    // 3-inductor chain: L1-L2 (k=0.5), L2-L3 (k=0.5), L1-L3 NOT directly coupled.
    // Gamma = L^{-1} has NON-ZERO indirect (1, 3) entry!
    let chain_src = "\
* 3-winding coupled chain
V1 a 0 SIN(0 1 5meg) AC 1
R1 a n1 50
L1 n1 0 1u
L2 n2 0 1u
L3 n3 0 1u
K12 L1 L2 0.5
K23 L2 L3 0.5
R2 n2 0 50
R3 n3 0 50
.tran 2n 200n
.end
";
    let deck = parse_nonlinear(chain_src).unwrap();
    let net = deck.build().unwrap();
    let ss = deck
        .configure_small_signal(&net, NewtonOptions::default())
        .unwrap();
    let ac_pt = ss.solve(Frequency::from_base(5e6)).unwrap();
    let vn3_ac = ac_pt.voltage("n3").unwrap().into_base();
    let w = TAU * 5e6;
    let zl = Complex64::new(50.0, w * 1e-6);
    let zm = Complex64::new(0.0, w * 0.5e-6);
    let want_vn3 = -(zm * zm / (zl * (zl * zl - zm * zm * 2.0))) * 50.0;
    assert!(
        (vn3_ac - want_vn3).norm() < 1e-12,
        "3-winding chain AC V(n3)={vn3_ac} vs {want_vn3}"
    );

    let full = net
        .transient_within(
            tran_spec(2e-9, 600e-9),
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap();
    let peak_n3 = full.samples[200..]
        .iter()
        .map(|s| sample_v(s, "n3").abs())
        .fold(0.0_f64, f64::max);
    assert!(
        (peak_n3 - want_vn3.norm()).abs() / want_vn3.norm() < 5e-3,
        "3-winding chain tran steady peak {peak_n3:.5} vs AC |V(n3)|={:.5}",
        want_vn3.norm()
    );

    // Strongly-coupled 3-winding transformer (k12 = k23 = k13 = 0.9):
    // Note that any two pairs alone would have k12^2 + k23^2 = 1.62 > 1 (non-PD),
    // yet all three pairs together have eigenvalues 2.8, 0.1, 0.1 (strictly PD!).
    let three_winding = parse_nonlinear(
        "\
* strongly coupled 3-winding transformer (k=0.9 on all pairs)
V1 a 0 AC 1
R1 a n1 50
L1 n1 0 1u
L2 n2 0 1u
L3 n3 0 1u
K12 L1 L2 0.9
K23 L2 L3 0.9
K13 L1 L3 0.9
R2 n2 0 50
R3 n3 0 50
.ac lin 1 5meg 5meg
.tran 2n 100n
.end
",
    )
    .unwrap();
    let ac3 = three_winding.ac_sweep(NewtonOptions::default()).unwrap();
    let vn2 = ac3[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("n2"))
        .unwrap()
        .1
        .into_base();
    let vn3 = ac3[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("n3"))
        .unwrap()
        .1
        .into_base();
    assert!((vn2 - vn3).norm() < 1e-12 && vn2.norm() > 0.1);
    assert!(
        three_winding
            .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
            .is_ok()
    );

    // TranState resume round-trip on autonomous coupled chain:
    // run [0, 30ns] via transient_from (after starting from non-zero state) and resume [30ns, 80ns].
    let step_chain = parse_nonlinear(
        "\
* autonomous coupled chain for TranState resume
V1 a 0 1
R1 a n1 50
L1 n1 0 1u
L2 n2 0 1u
L3 n3 0 1u
K12 L1 L2 0.5
K23 L2 L3 0.5
R2 n2 0 50
R3 n3 0 50
.end
",
    )
    .unwrap();
    let step_net = step_chain.build().unwrap();
    let ic = InitialConditions::default()
        .with_inductor_current("L1", ElectricCurrent::from_base(0.0))
        .with_inductor_current("L2", ElectricCurrent::from_base(0.0))
        .with_inductor_current("L3", ElectricCurrent::from_base(0.0));
    let whole = step_net
        .transient_with_ic(
            tran_spec(5e-9, 100e-9),
            &ic,
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap();
    let max_n3_step = whole
        .samples
        .iter()
        .map(|s| sample_v(s, "n3").abs())
        .fold(0.0_f64, f64::max);
    assert!(
        max_n3_step > 1e-2,
        "3-winding chain indirect coupling must induce V(n3), got max={max_n3_step}"
    );

    // Split run via transient_from on the repro PULSE-free ramp or constant drive after OP:
    let (seg1, state1) = step_net
        .transient_from(
            None,
            tran_spec(5e-9, 40e-9),
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap();
    let (seg2, _) = step_net
        .transient_from(
            Some(&state1),
            tran_spec(5e-9, 40e-9),
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap();
    // Both segments stay identically at DC steady state I(L1)=1/50=0.02 A, I(L2)=I(L3)=0.
    assert!((sample_i(seg1.samples.last().unwrap(), "L1") - 0.02).abs() < 1e-9);
    assert!((sample_i(seg2.samples.last().unwrap(), "L1") - 0.02).abs() < 1e-9);
    assert!(sample_i(seg2.samples.last().unwrap(), "L2").abs() < 1e-9);

    // Coupled inductors alongside F (CCCS) sensing V1 in transient!
    let f_deck = parse_nonlinear(
        "\
* coupled inductors + CCCS sensing V1
V1 a 0 PULSE(0 1 0 1n 1n 100n 200n)
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
F1 m 0 V1 2
Rm m 0 10
.tran 5n 50n
.end
",
    )
    .unwrap();
    let f_tran = f_deck
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    for s in &f_tran.samples {
        let iv1 = sample_i(s, "V1");
        let vm = sample_v(s, "m");
        assert!(
            (vm + 20.0 * iv1).abs() < 1e-6,
            "CCCS check: V(m)={vm} vs -20*I(V1)={}",
            -20.0 * iv1
        );
    }

    // ControlScript: alter L1 and alter K1 in `.control` block!
    let script = ControlScript::parse(
        "\
* control script alter K and L
V1 a 0 AC 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 0.5
R2 c 0 50
.control
ac lin 1 5meg 5meg
alter L1 4u
ac lin 1 5meg 5meg
alter K1 0.8
ac lin 1 5meg 5meg
.endc
.end
",
    )
    .unwrap();
    let report = script.run(ControlOptions::default()).unwrap();
    assert_eq!(report.ac_results.len(), 3);
    for (run_idx, (l1, k)) in [(1e-6, 0.5), (4e-6, 0.5), (4e-6, 0.8)]
        .into_iter()
        .enumerate()
    {
        let vc = report.ac_results[run_idx][0]
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("c"))
            .unwrap()
            .1
            .into_base();
        let want = closed_form_ac(50.0, 50.0, l1, 1e-6, k, 5e6).1;
        assert!(
            (vc - want).norm() < 1e-12,
            "control run {run_idx} (L1={l1}, k={k}): {vc} vs {want}"
        );
    }
}

#[test]
fn subcircuit_scoped_k_cards_work_across_multiple_and_nested_instances() {
    let deck_src = "\
* subcircuit scoped transformers
.subckt xfmr p1 p2 s1 s2 lpri=1u lsec=1u k=0.5
L1 p1 p2 {lpri}
L2 s1 s2 {lsec}
K1 L1 L2 {k}
.ends
V1 a 0 AC 1
R1 a b 50
X1 b 0 c 0 xfmr lpri=1u lsec=1u k=0.5
R2 c 0 50
V2 d 0 AC 1
R3 d e 50
X2 e 0 f 0 xfmr lpri=1u lsec=4u k=-0.7
R4 f 0 100
.ac lin 1 5meg 5meg
.end
";
    let deck = parse_nonlinear(deck_src).unwrap();
    let ac = deck.ac_sweep(NewtonOptions::default()).unwrap();
    let vc = ac[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("c"))
        .unwrap()
        .1
        .into_base();
    let vf = ac[0]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("f"))
        .unwrap()
        .1
        .into_base();
    let want_c = closed_form_ac(50.0, 50.0, 1e-6, 1e-6, 0.5, 5e6).1;
    let want_f = closed_form_ac(50.0, 100.0, 1e-6, 4e-6, -0.7, 5e6).1;
    assert!((vc - want_c).norm() < 1e-12, "X1 V(c)={vc} vs {want_c}");
    assert!((vf - want_f).norm() < 1e-12, "X2 V(f)={vf} vs {want_f}");

    // Out-of-scope target inside a subcircuit must fail closed.
    let escaped = "\
* subcircuit K cannot reach top-level L1
.subckt bad s1 s2
L2 s1 s2 1u
K1 L1 L2 0.5
.ends
V1 a 0 1
R0 a a1 50
L1 a1 0 1u
X1 b 0 bad
R1 b 0 50
.end
";
    let err = parse_nonlinear(escaped).err().expect("must fail");
    assert!(
        err.message.contains("unknown inductor"),
        "unexpected error: {err}"
    );
}

#[test]
fn negative_validation_rejects_non_spd_self_duplicate_missing_and_non_inductor() {
    // 1. |k| >= 1 (including boundary 1.0, -1.0, and numerically singular 1 - 1e-16)
    for bad_k in ["1", "-1", "1.05", "-1.2", "0.9999999999999999"] {
        let deck = format!(
            "\
* bad k
V1 a 0 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
K1 L1 L2 {bad_k}
R2 c 0 50
.end
"
        );
        let err = parse_nonlinear(&deck)
            .err()
            .unwrap_or_else(|| panic!("k={bad_k} must be rejected"));
        assert!(
            err.message.contains("coupling") || err.message.contains("positive definite"),
            "k={bad_k}: {err}"
        );
    }

    // 2. 3-inductor triangle with pairwise |k| < 1 (0.8, 0.8, -0.8) yet matrix is NOT positive definite!
    let triangle_non_pd = "\
* 3-inductor non-PD triangle
V1 a 0 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
L3 d 0 1u
K12 L1 L2 0.8
K23 L2 L3 0.8
K13 L1 L3 -0.8
R2 c 0 50
R3 d 0 50
.end
";
    let err = parse_nonlinear(triangle_non_pd)
        .err()
        .expect("non-PD triangle must be rejected");
    assert!(
        err.message.contains("positive definite"),
        "unexpected error: {err}"
    );
    assert_eq!(err.line, 9, "error should point to offending K13 card line");

    // Same 3-inductor non-PD check via programmatic `NonlinearCircuit::couple_inductors` API!
    let base = parse(
        "\
* programmatic triangle
V1 a 0 1
R1 a b 50
L1 b 0 1u
L2 c 0 1u
L3 d 0 1u
R2 c 0 50
R3 d 0 50
",
    )
    .unwrap();
    let mut nl = NonlinearCircuit::new(base);
    nl.couple_inductors("K12", "L1", "L2", Dimensionless::from_base(0.8))
        .unwrap();
    nl.couple_inductors("K23", "L2", "L3", Dimensionless::from_base(0.8))
        .unwrap();
    nl.couple_inductors("K13", "L1", "L3", Dimensionless::from_base(-0.8))
        .unwrap();
    // Every analysis entry point must refuse the non-PD coupling matrix.
    let op_err = nl.operating_point(NewtonOptions::default()).unwrap_err();
    assert!(
        op_err.to_string().contains("positive definite"),
        "programmatic OP non-PD error: {op_err}"
    );
    let ac_err = nl.small_signal(NewtonOptions::default()).err().unwrap();
    assert!(
        ac_err.to_string().contains("positive definite"),
        "programmatic AC non-PD error: {ac_err}"
    );
    let tran_err = nl
        .transient_within(
            tran_spec(1e-9, 10e-9),
            NewtonOptions::default(),
            TransientAccuracy::LINEAR,
        )
        .unwrap_err();
    assert!(
        tran_err.to_string().contains("positive definite"),
        "programmatic tran non-PD error: {tran_err}"
    );

    // 3. Self-coupling (same case and mixed case)
    for card in ["K1 L1 L1 0.5", "K1 L1 l1 0.5"] {
        let deck = format!("* self\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\n{card}\n.end\n");
        let err = parse_nonlinear(&deck)
            .err()
            .expect("self-coupling must fail");
        assert!(err.message.contains("itself"), "{card}: {err}");
    }

    // 4. Missing inductor target
    let missing = "* missing\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\nK1 L1 L9 0.5\n.end\n";
    let err = parse_nonlinear(missing)
        .err()
        .expect("missing target must fail");
    assert!(err.message.contains("unknown inductor"), "{err}");

    // 5. Non-inductor target (resistor or voltage source)
    for card in ["K1 L1 R1 0.5", "K1 V1 L1 0.5"] {
        let deck = format!("* non-L\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\n{card}\n.end\n");
        let err = parse_nonlinear(&deck)
            .err()
            .expect("non-inductor target must fail");
        assert!(err.message.contains("not an inductor"), "{card}: {err}");
    }

    // 6. Duplicate K pair (same order and reversed order)
    for pair in ["K2 L1 L2 0.3", "K2 L2 L1 0.3", "K2 l2 l1 0.3"] {
        let deck = format!(
            "* dup pair\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 1u\nR2 c 0 50\nK1 L1 L2 0.5\n{pair}\n.end\n"
        );
        let err = parse_nonlinear(&deck)
            .err()
            .expect("duplicate pair must fail");
        assert!(err.message.contains("duplicate coupling"), "{pair}: {err}");
    }

    // 7. Malformed / wrong-unit / non-finite K cards
    for bad in [
        "K1 L1 L2",
        "K1 L1 L2 0.5 0.1",
        "K1 L1 L2 0.5V",
        "K1 L1 L2 nan",
    ] {
        let deck = format!(
            "* bad syntax\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 1u\nR2 c 0 50\n{bad}\n.end\n"
        );
        assert!(parse_nonlinear(&deck).is_err(), "{bad} must fail");
    }

    // 8. Linear `parse()` refuses K card clearly.
    let lin_err =
        parse("* linear\nV1 a 0 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 1u\nK1 L1 L2 0.5\nR2 c 0 50")
            .unwrap_err();
    assert!(
        lin_err.message.contains("parse_nonlinear"),
        "linear parse error: {lin_err}"
    );

    // 9. Programmatic non-finite k rejected.
    let base2 = parse("V1 a 0 1\nR1 a b 50\nL1 b 0 1u\nL2 c 0 1u\nR2 c 0 50").unwrap();
    let mut nl2 = NonlinearCircuit::new(base2);
    assert!(
        nl2.couple_inductors("K1", "L1", "L2", Dimensionless::from_base(f64::NAN))
            .is_err()
    );
    assert!(
        nl2.couple_inductors("K1", "L1", "L2", Dimensionless::from_base(f64::INFINITY))
            .is_err()
    );
    let j = JunctionDiode::new(
        ElectricCurrent::from_base(1e-12),
        Dimensionless::from_base(1.0),
        ThermodynamicTemperature::from_base(300.15),
    )
    .unwrap();
    let diode = DiodeModel::new(j);
    nl2.couple_inductors("K1", "L1", "L2", Dimensionless::from_base(0.5))
        .unwrap();
    nl2.diode("D1", ["c", "0"], &diode).unwrap();
    assert!(nl2.operating_point(NewtonOptions::default()).is_ok());
}
