//! KiCad Simulation Examples corpus run (feastorg/KiCad-Simulation-Examples, 58 circuits).
//!
//! Each check reproduces one circuit from the corpus and compares Electra's figure
//! against the hand-worked answer in that example's `expect.toml`, using the corpus's
//! own tolerance (`rtol` relative to the expected value). Verdict bands used in the
//! printed table: PASS within the corpus tolerance, MARGINAL within 3x it, FAIL beyond.
//! Run with `cargo test -p electra-circuit --test kicad_corpus -- --nocapture` to see
//! the full table. The routes are the ones of the original corpus run (Dec 21, 2026):
//! semiconductor examples through the programmatic point models in
//! `electra_circuit::semiconductor`, AC examples through `parse_ac` assembly with the
//! caller's own dense solve.

use electra_ac::{Complex64, Frequency, ThermodynamicTemperature};
use electra_circuit::semiconductor::{JunctionDiode, Npn};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, SourceValue, parse, parse_ac,
};
use std::collections::HashMap;

fn report(circuit: &str, figure: &str, got: f64, expect: f64, rtol: f64) -> f64 {
    let rel = if expect != 0. {
        (got - expect).abs() / expect.abs()
    } else {
        got.abs()
    };
    let verdict = if rel <= rtol {
        "PASS"
    } else if rel <= 3. * rtol {
        "MARGINAL"
    } else {
        "FAIL"
    };
    println!(
        "RESULT {circuit} {figure} electra={got:.6e} expect={expect:.6e} relerr={rel:.3e} rtol={rtol} {verdict}"
    );
    rel
}
// ---------------------------------------------------------------- DC decks

fn node_v(result: &electra_circuit::DcResult<'_>, name: &str) -> f64 {
    result
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .map(|(_, v)| v.into_base())
        .unwrap_or_else(|| panic!("node {name} not in result"))
}

fn branch_i(result: &electra_circuit::DcResult<'_>, name: &str) -> f64 {
    result
        .amperes
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .map(|(_, i)| i.into_base())
        .unwrap_or_else(|| panic!("element {name} not in result"))
}
#[test]
fn dc_operating_point_divider() {
    // simulation-dc-operating-point: 12 V across R1 = R2 = 100 ohm.
    let circuit = parse("V1 in 0 12\nR1 in out 100\nR2 out 0 100\n.op\n.end\n").unwrap();
    let result = circuit.operating_point(Default::default()).unwrap();
    assert!(
        report(
            "simulation-dc-operating-point",
            "v_out",
            node_v(&result, "out"),
            6.0,
            0.001
        ) <= 0.001
    );
    assert!(
        report(
            "simulation-dc-operating-point",
            "i_r2",
            branch_i(&result, "R2"),
            0.06,
            0.001
        ) <= 0.001
    );
}

#[test]
fn dc_sweep_divider() {
    // simulation-dc-sweep: same divider, V1 swept 0..12 in 1 V steps.
    let circuit = parse("V1 in 0 0\nR1 in out 100\nR2 out 0 100\n.dc V1 0 12 1\n.end\n").unwrap();
    let mut sweep = circuit.dc_sweep(Default::default()).unwrap();
    let (mut at12, mut at4) = (None, None);
    while let Some(sample) = sweep.next_point().unwrap() {
        let v = match sample.excitation {
            SourceValue::Voltage(q) => q.into_base(),
            other => panic!("unexpected excitation {other}"),
        };
        if (v - 12.).abs() < 1e-9 {
            at12 = Some(node_v(sample.result, "out"));
        }
        if (v - 4.).abs() < 1e-9 {
            at4 = Some(node_v(sample.result, "out"));
        }
    }
    assert!(report("simulation-dc-sweep", "v_out_12", at12.unwrap(), 6.0, 0.001) <= 0.001);
    assert!(report("simulation-dc-sweep", "v_out_4", at4.unwrap(), 2.0, 0.001) <= 0.001);
}

// ---------------------------------------------------------------- AC decks

/// Solve one AC deck at one frequency; returns node voltages by deck index order.
fn ac_solve(deck_text: &str, hz: f64) -> (Vec<String>, Vec<Complex64>) {
    let deck = parse_ac(deck_text).unwrap();
    let system = deck.assemble(Frequency::from_base(hz)).unwrap();
    let names = deck.nodes().to_vec();
    let boundary = deck.boundary();
    let free: Vec<usize> = (0..names.len())
        .filter(|&i| boundary[i].is_none())
        .collect();
    let pos: HashMap<usize, usize> = free.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let n = free.len();
    let mut a = vec![vec![Complex64::default(); n]; n];
    let mut b = vec![Complex64::default(); n];
    for (i, j, y) in system.coefficients() {
        if let (Some(&ri), Some(&cj)) = (pos.get(&i), pos.get(&j)) {
            a[ri][cj] += y.into_base();
        }
    }
    for (i, cur) in system.currents().enumerate() {
        if let Some(&ri) = pos.get(&i) {
            b[ri] += cur.into_base();
        }
    }
    // Gaussian elimination with partial pivoting (the caller's solve, per the
    // documented AC deck contract).
    for col in 0..n {
        let piv = (col..n)
            .max_by(|&r1, &r2| {
                a[r1][col]
                    .norm_sqr()
                    .partial_cmp(&a[r2][col].norm_sqr())
                    .unwrap()
            })
            .unwrap();
        assert!(a[piv][col].norm_sqr() > 0., "singular AC system");
        a.swap(col, piv);
        b.swap(col, piv);
        let prow = a[col].clone();
        let pb = b[col];
        for row in (col + 1)..n {
            let f = a[row][col] / prow[col];
            if f == Complex64::default() {
                continue;
            }
            for k in col..n {
                let v = f * prow[k];
                a[row][k] -= v;
            }
            b[row] -= f * pb;
        }
    }
    let mut x = vec![Complex64::default(); n];
    for col in (0..n).rev() {
        let mut s = b[col];
        for k in (col + 1)..n {
            s -= a[col][k] * x[k];
        }
        x[col] = s / a[col][col];
    }
    let mut volts = vec![Complex64::default(); names.len()];
    for (i, bv) in boundary.iter().enumerate() {
        if let Some(v) = bv {
            volts[i] = v.into_base();
        }
    }
    for (k, &i) in free.iter().enumerate() {
        volts[i] = x[k];
    }
    (names, volts)
}

fn ac_node(deck_text: &str, hz: f64, node: &str) -> Complex64 {
    let (names, volts) = ac_solve(deck_text, hz);
    let idx = names
        .iter()
        .position(|n| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("node {node} not in deck"));
    volts[idx]
}

fn db(x: Complex64) -> f64 {
    20. * x.norm().log10()
}

/// The `cross`-th frequency (in sweep order) where vdb(node) crosses `level`,
/// found by a log sweep plus bisection on Electra-assembled solves.
fn db_crossing(deck_text: &str, node: &str, level: f64, lo: f64, hi: f64, cross: usize) -> f64 {
    let steps = 4000;
    let mut prev = db(ac_node(deck_text, lo, node)) - level;
    let mut found = 0;
    for s in 1..=steps {
        let f = lo * (hi / lo).powf(f64::from(s) / f64::from(steps));
        let cur = db(ac_node(deck_text, f, node)) - level;
        if prev == 0. || cur == 0. || (prev < 0.) != (cur < 0.) {
            found += 1;
            if found == cross {
                let (mut a, mut b) = (lo * (hi / lo).powf(f64::from(s - 1) / f64::from(steps)), f);
                let mut fa = db(ac_node(deck_text, a, node)) - level;
                for _ in 0..80 {
                    let m = (a * b).sqrt();
                    let fm = db(ac_node(deck_text, m, node)) - level;
                    if (fa < 0.) == (fm < 0.) {
                        a = m;
                        fa = fm;
                    } else {
                        b = m;
                    }
                }
                return (a * b).sqrt();
            }
        }
        prev = cur;
    }
    panic!("crossing {cross} of {level} dB not found in [{lo}, {hi}]");
}

#[test]
fn ac_rc_lowpass() {
    // rc-lowpass: R1 = 10 ohm, C1 = 1 uF, 1 V AC source.
    let deck = "V1 in 0 AC 1\nR1 in out 10\nC1 out 0 1u\n.end\n";
    let fc = db_crossing(deck, "out", -3., 1., 100e3, 1);
    assert!(report("rc-lowpass", "fc", fc, 15.92e3, 0.02) <= 0.02);
}

#[test]
fn ac_rc_highpass() {
    // rc-highpass: C1 = 100 uF, R1 = 100 ohm.
    let deck = "V1 in 0 AC 1\nC1 in out 100u\nR1 out 0 100\n.end\n";
    let fc = db_crossing(deck, "out", -3., 0.1, 100e3, 1);
    assert!(report("rc-highpass", "fc", fc, 15.92, 0.02) <= 0.02);
    let g = ac_node(deck, 1e3, "out").norm();
    assert!(report("rc-highpass", "gain_1k", g, 1.0, 0.01) <= 0.01);
}

#[test]
fn ac_sweep_example() {
    // simulation-ac-sweep: R1 = 100 ohm, C1 = 10 uF.
    let deck = "V1 in 0 AC 1\nR1 in out 100\nC1 out 0 10u\n.end\n";
    let fc = db_crossing(deck, "out", -3., 1., 10e3, 1);
    assert!(report("simulation-ac-sweep", "fc", fc, 159.2, 0.02) <= 0.02);
    let g = ac_node(deck, 1.592e3, "out").norm();
    assert!(report("simulation-ac-sweep", "gain_10fc", g, 0.0995, 0.02) <= 0.02);
}

#[test]
fn ac_lc_series_resonance() {
    // lc-series-resonance: source -> L1 1 uH -> C1 1 uF -> R1 10 ohm -> gnd, out across R1.
    let deck = "V1 in 0 AC 1\nL1 in x 1u\nC1 x out 1u\nR1 out 0 10\n.end\n";
    let g0 = ac_node(deck, 159.155e3, "out").norm();
    assert!(report("lc-series-resonance", "gain_f0", g0, 1.0, 0.01) <= 0.01);
    // Branch current through R1 at f0, via the deck's own branch-current readout.
    let parsed = parse_ac(deck).unwrap();
    let (names, volts) = ac_solve(deck, 159.155e3);
    let typed: Vec<electra_ac::ElectricPotential<Complex64>> = volts
        .iter()
        .map(|z| electra_ac::ElectricPotential::from_base(*z))
        .collect();
    let mut i_r1 = None;
    parsed
        .branch_currents(Frequency::from_base(159.155e3), &typed, |_, ends, cur| {
            if names[ends[0]].eq_ignore_ascii_case("out") && ends[1] == 0 {
                i_r1 = Some(cur.into_base().norm());
            }
        })
        .unwrap();
    assert!(report("lc-series-resonance", "i_f0", i_r1.unwrap(), 0.1, 0.01) <= 0.01);
    let f_low = db_crossing(deck, "out", -3., 1., 10e6, 1);
    let f_high = db_crossing(deck, "out", -3., 1., 10e6, 2);
    assert!(report("lc-series-resonance", "f_low", f_low, 15.76e3, 0.03) <= 0.03);
    assert!(report("lc-series-resonance", "f_high", f_high, 1.607e6, 0.03) <= 0.03);
}

#[test]
fn ac_lc_parallel_resonance() {
    // lc-parallel-resonance: tank L1 || C1 in series with R1 to ground, out across R1.
    let deck = "V1 in 0 AC 1\nL1 in out 1u\nC1 in out 1u\nR1 out 0 10\n.end\n";
    let f_low = db_crossing(deck, "out", -3., 1., 1e6, 1);
    let f_high = db_crossing(deck, "out", -3., 1., 1e6, 2);
    assert!(report("lc-parallel-resonance", "f_low", f_low, 151.4e3, 0.02) <= 0.02);
    assert!(report("lc-parallel-resonance", "f_high", f_high, 167.3e3, 0.02) <= 0.02);
    let g = ac_node(deck, 1e3, "out").norm();
    assert!(report("lc-parallel-resonance", "gain_1k", g, 1.0, 0.01) <= 0.01);
}

#[test]
fn ac_rc_bandpass() {
    // rc-bandpass: C1 100 uF -> R1 100 to gnd (high-pass), then R2 10 -> C2 1 uF to gnd.
    let deck = "V1 in 0 AC 1\nC1 in n1 100u\nR1 n1 0 100\nR2 n1 out 10\nC2 out 0 1u\n.end\n";
    let f_low = db_crossing(deck, "out", -3., 0.1, 100e3, 1);
    let f_high = db_crossing(deck, "out", -3., 0.1, 100e3, 2);
    assert!(report("rc-bandpass", "f_low", f_low, 15.9, 0.03) <= 0.03);
    assert!(report("rc-bandpass", "f_high", f_high, 15.9e3, 0.03) <= 0.03);
    let g = ac_node(deck, 400., "out").norm();
    assert!(report("rc-bandpass", "gain_mid", g, 1.0, 0.02) <= 0.02);
}

const T_NOM: f64 = 300.15; // ngspice nominal temperature, 27 C

fn volts(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amps(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}

// ------------------------------------------------------- semiconductor models

fn ki_diode(is: f64, temp_k: f64) -> JunctionDiode {
    JunctionDiode::new(
        amps(is),
        Dimensionless::from_base(1.),
        ThermodynamicTemperature::from_base(temp_k),
    )
    .unwrap()
}

/// Solve a current for a diode voltage by bisection on Electra's point model.
fn diode_voltage_for_current(diode: &JunctionDiode, target: f64) -> f64 {
    let (mut lo, mut hi) = (-2., 2.);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if diode.at(volts(mid)).unwrap().current.into_base() < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn diode_characteristics() {
    // simulation-diode-characteristics: V1 -> R1 100 ohm -> D1 (KiCad default
    // model: Is = 1e-14 A, n = 1) -> gnd. Node /a is the source terminal of R1,
    // so V(/a) is the swept source voltage itself.
    let diode = ki_diode(1e-14, T_NOM);
    // Current at V1 = 2 V: solve I = (2 - Vd) / 100 with Electra's diode law.
    let (mut lo, mut hi) = (0., 0.02);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let vd = diode_voltage_for_current(&diode, mid);
        if vd + mid * 100. < 2. {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let i_at_2v = 0.5 * (lo + hi);
    assert!(
        report(
            "simulation-diode-characteristics",
            "i_at_2V",
            i_at_2v,
            0.0128,
            0.02
        ) <= 0.02
    );
    // Source voltage at which the diode carries 1 mA: Vd + 0.001 * 100.
    let va = diode_voltage_for_current(&diode, 1e-3) + 0.1;
    assert!(
        report(
            "simulation-diode-characteristics",
            "va_at_1mA",
            va,
            0.755,
            0.02
        ) <= 0.02
    );
}

#[test]
fn diode_temperature_sweep_gap() {
    // simulation-temperature-sweep: 1 mA forced through the same default diode.
    // Electra's JunctionDiode takes Is "at that temperature" and has no Is(T)
    // law, so a fixed Is misses both corpus figures at the corpus's 0.1%
    // tolerance. Feeding the SPICE Is(T) law (EG = 1.11 eV, XTI = 3, Is quoted
    // at 300.15 K) into the same Electra model reproduces both figures, which
    // isolates the gap to the missing temperature law.
    let naive25 = diode_voltage_for_current(&ki_diode(1e-14, 298.15), 1e-3);
    let naive85 = diode_voltage_for_current(&ki_diode(1e-14, 358.15), 1e-3);
    let r25 = report(
        "simulation-temperature-sweep",
        "vf_25_fixed_is",
        naive25,
        0.65866,
        0.001,
    );
    let r85 = report(
        "simulation-temperature-sweep",
        "vf_85_fixed_is",
        naive85,
        0.5509,
        0.001,
    );
    assert!(r25 > 0.001 && r85 > 0.001, "fixed-Is gap should be visible");

    let is_at = |t: f64| {
        1e-14 * (t / T_NOM).powi(3) * ((1.11 / 8.617_333_262e-5) * (1. / T_NOM - 1. / t)).exp()
    };
    let vf25 = diode_voltage_for_current(&ki_diode(is_at(298.15), 298.15), 1e-3);
    let vf85 = diode_voltage_for_current(&ki_diode(is_at(358.15), 358.15), 1e-3);
    assert!(
        report(
            "simulation-temperature-sweep",
            "vf_25_spice_is",
            vf25,
            0.65866,
            0.001
        ) <= 0.001
    );
    assert!(
        report(
            "simulation-temperature-sweep",
            "vf_85_spice_is",
            vf85,
            0.5509,
            0.001
        ) <= 0.001
    );
}

#[test]
fn npn_characteristics() {
    // simulation-npn-characteristics: KiCad default NPN (Gummel-Poon defaults
    // Is = 1e-16 A, BF = 100, BR = 1). The corpus figure is the top curve's
    // active-region level: Ic at Ib = 100 uA. Vce = 1 V is the end of the
    // corpus sweep (V1 = 2 V less 1 V across the 100 ohm collector resistor).
    let npn = Npn::new(
        amps(1e-16),
        Dimensionless::from_base(100.),
        Dimensionless::from_base(1.),
        ThermodynamicTemperature::from_base(T_NOM),
    )
    .unwrap();
    let vce = 1.;
    let (mut lo, mut hi) = (0., 1.2);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if npn
            .at(volts(mid), volts(mid - vce))
            .unwrap()
            .base
            .into_base()
            < 100e-6
        {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let vbe = 0.5 * (lo + hi);
    let ic = npn
        .at(volts(vbe), volts(vbe - vce))
        .unwrap()
        .collector
        .into_base();
    assert!(report("simulation-npn-characteristics", "ic_max", ic, 0.01, 0.01) <= 0.01);
}
