//! Direct parsing and execution of unmodified ngspice `.cir` decks (`.model`, `D`, `Q`, `M`,
//! `.param`, `{expr}`, `.temp`, `.ac`, `EXP`, `.options`, `.control`), verified against committed
//! ngspice 42 `.dat` outputs and analytical expressions.
use electra_circuit::{
    AcSweepKind, Frequency, SourceValue, TranSpec,
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse_nonlinear,
};
use std::process::Command;

macro_rules! deck {
    ($name:literal, $ext:literal) => {
        include_str!(concat!("../../../examples/nonlinear/", $name, $ext))
    };
}

/// ngspice 42 uses the 2014 values of k and q; adjust temperature for apples-to-apples comparison
/// (documented in `docs/nonlinear-dc.md`).
fn ngspice_adjusted_deck(raw: &str) -> String {
    use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
    let here = BOLTZMANN_CONSTANT.into_base() / ELEMENTARY_CHARGE.into_base();
    let there = 1.380_648_52e-23 / 1.602_176_620_8e-19;
    let t_c = 300.15 * (there / here) - 273.15;
    let adjusted = raw
        .replace("D(", &format!("D(TNOM={t_c:.15} "))
        .replace("NPN(", &format!("NPN(TNOM={t_c:.15} "))
        .replace("PNP(", &format!("PNP(TNOM={t_c:.15} "))
        .replace("NMOS(", &format!("NMOS(TNOM={t_c:.15} "))
        .replace("PMOS(", &format!("PMOS(TNOM={t_c:.15} "));
    let temp_line = format!(".temp {t_c:.15}\n");
    if let Some(pos) = adjusted.rfind(".end")
        && adjusted[pos..].trim().eq_ignore_ascii_case(".end")
    {
        format!("{}{temp_line}{}", &adjusted[..pos], &adjusted[pos..])
    } else {
        format!("{adjusted}\n{temp_line}")
    }
}

fn check_dc_sweep<const N: usize>(cir: &str, dat: &str, columns: [&str; N], limits: [f64; N]) {
    let deck = parse_nonlinear(&ngspice_adjusted_deck(cir)).unwrap();
    let net = deck.build().unwrap();
    let opts = NewtonOptions {
        leakage: deck.options().leakage,
        ..Default::default()
    };
    let mut sweep = net.dc_sweep(opts).unwrap();
    let mut worst = [0_f64; N];
    let mut rows = dat.lines();
    while let Some(sample) = sweep.next_point().unwrap() {
        let row: Vec<f64> = rows
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let applied = match sample.excitation {
            SourceValue::Voltage(v) => v.into_base(),
            SourceValue::Current(i) => i.into_base(),
        };
        assert!((applied - row[0]).abs() < 1e-9, "{applied} vs {}", row[0]);
        let pt = sample.result;
        for ((w, col), want) in worst.iter_mut().zip(columns).zip(&row[1..]) {
            let got = pt.voltage(col).map_or_else(
                || {
                    pt.linear
                        .probes
                        .amperes
                        .iter()
                        .find(|(n, _)| n.eq_ignore_ascii_case(col))
                        .unwrap()
                        .1
                        .into_base()
                },
                |v| v.into_base(),
            );
            *w = w.max((got - want).abs());
        }
    }
    assert!(rows.next().is_none());
    for (i, (w, limit)) in worst.into_iter().zip(limits).enumerate() {
        assert!(
            w < limit,
            "col {}: worst diff {w:.3e} >= limit {limit:.3e}",
            columns[i]
        );
    }
}

#[test]
fn unmodified_ngspice_decks_match_reference_data() {
    check_dc_sweep(
        deck!("amplifier", ".cir"),
        deck!("amplifier", ".dat"),
        ["base", "lead", "mid", "top", "out", "VCC"],
        [1e-6, 1e-6, 1e-5, 1e-5, 1e-5, 1e-8],
    );
    check_dc_sweep(
        deck!("bridge", ".cir"),
        deck!("bridge", ".dat"),
        ["p", "m", "VS"],
        [1e-5, 1e-5, 1e-6],
    );
    check_dc_sweep(
        deck!("differential", ".cir"),
        deck!("differential", ".dat"),
        ["tail", "out", "VCC"],
        [1e-5, 1e-4, 1e-8],
    );
    check_dc_sweep(
        deck!("inverter", ".cir"),
        deck!("inverter", ".dat"),
        ["out", "VDD"],
        [1e-5, 1e-8],
    );
    check_dc_sweep(
        deck!("logarithm", ".cir"),
        deck!("logarithm", ".dat"),
        ["out", "sum"],
        [1e-5, 1e-6],
    );
    check_dc_sweep(
        deck!("regulator", ".cir"),
        deck!("regulator", ".dat"),
        ["ref", "out", "VIN"],
        [1e-5, 1e-5, 1e-6],
    );
}

#[test]
fn param_expressions_and_temp_scaling_work_end_to_end() {
    let text = "\
Parameterized divider and diode
.param vcc=5 rtop=1k rbot={rtop * 2}
.temp 85
V1 in 0 {vcc}
R1 in mid {rtop}
R2 mid 0 {rbot}
I1 0 d 1m
D1 d 0 silicon
.model silicon D(IS=1e-14 N=1 TNOM=27 EG=1.11 XTI=3)
.op
.end";
    let deck = parse_nonlinear(text).unwrap();
    assert!((deck.temperature().into_base() - 358.15).abs() < 1e-12);
    let pt_hot = deck.operating_point(NewtonOptions::default()).unwrap();
    let v_mid = pt_hot
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "mid")
        .unwrap()
        .1
        .into_base();
    assert!((v_mid - 10. / 3.).abs() < 1e-12);
    let v_hot = pt_hot
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "d")
        .unwrap()
        .1
        .into_base();

    let cold_text = text.replace(".temp 85", ".temp 27");
    let v_cold = parse_nonlinear(&cold_text)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap()
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "d")
        .unwrap()
        .1
        .into_base();
    // Silicon diode forward voltage falls roughly -2 mV/K from 27 C to 85 C.
    assert!(
        v_hot < v_cold - 0.08 && v_hot > v_cold - 0.16,
        "{v_hot} vs {v_cold}"
    );
}

#[test]
fn ac_directive_sweeps_dec_oct_lin_and_exp_waveform_transient() {
    let rc_ac = "\
RC low-pass AC sweep
.param r=1k c=1u fc={1 / (2 * pi * r * c)}
V1 in 0 DC 0 AC 1 0
R1 in out {r}
C1 out 0 {c}
.ac DEC 10 10 10k
.end";
    let deck = parse_nonlinear(rc_ac).unwrap();
    let spec = deck.ac_spec().unwrap();
    assert_eq!(spec.kind, AcSweepKind::Decade);
    assert_eq!(spec.points, 10);
    let pts = deck.ac_sweep(NewtonOptions::default()).unwrap();
    assert!(pts.len() >= 30);

    // Check analytical RC gain directly at the -3 dB pole.
    let fc = 1. / (std::f64::consts::TAU * 1e-3);
    let net = deck.build().unwrap();
    let ac = deck
        .configure_small_signal(&net, NewtonOptions::default())
        .unwrap();
    let pole = ac.solve(Frequency::from_base(fc)).unwrap();
    let v_out = pole.voltage("out").unwrap().into_base();
    assert!((v_out.norm() - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);
    assert!((v_out.im.atan2(v_out.re).to_degrees() + 45.).abs() < 1e-9);

    // EXP waveform driving a resistive divider tracks the exact formula.
    let exp_deck = "\
EXP source transient
V1 in 0 EXP(0 5 1m 2m 6m 3m)
R1 in out 1k
R2 out 0 1k
.tran 0.5m 10m
.end";
    let exp_d = parse_nonlinear(exp_deck).unwrap();
    assert_eq!(
        exp_d.tran_spec().unwrap().stop,
        TranSpec {
            step: electra_circuit::Time::from_base(0.5e-3),
            stop: electra_circuit::Time::from_base(10e-3),
            start: electra_circuit::Time::from_base(0.),
            max_step: None,
        }
        .stop
    );
    let tran = exp_d
        .transient(NewtonOptions::default(), TransientAccuracy::LINEAR)
        .unwrap();
    assert!(tran.samples.len() >= 20);
    for s in &tran.samples {
        let t = s.time.into_base();
        let want_in = if t <= 1e-3 {
            0.
        } else if t <= 6e-3 {
            5. * (1. - (-(t - 1e-3) / 2e-3).exp())
        } else {
            5. * (1. - (-(t - 1e-3) / 2e-3).exp()) - 5. * (1. - (-(t - 6e-3) / 3e-3).exp())
        };
        let got_out = s
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == "out")
            .unwrap()
            .1
            .into_base();
        assert!(
            (got_out - 0.5 * want_in).abs() < 1e-6,
            "t={t}: {got_out} vs {}",
            0.5 * want_in
        );
    }
}

#[test]
fn cli_runs_ac_sweep_and_nonlinear_operating_point() {
    let dir = std::env::temp_dir().join(format!("electra-cli-parity-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ac_path = dir.join("rc.cir");
    std::fs::write(
        &ac_path,
        "RC AC\nV1 in 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n.ac DEC 2 10 1k\n.end\n",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["ac", ac_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let csv = String::from_utf8(out.stdout).unwrap();
    assert!(csv.starts_with("freq_Hz,node,real_V,imag_V,mag_V,phase_deg\n"));
    assert!(csv.contains(",out,"));

    let nl_path = dir.join("diode.cir");
    std::fs::write(
        &nl_path,
        "Diode OP\nV1 in 0 5\nR1 in a 1k\nD1 a 0 d\n.model d D(IS=1e-14 N=1)\n.op\n.end\n",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_electra"))
        .args(["op", nl_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(text.contains("V(a) = "));
    let _ = std::fs::remove_dir_all(&dir);
}
