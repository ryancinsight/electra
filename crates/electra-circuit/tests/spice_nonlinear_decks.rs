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
            .find(|(n, _)| *n == "out")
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

/// Decks with a node and its voltage from ngspice 42.
const REFERENCES: [(&str, &str, f64); 33] = [
    (
        "t\n.subckt inv in out vdd params: wn=10u rl=10k\nM1 out in 0 0 mn W={wn} L=1u M=2\nRl vdd out {rl*2}\nRf mid out 1k\nRg mid 0 100k\n.model mn NMOS(VTO=1 KP=5e-5 RD=100)\n.ends\nVd d 0 5\nVi i 0 2\nX1 i a d inv\nX2 a b d inv wn=20u rl={2*3k}\n",
        "a",
        0.2811244402288,
    ),
    (
        "t\n.param k=2\n.subckt outer a b\n.subckt inner p q r=1k\nR1 p q {r*k}\nD1 q 0 dx\n.ends\nX1 a m inner r=500\nX2 m b inner\nQ1 b m 0 qx\n.model dx D(IS=1e-12 N=2)\n.ends\n.model qx NPN(IS=1e-15)\nV1 in 0 5\nX9 in out outer\nRo out 0 10k\n",
        "out",
        0.01917408565346,
    ),
    (
        "t\n.model dm D(IS=1e-9)\n.subckt s a\nD1 a 0 dm\n.model dm D(IS=1e-15)\n.ends\nV1 in 0 5\nR1 in x 1k\nX1 x s\nR2 in y 1k\nD1 y 0 dm\n",
        "x",
        0.7520895684191,
    ),
    (
        "t\n.subckt s a b\nV1 a m 0\nR1 m 0 1k\nF1 b 0 V1 2\nE1 z 0 a 0 3\nR3 z b 1k\nR4 b 0 1k\n.ends\nVin in 0 5\nX1 in out s\nRo out 0 10k\n",
        "out",
        2.380952380952,
    ),
    (
        "t\nV1 in gnd 9\nR1 in out 1k\nR2 out GND 2k\nR3 out 0 1meg\n",
        "out",
        5.99600266489,
    ),
    (
        "t\nV1 in 0 5\nR1 in out 1k\nD1 out gnd dm\n.model dm D(IS=2e-14)\n",
        "out",
        0.6750694734674,
    ),
    (
        "t\nV1 in 0 1.3\nR1 in 0 1k\nB1 out 0 V=2*V(in)^2+sin(V(in))\nR2 out 0 1k\nB2 0 o2 I=1m*tanh(V(in,out))\nR3 o2 0 1k\nB3 o3 0 V=exp(-V(in))+sqrt(V(in))+log(V(in))+abs(-V(in))\nR4 o3 0 1k\n",
        "o3",
        2.975071482601,
    ),
    (
        "t\nV1 in 0 2\nR1 in 0 1k\nB1 out 0 V=log(V(in))+ln(V(in))+log10(V(in))\nR2 out 0 1k\n",
        "out",
        1.687324356784,
    ),
    (
        "t\n.param g=3m\nV1 in 0 2\nR1 in 0 1k\nB1 0 out I={g}*V(in)\nR2 out 0 1k\n",
        "out",
        6.0,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm\n.model dm D (IS = 2e-14 N = 1.2)\n",
        "d",
        0.8091023183548,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n.model mn NMOS(VTO=1 UO=600 TOX=20n)\n",
        "x",
        2.928113717248,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n.model mn NMOS(VTO=1 KP=5e-5 RD=5k RS=500)\n",
        "x",
        4.390189223049,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n.model mn NMOS(VTO=1 KP=5e-5 LD=0.2u)\n",
        "x",
        3.33333332999,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u NRD=50 NRS=20\n.model mn NMOS(VTO=1 KP=5e-5 RSH=30)\n",
        "x",
        4.35133164888,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u M=3\n.model mn NMOS(VTO=1 KP=5e-5 RD=1k RS=100 GAMMA=.4)\n",
        "x",
        2.432991597127,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n.model mn NMOS(VTO=1 KP=5e-5 GAMMA=.4)\n.temp 110\n",
        "x",
        4.208197279061,
    ),
    (
        "t\nV1 b 0 5\nR1 b x 1k\nM1 0 0 0 x mn W=10u L=1u AD=100p\n.model mn NMOS(VTO=1 JS=1e-4)\n",
        "x",
        0.6750664715364,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n.model mn NMOS(KP=5e-5 TOX=20n NSUB=1e16 VTO=.9 GAMMA=.3 PHI=.7)\n",
        "x",
        3.897499996093,
    ),
    (
        "t\nVd d 0 5\nVg g 0 3\nVb b 0 -2\nRd d x 1k\nM1 x g 0 b mn W=10u L=1u\n.model mn NMOS(VTO=1 KP=5e-5 GAMMA=.5 PHI=.7 LAMBDA=.02)\n",
        "x",
        4.307686058813,
    ),
    (
        "t\nVd d 0 5\nVg g 0 2\nRd x 0 10k\nM1 x g d d mp W=10u L=1u\n.model mp PMOS(VTO=-1 KP=2e-5 GAMMA=.5 LAMBDA=.02)\n",
        "x",
        3.659969946171,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm m=3\n.model dm D(IS=2e-14 RS=20)\n",
        "d",
        0.6754816185588,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm area=3\n.model dm D(IS=2e-14 RS=20)\n",
        "d",
        0.6754816185588,
    ),
    (
        "t\nV1 in 0 -10\nR1 in d 1k\nD1 d 0 dm area=4\n.model dm D(IS=2e-14 RS=20 BV=5.1 IBV=5m)\n",
        "d",
        -5.12421186098,
    ),
    (
        "t\nV1 in 0 -40\nR1 in d 1k\nD1 d 0 dm m=4\n.model dm D(IS=2e-14 RS=20 BV=5.1 IBV=5m)\n",
        "d",
        -5.28830590896,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm\n.model dm D(IS=2e-14 N=1.5)\n.options temp=85\n",
        "d",
        0.9741040861404,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm\n.model dm D(IS=2e-14 N=1.5)\n.options tnom=50\n",
        "d",
        1.093385494763,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm dtemp=30\n.model dm D(IS=2e-14)\n.temp 40\n",
        "d",
        0.6013793014143,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm temp=85\n.model dm D(IS=2e-14)\n",
        "d",
        0.5753667729507,
    ),
    (
        "t\nVc c 0 5\nVb b 0 .75\nRb b x 1k\nRc c y 1k\nQ1 y x 0 qn\n.model qn NPN(IS=1e-15 BF=120 VAF=0 IKF=0)\n",
        "y",
        2.965442635963,
    ),
    (
        "t\nVc c 0 5\nVb b 0 .75\nRb b x 1k\nRc c y 1k\nQ1 y x 0 0 qn 3\n.model qn NPN(IS=1e-15 BF=120)\n",
        "y",
        1.360578795058,
    ),
    (
        "t\nVc c 0 5\nVb b 0 .75\nRb b x 1k\nRc c y 1k\nQ1 y x 0 qn area=2 m=3\n.model qn NPN(IS=1e-15 BF=120 IKF=10m RE=5 RB=100 RC=10)\n",
        "y",
        0.7297315012251,
    ),
    (
        "t\nVc c 0 -5\nVb b 0 -.75\nRb b x 1k\nRc c y 1k\nQ1 y x 0 qn 2\n.model qn PNP(IS=1e-15 BF=120 VAF=50)\n.temp -40\n",
        "y",
        -4.92902901134,
    ),
    (
        "t\nV1 in 0 5\nR1 in d 1k\nD1 d 0 dm\n.model dm D(IS=2e-14)\n.control\noption temp=85\nop\nprint all\n.endc\n",
        "d",
        0.5753668,
    ),
];

fn volts(text: &str, node: &str) -> f64 {
    let deck = parse_nonlinear(text).unwrap_or_else(|e| panic!("{text}: {e}"));
    let point = deck.operating_point(deck.options()).unwrap();
    let found = point.volts.iter().find(|(name, _)| name.as_ref() == node);
    found.unwrap().1.into_base()
}

#[test]
fn model_and_instance_parameters_match_ngspice() {
    for (text, node, want) in REFERENCES {
        let got = volts(text, node);
        // The default tolerances of ngspice allow a relative error of 1e-3.
        assert!(
            (got - want).abs() < 1e-4 * want.abs().max(1.),
            "{text}: {got} vs {want}"
        );
    }
    // Four parts in parallel leave v = 5 - 4v + v² in the linear region.
    let four = "t\nVd d 0 5\nVg g 0 3\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u M=4\n\
                .model mn NMOS(VTO=1 KP=5e-5)";
    assert!((volts(four, "x") - 0.5 * (5. - 5_f64.sqrt())).abs() < 1e-7);
}

/// A statement without a counterpart in the models must not be left out in silence.
#[test]
fn unsupported_statements_are_refused_with_their_line() {
    let deck = |instance: &str, model: &str, more: &str| {
        format!(
            "Refusals\n\nVd d 0 5\nRd d x 1k\n{instance}\n.model part {model}\n{more}\n.op\n.end"
        )
    };
    let diode = |model: &str| deck("D1 x 0 part", model, "");
    let mos = |tail: &str, model: &str| deck(&format!("M1 x d 0 0 part {tail}"), model, "");
    let cases = [
        (diode("D(IS=1e-14 IKF=0.1)"), 5, "'ikf'"),
        (diode("D(IS=1e-14 ISR=1n)"), 5, "'isr'"),
        (diode("D(IS=1e-14 TRS1=1m)"), 5, "'trs1'"),
        (diode("D(IS=1e-14 IS=2e-14)"), 6, "duplicate"),
        (diode("D(IS=1e-14 N)"), 6, "'N'"),
        (diode("NPN(IS=1e-14)"), 5, "another kind"),
        (diode("NJF(BETA=1m)"), 6, "'NJF'"),
        (mos("W=1u L=1u", "NMOS(LEVEL=3)"), 5, "LEVEL=3"),
        (mos("W=1u L=1u", "NMOS(TOX=20n NSUB=1e16)"), 5, "NSUB"),
        (mos("W=1u L=1u", "NMOS(LD=1u)"), 5, "effective L"),
        (mos("W=1u X=2", "NMOS(VTO=1)"), 5, "'x'"),
        (mos("off fast", "NMOS(VTO=1)"), 5, "'fast'"),
        (
            deck("D1 x 0 part", "D", ".model part D(IS=1p)"),
            7,
            "duplicate",
        ),
        (deck("D1 x 0 part", "D", ".options scale=1u"), 7, "'scale'"),
        (deck("D1 x 0 part", "D", ".temp 20\n.temp 30"), 8, "twice"),
        (
            deck("D1 x 0 part", "D", ".dc Vd 0 1 1\n.dc Vd 0 2 1"),
            8,
            "one analysis",
        ),
        (
            deck("D1 x 0 part", "D", ".control\nalter Vd 2\nop\n.endc"),
            8,
            "'alter'",
        ),
        (
            deck("D1 x 0 part", "D", ".control\nset temp=50\n.endc"),
            8,
            "temperature",
        ),
        ("t\nV1 a 0 1\n.control\nop".into(), 3, "unterminated"),
        (deck("D1 x 0 part", "D", "R9 x 0 1k temp=50"), 7, "R9"),
        (deck("D1 x 0 part", "D", "V9 y 0 {2^3^2}"), 7, "parentheses"),
    ];
    for (text, line, word) in cases {
        let Err(error) = parse_nonlinear(&text) else {
            panic!("accepted: {text}");
        };
        assert!(
            error.message.contains(word) && error.line == line,
            "{error}: {text}"
        );
    }
}

/// A charge outside the model spoils an analysis in time or frequency, but no DC result.
#[test]
fn a_missing_charge_only_allows_dc() {
    let text = "t\nVd d 0 5\nVg g 0 3 AC 1\nRd d x 1k\nM1 x g 0 0 mn W=10u L=1u\n\
                .model mn NMOS(VTO=1 KP=5e-5 CGDO=1n)\n.ac dec 1 1k 1k\n.tran 1u 5u";
    let deck = parse_nonlinear(text).unwrap();
    assert!(volts(text, "x") > 0.);
    let options = NewtonOptions::default();
    let ac = deck.ac_sweep(options).err().unwrap().to_string();
    let tran = deck.transient(options, TransientAccuracy::LINEAR);
    assert!(ac.contains("'cgdo'"), "{ac}");
    assert!(tran.err().unwrap().to_string().contains("'cgdo'"));
    // Without an excitation every answer would be zero.
    let silent = parse_nonlinear("t\nV1 a 0 1\nR1 a 0 1\n.ac dec 1 1 10").unwrap();
    let error = silent.ac_sweep(options).err().unwrap().to_string();
    assert!(error.contains("AC part"), "{error}");
}

#[test]
fn junction_capacitances_follow_the_temperature() {
    let text = "t\nV1 in 0 DC -2 AC 1\nR1 in out 10k\nD1 out 0 dm area=2\n\
                .model dm D(IS=2e-14 CJO=50p VJ=.8 M=.4 TT=5n)\n.temp 100\n.ac lin 1 100k 100k";
    let deck = parse_nonlinear(text).unwrap();
    let points = deck.ac_sweep(deck.options()).unwrap();
    let out = points[0]
        .volts
        .iter()
        .find(|(name, _)| name.as_ref() == "out");
    let out = out.unwrap().1.into_base();
    // ngspice 42
    let want = electra_ac::Complex64::new(0.8685519749861, -0.3378896758168);
    assert!((out - want).norm() < 1e-7, "{out:?}");
}

#[test]
fn sweeps_have_the_points_of_ngspice() {
    let frequencies = |sweep: &str| -> Vec<f64> {
        let text = format!("t\nV1 a 0 AC 1\nR1 a 0 1\n.ac {sweep}");
        let spec = parse_nonlinear(&text).unwrap().ac_spec().unwrap();
        spec.frequencies()
            .into_iter()
            .map(Frequency::into_base)
            .collect()
    };
    for (sweep, count, second, last) in [
        ("dec 3 1k 70k", 6, 2.338_943e3, 7e4),
        ("dec 10 1k 999.99k", 30, 1.268_960_566e3, 9.9999e5),
        ("dec 10 10 10k", 31, 12.589_254, 1e4),
        ("oct 2 1k 7k", 6, 1.414_213_562e3, 5.656_854_249e3),
        ("lin 5 1k 9k", 5, 3e3, 9e3),
    ] {
        let found = frequencies(sweep);
        assert_eq!(found.len(), count, "{sweep}");
        assert!(
            (found[1] / second - 1.).abs() < 1e-6,
            "{sweep}: {}",
            found[1]
        );
        assert!((found[count - 1] / last - 1.).abs() < 1e-9, "{sweep}");
    }
    // A sweep is never cut short.
    assert!(parse_nonlinear("t\nV1 a 0 AC 1\nR1 a 0 1\n.ac dec 1meg 1 1g").is_err());
}

#[test]
fn only_decks_beyond_the_linear_reader_leave_it() {
    use electra_circuit::looks_nonlinear;
    let deck = |cards: &str| format!("t\nV1 in 0 {{supply}}\nR1 in 0 1k\n{cards}\n.op\n.end");
    assert!(!looks_nonlinear(&deck(".param supply=9V")));
    assert!(!looks_nonlinear(&deck(".param supply=-1.5e-3V")));
    for cards in [
        ".param supply=9",
        ".param supply = 9V",
        ".param supply={3*3}",
        ".param supply=2*4.5",
        ".param supply=9V\nR2 in 0 {2*3}",
        ".param supply=9V\nD1 0 in d\n.model d D",
    ] {
        let text = deck(cards);
        assert!(looks_nonlinear(&text), "{cards}");
        let volts = volts(&text, "in");
        assert!((volts - 9.).abs() < 1e-12, "{cards}: {volts}");
    }
}

/// Subcircuits take the rules of the deck: nothing in them is left out in silence, and an
/// error names the line of its card.
#[test]
fn subcircuits_refuse_what_the_deck_refuses() {
    let deck = |body: &str, call: &str| {
        format!("Scopes\n.subckt s a b r=1k\n{body}\n.ends\nV1 in 0 1\n{call}\nR9 out 0 1k")
    };
    for (body, call, line, word) in [
        ("R1 a b {q}", "X1 in out s", 3, "'q'"),
        (
            "D1 a b part\n.model part D(IKF=1)",
            "X1 in out s",
            3,
            "'ikf'",
        ),
        ("R1 a b {r} temp=50", "X1 in out s", 3, "R_X1_1"),
        (".temp 50", "X1 in out s", 3, "'.temp'"),
        ("R1 a b {r}", "X1 in out s q=2", 6, "'q'"),
        ("R1 a b {r}", "X1 in s", 6, "2 ports"),
        ("R1 a b {r}", "X1 in out t", 6, "'t'"),
        ("X1 a b s", "X1 in out s", 3, "nested"),
        ("R1 a b {r}\nR1 a b {r}", "X1 in out s", 4, "duplicate"),
        ("B1 a b I=V(a)^3", "X1 in out s", 3, "even exponent"),
    ] {
        let text = deck(body, call);
        let error = parse_nonlinear(&format!("{text}\n.temp 27")).err();
        let error = error.unwrap_or_else(|| panic!("accepted: {text}"));
        assert!(
            error.message.contains(word) && error.line == line,
            "{error}: {text}"
        );
    }
}

#[test]
fn an_error_in_an_included_file_names_both_lines() {
    let folder = std::env::temp_dir().join(format!("electra-include-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let root = folder.join("root.cir");
    std::fs::write(&root, "Root\nV1 in 0 1\n.include 'part.inc'\nD1 in 0 dm").unwrap();
    let write = |text: &str| std::fs::write(folder.join("part.inc"), text).unwrap();
    write("* models\n.model dm D(IS=1f\n+ N=1 Q=2)");
    let first = electra_circuit::parse_nonlinear_file(&root).err().unwrap();
    write(".include root.cir");
    let cycle = electra_circuit::parse_nonlinear_file(&root).err().unwrap();
    std::fs::remove_dir_all(&folder).unwrap();
    // The use of the model is what fails, on the line of the device.
    assert_eq!(first.error.line, 4);
    assert!(first.error.message.contains("'q'"), "{first}");
    assert_eq!(cycle.error.line, 3);
    assert!(cycle.error.message.contains("part.inc:1: "), "{cycle}");
}

/// Voltages of ngspice 42. Values of parameters come from the instance, but models from the
/// place of the definition.
#[test]
fn scopes_and_expressions_follow_ngspice() {
    let fed = |cards: &str| format!("t\nV1 v 0 5\nR0 v d 1k\n{cards}\n.op\n.end\n");
    for (cards, want) in [
        (
            ".param k=2\n.subckt s a k=1 r={k*1k}\n.param k=6\nR1 a 0 {r}\n.ends\nX1 d s",
            30. / 7.,
        ),
        (
            ".param k=1 m={k*1k}\n.subckt s a\n.param k=4\nR1 a 0 {m}\n.ends\nX1 d s",
            2.5,
        ),
        (
            ".param k=1\n.subckt s a\nR1 a 0 {k*1k}\n.ends\n.subckt t a\n.param k=4\nX1 a s\n.ends\nX1 d t",
            4.,
        ),
        (
            ".subckt s a k=2\n.param k=4\nR1 a 0 {k*1k}\n.ends\nX1 d s k=7",
            4.375,
        ),
        (
            ".subckt s a k=2\n.param k=4\nR1 a 0 {k*1k}\n.ends\nX1 d s",
            4.,
        ),
        (
            ".subckt s a c={r * 2} r=1\nR1 a 0 {c*1k}\n.ends\nX1 d s r=3",
            30. / 7.,
        ),
        (
            ".param w=3\n.subckt s a w={w}\nR1 a 0 {w*1k}\n.ends\nX1 d s",
            3.75,
        ),
        (
            ".param k=2\n.subckt s a\n.param k={k*2}\nR1 a 0 {k*1k}\n.ends\nX1 d s",
            4.,
        ),
        (".subckt s a gnd\nR1 a gnd 1k\n.ends\nX1 d 0 s", 2.5),
        (
            ".model dm D(IS=1e-9)\n.subckt s a\nD1 a 0 dm\n.ends\n.subckt t a\n\
             .model dm D(IS=1e-15)\nX1 a s\n.ends\nX1 d t",
            0.396_828_2,
        ),
        (
            "M1 d g 0 0 mn W=10u L=1u\nVg g 0 3\n.model mn NMOS(VTO=1 KP=5e-5 RSH=300)",
            4.220_245_9,
        ),
    ] {
        let found = volts(&fed(cards), "d");
        assert!((found - want).abs() < 1e-5, "{cards}: {found} {want}");
    }
    // IBV holds the leakage of the junction, which is large for a Schottky diode.
    for (model, volt) in [
        (
            "IS=31.7u RS=.051 N=1.373 BV=40 IBV=1m EG=.69 XTI=2",
            -40.229_55,
        ),
        ("IS=1e-9 BV=20 IBV=1p NBV=3", -21.355_68),
    ] {
        let deck = format!("t\nV1 v 0 -60\nR0 v d 1k\nD1 d 0 dm\n.model dm D({model})\n.end\n");
        let found = volts(&deck, "d");
        assert!((found - volt).abs() < 2e-4, "{model}: {found}");
    }
    let long = vec!["V(a)"; 70].join("+");
    for (source, want) in [
        ("V={g}^2*V(a)", 9.),
        ("V=(V(a)+1)^-2+pow(V(a)+1,-2)+(V(a)+1)^(g+1)", 0.75),
        ("V={V(a)*2}", 2.),
        ("V=V(a)>3?1:u(0)", 0.5),
        (&format!("V={long}"), 70.),
    ] {
        let source = format!(".param g=-3\nVa a 0 1\nB1 q 0 {source}\nR1 q 0 1k");
        let inside = format!(
            "t\n.param g=-3\nVa a 0 1\n.subckt s a q\nB1 q 0 {}\n.ends\nX1 a q s\nR1 q 0 1k\n",
            source
                .split("B1 q 0 ")
                .nth(1)
                .unwrap()
                .split('\n')
                .next()
                .unwrap()
        );
        for deck in [format!("t\n{source}\n"), inside] {
            let found = volts(&deck, "q");
            assert!((found - want).abs() < 1e-9, "{deck}: {found}");
        }
    }
}

#[test]
fn hostile_and_ambiguous_decks_end_with_an_error() {
    let deck =
        |cards: &str| format!("t\nV1 v 0 5\nR0 v d 1k\nD1 d 0 dm\n.model dm D\n{cards}\n.end\n");
    let mut nest = String::from(".subckt s0 a\nR1 a 0 1k\n.ends\n");
    for i in 1..=30 {
        let j = i - 1;
        nest += &format!(".subckt s{i} a\nXa a s{j}\nXb a s{j}\n.ends\n");
    }
    for (cards, message) in [
        (nest + "X1 d s30", "more than"),
        (
            ".temp 27\n.{10000} \u{e9}\u{e9}".into(),
            "unsupported directive",
        ),
        (
            format!("R1 d 0 {{{}1k}}", "(".repeat(200_000)),
            "nested too deeply",
        ),
        (
            "M1 d g 0 0 mn\nR1 M1#drain 0 1k\n.model mn NMOS(RD=1)".into(),
            "inside a part",
        ),
        (
            ".subckt s a gnd\nR1 a gnd 1\n.ends\nX1 d v s".into(),
            "is ground",
        ),
        (
            ".param k=3\n.subckt s a k=2\n.param k={k*2}\nR1 a 0 {k}\n.ends\nX1 d s".into(),
            "cyclic",
        ),
        (
            "D2 d 0 bad\n.model bad D(FOO=1)".into(),
            "model at line 7: parameter 'foo'",
        ),
        (
            ".subckt s a\nD1 a 0 own\n.ends\n.subckt t a\n.model own D\nX1 a s\n.ends\nX1 d t"
                .into(),
            "unknown model 'own'",
        ),
    ] {
        let error = parse_nonlinear(&deck(&cards)).map(|_| ()).unwrap_err();
        assert!(error.to_string().contains(message), "{message}: {error}");
    }
    let signs = format!("R1 d 0 {{{}1k}}", "-".repeat(200_000));
    assert!(parse_nonlinear(&deck(&signs)).is_ok());
}

#[test]
fn zener_breakdown_diode_deck_regulates_reverse_voltage() {
    // Issue #183: verify deck-level .model D(... BV=... IBV=... NBV=...) in reverse breakdown.
    let deck = "\
Zener regulator
V1 in 0 12
R1 in z 1k
DZ 0 z ZMOD
.model ZMOD D(IS=1e-14 N=1 BV=5.1 IBV=5m NBV=1.5)
.end
";
    let pt = parse_nonlinear(deck)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let vz = pt
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "z")
        .unwrap()
        .1
        .into_base();
    assert!(
        (4.9..5.3).contains(&vz),
        "expected reverse-biased zener node near 5.1 V, got {vz}"
    );
}
