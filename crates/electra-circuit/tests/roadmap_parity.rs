//! Integration tests covering deferred roadmap parity items in `electra-circuit`:
//! SFFM/AM waveforms, behavioral `B` sources (DC/AC/Tran), nonlinear `.subckt`/`.include`,
//! SPICE3 `.raw` ASCII/binary I/O + CLI `--raw`, DC sensitivity/corners/Monte Carlo,
//! and single-tone multi-harmonic balance (PSS/THD).
use aequitas::systems::si::quantities::Angle;
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, NewtonOptions, TransientAccuracy,
};
use electra_circuit::{
    CornerSpec, Dimensionless, ElectricCurrent, ElectricPotential, MonteCarloSpec,
    ParamDistribution, RawData, RawFile, RawPlotKind, corner_analysis, dc_sensitivity, monte_carlo,
    parse, parse_nonlinear, parse_nonlinear_file,
};
use std::f64::consts::TAU;
use std::process::Command;

#[test]
fn sffm_and_am_waveforms_drive_transient_matches_analytic() {
    let sffm_deck = r#"
V1 in 0 SFFM(0.5 2.0 1k 1.2 200)
R1 in 0 1k
.tran 0.1m 2m
.end
"#;
    let c = parse(sffm_deck).unwrap();
    let tr = c.transient_within(TransientAccuracy::LINEAR).unwrap();
    let last = tr.samples.last().unwrap();
    let t = last.time.into_base();
    let v = last
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "in")
        .unwrap()
        .1
        .into_base();
    let want = 0.5 + 2.0 * (TAU * 1e3 * t + 1.2 * (TAU * 200. * t).sin()).sin();
    assert!((v - want).abs() < 1e-6, "SFFM t={t}: got {v}, want {want}");

    let am_deck = r#"
V1 in 0 AM(1.5 1.0 250 2k 0.5m)
R1 in 0 1k
.tran 0.05m 1.5m
.end
"#;
    let c_am = parse(am_deck).unwrap();
    let tr_am = c_am.transient_within(TransientAccuracy::LINEAR).unwrap();
    for s in &tr_am.samples {
        let t = s.time.into_base();
        let v = s
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == "in")
            .unwrap()
            .1
            .into_base();
        let want = if t < 0.5e-3 {
            0.
        } else {
            let u = t - 0.5e-3;
            1.5 * (1.0 + (TAU * 250. * u).sin()) * (TAU * 2e3 * u).sin()
        };
        assert!((v - want).abs() < 1e-5, "AM t={t}: got {v}, want {want}");
    }
}

#[test]
fn behavioral_current_and_voltage_sources_work_in_dc_ac_and_tran() {
    // B1 injects I = 0.5 * tanh(V(in)) into a 2 Ω resistor -> V(out) = tanh(V(in)).
    // B2 outputs V(drv) = if(V(in)>0.5, 2*V(in), 0) + 0.1*V(in)^2.
    let deck = r#"
V1 in 0 DC 1.0 AC 1 0
R1 in 0 1k
B1 0 out I=0.5*tanh(V(in))
R2 out 0 2
B2 drv 0 V=if(V(in)>0.5, 2*V(in), 0) + 0.1*V(in)^2
R3 drv 0 100
.ac LIN 1 100 100
.end
"#;
    let parsed = parse_nonlinear(deck).unwrap();
    let pt = parsed.operating_point(NewtonOptions::default()).unwrap();
    let vout = pt
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "out")
        .unwrap()
        .1
        .into_base();
    let vdrv = pt
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "drv")
        .unwrap()
        .1
        .into_base();
    assert!((vout - 1.0_f64.tanh()).abs() < 1e-9, "vout={vout}");
    assert!((vdrv - 2.1).abs() < 1e-9, "vdrv={vdrv}");

    // Small-signal AC gain dV(out)/dV(in) = sech^2(1) = 1 - tanh(1)^2.
    let ac = parsed.ac_sweep(NewtonOptions::default()).unwrap();
    let g_out = ac[0]
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "out")
        .unwrap()
        .1
        .into_base();
    let want_g = 1. - 1.0_f64.tanh().powi(2);
    assert!(
        (g_out.re - want_g).abs() < 1e-9 && g_out.im.abs() < 1e-9,
        "g_out={g_out:?}"
    );

    // Nonlinear feedback: V(x)^2 + V(x) = 6 => V(x) = 2 (using I = V(x)^2 - 6 from x to 0 with R=1).
    let fb = r#"
R1 x 0 1
B1 x 0 I=V(x)^2 - 6
.end
"#;
    let fb_pt = parse_nonlinear(fb)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let vx = fb_pt
        .volts
        .iter()
        .find(|(n, _)| n.as_ref() == "x")
        .unwrap()
        .1
        .into_base();
    assert!((vx - 2.0).abs() < 1e-9, "vx={vx}");
}

#[test]
fn nonlinear_subcircuit_and_include_match_flat_deck() {
    let tmp = std::env::temp_dir().join("electra_roadmap_subckt");
    std::fs::create_dir_all(&tmp).unwrap();
    let inc = tmp.join("diode_stage.inc");
    std::fs::write(
        &inc,
        r#"
.subckt dstage in out params: rval=1k
.model DMOD D(IS=1e-14 N=1.0 RS=1)
R1 in out {rval}
D1 out 0 DMOD
.ends dstage
"#,
    )
    .unwrap();
    let top = tmp.join("top.cir");
    std::fs::write(
        &top,
        r#"
.include "diode_stage.inc"
V1 vdd 0 5
X1 vdd out1 dstage rval=2k
X2 vdd out2 dstage
.end
"#,
    )
    .unwrap();
    let flat = r#"
.model DMOD D(IS=1e-14 N=1.0 RS=1)
V1 vdd 0 5
R1 vdd out1 2k
D1 out1 0 DMOD
R2 vdd out2 1k
D2 out2 0 DMOD
.end
"#;
    let sub_pt = parse_nonlinear_file(&top)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    let flat_pt = parse_nonlinear(flat)
        .unwrap()
        .operating_point(NewtonOptions::default())
        .unwrap();
    for node in ["out1", "out2"] {
        let a = sub_pt
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == node)
            .unwrap()
            .1
            .into_base();
        let b = flat_pt
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == node)
            .unwrap()
            .1
            .into_base();
        assert!((a - b).abs() < 1e-12, "{node}: sub={a} flat={b}");
    }
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn raw_ascii_binary_round_trip_and_cli_export() {
    let deck = r#"
V1 in 0 DC 1 AC 1 0
R1 in out 1k
C1 out 0 1u
.ac DEC 5 10 10k
.tran 0.1m 1m
.end
"#;
    let parsed = parse_nonlinear(deck).unwrap();
    let ac_pts = parsed.ac_sweep(NewtonOptions::default()).unwrap();
    let raw_ac = RawFile::from_ac_sweep("RC AC", &ac_pts);
    assert_eq!(raw_ac.data.kind(), RawPlotKind::Complex);

    let mut ascii = Vec::new();
    raw_ac.write_ascii(&mut ascii).unwrap();
    let back_a = RawFile::parse(&ascii).unwrap();
    assert_eq!(back_a.variables, raw_ac.variables);
    match (&back_a.data, &raw_ac.data) {
        (RawData::Complex(a), RawData::Complex(b)) => {
            assert_eq!(a.len(), b.len());
            for (ra, rb) in a.iter().zip(b) {
                for (za, zb) in ra.iter().zip(rb) {
                    assert!((za.re - zb.re).abs() < 1e-11 && (za.im - zb.im).abs() < 1e-11);
                }
            }
        }
        _ => panic!("expected complex data"),
    }

    let mut bin = Vec::new();
    raw_ac.write_binary(&mut bin).unwrap();
    let back_b = RawFile::parse(&bin).unwrap();
    assert_eq!(back_b, back_a_eq_exact(&raw_ac));

    // CLI `--raw` flag on AC mode.
    let tmp = std::env::temp_dir().join("electra_cli_raw_test");
    std::fs::create_dir_all(&tmp).unwrap();
    let cir = tmp.join("rc.cir");
    let raw_path = tmp.join("rc.raw");
    std::fs::write(&cir, deck).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_electra"))
        .args([
            "ac",
            cir.to_str().unwrap(),
            "--raw",
            raw_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bytes = std::fs::read(&raw_path).unwrap();
    let loaded = RawFile::parse(&bytes).unwrap();
    assert_eq!(loaded.data.point_count(), ac_pts.len());
    let _ = std::fs::remove_dir_all(&tmp);
}

fn back_a_eq_exact(raw: &RawFile) -> RawFile {
    raw.clone()
}

#[test]
fn dc_sensitivity_corners_and_monte_carlo_are_accurate_and_deterministic() {
    let deck = r#"
.param r1=1k r2=1k vin=10
V1 in 0 {vin}
R1 in out {r1}
R2 out 0 {r2}
.end
"#;
    let sens = dc_sensitivity(deck, &["r1", "r2"], NewtonOptions::default()).unwrap();
    let s_r1 = sens
        .iter()
        .find(|e| e.param == "r1" && e.node == "out")
        .unwrap();
    // Vout = Vin * R2 / (R1 + R2) = 5 V; dVout/dR1 = -Vin * R2 / (R1+R2)^2 = -2.5e-3 V/Ohm.
    assert!((s_r1.dv_dp - (-2.5e-3)).abs() < 1e-8, "{s_r1:?}");
    assert!((s_r1.normalized - (-0.5)).abs() < 1e-6, "{s_r1:?}");

    let corners = [
        CornerSpec {
            name: "low".into(),
            params: vec![("vin".into(), 9.0)],
            temp_celsius: Some(-40.),
        },
        CornerSpec {
            name: "high".into(),
            params: vec![("vin".into(), 11.0)],
            temp_celsius: Some(125.),
        },
    ];
    let cres = corner_analysis(deck, &corners, NewtonOptions::default()).unwrap();
    assert!(
        (cres[0]
            .point
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == "out")
            .unwrap()
            .1
            .into_base()
            - 4.5)
            .abs()
            < 1e-12
    );
    assert!(
        (cres[1]
            .point
            .volts
            .iter()
            .find(|(n, _)| n.as_ref() == "out")
            .unwrap()
            .1
            .into_base()
            - 5.5)
            .abs()
            < 1e-12
    );

    let spec = MonteCarloSpec {
        trials: 80,
        seed: 42,
        distributions: vec![(
            "vin".into(),
            ParamDistribution::Gaussian {
                nominal: 10.,
                sigma: 0.5,
            },
        )],
    };
    let mc1 = monte_carlo(deck, &spec, NewtonOptions::default()).unwrap();
    let mc2 = monte_carlo(deck, &spec, NewtonOptions::default()).unwrap();
    assert_eq!(mc1.nodes["out"], mc2.nodes["out"]);
    let st = mc1.nodes["out"];
    assert!((st.mean.into_base() - 5.0).abs() < 0.15, "{st:?}");
    assert!((st.std_dev.into_base() - 0.25).abs() < 0.08, "{st:?}");
}

#[test]
fn harmonic_balance_matches_linear_ac_and_captures_diode_thd() {
    // 1. Linear RC check against exact AC phasor.
    let rc_deck = r#"
V1 in 0 DC 1 AC 2 0
R1 in out 1k
C1 out 0 1u
.end
"#;
    let parsed_rc = parse_nonlinear(rc_deck).unwrap();
    let net_rc = parsed_rc.build().unwrap();
    let f0 = Frequency::from_base(1000. / TAU);
    let hb_rc = net_rc
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: f0,
                harmonics: 3,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(1.),
                    amplitude: ElectricPotential::from_base(2.),
                    phase: Angle::from_base(0.),
                },
                max_iterations: 30,
                tolerance: Dimensionless::from_base(1e-11),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let ss = net_rc
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "V1",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(2., 0.))),
        )
        .unwrap();
    let ac_rc = ss.solve(f0).unwrap();
    let v_hb = hb_rc.harmonic("out", 1).unwrap().into_base();
    let v_ac = ac_rc.voltage("out").unwrap().into_base();
    let v_dc = hb_rc.harmonic("out", 0).unwrap().into_base().re;
    assert!((v_dc - 1.).abs() < 1e-10, "v_dc={v_dc}");
    assert!(
        (v_hb.re - v_ac.re).abs() < 1e-9 && (v_hb.im - v_ac.im).abs() < 1e-9,
        "hb={v_hb:?} ac={v_ac:?}"
    );
    assert!(hb_rc.thd("out").unwrap().into_base() < 1e-10);

    // 2. Nonlinear diode clipper generates significant harmonics (THD > 5%).
    let clipper = r#"
V1 in 0 0
R1 in out 1k
.model D1 D(IS=1e-14 N=1.0 RS=1)
D1 out 0 D1
.end
"#;
    let parsed_clip = parse_nonlinear(clipper).unwrap();
    let net_clip = parsed_clip.build().unwrap();
    let hb_clip = net_clip
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(1e3),
                harmonics: 7,
                source: "V1".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.),
                    amplitude: ElectricPotential::from_base(1.5),
                    phase: Angle::from_base(0.),
                },
                max_iterations: 40,
                tolerance: Dimensionless::from_base(1e-9),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let thd = hb_clip.thd("out").unwrap().into_base();
    assert!(thd > 0.05 && thd < 1.5, "expected nonlinear THD, got {thd}");
    let wf = hb_clip.waveform("out").unwrap();
    assert_eq!(wf.len(), 15);
    let max_v = wf
        .iter()
        .map(|(_, v)| v.into_base())
        .fold(f64::NEG_INFINITY, f64::max);
    // Clipped near ~0.65-0.8 V even though input peaks at +1.5 V.
    assert!(max_v > 0.5 && max_v < 0.9, "max_v={max_v}");
    let _ = ElectricCurrent::from_base(0.);
}
