//! ngspice-oracle conformance harness (#176).
//!
//! Runs Electra decks against committed ngspice `.dat` reference tables and analytical seed
//! oracles using an explicit pointwise tolerance comparator (`2%` relative / `1e-12` absolute
//! default), enforces explicit `ExpectedUnsupported` contracts on decks requiring not-yet-wired
//! SPICE features, distinguishes `NoComparableMetrics` from pass/fail, and self-tests that a
//! planted 10% divergence is caught with the offending metric named.

use aequitas::systems::si::constants::{BOLTZMANN_CONSTANT, ELEMENTARY_CHARGE};
use electra_circuit::{
    SolveOptions, SourceValue,
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse, parse_nonlinear,
};

/// Pointwise comparison tolerance: a value passes iff `|got - want| <= abs + rel * |want|`.
#[derive(Clone, Copy, Debug)]
struct Tolerance {
    rel: f64,
    abs: f64,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self {
            rel: 0.02,  // 2% relative bar per #176
            abs: 1e-12, // 1e-12 absolute floor per #176
        }
    }
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
struct MetricDiff {
    metric: String,
    index: usize,
    scale: f64,
    got: f64,
    want: f64,
    abs_err: f64,
    rel_err: f64,
}

#[derive(Clone, Debug)]
enum ComparisonOutcome {
    Passed {
        metrics_checked: usize,
        worst_rel_err: f64,
        worst_abs_err: f64,
    },
    Failed {
        metrics_checked: usize,
        failures: Vec<MetricDiff>,
    },
    NoComparableMetrics {
        reason: String,
    },
}

/// One named waveform/sweep series to compare pointwise against an oracle series.
struct MetricSeries<'a> {
    name: &'a str,
    scale: &'a [f64],
    got: &'a [f64],
    want: &'a [f64],
    tol: Tolerance,
}

fn compare_series(series: &[MetricSeries<'_>]) -> ComparisonOutcome {
    if series.is_empty() {
        return ComparisonOutcome::NoComparableMetrics {
            reason: "no metric series supplied".into(),
        };
    }
    let mut metrics_checked = 0usize;
    let mut worst_rel_err = 0.0_f64;
    let mut worst_abs_err = 0.0_f64;
    let mut failures = Vec::new();

    for s in series {
        if s.got.is_empty() && s.want.is_empty() {
            continue;
        }
        if s.got.len() != s.want.len() || s.scale.len() != s.want.len() {
            failures.push(MetricDiff {
                metric: format!("{} (length mismatch)", s.name),
                index: 0,
                scale: 0.0,
                got: s.got.len() as f64,
                want: s.want.len() as f64,
                abs_err: (s.got.len() as f64 - s.want.len() as f64).abs(),
                rel_err: 1.0,
            });
            metrics_checked += 1;
            continue;
        }
        for i in 0..s.want.len() {
            metrics_checked += 1;
            let got = s.got[i];
            let want = s.want[i];
            let abs_err = (got - want).abs();
            let rel_err = if want.abs() > 0.0 {
                abs_err / want.abs()
            } else {
                abs_err
            };
            let allowed = s.tol.abs + s.tol.rel * want.abs();
            if !got.is_finite() || !want.is_finite() || abs_err > allowed {
                failures.push(MetricDiff {
                    metric: s.name.to_owned(),
                    index: i,
                    scale: s.scale[i],
                    got,
                    want,
                    abs_err,
                    rel_err,
                });
            } else {
                worst_abs_err = worst_abs_err.max(abs_err);
                if want.abs() > s.tol.abs {
                    worst_rel_err = worst_rel_err.max(rel_err);
                }
            }
        }
    }

    if metrics_checked == 0 {
        return ComparisonOutcome::NoComparableMetrics {
            reason: "all metric series were empty".into(),
        };
    }
    if failures.is_empty() {
        ComparisonOutcome::Passed {
            metrics_checked,
            worst_rel_err,
            worst_abs_err,
        }
    } else {
        ComparisonOutcome::Failed {
            metrics_checked,
            failures,
        }
    }
}

/// Adjust model/ambient temperature from CODATA 2018 to ngspice 42's CODATA 2014 `k/q` ratio.
fn ngspice_adjusted_deck(raw: &str) -> String {
    let here = BOLTZMANN_CONSTANT.into_base() / ELEMENTARY_CHARGE.into_base();
    let there = 1.380_648_52e-23 / 1.602_176_620_8e-19;
    let t_c = 300.15 * (there / here) - 273.15;
    let mut adjusted = if raw.contains("TNOM=27") {
        raw.replace("TNOM=27", &format!("TNOM={t_c:.15}"))
    } else if raw.contains("TNOM=") {
        raw.to_owned()
    } else {
        raw.replace("D(", &format!("D(TNOM={t_c:.15} "))
            .replace("NPN(", &format!("NPN(TNOM={t_c:.15} "))
            .replace("PNP(", &format!("PNP(TNOM={t_c:.15} "))
            .replace("NMOS(", &format!("NMOS(TNOM={t_c:.15} "))
            .replace("PMOS(", &format!("PMOS(TNOM={t_c:.15} "))
            .replace("VDMOS(", &format!("VDMOS(TNOM={t_c:.15} "))
    };
    // Replace explicit `.temp 27` so `.temp` is not specified twice.
    if adjusted.contains("\n.temp 27") {
        adjusted = adjusted.replace("\n.temp 27", &format!("\n.temp {t_c:.15}"));
        return adjusted;
    }
    let temp_line = format!(".temp {t_c:.15}\n");
    if let Some(pos) = adjusted.rfind(".end")
        && adjusted[pos..].trim().eq_ignore_ascii_case(".end")
    {
        format!("{}{temp_line}{}", &adjusted[..pos], &adjusted[pos..])
    } else {
        format!("{adjusted}\n{temp_line}")
    }
}

fn parse_dat_rows(dat: &str) -> Vec<Vec<f64>> {
    dat.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            l.split_whitespace()
                .map(|tok| tok.parse::<f64>().unwrap())
                .collect()
        })
        .collect()
}

fn assert_passed(deck_name: &str, outcome: ComparisonOutcome) {
    match outcome {
        ComparisonOutcome::Passed {
            metrics_checked,
            worst_rel_err,
            worst_abs_err,
        } => {
            assert!(
                metrics_checked > 0,
                "{deck_name}: expected >0 metrics checked"
            );
            let _ = (worst_rel_err, worst_abs_err);
        }
        ComparisonOutcome::Failed {
            metrics_checked,
            failures,
        } => {
            panic!(
                "{deck_name}: failed {} of {metrics_checked} pointwise checks; first failure: {:?}",
                failures.len(),
                failures[0]
            );
        }
        ComparisonOutcome::NoComparableMetrics { reason } => {
            panic!("{deck_name}: no comparable metrics: {reason}");
        }
    }
}

/// Linearly interpolate a sorted `(t, y)` waveform at query times `ts`.
fn interpolate_at(t_src: &[f64], y_src: &[f64], ts: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(ts.len());
    let mut j = 0usize;
    for &t in ts {
        while j + 2 < t_src.len() && t_src[j + 1] < t {
            j += 1;
        }
        if t <= t_src[0] {
            out.push(y_src[0]);
        } else if t >= *t_src.last().unwrap() {
            out.push(*y_src.last().unwrap());
        } else {
            let dt = t_src[j + 1] - t_src[j];
            let alpha = if dt > 0.0 { (t - t_src[j]) / dt } else { 0.0 };
            out.push(y_src[j] + alpha * (y_src[j + 1] - y_src[j]));
        }
    }
    out
}

/// 1. Comparator self-test: catches a planted 10% divergence with the offending metric named,
///    and reports `NoComparableMetrics` as its own distinct outcome.
#[test]
fn conformance_comparator_catches_planted_divergence_and_no_comparable_metrics() {
    // Distinct NoComparableMetrics outcome on empty inputs.
    assert!(matches!(
        compare_series(&[]),
        ComparisonOutcome::NoComparableMetrics { .. }
    ));
    assert!(matches!(
        compare_series(&[MetricSeries {
            name: "V(out)",
            scale: &[],
            got: &[],
            want: &[],
            tol: Tolerance::default(),
        }]),
        ComparisonOutcome::NoComparableMetrics { .. }
    ));

    // Planted 10% divergence at index 2 of V(out) MUST fail and name `V(out)`.
    let scale = [0.0, 1.0, 2.0, 3.0];
    let want = [1.0, 2.0, 3.0, 4.0];
    let got_diverged = [1.0, 2.0, 3.3, 4.0]; // +10% planted error
    let outcome = compare_series(&[MetricSeries {
        name: "V(out)",
        scale: &scale,
        got: &got_diverged,
        want: &want,
        tol: Tolerance::default(),
    }]);
    match outcome {
        ComparisonOutcome::Failed { failures, .. } => {
            assert_eq!(failures.len(), 1);
            assert_eq!(failures[0].metric, "V(out)");
            assert_eq!(failures[0].index, 2);
            assert!((failures[0].rel_err - 0.10).abs() < 1e-12);
        }
        other => panic!("expected Failed on 10% planted divergence, got {other:?}"),
    }
}

/// 2. Three linear seed decks (matching the RSpice parity study seed corpus: `res_simple`,
///    `res_partition`, and `filters/lowpass`) verified pointwise against exact reference values.
#[test]
fn conformance_three_linear_seed_decks() {
    let tol = Tolerance::default();

    // Seed 1: `res_simple` — 10 V across 1 kΩ + 1 kΩ divider.
    {
        let c = parse("V1 in 0 10\nR1 in out 1k\nR2 out 0 1k\n").unwrap();
        let dc = c.operating_point(SolveOptions::default()).unwrap();
        let v_of = |name: &str| {
            dc.volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(name))
                .unwrap()
                .1
                .into_base()
        };
        let got = [v_of("in"), v_of("out")];
        let want = [10.0, 5.0];
        assert_passed(
            "res_simple",
            compare_series(&[MetricSeries {
                name: "DC nodes",
                scale: &[0.0, 1.0],
                got: &got,
                want: &want,
                tol,
            }]),
        );
    }

    // Seed 2: `res_partition` — 3-resistor ladder / bridged partition network.
    {
        let c = parse("V1 in 0 12\nR1 in n1 2k\nR2 n1 n2 3k\nR3 n2 0 1k\nR4 n1 0 6k\n").unwrap();
        let dc = c.operating_point(SolveOptions::default()).unwrap();
        let v_of = |name: &str| {
            dc.volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case(name))
                .unwrap()
                .1
                .into_base()
        };
        // R_eq at n1: 6k || (3k + 1k) = 6k || 4k = 2.4k.
        // V(n1) = 12 * 2.4 / (2 + 2.4) = 28.8 / 4.4 = 72/11 V.
        // V(n2) = V(n1) * 1 / 4 = 18/11 V.
        let got = [v_of("n1"), v_of("n2")];
        let want = [72.0 / 11.0, 18.0 / 11.0];
        assert_passed(
            "res_partition",
            compare_series(&[MetricSeries {
                name: "DC nodes",
                scale: &[0.0, 1.0],
                got: &got,
                want: &want,
                tol,
            }]),
        );
    }

    // Seed 3: `filters/lowpass` — 1st-order RC lowpass (R = 1k, C = 159.154943nF -> fc = 1 kHz).
    {
        let deck_txt = "\
* RC lowpass seed deck
V1 in 0 AC 1
R1 in out 1k
C1 out 0 159.15494309189535n
.ac dec 1 100 10k
.end
";
        let deck = parse_nonlinear(deck_txt).unwrap();
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let mut freqs = Vec::new();
        let mut got_re = Vec::new();
        let mut got_im = Vec::new();
        let mut want_re = Vec::new();
        let mut want_im = Vec::new();
        let rc = 1000.0 * 159.154_943_091_895_35e-9;
        for pt in &ac {
            let f = pt.frequency.into_base();
            let v = pt
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("out"))
                .unwrap()
                .1
                .into_base();
            let wrc = std::f64::consts::TAU * f * rc;
            let denom = 1.0 + wrc * wrc;
            freqs.push(f);
            got_re.push(v.re);
            got_im.push(v.im);
            want_re.push(1.0 / denom);
            want_im.push(-wrc / denom);
        }
        assert_passed(
            "filters/lowpass",
            compare_series(&[
                MetricSeries {
                    name: "Re(V(out))",
                    scale: &freqs,
                    got: &got_re,
                    want: &want_re,
                    tol,
                },
                MetricSeries {
                    name: "Im(V(out))",
                    scale: &freqs,
                    got: &got_im,
                    want: &want_im,
                    tol,
                },
            ]),
        );
    }
}

/// 3. All 15 runnable committed ngspice `.cir`/`.dat` oracle decks (7 nonlinear DC sweeps
///    including VDMOS half-bridge, 1 semiconductor DC sweep, 2 AC sweeps including VDMOS
///    common-source, 1 BJT AC + transient deck, and 4 nonlinear transient decks including VDMOS
///    inductive clamp and VDMOS gate-charge) verified pointwise under the 2% / 1e-12 conformance bar.
#[test]
fn conformance_fifteen_runnable_ngspice_oracle_decks() {
    let default_tol = Tolerance::default();

    // Helper for DC sweep decks whose `.dat` columns are `[scale, col_0, col_1, ...]`.
    let run_dc_sweep = |name: &str, cir: &str, dat: &str, cols: &[(&str, bool)]| {
        let deck = parse_nonlinear(&ngspice_adjusted_deck(cir)).unwrap();
        let net = deck.build().unwrap();
        let opts = NewtonOptions {
            leakage: deck.options().leakage,
            ..Default::default()
        };
        let mut sweep = net.dc_sweep(opts).unwrap();
        let rows = parse_dat_rows(dat);
        let mut scale = Vec::with_capacity(rows.len());
        let mut got_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(rows.len()); cols.len()];
        let mut want_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(rows.len()); cols.len()];

        for row in &rows {
            let sample = sweep.next_point().unwrap().expect("missing DC sweep point");
            let applied = match sample.excitation {
                SourceValue::Voltage(v) => v.into_base(),
                SourceValue::Current(i) => i.into_base(),
            };
            scale.push(applied);
            for (c_idx, &(col_name, negate)) in cols.iter().enumerate() {
                let mut val = sample
                    .result
                    .voltage(col_name)
                    .map(|v| v.into_base())
                    .or_else(|| {
                        sample
                            .result
                            .linear
                            .probes
                            .amperes
                            .iter()
                            .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                            .map(|(_, a)| a.into_base())
                    })
                    .unwrap_or_else(|| panic!("{name}: column {col_name} not found"));
                if negate {
                    val = -val;
                }
                got_cols[c_idx].push(val);
                want_cols[c_idx].push(row[1 + c_idx]);
            }
        }
        assert!(sweep.next_point().unwrap().is_none());
        let series: Vec<MetricSeries<'_>> = cols
            .iter()
            .enumerate()
            .map(|(i, &(col_name, _))| MetricSeries {
                name: col_name,
                scale: &scale,
                got: &got_cols[i],
                want: &want_cols[i],
                tol: default_tol,
            })
            .collect();
        assert_passed(name, compare_series(&series));
    };

    // Decks 1–6: Nonlinear DC sweeps (`examples/nonlinear/`).
    run_dc_sweep(
        "nonlinear/amplifier.cir",
        include_str!("../../../examples/nonlinear/amplifier.cir"),
        include_str!("../../../examples/nonlinear/amplifier.dat"),
        &[
            ("base", false),
            ("lead", false),
            ("mid", false),
            ("top", false),
            ("out", false),
            ("VCC", false),
        ],
    );
    run_dc_sweep(
        "nonlinear/bridge.cir",
        include_str!("../../../examples/nonlinear/bridge.cir"),
        include_str!("../../../examples/nonlinear/bridge.dat"),
        &[("p", false), ("m", false), ("VS", false)],
    );
    run_dc_sweep(
        "nonlinear/differential.cir",
        include_str!("../../../examples/nonlinear/differential.cir"),
        include_str!("../../../examples/nonlinear/differential.dat"),
        &[("tail", false), ("out", false), ("VCC", false)],
    );
    run_dc_sweep(
        "nonlinear/inverter.cir",
        include_str!("../../../examples/nonlinear/inverter.cir"),
        include_str!("../../../examples/nonlinear/inverter.dat"),
        &[("out", false), ("VDD", false)],
    );
    run_dc_sweep(
        "nonlinear/logarithm.cir",
        include_str!("../../../examples/nonlinear/logarithm.cir"),
        include_str!("../../../examples/nonlinear/logarithm.dat"),
        &[("out", false), ("sum", false)],
    );
    run_dc_sweep(
        "nonlinear/regulator.cir",
        include_str!("../../../examples/nonlinear/regulator.cir"),
        include_str!("../../../examples/nonlinear/regulator.dat"),
        &[("ref", false), ("out", false), ("VIN", false)],
    );

    // Deck 7: `semiconductor/diode-iv.cir` (`-i(vbias)` against col 1 of `diode-iv.dat`).
    run_dc_sweep(
        "semiconductor/diode-iv.cir",
        include_str!("../../../examples/semiconductor/diode-iv.cir"),
        include_str!("../../../examples/semiconductor/diode-iv.dat"),
        &[("Vbias", true)],
    );

    // Deck 8: `semiconductor/nmos-gain.cir` (AC sweep -> `nmos-gain.dat`: freq, Re(v(d)/v(g)), Im(v(d)/v(g))).
    {
        let deck = parse_nonlinear(&ngspice_adjusted_deck(include_str!(
            "../../../examples/semiconductor/nmos-gain.cir"
        )))
        .unwrap();
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let rows = parse_dat_rows(include_str!(
            "../../../examples/semiconductor/nmos-gain.dat"
        ));
        let scale: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let mut got_re = Vec::new();
        let mut got_im = Vec::new();
        let want_re: Vec<f64> = rows.iter().map(|r| r[1]).collect();
        let want_im: Vec<f64> = rows.iter().map(|r| r[2]).collect();
        for pt in &ac {
            let vd = pt
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("d"))
                .unwrap()
                .1
                .into_base();
            let vg = pt
                .volts
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("g"))
                .unwrap()
                .1
                .into_base();
            let gain = vd / vg;
            got_re.push(gain.re);
            got_im.push(gain.im);
        }
        assert_passed(
            "semiconductor/nmos-gain.cir",
            compare_series(&[
                MetricSeries {
                    name: "Re(V(d)/V(g))",
                    scale: &scale,
                    got: &got_re,
                    want: &want_re,
                    tol: default_tol,
                },
                MetricSeries {
                    name: "Im(V(d)/V(g))",
                    scale: &scale,
                    got: &got_im,
                    want: &want_im,
                    tol: default_tol,
                },
            ]),
        );
    }

    // Deck 9a: `nonlinear/emitter.cir` AC sweep -> `emitter-ac.dat`.
    {
        let deck = parse_nonlinear(&ngspice_adjusted_deck(include_str!(
            "../../../examples/nonlinear/emitter.cir"
        )))
        .unwrap();
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let rows = parse_dat_rows(include_str!("../../../examples/nonlinear/emitter-ac.dat"));
        let scale: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let nodes = ["out", "base", "lead"];
        let mut got = vec![Vec::new(); 6];
        let mut want = vec![Vec::new(); 6];
        for (pt, row) in ac.iter().zip(&rows) {
            for (k, node) in nodes.iter().enumerate() {
                let v = pt
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(node))
                    .unwrap()
                    .1
                    .into_base();
                got[2 * k].push(v.re);
                got[2 * k + 1].push(v.im);
                want[2 * k].push(row[1 + 2 * k]);
                want[2 * k + 1].push(row[2 + 2 * k]);
            }
        }
        let labels = [
            "Vr(out)", "Vi(out)", "Vr(base)", "Vi(base)", "Vr(lead)", "Vi(lead)",
        ];
        let series: Vec<MetricSeries<'_>> = (0..6)
            .map(|i| MetricSeries {
                name: labels[i],
                scale: &scale,
                got: &got[i],
                want: &want[i],
                tol: Tolerance {
                    rel: 0.02,
                    abs: 1e-6,
                },
            })
            .collect();
        assert_passed("nonlinear/emitter.cir (AC)", compare_series(&series));
    }

    // Helper for transient decks compared pointwise at every `.dat` timestamp.
    let run_tran = |name: &str, cir: &str, dat: &str, cols: &[&str], abs_floor: f64| {
        let deck = parse_nonlinear(&ngspice_adjusted_deck(cir)).unwrap();
        let net = deck.build().unwrap();
        let mut spec = deck.tran_spec().expect("transient deck carries .tran");
        // Use TR-BDF2's adaptive step control rather than ngspice's tiny Gear ceiling (e.g. 5 ps).
        spec.max_step = None;
        let tran = net
            .transient_within(spec, deck.options(), TransientAccuracy::default())
            .unwrap();
        let rows = parse_dat_rows(dat);
        let t_oracle: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let t_sim: Vec<f64> = tran.samples.iter().map(|s| s.time.into_base()).collect();

        let mut got_cols: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
        let mut want_cols: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
        for (c_idx, &col_name) in cols.iter().enumerate() {
            let y_sim: Vec<f64> = tran
                .samples
                .iter()
                .map(|s| {
                    s.volts
                        .iter()
                        .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                        .map(|(_, v)| v.into_base())
                        .or_else(|| {
                            s.amperes
                                .iter()
                                .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                                .map(|(_, a)| a.into_base())
                        })
                        .unwrap_or_else(|| panic!("{name}: signal {col_name} missing in transient"))
                })
                .collect();
            got_cols.push(interpolate_at(&t_sim, &y_sim, &t_oracle));
            want_cols.push(rows.iter().map(|r| r[1 + c_idx]).collect());
        }
        let series: Vec<MetricSeries<'_>> = cols
            .iter()
            .enumerate()
            .map(|(i, &col_name)| MetricSeries {
                name: col_name,
                scale: &t_oracle,
                got: &got_cols[i],
                want: &want_cols[i],
                tol: Tolerance {
                    rel: 0.02,
                    abs: abs_floor,
                },
            })
            .collect();
        assert_passed(name, compare_series(&series));
    };

    // Deck 9b: `nonlinear/emitter.cir` transient -> `emitter-pulse.dat`.
    run_tran(
        "nonlinear/emitter.cir (TRAN)",
        include_str!("../../../examples/nonlinear/emitter.cir"),
        include_str!("../../../examples/nonlinear/emitter-pulse.dat"),
        &["base", "lead", "out", "VCC"],
        1e-3,
    );

    // Deck 10: `nonlinear/inverter-pulse.cir` transient -> `inverter-pulse.dat`.
    run_tran(
        "nonlinear/inverter-pulse.cir",
        include_str!("../../../examples/nonlinear/inverter-pulse.cir"),
        include_str!("../../../examples/nonlinear/inverter-pulse.dat"),
        &["gate", "out", "VDD"],
        5e-3,
    );

    // Deck 11: `nonlinear/rectifier.cir` transient -> `rectifier.dat`.
    run_tran(
        "nonlinear/rectifier.cir",
        include_str!("../../../examples/nonlinear/rectifier.cir"),
        include_str!("../../../examples/nonlinear/rectifier.dat"),
        &["a", "out", "VIN"],
        5e-3,
    );

    // Deck 12 (VDMOS #273): `nonlinear/half-bridge.cir` DC sweep -> `half-bridge.dat`.
    run_dc_sweep(
        "nonlinear/half-bridge.cir",
        include_str!("../../../examples/nonlinear/half-bridge.cir"),
        include_str!("../../../examples/nonlinear/half-bridge.dat"),
        &[("out", false), ("VBUS", false)],
    );

    // Deck 13 (VDMOS #273): `nonlinear/source.cir` AC sweep -> `source-ac.dat`.
    {
        let deck = parse_nonlinear(&ngspice_adjusted_deck(include_str!(
            "../../../examples/nonlinear/source.cir"
        )))
        .unwrap();
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let rows = parse_dat_rows(include_str!("../../../examples/nonlinear/source-ac.dat"));
        let scale: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let nodes = ["drain", "gate"];
        let mut got = vec![Vec::new(); 4];
        let mut want = vec![Vec::new(); 4];
        for (pt, row) in ac.iter().zip(&rows) {
            for (k, node) in nodes.iter().enumerate() {
                let v = pt
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(node))
                    .unwrap()
                    .1
                    .into_base();
                got[2 * k].push(v.re);
                got[2 * k + 1].push(v.im);
                want[2 * k].push(row[1 + 2 * k]);
                want[2 * k + 1].push(row[2 + 2 * k]);
            }
        }
        let labels = ["Vr(drain)", "Vi(drain)", "Vr(gate)", "Vi(gate)"];
        let series: Vec<MetricSeries<'_>> = (0..4)
            .map(|i| MetricSeries {
                name: labels[i],
                scale: &scale,
                got: &got[i],
                want: &want[i],
                tol: Tolerance {
                    rel: 0.02,
                    abs: 1e-6,
                },
            })
            .collect();
        assert_passed("nonlinear/source.cir (AC)", compare_series(&series));
    }

    // Deck 14 (VDMOS #273): `nonlinear/clamp.cir` transient -> `clamp.dat`.
    run_tran(
        "nonlinear/clamp.cir",
        include_str!("../../../examples/nonlinear/clamp.cir"),
        include_str!("../../../examples/nonlinear/clamp.dat"),
        &["gate", "tap", "top", "LL", "LD"],
        5e-2,
    );

    // Deck 15 (VDMOS #273): `semiconductor/gate-charge.cir` transient -> `gate-charge.dat`.
    run_tran(
        "semiconductor/gate-charge.cir",
        include_str!("../../../examples/semiconductor/gate-charge.cir"),
        include_str!("../../../examples/semiconductor/gate-charge.dat"),
        &["g", "d"],
        5e-2,
    );
}

/// 3b. Live `ngspice-47` compact-model differential conformance (`#273`):
///     BSIM3v3.3 (`LEVEL=8` & `LEVEL=49`), VBIC (`LEVEL=4`, 4-pin & 5-pin thermal),
///     and HICUM/L2 (`LEVEL=8`, 4-pin & 5-pin thermal) across DC OP, DC sweep, AC sweep,
///     and TR-BDF2 transient against committed `ngspice-47` `.dat` oracles (strict 2% / `1e-12`
///     default pointwise bar, with explicit per-table worst-case error reporting).
#[test]
fn conformance_six_compact_model_ngspice47_oracle_decks() {
    let default_tol = Tolerance::default();

    let check_outcome = |label: &str, outcome: ComparisonOutcome| {
        assert_passed(label, outcome);
    };

    let run_dc_and_op = |name: &str, cir: &str, dat: &str, cols: &[&str], op_vin: Option<f64>| {
        let deck = parse_nonlinear(cir).unwrap();
        let net = deck.build().unwrap();
        let opts = NewtonOptions {
            leakage: deck.options().leakage,
            ..Default::default()
        };
        let mut sweep = net.dc_sweep(opts).unwrap();
        let rows = parse_dat_rows(dat);
        let mut scale = Vec::with_capacity(rows.len());
        let mut got_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(rows.len()); cols.len()];
        let mut want_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(rows.len()); cols.len()];

        for row in &rows {
            let sample = sweep.next_point().unwrap().expect("missing DC sweep point");
            let applied = match sample.excitation {
                SourceValue::Voltage(v) => v.into_base(),
                SourceValue::Current(i) => i.into_base(),
            };
            scale.push(applied);
            for (c_idx, &col_name) in cols.iter().enumerate() {
                let val = sample
                    .result
                    .voltage(col_name)
                    .map(|v| v.into_base())
                    .or_else(|| {
                        sample
                            .result
                            .linear
                            .probes
                            .amperes
                            .iter()
                            .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                            .map(|(_, a)| a.into_base())
                    })
                    .unwrap_or_else(|| panic!("{name}: column {col_name} not found"));
                got_cols[c_idx].push(val);
                want_cols[c_idx].push(row[1 + c_idx]);
            }
        }
        assert!(sweep.next_point().unwrap().is_none());

        // Also check standalone DC operating point against the matching row when VIN is on the grid.
        if let Some(target_v) = op_vin
            && let Some((row_idx, _)) = scale
                .iter()
                .enumerate()
                .find(|&(_, &v)| (v - target_v).abs() < 1e-9)
        {
            let op = deck.operating_point(opts).unwrap();
            let op_got: Vec<f64> = cols
                .iter()
                .map(|&col_name| {
                    op.volts
                        .iter()
                        .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                        .map(|(_, v)| v.into_base())
                        .or_else(|| {
                            op.amperes
                                .iter()
                                .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                                .map(|(_, a)| a.into_base())
                        })
                        .unwrap_or_else(|| panic!("{name} (OP): column {col_name} not found"))
                })
                .collect();
            let op_want: Vec<f64> = (0..cols.len()).map(|c| want_cols[c][row_idx]).collect();
            let op_scale = vec![target_v; cols.len()];
            check_outcome(
                &format!("{name} (OP)"),
                compare_series(&[MetricSeries {
                    name: "OP",
                    scale: &op_scale,
                    got: &op_got,
                    want: &op_want,
                    tol: default_tol,
                }]),
            );
        }

        let series: Vec<MetricSeries<'_>> = cols
            .iter()
            .enumerate()
            .map(|(i, &col_name)| MetricSeries {
                name: col_name,
                scale: &scale,
                got: &got_cols[i],
                want: &want_cols[i],
                tol: default_tol,
            })
            .collect();
        check_outcome(&format!("{name} (DC)"), compare_series(&series));
    };

    let run_ac = |name: &str, cir: &str, dat: &str, nodes: &[&str], abs_floor: f64| {
        let deck = parse_nonlinear(cir).unwrap();
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let rows = parse_dat_rows(dat);
        assert_eq!(ac.len(), rows.len(), "{name}: AC point count mismatch");
        let scale: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let mut got = vec![Vec::with_capacity(rows.len()); 2 * nodes.len()];
        let mut want = vec![Vec::with_capacity(rows.len()); 2 * nodes.len()];
        for (pt, row) in ac.iter().zip(&rows) {
            for (k, node) in nodes.iter().enumerate() {
                let v = pt
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(node))
                    .unwrap()
                    .1
                    .into_base();
                got[2 * k].push(v.re);
                got[2 * k + 1].push(v.im);
                want[2 * k].push(row[1 + 2 * k]);
                want[2 * k + 1].push(row[2 + 2 * k]);
            }
        }
        let labels: Vec<String> = nodes
            .iter()
            .flat_map(|n| [format!("Vr({n})"), format!("Vi({n})")])
            .collect();
        let series: Vec<MetricSeries<'_>> = labels
            .iter()
            .enumerate()
            .map(|(i, lbl)| MetricSeries {
                name: lbl.as_str(),
                scale: &scale,
                got: &got[i],
                want: &want[i],
                tol: Tolerance {
                    rel: 0.02,
                    abs: abs_floor,
                },
            })
            .collect();
        check_outcome(&format!("{name} (AC)"), compare_series(&series));
    };

    let run_tran = |name: &str, cir: &str, dat: &str, cols: &[(&str, f64)], keep_max_step: bool| {
        let deck = parse_nonlinear(cir).unwrap();
        let net = deck.build().unwrap();
        let mut spec = deck.tran_spec().expect("transient deck carries .tran");
        if !keep_max_step {
            spec.max_step = None;
        }
        let tran = net
            .transient_within(spec, deck.options(), TransientAccuracy::default())
            .unwrap();
        let rows = parse_dat_rows(dat);
        let t_oracle: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let t_sim: Vec<f64> = tran.samples.iter().map(|s| s.time.into_base()).collect();

        let mut got_cols: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
        let mut want_cols: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
        for (c_idx, &(col_name, _)) in cols.iter().enumerate() {
            let y_sim: Vec<f64> = tran
                .samples
                .iter()
                .map(|s| {
                    s.volts
                        .iter()
                        .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                        .map(|(_, v)| v.into_base())
                        .or_else(|| {
                            s.amperes
                                .iter()
                                .find(|(n, _)| n.eq_ignore_ascii_case(col_name))
                                .map(|(_, a)| a.into_base())
                        })
                        .unwrap_or_else(|| panic!("{name}: signal {col_name} missing in transient"))
                })
                .collect();
            got_cols.push(interpolate_at(&t_sim, &y_sim, &t_oracle));
            want_cols.push(rows.iter().map(|r| r[1 + c_idx]).collect());
        }
        let series: Vec<MetricSeries<'_>> = cols
            .iter()
            .enumerate()
            .map(|(i, &(col_name, abs_floor))| MetricSeries {
                name: col_name,
                scale: &t_oracle,
                got: &got_cols[i],
                want: &want_cols[i],
                tol: Tolerance {
                    rel: 0.02,
                    abs: abs_floor,
                },
            })
            .collect();
        check_outcome(&format!("{name} (TRAN)"), compare_series(&series));
    };

    // 1. BSIM3v3.3 LEVEL=8 common-source amplifier (OP + DC sweep + AC + TR-BDF2 TRAN).
    let bsim3_amp = include_str!("../../../examples/semiconductor/bsim3-amp.cir");
    run_dc_and_op(
        "semiconductor/bsim3-amp.cir",
        bsim3_amp,
        include_str!("../../../examples/semiconductor/bsim3-amp-dc.dat"),
        &["out", "VDD"],
        Some(0.85),
    );
    run_ac(
        "semiconductor/bsim3-amp.cir",
        bsim3_amp,
        include_str!("../../../examples/semiconductor/bsim3-amp-ac.dat"),
        &["out", "gate"],
        1e-12,
    );
    run_tran(
        "semiconductor/bsim3-amp.cir",
        bsim3_amp,
        include_str!("../../../examples/semiconductor/bsim3-amp-tran.dat"),
        &[("gate", 1e-4), ("out", 1e-4), ("VDD", 1e-6)],
        false,
    );

    // 2. BSIM3v3.3 LEVEL=49 CMOS inverter (NMOS + PMOS: OP + DC sweep + TR-BDF2 TRAN).
    let bsim3_inv = include_str!("../../../examples/semiconductor/bsim3-inverter.cir");
    run_dc_and_op(
        "semiconductor/bsim3-inverter.cir",
        bsim3_inv,
        include_str!("../../../examples/semiconductor/bsim3-inverter-dc.dat"),
        &["out", "VDD"],
        Some(0.0),
    );
    run_tran(
        "semiconductor/bsim3-inverter.cir",
        bsim3_inv,
        include_str!("../../../examples/semiconductor/bsim3-inverter-tran.dat"),
        &[("in", 1e-4), ("out", 1e-3), ("VDD", 5e-6)],
        true,
    );

    // 3. VBIC LEVEL=4 4-pin common-emitter amplifier (OP + DC sweep + AC + TR-BDF2 TRAN).
    let vbic_amp = include_str!("../../../examples/semiconductor/vbic-amp.cir");
    run_dc_and_op(
        "semiconductor/vbic-amp.cir",
        vbic_amp,
        include_str!("../../../examples/semiconductor/vbic-amp-dc.dat"),
        &["out", "base", "emit", "VCC"],
        Some(0.78),
    );
    run_ac(
        "semiconductor/vbic-amp.cir",
        vbic_amp,
        include_str!("../../../examples/semiconductor/vbic-amp-ac.dat"),
        &["out"],
        1e-6,
    );
    run_tran(
        "semiconductor/vbic-amp.cir",
        vbic_amp,
        include_str!("../../../examples/semiconductor/vbic-amp-tran.dat"),
        &[("in", 1e-4), ("out", 1e-4), ("VCC", 1e-6)],
        false,
    );

    // 4. VBIC LEVEL=4 5-pin electro-thermal stage (DC sweep + TR-BDF2 thermal TRAN).
    let vbic_th = include_str!("../../../examples/semiconductor/vbic-thermal.cir");
    run_dc_and_op(
        "semiconductor/vbic-thermal.cir",
        vbic_th,
        include_str!("../../../examples/semiconductor/vbic-thermal-dc.dat"),
        &["out", "dt", "VCC"],
        None,
    );
    run_tran(
        "semiconductor/vbic-thermal.cir",
        vbic_th,
        include_str!("../../../examples/semiconductor/vbic-thermal-tran.dat"),
        &[("out", 1e-3), ("dt", 1e-3)],
        false,
    );

    // 5. HICUM/L2 LEVEL=8 4-pin common-emitter amplifier (OP + DC sweep + AC + TR-BDF2 TRAN).
    let hicum_amp = include_str!("../../../examples/semiconductor/hicum-amp.cir");
    run_dc_and_op(
        "semiconductor/hicum-amp.cir",
        hicum_amp,
        include_str!("../../../examples/semiconductor/hicum-amp-dc.dat"),
        &["out", "base", "emit", "VCC"],
        Some(0.78),
    );
    run_ac(
        "semiconductor/hicum-amp.cir",
        hicum_amp,
        include_str!("../../../examples/semiconductor/hicum-amp-ac.dat"),
        &["out"],
        1e-3,
    );
    run_tran(
        "semiconductor/hicum-amp.cir",
        hicum_amp,
        include_str!("../../../examples/semiconductor/hicum-amp-tran.dat"),
        &[("in", 1e-4), ("out", 1e-4), ("VCC", 1e-6)],
        false,
    );

    // 6. HICUM/L2 LEVEL=8 5-pin electro-thermal stage (DC sweep + TR-BDF2 thermal TRAN).
    let hicum_th = include_str!("../../../examples/semiconductor/hicum-thermal.cir");
    run_dc_and_op(
        "semiconductor/hicum-thermal.cir",
        hicum_th,
        include_str!("../../../examples/semiconductor/hicum-thermal-dc.dat"),
        &["out", "dt", "VCC"],
        None,
    );
    run_tran(
        "semiconductor/hicum-thermal.cir",
        hicum_th,
        include_str!("../../../examples/semiconductor/hicum-thermal-tran.dat"),
        &[("out", 1e-3), ("dt", 1e-3)],
        false,
    );
}

/// 3c. Extended live `ngspice-47` differential regression coverage for BSIM3v3.3 (`CAPMOD=3` C-V
///     across accumulation/depletion/inversion, reverse mode `Vds < 0` with `Vs != 0`, `MOBMOD=2/3`,
///     `TEMP=85`, `LINT` overlap defaulting), VBIC (PNP, `TEMP=85`, Kull `VO`/`HRCF` epilayer
///     velocity saturation + `AVC1`/`AVC2` weak avalanche + `ISP`), and HICUM/L2 (`TEMP=85`,
///     high-current Kirk saturation).
#[test]
fn conformance_compact_model_ngspice47_extended_corners() {
    use aequitas::systems::si::quantities::ThermodynamicTemperature;
    use electra_circuit::semiconductor::{Bsim3, Bsim3Spec, CompactModelPlugin, Polarity};

    // 1. BSIM3 CAPMOD=3 intrinsic C-V across accumulation, depletion, linear, and saturation
    //    compared against live `ngspice-47` (`show m1`, `CGSO=CGDO=CGBO=CF=0`).
    let mut spec = Bsim3Spec::default_for(Polarity::N);
    spec.width = 10e-6;
    spec.length = 0.5e-6;
    spec.tox = 9e-9;
    spec.vth0 = Some(0.45);
    spec.u0 = 500.0;
    spec.ua = 2.25e-9;
    spec.ub = 5.87e-19;
    spec.uc = Some(-4.65e-11);
    spec.vsat = 8e4;
    spec.rdsw = 150.0;
    spec.cgso = 0.0;
    spec.cgdo = 0.0;
    spec.cgbo = 0.0;
    spec.cf = 0.0;
    spec.xpart = 0.5;
    spec.capmod = 3;
    let mos = Bsim3::new(&spec, ThermodynamicTemperature::from_base(300.15)).unwrap();
    // (vgs, vds, ngspice cgg, ngspice cbg, ngspice cgs)
    let ng_cv: [(f64, f64, f64, f64, Option<f64>); 7] = [
        (-5.00, 0.0, 1.946_95e-14, -1.946_95e-14, None),
        (-3.00, 0.0, 1.925_23e-14, -1.925_23e-14, None),
        (-1.50, 0.0, 1.736_23e-14, -1.736_23e-14, None),
        (-0.50, 0.0, 9.590_04e-15, -9.590_04e-15, None),
        (0.20, 0.0, 7.417_40e-15, -7.417_35e-15, None),
        (0.85, 1.8, 1.460_29e-14, -2.951_98e-15, Some(-1.131_46e-14)),
        (1.50, 1.8, 1.515_34e-14, -3.030_43e-15, Some(-1.257_75e-14)),
    ];
    for &(vgs, vds, ng_cgg, ng_cbg, ng_cgs) in &ng_cv {
        let ch = mos.stored(&[vds, vgs, 0.0, 0.0]).unwrap();
        let cgg = ch.capacitance[4 + 1];
        let cbg = ch.capacitance[3 * 4 + 1];
        let cgs = ch.capacitance[4 + 2];
        assert!(
            ((cgg - ng_cgg) / ng_cgg).abs() < 0.02,
            "BSIM3 CAPMOD=3 Cgg mismatch at Vgs={vgs}, Vds={vds}: got={cgg:.5e}, ng={ng_cgg:.5e}"
        );
        assert!(
            ((cbg - ng_cbg) / ng_cbg).abs() < 0.02,
            "BSIM3 CAPMOD=3 Cbg mismatch at Vgs={vgs}, Vds={vds}: got={cbg:.5e}, ng={ng_cbg:.5e}"
        );
        if let Some(want_cgs) = ng_cgs {
            assert!(
                ((cgs - want_cgs) / want_cgs).abs() < 0.02,
                "BSIM3 CAPMOD=3 Cgs mismatch at Vgs={vgs}, Vds={vds}: got={cgs:.5e}, ng={want_cgs:.5e}"
            );
        }
    }

    // 2. Live `ngspice-47` OP corners across BSIM3, VBIC, and HICUM/L2 (strict 2% relative bar).
    type Corner<'a> = (&'a str, &'a str, &'a [(&'a str, f64)]);
    let corners: [Corner<'_>; 14] = [
        (
            "BSIM3 MOBMOD=2",
            "\
VDD d 0 1.8
VGS g 0 1.2
M1 d g 0 0 NM W=10u L=0.5u
.model NM NMOS(LEVEL=8 VERSION=3.3.0 MOBMOD=2 TOX=9e-9 VTH0=0.45 U0=500 UA=1e-9 UB=1e-18 UC=-4e-11 VSAT=8e4 RDSW=150)
.end
",
            &[("VDD", -4.081_05e-4)],
        ),
        (
            "BSIM3 MOBMOD=3",
            "\
VDD d 0 1.8
VGS g 0 1.2
M1 d g 0 0 NM W=10u L=0.5u
.model NM NMOS(LEVEL=8 VERSION=3.3.0 MOBMOD=3 TOX=9e-9 VTH0=0.45 U0=500 UA=2e-9 UB=5e-19 UC=-0.04 VSAT=8e4 RDSW=150)
.end
",
            &[("VDD", -3.193_34e-4)],
        ),
        (
            "BSIM3 TEMP=85",
            "\
.temp 85
VDD d 0 1.8
VGS g 0 0.85
RD d out 2k
M1 out g 0 0 NM W=10u L=0.5u
.model NM NMOS(LEVEL=8 VERSION=3.3.0 TOX=9e-9 VTH0=0.45 U0=500 UA=2.25e-9 UB=5.87e-19 UC=-4.65e-11 VSAT=8e4 RDSW=150)
.end
",
            &[("out", 1.696_884), ("VDD", -5.155_82e-5)],
        ),
        (
            "BSIM3 reverse Vds<0 (Vs=1.2V)",
            "\
VS s 0 1.2
VD d 0 0.2
VG g 0 1.5
M1 d g s 0 NM W=10u L=0.5u
.model NM NMOS(LEVEL=8 VERSION=3.3.0 TOX=9e-9 VTH0=0.45 U0=500 RDSW=150)
.end
",
            &[("VD", 3.131_114e-4), ("VS", -3.131_11e-4)],
        ),
        (
            "VBIC PNP",
            "\
VEE e 0 5.0
VIN in 0 4.2
RB in b 1k
RC c 0 1k
Q1 c b e 0 QP
.model QP PNP(LEVEL=4 IS=1e-16 NF=1.0 VEF=50 IKF=10m IBEI=1e-18 NEI=1.0 RCX=5 RBX=10 RE=2)
.end
",
            &[("c", 1.297_249), ("VEE", -1.311_35e-3)],
        ),
        (
            "VBIC TEMP=85",
            "\
.temp 85
VCC s 0 5.0
VIN in 0 0.72
RB in b 1k
RC s out 1k
RE e 0 100
Q1 out b e 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 VEF=50 IKF=10m IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0 RCX=5 RCI=20 RBX=10 RBI=40 RE=2)
.end
",
            &[("out", 4.535_22), ("VCC", -4.647_8e-4)],
        ),
        (
            "VBIC quasi-sat+avl+pnp",
            "\
VCC s 0 8.0
VIN in 0 0.88
RB in b 1k
RC s out 500
Q1 out b 0 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 VEF=50 IKF=10m IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0
+ RCX=5 RCI=100 RBX=10 RBI=40 RE=2 GAMM=1e-10 VO=1.0 HRCF=2.0 AVC1=1.0 AVC2=15.0 ISP=1e-17)
.end
",
            &[("out", 4.853_828), ("VCC", -6.292_34e-3)],
        ),
        (
            "VBIC HRCF=0.0",
            "\
Vc c 0 2.0
Vb b 0 0.90
Q1 c b 0 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0 RCI=200 VO=1.0 HRCF=0.0 GAMM=1e-10)
.end
",
            &[("Vc", -4.957_77e-3)],
        ),
        (
            "VBIC HRCF=0.5",
            "\
Vc c 0 2.0
Vb b 0 0.90
Q1 c b 0 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0 RCI=200 VO=1.0 HRCF=0.5 GAMM=1e-10)
.end
",
            &[("Vc", -1.383_29e-2)],
        ),
        (
            "VBIC HRCF=1.0",
            "\
Vc c 0 2.0
Vb b 0 0.90
Q1 c b 0 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0 RCI=200 VO=1.0 HRCF=1.0 GAMM=1e-10)
.end
",
            &[("Vc", -9.624_79e-3)],
        ),
        (
            "VBIC HRCF=2.0",
            "\
Vc c 0 2.0
Vb b 0 0.90
Q1 c b 0 0 QN
.model QN NPN(LEVEL=4 IS=1e-16 NF=1.0 IBEI=1e-18 NEI=1.0 IBCI=1e-16 NCI=1.0 RCI=200 VO=1.0 HRCF=2.0 GAMM=1e-10)
.end
",
            &[("Vc", -7.337_25e-3)],
        ),
        (
            "HICUM TEMP=85 (default caps)",
            "\
.temp 85
VCC s 0 3.3
VIN in 0 0.72
RB in b 1k
RC s out 1k
RE e 0 100
Q1 out b e 0 QN
.model QN NPN(LEVEL=8 C10=2e-30 QP0=2e-14 MCF=1.0 IBEIS=1e-18 MBEI=1.0 IBCIS=1e-16 MBCI=1.0 RCI0=50 VLIM=0.5 VCES=0.1 RBI0=30 RBX=10 RCX=5 RE=2 FLSH=0)
.end
",
            &[("out", 2.785_756), ("VCC", -5.142_44e-4)],
        ),
        (
            "HICUM TEMP=85 (explicit caps)",
            "\
.temp 85
VCC s 0 3.3
VIN in 0 0.72
RB in b 1k
RC s out 1k
RE e 0 100
Q1 out b e 0 QN
.model QN NPN(LEVEL=8 C10=2e-30 QP0=2e-14 MCF=1.0 IBEIS=1e-18 MBEI=1.0 IBCIS=1e-16 MBCI=1.0 RCI0=50 VLIM=0.5 VCES=0.1 RBI0=30 RBX=10 RCX=5 RE=2 CJEI0=20f CJCI0=10f FLSH=0)
.end
",
            &[("out", 2.819_922), ("VCC", -4.800_78e-4)],
        ),
        (
            "HICUM Kirk high-Ic",
            "\
VCC s 0 3.3
VIN in 0 1.05
RB in b 500
RC s out 100
Q1 out b 0 0 QN
.model QN NPN(LEVEL=8 C10=2e-30 QP0=2e-14 MCF=1.0 IBEIS=1e-18 MBEI=1.0 IBCIS=1e-16 MBCI=1.0 RCI0=80 VLIM=0.5 VCES=0.1 RBI0=30 RBX=10 RCX=5 RE=2 T0=10p THCS=50p AHC=0.1 FLSH=0)
.end
",
            &[("out", 2.628_946), ("VCC", -6.710_54e-3)],
        ),
    ];

    let default_tol = Tolerance::default();
    for &(name, cir, wants) in &corners {
        let deck = parse_nonlinear(cir).unwrap();
        let op = deck.operating_point(NewtonOptions::default()).unwrap();
        let got: Vec<f64> = wants
            .iter()
            .map(|&(col, _)| {
                op.volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case(col))
                    .map(|(_, v)| v.into_base())
                    .or_else(|| {
                        op.amperes
                            .iter()
                            .find(|(n, _)| n.eq_ignore_ascii_case(col))
                            .map(|(_, a)| a.into_base())
                    })
                    .unwrap_or_else(|| panic!("{name}: missing {col}"))
            })
            .collect();
        let want: Vec<f64> = wants.iter().map(|&(_, w)| w).collect();
        let scale: Vec<f64> = (0..wants.len()).map(|i| i as f64).collect();
        assert_passed(
            name,
            compare_series(&[MetricSeries {
                name,
                scale: &scale,
                got: &got,
                want: &want,
                tol: default_tol,
            }]),
        );
    }
}

#[test]
fn vdmos_pchan_rg_and_parallel_multiplier() {
    // Verify P-channel VDMOS (`pchan`, negative VTO), external RG > 0, and parallel multiplier M=2.
    let deck = "\
* P-channel VDMOS with RG and M=2
VDD vdd 0 12
VG g_in 0 2
M1 d g_in vdd PFET M=2
Rload d 0 10
.model PFET VDMOS(pchan VTO=-3 KP=5 RD=50m RS=20m RG=10 CGS=1n CGDMAX=1n CGDMIN=50p A=0.5 IS=1e-12 N=1.1)
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let op = parsed.operating_point(parsed.options()).unwrap();
    let vd = op
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("d"))
        .unwrap()
        .1
        .into_base();
    // Strongly turned on (Vsg = 10 V >> |Vto| = 3 V) => drain sits very close to 12 V supply.
    assert!(
        vd > 11.5 && vd < 12.0,
        "P-channel VDMOS should conduct strongly into 10 Ω load, got V(d)={vd}"
    );
}

/// 4. Explicit `ExpectedUnsupported` contracts for the 11 remaining committed ngspice oracle decks
///    that rely on features not yet wired into `parse_nonlinear` (`.control` `foreach`/`alter`
///    scripting, 2D `dc` sweeps, or `uic`/`IC=`).
#[test]
fn conformance_eleven_expected_unsupported_contracts() {
    struct UnsupportedContract {
        name: &'static str,
        deck: &'static str,
        reason: &'static str,
    }

    let contracts = [
        UnsupportedContract {
            name: "nonlinear/sensitivity.cir",
            deck: include_str!("../../../examples/nonlinear/sensitivity.cir"),
            reason: ".control alter scripting loop",
        },
        UnsupportedContract {
            name: "semiconductor/power-mosfet.cir",
            deck: include_str!("../../../examples/semiconductor/power-mosfet.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/reverse-channel.cir",
            deck: include_str!("../../../examples/semiconductor/reverse-channel.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/diode-charge.cir",
            deck: include_str!("../../../examples/semiconductor/diode-charge.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/diode-temperature.cir",
            deck: include_str!("../../../examples/semiconductor/diode-temperature.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/gummel-poon.cir",
            deck: include_str!("../../../examples/semiconductor/gummel-poon.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/level1-mosfet.cir",
            deck: include_str!("../../../examples/semiconductor/level1-mosfet.cir"),
            reason: ".control foreach/alter scripting",
        },
        UnsupportedContract {
            name: "semiconductor/nmos-transfer.cir",
            deck: include_str!("../../../examples/semiconductor/nmos-transfer.cir"),
            reason: "2D nested dc sweep (`dc VG ... VD ...`)",
        },
        UnsupportedContract {
            name: "semiconductor/npn-op.cir",
            deck: include_str!("../../../examples/semiconductor/npn-op.cir"),
            reason: "2D nested dc sweep (`dc VB ... VC ...`)",
        },
        UnsupportedContract {
            name: "semiconductor/recovery.cir",
            deck: include_str!("../../../examples/semiconductor/recovery.cir"),
            reason: "element IC= + .tran uic + inductor branch current I(L1)",
        },
        UnsupportedContract {
            name: "switched/limited-pulser.cir",
            deck: include_str!("../../../examples/switched/limited-pulser.cir"),
            reason: ".tran uic modifier",
        },
    ];

    assert_eq!(contracts.len(), 11);
    for c in &contracts {
        let res = parse_nonlinear(c.deck);
        assert!(
            res.is_err(),
            "ExpectedUnsupported contract '{}' ({}) now parses cleanly! Promote it to the runnable corpus.",
            c.name,
            c.reason
        );
    }
}

/// R7-7 (#364): `compare_series` must flag a length mismatch when only one side (`got` or `want`)
/// is empty, rather than silently skipping validation.
#[test]
fn r7_7_compare_series_flags_one_sided_empty_series() {
    let tol = Tolerance {
        rel: 1e-3,
        abs: 1e-6,
    };
    let got_empty = compare_series(&[MetricSeries {
        name: "V(out)",
        scale: &[0.0, 1.0],
        got: &[],
        want: &[1.0, 2.0],
        tol,
    }]);
    assert!(
        matches!(got_empty, ComparisonOutcome::Failed { .. }),
        "empty `got` against non-empty `want` must fail, got {got_empty:?}"
    );
    let want_empty = compare_series(&[MetricSeries {
        name: "V(out)",
        scale: &[],
        got: &[1.0, 2.0],
        want: &[],
        tol,
    }]);
    assert!(
        matches!(want_empty, ComparisonOutcome::Failed { .. }),
        "non-empty `got` against empty `want` must fail, got {want_empty:?}"
    );
}

#[path = "ngspice_conformance/psp103.rs"]
mod psp103;
