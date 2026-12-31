//! Comprehensive verification of Workstream 5: B12, discrete-time timing-loop optimization,
//! continuous-time Tian/Middlebrook small-signal loop gain (analytic + live ngspice-47 oracle),
//! stability margins, and Type-I/II/III compensator synthesis & MNA verification.
use electra_ac::{AmplitudeLevel, Complex64, Decibel, Frequency, LogSweep, Neper};
use electra_circuit::components::OpAmpMacro;
use electra_circuit::nonlinear::{
    AcExcitation, LoopGainPoint, LoopInjectionMethod, LoopMarginLimits, LoopProbeSpec,
    NewtonOptions, NonlinearCircuit, compute_stability_margins,
};
use electra_circuit::optimize::{
    CompensatorComponents, CompensatorKind, CompensatorTarget, PlantModel, PreferredSeries,
    synthesize_compensator,
};
use electra_circuit::transient::circuit::qualify::Correction;
use electra_circuit::transient::{
    Capacitance, Condition, Inductance, LinearMode, Pattern, Stage, Start, Time, TimingOptions,
};
use electra_circuit::{Dimensionless, ElectricPotential, ElectricalImpedance, parse};
use std::f64::consts::{PI, TAU};
use std::process::Command;

fn hz(v: f64) -> Frequency {
    Frequency::from_base(v)
}
fn khz(v: f64) -> Frequency {
    Frequency::from_base(v * 1e3)
}
fn mhz(v: f64) -> Frequency {
    Frequency::from_base(v * 1e6)
}
fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn henry(v: f64) -> Inductance {
    Inductance::from_base(v)
}
fn sec(v: f64) -> Time {
    Time::from_base(v)
}
fn amp_db(db: f64) -> AmplitudeLevel {
    AmplitudeLevel::from_unit::<Neper>(db * (std::f64::consts::LN_10 / 20.0))
}
fn to_db(level: AmplitudeLevel) -> f64 {
    level.square_law_power().in_unit::<Decibel>()
}
fn log_freqs(f0: Frequency, f1: Frequency, n: u32) -> Vec<Frequency> {
    LogSweep::new(f0, f1, n)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap()
}

#[test]
fn b12_zero_dim_correction_returns_none() {
    let empty: Correction<0> = Correction {
        effect: [],
        gain: [],
    };
    assert_eq!(empty.largest_part(), None);
    assert_eq!(empty.optimal_part(), None);
    assert_eq!(empty.largest_part_delayed(0), None);
    assert_eq!(empty.largest_part_delayed(2), None);
    assert_eq!(empty.max_delay(0.5), None);
    assert_eq!(empty.noise_rms(0.5, []), None);
    assert_eq!(empty.robust_margin(0.5, 0, &[]), None);
    assert!(empty.rest(0.5).is_infinite());
    assert!(empty.rest_delayed(0.5, 1).is_infinite());
}

#[test]
fn timed_effect_matrix_extracts_square_slopes_and_rejects_nonsquare() {
    // Simple 1-state integrator x' = 1, solve x(u0) = 1.0 -> u0 = 1.0, slope = 1.0.
    let mode = LinearMode::<1>::new([[0.]], [1.]).unwrap();
    let stages = [Stage::<1, 1>::free(&mode, 0)];
    let pattern = Pattern {
        stages: &stages,
        start: Start::Given([0.]),
    };
    let cond = [Condition {
        after: 1,
        weight: [1.],
        offset: -1.,
        scale: 1.,
    }];
    let timed = pattern
        .solve(
            &cond,
            [sec(0.5)],
            TimingOptions {
                tolerance: 1e-12,
                iterations: 20,
                reach: sec(10.),
            },
        )
        .unwrap();
    let s = timed.effect_matrix().unwrap();
    assert!((s[0][0] - 1.0).abs() < 1e-12);

    // Under-constrained (0 conditions for 1 unknown) -> None.
    let under = pattern
        .solve(
            &[],
            [sec(0.5)],
            TimingOptions {
                tolerance: 1e-12,
                iterations: 20,
                reach: sec(10.),
            },
        )
        .unwrap();
    assert_eq!(under.effect_matrix(), None);
}

#[test]
fn discrete_optimal_part_exact_minimax_for_real_and_complex_eigenvalues() {
    // 1. Distinct real eigenvalues lambda = 1.0 and 3.0 -> p* = 2/(1+3) = 0.5, rho* = 0.5.
    let c_real = Correction {
        effect: [[1.0, 0.0], [0.0, 3.0]],
        gain: [[1.0, 0.0], [0.0, 1.0]],
    };
    let opt = c_real.optimal_part().unwrap();
    assert!((opt.part - 0.5).abs() < 1e-12, "opt={opt:?}");
    assert!((opt.spectral_radius - 0.5).abs() < 1e-12);
    assert!((opt.largest_part - 2.0 / 3.0).abs() < 1e-12);
    assert!(c_real.rest(opt.part + 1e-4) > opt.spectral_radius);
    assert!(c_real.rest(opt.part - 1e-4) > opt.spectral_radius);

    // 2. Complex conjugate pair lambda = 2 ± j*1 -> p* = a/(a^2+b^2) = 2/5 = 0.4, rho* = 1/sqrt(5).
    let c_cplx = Correction {
        effect: [[2.0, -1.0], [1.0, 2.0]],
        gain: [[1.0, 0.0], [0.0, 1.0]],
    };
    let opt_c = c_cplx.optimal_part().unwrap();
    assert!((opt_c.part - 0.4).abs() < 1e-12, "opt_c={opt_c:?}");
    assert!((opt_c.spectral_radius - (5.0_f64).sqrt().recip()).abs() < 1e-12);
    assert!(c_cplx.rest(opt_c.part + 1e-4) > opt_c.spectral_radius);
    assert!(c_cplx.rest(opt_c.part - 1e-4) > opt_c.spectral_radius);
}

#[test]
fn discrete_regularized_noise_weighted_and_lyapunov_noise_rms() {
    // Coupled 2x2 sensitivity with strongly mixed physical scales (e.g. V/ns and A/ns).
    let s = [[2.0e6, 0.5e6], [0.3e3, 1.2e3]];
    let exact = Correction::regularized(s, 0.0).unwrap();
    assert!(exact.rest(1.0) < 1e-12, "exact inverse should be deadbeat");

    // Tikhonov regularization lambda > 0 via Cholesky stays strictly stable and well-conditioned.
    let reg = Correction::regularized([[1.0, 0.99], [0.99, 1.0]], 0.05).unwrap();
    let opt = reg.optimal_part().unwrap();
    assert!(opt.spectral_radius < 1.0);

    // Noise-weighted synthesis handles mixed units cleanly.
    let nw = Correction::noise_weighted(s, [1e-3, 1e-6], [1e-9, 1e-9], 0.01).unwrap();
    assert!(nw.optimal_part().unwrap().spectral_radius < 1.0);

    // Scalar Lyapunov check: P = p/(2 - p) * sigma^2.
    let c1 = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    for p in [0.2, 0.5, 1.0, 1.5] {
        let np = c1.noise_rms(p, [0.05]).unwrap();
        let want_rms = 0.05 * (p / (2.0 - p)).sqrt();
        assert!(
            (np.timing_rms[0] - want_rms).abs() < 1e-12,
            "p={p} got={} want={want_rms}",
            np.timing_rms[0]
        );
    }

    // 2x2 Lyapunov residual check: P == A P A^T + Q to < 1e-12.
    let c2 = Correction {
        effect: [[1.0, 0.4], [-0.2, 1.5]],
        gain: [[0.8, -0.15], [0.1, 0.6]],
    };
    let part = 0.7;
    let sigma = [0.02, 0.05];
    let np2 = c2.noise_rms(part, sigma).unwrap();
    let p_mat = np2.timing_covariance;
    // Compute A = I - p K S, B = -p K, Q = B Sigma B^T.
    let mut a = [[0.0; 2]; 2];
    let mut q = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let ks: f64 = (0..2).map(|k| c2.gain[i][k] * c2.effect[k][j]).sum();
            a[i][j] = f64::from(u8::from(i == j)) - part * ks;
            q[i][j] = (0..2)
                .map(|k| (-part * c2.gain[i][k]) * sigma[k] * sigma[k] * (-part * c2.gain[j][k]))
                .sum();
        }
    }
    for i in 0..2 {
        for j in 0..2 {
            let mut ap_at = 0.0;
            for k in 0..2 {
                for l in 0..2 {
                    ap_at += a[i][k] * p_mat[k][l] * a[j][l];
                }
            }
            let resid = (p_mat[i][j] - (ap_at + q[i][j])).abs();
            assert!(resid < 1e-12, "Lyapunov residual ({i},{j}) = {resid}");
        }
    }
}

#[test]
fn discrete_delayed_loop_stability_max_delay_and_robust_margin() {
    let c1 = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    // Exact delayed stability ceilings: d=0 -> 2, d=1 -> 1, d=2 -> (sqrt(5)-1)/2.
    assert!((c1.largest_part_delayed(0).unwrap() - 2.0).abs() < 1e-12);
    assert!((c1.largest_part_delayed(1).unwrap() - 1.0).abs() < 1e-12);
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    assert!((c1.largest_part_delayed(2).unwrap() - golden).abs() < 1e-12);

    // Check max_delay(0.5): d=2 has bound 0.618 > 0.5, d=3 has bound 2*sin(pi/14)=0.445 < 0.5 -> max_delay == 2!
    let md = c1.max_delay(0.5).unwrap();
    assert_eq!(md, 2);
    assert!(c1.rest_delayed(0.5, md) < 1.0);
    assert!(c1.rest_delayed(0.5, md + 1) >= 1.0);

    // 2x2 robust_margin with stable nominal and one unstable corner plant.
    let c2 = Correction::regularized([[1.0, 0.3], [-0.2, 1.0]], 0.0).unwrap();
    let corners = [
        [[1.2, 0.36], [-0.24, 1.2]], // +20% gain corner (still stable at p=0.5, d=1)
        [[2.5, 0.75], [-0.50, 2.5]], // +150% gain corner (unstable at p=0.5, d=1 since 0.5*2.5=1.25 > 1!)
    ];
    let rm = c2.robust_margin(0.5, 1, &corners).unwrap();
    assert!(rm.nominal_rest < 1.0);
    assert!(!rm.all_corners_stable);
    assert_eq!(rm.worst_corner_index, Some(1));
    assert!(rm.worst_corner_rest > 1.0);
    assert!(rm.h_inf_gain > 0.0 && rm.h_inf_gain.is_finite());
    assert!(rm.additive_margin > 0.0 && rm.additive_margin.is_finite());
    assert!(rm.peak_sensitivity >= 1.0);

    let audit = c2.audit(0.5, 1, &corners, Some([1e-3, 1e-3]));
    assert_eq!(audit.dimension, 2);
    assert!(audit.max_timing_rms.unwrap() > 0.0);
}

#[test]
fn small_signal_loop_gain_tian_middlebrook_analytic_and_live_ngspice47() {
    // Bilateral Miller-capacitance inverting op-amp feedback circuit:
    //   Op-amp: A0 = 1e4, f_p1 = 100 Hz (Rp=1meg, Cp=1.5915494309189535n), Rin=10k, Rout=200
    //   Feedback: Rf=10k || Cf=10p, R1=1k, RL=2k
    //   Loop probe: Vprobe (0 V) between out_ext (+) and out_int (-)
    let cp = 1.0 / (TAU * 100.0 * 1e6);
    let deck = format!(
        "\
* Bilateral Miller-capacitance feedback loop
Vref ref 0 DC 0
Rin fb 0 10k
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_drv 0 pole 0 1
Rout out_drv out_int 200
Vprobe out_ext out_int 0
Rf out_ext fb 10k
Cf out_ext fb 10p
R1 fb ref 1k
RL out_ext 0 2k
"
    );
    let nl = NonlinearCircuit::new(parse(&deck).unwrap());
    // Intentionally set a non-zero AC excitation on Vref to verify loop_gain clears work.rhs!
    let ss = nl
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source(
            "Vref",
            AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(5.0, -3.0))),
        )
        .unwrap();

    let freqs = log_freqs(hz(10.0), mhz(10.0), 37);
    let tian_pts = ss
        .loop_gain(&LoopProbeSpec::new("Vprobe"), freqs.iter().copied())
        .unwrap();
    let mb_pts = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Middlebrook),
            freqs.iter().copied(),
        )
        .unwrap();

    // Analytic return ratio of Ebuf (exact closed-form):
    let analytic = |f: f64| -> Complex64 {
        let w = TAU * f;
        let a = Complex64::new(1e4, 0.0) / Complex64::new(1.0, w * 1e6 * cp);
        let zf = Complex64::new(1.0, 0.0) / Complex64::new(1.0 / 10e3, w * 10e-12);
        let zin_tot = 1.0 / (1.0 / 1e3 + 1.0 / 10e3);
        let z_load = Complex64::new(1.0, 0.0)
            / (Complex64::new(1.0 / 2e3, 0.0) + Complex64::new(1.0, 0.0) / (zf + zin_tot));
        let v_out = z_load / (z_load + 200.0);
        let v_fb = v_out * zin_tot / (zf + zin_tot);
        a * v_fb
    };

    for (pt_t, pt_m) in tian_pts.iter().zip(&mb_pts) {
        let exact = analytic(pt_t.frequency.into_base());
        let err_t = (pt_t.loop_gain - exact).norm() / exact.norm();
        let err_m = (pt_m.loop_gain - exact).norm() / exact.norm();
        assert!(
            err_t < 1e-9,
            "Tian mismatch at f={}: err={err_t}",
            pt_t.frequency.into_base()
        );
        assert!(
            err_m < 1e-9,
            "Middlebrook mismatch at f={}: err={err_m}",
            pt_m.frequency.into_base()
        );
    }

    // Verify Tian is invariant to flipped Vprobe polarity!
    let flipped_deck = deck.replace("Vprobe out_ext out_int 0", "Vprobe out_int out_ext 0");
    let nl_flip = NonlinearCircuit::new(parse(&flipped_deck).unwrap());
    let ss_flip = nl_flip.small_signal(NewtonOptions::default()).unwrap();
    let tian_flip = ss_flip
        .loop_gain(&LoopProbeSpec::new("Vprobe"), freqs.iter().copied())
        .unwrap();
    for (a, b) in tian_pts.iter().zip(&tian_flip) {
        let diff = (a.loop_gain - b.loop_gain).norm() / a.loop_gain.norm();
        assert!(diff < 1e-9, "Tian must be polarity-invariant: diff={diff}");
    }

    // Verify transport_delay rotates phase cleanly and reduces phase margin!
    let m_nodelay = compute_stability_margins(&tian_pts);
    let delayed_pts = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_transport_delay(sec(1.0e-6)),
            freqs.iter().copied(),
        )
        .unwrap();
    let m_delay = compute_stability_margins(&delayed_pts);
    assert!(m_delay.phase_margin_deg.unwrap() < m_nodelay.phase_margin_deg.unwrap());

    // Live ngspice-47 double-injection oracle check (runs whenever ngspice is installed).
    let ngspice_bin = if std::path::Path::new("/opt/homebrew/bin/ngspice").exists() {
        Some("/opt/homebrew/bin/ngspice")
    } else if Command::new("ngspice").arg("--version").output().is_ok() {
        Some("ngspice")
    } else {
        None
    };
    if let Some(bin) = ngspice_bin {
        let dir = std::env::temp_dir().join(format!("electra_tian_ng_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let run_ng = |vac: f64, iac: f64| -> Vec<(f64, Complex64, Complex64)> {
            let cir = dir.join("loop.cir");
            let out = dir.join("out.txt");
            let text = format!(
                "\
* Live ngspice-47 Tian oracle
Rin fb 0 10k
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_drv 0 pole 0 1
Rout out_drv out_int 200
Vprobe out_ext out_int DC 0 AC {vac}
Itest 0 out_ext DC 0 AC {iac}
Rf out_ext fb 10k
Cf out_ext fb 10p
R1 fb 0 1k
RL out_ext 0 2k
.ac dec 3 10 10meg
.control
run
wrdata {} v(out_ext) i(Vprobe)
quit
.endc
.end
",
                out.display()
            );
            std::fs::write(&cir, text).unwrap();
            let status = Command::new(bin)
                .arg("-b")
                .arg(&cir)
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::null())
                .status()
                .unwrap();
            assert!(status.success());
            let raw = std::fs::read_to_string(&out).unwrap();
            raw.lines()
                .filter(|l| !l.trim().is_empty())
                .map(|line| {
                    let v: Vec<f64> = line
                        .split_whitespace()
                        .map(|s| s.parse::<f64>().unwrap())
                        .collect();
                    (v[0], Complex64::new(v[1], v[2]), Complex64::new(v[4], v[5]))
                })
                .collect()
        };
        let rv = run_ng(1.0, 0.0);
        let ri = run_ng(0.0, 1.0);
        let ng_freqs: Vec<Frequency> = rv.iter().map(|&(f, _, _)| hz(f)).collect();
        let el_pts = ss
            .loop_gain(&LoopProbeSpec::new("Vprobe"), ng_freqs)
            .unwrap();
        let one = Complex64::new(1.0, 0.0);
        for (((_, vx_v, ip_v), (_, vx_i, ip_i)), el) in rv.iter().zip(&ri).zip(&el_pts) {
            let det = *ip_i * *vx_v - *vx_i * *ip_v;
            let t_ng = (*vx_v + *ip_i - det * 2.0) / (det * 2.0 - *vx_v - *ip_i + one);
            let rel = (el.loop_gain - t_ng).norm() / t_ng.norm().max(1e-12);
            assert!(
                rel < 1e-5,
                "Electra vs live ngspice-47 mismatch at f={}: rel={rel}",
                el.frequency.into_base()
            );
        }
        let _ = std::fs::remove_dir_all(&dir);

        // Also verify live ngspice-47 on a unilateral single-pole voltage-follower op-amp!
        let dir2 = std::env::temp_dir().join(format!("electra_uni_ng_{}", std::process::id()));
        std::fs::create_dir_all(&dir2).unwrap();
        let uni_deck = format!(
            "\
* Unilateral op-amp voltage follower
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_int 0 pole 0 1
Vprobe fb out_int 0
"
        );
        let nl_u = NonlinearCircuit::new(parse(&uni_deck).unwrap());
        let ss_u = nl_u.small_signal(NewtonOptions::default()).unwrap();
        let run_ng_uni = |vac: f64, iac: f64| -> Vec<(f64, Complex64, Complex64)> {
            let cir = dir2.join("uni.cir");
            let out = dir2.join("out.txt");
            let text = format!(
                "\
* Live ngspice-47 unilateral op-amp oracle
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_int 0 pole 0 1
Vprobe fb out_int DC 0 AC {vac}
Itest 0 fb DC 0 AC {iac}
.ac dec 3 10 10meg
.control
run
wrdata {} v(fb) i(Vprobe)
quit
.endc
.end
",
                out.display()
            );
            std::fs::write(&cir, text).unwrap();
            let status = Command::new(bin)
                .arg("-b")
                .arg(&cir)
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::null())
                .status()
                .unwrap();
            assert!(status.success());
            let raw = std::fs::read_to_string(&out).unwrap();
            raw.lines()
                .filter(|l| !l.trim().is_empty())
                .map(|line| {
                    let v: Vec<f64> = line
                        .split_whitespace()
                        .map(|s| s.parse::<f64>().unwrap())
                        .collect();
                    (v[0], Complex64::new(v[1], v[2]), Complex64::new(v[4], v[5]))
                })
                .collect()
        };
        let rvu = run_ng_uni(1.0, 0.0);
        let riu = run_ng_uni(0.0, 1.0);
        let ng_fu: Vec<Frequency> = rvu.iter().map(|&(f, _, _)| hz(f)).collect();
        let el_u = ss_u
            .loop_gain(&LoopProbeSpec::new("Vprobe"), ng_fu)
            .unwrap();
        for (((_, vx_v, ip_v), (_, vx_i, ip_i)), el) in rvu.iter().zip(&riu).zip(&el_u) {
            let det = *ip_i * *vx_v - *vx_i * *ip_v;
            let t_ng = (*vx_v + *ip_i - det * 2.0) / (det * 2.0 - *vx_v - *ip_i + one);
            let rel = (el.loop_gain - t_ng).norm() / t_ng.norm().max(1e-12);
            assert!(
                rel < 1e-5,
                "Unilateral Electra vs live ngspice-47 mismatch at f={}: rel={rel}",
                el.frequency.into_base()
            );
        }
        let _ = std::fs::remove_dir_all(&dir2);
    }
}

#[test]
fn stability_margins_handles_unstable_unwrapped_phase_and_multi_crossing_delay_margin() {
    // Unstable 3-pole loop: T(s) = 20 / (1 + s/w0)^3 with w0 = 2*pi*1000.
    // Phase crosses -180 deg at w = sqrt(3)*w0 where |T| = 20/8 = 2.5 -> GM = -7.96 dB < 0, PM < 0!
    let w0 = TAU * 1000.0;
    let freqs = log_freqs(hz(10.0), hz(100_000.0), 400);
    let pts: Vec<LoopGainPoint> = freqs
        .iter()
        .map(|&f| {
            let s = Complex64::new(0.0, TAU * f.into_base());
            let denom = (Complex64::new(1.0, 0.0) + s / w0).powi(3);
            LoopGainPoint::from_complex(f, Complex64::new(20.0, 0.0) / denom)
        })
        .collect();
    let m = compute_stability_margins(&pts);
    // Analytic gain crossover: |1 + j w/w0|^3 = 20 -> w_c/w0 = sqrt(20^(2/3) - 1) = 2.5235
    // Phase at w_c = -3 * atan(2.5235) = -205.16 deg -> PM = -25.16 deg (NEGATIVE, NOT +334.8 deg!).
    let want_pm = 180.0 - 3.0 * (20.0_f64.powf(2.0 / 3.0) - 1.0).sqrt().atan().to_degrees();
    let got_pm = m.phase_margin_deg.unwrap();
    assert!(
        (got_pm - want_pm).abs() < 0.2,
        "got={got_pm} want={want_pm}"
    );
    assert!(got_pm < 0.0);

    let want_gm_db = -20.0 * 2.5_f64.log10(); // -7.9588 dB
    let got_gm_db = to_db(m.gain_margin.unwrap());
    assert!(
        (got_gm_db - want_gm_db).abs() < 0.05,
        "got={got_gm_db} want={want_gm_db}"
    );
    assert!(m.delay_margin.unwrap().into_base() < 0.0);

    // Multi-crossing delay margin: verify min_k (PM_k / (2*pi*f_ck)) across multiple gain crossings.
    let multi_pts = vec![
        LoopGainPoint::from_complex(hz(100.0), Complex64::from_polar(2.0, -0.5 * PI)),
        LoopGainPoint::from_complex(hz(1_000.0), Complex64::from_polar(0.5, -0.5 * PI)), // cross ~316 Hz, PM=90 deg
        LoopGainPoint::from_complex(hz(10_000.0), Complex64::from_polar(2.0, -0.75 * PI)), // cross ~3.16 kHz, PM=67.5 deg
        LoopGainPoint::from_complex(hz(100_000.0), Complex64::from_polar(0.5, -0.75 * PI)), // cross ~31.6 kHz, PM=45 deg
    ];
    let mm = compute_stability_margins(&multi_pts);
    assert_eq!(mm.gain_crossings.len(), 3);
    let min_dm = mm
        .gain_crossings
        .iter()
        .map(|&(fc, pm)| pm.to_radians() / (TAU * fc.into_base()))
        .fold(f64::INFINITY, f64::min);
    assert!((mm.delay_margin.unwrap().into_base() - min_dm).abs() < 1e-12);
}

#[test]
fn compensator_eval_matches_opamp_macro_stamp_mna_loop_gain() {
    // Stamp a Type-II compensator with a real finite-GBW / finite-Rout OpAmpMacro in a
    // closed feedback loop (plant = unity buffer -1 -> negative feedback around compensator)
    // and verify SmallSignal::loop_gain matches eval_loop_factor to < 1e-4!
    let oa = OpAmpMacro {
        dc_gain: 1e4,
        gbw: mhz(5.0),
        v_os: volt(0.0),
        r_in: ohm(1e7),
        r_out: ohm(100.0),
        v_rail_pos: volt(12.0),
        v_rail_neg: volt(-12.0),
        ..OpAmpMacro::default()
    };
    let comp =
        CompensatorComponents::type_ii(ohm(10e3), ohm(22e3), farad(10e-9), farad(470e-12)).unwrap();

    // Closed loop: plant is ideal unity-gain buffer (Eplant plant_out 0 comp_out 0 1),
    // series Vprobe between comp_in (+) and plant_out (-).
    // Around the loop: comp_in -> inverting compensator -> comp_out -> Eplant(+1) -> plant_out -> Vprobe -> comp_in.
    // Loop return ratio = -V(comp_out)/V(comp_in) = comp.eval_loop_factor(f, Some(&oa))!
    let deck = "\
Eplant plant_out 0 comp_out 0 1
Vprobe comp_in plant_out 0
";
    let mut nl = NonlinearCircuit::new(parse(deck).unwrap());
    comp.stamp(&mut nl, "COMP", ["comp_in", "0", "comp_out"], &oa)
        .unwrap();
    let ss = nl.small_signal(NewtonOptions::default()).unwrap();

    let freqs = log_freqs(hz(10.0), mhz(1.0), 25);
    let mna_pts = ss
        .loop_gain(&LoopProbeSpec::new("Vprobe"), freqs.iter().copied())
        .unwrap();

    for pt in &mna_pts {
        let model = comp.eval_loop_factor(pt.frequency, Some(&oa));
        let inv = comp.eval_inverting_transfer(pt.frequency, Some(&oa));
        assert!((model + inv).norm() < 1e-15);
        let rel = (pt.loop_gain - model).norm() / model.norm().max(1e-12);
        assert!(
            rel < 1e-4,
            "Compensator MNA vs eval_loop_factor mismatch at f={}: mna={:?} model={:?} rel={rel}",
            pt.frequency.into_base(),
            pt.loop_gain,
            model
        );
    }
}

#[test]
fn compensator_synthesis_type_i_ii_iii_eseries_corners_rhp_and_nyquist() {
    // 1. Type-III synthesis on an underdamped CCM BuckVoltageMode converter with finite GBW
    //    OpAmpMacro and ±20% L/C/load plant corners.
    let buck = PlantModel::BuckVoltageMode {
        v_in: volt(12.0),
        v_ramp: volt(1.0),
        inductance: henry(10e-6),
        capacitance: farad(47e-6),
        esr: ohm(0.015),
        dcr: ohm(0.02),
        load_resistance: ohm(2.0),
        switching_frequency: khz(500.0),
        delay: sec(200e-9),
    };
    let buck_light = PlantModel::BuckVoltageMode {
        v_in: volt(14.0),
        v_ramp: volt(1.0),
        inductance: henry(12e-6),
        capacitance: farad(38e-6),
        esr: ohm(0.01),
        dcr: ohm(0.02),
        load_resistance: ohm(10.0),
        switching_frequency: khz(500.0),
        delay: sec(200e-9),
    };
    let oa = OpAmpMacro {
        dc_gain: 1e5,
        gbw: mhz(10.0),
        r_in: ohm(1e8),
        r_out: ohm(50.0),
        ..OpAmpMacro::default()
    };
    let target_iii = CompensatorTarget::new(CompensatorKind::TypeIII, khz(40.0), 60.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
        .with_opamp(oa)
        .with_margin_limits(LoopMarginLimits::new(40.0, amp_db(8.0), 2.5, 1.8));
    let design_iii = synthesize_compensator(&buck, &target_iii, &[buck_light]).unwrap();
    assert!(design_iii.gbw_iterations >= 1);
    // 2 plant corners × (1 nominal + 2^6 = 64 independent R1/R2/R3/C1/C2/C3 tolerance corners).
    assert_eq!(design_iii.corners_checked, 2 * 65);
    assert!(
        design_iii.nominal_margins.phase_margin_deg.unwrap() > 50.0,
        "nom={:?}",
        design_iii.nominal_margins
    );
    assert!(
        design_iii.all_corners_pass,
        "worst={:?}",
        design_iii.worst_corner_margins
    );

    // 2. Type-II synthesis on CurrentMode converter with Ridley sampling double-pole.
    let cm = PlantModel::CurrentMode {
        k_cs: 5.0,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(400.0),
        q_p: 1.2,
        rhp_zero: None,
        delay: sec(100e-9),
    };
    let target_ii = CompensatorTarget::new(CompensatorKind::TypeII, khz(35.0), 60.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E24, 0.01, 0.05);
    let design_ii = synthesize_compensator(&cm, &target_ii, &[]).unwrap();
    assert!(design_ii.nominal_margins.phase_margin_deg.unwrap() > 50.0);
    assert!(design_ii.all_corners_pass);

    // 3. BoostVoltageMode CCM RHP-zero ceiling (f_c <= f_rhp / 4) and Nyquist ceiling.
    //    R_load=10 ohm, D=0.5 (D'=0.5), L=20 uH -> f_rhp = 10*0.25 / (2*pi*20e-6) = 19.894 kHz -> ceiling = 4.97 kHz!
    let boost = PlantModel::BoostVoltageMode {
        v_in: volt(12.0),
        duty: Dimensionless::from_base(0.5),
        v_ramp: volt(1.0),
        inductance: henry(20e-6),
        capacitance: farad(220e-6),
        esr: ohm(0.02),
        dcr: ohm(0.02),
        load_resistance: ohm(10.0),
        switching_frequency: khz(200.0),
        delay: sec(0.0),
    };
    let f_rhp = boost.rhp_zero_frequency().unwrap().into_base();
    assert!((f_rhp - (10.0 * 0.25 - 0.02) / (TAU * 20e-6)).abs() < 1e-6);
    // Above f_rhp / 4 -> rejected!
    let bad_rhp = CompensatorTarget::new(CompensatorKind::TypeIII, khz(8.0), 55.0, ohm(10e3));
    assert!(synthesize_compensator(&boost, &bad_rhp, &[]).is_err());
    // Below f_rhp / 4 -> succeeds!
    let ok_boost = CompensatorTarget::new(CompensatorKind::TypeIII, khz(3.0), 55.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
        .with_margin_limits(LoopMarginLimits::new(35.0, amp_db(6.0), 3.0, 2.0));
    let design_boost = synthesize_compensator(&boost, &ok_boost, &[]).unwrap();
    assert!(design_boost.nominal_margins.phase_margin_deg.unwrap() > 40.0);

    // Nyquist ceiling: f_c >= f_sw / 2 rejected!
    let bad_nyq = CompensatorTarget::new(CompensatorKind::TypeII, khz(250.0), 60.0, ohm(10e3));
    assert!(synthesize_compensator(&buck, &bad_nyq, &[]).is_err());

    // 4. Type-I synthesis on a simple Tabulated single-pole plant.
    let tab_pts: Vec<(Frequency, Complex64)> = log_freqs(hz(10.0), mhz(1.0), 40)
        .into_iter()
        .map(|f| {
            let s = Complex64::new(0.0, TAU * f.into_base());
            (
                f,
                Complex64::new(10.0, 0.0) / (Complex64::new(1.0, 0.0) + s / (TAU * 20e3)),
            )
        })
        .collect();
    let tab_plant = PlantModel::Tabulated {
        points: tab_pts,
        switching_frequency: Some(khz(200.0)),
        rhp_zero: None,
    };
    let target_i = CompensatorTarget::new(CompensatorKind::TypeI, khz(2.0), 75.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05);
    let design_i = synthesize_compensator(&tab_plant, &target_i, &[]).unwrap();
    assert!(design_i.nominal_margins.phase_margin_deg.unwrap() > 70.0);
    assert!(design_i.all_corners_pass);
}

#[test]
fn adversarial_feedback_edges_double_integrator_ground_probe_independent_corners_and_high_delay() {
    // 1. Double-integrator loop starting past -180 deg must report negative/zero PM, NOT +330 deg!
    let w0 = TAU * 100.0;
    let di_freqs = log_freqs(hz(10.0), hz(10_000.0), 120);
    let di_pts: Vec<LoopGainPoint> = di_freqs
        .iter()
        .map(|&f| {
            let s = Complex64::new(0.0, TAU * f.into_base());
            // T(s) = (w0 / s)^2 * 1 / (1 + s / (10 * w0)) -> starts at -180.57 deg at 10 Hz!
            let t = (Complex64::new(w0, 0.0) / s).powi(2)
                / (Complex64::new(1.0, 0.0) + s / (10.0 * w0));
            LoopGainPoint::from_complex(f, t)
        })
        .collect();
    let di_m = compute_stability_margins(&di_pts);
    assert!(
        di_m.phase_margin_deg.unwrap() < 0.0,
        "double integrator + lag must have negative PM, got {:?}",
        di_m.phase_margin_deg
    );

    // Conditionally stable loop: starts past -180 deg (-185 deg), double lead recovers to -125 deg
    // at gain crossover -> PM must be ~+55 deg (not +415 deg!).
    let cs_pts = vec![
        LoopGainPoint::from_complex(
            hz(10.0),
            Complex64::from_polar(10.0, (-185.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(3.0, (-150.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1_000.0),
            Complex64::from_polar(1.0, (-125.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(10_000.0),
            Complex64::from_polar(0.2, (-155.0_f64).to_radians()),
        ),
    ];
    let cs_m = compute_stability_margins(&cs_pts);
    assert!(
        (cs_m.phase_margin_deg.unwrap() - 55.0).abs() < 1e-6,
        "conditionally stable loop PM should be 55 deg, got {:?}",
        cs_m.phase_margin_deg
    );

    // Exact T = -1 at points[0] must yield PM = 0 deg and GM = 0 dB (not +360 deg!).
    let neg_one = [
        LoopGainPoint::from_complex(hz(100.0), Complex64::new(-1.0, 0.0)),
        LoopGainPoint::from_complex(hz(1000.0), Complex64::new(-0.5, -0.1)),
    ];
    let m_neg1 = compute_stability_margins(&neg_one);
    assert!(m_neg1.phase_margin_deg.unwrap().abs() < 1e-9);
    assert!(to_db(m_neg1.gain_margin.unwrap()).abs() < 1e-9);

    // 2. Ground-referenced Tian loop probe (`Vprobe 0 fb 0` vs `Vprobe fb 0 0`):
    //    Op-amp feedback where non-inverting input is ground and loop cut sits at ground return.
    let cp = 1.0 / (TAU * 100.0 * 1e6);
    let deck_pos = format!(
        "\
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_int 0 pole 0 1
Rf out_int fb 10k
Vprobe fb 0 0
"
    );
    // Use a shunt feedback node where probe is between ground and R1 return:
    let deck_gnd_pos = format!(
        "\
Gdrv 0 pole 0 fb 1e-2
Rp pole 0 1meg
Cp pole 0 {cp:.16e}
Ebuf out_int 0 pole 0 1
Rf out_int fb 10k
R1 fb gnd_ret 1k
Vprobe gnd_ret 0 0
"
    );
    let deck_gnd_neg = deck_gnd_pos.replace("Vprobe gnd_ret 0 0", "Vprobe 0 gnd_ret 0");
    let _ = deck_pos;
    let nl_a = NonlinearCircuit::new(parse(&deck_gnd_pos).unwrap());
    let ss_a = nl_a.small_signal(NewtonOptions::default()).unwrap();
    let nl_b = NonlinearCircuit::new(parse(&deck_gnd_neg).unwrap());
    let ss_b = nl_b.small_signal(NewtonOptions::default()).unwrap();
    let pf = log_freqs(hz(10.0), mhz(1.0), 13);
    let pa = ss_a
        .loop_gain(&LoopProbeSpec::new("Vprobe"), pf.iter().copied())
        .unwrap();
    let pb = ss_b
        .loop_gain(&LoopProbeSpec::new("Vprobe"), pf.iter().copied())
        .unwrap();
    for (a, b) in pa.iter().zip(&pb) {
        let diff = (a.loop_gain - b.loop_gain).norm() / a.loop_gain.norm().max(1e-12);
        assert!(
            diff < 1e-9,
            "Tian with positive==0 must match positive!=0: diff={diff}"
        );
    }
    // Middlebrook with positive==0 still returns Err cleanly.
    assert!(
        ss_b.loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Middlebrook),
            pf.iter().copied(),
        )
        .is_err()
    );

    // 3. Independent Type-III passive tolerance corners catch opposing drifts (+R2/-R1, +C2/-C1)
    //    that uniform R/C scaling completely misses!
    let buck = PlantModel::BuckVoltageMode {
        v_in: volt(12.0),
        v_ramp: volt(1.0),
        inductance: henry(10e-6),
        capacitance: farad(47e-6),
        esr: ohm(0.015),
        dcr: ohm(0.02),
        load_resistance: ohm(2.0),
        switching_frequency: khz(500.0),
        delay: sec(200e-9),
    };
    let target_wide = CompensatorTarget::new(CompensatorKind::TypeIII, khz(40.0), 55.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.05, 0.15)
        .with_margin_limits(LoopMarginLimits::new(35.0, amp_db(6.0), 3.0, 2.0));
    let des_wide = synthesize_compensator(&buck, &target_wide, &[]).unwrap();
    assert_eq!(des_wide.corners_checked, 65);
    assert!(
        des_wide.worst_corner_margins.phase_margin_deg.unwrap()
            < des_wide.nominal_margins.phase_margin_deg.unwrap() - 3.0,
        "independent +/-5% R, +/-15% C corners must erode PM significantly: nom={:?} worst={:?}",
        des_wide.nominal_margins.phase_margin_deg,
        des_wide.worst_corner_margins.phase_margin_deg
    );

    // 4. Low-bandwidth loop (f_c = 0.5 Hz < 1 Hz) must still sweep across f_c!
    let slow_pts: Vec<(Frequency, Complex64)> = log_freqs(hz(1e-3), hz(1e3), 60)
        .into_iter()
        .map(|f| {
            let s = Complex64::new(0.0, TAU * f.into_base());
            (
                f,
                Complex64::new(10.0, 0.0) / (Complex64::new(1.0, 0.0) + s / (TAU * 5.0)),
            )
        })
        .collect();
    let slow_plant = PlantModel::Tabulated {
        points: slow_pts,
        switching_frequency: None,
        rhp_zero: None,
    };
    let slow_target = CompensatorTarget::new(CompensatorKind::TypeI, hz(0.5), 75.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05);
    let slow_design = synthesize_compensator(&slow_plant, &slow_target, &[]).unwrap();
    let slow_fc = slow_design
        .nominal_margins
        .crossover_frequency
        .unwrap()
        .into_base();
    assert!(
        (slow_fc - 0.5).abs() < 0.05,
        "expected crossover near 0.5 Hz, got {slow_fc}"
    );
    assert!(slow_design.all_corners_pass);

    // 5. Correction::max_delay must not overflow on tiny positive `part`,
    //    robust_margin must report exact worst_corner_index when corners < nominal,
    //    and high-delay (d = 16, N = 4) companion eigenvalues must match analytic bound.
    let c1 = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    let huge_d = c1.max_delay(1e-20).unwrap();
    assert!(huge_d > 1_000_000);

    // Nominal rest at p=0.1, d=0 is 0.9; corners have rest 0.5 (idx 0) and 0.8 (idx 1).
    let rm_better = c1.robust_margin(0.1, 0, &[[[5.0]], [[2.0]]]).unwrap();
    assert_eq!(
        rm_better.worst_corner_index,
        Some(1),
        "corner 1 (rest=0.8) is worse than corner 0 (rest=0.5)"
    );
    assert!((rm_better.worst_corner_rest - 0.9).abs() < 1e-12);

    // High-delay d = 16, N = 4 coupled system (68x68 companion matrix).
    let s4 = [
        [1.0, 0.2, 0.0, 0.0],
        [-0.1, 1.2, 0.15, 0.0],
        [0.0, -0.1, 0.9, 0.1],
        [0.0, 0.0, -0.05, 1.1],
    ];
    let c4 = Correction::regularized(s4, 0.05).unwrap();
    let p_ceil = c4.largest_part_delayed(16).unwrap();
    assert!(c4.rest_delayed(0.8 * p_ceil, 16) < 1.0);
    assert!(c4.rest_delayed(1.05 * p_ceil, 16) > 1.0);
    let rm16 = c4.robust_margin(0.5 * p_ceil, 16, &[]).unwrap();
    assert!(rm16.nominal_rest < 1.0);
    assert!(rm16.h_inf_gain.is_finite() && rm16.h_inf_gain > 0.0);
}

#[test]
fn middlebrook_ideal_unilateral_vcvs_loop_no_nan() {
    // Ideal VCVS unity-feedback follower: Z_in = inf, Z_out = 0 -> ip_i == 1.0.
    // Previously (tv * ti - 1) / (tv + ti + 2) produced inf/inf = NaN + j NaN.
    let deck = "\
Eamp out 0 0 fb 100
Vprobe fb out 0
";
    let nl = NonlinearCircuit::new(parse(deck).unwrap());
    let ss = nl.small_signal(NewtonOptions::default()).unwrap();
    let freqs = [hz(1.0), khz(1.0), mhz(1.0)];

    let mb = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Middlebrook),
            freqs,
        )
        .unwrap();
    let tian = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Tian),
            freqs,
        )
        .unwrap();
    for (m, t) in mb.iter().zip(&tian) {
        assert!(
            m.loop_gain.is_finite(),
            "Middlebrook on ideal VCVS must not be NaN/inf: {:?}",
            m.loop_gain
        );
        assert!(
            (m.loop_gain - Complex64::new(100.0, 0.0)).norm() < 1e-10,
            "expected T = 100, got {:?}",
            m.loop_gain
        );
        assert!(
            (m.loop_gain - t.loop_gain).norm() < 1e-10,
            "Middlebrook must match Tian on unilateral VCVS: mb={:?} tian={:?}",
            m.loop_gain,
            t.loop_gain
        );
    }

    // Ideal VCVS with single-pole RC inside the loop (Z_in = inf at fb -> ip_i == 1.0).
    let deck_rc = "\
Eamp drv 0 0 fb 50
R1 drv out 1k
C1 out 0 1u
Vprobe fb out 0
";
    let nl_rc = NonlinearCircuit::new(parse(deck_rc).unwrap());
    let ss_rc = nl_rc.small_signal(NewtonOptions::default()).unwrap();
    let f_rc = log_freqs(hz(10.0), khz(100.0), 15);
    let mb_rc = ss_rc
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Middlebrook),
            f_rc.iter().copied(),
        )
        .unwrap();
    let tian_rc = ss_rc
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Tian),
            f_rc.iter().copied(),
        )
        .unwrap();
    for ((f, m), t) in f_rc.iter().zip(&mb_rc).zip(&tian_rc) {
        let want = Complex64::new(50.0, 0.0) / Complex64::new(1.0, TAU * f.into_base() * 1e-3);
        assert!((m.loop_gain - want).norm() < 1e-10);
        assert!((m.loop_gain - t.loop_gain).norm() < 1e-10);
    }
}

#[test]
fn delayed_audit_lyapunov_noise_amplification_and_unstable_none() {
    let c = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    // Exact 1D delayed variance for e_{k+1} = e_k - p e_{k-1} - p w_{k-1}:
    // P0 = p (1 + p) / ((1 - p)(2 + p)).
    // At p = 0.9, delay = 1: P0 = 0.9 * 1.9 / (0.1 * 2.9) = 1.71 / 0.29 => RMS = 2.42828164...
    let want_rms = (0.9_f64 * 1.9 / (0.1 * 2.9)).sqrt();
    let audit = c.audit(0.9, 1, &[], Some([1.0]));
    let amp = audit.noise_amplification.expect("stable delayed loop");
    let rms = audit.max_timing_rms.expect("stable delayed loop");
    assert!(
        (amp - want_rms).abs() < 1e-9,
        "expected delayed amplification ~{want_rms:.6}x, got {amp:.6}x"
    );
    assert!((rms - want_rms).abs() < 1e-9);
    let prop = c.noise_rms_delayed(0.9, 1, [1.0]).unwrap();
    assert!((prop.noise_amplification - want_rms).abs() < 1e-9);
    assert!((prop.timing_covariance[0][0] - want_rms * want_rms).abs() < 1e-9);

    // At p = 1.2, delay = 1: rest_delayed = sqrt(1.2) > 1.0 (unstable) -> must return None!
    let audit_unstable = c.audit(1.2, 1, &[], Some([1.0]));
    assert!(audit_unstable.spectral_radius >= 1.0);
    assert!(
        audit_unstable.noise_amplification.is_none(),
        "unstable delayed loop must not report undelayed noise amplification"
    );
    assert!(audit_unstable.max_timing_rms.is_none());
    assert!(c.noise_rms_delayed(1.2, 1, [1.0]).is_none());

    // Delay == 0 matches noise_rms bit-for-bit.
    assert_eq!(
        c.noise_rms_delayed(0.5, 0, [0.25]),
        c.noise_rms(0.5, [0.25])
    );

    // 2x2 coupled loop with delay = 2 amplifies noise strictly more than delay = 0.
    let s2 = [[1.0, 0.3], [-0.2, 1.1]];
    let c2 = Correction::regularized(s2, 0.05).unwrap();
    let n0 = c2.noise_rms_delayed(0.4, 0, [1e-3, 2e-3]).unwrap();
    let n2 = c2.noise_rms_delayed(0.4, 2, [1e-3, 2e-3]).unwrap();
    assert!(
        n2.noise_amplification > n0.noise_amplification,
        "delayed 2x2 noise amp {} should exceed undelayed {}",
        n2.noise_amplification,
        n0.noise_amplification
    );
}

#[test]
fn optimal_part_deadbeat_no_cancellation_and_robust_margin_nan_corner_zero() {
    // Regression #4: 100 deadbeat scales must have spectral_radius <= 1e-14 and settling_cycles == 0.0
    // (previously sqrt((c*p^2 - 2*a*p + 1).max(0.)) produced ~1e-8 error in ~22/100 cases).
    for k in 1..=100 {
        let lam = 0.13 * (k as f64);
        let c = Correction {
            effect: [[lam]],
            gain: [[1.0]],
        };
        let opt = c.optimal_part().unwrap();
        assert!(
            opt.spectral_radius <= 1e-14,
            "k={k} lam={lam}: expected deadbeat spectral_radius <= 1e-14, got {:e}",
            opt.spectral_radius
        );
        assert_eq!(
            opt.settling_cycles, 0.0,
            "k={k} lam={lam}: deadbeat settling_cycles should be 0.0"
        );
    }

    // 2x2 exact decoupled deadbeat: K = S^-1 -> eigenvalues both 1.0.
    let s2 = [[2.3, 0.7], [-0.4, 1.9]];
    let c2 = Correction::regularized(s2, 0.0).unwrap();
    let opt2 = c2.optimal_part().unwrap();
    assert!(
        opt2.spectral_radius <= 1e-13,
        "rho={:e}",
        opt2.spectral_radius
    );

    // Regression #6: robust_margin with corners[0] = NaN and corners[1] = stable must report
    // worst_corner_index = Some(0), NOT Some(1).
    let c1 = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    let rm = c1.robust_margin(0.5, 0, &[[[f64::NAN]], [[1.0]]]).unwrap();
    assert!(!rm.all_corners_stable);
    assert!(rm.worst_corner_rest.is_infinite() && rm.worst_corner_rest.is_sign_positive());
    assert_eq!(
        rm.worst_corner_index,
        Some(0),
        "NaN at corners[0] must be reported as worst_corner_index = Some(0)"
    );

    // Single NaN corner also reports Some(0).
    let rm_single = c1.robust_margin(0.5, 0, &[[[f64::NAN]]]).unwrap();
    assert_eq!(rm_single.worst_corner_index, Some(0));
}

#[test]
fn compensator_high_q_delay_phase_unwrapping_q2_tabulated_and_opamp_validation() {
    // Regression #5a: High-Q LC buck + transport delay must NOT suffer +360 deg phase wrap
    // (previously produced unstable PM = -100.3 deg compensator!).
    let high_q_buck = PlantModel::BuckVoltageMode {
        v_in: volt(48.0),
        v_ramp: volt(2.0),
        inductance: henry(22e-6),
        capacitance: farad(100e-6),
        esr: ohm(0.002),
        dcr: ohm(0.005),
        load_resistance: ohm(20.0),
        switching_frequency: khz(200.0),
        delay: sec(5e-6),
    };
    let target_hq = CompensatorTarget::new(CompensatorKind::TypeIII, khz(15.0), 55.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
        .with_margin_limits(LoopMarginLimits::new(30.0, amp_db(6.0), 3.0, 2.0));
    let des_hq = synthesize_compensator(&high_q_buck, &target_hq, &[]).unwrap();
    let pm_hq = des_hq.nominal_margins.phase_margin_deg.unwrap();
    assert!(
        pm_hq > 35.0,
        "high-Q LC + delay must synthesize stable compensator, got PM = {pm_hq:.2} deg"
    );

    // Also test BoostVoltageMode and CurrentMode with high Q and delay.
    let boost_d = PlantModel::BoostVoltageMode {
        v_in: volt(12.0),
        duty: Dimensionless::from_base(0.5),
        v_ramp: volt(1.0),
        inductance: henry(20e-6),
        capacitance: farad(220e-6),
        esr: ohm(0.002),
        dcr: ohm(0.005),
        load_resistance: ohm(15.0),
        switching_frequency: khz(200.0),
        delay: sec(4e-6),
    };
    let target_bd = CompensatorTarget::new(CompensatorKind::TypeIII, khz(4.0), 55.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
        .with_margin_limits(LoopMarginLimits::new(30.0, amp_db(6.0), 3.5, 2.5));
    let des_bd = synthesize_compensator(&boost_d, &target_bd, &[]).unwrap();
    assert!(
        des_bd.nominal_margins.phase_margin_deg.unwrap() > 35.0,
        "boost high-Q + delay PM={:?}",
        des_bd.nominal_margins.phase_margin_deg
    );

    // Regression #5b: Q2-initial Tabulated plant (first sample at -200 deg, principal arg = +160 deg > +90 deg).
    let tab_q2_pts: Vec<(Frequency, Complex64)> = log_freqs(hz(100.0), khz(100.0), 40)
        .into_iter()
        .map(|f| {
            // Two poles at 10 Hz -> at 100 Hz phase is ~-169 deg; add small delay / 3rd pole or
            // explicit smooth response starting at -195 deg (principal +165 deg).
            let ratio = f.into_base() / 100.0;
            let mag = 20.0 / (ratio * ratio);
            let phase_rad = (-195.0 - 10.0 * ratio.log10()).to_radians();
            (f, Complex64::from_polar(mag, phase_rad))
        })
        .collect();
    let tab_q2_unstable = PlantModel::Tabulated {
        points: tab_q2_pts
            .iter()
            .map(|&(f, g)| (f, g * Complex64::from_polar(1.0, (-65.0_f64).to_radians())))
            .collect(),
        switching_frequency: Some(khz(200.0)),
        rhp_zero: None,
    };
    let tab_q2 = PlantModel::Tabulated {
        points: tab_q2_pts,
        switching_frequency: Some(khz(200.0)),
        rhp_zero: None,
    };
    let target_q2 = CompensatorTarget::new(CompensatorKind::TypeIII, khz(1.0), 55.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
        .with_margin_limits(LoopMarginLimits::new(25.0, amp_db(6.0), 4.0, 3.0));
    let des_q2 = synthesize_compensator(&tab_q2, &target_q2, &[tab_q2_unstable]).unwrap();
    let gc_q2 = des_q2.continuous.eval_loop_factor(khz(1.0), None);
    let boost_q2 = gc_q2.arg().to_degrees() + 90.0;
    assert!(
        boost_q2 > 140.0,
        "Q2-initial tabulated plant (-205 deg) must unwrap to negative lag and apply large boost, got boost={boost_q2:.2} deg"
    );
    let t_fc = tab_q2.eval(khz(1.0)) * gc_q2;
    let pm_at_fc = 180.0 + t_fc.arg().to_degrees();
    assert!(
        (t_fc.norm() - 1.0).abs() < 1e-6 && pm_at_fc > 45.0 && pm_at_fc < 65.0,
        "Q2-initial tabulated loop at f_c must hit unity gain with ~50 deg PM, got |T|={} PM={pm_at_fc:.2}",
        t_fc.norm()
    );
    // Reported Bode margins must NOT wrap by +360 deg when combining Q2-initial plant with integrator!
    let nom_pm_q2 = des_q2.nominal_margins.phase_margin_deg.unwrap();
    assert!(
        nom_pm_q2 > 40.0 && nom_pm_q2 < 65.0,
        "Q2-initial nominal_margins.phase_margin_deg must not wrap by +360 deg, got {nom_pm_q2:.2} deg"
    );
    let nom_dm_q2 = des_q2.nominal_margins.delay_margin.unwrap().into_base();
    assert!(
        nom_dm_q2 > 50e-6 && nom_dm_q2 < 250e-6,
        "Q2-initial nominal delay_margin must match ~50 deg at 1 kHz (~140 us), got {nom_dm_q2:.6e} s"
    );
    let worst_pm_q2 = des_q2.worst_corner_margins.phase_margin_deg.unwrap();
    assert!(
        worst_pm_q2 < 0.0,
        "unstable Q2-initial corner (-65 deg extra lag) must report negative PM, got {worst_pm_q2:.2} deg"
    );
    assert!(
        !des_q2.all_corners_pass,
        "unstable Q2-initial corner must fail all_corners_pass"
    );

    // Regression #5c: Extreme high-Q LC + large transport delay (115 us) must NOT wrap +360 deg
    // inside evaluate_loop_margins and report false-positive stability.
    let extreme_hq = PlantModel::BuckVoltageMode {
        v_in: volt(48.0),
        v_ramp: volt(2.0),
        inductance: henry(22e-6),
        capacitance: farad(100e-6),
        esr: ohm(1e-6),
        dcr: ohm(1e-6),
        load_resistance: ohm(20_000.0),
        switching_frequency: khz(200.0),
        delay: sec(115e-6),
    };
    let target_extreme =
        CompensatorTarget::new(CompensatorKind::TypeIII, khz(10.0), 55.0, ohm(10e3))
            .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05)
            .with_margin_limits(LoopMarginLimits::new(20.0, amp_db(6.0), 5.0, 5.0));
    let des_extreme = synthesize_compensator(&extreme_hq, &target_extreme, &[]).unwrap();
    let pm_extreme = des_extreme.nominal_margins.phase_margin_deg.unwrap();
    assert!(
        pm_extreme < -200.0,
        "high-Q + 115 us delay must report true negative PM (~ -335 deg), not wrapped positive PM = {pm_extreme:.2} deg"
    );
    assert!(!des_extreme.all_corners_pass);
    // Also verify with a finite-GBW op-amp attached.
    let des_extreme_oa = synthesize_compensator(
        &extreme_hq,
        &target_extreme.with_opamp(OpAmpMacro::default()),
        &[],
    )
    .unwrap();
    let pm_extreme_oa = des_extreme_oa.nominal_margins.phase_margin_deg.unwrap();
    assert!(
        pm_extreme_oa < -200.0,
        "high-Q + 115 us delay with finite-GBW opamp must report true negative PM, got {pm_extreme_oa:.2} deg"
    );

    // Regression #9a: ideal r_out == 0 evaluates cleanly and matches closed-form nodal equation.
    let comp =
        CompensatorComponents::type_ii(ohm(10e3), ohm(20e3), farad(10e-9), farad(1e-9)).unwrap();
    let ideal_oa = OpAmpMacro {
        dc_gain: 1e4,
        gbw: mhz(5.0),
        r_in: ohm(1e6),
        r_out: ohm(0.0),
        ..OpAmpMacro::default()
    };
    let f_test = khz(10.0);
    let h_zero_rout = comp.eval_inverting_transfer(f_test, Some(&ideal_oa));
    assert!(
        h_zero_rout.is_finite(),
        "r_out == 0 must not produce NaN: {h_zero_rout:?}"
    );
    // Exact limit as r_out -> 0: should match r_out = 1e-9 ohm to < 1e-9 relative error.
    let tiny_oa = OpAmpMacro {
        r_out: ohm(1e-9),
        ..ideal_oa
    };
    let h_tiny_rout = comp.eval_inverting_transfer(f_test, Some(&tiny_oa));
    assert!(
        (h_zero_rout - h_tiny_rout).norm() / h_tiny_rout.norm() < 1e-9,
        "r_out=0 ({h_zero_rout:?}) must match limit r_out->0 ({h_tiny_rout:?})"
    );

    // synthesize_compensator with r_out == 0 succeeds.
    let target_zero_rout =
        CompensatorTarget::new(CompensatorKind::TypeII, khz(2.0), 60.0, ohm(10e3))
            .with_opamp(ideal_oa);
    let cm = PlantModel::CurrentMode {
        k_cs: 5.0,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(200.0),
        q_p: 1.0,
        rhp_zero: None,
        delay: sec(0.0),
    };
    assert!(synthesize_compensator(&cm, &target_zero_rout, &[]).is_ok());

    // Invalid OpAmpMacro fields rejected by synthesize_compensator.
    let bad_opamps = [
        OpAmpMacro {
            dc_gain: 0.0,
            ..ideal_oa
        },
        OpAmpMacro {
            dc_gain: f64::NAN,
            ..ideal_oa
        },
        OpAmpMacro {
            gbw: hz(0.0),
            ..ideal_oa
        },
        OpAmpMacro {
            r_in: ohm(-1.0),
            ..ideal_oa
        },
        OpAmpMacro {
            r_out: ohm(-1.0),
            ..ideal_oa
        },
        OpAmpMacro {
            r_out: ohm(f64::INFINITY),
            ..ideal_oa
        },
    ];
    for oa in bad_opamps {
        let t = CompensatorTarget::new(CompensatorKind::TypeII, khz(2.0), 60.0, ohm(10e3))
            .with_opamp(oa);
        assert!(
            synthesize_compensator(&cm, &t, &[]).is_err(),
            "invalid opamp {oa:?} must be rejected"
        );
    }
}

#[test]
fn infinite_and_nan_loop_gain_point_and_inf_gain_margin_limits() {
    // Regression #7: infinite loop_gain -> +inf dB, S = 0.0, T/(1+T) = 1.0; NaN stays NaN.
    let p_inf = LoopGainPoint::from_complex(hz(100.0), Complex64::new(f64::INFINITY, 0.0));
    assert_eq!(to_db(p_inf.magnitude), f64::INFINITY);
    assert_eq!(p_inf.phase_deg, 0.0);
    assert_eq!(p_inf.sensitivity_mag, 0.0);
    assert_eq!(p_inf.complementary_sensitivity_mag, 1.0);

    let p_nan = LoopGainPoint::from_complex(hz(100.0), Complex64::new(f64::NAN, 0.0));
    assert!(to_db(p_nan.magnitude).is_nan());
    assert!(p_nan.phase_deg.is_nan());
    assert!(p_nan.sensitivity_mag.is_nan());
    assert!(p_nan.complementary_sensitivity_mag.is_nan());

    let p_inf_nan = LoopGainPoint::from_complex(hz(100.0), Complex64::new(f64::INFINITY, f64::NAN));
    assert!(to_db(p_inf_nan.magnitude).is_nan());
    assert!(p_inf_nan.sensitivity_mag.is_nan());
    assert!(p_inf_nan.complementary_sensitivity_mag.is_nan());

    // Transport delay on an infinite loop-gain extraction (sin(phase) == 0 at td = 0 and f*td = 1)
    // must not yield Complex64(inf, NaN) or -inf dB magnitude.
    let deck_inf = "\
Eamp out 0 0 fb 1e20
Vprobe fb out 0
";
    let nl_inf = NonlinearCircuit::new(parse(deck_inf).unwrap());
    let ss_inf = nl_inf.small_signal(NewtonOptions::default()).unwrap();
    for td in [sec(0.0), sec(1e-3), sec(2.5e-4)] {
        let pts = ss_inf
            .loop_gain(
                &LoopProbeSpec::new("Vprobe").with_transport_delay(td),
                [khz(1.0)],
            )
            .unwrap();
        let pt = pts[0];
        assert!(
            !pt.loop_gain.re.is_nan() && !pt.loop_gain.im.is_nan(),
            "infinite loop_gain with delay {td:?} must not produce NaN: {:?}",
            pt.loop_gain
        );
        assert_eq!(to_db(pt.magnitude), f64::INFINITY);
        assert_eq!(pt.sensitivity_mag, 0.0);
        assert_eq!(pt.complementary_sensitivity_mag, 1.0);
    }

    // Regression #8a: LoopMarginLimits::satisfied_by accepts +inf dB GM, rejects -inf dB and NaN.
    let pts_inf_gm = [
        LoopGainPoint::from_complex(
            hz(10.0),
            Complex64::from_polar(10.0, (-80.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(1.0, (-120.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(hz(1000.0), Complex64::new(-1e-320, 0.0)),
    ];
    let mut margins = compute_stability_margins(&pts_inf_gm);
    margins.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
    let limits = LoopMarginLimits::default();
    assert!(
        limits.satisfied_by(&margins),
        "+inf dB gain margin must satisfy LoopMarginLimits"
    );

    margins.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY));
    assert!(
        !limits.satisfied_by(&margins),
        "-inf dB gain margin must fail LoopMarginLimits"
    );

    margins.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::NAN));
    assert!(
        !limits.satisfied_by(&margins),
        "NaN gain margin must fail LoopMarginLimits"
    );
}

#[test]
fn lyapunov_doubling_converges_near_unit_circle_and_middlebrook_ideal_cccs() {
    let c = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };

    // 1. Undelayed near unit circle: p = 2 - 1e-10 (rho = 1 - 1e-10).
    let p0: f64 = 2.0 - 1e-10;
    let exact0 = (p0 * p0 / (1.0 - (1.0 - p0) * (1.0 - p0))).sqrt();
    let got0 = c
        .noise_rms(p0, [1.0])
        .expect("must converge for rho = 1-1e-10");
    let err0 = (got0.noise_amplification - exact0).abs() / exact0;
    assert!(
        err0 < 1e-5,
        "undelayed Lyapunov near unit circle: exact={exact0:.4} got={:.4} rel_err={err0:.3e}",
        got0.noise_amplification
    );

    // 2. Delayed (d = 1) near unit circle: p = 1 - 1e-10 (rho = sqrt(p) ~ 1 - 0.5e-10).
    let p1: f64 = 1.0 - 1e-10;
    let exact1 = (p1 * (1.0 + p1) / ((1.0 - p1) * (2.0 + p1))).sqrt();
    let got1 = c
        .noise_rms_delayed(p1, 1, [1.0])
        .expect("must converge for d=1, p=1-1e-10");
    let err1 = (got1.noise_amplification - exact1).abs() / exact1;
    assert!(
        err1 < 1e-5,
        "delayed d=1 Lyapunov near unit circle: exact={exact1:.4} got={:.4} rel_err={err1:.3e}",
        got1.noise_amplification
    );

    // 3. Delayed (d = 8) near unit circle: compare against exact 10x10 Yule-Walker system.
    let p8 = c.largest_part_delayed(8).unwrap() * (1.0 - 1e-9);
    let got8 = c
        .noise_rms_delayed(p8, 8, [1.0])
        .expect("must converge for d=8 near unit circle");
    let mut a = [[0.0_f64; 10]; 10];
    let mut b = [0.0_f64; 10];
    a[0][0] = 1.0;
    a[0][1] = -1.0;
    a[0][9] = p8;
    b[0] = p8 * p8;
    for m in 1..=9 {
        a[m][m] += 1.0;
        a[m][m - 1] -= 1.0;
        a[m][9 - m] += p8;
    }
    for col in 0..10 {
        let mut piv = col;
        for r in (col + 1)..10 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let piv_row = a[col];
        for r in (col + 1)..10 {
            let f = a[r][col] / piv_row[col];
            for (dst, &src) in a[r][col..].iter_mut().zip(&piv_row[col..]) {
                *dst -= f * src;
            }
            b[r] -= f * b[col];
        }
    }
    let mut yw = [0.0_f64; 10];
    for i in (0..10).rev() {
        let mut s = b[i];
        for k in (i + 1)..10 {
            s -= a[i][k] * yw[k];
        }
        yw[i] = s / a[i][i];
    }
    let exact8 = yw[0].sqrt();
    let err8 = (got8.noise_amplification - exact8).abs() / exact8;
    assert!(
        err8 < 1e-5,
        "delayed d=8 Lyapunov near unit circle: exact={exact8:.4} got={:.4} rel_err={err8:.3e}",
        got8.noise_amplification
    );

    // 4. Middlebrook on ideal unilateral CCCS (Z_in = 0, Z_out = inf -> vx_v == 0).
    let deck_cccs = "\
Vsense n_in 0 0
Vprobe n_in n_out 0
Famp n_out 0 Vsense 50
";
    let nl = NonlinearCircuit::new(parse(deck_cccs).unwrap());
    let ss = nl.small_signal(NewtonOptions::default()).unwrap();
    let mb = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Middlebrook),
            [hz(100.0)],
        )
        .unwrap();
    let tian = ss
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_method(LoopInjectionMethod::Tian),
            [hz(100.0)],
        )
        .unwrap();
    assert!((mb[0].loop_gain - Complex64::new(50.0, 0.0)).norm() < 1e-10);
    assert!((mb[0].loop_gain - tian[0].loop_gain).norm() < 1e-10);
}

#[test]
fn round14_loop_gain_compensator_and_feedback_regressions() {
    // R14-1: Unwrapped-phase polar/log-mag crossing for 0 < |dphi| < PI must not flip negative GM
    // to falsely stable positive GM via Cartesian chord interpolation.
    let pts_r14_1 = [
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(2.0, (-100.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(5.0, (-260.0_f64).to_radians()),
        ),
    ];
    let m_r14_1 = compute_stability_margins(&pts_r14_1);
    let gm_db = to_db(m_r14_1.gain_margin.expect("must detect -180 deg crossing"));
    let expected_gm_db = -20.0 * (2.0_f64 * 5.0).sqrt().log10(); // -10.0 dB
    assert!(
        gm_db < 0.0 && (gm_db - expected_gm_db).abs() < 1e-9,
        "R14-1: expected negative GM ~{expected_gm_db:.3} dB, got {gm_db:.3} dB"
    );

    // Asymmetric phase step (|T| in [2, 5], -150 deg to -270 deg => |dphi| = 120 deg < 180 deg):
    let pts_r14_1b = [
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(2.0, (-150.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(5.0, (-270.0_f64).to_radians()),
        ),
    ];
    let m_r14_1b = compute_stability_margins(&pts_r14_1b);
    let gm_db_b = to_db(m_r14_1b.gain_margin.expect("must detect -180 deg crossing"));
    let expected_mag_b = 2.0_f64.powf(0.75) * 5.0_f64.powf(0.25);
    let expected_gm_db_b = -20.0 * expected_mag_b.log10();
    assert!(
        (gm_db_b - expected_gm_db_b).abs() < 1e-9,
        "R14-1b: expected GM {expected_gm_db_b:.3} dB, got {gm_db_b:.3} dB"
    );

    // Positive dphi crossing (-260 deg -> -100 deg) and no double-counting at exact -180 deg points[0]:
    let pts_r14_1c = [
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(5.0, (-260.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(2.0, (-100.0_f64).to_radians()),
        ),
    ];
    let m_r14_1c = compute_stability_margins(&pts_r14_1c);
    let gm_db_c = to_db(
        m_r14_1c
            .gain_margin
            .expect("must detect +dphi -180 crossing"),
    );
    assert!((gm_db_c - expected_gm_db).abs() < 1e-9, "got {gm_db_c}");

    let pts_exact_start = [
        LoopGainPoint::from_complex(hz(100.0), Complex64::new(-2.0, 0.0)),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.5, (-200.0_f64).to_radians()),
        ),
    ];
    let m_exact_start = compute_stability_margins(&pts_exact_start);
    assert_eq!(
        m_exact_start.phase_crossings.len(),
        1,
        "exact -180 deg at points[0] must not be double-counted: {:?}",
        m_exact_start.phase_crossings
    );

    // R14-2a: All-NaN sweep must propagate NaN into peak_sensitivity / peak_complementary_sensitivity
    // and fail LoopMarginLimits::satisfied_by.
    let nan_pts = [
        LoopGainPoint::from_complex(hz(10.0), Complex64::new(f64::NAN, f64::NAN)),
        LoopGainPoint::from_complex(hz(100.0), Complex64::new(f64::NAN, f64::NAN)),
    ];
    let m_nan_all = compute_stability_margins(&nan_pts);
    assert!(
        m_nan_all.peak_sensitivity.is_nan(),
        "R14-2a: peak_sensitivity must be NaN on NaN sweep, got {}",
        m_nan_all.peak_sensitivity
    );
    assert!(
        m_nan_all.peak_complementary_sensitivity.is_nan(),
        "R14-2a: peak_complementary_sensitivity must be NaN on NaN sweep, got {}",
        m_nan_all.peak_complementary_sensitivity
    );
    assert!(!LoopMarginLimits::default().satisfied_by(&m_nan_all));

    // R14-2b: Mixed valid + NaN sweep must propagate NaN into peaks AND treat NaN crossing as worst.
    let mixed_nan_pts = [
        LoopGainPoint::from_complex(
            hz(10.0),
            Complex64::from_polar(10.0, (-120.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(0.5, (-120.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(hz(200.0), Complex64::new(f64::NAN, 0.0)),
        LoopGainPoint::from_complex(
            hz(500.0),
            Complex64::from_polar(2.0, (-120.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.5, (-120.0_f64).to_radians()),
        ),
    ];
    let m_mixed = compute_stability_margins(&mixed_nan_pts);
    assert!(m_mixed.peak_sensitivity.is_nan());
    assert!(m_mixed.peak_complementary_sensitivity.is_nan());
    assert!(
        m_mixed.phase_margin_deg.is_some_and(f64::is_nan),
        "R14-2b: NaN gain crossing must not be hidden behind earlier finite crossing: {:?}",
        m_mixed.phase_margin_deg
    );
    assert!(
        m_mixed.delay_margin.is_some_and(|d| d.into_base().is_nan()),
        "R14-2b: NaN delay margin must not be hidden behind earlier finite crossing: {:?}",
        m_mixed.delay_margin
    );
    assert!(!LoopMarginLimits::default().satisfied_by(&m_mixed));

    // R14-2c: Infinite-gain transport_delay rotation preserves exact phase instead of snapping to ±45°.
    let deck_inf = "\
Eamp out 0 0 fb 1e20
Vprobe fb out 0
";
    let nl_inf = NonlinearCircuit::new(parse(deck_inf).unwrap());
    let ss_inf = nl_inf.small_signal(NewtonOptions::default()).unwrap();
    // At f = 1 kHz, td = 1e-4 s => phase = -360 * 0.1 = -36 deg (NOT -45 deg!).
    let pts_inf = ss_inf
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_transport_delay(sec(1e-4)),
            [khz(1.0)],
        )
        .unwrap();
    assert!(
        (pts_inf[0].phase_deg - (-36.0)).abs() < 1e-9,
        "R14-2c: infinite-gain transport_delay snapped phase to {} deg instead of -36 deg",
        pts_inf[0].phase_deg
    );

    // R14-5: LoopMarginLimits::satisfied_by rejects NaN min_gain_margin even when gain_margin == None.
    let first_order_pts = [
        LoopGainPoint::from_complex(
            hz(10.0),
            Complex64::from_polar(10.0, (-80.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.1, (-89.0_f64).to_radians()),
        ),
    ];
    let m_no_gm = compute_stability_margins(&first_order_pts);
    assert!(m_no_gm.gain_margin.is_none());
    let nan_gm_limits =
        LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(f64::NAN), 2.0, 1.5);
    assert!(
        !nan_gm_limits.satisfied_by(&m_no_gm),
        "R14-5: NaN min_gain_margin must fail satisfied_by even when gain_margin is None"
    );

    // R14-8: synthesize_compensator treats None (no 0 dB crossover) in corner margins as absorbing
    // worst-case so worst_corner_margins agrees with all_corners_pass == false.
    let nom_plant = PlantModel::CurrentMode {
        k_cs: 5.0,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(400.0),
        q_p: 1.2,
        rhp_zero: None,
        delay: sec(100e-9),
    };
    // Extreme attenuated corner: 1e-9 DC gain so |T| < 1 everywhere across the sweep -> no 0 dB crossover.
    let dead_corner = PlantModel::CurrentMode {
        k_cs: 1e-9,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(400.0),
        q_p: 1.2,
        rhp_zero: None,
        delay: sec(100e-9),
    };
    let target = CompensatorTarget::new(CompensatorKind::TypeII, khz(35.0), 60.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.01, 0.05);
    let design = synthesize_compensator(&nom_plant, &target, &[dead_corner]).unwrap();
    assert!(!design.all_corners_pass);
    assert!(
        design.worst_corner_margins.phase_margin_deg.is_none(),
        "R14-8: missing crossover at corner must absorb into worst_corner_margins.phase_margin_deg, got {:?}",
        design.worst_corner_margins.phase_margin_deg
    );
    assert!(
        design.worst_corner_margins.crossover_frequency.is_none(),
        "R14-8: missing crossover must clear worst_corner_margins.crossover_frequency"
    );
    assert!(
        design.worst_corner_margins.delay_margin.is_none(),
        "R14-8: missing crossover must clear worst_corner_margins.delay_margin"
    );
    assert!(
        !target
            .margin_limits
            .satisfied_by(&design.worst_corner_margins),
        "R14-8: worst_corner_margins must NOT pass satisfied_by when all_corners_pass is false"
    );

    // Secondary feedback.rs delay overflow guard: huge delay must not panic or wrap.
    let c = Correction {
        effect: [[1.0]],
        gain: [[1.0]],
    };
    let lp = c
        .largest_part_delayed(usize::MAX)
        .expect("largest_part_delayed(usize::MAX) must be finite");
    assert!(lp.is_finite() && (0.0..1e-15).contains(&lp), "got {lp}");
    assert!(c.robust_margin(0.5, usize::MAX, &[]).is_none());
}

#[test]
fn round15_defect_a_huge_unwrapped_phase_no_i64_overflow() {
    // Defect A: Large unwrapped phase (|phi| >= 1e20) in compute_stability_margins_with_unwrapped_phase
    // via a PlantModel corner with huge transport delay must not panic on i64::MIN - 1 / i64::MAX + 1.
    let make_plant = |k_cs: f64, delay_s: f64| PlantModel::CurrentMode {
        k_cs,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(400.0),
        q_p: 1.2,
        rhp_zero: None,
        delay: sec(delay_s),
    };
    let nom_plant = make_plant(5.0, 100e-9);
    let huge_delay_corner = make_plant(5.0, 1e16);
    let target = CompensatorTarget::new(CompensatorKind::TypeII, khz(35.0), 60.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.0, 0.0);
    let design_huge_delay = synthesize_compensator(&nom_plant, &target, &[huge_delay_corner])
        .expect("huge-delay corner must not panic with i64 overflow");
    assert!(!design_huge_delay.all_corners_pass);
}

#[test]
fn round15_defect_b_infinite_gain_overflowing_delay_phase_is_nan() {
    // Defect B: Infinite-gain transport_delay with overflowing phase (-TAU * f * td = -inf)
    // must produce NaN loop_gain/sensitivity/magnitude (consistent with the finite-gain branch),
    // not (+inf, +inf) with sensitivity_mag = 0.0.
    let deck_inf = "\
Eamp out 0 0 fb 1e20
Vprobe fb out 0
";
    let nl_inf = NonlinearCircuit::new(parse(deck_inf).unwrap());
    let ss_inf = nl_inf.small_signal(NewtonOptions::default()).unwrap();
    let pts_ovf = ss_inf
        .loop_gain(
            &LoopProbeSpec::new("Vprobe").with_transport_delay(sec(1e305)),
            [hz(1e10)],
        )
        .unwrap();
    assert!(
        pts_ovf[0].loop_gain.re.is_nan() && pts_ovf[0].loop_gain.im.is_nan(),
        "Defect B: overflowing delay phase on infinite gain must yield NaN loop_gain, got {:?}",
        pts_ovf[0].loop_gain
    );
    assert!(
        pts_ovf[0].sensitivity_mag.is_nan()
            && pts_ovf[0].complementary_sensitivity_mag.is_nan()
            && pts_ovf[0].phase_deg.is_nan(),
        "Defect B: overflowing delay phase must yield NaN sensitivities & phase: {:?}",
        pts_ovf[0]
    );
}

#[test]
fn round15_defect_c_exact_crossings_after_skipped_segments() {
    // Defect C1: Exact 0 dB gain crossing at p1 preceded by zero-gain p0 (bandpass start)
    // or infinite-gain p0 (resonant pole) or f0 == 0 Hz (DC start) must NOT be missed.
    let bp_pts = [
        LoopGainPoint::from_complex(hz(10.0), Complex64::new(0.0, 0.0)),
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(1.0, (-120.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.5, (-150.0_f64).to_radians()),
        ),
    ];
    let m_bp = compute_stability_margins(&bp_pts);
    assert!(
        m_bp.phase_margin_deg
            .is_some_and(|pm| (pm - 60.0).abs() < 1e-9),
        "Defect C1: exact 0 dB crossing after m0 == 0 must be detected, got {:?}",
        m_bp.phase_margin_deg
    );

    let dc_start_pts = [
        LoopGainPoint::from_complex(hz(0.0), Complex64::new(10.0, 0.0)),
        LoopGainPoint::from_complex(
            hz(100.0),
            Complex64::from_polar(1.0, (-135.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.2, (-170.0_f64).to_radians()),
        ),
    ];
    let m_dc_start = compute_stability_margins(&dc_start_pts);
    assert!(
        m_dc_start
            .phase_margin_deg
            .is_some_and(|pm| (pm - 45.0).abs() < 1e-9),
        "Defect C1: exact 0 dB crossing after f0 == 0 must be detected, got {:?}",
        m_dc_start.phase_margin_deg
    );

    // Defect C2: Exact -180 deg phase crossing at p1 preceded by infinite-gain p0 (lossless pole)
    // must NOT be missed.
    let pole_pts = [
        LoopGainPoint::from_complex(hz(10.0), Complex64::new(f64::INFINITY, 0.0)),
        LoopGainPoint::from_complex(hz(100.0), Complex64::new(-2.0, 0.0)),
        LoopGainPoint::from_complex(hz(1000.0), Complex64::new(-2.0, -0.5)),
    ];
    let m_pole = compute_stability_margins(&pole_pts);
    let gm_pole_db =
        to_db(m_pole.gain_margin.expect(
            "Defect C2: exact -180 deg crossing after infinite-gain point must be detected",
        ));
    assert!(
        (gm_pole_db - (-20.0 * 2.0_f64.log10())).abs() < 1e-9,
        "Defect C2: expected GM -6.02 dB, got {gm_pole_db}"
    );
}

#[test]
fn round15_defect_d_unstable_corner_not_downgraded_by_none_crossover() {
    // Defect D: In synthesize_compensator, an unstable corner with negative phase margin
    // (Level::Error) must NOT be overwritten/downgraded to None (Warning/Open) by another
    // corner that has no 0 dB crossover.
    let make_plant = |k_cs: f64, delay_s: f64| PlantModel::CurrentMode {
        k_cs,
        load_resistance: ohm(3.3),
        capacitance: farad(100e-6),
        esr: ohm(0.02),
        switching_frequency: khz(400.0),
        q_p: 1.2,
        rhp_zero: None,
        delay: sec(delay_s),
    };
    let nom_plant = make_plant(5.0, 100e-9);
    let unstable_corner = make_plant(5.0, 25e-6); // large delay -> negative PM at crossover
    let dead_corner = make_plant(1e-9, 100e-9); // < 0 dB everywhere -> no 0 dB crossover (None)
    let target = CompensatorTarget::new(CompensatorKind::TypeII, khz(35.0), 60.0, ohm(10e3))
        .with_series_and_tolerance(PreferredSeries::E96, 0.0, 0.0);

    let design_mixed = synthesize_compensator(
        &nom_plant,
        &target,
        &[unstable_corner.clone(), dead_corner.clone()],
    )
    .unwrap();
    assert!(!design_mixed.all_corners_pass);
    assert!(
        design_mixed
            .worst_corner_margins
            .phase_margin_deg
            .is_some_and(|pm| pm <= 0.0),
        "Defect D: unstable negative-PM corner must not be downgraded to None by dead corner, got {:?}",
        design_mixed.worst_corner_margins.phase_margin_deg
    );
    assert!(
        design_mixed
            .worst_corner_margins
            .delay_margin
            .is_some_and(|dm| dm.into_base() <= 0.0),
        "Defect D: negative delay margin must not be downgraded to None, got {:?}",
        design_mixed.worst_corner_margins.delay_margin
    );
    // Order independence: [dead_corner, unstable_corner] must also preserve the negative PM!
    let design_mixed_rev =
        synthesize_compensator(&nom_plant, &target, &[dead_corner, unstable_corner]).unwrap();
    assert!(
        design_mixed_rev
            .worst_corner_margins
            .phase_margin_deg
            .is_some_and(|pm| pm <= 0.0),
        "Defect D (reversed order): unstable negative-PM corner must beat None regardless of order, got {:?}",
        design_mixed_rev.worst_corner_margins.phase_margin_deg
    );
}

#[test]
fn round16_wrap_pi_exact_crossings_dedup_and_margin_limit_validation() {
    // Case A: Decreasing dphi < 0 onto exact negative real -180 deg across all 1799 tenth-degree
    // starting angles (-0.1 deg .. -179.9 deg), including -179 deg -> -180 deg, plus continuation
    // and turnaround deduplication.
    let expected_gm_db = -20.0 * 2.0_f64.log10();
    for k in 1..1800 {
        let deg0 = -(k as f64) / 10.0;
        let p0 =
            LoopGainPoint::from_complex(hz(10.0), Complex64::from_polar(2.0, deg0.to_radians()));
        let p1 = LoopGainPoint::from_complex(hz(100.0), Complex64::new(-2.0, 0.0));
        let m_end = compute_stability_margins(&[p0, p1]);
        assert_eq!(
            m_end.phase_crossings.len(),
            1,
            "Case A endpoint deg0={deg0}: dropped or duplicated -180 deg crossing: {:?}",
            m_end.phase_crossings
        );
        assert_eq!(m_end.phase_crossings[0].0, hz(100.0));
        assert!((to_db(m_end.phase_crossings[0].1) - expected_gm_db).abs() < 1e-12);

        if k == 1790 {
            // Specific -179 deg -> -180 deg turnaround (-179 deg) and continuation (-181 deg).
            let p2_turn = LoopGainPoint::from_complex(
                hz(1000.0),
                Complex64::from_polar(2.0, (-179.0_f64).to_radians()),
            );
            let p2_cont = LoopGainPoint::from_complex(
                hz(1000.0),
                Complex64::from_polar(2.0, (-181.0_f64).to_radians()),
            );
            let m_turn = compute_stability_margins(&[p0, p1, p2_turn]);
            assert_eq!(
                m_turn.phase_crossings.len(),
                1,
                "Case A turnaround (-179 -> -180 -> -179) must not double-emit: {:?}",
                m_turn.phase_crossings
            );
            let m_cont = compute_stability_margins(&[p0, p1, p2_cont]);
            assert_eq!(
                m_cont.phase_crossings.len(),
                1,
                "Case A continuation (-179 -> -180 -> -181) must not double-emit: {:?}",
                m_cont.phase_crossings
            );
        }
    }

    // Case B: Zero-wraparound increasing dphi > 0 (0 deg -> +deg1 -> +180 deg) across all 1799
    // tenth-degree intermediate angles (+0.1 deg .. +179.9 deg), including 0 -> +1.1 -> +180 deg,
    // plus turnaround and continuation deduplication.
    let p_zero = LoopGainPoint::from_complex(hz(10.0), Complex64::new(2.0, 0.0));
    let p_neg = LoopGainPoint::from_complex(hz(1000.0), Complex64::new(-2.0, 0.0));
    for k in 1..1800 {
        let deg1 = (k as f64) / 10.0;
        let p_mid =
            LoopGainPoint::from_complex(hz(100.0), Complex64::from_polar(2.0, deg1.to_radians()));
        let m_end = compute_stability_margins(&[p_zero, p_mid, p_neg]);
        assert_eq!(
            m_end.phase_crossings.len(),
            1,
            "Case B endpoint deg1={deg1}: dropped or duplicated +180 deg crossing: {:?}",
            m_end.phase_crossings
        );
        assert_eq!(m_end.phase_crossings[0].0, hz(1000.0));
        assert!((to_db(m_end.phase_crossings[0].1) - expected_gm_db).abs() < 1e-12);

        if k == 11 {
            // Specific 0 -> +1.1 -> +180 deg turnaround (+179 deg) and continuation (+181 deg).
            let p_turn = LoopGainPoint::from_complex(
                hz(10_000.0),
                Complex64::from_polar(2.0, 179.0_f64.to_radians()),
            );
            let p_cont = LoopGainPoint::from_complex(
                hz(10_000.0),
                Complex64::from_polar(2.0, 181.0_f64.to_radians()),
            );
            let m_turn = compute_stability_margins(&[p_zero, p_mid, p_neg, p_turn]);
            assert_eq!(
                m_turn.phase_crossings.len(),
                1,
                "Case B turnaround (0 -> +1.1 -> +180 -> +179) must not double-emit: {:?}",
                m_turn.phase_crossings
            );
            let m_cont = compute_stability_margins(&[p_zero, p_mid, p_neg, p_cont]);
            assert_eq!(
                m_cont.phase_crossings.len(),
                1,
                "Case B continuation (0 -> +1.1 -> +180 -> +181) must not double-emit: {:?}",
                m_cont.phase_crossings
            );
        }
    }

    // Case C: Tiny phase-step accumulation (|delta| = 1e-16 <= 2.22e-16) must not be zeroed out
    // by wrap_pi. Accumulate 2000 steps of +1e-16 rad and -1e-16 rad to an exact 0 dB gain crossing.
    for sign in [1.0_f64, -1.0_f64] {
        let steps = 2000usize;
        let step_rad = sign * 1.0e-16;
        let mut pts = Vec::with_capacity(steps + 1);
        for s in 0..=steps {
            let mag = if s == steps { 1.0 } else { 2.0 };
            let ang = (s as f64) * step_rad;
            pts.push(LoopGainPoint::from_complex(
                hz(10.0 + s as f64),
                Complex64::from_polar(mag, ang),
            ));
        }
        let m = compute_stability_margins(&pts);
        let expected_pm = (PI + (steps as f64) * step_rad).to_degrees();
        let got_pm = m.phase_margin_deg.expect("must detect exact 0 dB endpoint");
        assert!(
            (got_pm - expected_pm).abs() < 1e-13,
            "Case C sign={sign}: tiny 1e-16 rad steps were zeroed or drifted: got={got_pm:.16} want={expected_pm:.16}"
        );
        // Confirm it actually moved away from 180.0 deg (old wrap_pi produced exactly 180.0 deg).
        assert!(
            (got_pm - 180.0).abs() > 5.0e-12,
            "Case C sign={sign}: phase did not accumulate: got={got_pm:.16}"
        );
    }

    // Multi-step -540 deg endpoint, turnaround, and continuation deduplication across step sizes
    // that incur both +1 ULP and -1 ULP unwrapping drift (e.g. 17, 23, 37, 71 deg).
    for step_deg in [13.0_f64, 17.0, 23.0, 37.0, 71.0] {
        let mut base = Vec::new();
        let mut d = 0.0_f64;
        let mut f_hz = 10.0_f64;
        while d > -540.0 + 1e-9 {
            base.push(LoopGainPoint::from_complex(
                hz(f_hz),
                Complex64::from_polar(2.0, d.to_radians()),
            ));
            d -= step_deg;
            f_hz *= 1.1;
        }
        let f_540 = hz(f_hz);
        base.push(LoopGainPoint::from_complex(
            f_540,
            Complex64::new(-4.0, 0.0),
        ));

        // Endpoint at -540 deg: crosses -180 deg and lands on exact -540 deg => 2 crossings.
        let m_end = compute_stability_margins(&base);
        assert_eq!(
            m_end.phase_crossings.len(),
            2,
            "multi-step -540 endpoint (step={step_deg}): {:?}",
            m_end.phase_crossings
        );
        assert_eq!(m_end.phase_crossings[1].0, f_540);
        assert!((to_db(m_end.phase_crossings[1].1) - (-20.0 * 4.0_f64.log10())).abs() < 1e-12);

        // Turnaround at -540 deg (-540 -> -530): must stay exactly 2 crossings.
        let mut turn = base.clone();
        turn.push(LoopGainPoint::from_complex(
            hz(f_hz * 1.1),
            Complex64::from_polar(2.0, (-530.0_f64).to_radians()),
        ));
        let m_turn = compute_stability_margins(&turn);
        assert_eq!(
            m_turn.phase_crossings.len(),
            2,
            "multi-step -540 turnaround (step={step_deg}): {:?}",
            m_turn.phase_crossings
        );

        // Continuation past -540 deg (-540 -> -550): must stay exactly 2 crossings.
        let mut cont = base;
        cont.push(LoopGainPoint::from_complex(
            hz(f_hz * 1.1),
            Complex64::from_polar(2.0, (-550.0_f64).to_radians()),
        ));
        let m_cont = compute_stability_margins(&cont);
        assert_eq!(
            m_cont.phase_crossings.len(),
            2,
            "multi-step -540 continuation (step={step_deg}): {:?}",
            m_cont.phase_crossings
        );
    }

    // Deduplication after skipped segments (f0 == 0 DC start and m0 == +inf pole start).
    for first in [
        LoopGainPoint::from_complex(hz(0.0), Complex64::new(10.0, 0.0)),
        LoopGainPoint::from_complex(hz(10.0), Complex64::new(f64::INFINITY, 0.0)),
    ] {
        let exact_p1 = LoopGainPoint::from_complex(hz(100.0), Complex64::new(-2.0, 0.0));
        for next_deg in [-190.0_f64, -170.0_f64] {
            let p2 = LoopGainPoint::from_complex(
                hz(1000.0),
                Complex64::from_polar(2.0, next_deg.to_radians()),
            );
            let m = compute_stability_margins(&[first, exact_p1, p2]);
            assert_eq!(
                m.phase_crossings.len(),
                1,
                "exact -180 deg after skipped segment must not double-emit (next_deg={next_deg}): {:?}",
                m.phase_crossings
            );
            assert_eq!(m.phase_crossings[0].0, hz(100.0));
        }
    }

    // Item 2: LoopMarginLimits::satisfied_by rejects negative, infinite, and NaN limits on all 5
    // fields (matching electra-review/src/switching.rs), including min_gain_margin = +inf with
    // gain_margin = None.
    let first_order_pts = [
        LoopGainPoint::from_complex(
            hz(10.0),
            Complex64::from_polar(10.0, (-70.0_f64).to_radians()),
        ),
        LoopGainPoint::from_complex(
            hz(1000.0),
            Complex64::from_polar(0.1, (-80.0_f64).to_radians()),
        ),
    ];
    let m_no_gm = compute_stability_margins(&first_order_pts);
    assert!(m_no_gm.gain_margin.is_none());
    assert!(LoopMarginLimits::default().satisfied_by(&m_no_gm));

    // Zero limits are finite and non-negative, so healthy margins satisfy them.
    let zero_limits =
        LoopMarginLimits::new(0.0, amp_db(0.0), 10.0, 10.0).with_min_delay_margin(sec(0.0));
    assert!(zero_limits.satisfied_by(&m_no_gm));

    let invalid_limits = [
        LoopMarginLimits::new(-1.0, amp_db(10.0), 2.0, 1.5),
        LoopMarginLimits::new(f64::NEG_INFINITY, amp_db(10.0), 2.0, 1.5),
        LoopMarginLimits::new(f64::INFINITY, amp_db(10.0), 2.0, 1.5),
        LoopMarginLimits::new(f64::NAN, amp_db(10.0), 2.0, 1.5),
        LoopMarginLimits::new(45.0, amp_db(-1.0), 2.0, 1.5),
        LoopMarginLimits::new(
            45.0,
            AmplitudeLevel::from_unit::<Neper>(f64::NEG_INFINITY),
            2.0,
            1.5,
        ),
        LoopMarginLimits::new(
            45.0,
            AmplitudeLevel::from_unit::<Neper>(f64::INFINITY),
            2.0,
            1.5,
        ),
        LoopMarginLimits::new(45.0, AmplitudeLevel::from_unit::<Neper>(f64::NAN), 2.0, 1.5),
        LoopMarginLimits::new(45.0, amp_db(10.0), -1.0, 1.5),
        LoopMarginLimits::new(45.0, amp_db(10.0), f64::NEG_INFINITY, 1.5),
        LoopMarginLimits::new(45.0, amp_db(10.0), f64::INFINITY, 1.5),
        LoopMarginLimits::new(45.0, amp_db(10.0), f64::NAN, 1.5),
        LoopMarginLimits::new(45.0, amp_db(10.0), 2.0, -1.0),
        LoopMarginLimits::new(45.0, amp_db(10.0), 2.0, f64::NEG_INFINITY),
        LoopMarginLimits::new(45.0, amp_db(10.0), 2.0, f64::INFINITY),
        LoopMarginLimits::new(45.0, amp_db(10.0), 2.0, f64::NAN),
        LoopMarginLimits::default().with_min_delay_margin(sec(-1e-6)),
        LoopMarginLimits::default().with_min_delay_margin(sec(f64::NEG_INFINITY)),
        LoopMarginLimits::default().with_min_delay_margin(sec(f64::INFINITY)),
        LoopMarginLimits::default().with_min_delay_margin(sec(f64::NAN)),
    ];
    for (idx, lim) in invalid_limits.iter().enumerate() {
        assert!(
            !lim.satisfied_by(&m_no_gm),
            "invalid limit #{idx} ({lim:?}) must fail satisfied_by on gain_margin=None"
        );
    }
    // Also verify with a finite positive gain_margin and +inf gain_margin.
    let mut m_pos_gm = m_no_gm.clone();
    m_pos_gm.gain_margin = Some(amp_db(20.0));
    for (idx, lim) in invalid_limits.iter().enumerate() {
        assert!(
            !lim.satisfied_by(&m_pos_gm),
            "invalid limit #{idx} ({lim:?}) must fail satisfied_by on finite gain_margin"
        );
    }
    let mut m_inf_gm = m_no_gm;
    m_inf_gm.gain_margin = Some(AmplitudeLevel::from_unit::<Neper>(f64::INFINITY));
    assert!(LoopMarginLimits::default().satisfied_by(&m_inf_gm));
    for (idx, lim) in invalid_limits.iter().enumerate() {
        assert!(
            !lim.satisfied_by(&m_inf_gm),
            "invalid limit #{idx} ({lim:?}) must fail satisfied_by on +inf gain_margin"
        );
    }

    // Sub-ULP near-negative-real Q3->Q2 (e.g. pure transport delay at f = 1/(2*Td)) and Q2->Q3
    // crossings, both at points[0] and after a skipped DC point, plus consecutive exact neg-real
    // points and negative-zero imaginary parts (-0.0).
    let td = 0.5e-3;
    let delay_pt = |f_hz: f64| {
        let phase = -2.0 * PI * f_hz * td;
        LoopGainPoint::from_complex(
            hz(f_hz),
            Complex64::new(2.0, 0.0) * Complex64::from_polar(1.0, phase),
        )
    };
    let p_td_1000 = delay_pt(1000.0); // im = -2.45e-16 < 0 (Q3), arg == -PI
    let p_td_1100 = delay_pt(1100.0); // im = +0.618 > 0 (Q2)
    assert!(p_td_1000.loop_gain.im < 0.0 && p_td_1100.loop_gain.im > 0.0);
    let m_td_start = compute_stability_margins(&[p_td_1000, p_td_1100]);
    assert_eq!(m_td_start.phase_crossings.len(), 1);
    assert_eq!(m_td_start.phase_crossings[0].0, hz(1000.0));
    assert!((to_db(m_td_start.phase_crossings[0].1) - expected_gm_db).abs() < 1e-12);

    let p_dc = LoopGainPoint::from_complex(hz(0.0), Complex64::new(2.0, 0.0));
    let m_td_after_dc = compute_stability_margins(&[p_dc, p_td_1000, p_td_1100]);
    assert_eq!(m_td_after_dc.phase_crossings.len(), 1);
    assert_eq!(m_td_after_dc.phase_crossings[0].0, hz(1000.0));

    // Consecutive distinct-frequency exact negative-real points followed by turnaround/continuation.
    for im_sign in [0.0_f64, -0.0_f64] {
        let p_c0 = LoopGainPoint::from_complex(hz(100.0), Complex64::new(-0.5, im_sign));
        let p_c1 = LoopGainPoint::from_complex(hz(200.0), Complex64::new(-2.0, im_sign));
        for next_deg in [-170.0_f64, -190.0_f64] {
            let p_c2 = LoopGainPoint::from_complex(
                hz(300.0),
                Complex64::from_polar(2.0, next_deg.to_radians()),
            );
            let m = compute_stability_margins(&[p_c0, p_c1, p_c2]);
            assert_eq!(
                m.phase_crossings.len(),
                2,
                "consecutive exact neg-real (im={im_sign:?}, next={next_deg}) must emit both crossings: {:?}",
                m.phase_crossings
            );
            assert_eq!(m.phase_crossings[0].0, hz(100.0));
            assert_eq!(m.phase_crossings[1].0, hz(200.0));
            assert!((to_db(m.phase_crossings[0].1) - (20.0 * 2.0_f64.log10())).abs() < 1e-12);
            assert!((to_db(m.phase_crossings[1].1) - expected_gm_db).abs() < 1e-12);
        }
    }

    // Negative-zero imaginary part (-2.0, -0.0) in Case A (-179 -> -180) and Case B (0 -> +1.1 -> +180).
    let p_neg0 = LoopGainPoint::from_complex(hz(1000.0), Complex64::new(-2.0, -0.0));
    let p_m179 = LoopGainPoint::from_complex(
        hz(10.0),
        Complex64::from_polar(2.0, (-179.0_f64).to_radians()),
    );
    let p_p1_1 =
        LoopGainPoint::from_complex(hz(100.0), Complex64::from_polar(2.0, 1.1_f64.to_radians()));
    let p_m179_after = LoopGainPoint::from_complex(
        hz(10_000.0),
        Complex64::from_polar(2.0, (-179.0_f64).to_radians()),
    );
    let p_p179_after = LoopGainPoint::from_complex(
        hz(10_000.0),
        Complex64::from_polar(2.0, 179.0_f64.to_radians()),
    );
    assert_eq!(
        compute_stability_margins(&[p_m179, p_neg0])
            .phase_crossings
            .len(),
        1
    );
    assert_eq!(
        compute_stability_margins(&[p_m179, p_neg0, p_m179_after])
            .phase_crossings
            .len(),
        1
    );
    assert_eq!(
        compute_stability_margins(&[p_zero, p_p1_1, p_neg0])
            .phase_crossings
            .len(),
        1
    );
    assert_eq!(
        compute_stability_margins(&[p_zero, p_p1_1, p_neg0, p_p179_after])
            .phase_crossings
            .len(),
        1
    );
}
