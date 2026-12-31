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
