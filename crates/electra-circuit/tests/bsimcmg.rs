//! Comprehensive verification and golden tests for native pure-Rust CMC BSIM-CMG (`LEVEL=72`, `#433`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, Frequency, ThermodynamicTemperature,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec,
};
use electra_circuit::semiconductor::{
    BsimCmg, BsimCmgGeomod, BsimCmgSpec, CompactModelPlugin, DynCompactCharge, DynCompactLoad,
    Polarity,
};
use electra_circuit::{Dimensionless, parse_nonlinear};

const K_B: f64 = 1.380_649e-23;

fn eval_id_gds(model: &BsimCmg, vd: f64, vg: f64, vs: f64, vb: f64) -> (f64, f64, f64) {
    let volts = [vd - vb, vg - vb, vs - vb, 0.0];
    let load = model.load(&volts).expect("BsimCmg load must succeed");
    (load.currents[0], load.jacobian[1], load.jacobian[0])
}

#[test]
fn nmos_geomod_hierarchy_and_quantum_confinement() {
    let t = ThermodynamicTemperature::from_base(300.15);
    let mut lambdas = Vec::new();
    let mut dibl_shifts = Vec::new();

    for geomod in [
        BsimCmgGeomod::DoubleGate,
        BsimCmgGeomod::FinFet,
        BsimCmgGeomod::QuadGate,
        BsimCmgGeomod::CylindricalGaa,
    ] {
        let mut spec = BsimCmgSpec::default_for(Polarity::N);
        spec.geomod = geomod;
        spec.length = 20e-9;
        spec.tfin = 10e-9;
        spec.hfin = 30e-9;
        spec.eot = 1.0e-9;
        let m = BsimCmg::new(&spec, t).expect("valid geomod spec");
        lambdas.push(m.natural_length());

        // Compare subthreshold drain current at Vd = 0.05 V vs Vd = 0.8 V to measure DIBL ratio.
        let (id_lo, _, _) = eval_id_gds(&m, 0.05, 0.25, 0.0, 0.0);
        let (id_hi, _, _) = eval_id_gds(&m, 0.80, 0.25, 0.0, 0.0);
        assert!(
            id_lo > 0.0 && id_hi > id_lo,
            "positive subthreshold current: lo={id_lo:.4e}, hi={id_hi:.4e}"
        );
        dibl_shifts.push(id_hi / id_lo);

        // Verify strong-inversion turn-on.
        let (id_on, gm_on, _) = eval_id_gds(&m, 0.8, 1.0, 0.0, 0.0);
        assert!(
            id_on > 1e-5 && gm_on > 0.0,
            "geomod={geomod:?} id_on={id_on}"
        );
    }

    // Electrostatic natural length must strictly improve DG > FinFET > QuadGate > GAA.
    for w in lambdas.windows(2) {
        assert!(
            w[0] > w[1],
            "expected monotonic natural-length improvement across GEOMOD=0..3: {lambdas:?}"
        );
    }
    // Better natural length => smaller DIBL ratio from DG down to GAA.
    assert!(
        dibl_shifts[3] < dibl_shifts[0],
        "GAA must exhibit less DIBL than DG: {dibl_shifts:?}"
    );

    // Quantum confinement (QMFACTOR > 0) raises V_th and reduces current at fixed V_g.
    let mut s0 = BsimCmgSpec::default_for(Polarity::N);
    s0.qmfactor = 0.0;
    let mut s_qm = s0;
    s_qm.qmfactor = 2.5;
    let m0 = BsimCmg::new(&s0, t).unwrap();
    let m_qm = BsimCmg::new(&s_qm, t).unwrap();
    let (id0, _, _) = eval_id_gds(&m0, 0.8, 0.4, 0.0, 0.0);
    let (id_qm, _, _) = eval_id_gds(&m_qm, 0.8, 0.4, 0.0, 0.0);
    assert!(
        id_qm < id0 * 0.5,
        "QMFACTOR=2.5 must visibly raise V_th: id0={id0:.4e}, id_qm={id_qm:.4e}"
    );

    // C2: higher NSD increases built-in potential V_bi and thus SCE shift (higher subthreshold I_d).
    let mut s_nsd_lo = s0;
    s_nsd_lo.nsd = 1e24;
    let mut s_nsd_hi = s0;
    s_nsd_hi.nsd = 2e26;
    let m_lo = BsimCmg::new(&s_nsd_lo, t).unwrap();
    let m_hi = BsimCmg::new(&s_nsd_hi, t).unwrap();
    let (id_nsd_lo, _, _) = eval_id_gds(&m_lo, 0.5, 0.1, 0.0, 0.0);
    let (id_nsd_hi, _, _) = eval_id_gds(&m_hi, 0.5, 0.1, 0.0, 0.0);
    assert!(
        id_nsd_hi > id_nsd_lo,
        "higher NSD must increase V_bi-driven SCE: {id_nsd_lo:.4e} vs {id_nsd_hi:.4e}"
    );
}

#[test]
fn gummel_symmetry_below_1e14() {
    let t = ThermodynamicTemperature::from_base(300.15);
    for polarity in [Polarity::N, Polarity::P] {
        let mut spec = BsimCmgSpec::default_for(polarity);
        spec.js = 0.0; // Isolate pure channel symmetry.
        let m = BsimCmg::new(&spec, t).unwrap();
        let s = match polarity {
            Polarity::N => 1.0,
            Polarity::P => -1.0,
        };
        let vg = s * 0.8;
        let vb = 0.0;
        for vx in [1e-4, 1e-2, 0.1, 0.35] {
            let l_pos = m.load(&[vx - vb, vg - vb, -vx - vb, 0.0]).unwrap();
            let l_neg = m.load(&[-vx - vb, vg - vb, vx - vb, 0.0]).unwrap();
            let id_pos = l_pos.currents[0];
            let id_neg = l_neg.currents[0];
            let scale = id_pos.abs().max(1e-18);
            let sym_err = (id_pos + id_neg).abs() / scale;
            assert!(
                sym_err < 1e-14,
                "polarity={polarity:?} vx={vx}: Gummel symmetry err={sym_err:.3e}"
            );

            // Check Ward-Dutton charge symmetry: Q_d(+vx) == Q_s(-vx)
            let q_pos = m.stored(&[vx - vb, vg - vb, -vx - vb, 0.0]).unwrap();
            let q_neg = m.stored(&[-vx - vb, vg - vb, vx - vb, 0.0]).unwrap();
            // Star stores: stores[i] = [i, 3] for i = 0(D), 1(G), 2(S).
            let qd_pos = q_pos.charges[0];
            let qs_neg = q_neg.charges[2];
            let q_err = (qd_pos - qs_neg).abs() / qd_pos.abs().max(1e-24);
            assert!(
                q_err < 1e-14,
                "polarity={polarity:?} vx={vx}: charge symmetry err={q_err:.3e}"
            );
        }
    }
}

#[test]
fn nyquist_thermal_noise_exact_at_zero_vds() {
    let t = ThermodynamicTemperature::from_base(300.15);
    let mut spec = BsimCmgSpec::default_for(Polarity::N);
    spec.js = 0.0;
    let m = BsimCmg::new(&spec, t).unwrap();

    for vg in [0.1, 0.35, 0.6, 1.0] {
        let volts = [0.0, vg, 0.0, 0.0];
        let load = m.load(&volts).unwrap();
        let g_ds0 = load.jacobian[0]; // dI_d / dV_d at V_ds = 0
        let ns = m.noise_sources(&volts, t);
        let white = ns[0].white_psd_a2_per_hz;
        let nyquist = 4.0 * K_B * t.into_base() * g_ds0;
        let rel_err = (white - nyquist).abs() / nyquist;
        assert!(
            rel_err < 1e-9,
            "vg={vg}: Nyquist mismatch rel_err={rel_err:.3e} (white={white:.6e}, 4kTg={nyquist:.6e})"
        );
    }
}

#[test]
fn finite_difference_jacobian_and_charge_conservation_4pin_and_5pin_sh() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // 1. 4-pin isothermal NMOS with overlap & junction capacitances.
    let mut spec4 = BsimCmgSpec::default_for(Polarity::N);
    spec4.cgso = 2e-10;
    spec4.cgdo = 2e-10;
    spec4.cgbo = 1e-10;
    spec4.cjs = 5e-15;
    spec4.cjd = 5e-15;
    spec4.ptwg = 0.25;
    spec4.ud = 0.15;
    let m4 = BsimCmg::new(&spec4, t).unwrap();
    check_fd_load_and_charge(&m4, &[0.75, 0.85, 0.10, 0.0], 1e-6, 1e-7);
    // Also exercise forward-biased body junction derivatives well above f64 quantization.
    check_fd_load_and_charge(&m4, &[0.75, 0.85, -0.35, 0.0], 1e-6, 1e-7);

    // 2. 5-pin self-heating NMOS with internal RD/RS/RG and CTH0.
    let mut spec5 = spec4;
    spec5.external_terminals = 5;
    spec5.shmod = 1;
    spec5.rth0 = 800.0;
    spec5.cth0 = 2e-9;
    spec5.rd = 15.0;
    spec5.rs = 12.0;
    spec5.rg = 20.0;
    let m5 = BsimCmg::new(&spec5, t).unwrap();
    assert!(m5.uses_ground_reference());
    assert!(m5.is_self_heating());
    // Nodes: 0=D, 1=G, 2=S, 3=B, 4=T, 5=di, 6=gi, 7=si, 8=gnd
    assert_eq!(m5.total_nodes(), 9);
    assert!(
        m5.paths().contains(&[4, 8]),
        "C3: [t, gnd] must be in paths()"
    );
    let v5 = [0.90, 0.85, 0.05, 0.0, 12.0, 0.84, 0.85, 0.08, 0.0];
    check_fd_load_and_charge(&m5, &v5, 1e-6, 1e-7);

    // 3. 5-pin non-self-heating (inert thermal pin): `[t, gnd]` in both paths() and junctions() (C3).
    let mut spec5_off = spec4;
    spec5_off.external_terminals = 5;
    spec5_off.shmod = 0;
    spec5_off.rth0 = 0.0;
    let m5_off = BsimCmg::new(&spec5_off, t).unwrap();
    assert!(m5_off.uses_ground_reference());
    assert!(m5_off.paths().contains(&[4, 5]));
    assert!(m5_off.junctions().contains(&[4, 5]));

    // 4. Exact-preserving limit() checks: unchanged skip, |ΔT| <= 25 K, non-gnd re-referencing.
    let old4 = [0.6, 0.7, 0.1, 0.0];
    let new4 = [0.61, 0.71, 0.1, 0.0];
    let mut out4 = [0.0; 4];
    m4.limit(&new4, &old4, &mut out4);
    assert_eq!(out4, new4, "unchanged limit() must preserve exact bits");

    let old5 = [0.9, 0.85, 0.05, 0.0, 5.0, 0.84, 0.85, 0.08, 0.0];
    let new5 = [0.9, 0.85, 0.05, 0.0, 80.0, 0.84, 0.85, 0.08, 0.0];
    let mut out5 = [0.0; 9];
    m5.limit(&new5, &old5, &mut out5);
    assert!(
        (out5[4] - 30.0).abs() < 1e-12,
        "ΔT step must be clamped to +25 K: got {}",
        out5[4]
    );
}

fn check_fd_load_and_charge(model: &BsimCmg, volts: &[f64], h: f64, tol: f64) {
    let m = model.total_nodes();
    let mut base_load = DynCompactLoad::zeros(m);
    model.load_into(volts, &mut base_load).unwrap();
    // Exact KCL conservation: sum of all node currents == 0.
    let i_sum: f64 = base_load.currents.iter().sum();
    let i_scale = base_load
        .currents
        .iter()
        .map(|x| x.abs())
        .fold(1e-12, f64::max);
    assert!(
        i_sum.abs() <= 1e-12 * i_scale,
        "KCL violated: sum={i_sum:.3e}"
    );

    let mut base_q = DynCompactCharge::default();
    model.stored_into(volts, &mut base_q).unwrap();

    for j in 0..m {
        let mut vp = volts.to_vec();
        let mut vm = volts.to_vec();
        vp[j] += h;
        vm[j] -= h;

        let lp = model.load(&vp).unwrap();
        let lm = model.load(&vm).unwrap();
        for i in 0..m {
            let fd = (lp.currents[i] - lm.currents[i]) / (2.0 * h);
            let ana = base_load.jacobian[i * m + j];
            let abs_tol =
                tol * ana.abs().max(fd.abs()).max(1e-9) + 1e-13 * base_load.currents[i].abs() / h;
            assert!(
                (ana - fd).abs() <= abs_tol,
                "dI[{i}]/dV[{j}] mismatch: ana={ana:.8e}, fd={fd:.8e}, diff={:.3e}, tol={abs_tol:.3e}",
                (ana - fd).abs()
            );
        }

        let qp = model.stored(&vp).unwrap();
        let qm = model.stored(&vm).unwrap();
        for p in 0..base_q.charges.len() {
            let fd = (qp.charges[p] - qm.charges[p]) / (2.0 * h);
            let ana = base_q.gradient[p * m + j];
            let abs_tol =
                tol * ana.abs().max(fd.abs()).max(1e-18) + 1e-13 * base_q.charges[p].abs() / h;
            assert!(
                (ana - fd).abs() <= abs_tol,
                "dQ[{p}]/dV[{j}] mismatch: ana={ana:.8e}, fd={fd:.8e}, diff={:.3e}, tol={abs_tol:.3e}",
                (ana - fd).abs()
            );
        }
    }
}

#[test]
fn corrected_pmos_c1_sweep_and_m4_flicker_scaling_c7() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // Corrected PMOS (C1): PHIG = 4.80 eV across V_g in {0.0, -0.4, -0.7, -1.0} at V_d = -1.0 V.
    let mut pspec = BsimCmgSpec::default_for(Polarity::P);
    pspec.phig = 4.80;
    pspec.js = 0.0;
    let pmos = BsimCmg::new(&pspec, t).unwrap();

    let vgs = [0.0, -0.4, -0.7, -1.0];
    let mut ids = Vec::new();
    for vg in vgs {
        let (id, gm, _) = eval_id_gds(&pmos, -1.0, vg, 0.0, 0.0);
        assert!(
            id < 0.0,
            "PMOS drain current must be negative at Vg={vg}: {id}"
        );
        assert!(gm > 0.0, "PMOS dI_d/dV_g must be positive at Vg={vg}: {gm}");
        ids.push(id);
    }
    // Off-state leakage at V_g = 0 is sub-pA, turning on monotonically over > 9 decades to strong inversion!
    assert!(
        ids[0].abs() < 1e-11,
        "C1 PMOS off-state leakage at Vg=0 must be tiny: {:.4e}",
        ids[0]
    );
    assert!(
        ids[1].abs() > ids[0].abs() * 1e6,
        "PMOS must turn on sharply by Vg=-0.4 V: {:.4e} vs {:.4e}",
        ids[1],
        ids[0]
    );
    assert!(
        ids[2].abs() > ids[1].abs() * 1e2 && ids[3].abs() > ids[2].abs() * 2.0,
        "PMOS must continue rising through -0.7 V and -1.0 V: {ids:?}"
    );
    // Verify subthreshold slope between V_g = 0 and V_g = -0.4 is ~60 mV/dec.
    let ss_mv = 1000.0 * 0.4 / (ids[1].abs() / ids[0].abs()).log10();
    assert!(
        (58.0..=62.0).contains(&ss_mv),
        "PMOS subthreshold slope must be ~60 mV/dec, got {ss_mv:.3} mV/dec"
    );

    // C7: M = 4 parallel flicker and thermal noise scaling.
    let mut s1 = BsimCmgSpec::default_for(Polarity::N);
    s1.kf = 1e-24;
    s1.af = 1.4;
    s1.ef = 1.15;
    s1.multiplier = 1.0;
    let mut s4 = s1;
    s4.multiplier = 4.0;
    let m1 = BsimCmg::new(&s1, t).unwrap();
    let m4 = BsimCmg::new(&s4, t).unwrap();
    let bias = [0.8, 0.9, 0.0, 0.0];
    let n1 = m1.noise_sources(&bias, t);
    let n4 = m4.noise_sources(&bias, t);
    let white_ratio = n4[0].white_psd_a2_per_hz / n1[0].white_psd_a2_per_hz;
    let flk_ratio = n4[0].flicker_psd_1hz / n1[0].flicker_psd_1hz;
    assert!(
        (white_ratio - 4.0).abs() < 1e-12,
        "white noise must scale linearly with M=4: got {white_ratio}"
    );
    assert!(
        (flk_ratio - 4.0).abs() < 1e-12,
        "C7 flicker noise must scale linearly with M=4 for any AF: got {flk_ratio}"
    );
}

#[test]
fn five_pin_self_heating_and_full_spice_deck_analyses() {
    // 1. 5-pin BSIM-CMG self-heating DC + internal resistor Johnson noise deck.
    let sh_deck = "\
* 5-pin BSIM-CMG self-heating verification
VDD vdd 0 1.0
VG g 0 0.9
M1 vdd g 0 0 tj fin_sh NFIN=20
.model fin_sh bsimcmg(L=30n TFIN=10n HFIN=30n EOT=1n PHIG=4.35 U0=0.03 VSAT=1e5
+ SHMOD=1 RTH0=1500 CTH0=1n RD=10 RS=10 RG=5 KF=1e-24 AF=1.0 EF=1.1)
.end
";
    let parsed_sh = parse_nonlinear(sh_deck).unwrap();
    let ckt_sh = parsed_sh.build().unwrap();
    let opts = NewtonOptions::default();
    let dc_sh = ckt_sh.operating_point(opts).unwrap();
    let dt = dc_sh.voltage("tj").unwrap().into_base();
    let id = dc_sh
        .devices()
        .find(|(n, _)| n.eq_ignore_ascii_case("M1"))
        .unwrap()
        .1[0]
        .into_base();
    let p_diss = id * 1.0;
    let expected_dt = p_diss * 1500.0;
    assert!(
        dt > 0.1 && (dt - expected_dt).abs() / expected_dt < 1e-6,
        "5-pin self-heating ΔT={dt:.9} K must equal P_diss*RTH0={expected_dt:.9} K"
    );

    // Verify self-heated internal resistor Johnson noise labels (`M1:rd_th`, `M1:rs_th`, `M1:rg_th`)
    // and `M1:flicker` appear in `.NOISE`.
    let ac_sh = ckt_sh.small_signal(opts).unwrap();
    let ns_sh = ac_sh
        .noise_sweep(
            &NoiseSpec {
                output_positive: "tj".into(),
                output_negative: None,
                input_source: Some("VG".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(10.0), Frequency::from_base(1e5)],
        )
        .unwrap();
    let labels: Vec<&str> = ns_sh.points[0]
        .contributions
        .iter()
        .map(|(l, _)| l.as_str())
        .collect();
    for expected in ["M1:ch_th", "M1:flicker", "M1:rd_th", "M1:rs_th", "M1:rg_th"] {
        assert!(
            labels.contains(&expected),
            "missing noise contributor {expected} in {labels:?}"
        );
    }

    // 2. Full common-source BSIM-CMG amplifier deck via NMOS LEVEL=72 across DC, AC, TRAN, HB, NOISE.
    let amp_deck = "\
* BSIM-CMG LEVEL=72 common-source amplifier
VDD vdd 0 1.2
VIN in 0 0.72
RG in g 500
RD vdd d 1.5k
CL d 0 50f
M1 d g 0 0 fin_n L=30n NFIN=10
.model fin_n nmos(LEVEL=72 GEOMOD=1 TFIN=10n HFIN=30n EOT=1n PHIG=4.35 U0=0.03
+ VSAT=1e5 CGSO=2e-10 CGDO=2e-10 CJS=2e-15 CJD=2e-15 KF=1e-24 AF=1.0 EF=1.2)
.end
";
    let parsed_amp = parse_nonlinear(amp_deck).unwrap();
    let ckt = parsed_amp.build().unwrap();
    let dc = ckt.operating_point(opts).unwrap();
    let vd_dc = dc.voltage("d").unwrap().into_base();
    assert!(
        (0.1..1.15).contains(&vd_dc),
        "amplifier must bias in active region: vd={vd_dc}"
    );

    // AC sweep: gain rolls off at 10 GHz vs 1 kHz.
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac = ckt
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let av_lf = ac
        .solve(Frequency::from_base(1e3))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base()
        .norm();
    let av_hf = ac
        .solve(Frequency::from_base(10e9))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base()
        .norm();
    assert!(
        av_lf > 1.0 && av_hf < av_lf,
        "AC gain must be > 1 at LF and roll off at HF: lf={av_lf:.3}, hf={av_hf:.3}"
    );

    // TR-BDF2 transient step response.
    let tran_deck = "\
* BSIM-CMG TR-BDF2 transient
VDD vdd 0 1.2
VIN in 0 PULSE(0.55 0.85 0.5n 0.5n 0.5n 4n 10n)
RG in g 500
RD vdd d 1.5k
CL d 0 50f
M1 d g 0 0 fin_n L=30n NFIN=10
.model fin_n nmos(LEVEL=72 GEOMOD=1 TFIN=10n HFIN=30n EOT=1n PHIG=4.35 U0=0.03
+ VSAT=1e5 CGSO=2e-10 CGDO=2e-10)
.tran 0.2n 4n
.end
";
    let parsed_tran = parse_nonlinear(tran_deck).unwrap();
    let tckt = parsed_tran.build().unwrap();
    let tr = tckt.transient(opts).unwrap();
    let sample_v = |idx: usize, node: &str| {
        tr.samples[idx]
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(node))
            .unwrap()
            .1
            .into_base()
    };
    let vd_start = sample_v(0, "d");
    let vd_end = sample_v(tr.samples.len() - 1, "d");
    assert!(
        vd_end < vd_start - 0.05,
        "inverting transient must pull drain down: start={vd_start:.4}, end={vd_end:.4}"
    );

    // Harmonic balance.
    let hb = ckt
        .harmonic_balance(
            &HarmonicBalanceSpec {
                fundamental: Frequency::from_base(10e6),
                harmonics: 5,
                source: "VIN".into(),
                excitation: HbExcitation::Voltage {
                    dc: ElectricPotential::from_base(0.72),
                    amplitude: ElectricPotential::from_base(0.02),
                    phase: Angle::from_base(0.0),
                },
                max_iterations: 60,
                tolerance: Dimensionless::from_base(1e-10),
            },
            opts,
        )
        .unwrap();
    let h1 = hb.harmonic("d", 1).unwrap().into_base().norm();
    assert!(h1 > 1e-3, "HB fundamental must be significant: {h1:.4e}");

    // Adjoint `.NOISE`: verify 1/f^1.2 slope on `M1:flicker`.
    let ns = ac
        .noise_sweep(
            &NoiseSpec {
                output_positive: "d".into(),
                output_negative: None,
                input_source: Some("VIN".into()),
                temperature: ThermodynamicTemperature::from_base(300.15),
            },
            &[Frequency::from_base(10.0), Frequency::from_base(1e4)],
        )
        .unwrap();
    let f10 = ns.points[0]
        .contributions
        .iter()
        .find(|(l, _)| l == "M1:flicker")
        .unwrap()
        .1
        .into_base();
    let f10k = ns.points[1]
        .contributions
        .iter()
        .find(|(l, _)| l == "M1:flicker")
        .unwrap()
        .1
        .into_base();
    let slope = (f10 / f10k).log10() / (1e4_f64 / 10.0).log10();
    assert!(
        (slope - 1.2).abs() < 1e-4,
        "flicker slope must match EF=1.2, got {slope:.6}"
    );

    // C8: malformed / wrong-kind M cards produce clean errors without panicking.
    assert!(parse_nonlinear("M1 d g s b\n.end\n").is_err());
    let wrong_kind = "\
.model dmod d(IS=1e-14)
M1 d g s b dmod
.end
";
    assert!(parse_nonlinear(wrong_kind).is_err());
    let legacy_5pin = "\
.model m1 nmos(LEVEL=1 VTO=0.5 KP=1e-4)
M1 d g s b t m1
.end
";
    assert!(parse_nonlinear(legacy_5pin).is_err());
}

#[test]
fn four_pin_internal_self_heating_non_gnd_limit_and_invalid_spec_guards() {
    let t = ThermodynamicTemperature::from_base(300.15);

    // 4-pin internal self-heating allocates internal `"t"` node and ground reference.
    let mut s4_sh = BsimCmgSpec::default_for(Polarity::N);
    s4_sh.external_terminals = 4;
    s4_sh.shmod = 1;
    s4_sh.rth0 = 1000.0;
    s4_sh.rd = 10.0;
    let m4_sh = BsimCmg::new(&s4_sh, t).unwrap();
    assert!(m4_sh.uses_ground_reference());
    assert!(m4_sh.internal_nodes().contains(&"t"));
    assert!(m4_sh.internal_nodes().contains(&"di"));
    assert_eq!(m4_sh.total_nodes(), 7); // 4 ext + di + t + gnd

    // Non-ground-referenced 4-pin `limit()` re-references `out[total - 1] == 0.0` when mutated.
    let mut s4 = BsimCmgSpec::default_for(Polarity::N);
    s4.external_terminals = 4;
    s4.shmod = 0;
    let m4 = BsimCmg::new(&s4, t).unwrap();
    assert!(!m4.uses_ground_reference());
    let old = [0.5, 0.5, 0.0, 0.0];
    let new_jump = [20.0, 15.0, 0.0, 0.0];
    let mut out = [0.0; 4];
    m4.limit(&new_jump, &old, &mut out);
    assert_eq!(
        out[3], 0.0,
        "non-gnd limit() must preserve out[total - 1] == 0.0"
    );
    assert!(out[0] < new_jump[0] && out[1] < new_jump[1]);

    // Invalid spec parameter rejection.
    let mut bad = s4;
    bad.external_terminals = 3;
    assert!(BsimCmg::new(&bad, t).is_none());
    bad = s4;
    bad.mexp = 1.5;
    assert!(BsimCmg::new(&bad, t).is_none());
    bad = s4;
    bad.shmod = 2;
    assert!(BsimCmg::new(&bad, t).is_none());
    bad = s4;
    bad.lint = 0.5 * bad.length;
    assert!(BsimCmg::new(&bad, t).is_none());
}
