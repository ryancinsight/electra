//! End-to-end solver parity tests bridging `electra-va` Verilog-A modules into `electra-circuit`
//! via [`VaCompactPlugin`] and [`NonlinearCircuit::compact_model`] (`#433`).
//!
//! Verifies DC OP, DC sweep, AC, TR-BDF2 TRAN, Harmonic Balance, and adjoint `.NOISE` parity
//! (`< 1e-10` relative error) against native pure-Rust `DiodeModel`, `EkvMosfet`, and linear
//! `R + L`, plus PSP103-core full-suite execution, custom flicker label preservation, `10 nA`
//! low-current flow-branch accuracy, and parallel voltage-branch `MnaError::RankDeficient`.

use std::sync::Arc;

use electra_ac::{Angle, Complex64, Frequency};
use electra_circuit::nonlinear::{
    AcExcitation, HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec, NonlinearCircuit,
    NonlinearError, TransientAccuracy,
};
use electra_circuit::semiconductor::{
    CompactModelPlugin, DiodeModel, EkvMosfet, EkvSpec, JunctionDiode, Polarity,
    ThermodynamicTemperature,
};
use electra_circuit::transient::Capacitance;
use electra_circuit::{
    Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    LinearSweep, MnaError, SweepRange, Time, TranSpec, parse,
};
use electra_va::ParamValue;
use electra_va_circuit::VaCompactPlugin;

const TEMP_K: f64 = 300.15;

fn rel_err(a: f64, b: f64) -> f64 {
    let denom = a.abs().max(b.abs()).max(1e-30);
    (a - b).abs() / denom
}

fn rel_err_c(a: Complex64, b: Complex64) -> f64 {
    let denom = a.norm().max(b.norm()).max(1e-30);
    (a - b).norm() / denom
}

fn v_sweep(start: f64, stop: f64, step: f64) -> SweepRange {
    SweepRange::Voltage(LinearSweep {
        start: ElectricPotential::from_base(start),
        stop: ElectricPotential::from_base(stop),
        step: ElectricPotential::from_base(step),
    })
}

fn tight_tran() -> TransientAccuracy {
    TransientAccuracy::FINEST
}

fn sample_voltage(samples: &[electra_circuit::TranSample], idx: usize, node: &str) -> f64 {
    samples[idx]
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .expect("node voltage present")
        .1
        .into_base()
}

// =================================================================================================
// 1. DIODE PARITY: Verilog-A diode (IS, N, RS, TT + shot & RS thermal noise) vs native DiodeModel
// =================================================================================================

const DIODE_VA: &str = r#"
module diode_parity(a, c);
  inout a, c;
  electrical a, c;
  electrical di;
  parameter real IS = 1e-12 from (0:inf);
  parameter real N  = 1.2 from (0:inf);
  parameter real RS = 25.0 from (0:inf);
  parameter real TT = 2e-9 from [0:inf);
  real vd, vt, id, qd;
  analog begin
    vt = $vt($temperature);
    vd = $limit(V(di, c), "pnjlim", N * vt, 0.7);
    id = IS * (limexp(vd / (N * vt)) - 1.0);
    qd = TT * id;
    I(a, di) <+ V(a, di) / RS;
    I(di, c) <+ id + ddt(qd);
    I(a, di) <+ white_noise(4.0 * 1.380649e-23 * $temperature / RS, "rs_th");
    I(di, c) <+ white_noise(2.0 * 1.602176634e-19 * abs(id), "shot");
  end
endmodule
"#;

#[test]
fn parity_diode_dc_sweep_ac_tran_hb_and_noise() {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    let native_diode = DiodeModel::new(
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-12),
            Dimensionless::from_base(1.2),
            temp,
        )
        .unwrap(),
    )
    .with_series(ElectricalImpedance::from_base(25.0))
    .unwrap()
    .with_transit(Time::from_base(2e-9))
    .unwrap();

    let va_plugin: Arc<dyn CompactModelPlugin> =
        Arc::new(VaCompactPlugin::from_source(DIODE_VA, temp, &[]).unwrap());

    let base_deck = "\
VIN in 0 2.0
R1 in a 1k
";
    let mut ckt_native = NonlinearCircuit::new(parse(base_deck).unwrap());
    ckt_native.diode("D1", ["a", "0"], &native_diode).unwrap();

    let mut ckt_va = NonlinearCircuit::new(parse(base_deck).unwrap());
    ckt_va
        .compact_model("D1", &["a", "0"], Arc::clone(&va_plugin))
        .unwrap();

    // 1. DC OP
    let dc_n = ckt_native
        .operating_point(NewtonOptions::default())
        .unwrap();
    let dc_v = ckt_va.operating_point(NewtonOptions::default()).unwrap();
    let err_dc = rel_err(
        dc_v.voltage("a").unwrap().into_base(),
        dc_n.voltage("a").unwrap().into_base(),
    );
    let err_dc_i = rel_err(
        dc_v.device("D1").unwrap()[0].into_base(),
        dc_n.device("D1").unwrap()[0].into_base(),
    );
    assert!(err_dc < 1e-10, "diode DC V(a) rel err {err_dc:e}");
    assert!(err_dc_i < 1e-10, "diode DC I(D1) rel err {err_dc_i:e}");

    // 2. DC sweep (0.2 V .. 3.0 V in 0.4 V steps)
    let mut sw_n = ckt_native
        .sweep_source("VIN", v_sweep(0.2, 3.0, 0.4), NewtonOptions::default())
        .unwrap();
    let mut sw_v = ckt_va
        .sweep_source("VIN", v_sweep(0.2, 3.0, 0.4), NewtonOptions::default())
        .unwrap();
    let mut max_sweep_err = 0.0_f64;
    while let (Some(pn), Some(pv)) = (sw_n.next_point().unwrap(), sw_v.next_point().unwrap()) {
        let e = rel_err(
            pv.result.voltage("a").unwrap().into_base(),
            pn.result.voltage("a").unwrap().into_base(),
        );
        max_sweep_err = max_sweep_err.max(e);
    }
    assert!(
        max_sweep_err < 1e-10,
        "diode DC sweep max rel err {max_sweep_err:e}"
    );

    // 3. AC small-signal (1 kHz .. 100 MHz)
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac_n = ckt_native
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let ac_v = ckt_va
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let mut max_ac_err = 0.0_f64;
    for f in [1e3, 1e5, 1e7, 1e8] {
        let vn = ac_n
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("a")
            .unwrap()
            .into_base();
        let vv = ac_v
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("a")
            .unwrap()
            .into_base();
        max_ac_err = max_ac_err.max(rel_err_c(vv, vn));
    }
    assert!(max_ac_err < 1e-10, "diode AC max rel err {max_ac_err:e}");

    // 4. TR-BDF2 TRAN
    let tran_deck = "\
VIN in 0 PULSE(1.0 2.5 2n 2n 2n 20n 50n)
R1 in a 1k
.tran 1n 16n
";
    let mut tn = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tn.diode("D1", ["a", "0"], &native_diode).unwrap();
    let mut tv = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tv.compact_model("D1", &["a", "0"], Arc::clone(&va_plugin))
        .unwrap();
    let opts = NewtonOptions {
        leakage: ElectricConductance::from_base(0.0),
        ..NewtonOptions::default()
    };
    let spec_t = TranSpec {
        step: Time::from_base(1e-9),
        stop: Time::from_base(16e-9),
        start: Time::from_base(0.0),
        max_step: None,
    };
    let res_tn = tn.transient_within(spec_t, opts, tight_tran()).unwrap();
    let res_tv = tv.transient_within(spec_t, opts, tight_tran()).unwrap();
    assert_eq!(res_tn.samples.len(), res_tv.samples.len());
    let mut max_tran_err = 0.0_f64;
    for i in 0..res_tn.samples.len() {
        let vn = sample_voltage(&res_tn.samples, i, "a");
        let vv = sample_voltage(&res_tv.samples, i, "a");
        max_tran_err = max_tran_err.max(rel_err(vv, vn));
    }
    assert!(
        max_tran_err < 1e-10,
        "diode TRAN max rel err {max_tran_err:e}"
    );

    // 5. Harmonic Balance
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(10e6),
        harmonics: 5,
        source: "VIN".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(2.0),
            amplitude: ElectricPotential::from_base(0.25),
            phase: Angle::from_base(0.0),
        },
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-12),
    };
    let hb_n = ckt_native.harmonic_balance(&hb_spec, opts).unwrap();
    let hb_v = ckt_va.harmonic_balance(&hb_spec, opts).unwrap();
    let mut max_hb_err = 0.0_f64;
    for k in 0..=3 {
        let cn = hb_n.harmonic("a", k).unwrap().into_base();
        let cv = hb_v.harmonic("a", k).unwrap().into_base();
        max_hb_err = max_hb_err.max(rel_err_c(cv, cn));
    }
    assert!(max_hb_err < 1e-10, "diode HB max rel err {max_hb_err:e}");

    // 6. Adjoint `.NOISE`
    let noise_spec = NoiseSpec {
        output_positive: "a".into(),
        output_negative: None,
        input_source: Some("VIN".into()),
        temperature: temp,
    };
    let freqs = [Frequency::from_base(1e3), Frequency::from_base(1e7)];
    let nn = ac_n.noise_sweep(&noise_spec, &freqs).unwrap();
    let nv = ac_v.noise_sweep(&noise_spec, &freqs).unwrap();
    let mut max_noise_err = 0.0_f64;
    for (pn, pv) in nn.points.iter().zip(&nv.points) {
        max_noise_err = max_noise_err.max(rel_err(pv.output.into_base(), pn.output.into_base()));
    }
    assert!(
        max_noise_err < 1e-10,
        "diode NOISE max rel err {max_noise_err:e}"
    );
    eprintln!(
        "[PARITY diode] dc={err_dc:.2e} sweep={max_sweep_err:.2e} ac={max_ac_err:.2e} tran={max_tran_err:.2e} hb={max_hb_err:.2e} noise={max_noise_err:.2e}"
    );
}

// =================================================================================================
// 2. EKV MOSFET PARITY: exact EKV 2.6 + Ward-Dutton charges + channel thermal noise vs EkvMosfet
// =================================================================================================

const EKV_VA: &str = r#"
module ekv_parity(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter real VTO = 0.5;
  parameter real BETA = 1.2e-3 from (0:inf);
  parameter real GAMMA = 0.5 from [0:inf);
  parameter real PHI = 0.7 from (0.05:inf);
  parameter real LAMBDA = 0.05 from [0:inf);
  parameter real COX = 10f from [0:inf);
  parameter real COV = 2f from [0:inf);

  analog function real ekv_i(input real x);
    real q;
    begin
      if (x > 30.0)
        q = x + ln(1.0 + exp(-x));
      else
        q = ln(1.0 + exp(x));
      ekv_i = q * q;
    end
  endfunction

  analog function real ekv_di(input real x);
    real q, sig;
    begin
      if (x > 30.0) begin
        q = x + ln(1.0 + exp(-x));
        sig = 1.0 / (1.0 + exp(-x));
      end else begin
        q = ln(1.0 + exp(x));
        sig = exp(x) / (1.0 + exp(x));
      end
      ekv_di = 2.0 * q * sig;
    end
  endfunction

  real ut, eps_g, vgb, vdb, vsb, vgs, vgd, v_shift, vg_prime;
  real g2, rad_p, vp, dvp_dvgp, dvgp_dvg, dvp_dvg, vp_pos, dvpp_dvp, rad_n, n, dn_dvg;
  real inv_2ut, uf, ur, if_n, ir_n, dif_duf, dir_dur;
  real vds, r_clm, clm, dclm_dvds, pref, diff, id;
  real gm, gds, g_noise;
  real xf, xr, sx, sx2, xf2, xr2, xf3, xr3, p_d, p_s, n_d, n_s, n_i, s2ut;
  real qg, qd, qs;
  analog begin
    ut = $vt($temperature);
    eps_g = 4.0 * ut;
    vgb = V(g, b);
    vdb = V(d, b);
    vsb = V(s, b);
    vgs = V(g, s);
    vgd = V(g, d);

    v_shift = vgb - VTO + PHI + GAMMA * sqrt(PHI);
    vg_prime = smooth_pos(v_shift, eps_g);
    dvgp_dvg = 0.5 * (1.0 + v_shift / hypot(v_shift, eps_g));

    g2 = 0.5 * GAMMA;
    rad_p = sqrt(vg_prime + g2 * g2);
    vp = vg_prime - PHI - GAMMA * (rad_p - g2);
    dvp_dvgp = 1.0 - GAMMA / (2.0 * rad_p);
    dvp_dvg = dvp_dvgp * dvgp_dvg;

    vp_pos = smooth_pos(vp, eps_g);
    dvpp_dvp = 0.5 * (1.0 + vp / hypot(vp, eps_g));
    rad_n = sqrt(vp_pos + PHI + 4.0 * ut);
    n = 1.0 + GAMMA / (2.0 * rad_n);
    dn_dvg = -(GAMMA / (4.0 * rad_n * rad_n * rad_n)) * dvpp_dvp * dvp_dvg;

    inv_2ut = 1.0 / (2.0 * ut);
    uf = (vp - vsb) * inv_2ut;
    ur = (vp - vdb) * inv_2ut;
    if_n = ekv_i(uf);
    ir_n = ekv_i(ur);
    dif_duf = ekv_di(uf);
    dir_dur = ekv_di(ur);

    vds = vdb - vsb;
    r_clm = hypot(vds, 1e-3);
    clm = 1.0 + LAMBDA * (r_clm - 1e-3);
    dclm_dvds = LAMBDA * (vds / r_clm);

    pref = 2.0 * BETA * ut * ut;
    diff = if_n - ir_n;
    id = pref * n * diff * clm;

    I(d, s) <+ id;

    // Ward-Dutton conserved intrinsic + overlap charges
    xf = sqrt(0.25 + if_n);
    xr = sqrt(0.25 + ir_n);
    sx = xf + xr;
    sx2 = sx * sx;
    xf2 = xf * xf;
    xr2 = xr * xr;
    xf3 = xf2 * xf;
    xr3 = xr2 * xr;
    p_d = 2.0 * xf3 + 4.0 * xf2 * xr + 6.0 * xf * xr2 + 3.0 * xr3;
    p_s = 3.0 * xf3 + 6.0 * xf2 * xr + 4.0 * xf * xr2 + 2.0 * xr3;
    n_d = (2.0 / 15.0) * (p_d / sx2) - 0.25;
    n_s = (2.0 / 15.0) * (p_s / sx2) - 0.25;
    n_i = n_d + n_s;
    s2ut = 2.0 * COX * ut;

    qg = COX * (v_shift - vp - PHI) + s2ut * n_i + COV * vgs + COV * vgd;
    qd = -s2ut * n * n_d - COV * vgd;
    qs = -s2ut * n * n_s - COV * vgs;

    I(g, b) <+ ddt(qg);
    I(d, b) <+ ddt(qd);
    I(s, b) <+ ddt(qs);

    // Channel thermal noise matching EkvMosfet's 8/3 k_B T max(|gm|, 1.5 |gds|)
    if (analysis("noise")) begin
      gm = pref * clm * (dn_dvg * diff + n * (dif_duf - dir_dur) * inv_2ut * dvp_dvg);
      gds = pref * n * (dir_dur * inv_2ut * clm + diff * dclm_dvds);
      g_noise = max(abs(gm), 1.5 * abs(gds));
      I(d, s) <+ white_noise((8.0 / 3.0) * 1.380649e-23 * $temperature * g_noise, "ch_th");
    end
  end
endmodule
"#;

#[test]
fn parity_ekv_mosfet_dc_sweep_ac_tran_hb_and_noise() {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    let mut spec = EkvSpec {
        polarity: Polarity::N,
        threshold: ElectricPotential::from_base(0.5),
        gain: electra_circuit::semiconductor::ChannelGain::from_base(1.2e-3),
        body_gamma_sqrt_v: 0.5,
        surface_potential: ElectricPotential::from_base(0.7),
        modulation: electra_circuit::semiconductor::PerVolt::from_base(0.05),
        oxide_capacitance: Capacitance::from_base(10e-15),
        overlap_capacitance: Capacitance::from_base(2e-15),
        ..EkvSpec::default()
    };
    // Keep reference temperature equal to TEMP_K with zero cryo shifts for exact isothermal parity.
    spec.cryo.t_ref = temp;
    spec.cryo.subthreshold_floor_temp = ThermodynamicTemperature::from_base(0.0);
    spec.cryo.threshold_shift_0k = ElectricPotential::from_base(0.0);
    spec.cryo.mobility_exponent = Dimensionless::from_base(0.0);
    spec.cryo.coulomb_crossover_temp = ThermodynamicTemperature::from_base(0.0);
    let native_ekv = EkvMosfet::new(&spec, temp).unwrap();

    let va_plugin: Arc<dyn CompactModelPlugin> =
        Arc::new(VaCompactPlugin::from_source(EKV_VA, temp, &[]).unwrap());

    let base_deck = "\
VDD vdd 0 3.0
VIN in 0 1.2
RG in g 1k
RD vdd d 2k
";
    let mut ckt_native = NonlinearCircuit::new(parse(base_deck).unwrap());
    ckt_native
        .ekv_mosfet("M1", ["d", "g", "0", "0"], &native_ekv)
        .unwrap();

    let mut ckt_va = NonlinearCircuit::new(parse(base_deck).unwrap());
    ckt_va
        .compact_model("M1", &["d", "g", "0", "0"], Arc::clone(&va_plugin))
        .unwrap();

    let opts = NewtonOptions {
        leakage: ElectricConductance::from_base(0.0),
        ..NewtonOptions::default()
    };

    // 1. DC OP
    let dc_n = ckt_native.operating_point(opts).unwrap();
    let dc_v = ckt_va.operating_point(opts).unwrap();
    let err_dc = rel_err(
        dc_v.voltage("d").unwrap().into_base(),
        dc_n.voltage("d").unwrap().into_base(),
    );
    assert!(err_dc < 1e-10, "EKV DC V(d) rel err {err_dc:e}");

    // 2. DC sweep (V_in = 0.2 .. 2.0 V)
    let mut sw_n = ckt_native
        .sweep_source("VIN", v_sweep(0.2, 2.0, 0.3), opts)
        .unwrap();
    let mut sw_v = ckt_va
        .sweep_source("VIN", v_sweep(0.2, 2.0, 0.3), opts)
        .unwrap();
    let mut max_sweep_err = 0.0_f64;
    while let (Some(pn), Some(pv)) = (sw_n.next_point().unwrap(), sw_v.next_point().unwrap()) {
        max_sweep_err = max_sweep_err.max(rel_err(
            pv.result.voltage("d").unwrap().into_base(),
            pn.result.voltage("d").unwrap().into_base(),
        ));
    }
    assert!(
        max_sweep_err < 1e-10,
        "EKV DC sweep max rel err {max_sweep_err:e}"
    );

    // 3. AC small-signal (1 kHz .. 1 GHz)
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac_n = ckt_native
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let ac_v = ckt_va
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let mut max_ac_err = 0.0_f64;
    for f in [1e3, 1e6, 1e8, 1e9] {
        let vn = ac_n
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        let vv = ac_v
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        max_ac_err = max_ac_err.max(rel_err_c(vv, vn));
    }
    assert!(max_ac_err < 1e-10, "EKV AC max rel err {max_ac_err:e}");

    // 4. TR-BDF2 TRAN
    let tran_deck = "\
VDD vdd 0 3.0
VIN in 0 PULSE(0.8 1.5 2n 2n 2n 15n 40n)
RG in g 1k
RD vdd d 2k
.tran 1n 14n
";
    let mut tn = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tn.ekv_mosfet("M1", ["d", "g", "0", "0"], &native_ekv)
        .unwrap();
    let mut tv = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tv.compact_model("M1", &["d", "g", "0", "0"], Arc::clone(&va_plugin))
        .unwrap();
    let spec_t = TranSpec {
        step: Time::from_base(1e-9),
        stop: Time::from_base(14e-9),
        start: Time::from_base(0.0),
        max_step: None,
    };
    let res_tn = tn.transient_within(spec_t, opts, tight_tran()).unwrap();
    let res_tv = tv.transient_within(spec_t, opts, tight_tran()).unwrap();
    let mut max_tran_err = 0.0_f64;
    for i in 0..res_tn.samples.len() {
        max_tran_err = max_tran_err.max(rel_err(
            sample_voltage(&res_tv.samples, i, "d"),
            sample_voltage(&res_tn.samples, i, "d"),
        ));
    }
    assert!(
        max_tran_err < 1e-10,
        "EKV TRAN max rel err {max_tran_err:e}"
    );

    // 5. Harmonic Balance
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(10e6),
        harmonics: 5,
        source: "VIN".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(1.2),
            amplitude: ElectricPotential::from_base(0.1),
            phase: Angle::from_base(0.0),
        },
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-12),
    };
    let hb_n = ckt_native.harmonic_balance(&hb_spec, opts).unwrap();
    let hb_v = ckt_va.harmonic_balance(&hb_spec, opts).unwrap();
    let mut max_hb_err = 0.0_f64;
    for k in 0..=3 {
        max_hb_err = max_hb_err.max(rel_err_c(
            hb_v.harmonic("d", k).unwrap().into_base(),
            hb_n.harmonic("d", k).unwrap().into_base(),
        ));
    }
    assert!(max_hb_err < 1e-10, "EKV HB max rel err {max_hb_err:e}");

    // 6. Adjoint `.NOISE`
    let noise_spec = NoiseSpec {
        output_positive: "d".into(),
        output_negative: None,
        input_source: Some("VIN".into()),
        temperature: temp,
    };
    let freqs = [Frequency::from_base(1e3), Frequency::from_base(1e8)];
    let nn = ac_n.noise_sweep(&noise_spec, &freqs).unwrap();
    let nv = ac_v.noise_sweep(&noise_spec, &freqs).unwrap();
    let mut max_noise_err = 0.0_f64;
    for (pn, pv) in nn.points.iter().zip(&nv.points) {
        max_noise_err = max_noise_err.max(rel_err(pv.output.into_base(), pn.output.into_base()));
    }
    assert!(
        max_noise_err < 1e-10,
        "EKV NOISE max rel err {max_noise_err:e}"
    );
    eprintln!(
        "[PARITY ekv] dc={err_dc:.2e} sweep={max_sweep_err:.2e} ac={max_ac_err:.2e} tran={max_tran_err:.2e} hb={max_hb_err:.2e} noise={max_noise_err:.2e}"
    );
}

// =================================================================================================
// 3. PSP103-CORE: inlined Newton surface-potential solver + full solver suite + custom flicker label
// =================================================================================================

const PSP103_CORE_VA: &str = r#"
module psp103_core_va(d, g, s, b);
  inout d, g, s, b;
  electrical d, g, s, b;
  parameter real VFB = -0.5;
  parameter real BETN = 2m from (0:inf);
  parameter real ALP = 0.05 from [0:inf);
  parameter real VP = 0.05 from (0:inf);
  parameter real NFA = 8e22 from [0:inf);
  parameter real EF = 1.15 from (0:inf);

  analog function real solve_sp(input real xg, input real xn, input real g);
    real x, s, f, df;
    integer it;
    begin
      x = (xg > 0.0) ? (0.5 * xg) : xg;
      it = 0;
      while (it < 10) begin
        s = sqrt(exp(-x) + x - 1.0 + exp(x - xn));
        f = x + g * s - xg;
        df = 1.0 + 0.5 * g * (1.0 - exp(-x) + exp(x - xn)) / s;
        x = x - f / df;
        it = it + 1;
      end
      solve_sp = x;
    end
  endfunction

  real xg, xs, xd, dpsi, vpinch, dv_clm, g_clm, ids, qg, qd, qs;
  analog begin
    xg = (V(g, b) - VFB) / $vt;
    xs = solve_sp(xg, 34.0, 1.6139);
    xd = solve_sp(xg, 34.0 + V(d, s) / $vt, 1.6139);
    dpsi = (xd - xs) * $vt;
    vpinch = V(d, s) - dpsi;
    dv_clm = (vpinch ** 2) / (hypot(vpinch, VP) + VP);
    g_clm = 1.0 + ALP * ln(1.0 + dv_clm / VP);
    ids = BETN * dpsi * g_clm;
    qg = 200f * (V(g, s) + 0.1 * V(g, d));
    qd = -0.4 * qg + 100f * V(d, b);
    qs = -0.6 * qg;
    I(d, s) <+ ids;
    I(g, b) <+ ddt(qg);
    I(d, b) <+ ddt(qd);
    I(s, b) <+ ddt(qs);
    I(d, s) <+ white_noise(4.0 * 1.380649e-23 * $temperature * abs(ids), "ch_th");
    I(d, s) <+ flicker_noise(NFA * 1e-36 * abs(ids), EF, "id_1f");
  end
endmodule
"#;

#[test]
fn psp103_core_va_full_analyses_and_custom_flicker_label() {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    let plugin: Arc<dyn CompactModelPlugin> =
        Arc::new(VaCompactPlugin::from_source(PSP103_CORE_VA, temp, &[]).unwrap());
    let deck = "\
VDD vdd 0 1.8
VIN in 0 1.0
RG in g 500
RD vdd d 1k
";
    let mut ckt = NonlinearCircuit::new(parse(deck).unwrap());
    ckt.compact_model("M1", &["d", "g", "0", "0"], Arc::clone(&plugin))
        .unwrap();
    let opts = NewtonOptions {
        leakage: ElectricConductance::from_base(0.0),
        ..NewtonOptions::default()
    };

    // DC OP + KCL
    let dc = ckt.operating_point(opts).unwrap();
    let vd = dc.voltage("d").unwrap().into_base();
    let id = dc.device("M1").unwrap()[0].into_base();
    let i_rd = (1.8 - vd) / 1e3;
    assert!(rel_err(id, i_rd) < 1e-12, "PSP103-core KCL mismatch");

    // DC sweep
    let range = SweepRange::Voltage(LinearSweep {
        start: ElectricPotential::from_base(0.6),
        stop: ElectricPotential::from_base(1.4),
        step: ElectricPotential::from_base(0.2),
    });
    let mut sw = ckt.sweep_source("VIN", range, opts).unwrap();
    let mut v_prev = f64::INFINITY;
    while let Some(pt) = sw.next_point().unwrap() {
        let vd_s = pt.result.voltage("d").unwrap().into_base();
        assert!(
            vd_s < v_prev,
            "inverting amplifier V(d) must decrease as V(in) rises"
        );
        v_prev = vd_s;
    }

    // AC roll-off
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
        av_hf < av_lf,
        "charge storage must roll off gain at 10 GHz: vd={vd} av_lf={av_lf} av_hf={av_hf}"
    );

    // TR-BDF2 TRAN
    let tran_deck = "\
VDD vdd 0 1.8
VIN in 0 PULSE(0.8 1.2 1n 1n 1n 10n 25n)
RG in g 500
RD vdd d 1k
.tran 1n 8n
";
    let mut tckt = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tckt.compact_model("M1", &["d", "g", "0", "0"], Arc::clone(&plugin))
        .unwrap();
    let tr = tckt.transient(opts).unwrap();
    assert!(
        sample_voltage(&tr.samples, tr.samples.len() - 1, "d")
            < sample_voltage(&tr.samples, 0, "d")
    );

    // HB
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(10e6),
        harmonics: 5,
        source: "VIN".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(1.0),
            amplitude: ElectricPotential::from_base(0.05),
            phase: Angle::from_base(0.0),
        },
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-10),
    };
    let hb = ckt.harmonic_balance(&hb_spec, opts).unwrap();
    assert!(hb.harmonic("d", 1).unwrap().into_base().norm() > 1e-4);

    // .NOISE: verify custom flicker label `"M1:id_1f"` is preserved and scales as 1 / f^1.15!
    let noise_spec = NoiseSpec {
        output_positive: "d".into(),
        output_negative: None,
        input_source: Some("VIN".into()),
        temperature: temp,
    };
    let freqs = [Frequency::from_base(10.0), Frequency::from_base(1e4)];
    let ns = ac.noise_sweep(&noise_spec, &freqs).unwrap();
    let f10 = ns.points[0]
        .contributions
        .iter()
        .find(|(l, _)| l == "M1:id_1f")
        .expect("custom flicker label M1:id_1f must be preserved")
        .1
        .into_base();
    let f10k = ns.points[1]
        .contributions
        .iter()
        .find(|(l, _)| l == "M1:id_1f")
        .expect("custom flicker label M1:id_1f at 10 kHz")
        .1
        .into_base();
    let ratio = f10 / f10k;
    let expected_ratio = (1e4_f64 / 10.0).powf(1.15);
    assert!(
        rel_err(ratio, expected_ratio) < 1e-10,
        "flicker exponent mismatch: got ratio {ratio}, expected {expected_ratio}"
    );
}

// =================================================================================================
// 4. RL FLOW-BRANCH PARITY: `V(a, b) <+ R*I(a, b) + L*ddt(I(a, b))` + thermal noise vs native R + L
// =================================================================================================

const RL_FLOW_VA: &str = r#"
module rl_flow_va(a, b);
  inout a, b;
  electrical a, b;
  parameter real R = 25.0 from [0:inf);
  parameter real L = 10u from [0:inf);
  analog begin
    V(a, b) <+ R * I(a, b) + L * ddt(I(a, b));
    V(a, b) <+ white_noise(4.0 * 1.380649e-23 * $temperature * R, "r_th");
  end
endmodule
"#;

#[test]
fn parity_rl_flow_branch_dc_sweep_ac_tran_hb_and_noise() {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);
    let va_plugin: Arc<dyn CompactModelPlugin> =
        Arc::new(VaCompactPlugin::from_source(RL_FLOW_VA, temp, &[]).unwrap());

    // Native circuit: VIN -> [R_ser=25 + L_ser=10u] -> out -> R_load=100 -> 0
    let native_deck = "\
VIN in 0 5.0
RSER in mid 25
LSER mid out 10u
RLOAD out 0 100
";
    let va_deck = "\
VIN in 0 5.0
RLOAD out 0 100
";
    let ckt_native = NonlinearCircuit::new(parse(native_deck).unwrap());
    let mut ckt_va = NonlinearCircuit::new(parse(va_deck).unwrap());
    ckt_va
        .compact_model("UL1", &["in", "out"], Arc::clone(&va_plugin))
        .unwrap();

    let opts = NewtonOptions {
        leakage: ElectricConductance::from_base(0.0),
        ..NewtonOptions::default()
    };

    // 1. DC OP
    let dc_n = ckt_native.operating_point(opts).unwrap();
    let dc_v = ckt_va.operating_point(opts).unwrap();
    let err_dc = rel_err(
        dc_v.voltage("out").unwrap().into_base(),
        dc_n.voltage("out").unwrap().into_base(),
    );
    assert!(err_dc < 1e-12, "RL DC V(out) rel err {err_dc:e}");

    // 2. DC sweep
    let mut sw_n = ckt_native
        .sweep_source("VIN", v_sweep(1.0, 9.0, 2.0), opts)
        .unwrap();
    let mut sw_v = ckt_va
        .sweep_source("VIN", v_sweep(1.0, 9.0, 2.0), opts)
        .unwrap();
    let mut max_sweep_err = 0.0_f64;
    while let (Some(pn), Some(pv)) = (sw_n.next_point().unwrap(), sw_v.next_point().unwrap()) {
        max_sweep_err = max_sweep_err.max(rel_err(
            pv.result.voltage("out").unwrap().into_base(),
            pn.result.voltage("out").unwrap().into_base(),
        ));
    }
    assert!(
        max_sweep_err < 1e-12,
        "RL DC sweep max rel err {max_sweep_err:e}"
    );

    // 3. AC small-signal (1 kHz .. 10 MHz)
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac_n = ckt_native
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let ac_v = ckt_va
        .small_signal(opts)
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let mut max_ac_err = 0.0_f64;
    for f in [1e3, 1e5, 1e6, 10e6] {
        let vn = ac_n
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        let vv = ac_v
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("out")
            .unwrap()
            .into_base();
        max_ac_err = max_ac_err.max(rel_err_c(vv, vn));
    }
    assert!(max_ac_err < 1e-12, "RL AC max rel err {max_ac_err:e}");

    // 4. TR-BDF2 TRAN
    let tran_n_deck = "\
VIN in 0 PULSE(0 5 10n 10n 10n 400n 1u)
RSER in mid 25
LSER mid out 10u
RLOAD out 0 100
.tran 10n 300n
";
    let tran_v_deck = "\
VIN in 0 PULSE(0 5 10n 10n 10n 400n 1u)
RLOAD out 0 100
.tran 10n 300n
";
    let tn = NonlinearCircuit::new(parse(tran_n_deck).unwrap());
    let mut tv = NonlinearCircuit::new(parse(tran_v_deck).unwrap());
    tv.compact_model("UL1", &["in", "out"], Arc::clone(&va_plugin))
        .unwrap();
    let spec_t = TranSpec {
        step: Time::from_base(10e-9),
        stop: Time::from_base(300e-9),
        start: Time::from_base(0.0),
        max_step: None,
    };
    let res_tn = tn.transient_within(spec_t, opts, tight_tran()).unwrap();
    let res_tv = tv.transient_within(spec_t, opts, tight_tran()).unwrap();
    let mut max_tran_err = 0.0_f64;
    for i in 0..res_tn.samples.len() {
        max_tran_err = max_tran_err.max(rel_err(
            sample_voltage(&res_tv.samples, i, "out"),
            sample_voltage(&res_tn.samples, i, "out"),
        ));
    }
    assert!(max_tran_err < 1e-10, "RL TRAN max rel err {max_tran_err:e}");

    // 5. Harmonic Balance
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(1e6),
        harmonics: 5,
        source: "VIN".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(5.0),
            amplitude: ElectricPotential::from_base(1.0),
            phase: Angle::from_base(0.0),
        },
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-12),
    };
    let hb_n = ckt_native.harmonic_balance(&hb_spec, opts).unwrap();
    let hb_v = ckt_va.harmonic_balance(&hb_spec, opts).unwrap();
    let mut max_hb_err = 0.0_f64;
    for k in 0..=1 {
        max_hb_err = max_hb_err.max(rel_err_c(
            hb_v.harmonic("out", k).unwrap().into_base(),
            hb_n.harmonic("out", k).unwrap().into_base(),
        ));
    }
    // Linear RL circuit has identically zero higher harmonics (k >= 2).
    for k in 2..=3 {
        assert!(hb_n.harmonic("out", k).unwrap().into_base().norm() < 1e-12);
        assert!(hb_v.harmonic("out", k).unwrap().into_base().norm() < 1e-12);
    }
    assert!(max_hb_err < 1e-12, "RL HB max rel err {max_hb_err:e}");

    // 6. Adjoint `.NOISE` (voltage thermal noise scaled by 1/r_ref^2 vs native resistor thermal noise)
    let noise_spec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: Some("VIN".into()),
        temperature: temp,
    };
    let freqs = [Frequency::from_base(1e3), Frequency::from_base(2e6)];
    let nn = ac_n.noise_sweep(&noise_spec, &freqs).unwrap();
    let nv = ac_v.noise_sweep(&noise_spec, &freqs).unwrap();
    let mut max_noise_err = 0.0_f64;
    for (pn, pv) in nn.points.iter().zip(&nv.points) {
        max_noise_err = max_noise_err.max(rel_err(pv.output.into_base(), pn.output.into_base()));
    }
    assert!(
        max_noise_err < 1e-12,
        "RL NOISE max rel err {max_noise_err:e}"
    );
    eprintln!(
        "[PARITY rl_flow] dc={err_dc:.2e} sweep={max_sweep_err:.2e} ac={max_ac_err:.2e} tran={max_tran_err:.2e} hb={max_hb_err:.2e} noise={max_noise_err:.2e}"
    );
}

// =================================================================================================
// 5. 10 nA LOW-CURRENT FLOW-BRANCH ACCURACY & PARALLEL VOLTAGE-BRANCH SINGULARITY CHECK
// =================================================================================================

const VSRC_FLOW_VA: &str = r#"
module vsrc_va(p, n);
  inout p, n;
  electrical p, n;
  parameter real V0 = 1.0;
  analog begin
    V(p, n) <+ V0;
  end
endmodule
"#;

#[test]
fn flow_branch_10na_low_current_accuracy_and_parallel_voltage_loop_rank_deficient() {
    let temp = ThermodynamicTemperature::from_base(TEMP_K);

    // 1. 10 nA low-current flow branch: V(p, 0) <+ 1.0 V driving RLOAD = 100 MOhm -> I = 10 nA.
    let vsrc_1v: Arc<dyn CompactModelPlugin> = Arc::new(
        VaCompactPlugin::from_source(VSRC_FLOW_VA, temp, &[("V0", ParamValue::Real(1.0))]).unwrap(),
    );
    let mut ckt_10na = NonlinearCircuit::new(parse("RLOAD a 0 100Meg\n").unwrap());
    ckt_10na
        .compact_model("UV1", &["a", "0"], Arc::clone(&vsrc_1v))
        .unwrap();
    let dc = ckt_10na
        .operating_point(NewtonOptions::default())
        .expect("10 nA flow-branch DC OP must converge");
    let v_a = dc.voltage("a").unwrap().into_base();
    // Passive sign convention: UV1 sources 10 nA out of `a`, so current entering `a` is -10 nA.
    let i_src = -dc.device("UV1").unwrap()[0].into_base();
    let err_v = rel_err(v_a, 1.0);
    let err_i = rel_err(i_src, 1e-8);
    assert!(err_v < 1e-12, "10 nA V(a) rel err {err_v:e}");
    assert!(
        err_i < 1e-12,
        "10 nA I(UV1) rel err {err_i:e}, got {i_src:e}"
    );
    eprintln!("[PARITY 10nA_flow] v_err={err_v:.2e} i_err={err_i:.2e}");

    // 2. Parallel ideal voltage-branch loops (both inconsistent V1 != V2 and consistent V1 == V2)
    //    must cleanly report MnaError::RankDeficient rather than runaway-junction errors.
    let vsrc_2v: Arc<dyn CompactModelPlugin> = Arc::new(
        VaCompactPlugin::from_source(VSRC_FLOW_VA, temp, &[("V0", ParamValue::Real(2.0))]).unwrap(),
    );
    let mut ckt_inconsistent = NonlinearCircuit::new(parse("RLOAD a 0 1k\n").unwrap());
    ckt_inconsistent
        .compact_model("UV1", &["a", "0"], Arc::clone(&vsrc_1v))
        .unwrap();
    ckt_inconsistent
        .compact_model("UV2", &["a", "0"], vsrc_2v)
        .unwrap();
    let err_inc = ckt_inconsistent
        .operating_point(NewtonOptions::default())
        .expect_err("inconsistent parallel voltage-branch loop must fail as RankDeficient");
    assert!(
        matches!(err_inc, NonlinearError::Linear(MnaError::RankDeficient)),
        "expected NonlinearError::Linear(MnaError::RankDeficient), got {err_inc:?}"
    );

    let mut ckt_consistent = NonlinearCircuit::new(parse("RLOAD a 0 1k\n").unwrap());
    ckt_consistent
        .compact_model("UV1", &["a", "0"], Arc::clone(&vsrc_1v))
        .unwrap();
    ckt_consistent
        .compact_model("UV2", &["a", "0"], vsrc_1v)
        .unwrap();
    let err_con = ckt_consistent
        .operating_point(NewtonOptions::default())
        .expect_err("consistent parallel voltage-branch loop must fail as RankDeficient");
    assert!(
        matches!(err_con, NonlinearError::Linear(MnaError::RankDeficient)),
        "expected NonlinearError::Linear(MnaError::RankDeficient), got {err_con:?}"
    );
}
