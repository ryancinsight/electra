//! Small-signal AC linearization tests against DC sensitivities and closed-form analytical phasor equations.
use electra_ac::{Complex64, Frequency};
use electra_circuit::nonlinear::{AcExcitation, NewtonOptions, NonlinearCircuit, NonlinearError};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode,
    Polarity, PowerMosfet, PowerMosfetSpec, ThermodynamicTemperature,
};
use electra_circuit::tolerance::Study;
use electra_circuit::{
    Capacitance, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, MnaError,
    Time, parse,
};
use std::f64::consts::TAU;

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn farad(v: f64) -> Capacitance {
    Capacitance::from_base(v)
}
fn hz(v: f64) -> Frequency {
    Frequency::from_base(v)
}
fn temp_room() -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(300.15)
}
fn ac_v(re: f64, im: f64) -> AcExcitation {
    AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(re, im)))
}
fn ac_i(re: f64, im: f64) -> AcExcitation {
    AcExcitation::Current(ElectricCurrent::from_base(Complex64::new(re, im)))
}

#[test]
fn zero_frequency_matches_dc_sensitivity_and_series_rs_matches_explicit_junction_node() {
    // 1. Two-stage BJT amplifier with base spreading resistance and emitter inductor:
    // SmallSignal(0 Hz) reproduces exact DC incremental dV_out / dV_cc from Study::sensitivity.
    let spec = BipolarSpec {
        saturation: ElectricCurrent::from_base(1e-14),
        base_resistance: [ohm(120.), ohm(20.)],
        depletion: [
            DepletionSpec {
                zero_bias: farad(5e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
            DepletionSpec {
                zero_bias: farad(2e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
        ],
        transit: [Time::from_base(0.3e-9), Time::from_base(10e-9)],
        ..Default::default()
    };
    let model = Bipolar::new(&spec, temp_room()).unwrap();
    let deck = "\
VCC supply 0 12
R1 supply base 82k
R2 base 0 15k
RC supply out 3.3k
RE lead em 470
L1 em 0 10u";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.bipolar("Q1", ["out", "base", "lead"], &model).unwrap();

    let mut study = Study::new(&net, NewtonOptions::default());
    let out = study.voltage("out").unwrap();
    let slopes = study.sensitivity(out).unwrap();
    let dc_dv_dvcc = slopes
        .iter()
        .find(|s| s.part == "VCC")
        .unwrap()
        .change
        .into_base()
        / 12.;

    let mut ac = net.small_signal(NewtonOptions::default()).unwrap();
    ac.set_source("vcc", ac_v(1., 0.)).unwrap();
    let pt0 = ac.solve(hz(0.)).unwrap();
    let ac_gain0 = pt0.voltage("out").unwrap().into_base();
    assert!(ac_gain0.im.abs() < 1e-15);
    assert!(
        (ac_gain0.re - dc_dv_dvcc).abs() < 1e-11,
        "ac_gain0={ac_gain0} vs dc_dv_dvcc={dc_dv_dvcc}"
    );
    assert!(pt0.residual_amperes().into_base() < 1e-13);
    assert!(pt0.residual_volts().into_base() < 1e-14);

    // 2. DiodeModel with RS > 0 and depletion+transit C_j gives identical complex transfer
    // function to an explicit separate RS resistor + RS=0 diode with the same C_j.
    let rs_val = 25.;
    let make_j =
        || JunctionDiode::new(amp(1e-9), Dimensionless::from_base(1.7), temp_room()).unwrap();
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(40e-12),
        built_in: volt(0.7),
        grading: Dimensionless::from_base(0.5),
        ..Default::default()
    })
    .unwrap();
    let tt = Time::from_base(2e-9);
    let d_combined = DiodeModel::new(make_j())
        .with_series(ohm(rs_val))
        .unwrap()
        .with_depletion(layer)
        .with_transit(tt)
        .unwrap();
    let d_bare = DiodeModel::new(make_j())
        .with_depletion(layer)
        .with_transit(tt)
        .unwrap();

    let mut net_combined = NonlinearCircuit::new(parse("Vin in 0 2.0\nR1 in d 100").unwrap());
    net_combined.diode("D1", ["d", "0"], &d_combined).unwrap();

    let mut net_split =
        NonlinearCircuit::new(parse("Vin in 0 2.0\nR1 in d 100\nRS d j 25").unwrap());
    net_split.diode("D1", ["j", "0"], &d_bare).unwrap();

    let ac_c = net_combined
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("Vin", ac_v(1., 0.))
        .unwrap();
    let ac_s = net_split
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("Vin", ac_v(1., 0.))
        .unwrap();

    for freq in [0., 1e3, 1e6, 25e6, 250e6, 2e9] {
        let vc = ac_c
            .solve(hz(freq))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        let vs = ac_s
            .solve(hz(freq))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        assert!(
            (vc - vs).norm() < 1e-10,
            "freq={freq}: combined={vc} split={vs}"
        );
    }
}

#[test]
fn rc_diode_pole_cutoff_matches_analytical_frequency_and_phase() {
    // Source -> R_s -> node `out` -> (R_L || C_ext || Diode(with C_j)) -> GND.
    let junction =
        JunctionDiode::new(amp(1e-12), Dimensionless::from_base(1.5), temp_room()).unwrap();
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(20e-12),
        built_in: volt(0.8),
        grading: Dimensionless::from_base(0.5),
        ..Default::default()
    })
    .unwrap();
    let d_model = DiodeModel::new(junction)
        .with_depletion(layer)
        .with_transit(Time::from_base(1e-9))
        .unwrap();
    let deck = "\
Vin in 0 1.2
Rs in out 1k
Rl out 0 2k
Cext out 0 100p";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["out", "0"], &d_model).unwrap();

    let opts = NewtonOptions::default();
    let ac = net
        .small_signal(opts)
        .unwrap()
        .with_source("Vin", ac_v(1., 0.))
        .unwrap();

    let vd = ac.dc().voltage("out").unwrap();
    let g_d = d_model.at(vd).unwrap().conductance.into_base();
    let c_d = d_model.charge(vd).unwrap().capacitance.into_base();

    let g_s = 1. / 1000.;
    let g_tot = g_s + 1. / 2000. + g_d + opts.leakage.into_base();
    let c_tot = 100e-12 + c_d;
    let fc = g_tot / (TAU * c_tot);
    let dc_gain = g_s / g_tot;

    let at_fc = ac
        .solve(hz(fc))
        .unwrap()
        .voltage("out")
        .unwrap()
        .into_base();
    // Exact 1-pole transfer at f = fc: dc_gain / (1 + j) = dc_gain * (0.5 - 0.5j)
    let expected_fc = Complex64::new(dc_gain, 0.) / Complex64::new(1., 1.);
    assert!(
        (at_fc - expected_fc).norm() < 1e-12 * dc_gain,
        "at_fc={at_fc} expected={expected_fc}"
    );
    assert!(((at_fc.norm() / dc_gain) - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);
    assert!((at_fc.arg() + std::f64::consts::FRAC_PI_4).abs() < 1e-12);

    for mult in [0.01, 0.1, 1., 10., 100.] {
        let f = mult * fc;
        let omega = TAU * f;
        let want = Complex64::new(g_s, 0.) / Complex64::new(g_tot, omega * c_tot);
        let got = ac.solve(hz(f)).unwrap().voltage("out").unwrap().into_base();
        assert!((got - want).norm() < 1e-12 * dc_gain);
    }
}

#[test]
fn common_source_power_mosfet_matches_analytical_miller_response() {
    let pm_spec = PowerMosfetSpec {
        polarity: Polarity::N,
        threshold: volt(2.0),
        gain: ChannelGain::from_base(1.5),
        gate_source: farad(500e-12),
        gate_drain: [farad(20e-12), farad(200e-12)],
        ..Default::default()
    };
    let body = DiodeModel::new(
        JunctionDiode::new(amp(1e-11), Dimensionless::from_base(1.1), temp_room()).unwrap(),
    )
    .with_depletion(
        Depletion::new(&DepletionSpec {
            zero_bias: farad(120e-12),
            built_in: volt(0.8),
            grading: Dimensionless::from_base(0.5),
            ..Default::default()
        })
        .unwrap(),
    );
    let model = PowerMosfet::new(&pm_spec, body, temp_room()).unwrap();

    let deck = "\
VDD vdd 0 15
Vin in 0 3.2
RG in g 500
RD vdd d 100";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.power_mosfet("M1", ["d", "g", "0"], &model).unwrap();

    let opts = NewtonOptions::default();
    let ac = net
        .small_signal(opts)
        .unwrap()
        .with_source("Vin", ac_v(1., 0.))
        .unwrap();

    let vgs = ac.dc().voltage("g").unwrap();
    let vds = ac.dc().voltage("d").unwrap();
    let pm_pt = model.at(vgs, vds).unwrap();
    let q = model.charge(pm_pt.channel).unwrap();
    let gm = pm_pt.gm.into_base();
    let gds = pm_pt.gds.into_base() + opts.leakage.into_base();
    let cgs = q.gate_source.capacitance.into_base();
    let cgd = q.gate_drain.capacitance.into_base();
    let cds = q.drain_source.capacitance.into_base();

    let rg_g = 1. / 500.;
    let rd_g = 1. / 100.;

    // Verify exact 2-node analytical nodal solution across 5 decades
    for f in [1e2, 1e4, 1e5, 5e5, 2e6, 1e7] {
        let omega = TAU * f;
        let y_gs = Complex64::new(0., omega * cgs);
        let y_gd = Complex64::new(0., omega * cgd);
        let y_ds = Complex64::new(gds, omega * cds);

        let a11 = Complex64::new(rg_g, 0.) + y_gs + y_gd;
        let a12 = -y_gd;
        let a21 = Complex64::new(gm, 0.) - y_gd;
        let a22 = Complex64::new(rd_g, 0.) + y_ds + y_gd;
        let det = a11 * a22 - a12 * a21;
        let want_vg = (rg_g * a22) / det;
        let want_vd = (-rg_g * a21) / det;

        let pt = ac.solve(hz(f)).unwrap();
        let got_vg = pt.voltage("g").unwrap().into_base();
        let got_vd = pt.voltage("d").unwrap().into_base();
        assert!(
            (got_vg - want_vg).norm() < 1e-11,
            "f={f}: vg {got_vg} {want_vg}"
        );
        assert!(
            (got_vd - want_vd).norm() < 1e-11,
            "f={f}: vd {got_vd} {want_vd}"
        );
    }
}

#[test]
fn common_emitter_bipolar_matches_hybrid_pi_and_current_excitation() {
    let mut spec = BipolarSpec {
        saturation: ElectricCurrent::from_base(1e-14),
        gain: [Dimensionless::from_base(120.), Dimensionless::from_base(2.)],
        base_resistance: [ohm(50.), ohm(10.)],
        depletion: [
            DepletionSpec {
                zero_bias: farad(12e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
            DepletionSpec {
                zero_bias: farad(4e-12),
                built_in: volt(0.75),
                grading: Dimensionless::from_base(0.33),
                ..Default::default()
            },
        ],
        transit: [Time::from_base(0.4e-9), Time::from_base(8e-9)],
        ..Default::default()
    };

    for polarity in [Polarity::N, Polarity::P] {
        spec.polarity = polarity;
        let model = Bipolar::new(&spec, temp_room()).unwrap();
        let sign = match polarity {
            Polarity::N => 1.,
            Polarity::P => -1.,
        };
        let deck = format!(
            "\
VCC supply 0 {vcc}
R1 supply base 68k
R2 base 0 18k
RC supply col 2.2k
RE em 0 330
CB in base 10u
Iac 0 in 0
Rsig in 0 1k",
            vcc = 12. * sign,
        );
        let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
        net.bipolar("Q1", ["col", "base", "em"], &model).unwrap();

        let opts = NewtonOptions::default();
        let ac = net
            .small_signal(opts)
            .unwrap()
            .with_source("Iac", ac_i(1e-3, 0.))
            .unwrap();

        let v_c = ac.dc().voltage("col").unwrap();
        let v_b_in = ac.dc().voltage("Q1#base").unwrap();
        let v_e = ac.dc().voltage("em").unwrap();
        let bp = model.at(v_b_in - v_e, v_b_in - v_c).unwrap();
        let q = model.charge(v_b_in - v_e, v_b_in - v_c).unwrap();
        assert!(q.emitter.capacitance.into_base() > 0.);
        assert!(bp.transfer.into_base() > 0.);

        // Midband (10 kHz, well above CB=10uF pole ~3Hz and well below f_T) inverting gain:
        let mid = ac.solve(hz(1e4)).unwrap();
        let v_in_mid = mid.voltage("in").unwrap().into_base();
        let v_col_mid = mid.voltage("col").unwrap().into_base();
        let gain_mid = v_col_mid / v_in_mid;
        // Analytical midband approximation: -gm * RC / (1 + (gm + gpi)*RE) (slightly reduced by r_bb/R_L/go)
        let gm = bp.transfer.into_base();
        let gpi = bp.input.into_base();
        let approx = -gm * 2200. / (1. + (gm + gpi) * 330.);
        assert!(
            (gain_mid.re - approx).abs() / approx.abs() < 0.05,
            "polarity={polarity:?} gain_mid={gain_mid} approx={approx}"
        );
        // Magnitude rolls off monotonically at high frequencies (100 MHz < 1 MHz < midband).
        let mag_mid = mid.voltage("col").unwrap().into_base().norm();
        let mag_hi = ac
            .solve(hz(1e8))
            .unwrap()
            .voltage("col")
            .unwrap()
            .into_base()
            .norm();
        assert!(
            mag_hi < 0.5 * mag_mid,
            "expected HF roll-off: mid={mag_mid} hi={mag_hi}"
        );
    }
}

#[test]
fn small_signal_rejects_invalid_sources_frequencies_and_dc_singularities() {
    let model = DiodeModel::new(
        JunctionDiode::new(amp(1e-12), Dimensionless::from_base(1.5), temp_room()).unwrap(),
    );
    let mut net = NonlinearCircuit::new(parse("Vin in 0 1\nR1 in out 100\nL1 out 0 1m").unwrap());
    net.diode("D1", ["out", "0"], &model).unwrap();

    let mut ac = net.small_signal(NewtonOptions::default()).unwrap();
    assert!(matches!(
        ac.set_source("missing", ac_v(1., 0.)),
        Err(NonlinearError::Source(_))
    ));
    assert!(matches!(
        ac.set_source("Vin", ac_i(1., 0.)),
        Err(NonlinearError::Source(_))
    ));
    assert!(matches!(
        ac.set_source("Vin", ac_v(f64::NAN, 0.)),
        Err(NonlinearError::Source(_))
    ));
    assert!(matches!(
        ac.solve(hz(-1.)),
        Err(NonlinearError::Linear(MnaError::InvalidOptions))
    ));
    assert!(matches!(
        ac.solve(hz(f64::INFINITY)),
        Err(NonlinearError::Linear(MnaError::InvalidOptions))
    ));

    // Zero-frequency singular system (floating gate at f = 0 when leakage = 0 and capacitor isolates AC)
    // vs non-singular when f > 0:
    // A cutoff MOSFET (`Vgs = 0 < Vth = 2`) biased through C_in = 1uF with `leakage = 0` has
    // zero DC conductance on `mid`? No, parse rejects floating nodes at DC unless resistor or junction exists!
    // Instead, an ideal transformer / controlled feedback or V1 + L1 in series? Wait: with R_leak = 0:
    // A cutoff PowerMosfet (`Vth = 2`) across drain-source with `gds = 0`, `body` zero-current? Wait: diode has g = Is/Vt > 0.
    // A lateral `Mosfet` with `gate=0, drain=out, source=0, bulk=0` and `C_c` across `in -> out`, `leakage = 0`:
    // at `Vgs = 0 < Vth`, `gds = 0, gm = 0` and junction diode at `V=0`? Wait: Mosfet junction also has Is/Vt > 0!
    // What IS non-singular at `f > 0` and singular at `f = 0`?
    // A Gyrator / VCCS cancellation! Two equal-and-opposite transconductances G1 = +1m, G2 = -1m with C1 across it:
    // at `f = 0`, net conductance is 0 -> RankDeficient, while at `f > 0`, j*w*C gives nonzero diagonal!
    let deck_gy = "\
Vin in 0 0
C1 in out 1u
G1 out 0 out 0 1m
G2 0 out out 0 1m";
    let net_gy = NonlinearCircuit::new(parse(deck_gy).unwrap());
    // Wait: at DC, operating_point ALSO solves `G1 + G2` with `MnaError::RankDeficient`!
    assert!(matches!(
        net_gy.small_signal(NewtonOptions::default()),
        Err(NonlinearError::Linear(MnaError::RankDeficient))
    ));
    // Valid inductor circuit: `I1 0 a 1m`, `L1 a 0 1m`, `R1 a 0 1k` at f = 1 kHz:
    let net_rl = NonlinearCircuit::new(parse("V1 a 0 0\nR1 a b 10\nL1 b 0 1m").unwrap());
    let ac_rl = net_rl
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", ac_v(1., 0.))
        .unwrap();
    let w = TAU * 1e3;
    let z = Complex64::new(10., w * 1e-3);
    let want_il = Complex64::new(1., 0.) / z;
    let got_il = ac_rl
        .solve(hz(1e3))
        .unwrap()
        .current("L1")
        .unwrap()
        .into_base();
    assert!((got_il - want_il).norm() < 1e-12);
}

#[test]
fn sparse_sweep_reuses_factors_from_dc_through_ac_on_nonlinear_ladder() {
    use std::fmt::Write;

    let sections = 80;
    let mut deck = String::from("V1 n0 0 1.2\n");
    for i in 0..sections {
        writeln!(deck, "R{i} n{i} n{} 100", i + 1).unwrap();
        writeln!(deck, "C{i} n{} 0 10n", i + 1).unwrap();
    }
    writeln!(deck, "RL n{sections} 0 10k").unwrap();

    let j = JunctionDiode::new(amp(1e-14), Dimensionless::from_base(1.0), temp_room()).unwrap();
    let layer = Depletion::new(&DepletionSpec {
        zero_bias: farad(4e-12),
        built_in: volt(0.75),
        grading: Dimensionless::from_base(0.33),
        ..Default::default()
    })
    .unwrap();
    let d_model = DiodeModel::new(j)
        .with_series(ohm(2.5))
        .unwrap()
        .with_depletion(layer);

    let out_node = format!("n{sections}");
    let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
    net.diode("D1", ["n40", "0"], &d_model).unwrap();
    net.diode("D2", [&out_node, "0"], &d_model).unwrap();

    let mut study = Study::new(&net, NewtonOptions::default());
    let out = study.voltage(&out_node).unwrap();
    let dc_dv_dv1 = study
        .sensitivity(out)
        .unwrap()
        .iter()
        .find(|s| s.part == "V1")
        .unwrap()
        .change
        .into_base()
        / 1.2;

    let ac = net
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("V1", ac_v(1., 0.))
        .unwrap();
    let freqs = [hz(0.), hz(1e2), hz(1e3), hz(1e4), hz(1e5), hz(1e6)];
    let points = ac.sweep(freqs).unwrap();
    assert_eq!(points.len(), freqs.len());

    let v0 = points[0].voltage(&out_node).unwrap().into_base();
    assert!(v0.im.abs() < 1e-14);
    assert!(
        (v0.re - dc_dv_dv1).abs() < 1e-9,
        "DC gain mismatch: ac={} dc={}",
        v0.re,
        dc_dv_dv1
    );

    let mut prev_mag = v0.norm();
    for pt in &points {
        assert!(
            pt.residual_amperes().into_base() < 1e-12,
            "f={} Hz residual_i={}",
            pt.frequency().into_base(),
            pt.residual_amperes().into_base()
        );
        assert!(
            pt.residual_volts().into_base() < 1e-12,
            "f={} Hz residual_v={}",
            pt.frequency().into_base(),
            pt.residual_volts().into_base()
        );
        let mag = pt.voltage(&out_node).unwrap().into_base().norm();
        assert!(
            mag <= prev_mag + 1e-12,
            "expected monotonic ladder attenuation at f={}: {} > {}",
            pt.frequency().into_base(),
            mag,
            prev_mag
        );
        prev_mag = mag;
    }
    assert!(prev_mag < 1e-6 * v0.norm());
}
