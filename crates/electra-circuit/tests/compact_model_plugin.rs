//! Integration and contract tests for the pluggable [`CompactModelPlugin`] surface,
//! [`CompactAdapter`], [`DynCompactCharge::from_terminal_charges`], `Card.version`, and
//! 5-terminal `Q c b e [s [t]]` deck grammar (`#273`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, ElectricalImpedance, Frequency, ThermodynamicTemperature,
};
use electra_ac::Complex64;
use electra_circuit::nonlinear::{
    AcExcitation, AddedNoise, DistoSpec, FlickerNoise, HarmonicBalanceSpec, HbExcitation,
    NewtonOptions, NoiseSpec, NonlinearCircuit, NonlinearError, PoleZeroSpec, RfPort,
    SmallSignalOutput, TransferFunctionSpec,
};
use electra_circuit::semiconductor::{
    CompactAdapter, CompactModelPlugin, DynCompactCharge, DynCompactLoad, PluginNoiseSource,
    Psp103, Psp103Spec,
};
use electra_circuit::{AcSpec, AcSweepKind, Dimensionless, parse, parse_nonlinear};
use std::sync::Arc;

/// Custom user-defined 4-terminal nonlinear transconductor plugin (`[D, G, S, B]`) with:
/// - 1 internal collapsible node `"di"` (representing an internal drain series resistance `R_int`)
/// - Constant isothermal source lead resistance `R_s` via `lead_resistances()`
/// - Smooth `C^∞` channel law `I = beta * ln(1 + exp((Vgs - Vt)/nUt))^2 * tanh(Vds / Vsat)`
/// - Nonlinear Ward-Dutton-like gate-source + drain-bulk charges via `from_terminal_charges`
/// - White channel thermal noise + optional model-internal `1/f^EF` flicker noise
/// - `.SENS BETA` hook via `dc_beta_term`
struct ToyFetPlugin {
    beta: f64,
    vt: f64,
    r_int: f64,
    r_s: f64,
    c_gs: f64,
    c_db: f64,
    flicker_kf_internal: f64,
    flicker_ef: f64,
    paths: Vec<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    stores: Vec<[usize; 2]>,
}

impl ToyFetPlugin {
    fn new(flicker_kf_internal: f64, flicker_ef: f64) -> Self {
        // Nodes: 0=D, 1=G, 2=S, 3=B, 4=di (internal). Total = 5.
        Self {
            beta: 2.0e-3,
            vt: 0.4,
            r_int: 20.0,
            r_s: 10.0,
            c_gs: 5.0e-12,
            c_db: 2.0e-12,
            flicker_kf_internal,
            flicker_ef,
            paths: vec![[0, 4], [4, 2], [3, 2], [3, 4]],
            junctions: vec![[3, 2], [3, 4]],
            stores: DynCompactCharge::star_stores(5),
        }
    }

    /// Evaluate smooth channel current `I_ch(vgs, vds)` and partial derivatives `(i, gm, gds)`.
    fn channel(&self, vgs: f64, vds: f64) -> (f64, f64, f64) {
        let nv = 0.05;
        let x = (vgs - self.vt) / nv;
        let (u, du_dvgs) = if x > 30.0 {
            (vgs - self.vt, 1.0)
        } else if x < -30.0 {
            let e = x.exp();
            (nv * e, e)
        } else {
            let e = x.exp();
            (nv * (1.0 + e).ln(), e / (1.0 + e))
        };
        let vsat = 0.5;
        let t = (vds / vsat).tanh();
        let dt_dvds = (1.0 - t * t) / vsat;
        let id = self.beta * u * u * t;
        let gm = self.beta * 2.0 * u * du_dvgs * t;
        let gds = self.beta * u * u * dt_dvds;
        (id, gm, gds)
    }
}

impl CompactModelPlugin for ToyFetPlugin {
    fn model_name(&self) -> &'static str {
        "toy_fet"
    }

    fn num_terminals(&self) -> usize {
        4
    }

    fn internal_nodes(&self) -> &[&'static str] {
        &["di"]
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        if self.r_s > 0.0 {
            vec![(2, "source", ElectricalImpedance::from_base(self.r_s))]
        } else {
            Vec::new()
        }
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(5);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        let m = 5;
        out.reset(m);
        let (vd, vg, vs, _vb, vdi) = (volts[0], volts[1], volts[2], volts[3], volts[4]);
        // Internal drain resistor between D(0) and di(4)
        let g_int = 1.0 / self.r_int;
        let i_r = g_int * (vd - vdi);
        out.currents[0] += i_r;
        out.currents[4] -= i_r;
        out.jacobian[0] += g_int;
        out.jacobian[4] -= g_int;
        out.jacobian[4 * m] -= g_int;
        out.jacobian[4 * m + 4] += g_int;

        // Intrinsic channel between di(4) and S(2), controlled by Vgs = vg - vs, Vds = vdi - vs
        let (id, gm, gds) = self.channel(vg - vs, vdi - vs);
        out.currents[4] += id;
        out.currents[2] -= id;
        out.jacobian[4 * m + 1] += gm;
        out.jacobian[4 * m + 2] -= gm + gds;
        out.jacobian[4 * m + 4] += gds;
        out.jacobian[2 * m + 1] -= gm;
        out.jacobian[2 * m + 2] += gm + gds;
        out.jacobian[2 * m + 4] -= gds;

        out.is_finite().then_some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::default();
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        let m = 5;
        let (vg, vs, vb, vdi) = (volts[1], volts[2], volts[3], volts[4]);
        let q_gs = self.c_gs * (vg - vs);
        let q_bd = self.c_db * (vb - vdi);
        let q = [0.0, q_gs, -q_gs, q_bd];
        let mut dq = [0.0_f64; 4 * 5];
        dq[m + 1] = self.c_gs;
        dq[m + 2] = -self.c_gs;
        dq[2 * m + 1] = -self.c_gs;
        dq[2 * m + 2] = self.c_gs;
        dq[3 * m + 3] = self.c_db;
        dq[3 * m + 4] = -self.c_db;
        out.fill_from_terminal_charges(m, volts, &q, &dq);
        out.is_finite().then_some(())
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        const K_B: f64 = 1.380_649e-23;
        let t = temperature.into_base().max(0.0);
        let (id, gm, gds) = self.channel(volts[1] - volts[2], volts[4] - volts[2]);
        let g_noise = gm.abs().max(1.5 * gds.abs());
        let white = (8.0 / 3.0) * K_B * t * g_noise;
        vec![PluginNoiseSource {
            label: "ch_th",
            terminals: [4, 2],
            white_psd_a2_per_hz: white,
            flicker_current_a: id.abs(),
            flicker_psd_1hz: self.flicker_kf_internal * id.abs(),
            flicker_exp: self.flicker_ef,
        }]
    }

    fn dc_beta_term(&self, volts: &[f64]) -> Option<(usize, usize, f64, f64)> {
        let (id, _, _) = self.channel(volts[1] - volts[2], volts[4] - volts[2]);
        Some((4, 2, id, self.beta))
    }
}

/// Exercises a custom user-defined [`CompactModelPlugin`] across every Electra analysis:
/// DC OP, AC, TR-BDF2 transient, Harmonic Balance, adjoint `.NOISE` (white + internal/external
/// flicker), `.TF`, `.SENS` (including `BETA`), `.DISTO`, `.SP`, and `.PZ`.
#[test]
fn custom_compact_model_plugin_joins_all_solver_analyses() {
    let deck = "\
VDD vdd 0 3.0
VIN in 0 1.2
RG in g 1k
RD vdd d 1k
";
    let plugin = Arc::new(ToyFetPlugin::new(0.0, 1.0));
    let mut ckt = NonlinearCircuit::new(parse(deck).unwrap());
    ckt.compact_model("U1", &["d", "g", "0", "0"], plugin)
        .unwrap();

    // 1. DC operating point + KCL + reported external terminal currents
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    let vd = dc.voltage("d").unwrap().into_base();
    assert!(
        (0.5..2.9).contains(&vd),
        "expected active bias drain voltage, got V(d)={vd}"
    );
    let term_i = dc.device("U1").unwrap();
    assert_eq!(term_i.len(), 4);
    let id = term_i[0].into_base();
    let i_rd = (3.0 - vd) / 1000.0;
    assert!(
        (id - i_rd).abs() < 1e-10,
        "drain current {id} must match load resistor current {i_rd}"
    );
    let kcl_sum: f64 = term_i.iter().map(|i| i.into_base()).sum();
    assert!(kcl_sum.abs() < 1e-12, "plugin KCL violated: sum={kcl_sum}");

    // 2. AC small-signal (verifying both G and jwC roll-off)
    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac = ckt
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("VIN", one)
        .unwrap();
    let av_lf = ac
        .solve(Frequency::from_base(1e3))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base();
    let av_hf = ac
        .solve(Frequency::from_base(1e9))
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base();
    assert!(
        av_lf.re < -0.5,
        "inverting common-source LF gain must be negative, got {av_lf:?}"
    );
    assert!(
        av_hf.norm() < 0.5 * av_lf.norm(),
        "reactive charge must roll off gain at 1 GHz: lf={} hf={}",
        av_lf.norm(),
        av_hf.norm()
    );

    // 3. TR-BDF2 transient (step response settles cleanly to DC)
    let tran_deck = "\
VDD vdd 0 3.0
VIN in 0 PULSE(1.0 1.4 1n 1n 1n 20n 50n)
RG in g 1k
RD vdd d 1k
.tran 1n 15n
";
    let mut tckt = NonlinearCircuit::new(parse(tran_deck).unwrap());
    tckt.compact_model(
        "U1",
        &["d", "g", "0", "0"],
        Arc::new(ToyFetPlugin::new(0.0, 1.0)),
    )
    .unwrap();
    let tr = tckt.transient(NewtonOptions::default()).unwrap();
    let v_at = |idx: usize| {
        tr.samples[idx]
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("d"))
            .unwrap()
            .1
            .into_base()
    };
    let v_start = v_at(0);
    let v_end = v_at(tr.samples.len() - 1);
    assert!(
        v_end < v_start - 0.1,
        "step up on gate must pull drain lower: start={v_start} end={v_end}"
    );

    // 4. Single-tone Harmonic Balance
    let hb_spec = HarmonicBalanceSpec {
        fundamental: Frequency::from_base(1e6),
        harmonics: 5,
        source: "VIN".into(),
        excitation: HbExcitation::Voltage {
            dc: ElectricPotential::from_base(1.2),
            amplitude: ElectricPotential::from_base(0.05),
            phase: Angle::from_base(0.0),
        },
        max_iterations: 60,
        tolerance: Dimensionless::from_base(1e-6),
    };
    let hb = ckt
        .harmonic_balance(&hb_spec, NewtonOptions::default())
        .unwrap();
    let dc_hb = hb.harmonic("d", 0).unwrap().into_base().re;
    let h1_hb = hb.harmonic("d", 1).unwrap().into_base().norm();
    assert!(
        (dc_hb - vd).abs() < 0.05,
        "HB DC {dc_hb} should stay near {vd}"
    );
    assert!(
        h1_hb > 0.02,
        "HB fundamental amplitude must be significant: {h1_hb}"
    );

    // 5. Adjoint `.NOISE` (white + external FlickerNoise AND internal flicker_psd_1hz / EF)
    let noise_spec = NoiseSpec {
        output_positive: "d".into(),
        output_negative: None,
        input_source: Some("VIN".into()),
        temperature: ThermodynamicTemperature::from_base(300.15),
    };
    let freqs = [Frequency::from_base(10.0), Frequency::from_base(1e6)];
    let ext_noise = ac
        .noise_sweep_with(
            &noise_spec,
            &AddedNoise {
                flicker: &[FlickerNoise {
                    device_name: "U1".into(),
                    kf: 1e-20,
                    af: 1.0,
                }],
                generators: &[],
            },
            &freqs,
        )
        .unwrap();
    assert!(
        ext_noise.points[0].output.into_base() > ext_noise.points[1].output.into_base(),
        "external 1/f flicker must lift 10 Hz PSD above 1 MHz"
    );

    let mut ckt_int_flk = NonlinearCircuit::new(parse(deck).unwrap());
    ckt_int_flk
        .compact_model(
            "U1",
            &["d", "g", "0", "0"],
            Arc::new(ToyFetPlugin::new(1e-18, 1.25)),
        )
        .unwrap();
    let ac_flk = ckt_int_flk.small_signal(NewtonOptions::default()).unwrap();
    let int_noise = ac_flk.noise_sweep(&noise_spec, &freqs).unwrap();
    let flk_10 = int_noise.points[0]
        .contributions
        .iter()
        .find(|(l, _)| l == "U1:flicker")
        .unwrap()
        .1
        .into_base();
    let flk_1m = int_noise.points[1]
        .contributions
        .iter()
        .find(|(l, _)| l == "U1:flicker")
        .unwrap()
        .1
        .into_base();
    let ratio = flk_10 / flk_1m;
    let expected_ratio = (1e6_f64 / 10.0).powf(1.25);
    assert!(
        (ratio / expected_ratio - 1.0).abs() < 0.05,
        "internal 1/f^1.25 scaling mismatch: got ratio={ratio:.3e}, expected={expected_ratio:.3e}"
    );

    // 6. `.TF`, `.SENS` (including BETA via dc_beta_term), `.DISTO`, `.PZ`, `.SP`
    let out_v = SmallSignalOutput::Voltage {
        positive: "d".into(),
        negative: None,
    };
    let tf = ckt
        .transfer_function(
            &TransferFunctionSpec {
                output: out_v.clone(),
                input_source: "VIN".into(),
            },
            NewtonOptions::default(),
        )
        .unwrap();
    let gain = tf.transfer_function.voltage_gain().unwrap().into_base();
    assert!((gain - av_lf.re).abs() < 1e-2);

    let dc_sens = ckt
        .dc_sensitivity(&out_v, NewtonOptions::default())
        .unwrap();
    let beta_entry = dc_sens
        .entries
        .iter()
        .find(|e| {
            e.part_name.eq_ignore_ascii_case("U1") && e.parameter.eq_ignore_ascii_case("BETA")
        })
        .expect("plugin dc_beta_term must appear in DC .SENS BETA");
    assert!(
        beta_entry.sensitivity < 0.0,
        "increasing BETA lowers drain voltage: got {}",
        beta_entry.sensitivity
    );

    let disto = ckt
        .disto(
            &DistoSpec {
                sweep: AcSpec {
                    kind: AcSweepKind::Linear,
                    points: 1,
                    start: Frequency::from_base(1e4),
                    stop: Frequency::from_base(1e4),
                },
                f2_over_f1: None,
            },
            &[(
                "VIN".into(),
                AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(0.01, 0.0))),
            )],
            None,
            NewtonOptions::default(),
        )
        .unwrap();
    assert!(disto[0].hd2_node("d").unwrap().into_base().norm() > 0.0);

    let pz = ac
        .pole_zero(&PoleZeroSpec {
            input_source: "VIN".into(),
            output_positive: "d".into(),
            output_negative: None,
        })
        .unwrap();
    assert!(
        !pz.poles.is_empty(),
        "plugin with reactive charge must yield poles"
    );

    let sp_deck = "\
VDD vdd 0 3.0
V1 s1 0 1.2
R1 s1 g 50
RD vdd d 1k
C2 d p2 1u
R2 p2 s2 50
V2 s2 0 0
";
    let mut sp_ckt = NonlinearCircuit::new(parse(sp_deck).unwrap());
    sp_ckt
        .compact_model(
            "U1",
            &["d", "g", "0", "0"],
            Arc::new(ToyFetPlugin::new(0.0, 1.0)),
        )
        .unwrap();
    let sp_ac = sp_ckt.small_signal(NewtonOptions::default()).unwrap();
    let sp_res = sp_ac
        .s_parameters(
            &[
                RfPort {
                    name: "V1".into(),
                    port_number: 1,
                    positive: "g".into(),
                    negative: "0".into(),
                    reference: ElectricalImpedance::from_base(50.0),
                },
                RfPort {
                    name: "V2".into(),
                    port_number: 2,
                    positive: "p2".into(),
                    negative: "0".into(),
                    reference: ElectricalImpedance::from_base(50.0),
                },
            ],
            [Frequency::from_base(1e6)],
        )
        .unwrap();
    assert!(sp_res.s(0, 1, 0).unwrap().norm() > 0.0);
}

/// Verifies [`CompactAdapter`] wrapping [`Psp103`] with explicit pin permutation `[0, 1, 3, 2]`
/// (internal `[D, G, B, S]` -> caller `[D, G, S, B]`) matches native `NonlinearCircuit::psp103_mosfet`
/// to machine precision across DC, AC, and noise.
#[test]
fn compact_adapter_psp103_matches_native_psp103_mosfet() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        drain_resistance: ElectricalImpedance::from_base(25.0),
        source_resistance: ElectricalImpedance::from_base(15.0),
        ..Psp103Spec::default()
    };
    let psp_native = Psp103::new(&spec, room).unwrap();
    let psp_wrapped = Psp103::new(&spec, room).unwrap();

    // Invalid permutation must be rejected.
    assert!(
        CompactAdapter::with_permutation(Psp103::new(&spec, room).unwrap(), "bad", [0, 0, 1, 2])
            .is_none()
    );

    let adapter = CompactAdapter::with_permutation(psp_wrapped, "psp103", [0, 1, 3, 2])
        .unwrap()
        .with_lead_resistances(vec![
            (0, "drain", spec.drain_resistance),
            (2, "source", spec.source_resistance),
        ]);

    let deck = "\
VDD vdd 0 1.8
VG g 0 1.0
RD vdd d 2k
";
    let mut ckt_native = NonlinearCircuit::new(parse(deck).unwrap());
    ckt_native
        .psp103_mosfet("M1", ["d", "g", "0", "0"], &psp_native)
        .unwrap();

    let mut ckt_plugin = NonlinearCircuit::new(parse(deck).unwrap());
    ckt_plugin
        .compact_model("M1", &["d", "g", "0", "0"], Arc::new(adapter))
        .unwrap();

    let dc_nat = ckt_native
        .operating_point(NewtonOptions::default())
        .unwrap();
    let dc_plg = ckt_plugin
        .operating_point(NewtonOptions::default())
        .unwrap();
    let vd_nat = dc_nat.voltage("d").unwrap().into_base();
    let vd_plg = dc_plg.voltage("d").unwrap().into_base();
    assert!(
        (vd_nat - vd_plg).abs() < 1e-12,
        "DC V(d) mismatch: native={vd_nat:.15e} plugin={vd_plg:.15e}"
    );
    for k in 0..4 {
        let i_nat = dc_nat.device("M1").unwrap()[k].into_base();
        let i_plg = dc_plg.device("M1").unwrap()[k].into_base();
        assert!(
            (i_nat - i_plg).abs() < 1e-12 * (1.0 + i_nat.abs()),
            "DC terminal {k} current mismatch: native={i_nat:.15e} plugin={i_plg:.15e}"
        );
    }

    let one = AcExcitation::Voltage(ElectricPotential::from_base(Complex64::new(1.0, 0.0)));
    let ac_nat = ckt_native
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("VG", one)
        .unwrap();
    let ac_plg = ckt_plugin
        .small_signal(NewtonOptions::default())
        .unwrap()
        .with_source("VG", one)
        .unwrap();
    for f in [1e3, 1e8, 1e10] {
        let g_nat = ac_nat
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        let g_plg = ac_plg
            .solve(Frequency::from_base(f))
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base();
        assert!(
            (g_nat - g_plg).norm() < 1e-10 * (1.0 + g_nat.norm()),
            "AC gain mismatch at {f} Hz: native={g_nat:?} plugin={g_plg:?}"
        );
    }

    let nspec = NoiseSpec {
        output_positive: "d".into(),
        output_negative: None,
        input_source: Some("VG".into()),
        temperature: room,
    };
    let n_nat = ac_nat
        .noise_sweep(&nspec, &[Frequency::from_base(1e6)])
        .unwrap();
    let n_plg = ac_plg
        .noise_sweep(&nspec, &[Frequency::from_base(1e6)])
        .unwrap();
    let psd_nat = n_nat.points[0].output.into_base();
    let psd_plg = n_plg.points[0].output.into_base();
    assert!(
        (psd_nat - psd_plg).abs() <= 1e-10 * psd_nat,
        "noise PSD mismatch: native={psd_nat:.12e} plugin={psd_plg:.12e}"
    );
}

/// Verifies noise validation rejects invalid plugin noise descriptors cleanly (out-of-bounds
/// terminals, negative white PSD, NaN flicker PSD, non-positive flicker exponent).
#[test]
fn plugin_noise_validation_rejects_malformed_sources() {
    struct BadNoisePlugin(PluginNoiseSource);
    impl CompactModelPlugin for BadNoisePlugin {
        fn model_name(&self) -> &'static str {
            "bad_noise"
        }
        fn num_terminals(&self) -> usize {
            2
        }
        fn paths(&self) -> &[[usize; 2]] {
            &[[0, 1]]
        }
        fn junctions(&self) -> &[[usize; 2]] {
            &[]
        }
        fn stores(&self) -> &[[usize; 2]] {
            &[]
        }
        fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
            let g = 1e-3;
            let i = g * (volts[0] - volts[1]);
            Some(DynCompactLoad {
                currents: vec![i, -i],
                jacobian: vec![g, -g, -g, g],
            })
        }
        fn stored(&self, _volts: &[f64]) -> Option<DynCompactCharge> {
            Some(DynCompactCharge::zeros(2, 0))
        }
        fn noise_sources(
            &self,
            _volts: &[f64],
            _temperature: ThermodynamicTemperature,
        ) -> Vec<PluginNoiseSource> {
            vec![self.0]
        }
    }

    let cases = [
        PluginNoiseSource::white("oob", [0, 5], 1e-20, 0.0),
        PluginNoiseSource::white("neg", [0, 1], -1e-20, 0.0),
        PluginNoiseSource::white("nan", [0, 1], f64::NAN, 0.0),
        PluginNoiseSource {
            label: "bad_ef",
            terminals: [0, 1],
            white_psd_a2_per_hz: 0.0,
            flicker_current_a: 0.0,
            flicker_psd_1hz: 1e-20,
            flicker_exp: 0.0,
        },
    ];
    let nspec = NoiseSpec {
        output_positive: "out".into(),
        output_negative: None,
        input_source: None,
        temperature: ThermodynamicTemperature::from_base(300.15),
    };
    for bad in cases {
        let mut ckt = NonlinearCircuit::new(parse("V1 in 0 1\nR1 in out 1k\n").unwrap());
        ckt.compact_model("U1", &["out", "0"], Arc::new(BadNoisePlugin(bad)))
            .unwrap();
        let ac = ckt.small_signal(NewtonOptions::default()).unwrap();
        assert!(
            ac.noise_sweep(&nspec, &[Frequency::from_base(1e3)])
                .is_err(),
            "malformed noise source {bad:?} must be rejected"
        );
    }
}

/// Verifies `uses_ground_reference() == true` for a 5-terminal electro-thermal plugin both
/// with `RTH == 0` (floating `dt` cleanly shunted by `GMIN` without breaking external thermal
/// sources) and with `RTH > 0` (self-heating raises `V(dt) = RTH * P_diss`).
#[test]
fn ground_referenced_five_terminal_electrothermal_plugin() {
    struct ThermalResistor {
        r0: f64,
        rth: f64,
        paths: Vec<[usize; 2]>,
        junctions: Vec<[usize; 2]>,
    }
    impl ThermalResistor {
        fn new(r0: f64, rth: f64) -> Self {
            let junctions = if rth == 0.0 { vec![[4, 5]] } else { vec![] };
            Self {
                r0,
                rth,
                paths: vec![[0, 2], [1, 2], [3, 2], [4, 5]],
                junctions,
            }
        }
    }
    impl CompactModelPlugin for ThermalResistor {
        fn model_name(&self) -> &'static str {
            "thermal_res"
        }
        fn num_terminals(&self) -> usize {
            5
        }
        fn uses_ground_reference(&self) -> bool {
            true
        }
        fn paths(&self) -> &[[usize; 2]] {
            &self.paths
        }
        fn junctions(&self) -> &[[usize; 2]] {
            &self.junctions
        }
        fn stores(&self) -> &[[usize; 2]] {
            &[]
        }
        fn load(&self, v: &[f64]) -> Option<DynCompactLoad> {
            let m = 6;
            let mut out = DynCompactLoad::zeros(m);
            let vce = v[0] - v[2];
            let dt = v[4];
            let g = 1.0 / (self.r0 * (1.0 + 0.001 * dt).max(0.1));
            let i_ce = g * vce;
            let dg_ddt = -g * g * self.r0 * 0.001;
            let di_dvce = g;
            let di_ddt = dg_ddt * vce;

            out.currents[0] += i_ce;
            out.currents[2] -= i_ce;
            out.jacobian[0] += di_dvce;
            out.jacobian[2] -= di_dvce;
            out.jacobian[4] += di_ddt;
            out.jacobian[2 * m] -= di_dvce;
            out.jacobian[2 * m + 2] += di_dvce;
            out.jacobian[2 * m + 4] -= di_ddt;

            if self.rth > 0.0 {
                let gth = 1.0 / self.rth;
                let p = vce * i_ce;
                let dp_dvce = i_ce + vce * di_dvce;
                let dp_ddt = vce * di_ddt;
                let i_t = gth * dt - p;
                out.currents[4] += i_t;
                out.currents[5] -= i_t;
                out.jacobian[4 * m] -= dp_dvce;
                out.jacobian[4 * m + 2] += dp_dvce;
                out.jacobian[4 * m + 4] += gth - dp_ddt;
                out.jacobian[5 * m] += dp_dvce;
                out.jacobian[5 * m + 2] -= dp_dvce;
                out.jacobian[5 * m + 4] -= gth - dp_ddt;
            }
            Some(out)
        }
        fn stored(&self, _v: &[f64]) -> Option<DynCompactCharge> {
            Some(DynCompactCharge::zeros(6, 0))
        }
    }

    // Case A: RTH == 0 with floating `dt` node resolves cleanly to dt == 0 via GMIN shunt.
    let mut ckt_iso = NonlinearCircuit::new(parse("VC c 0 2.0\nVB b 0 0\n").unwrap());
    ckt_iso
        .compact_model(
            "Q1",
            &["c", "b", "0", "0", "dt"],
            Arc::new(ThermalResistor::new(100.0, 0.0)),
        )
        .unwrap();
    let op_iso = ckt_iso.operating_point(NewtonOptions::default()).unwrap();
    assert!(op_iso.voltage("dt").unwrap().into_base().abs() < 1e-12);

    // Case B: RTH == 500 K/W raises V(dt) to RTH * P_diss (~20 K for ~40 mW).
    let mut ckt_sh = NonlinearCircuit::new(parse("VC c 0 2.0\nVB b 0 0\n").unwrap());
    ckt_sh
        .compact_model(
            "Q1",
            &["c", "b", "0", "0", "dt"],
            Arc::new(ThermalResistor::new(100.0, 500.0)),
        )
        .unwrap();
    let op_sh = ckt_sh.operating_point(NewtonOptions::default()).unwrap();
    let dt = op_sh.voltage("dt").unwrap().into_base();
    let ic = op_sh.device("Q1").unwrap()[0].into_base();
    let expected_dt = 500.0 * 2.0 * ic;
    assert!(
        dt > 15.0 && (dt - expected_dt).abs() < 1e-9,
        "got dt={dt}, expected={expected_dt}"
    );
}

/// Verifies `Card.version`, `MFG=...` string metadata, 3/4/5-terminal `Q` card disambiguation,
/// and 4-terminal `LEVEL=1` BJT backwards compatibility.
#[test]
fn card_version_and_five_terminal_q_grammar() {
    // 1. VERSION=3.3.0 and MFG=... do not trip numeric field parsing.
    let deck_ver = "\
VCC vcc 0 5
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 sub QN 1.0
.model QN NPN(LEVEL=1 VERSION=1.0.0 MFG=Fairchild IS=1e-14 BF=100)
.end
";
    let parsed = parse_nonlinear(deck_ver).expect("VERSION and MFG metadata + 4-pin Q must parse");
    let op = parsed.operating_point(NewtonOptions::default()).unwrap();
    let vc = op
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("c"))
        .unwrap()
        .1
        .into_base();
    assert!(
        (0.1..4.9).contains(&vc),
        "4-terminal LEVEL=1 BJT must bias normally, V(c)={vc}"
    );

    // 2. Node named identically to the model (`sub` == `QN`) still disambiguates cleanly.
    let deck_collision = "\
VCC vcc 0 5
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 QN QN
.model QN NPN(IS=1e-14 BF=100)
.end
";
    let parsed_col =
        parse_nonlinear(deck_collision).expect("node colliding with model name must disambiguate");
    let op_col = parsed_col
        .operating_point(NewtonOptions::default())
        .unwrap();
    let vc_col = op_col
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("c"))
        .unwrap()
        .1
        .into_base();
    assert!((vc - vc_col).abs() < 1e-9);

    // 3. 5-terminal Q card parses the 5 nodes cleanly and LEVEL=1 explicitly rejects 5 terminals
    //    (rather than misreading the substrate node as an unknown model!).
    let deck_5pin_l1 = "\
VCC vcc 0 5
RC vcc c 1k
RB vcc b 100k
Q1 c b 0 sub dt QN
.model QN NPN(LEVEL=1 IS=1e-14 BF=100)
.end
";
    let err = match parse_nonlinear(deck_5pin_l1) {
        Ok(_) => panic!("LEVEL=1 BJT must reject 5 terminals cleanly"),
        Err(e) => e,
    };
    assert!(
        err.message.contains("LEVEL=1") && err.message.contains("5"),
        "expected explicit LEVEL=1 5-terminal rejection, got: {}",
        err.message
    );
    assert!(
        !err.message.contains("unknown model"),
        "must not misread substrate node as unknown model, got: {}",
        err.message
    );
}

/// Verifies `NonlinearCircuit::compact_model` validates terminal count, node indices, and
/// duplicate device names before mutating circuit state.
#[test]
fn compact_model_registration_validates_contract() {
    let mut ckt = NonlinearCircuit::new(parse("V1 a 0 1\n").unwrap());
    let plugin: Arc<dyn CompactModelPlugin> = Arc::new(ToyFetPlugin::new(0.0, 1.0));
    let err = ckt
        .compact_model("U1", &["a", "0"], Arc::clone(&plugin))
        .unwrap_err();
    assert!(matches!(err, NonlinearError::Source(_)));

    // Failed registration must not have claimed the name "U1".
    ckt.compact_model("U1", &["a", "0", "0", "0"], Arc::clone(&plugin))
        .unwrap();
    let dup = ckt
        .compact_model("U1", &["a", "0", "0", "0"], plugin)
        .unwrap_err();
    assert!(matches!(dup, NonlinearError::DuplicateName(_)));
}

/// Verifies `CompactModelPlugin::runaway_junction` surfaces `NonlinearError::UnboundedJunction`
/// naming the offending plugin device instance.
#[test]
fn compact_model_plugin_runaway_junction_reports_unbounded_junction() {
    struct RunawayDiodePlugin;
    impl CompactModelPlugin for RunawayDiodePlugin {
        fn model_name(&self) -> &'static str {
            "runaway_diode"
        }
        fn num_terminals(&self) -> usize {
            2
        }
        fn paths(&self) -> &[[usize; 2]] {
            &[[0, 1]]
        }
        fn junctions(&self) -> &[[usize; 2]] {
            &[[0, 1]]
        }
        fn stores(&self) -> &[[usize; 2]] {
            &[]
        }
        fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
            let v = volts[0] - volts[1];
            let vt = 0.02585;
            let arg = v / vt;
            if arg > 100.0 {
                return None;
            }
            let is = 1e-14;
            let e = arg.exp();
            let i = is * (e - 1.0);
            let g = is * e / vt;
            Some(DynCompactLoad {
                currents: vec![i, -i],
                jacobian: vec![g, -g, -g, g],
            })
        }
        fn stored(&self, _volts: &[f64]) -> Option<DynCompactCharge> {
            Some(DynCompactCharge::zeros(2, 0))
        }
        fn runaway_junction(&self, volts: &[f64]) -> bool {
            (volts[0] - volts[1]) > 2.0
        }
    }

    // Driving an ideal zero-Rs diode plugin directly from a 10 V voltage source triggers runaway.
    let mut ckt = NonlinearCircuit::new(parse("V1 a 0 10\n").unwrap());
    ckt.compact_model("UD1", &["a", "0"], Arc::new(RunawayDiodePlugin))
        .unwrap();
    let err = ckt
        .operating_point(NewtonOptions::default())
        .expect_err("unbounded forward-biased diode plugin must fail");
    assert!(
        matches!(&err, NonlinearError::UnboundedJunction { devices, .. } if devices.iter().any(|d| d == "UD1")),
        "expected UnboundedJunction naming UD1, got: {err:?}"
    );
}
