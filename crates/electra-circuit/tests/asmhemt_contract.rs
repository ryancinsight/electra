//! Qualification and regression tests for native CMC ASM-HEMT (`LEVEL=101`) and
//! BSIM-CMG (`LEVEL=72`) contracts: instance scaling, card disambiguation, invalid-bias
//! rejection, nominal-temperature parameter continuity, thermal energy conservation, and
//! high-voltage GaN stress convergence.

use electra_circuit::{
    ElectricConductance, Time, TranSpec,
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse_nonlinear,
    semiconductor::{
        AsmHemt, AsmHemtSpec, BsimCmg, BsimCmgSpec, CompactModelPlugin, Polarity,
        ThermodynamicTemperature as Temperature,
    },
};

fn hemt(spec: &AsmHemtSpec) -> AsmHemt {
    AsmHemt::new(spec, Temperature::from_base(300.15)).unwrap()
}

#[test]
fn instance_scale_is_applied_once() {
    for (card_prefix, family) in [
        ("Z1 d g 0", "asmhemt()"),
        ("Z1 d g 0", "ganhemt()"),
        ("M1 d g 0", "hemt()"),
    ] {
        let id = |scale: &str| {
            let deck = parse_nonlinear(&format!(
                "VD d 0 5\nVG g 0 -1\n{card_prefix} gan {scale}\n.model gan {family}\n"
            ))
            .unwrap();
            let network = deck.build().unwrap();
            let dc = network
                .operating_point(NewtonOptions {
                    leakage: ElectricConductance::from_base(0.),
                    ..NewtonOptions::default()
                })
                .unwrap();
            let inst_name = &card_prefix[..2];
            dc.devices()
                .find(|(name, _)| name.eq_ignore_ascii_case(inst_name))
                .unwrap()
                .1[0]
                .into_base()
        };
        let single = id("M=1");
        assert!(
            single > 1e-3,
            "expected positive drain current, got {single}"
        );
        let quad = id("M=4");
        assert!(
            (quad - 4.0 * single).abs() <= 1e-12 * quad.abs(),
            "{card_prefix} {family}: M=4 gave {quad:e}, expected 4x single = {:e}",
            4.0 * single
        );
        let half = id("M=2 AREA=0.25");
        assert!(
            (half - 0.5 * single).abs() <= 1e-12 * single.abs(),
            "{card_prefix} {family}: M=2 AREA=0.25 gave {half:e}, expected 0.5x single = {:e}",
            0.5 * single
        );
    }
}

#[test]
fn three_pin_z_off_and_four_pin_m_bulk_do_not_collide_with_hemt_model_names() {
    // 1. 3-pin Z card with `OFF` flag must not be hijacked by an unrelated `.model off asmhemt(...)`.
    let z_voltage = |extra: &str| {
        let deck = parse_nonlinear(&format!(
            "V1 vdd 0 10\nVG g 0 -1.5\nR1 vdd d 200\nZ1 d g 0 gan OFF\n.model gan asmhemt(VOFF=-3.0)\n{extra}\n.end\n"
        ))
        .unwrap();
        deck.build()
            .unwrap()
            .operating_point(deck.options())
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base()
    };
    assert_eq!(
        z_voltage(""),
        z_voltage(".model off asmhemt(VOFF=-0.5)"),
        "unrelated `.model off` must not hijack `Z1 d g 0 gan OFF`"
    );

    // 2. 4-pin MOSFET whose bulk node shares a name with a declared HEMT model must still parse.
    let m_bulk = |bulk_node: &str, extra: &str| {
        let deck = parse_nonlinear(&format!(
            "V1 vdd 0 1.2\nVG g 0 0.9\nVB {bulk_node} 0 0\nR1 vdd d 1k\nM1 d g 0 {bulk_node} nmod\n.model nmod nmos(LEVEL=1)\n{extra}\n.end\n"
        ))
        .unwrap();
        deck.build()
            .unwrap()
            .operating_point(deck.options())
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base()
    };
    assert_eq!(
        m_bulk("bulk", ""),
        m_bulk("gan", ".model gan asmhemt()"),
        "4-pin MOSFET with bulk node matching HEMT model name must parse identically"
    );

    // 3. 4-pin HEMT on M card whose bulk node shares the HEMT model name.
    let m_hemt_4pin = parse_nonlinear(
        "V1 d 0 5\nVG g 0 -1.5\nVB gan 0 0\nM1 d g 0 gan gan W=100u\n.model gan asmhemt()\n.end\n",
    )
    .unwrap();
    let ckt4 = m_hemt_4pin.build().unwrap();
    let dc4 = ckt4.operating_point(NewtonOptions::default()).unwrap();
    assert!(
        dc4.devices()
            .find(|(n, _)| n.eq_ignore_ascii_case("M1"))
            .unwrap()
            .1[0]
            .into_base()
            > 1e-3
    );
}

#[test]
fn named_hemt_families_reject_contradictory_levels() {
    for family in ["asmhemt(level=1)", "hemt(level=72)", "ganhemt(level=103)"] {
        // Must reject even when the model card is never instantiated (matching bsimcmg/psp103).
        assert!(
            parse_nonlinear(&format!("V1 a 0 1\nR1 a 0 1k\n.model h {family}\n.end\n")).is_err(),
            "contradictory level in `{family}` must be rejected at parse time"
        );
    }
}

#[test]
fn invalid_bias_is_not_valid_silence() {
    let m = hemt(&AsmHemtSpec {
        external_terminals: 4,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        gsub: 0.0,
        ..AsmHemtSpec::default()
    });
    let t = Temperature::from_base(300.15);
    // Wrong length, NaN, Inf, and non-positive or NaN temperatures must return None.
    assert!(m.try_noise_sources(&[5.0, -1.0, 0.0], t).is_none());
    assert!(
        m.try_noise_sources(&[5.0, -1.0, 0.0, f64::NAN], t)
            .is_none()
    );
    assert!(
        m.try_noise_sources(&[5.0, -1.0, 0.0, f64::INFINITY], t)
            .is_none()
    );
    assert!(
        m.try_noise_sources(&[5.0, -1.0, 0.0, 0.0], Temperature::from_base(-1.0))
            .is_none()
    );
    assert!(
        m.try_noise_sources(&[5.0, -1.0, 0.0, 0.0], Temperature::from_base(0.0))
            .is_none()
    );
    assert!(
        m.try_noise_sources(&[5.0, -1.0, 0.0, 0.0], Temperature::from_base(f64::NAN))
            .is_none()
    );
    // NaN on an unused bulk node (gsub=0) must also fail load/stored.
    assert!(m.load(&[5.0, -1.0, 0.0, f64::NAN]).is_none());
    assert!(m.stored(&[5.0, -1.0, 0.0, f64::NAN]).is_none());
    // Valid bias returns positive white channel noise.
    assert!(m.try_noise_sources(&[5.0, -1.0, 0.0, 0.0], t).unwrap()[0].white_psd_a2_per_hz > 0.0);
}

#[test]
fn nominal_temperature_rg_vsat_and_ptwg_have_no_floor_offset_bias() {
    let t = Temperature::from_base(300.15);

    // 1. Self-heated ASM-HEMT internal RG at ΔT = 0, T = TNOM must equal exact RG (not 1.2 * RG).
    let m_rg = hemt(&AsmHemtSpec {
        external_terminals: 5,
        shmod: 1,
        rth0: 50.0,
        rg: 10.0,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        ..AsmHemtSpec::default()
    });
    // Nodes: 0=D, 1=G, 2=S, 3=B, 4=DT, 5=gi, 6=gnd
    let v = [5.0, 0.2, 0.0, 0.0, 0.0, 0.1, 0.0];
    let load = m_rg.load(&v).unwrap();
    let i_g = load.currents[1];
    let expected_ig = (0.2 - 0.1) / 10.0;
    assert!(
        (i_g - expected_ig).abs() / expected_ig < 1e-4,
        "self-heated RG at T=TNOM must equal RG=10 Ω: I_g={i_g:.6e} vs expected {expected_ig:.6e}"
    );
    // Clamped thermal rises have zero thermal Jacobian column.
    for rise in [-270.0, 800.0] {
        let mut vc = v;
        vc[4] = rise;
        let lc = m_rg.load(&vc).unwrap();
        let n = m_rg.total_nodes();
        for row in lc.jacobian.chunks_exact(n) {
            assert_eq!(
                row[4], 0.0,
                "clamped thermal rise {rise} must have d/dT = 0"
            );
        }
    }

    // 2. BsimCmg PTWG continuity at PTWG -> 0 (must not jump by +10%!).
    let base_spec = BsimCmgSpec {
        ptwg: 0.0,
        js: 0.0,
        ..BsimCmgSpec::default_for(Polarity::N)
    };
    let tiny_ptwg = BsimCmgSpec {
        ptwg: 1e-12,
        ..base_spec
    };
    let id0 = BsimCmg::new(&base_spec, t)
        .unwrap()
        .load(&[0.8, 0.9, 0.0, 0.0])
        .unwrap()
        .currents[0];
    let id_eps = BsimCmg::new(&tiny_ptwg, t)
        .unwrap()
        .load(&[0.8, 0.9, 0.0, 0.0])
        .unwrap()
        .currents[0];
    let rel_jump = (id_eps - id0).abs() / id0.abs();
    assert!(
        rel_jump < 1e-5,
        "BsimCmg PTWG=1e-12 vs PTWG=0 jumped by {:.3e} (id0={id0:.6e}, id_eps={id_eps:.6e})",
        rel_jump
    );
}

#[test]
fn substrate_leakage_power_conserves_energy_in_self_heating() {
    let m = hemt(&AsmHemtSpec {
        external_terminals: 5,
        shmod: 1,
        rth0: 50.0,
        gsub: 1e-2,
        rsc: 0.0,
        rdc: 0.0,
        ns0accs: 0.0,
        ns0accd: 0.0,
        ..AsmHemtSpec::default()
    });
    // Nodes: 0=D, 1=G, 2=S, 3=B, 4=DT, 5=gnd
    let v = [10.0, -1.0, 0.0, -5.0, 0.0, 0.0];
    let load = m.load(&v).unwrap();
    let p_elec: f64 = (0..4).map(|k| v[k] * load.currents[k]).sum();
    // At ΔT = 0, I_th = 0/R_th - P_diss = -P_diss.
    let p_th = -load.currents[4];
    assert!(
        (p_th - p_elec).abs() / p_elec.abs() < 1e-12,
        "thermal power P_th={p_th:.8e} must equal electrical power P_elec={p_elec:.8e}"
    );
}

#[test]
fn high_voltage_650v_gan_stress_with_shmod_trapmod2_igmod1_converges() {
    let deck = "\
* 650 V GaN HEMT high-voltage switching stress (SHMOD=1 + TRAPMOD=2 + IGMOD=1)
VDD vdd 0 650
RL vdd d 1k
VG g 0 PULSE(-6 0 1u 0.5u 0.5u 4u 10u)
Z1 d g 0 0 dt gan650 W=200u L=0.5u
.model gan650 asmhemt(VOFF=-3.0 ETA0=1e-4 U0=0.15 VSAT=1.5e5 RSC=1.0 RDC=1.0 RG=5.0
+ IGMOD=1 IGSDIO=1e-7 NJGS=2.0 IGPF=1e-11 VPF=3.0
+ SHMOD=1 RTH0=15.0 CTH0=5e-6
+ TRAPMOD=2 TAUCAP1=50n TAUEM1=1m CTRAP1=1n ATRAP1=2e-3 VTRAPTH1=20 VOFFTR1=0.3 RDTR1=2.0
+ TAUCAP2=200n TAUEM2=5m CTRAP2=1n ATRAP2=1e-3 VTRAPTH2=50 VOFFTR2=0.2 RDTR2=1.0)
.end
";
    let parsed = parse_nonlinear(deck).unwrap();
    let ckt = parsed.build().unwrap();
    let opts = NewtonOptions::default();

    // DC off-state at V_g = -6 V, V_dd = 650 V.
    let dc = ckt.operating_point(opts).unwrap();
    let vd_dc = dc.voltage("d").unwrap().into_base();
    let dt_dc = dc.voltage("dt").unwrap().into_base();
    assert!(
        vd_dc > 600.0 && dt_dc.is_finite() && dt_dc >= 0.0,
        "650 V off-state DC must block >600 V with finite ΔT: vd={vd_dc:.2}, dt={dt_dc:.3}"
    );

    // Transient turn-on from 650 V off-state.
    let tr = ckt
        .transient_within(
            TranSpec {
                step: Time::from_base(0.2e-6),
                stop: Time::from_base(3.0e-6),
                start: Time::from_base(0.0),
                max_step: Some(Time::from_base(0.2e-6)),
            },
            opts,
            TransientAccuracy::default(),
        )
        .unwrap();
    let vd_end = tr
        .samples
        .last()
        .unwrap()
        .volts
        .get("d")
        .unwrap()
        .into_base();
    let dt_end = tr
        .samples
        .last()
        .unwrap()
        .volts
        .get("dt")
        .unwrap()
        .into_base();
    assert!(
        vd_end < 400.0 && vd_dc - vd_end > 250.0 && dt_end > dt_dc && dt_end.is_finite(),
        "650 V turn-on transient must pull drain down >250 V and heat device: vd_dc={vd_dc:.2}, vd_end={vd_end:.2}, dt_end={dt_end:.3}"
    );
}

#[test]
fn limit_preserves_series_access_drop_on_high_voltage_step() {
    let m = hemt(&AsmHemtSpec {
        external_terminals: 3,
        rsc: 1.0,
        rdc: 1.0,
        ..AsmHemtSpec::default()
    });
    // Nodes: 0=D, 1=G, 2=S, 3=di, 4=si
    let old = [0.0, -6.0, 0.0, 0.0, 0.0];
    let new = [650.0, -6.0, 0.0, 650.0, 0.0];
    let mut out = [0.0; 5];
    m.limit(&new, &old, &mut out);
    assert!(
        (out[0] - out[3]).abs() < 1e-12,
        "limit() must preserve zero series access drop (v_d - v_di): out={out:?}"
    );
    assert!(
        (out[3] - out[4] - 10.0).abs() < 1e-12,
        "intrinsic v_ds step must still be clamped to 10 V: out={out:?}"
    );
}
