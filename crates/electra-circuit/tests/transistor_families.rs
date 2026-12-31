//! Integration tests for all FET, wide-bandgap, exotic, bipolar, and hybrid transistor families.
use aequitas::systems::si::quantities::{
    Capacitance, Dimensionless, ElectricConductance, ElectricCurrent, ElectricPotential,
    ElectricalImpedance,
};
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit};
use electra_circuit::parse;
use electra_circuit::semiconductor::{
    AvalancheBipolar, Bipolar, CascodeGan, DarlingtonPair, DiodeModel, DualGateMosfet, EkvMosfet,
    EkvSpec, Fefet, FloatingGateMosfet, GrapheneFet, HbtTechnology, Hemt, HemtSpec, HemtTechnology,
    Igbt, IgbtArchitecture, IgbtSpec, IsfetBioFet, Jfet, JfetKind, JfetSpec, JunctionDiode,
    MosfetArchitecture, Polarity, SchottkyBipolar, SingleElectronTransistor, SziklaiPair, Tfet,
    ThermodynamicTemperature, ThinFilmFet, Ujt, build_hbt, hbt_spec,
};

#[test]
fn mosfet_architecture_presets_and_specialized_gates() {
    let archs = [
        MosfetArchitecture::Planar,
        MosfetArchitecture::Vmos,
        MosfetArchitecture::UmosTrench,
        MosfetArchitecture::Ldmos,
        MosfetArchitecture::Vdmos,
        MosfetArchitecture::Superjunction,
        MosfetArchitecture::SiCMosfet,
        MosfetArchitecture::GeMosfet,
        MosfetArchitecture::FinFet,
        MosfetArchitecture::GaaNanosheet,
        MosfetArchitecture::MbcFet,
        MosfetArchitecture::Cfet,
        MosfetArchitecture::Fdsoi,
    ];
    let t = ThermodynamicTemperature::from_base(300.0);
    for arch in archs {
        let spec = EkvSpec::for_architecture(arch, Polarity::N);
        let mos = EkvMosfet::new(&spec, t).expect("valid EKV preset");
        let pt = mos.at(
            ElectricPotential::from_base(5.0),
            ElectricPotential::from_base(4.5),
            ElectricPotential::from_base(0.0),
        );
        assert!(
            pt.drain_current.into_base() > 0.0,
            "arch {arch:?} had non-positive Id"
        );
    }

    let isfet = IsfetBioFet {
        base_threshold: ElectricPotential::from_base(0.5),
        ph_pzc: 2.0,
        sensitivity_factor: 0.98,
        temperature: t,
    };
    let dv = isfet.threshold_at_ph(7.0).into_base() - isfet.threshold_at_ph(6.0).into_base();
    assert!(
        dv > 0.05 && dv < 0.062,
        "R14-3: n-channel ISFET V_th(pH) must increase ~+58 mV/pH: {dv}"
    );
    assert!(
        (isfet.threshold_at_ph(isfet.ph_pzc).into_base() - 0.5).abs() < 1e-15,
        "V_th(pH_pzc) must equal base_threshold"
    );

    let fg = FloatingGateMosfet {
        base_threshold: ElectricPotential::from_base(0.5),
        control_capacitance: Capacitance::from_base(2e-15),
        total_capacitance: Capacitance::from_base(4e-15),
    };
    assert!((fg.coupling_ratio().into_base() - 0.5).abs() < 1e-12);
    assert!(fg.threshold_with_charge(-2e-15).into_base() > 1.0);

    let dg = DualGateMosfet {
        v_t1_0: ElectricPotential::from_base(0.6),
        back_gate_coupling: Dimensionless::from_base(0.25),
    };
    assert!(
        dg.effective_threshold(ElectricPotential::from_base(1.0))
            .into_base()
            < 0.6
    );
}

#[test]
fn jfet_mesfet_hemt_fd_derivatives_and_cascode_mna() {
    let jfet = Jfet::new(JfetSpec {
        kind: JfetKind::GaAsMesfet,
        ..Default::default()
    })
    .unwrap();
    let eps = 1e-5;
    let pt = jfet.at(
        ElectricPotential::from_base(-0.5),
        ElectricPotential::from_base(2.5),
    );
    let id_gp = jfet
        .at(
            ElectricPotential::from_base(-0.5 + eps),
            ElectricPotential::from_base(2.5),
        )
        .drain_current
        .into_base();
    let id_gm = jfet
        .at(
            ElectricPotential::from_base(-0.5 - eps),
            ElectricPotential::from_base(2.5),
        )
        .drain_current
        .into_base();
    let id_dp = jfet
        .at(
            ElectricPotential::from_base(-0.5),
            ElectricPotential::from_base(2.5 + eps),
        )
        .drain_current
        .into_base();
    let id_dm = jfet
        .at(
            ElectricPotential::from_base(-0.5),
            ElectricPotential::from_base(2.5 - eps),
        )
        .drain_current
        .into_base();
    assert!(((id_gp - id_gm) / (2.0 * eps) - pt.transconductance.into_base()).abs() < 1e-6);
    assert!(((id_dp - id_dm) / (2.0 * eps) - pt.output_conductance.into_base()).abs() < 1e-6);

    // JFET DC MNA solve
    let mut ckt_j =
        NonlinearCircuit::new(parse("VDD vdd 0 5\nVG g 0 -0.5\nRD vdd d 500\n").unwrap());
    jfet.stamp(&mut ckt_j, "J1", ["d", "g", "0"]).unwrap();
    let dc_j = ckt_j.operating_point(NewtonOptions::default()).unwrap();
    let vd_j = dc_j.voltage("d").unwrap().into_base();
    assert!(vd_j < 4.95 && vd_j > 0.0, "JFET drain voltage: {vd_j}");

    let hemt = Hemt::new(HemtSpec::preset(HemtTechnology::EnhancementPGaN)).unwrap();
    let hp = hemt.at(
        ElectricPotential::from_base(2.0),
        ElectricPotential::from_base(5.0),
    );
    let hg_p = hemt
        .at(
            ElectricPotential::from_base(2.0 + eps),
            ElectricPotential::from_base(5.0),
        )
        .drain_current
        .into_base();
    let hg_m = hemt
        .at(
            ElectricPotential::from_base(2.0 - eps),
            ElectricPotential::from_base(5.0),
        )
        .drain_current
        .into_base();
    let hd_p = hemt
        .at(
            ElectricPotential::from_base(2.0),
            ElectricPotential::from_base(5.0 + eps),
        )
        .drain_current
        .into_base();
    let hd_m = hemt
        .at(
            ElectricPotential::from_base(2.0),
            ElectricPotential::from_base(5.0 - eps),
        )
        .drain_current
        .into_base();
    assert!(((hg_p - hg_m) / (2.0 * eps) - hp.transconductance.into_base()).abs() < 1e-4);
    assert!(((hd_p - hd_m) / (2.0 * eps) - hp.output_conductance.into_base()).abs() < 1e-4);

    // Cascode GaN MNA DC solve
    let d_gan = Hemt::new(HemtSpec::preset(HemtTechnology::DepletionGaN)).unwrap();
    let si = EkvMosfet::new(
        &EkvSpec::for_architecture(MosfetArchitecture::Vdmos, Polarity::N),
        ThermodynamicTemperature::from_base(300.0),
    )
    .unwrap();
    let cascode = CascodeGan {
        gan_hemt: &d_gan,
        si_mosfet: &si,
    };
    let mut ckt =
        NonlinearCircuit::new(parse("VDD vdd 0 24\nVG gate 0 5\nRL vdd drain 100\n").unwrap());
    cascode
        .stamp(&mut ckt, "Q1", ["drain", "gate", "0"])
        .unwrap();
    let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
    let vd = dc.voltage("drain").unwrap().into_base();
    assert!(
        (0.0..23.5).contains(&vd),
        "cascode drain should pull down: {vd}"
    );
}

#[test]
fn igbt_fefet_tfet_tft_gfet_set_models() {
    for arch in [
        IgbtArchitecture::PunchThrough,
        IgbtArchitecture::NonPunchThrough,
        IgbtArchitecture::FieldStopTrench,
        IgbtArchitecture::ReverseConducting,
    ] {
        let igbt = Igbt::new(IgbtSpec::preset(arch)).unwrap();
        let i_on = igbt
            .collector_current(
                ElectricPotential::from_base(15.0),
                ElectricPotential::from_base(3.0),
            )
            .into_base();
        let i_off = igbt
            .collector_current(
                ElectricPotential::from_base(0.0),
                ElectricPotential::from_base(3.0),
            )
            .into_base();
        assert!(i_on > i_off * 100.0, "IGBT {arch:?}: on={i_on} off={i_off}");

        // IGBT DC MNA check
        let mut ckt =
            NonlinearCircuit::new(parse("VCC vcc 0 12\nVG g 0 12\nRC vcc c 2\n").unwrap());
        igbt.stamp(&mut ckt, "I1", ["c", "g", "0"]).unwrap();
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        let vc = dc.voltage("c").unwrap().into_base();
        assert!(vc < 11.5 && vc > 0.5, "IGBT {arch:?} vc={vc}");
    }

    // RC-IGBT conducts in reverse when Vce < -0.7 V.
    let rc_igbt = Igbt::new(IgbtSpec::preset(IgbtArchitecture::ReverseConducting)).unwrap();
    assert!(
        rc_igbt
            .collector_current(
                ElectricPotential::from_base(0.0),
                ElectricPotential::from_base(-2.0),
            )
            .into_base()
            < -1.0
    );

    let fefet = Fefet {
        alpha: -1e9,
        beta: 1e10,
        gamma: 0.0,
        thickness_m: 10e-9,
        c_ox_f_per_m2: 0.03,
        v_t0: 0.5,
    };
    let pr = fefet.remnant_polarization();
    assert!(pr > 0.0 && fefet.e_field(pr).abs() < 1e-3);
    assert!(fefet.memory_window().into_base() > 0.0);
    assert!(
        fefet.ncfet_body_factor().into_base() < 1.0,
        "NCFET sub-60mV body factor"
    );
    let vt_p = fefet.threshold_at_polarization(pr).into_base();
    let vt_m = fefet.threshold_at_polarization(-pr).into_base();
    assert!((vt_m - vt_p).abs() > 1.0);

    let tfet = Tfet {
        a_kane: 1e-4,
        b_kane: 0.6,
        v_off: ElectricPotential::from_base(0.1),
        v_dsat: ElectricPotential::from_base(0.15),
    };
    let ss = tfet.subthreshold_swing_v_per_dec(ElectricPotential::from_base(0.15));
    assert!(ss > 0.0 && ss < 0.06, "TFET sub-60mV/dec swing: {ss}");

    let tft = ThinFilmFet {
        k0: 1e-5,
        threshold: ElectricPotential::from_base(1.0),
        mobility_exponent: 0.5,
        alpha_per_v: 1.0,
    };
    let mut ckt_tft = NonlinearCircuit::new(parse("VDD vdd 0 5\nVG g 0 4\nRD vdd d 1k\n").unwrap());
    tft.stamp(&mut ckt_tft, "T1", ["d", "g", "0"]).unwrap();
    let dc_tft = ckt_tft.operating_point(NewtonOptions::default()).unwrap();
    let vd_tft = dc_tft.voltage("d").unwrap().into_base();
    assert!(vd_tft < 4.99 && vd_tft > 0.0);

    let gfet = GrapheneFet {
        v_dirac: ElectricPotential::from_base(0.2),
        g_min: ElectricConductance::from_base(1e-3),
        k_amb_s_per_v: 5e-3,
        v_round: 0.05,
    };
    let i_dirac = gfet
        .drain_current(
            ElectricPotential::from_base(0.2),
            ElectricPotential::from_base(0.1),
        )
        .into_base();
    let i_pos = gfet
        .drain_current(
            ElectricPotential::from_base(1.0),
            ElectricPotential::from_base(0.1),
        )
        .into_base();
    let i_neg = gfet
        .drain_current(
            ElectricPotential::from_base(-0.6),
            ElectricPotential::from_base(0.1),
        )
        .into_base();
    assert!(
        i_pos > i_dirac && i_neg > i_dirac,
        "ambipolar Dirac V-curve"
    );
    let mut ckt_g =
        NonlinearCircuit::new(parse("VDD vdd 0 1\nVG g 0 0.2\nRD vdd d 500\n").unwrap());
    gfet.stamp(&mut ckt_g, "G1", ["d", "g", "0"]).unwrap();
    let dc_g = ckt_g.operating_point(NewtonOptions::default()).unwrap();
    assert!(dc_g.voltage("d").unwrap().into_base() < 0.9);

    let set = SingleElectronTransistor {
        gate_capacitance: Capacitance::from_base(1e-18),
        total_capacitance: Capacitance::from_base(3e-18),
        tunnel_conductance: ElectricConductance::from_base(1e-5),
        temperature: ThermodynamicTemperature::from_base(4.2),
    };
    assert!(set.charging_energy_j() > 0.0);
    let g_peak = set
        .conductance(ElectricPotential::from_base(
            0.5 * 1.602_176_634e-19 / 1e-18,
        ))
        .into_base();
    let g_valley = set
        .conductance(ElectricPotential::from_base(0.0))
        .into_base();
    assert!(
        g_peak > g_valley * 10.0,
        "Coulomb blockade oscillation peak/valley"
    );
    let mut ckt_s =
        NonlinearCircuit::new(parse("VDD vdd 0 0.01\nVG g 0 0.08\nRD vdd d 100k\n").unwrap());
    set.stamp(&mut ckt_s, "S1", ["d", "g", "0"]).unwrap();
    let _dc_s = ckt_s.operating_point(NewtonOptions::default()).unwrap();
}

#[test]
fn bipolar_hybrid_darlington_sziklai_schottky_hbt_ujt() {
    let t = ThermodynamicTemperature::from_base(300.0);
    let qn = Bipolar::new(&hbt_spec(HbtTechnology::SiGe, Polarity::N), t).unwrap();
    let qp = Bipolar::new(&hbt_spec(HbtTechnology::SiGe, Polarity::P), t).unwrap();
    let _gaas = build_hbt(HbtTechnology::GaAs, Polarity::N, t).unwrap();
    let _inp = build_hbt(HbtTechnology::InP, Polarity::N, t).unwrap();
    let schottky = DiodeModel::new(
        JunctionDiode::new(
            ElectricCurrent::from_base(1e-8),
            Dimensionless::from_base(1.05),
            t,
        )
        .unwrap(),
    );

    for (label, mode) in [("darlington", 0), ("sziklai", 1), ("schottky", 2)] {
        let mut ckt =
            NonlinearCircuit::new(parse("VCC vcc 0 5\nRC vcc c 500\nIB 0 b 1e-5\n").unwrap());
        match mode {
            0 => DarlingtonPair {
                driver: &qn,
                output: &qn,
            }
            .stamp(&mut ckt, "Q", ["c", "b", "0"])
            .unwrap(),
            1 => SziklaiPair {
                driver: &qn,
                output: &qp,
            }
            .stamp(&mut ckt, "Q", ["c", "b", "0"])
            .unwrap(),
            _ => SchottkyBipolar {
                transistor: &qn,
                clamp_diode: &schottky,
            }
            .stamp(&mut ckt, "Q", ["c", "b", "0"])
            .unwrap(),
        }
        let dc = ckt.operating_point(NewtonOptions::default()).unwrap();
        let vc = dc.voltage("c").unwrap().into_base();
        assert!((0.0..4.95).contains(&vc), "{label} collector voltage: {vc}");
    }

    let av = AvalancheBipolar {
        bv_cbo: ElectricPotential::from_base(40.0),
        miller_exponent: 4.0,
    };
    assert!(
        av.multiplication_factor(ElectricPotential::from_base(35.0))
            .into_base()
            > 1.5
    );

    let ujt = Ujt {
        standoff_ratio: Dimensionless::from_base(0.65),
        r_bb: ElectricalImpedance::from_base(7000.0),
        diode_drop: ElectricPotential::from_base(0.6),
        r_on: ElectricalImpedance::from_base(20.0),
    };
    assert!(
        (ujt.peak_voltage(ElectricPotential::from_base(10.0))
            .into_base()
            - 7.1)
            .abs()
            < 1e-9
    );
    let mut ckt_u = NonlinearCircuit::new(parse("VBB b2 0 10\nVE e 0 4\nRE e e2 100\n").unwrap());
    ujt.stamp(&mut ckt_u, "U1", ["e2", "b2", "0"]).unwrap();
    let _dc_u = ckt_u.operating_point(NewtonOptions::default()).unwrap();
}

#[test]
fn regression_issue_297_hemt_validation_and_access_resistance() {
    let base = HemtSpec::preset(HemtTechnology::EnhancementPGaN);
    let mut bad_r = base;
    bad_r.r_on_parasitic = ElectricalImpedance::from_base(-0.1);
    assert!(Hemt::new(bad_r).is_none());
    let mut bad_c = base;
    bad_c.c_gs = Capacitance::from_base(f64::NAN);
    assert!(Hemt::new(bad_c).is_none());
    let mut bad_dyn = base;
    bad_dyn.dynamic_ron_factor = Dimensionless::from_base(f64::INFINITY);
    assert!(Hemt::new(bad_dyn).is_none());

    // Higher r_on_parasitic must strictly raise drain voltage under load.
    let h_lo = Hemt::new(HemtSpec {
        r_on_parasitic: ElectricalImpedance::from_base(0.02),
        ..base
    })
    .unwrap();
    let h_hi = Hemt::new(HemtSpec {
        r_on_parasitic: ElectricalImpedance::from_base(5.0),
        ..base
    })
    .unwrap();
    let mut ckt_lo = NonlinearCircuit::new(parse("VDD vdd 0 10\nVG g 0 4\nRL vdd d 2\n").unwrap());
    h_lo.stamp(&mut ckt_lo, "H1", ["d", "g", "0"]).unwrap();
    let vd_lo = ckt_lo
        .operating_point(NewtonOptions::default())
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base();

    let mut ckt_hi = NonlinearCircuit::new(parse("VDD vdd 0 10\nVG g 0 4\nRL vdd d 2\n").unwrap());
    h_hi.stamp(&mut ckt_hi, "H1", ["d", "g", "0"]).unwrap();
    let vd_hi = ckt_hi
        .operating_point(NewtonOptions::default())
        .unwrap()
        .voltage("d")
        .unwrap()
        .into_base();
    assert!(
        vd_hi > vd_lo + 1.0,
        "r_on_parasitic must drop voltage: lo={vd_lo} hi={vd_hi}"
    );
}
