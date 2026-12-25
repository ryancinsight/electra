//! Tolerance and sensitivity edge cases across semiconductor models, non-monotone
//! tolerance boxes, continuation reordering, and fixed reactive elements.
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, DiodeModel, JunctionDiode, Mosfet, MosfetSpec, Polarity,
    PowerMosfet, PowerMosfetSpec, ThermodynamicTemperature,
};
use electra_circuit::tolerance::{Spread, Study, StudyError};
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance, parse,
};

fn volt(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn amp(v: f64) -> ElectricCurrent {
    ElectricCurrent::from_base(v)
}
fn ohm(v: f64) -> ElectricalImpedance {
    ElectricalImpedance::from_base(v)
}
fn room() -> ThermodynamicTemperature {
    ThermodynamicTemperature::from_base(300.15)
}

#[test]
fn sensitivities_match_central_finite_differences_for_all_device_families() {
    // 1. Combined circuit with Diode(RS>0), Bipolar(NPN), PowerMosfet, Mosfet, and fixed C/L.
    let diode = DiodeModel::new(
        JunctionDiode::new(amp(1e-11), Dimensionless::from_base(1.4), room()).unwrap(),
    )
    .with_series(ohm(5.))
    .unwrap();
    let bjt_spec = BipolarSpec {
        saturation: amp(1e-14),
        base_resistance: [ohm(80.), ohm(15.)],
        early: [volt(80.), volt(f64::INFINITY)],
        ..Default::default()
    };
    let bjt = Bipolar::new(&bjt_spec, room()).unwrap();
    let mos_spec = MosfetSpec {
        polarity: Polarity::N,
        threshold: volt(0.8),
        gain: ChannelGain::from_base(2e-3),
        modulation: Dimensionless::from_base(0.02) / volt(1.),
        ..Default::default()
    };
    let mos = Mosfet::new(&mos_spec, room()).unwrap();
    let pm_spec = PowerMosfetSpec {
        polarity: Polarity::N,
        threshold: volt(1.5),
        gain: ChannelGain::from_base(0.5),
        drain_resistance: ohm(0.2),
        source_resistance: ohm(0.1),
        ..Default::default()
    };
    let pm_body = DiodeModel::new(
        JunctionDiode::new(amp(1e-11), Dimensionless::from_base(1.1), room()).unwrap(),
    );
    let pm = PowerMosfet::new(&pm_spec, pm_body, room()).unwrap();

    let build = |vals: [f64; 9]| {
        let [
            vcc,
            r_top,
            r_bot,
            r_col,
            r_em,
            r_gate,
            r_drain,
            r_load,
            i_bias,
        ] = vals;
        let deck = format!(
            "\
VCC supply 0 {vcc}
Rtop supply b_bjt {r_top}
Rbot b_bjt 0 {r_bot}
Rcol supply c_bjt {r_col}
Rem e_bjt e_l {r_em}
Lem e_l 0 10u
Cdec c_bjt 0 1u
Rg supply g_pm {r_gate}
Rd supply d_pm {r_drain}
Rload c_bjt out_m {r_load}
Ib 0 m_bias {i_bias}
Rm_g supply m_g 100k
Rm_g2 m_g 0 50k
Rm_d supply m_d 2k
Ebuf out_e 0 d_pm 0 0.5
Rebuf out_e 0 1k"
        );
        let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
        net.diode("D1", ["m_bias", "0"], &diode).unwrap();
        net.bipolar("Q1", ["c_bjt", "b_bjt", "e_bjt"], &bjt)
            .unwrap();
        net.power_mosfet("MP1", ["d_pm", "g_pm", "0"], &pm).unwrap();
        net.mosfet("M1", ["m_d", "m_g", "0", "0"], &mos).unwrap();
        net
    };

    let nom = [12., 47e3, 12e3, 2.2e3, 390., 10e3, 100., 5e3, 1e-3];
    let net = build(nom);
    let mut study = Study::new(&net, NewtonOptions::default());
    let out_m = study.voltage("out_m").unwrap();
    let out_e = study.voltage("out_e").unwrap();
    let i_vcc = study.current("VCC").unwrap();

    let s_out_m = study.sensitivity(out_m).unwrap();
    let s_out_e = study.sensitivity(out_e).unwrap();
    let s_ivcc = study.sensitivity(i_vcc).unwrap();

    let names = [
        "VCC", "Rtop", "Rbot", "Rcol", "Rem", "Rg", "Rd", "Rload", "Ib",
    ];
    let eps = 1e-6;
    for (idx, name) in names.into_iter().enumerate() {
        let mut up = nom;
        let mut dn = nom;
        up[idx] *= 1. + eps;
        dn[idx] *= 1. - eps;
        let net_up = build(up);
        let net_dn = build(dn);
        let p_up = net_up.operating_point(NewtonOptions::default()).unwrap();
        let p_dn = net_dn.operating_point(NewtonOptions::default()).unwrap();

        let fd_m = (p_up.voltage("out_m").unwrap().into_base()
            - p_dn.voltage("out_m").unwrap().into_base())
            / (2. * eps);
        let got_m = s_out_m
            .iter()
            .find(|s| s.part.eq_ignore_ascii_case(name))
            .unwrap()
            .change
            .into_base();
        assert!(
            (got_m - fd_m).abs() <= 1e-6 * fd_m.abs().max(1e-9),
            "out_m wrt {name}: got={got_m:e} fd={fd_m:e}"
        );

        let fd_e = (p_up.voltage("out_e").unwrap().into_base()
            - p_dn.voltage("out_e").unwrap().into_base())
            / (2. * eps);
        let got_e = s_out_e
            .iter()
            .find(|s| s.part.eq_ignore_ascii_case(name))
            .unwrap()
            .change
            .into_base();
        assert!(
            (got_e - fd_e).abs() <= 1e-6 * fd_e.abs().max(1e-9),
            "out_e wrt {name}: got={got_e:e} fd={fd_e:e}"
        );

        let i_of = |pt: &electra_circuit::nonlinear::NonlinearPoint| {
            pt.linear
                .probes
                .amperes
                .iter()
                .find(|(n, _)| *n == "VCC")
                .unwrap()
                .1
                .into_base()
        };
        let fd_i = (i_of(&p_up) - i_of(&p_dn)) / (2. * eps);
        let got_i = s_ivcc
            .iter()
            .find(|s| s.part.eq_ignore_ascii_case(name))
            .unwrap()
            .change
            .into_base();
        assert!(
            (got_i - fd_i).abs() <= 1e-6 * fd_i.abs().max(1e-12),
            "I(VCC) wrt {name}: got={got_i:e} fd={fd_i:e}"
        );
    }

    // Fixed C and L work in Varied/corners alongside varied R/V, while varying C or L is refused.
    study
        .vary(
            &["Rtop", "Rbot"],
            Dimensionless::from_base(0.05),
            Spread::Uniform,
        )
        .unwrap();
    let corners = study.corners().unwrap();
    assert_eq!(corners.values(out_m).len(), 2);
    assert!(matches!(
        study.vary(&["Cdec"], Dimensionless::from_base(0.1), Spread::Uniform),
        Err(StudyError::Tolerance(_))
    ));
    assert!(matches!(
        study.vary(&["Lem"], Dimensionless::from_base(0.1), Spread::Uniform),
        Err(StudyError::Tolerance(_))
    ));
}

#[test]
fn the_least_value_can_lie_between_the_corners() {
    // Two dividers whose voltages rise and fall with the common tolerance feed one load
    // through a diode each. The load follows the higher divider, so its voltage is least
    // where both are equal, at the nominal values.
    let diode = DiodeModel::new(
        JunctionDiode::new(amp(1e-12), Dimensionless::from_base(1.2), room()).unwrap(),
    )
    .with_series(ohm(1.))
    .unwrap();
    let deck = "\
Vin in 0 10
Ra in left 1k
Rb left 0 1k
Rc in right 1k
Rd right 0 1k
Rload out 0 2k";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.diode("D1", ["left", "out"], &diode).unwrap();
    net.diode("D2", ["right", "out"], &diode).unwrap();

    let mut study = Study::new(&net, NewtonOptions::default());
    study
        .vary(
            &["Ra", "Rd"],
            Dimensionless::from_base(0.3),
            Spread::Uniform,
        )
        .unwrap();
    let out = study.voltage("out").unwrap();

    let nom_v = net
        .operating_point(NewtonOptions::default())
        .unwrap()
        .voltage("out")
        .unwrap();
    let corners = study.corners().unwrap();
    let [c_low, c_high] = corners.range(out);
    let [ext_low, ext_high] = study.extremes(out).unwrap();

    assert!(
        nom_v + volt(0.01) < c_low,
        "expected interior minimum below corners: nom={nom_v:?}, corners=[{c_low:?}, {c_high:?}]"
    );
    // `extremes` begins at the nominal values and keeps the least value that it saw.
    assert!((ext_low.value - nom_v).abs() < volt(1e-9));
    assert_eq!(ext_low.upper, None);
    assert!((ext_high.value - c_high).abs() < volt(1e-9));
    assert!(ext_high.upper.is_some());
}
