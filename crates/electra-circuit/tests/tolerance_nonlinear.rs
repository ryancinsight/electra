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
fn non_monotone_nonlinear_study_corners_capture_true_range_vs_greedy_extremes() {
    // Bridged T-network feeding a diode clamp:
    // V(in) -> R1(x) -> mid -> R2(x) -> 0 AND Vin -> R3 -> out -> R4(x) -> mid -> Diode -> 0.
    // Specifically, build a non-monotone function of shared tolerance `x`:
    // Node `a`: Vin * (R_x / (R_x + 1k)) (rises with R_x),
    // Node `b`: Vin * (1k / (R_x + 1k))? No: `V(diff) = V(a) - V(b)` where `a` is clamped by diode D1
    // and `b` is a resistor divider controlled by `R_x`, or E1 - E2!
    // Cascade with two complementary dividers summed by E:
    // Left divider: R_a (top = 1k, bottom = R_var = 1k) -> V_L = 5 * R_var / (1k + R_var)
    // Right divider feeding an asymmetric diode load: R_b (top = R_var = 1k, bottom = 1k) -> V_R
    // Wait: V(diff) = V_L - V_R is monotone, whereas `I(R_cross)`?
    // Non-monotone in a SINGLE parameter `p`:
    // V_x(p) = 10 * R_p / (1k + R_p), and V_y = 10 * 1k / (1k + R_p) ->
    // Pass `V_x` through a nonlinear transconductance stage or voltage-controlled source?
    // Even simpler physical circuit without E/G magic:
    // A resistor bridge `[Vin -- R_a -- left -- R_b -- 0]` and `[Vin -- R_c -- right -- R_d -- 0]`
    // with `R_a` and `R_d` varied TOGETHER by `x` (`R_a = R0(1+x), R_d = R0(1+x)`),
    // so `V(left)` falls and `V(right)` rises with `x`, AND feed BOTH into a diode OR-bridge (`D1: left -> out`, `D2: right -> out`, `R_load: out -> 0`)!!
    // Look at `V(out) = max(V(left), V(right)) - V_f`:
    // At nominal `x = 0` (`R_a = R_d = 1k`): `V(left) = V(right)` (symmetric!) -> MINIMUM of `V(out)` is at the INTERIOR `x = 0`, whereas BOTH corners `x = -0.3` and `x = +0.3` have HIGHER `V(out)`!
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

    // At nominal symmetric x=0, V(out) reaches its minimum strictly below BOTH corners
    // (`nom_v < c_low <= c_high`).
    assert!(
        nom_v + volt(0.01) < c_low,
        "expected interior minimum below corners: nom={nom_v:?}, corners=[{c_low:?}, {c_high:?}]"
    );
    // `extremes` starts its search from nominal `x=0` (round 0) and retains the smallest seen value,
    // which here is the interior minimum `nom_v < c_low`, while `ext_high` reaches `c_high`.
    assert!((ext_low.value - nom_v).abs() < volt(1e-9));
    assert_eq!(ext_low.upper, None);
    assert!((ext_high.value - c_high).abs() < volt(1e-9));
    assert!(ext_high.upper.is_some());
}

#[test]
fn continuation_reordering_in_varied_keeps_subsequent_variations_order_independent() {
    // High-gain differential pair / diode-clamped amplifier whose large source swings trigger
    // `settle()` / `rise()` continuation and sparse pivot reordering during `Varied::solve`.
    let diode = DiodeModel::new(
        JunctionDiode::new(amp(1e-14), Dimensionless::from_base(1.0), room()).unwrap(),
    )
    .with_series(ohm(0.5))
    .unwrap();
    let bjt_spec = BipolarSpec {
        saturation: amp(1e-15),
        gain: [Dimensionless::from_base(150.), Dimensionless::from_base(2.)],
        base_resistance: [ohm(50.), ohm(10.)],
        early: [volt(60.), volt(f64::INFINITY)],
        ..Default::default()
    };
    let bjt = Bipolar::new(&bjt_spec, room()).unwrap();

    let deck = "\
VCC vcc 0 15
Vin1 b1 0 3.0
Vin2 b2 0 3.0
RC1 vcc c1 4.7k
RC2 vcc c2 4.7k
Iee tail 0 2m";
    let mut net = NonlinearCircuit::new(parse(deck).unwrap());
    net.bipolar("Q1", ["c1", "b1", "tail"], &bjt).unwrap();
    net.bipolar("Q2", ["c2", "b2", "tail"], &bjt).unwrap();
    net.diode("Dclamp", ["c1", "c2"], &diode).unwrap();

    let mut study = Study::new(&net, NewtonOptions::default());
    study
        .vary_voltage("Vin1", volt(2.5), Spread::Uniform)
        .unwrap()
        .vary_voltage("Vin2", volt(2.5), Spread::Uniform)
        .unwrap()
        .vary(
            &["RC1", "RC2"],
            Dimensionless::from_base(0.2),
            Spread::Uniform,
        )
        .unwrap();
    let c1 = study.voltage("c1").unwrap();
    let c2 = study.voltage("c2").unwrap();

    // Forward corners pass vs reversed-order study must match to machine/newton tolerance,
    // proving `reordered` reset restores exact nominal pivot order between variations.
    let corners_a = study.corners().unwrap();

    let mut study_rev = Study::new(&net, NewtonOptions::default());
    study_rev
        .vary(
            &["RC1", "RC2"],
            Dimensionless::from_base(0.2),
            Spread::Uniform,
        )
        .unwrap()
        .vary_voltage("Vin2", volt(2.5), Spread::Uniform)
        .unwrap()
        .vary_voltage("Vin1", volt(2.5), Spread::Uniform)
        .unwrap();
    let c1_rev = study_rev.voltage("c1").unwrap();
    let c2_rev = study_rev.voltage("c2").unwrap();
    let corners_b = study_rev.corners().unwrap();

    let [a_low, a_high] = corners_a.range(c1);
    let [b_low, b_high] = corners_b.range(c1_rev);
    assert!(
        (a_low - b_low).abs() < volt(1e-9),
        "a_low={a_low:?} b_low={b_low:?}"
    );
    assert!(
        (a_high - b_high).abs() < volt(1e-9),
        "a_high={a_high:?} b_high={b_high:?}"
    );

    let [a2_low, a2_high] = corners_a.range(c2);
    let [b2_low, b2_high] = corners_b.range(c2_rev);
    assert!((a2_low - b2_low).abs() < volt(1e-9));
    assert!((a2_high - b2_high).abs() < volt(1e-9));

    // Also verify sensitivity right after study construction succeeds cleanly.
    let slopes = study.sensitivity(c1).unwrap();
    assert!(!slopes.is_empty());
}
