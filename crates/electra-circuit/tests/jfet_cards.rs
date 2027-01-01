//! `J` cards with `NJF` and `PJF` models.
use electra_circuit::nonlinear::{NewtonOptions, SensitivityResult};
use electra_circuit::{looks_nonlinear, parse_nonlinear};
use std::f64::consts::TAU;

const CARD: &str = "VTO=-2.5 BETA=1.3m LAMBDA=0.02 IS=1e-14";

/// Currents out of the sources `VD` and `VG` with these voltages over the source of the part.
fn currents(part: &str, model: &str, more: &str, [vds, vgs]: [f64; 2]) -> [f64; 2] {
    let deck = format!(
        "* jfet\nVD d 0 {vds}\nVG g 0 {vgs}\nJ1 d g 0 {part}\n.model jm {model}\n{more}\n.end"
    );
    let deck = parse_nonlinear(&deck).unwrap_or_else(|error| panic!("{deck}: {error}"));
    let point = deck.operating_point(NewtonOptions::default()).unwrap();
    ["VD", "VG"].map(|source| {
        let mut found = point.amperes.iter();
        let found = found.find(|(name, _)| name.eq_ignore_ascii_case(source));
        -found.unwrap().1.into_base()
    })
}

/// The channel current of Shichman and Hodges.
fn channel(vds: f64, vgs: f64) -> f64 {
    let (beta, lambda, vto) = (1.3e-3, 0.02, -2.5);
    if vds < 0. {
        return -channel(-vds, vgs - vds);
    }
    let over = (vgs - vto).max(0.);
    let linear = if over > vds {
        vds * (2. * over - vds)
    } else {
        over * over
    };
    beta * linear * (1. + lambda * vds)
}

#[test]
fn both_polarities_have_the_currents_of_spice() {
    for bias in [
        [10., 0.],
        [10., -1.],
        [0.7, -0.5],
        [5., -3.],
        [-0.8, -1.5],
        [3., 0.3],
    ] {
        let found = currents("jm", &format!("NJF({CARD})"), "", bias);
        let mirror = currents("jm", &format!("PJF({CARD})"), "", bias.map(|volts| -volts));
        let want = channel(bias[0], bias[1]);
        assert!((found[0] - want).abs() < 1e-9, "{bias:?}: {found:?} {want}");
        assert!(
            (found[0] + mirror[0]).abs() < 1e-12,
            "{bias:?}: {found:?} {mirror:?}"
        );
        assert!(
            (found[1] + mirror[1]).abs() < 1e-12,
            "{bias:?}: {found:?} {mirror:?}"
        );
    }
}

#[test]
fn the_gate_conducts_in_forward_direction() {
    let [_, gate] = currents("jm", &format!("NJF({CARD})"), "", [0., 0.65]);
    let thermal = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let want = 2. * 1e-14 * (0.65_f64 / thermal).exp();
    assert!((gate / want - 1.).abs() < 1e-3, "{gate} {want}");
}

#[test]
fn the_saturation_current_follows_the_temperature() {
    let model = "NJF(IS=1e-10 N=1.3 XTI=3 EG=0.9 TNOM=50)";
    let [_, gate] = currents("jm", model, ".temp 100", [0., 0.4]);
    let (kelvin, nominal) = (373.15_f64, 323.15);
    let thermal = 1.3 * 1.380649e-23 * kelvin / 1.602176634e-19;
    let ratio = kelvin / nominal;
    let saturation = 1e-10 * ratio.powi(3) * ((ratio - 1.) * 0.9 / thermal).exp();
    let want = 2. * saturation * ((0.4 / thermal).exp() - 1.);
    assert!((gate / want - 1.).abs() < 1e-6, "{gate} {want}");
}

#[test]
fn size_leads_and_temperature_act() {
    let plain = channel(10., -1.);
    for (part, model, more, want) in [
        ("jm 3", CARD.to_owned(), "", 3. * plain),
        ("jm area=1.5 M=2", CARD.to_owned(), "", 3. * plain),
        (
            "jm",
            format!("{CARD} BETATCE=-0.5"),
            ".temp 77",
            plain * 1.01_f64.powf(-25.),
        ),
        (
            "jm",
            format!("{CARD} BEX=-1.5"),
            ".temp 77",
            plain * (350.15_f64 / 300.15).powf(-1.5),
        ),
        ("jm temp=77", format!("{CARD} VTOTC=10m"), "", plain / 2.25),
        ("jm", format!("{CARD} TCV=-10m"), ".temp 77", plain / 2.25),
        // VTOTC stands before TCV, and BETATCE before BEX.
        (
            "jm",
            format!("{CARD} TCV=5m VTOTC=10m"),
            ".temp 77",
            plain / 2.25,
        ),
        (
            "jm",
            format!("{CARD} BEX=2 BETATCE=-0.5"),
            ".temp 77",
            plain * 1.01_f64.powf(-25.),
        ),
    ] {
        let model = format!("NJF({model})");
        let [found, _] = currents(part, &model, more, [10., -1.]);
        // The junctions add their leakage.
        assert!(
            (found / want - 1.).abs() < 1e-6,
            "{part} {model}: {found} {want}"
        );
    }
    // With RS the source follows the current, and RD takes its part of the drain voltage.
    let [found, _] = currents("jm 2", &format!("NJF({CARD} RD=200 RS=300)"), "", [10., 0.]);
    let want = 2. * channel(10. - found * 250., -found * 150.);
    assert!((found / want - 1.).abs() < 1e-6, "{found} {want}");
}

#[test]
fn the_gate_has_the_charge_of_its_junctions() {
    // The drain is at the source, and the gate behind 10 kΩ.
    let deck = parse_nonlinear(
        "* charge\nVG x 0 DC -3 AC 1\nRG x g 10k\nVS s 0 0\nJ1 s g s jm 2\n\
         .model jm NJF(CGS=3p CGD=1p PB=0.8)\n.ac lin 1 1meg 1meg\n.end",
    )
    .unwrap();
    let point = &deck.ac_sweep(NewtonOptions::default()).unwrap()[0];
    let mut volts = point.volts.iter();
    let (_, volts) = volts.find(|(name, _)| &**name == "g").unwrap();
    let volts = volts.into_base();
    // V = 1 / (1 + iωRC)
    let found = -volts.im / volts.re / (TAU * 1e6 * 1e4);
    let want = 8e-12 / (1. + 3. / 0.8_f64).sqrt();
    assert!((found / want - 1.).abs() < 1e-6, "{found} {want}");
}

#[test]
fn a_card_of_a_vendor_is_read() {
    let card = "Beta=1.304m Betatce=-.5 Rd=1 Rs=1 Lambda=2.25m Vto=-3 Vtotc=-2.5m Is=33.57f \
                Isr=0 N=1 Nr=2 Xti=3 Alpha=0 Vk=243.6 Cgd=1.6p M=.3622 Pb=1 Fc=.5 Cgs=2.414p \
                Kf=9.882E-18 Af=1";
    let [found, _] = currents("jm", &format!("NJF({card})"), "", [15., 0.]);
    assert!((11e-3..13e-3).contains(&found), "{found}");
}

#[test]
fn the_sensitivity_belongs_to_beta() {
    for (model, sign) in [("NJF", 1.), ("PJF", -1.)] {
        let text = |beta: f64| {
            format!(
                "* slope\nVD x 0 {}\nRD x d 1k\nVG g 0 {}\nJ1 d g 0 jm\n\
                 .model jm {model}(VTO=-2.5 BETA={beta:e})\n.sens V(d)\n.end",
                10. * sign,
                -sign
            )
        };
        let volts = |beta: f64| {
            let point = parse_nonlinear(&text(beta)).unwrap();
            let point = point.operating_point(NewtonOptions::default()).unwrap();
            let found = point.volts.iter().find(|(name, _)| &**name == "d");
            found.unwrap().1.into_base()
        };
        let slope = (volts(1.301e-3) - volts(1.299e-3)) / 2e-6;
        let run = parse_nonlinear(&text(1.3e-3)).unwrap();
        let SensitivityResult::Dc(run) = run.run_sens(NewtonOptions::default()).unwrap() else {
            panic!("no direct currents");
        };
        let found = run
            .entries
            .iter()
            .find(|entry| entry.parameter == "BETA")
            .unwrap();
        assert!(
            (found.sensitivity / slope - 1.).abs() < 1e-5,
            "{found:?} {slope}"
        );
    }
}

#[test]
fn wrong_cards_are_refused() {
    for (card, model) in [
        ("J1 d g jm", "NJF"),
        ("J1 d g 0 jm", "NMOS"),
        ("M1 d g 0 0 jm", "NJF"),
        ("J1 d g 0 jm", "NJF(B=0.6)"),
        ("J1 d g 0 jm", "NJF(WHAT=1)"),
        ("J1 d g 0 jm", "NJF(LEVEL=2)"),
        ("J1 d g 0 jm", "NJF(RD=-1)"),
        ("J1 d g 0 jm", "NJF(ISR=1p)"),
        ("J1 d g 0 jm", "NJF(NLEV=3)"),
        ("J1 d g 0 jm", "NMF"),
    ] {
        let deck = format!("* wrong\nVD d 0 1\nVG g 0 0\n{card}\n.model jm {model}\n.end");
        assert!(parse_nonlinear(&deck).is_err(), "{card} {model}");
    }
    assert!(looks_nonlinear(
        "* kind\nV1 d 0 1\nJ1 d 0 0 jm\n.model jm NJF\n.end"
    ));
}
