//! Public qualification for Level 72 (#572). The numerical references use
//! fixed voltage sources, clamp invariance and a DC Stieltjes integral.
use electra_circuit::{
    ElectricConductance,
    nonlinear::NewtonOptions,
    parse_nonlinear,
    semiconductor::{
        BsimCmg, BsimCmgSpec, CompactModelPlugin, Polarity, ThermodynamicTemperature as Temperature,
    },
};
fn device(spec: &BsimCmgSpec) -> BsimCmg {
    BsimCmg::new(spec, Temperature::from_base(300.15)).unwrap()
}
#[test]
fn instance_scale_is_applied_once() {
    for (family, sign) in [
        ("nmos(level=72 js=0)", 1.),
        ("bsimcmg(js=0)", 1.),
        ("pmos(level=72 js=0)", -1.),
    ] {
        let id = |scale: &str| {
            let deck = parse_nonlinear(&format!(
                "VD d 0 {sign}\nVG g 0 {}\nM1 d g 0 0 fin {scale}\n.model fin {family}\n",
                0.9 * sign
            ))
            .unwrap();
            let network = deck.build().unwrap();
            let dc = network
                .operating_point(NewtonOptions {
                    leakage: ElectricConductance::from_base(0.),
                    ..NewtonOptions::default()
                })
                .unwrap();
            dc.devices()
                .find(|(name, _)| name.eq_ignore_ascii_case("M1"))
                .unwrap()
                .1[0]
                .into_base()
        };
        let single = id("M=1");
        assert!(single * sign > 0.);
        // Exact binary scalings commute with normal-range current evaluation.
        assert_eq!(id("M=4"), 4. * single);
        assert_eq!(id("M=2 AREA=0.25"), single * 0.5);
    }
}
#[test]
fn four_pin_off_is_independent_of_unrelated_model_names() {
    let voltage = |extra: &str| {
        let deck=parse_nonlinear(&format!("V1 vdd 0 1.2\nVG g 0 0.72\nR1 vdd d 1.5k\nM1 d g 0 0 cm OFF\n.model cm nmos(level=1)\n{extra}\n.end\n")).unwrap();
        deck.build()
            .unwrap()
            .operating_point(deck.options())
            .unwrap()
            .voltage("d")
            .unwrap()
            .into_base()
    };
    assert_eq!(voltage(""), voltage(".model off nmos(level=72)"));
}
#[test]
fn named_families_reject_contradictory_levels() {
    for f in ["bsimcmg(level=1)", "psp103(level=72)"] {
        assert!(
            parse_nonlinear(&format!(
                "V1 vdd 0 1.2\nVG g 0 0.72\nR1 vdd d 1.5k\nM1 d g 0 0 cm\n.model cm {f}\n"
            ))
            .is_err(),
            "{f}"
        );
    }
}

#[test]
fn clamped_extrinsic_currents_and_heat_have_zero_thermal_derivative() {
    let model = device(&BsimCmgSpec {
        external_terminals: 5,
        shmod: 1,
        rth0: 1000.,
        rd: 10.,
        rs: 20.,
        rg: 5.,
        ..BsimCmgSpec::default_for(Polarity::N)
    });
    let load = |rise| {
        model
            .load(&[1., 0.9, 0., 0., rise, 0.9, 0.8, 0.1, 0.])
            .unwrap()
    };
    assert_ne!(load(0.).jacobian[4], 0.);
    for rise in [-270., 800.] {
        let x = load(rise);
        assert_eq!(load(rise - 1.).currents, load(rise + 1.).currents);
        for row in x.jacobian.chunks_exact(9) {
            assert_eq!(row[4], 0.);
        }
    }
}

#[test]
fn invalid_bias_is_not_valid_silence() {
    let m = device(&BsimCmgSpec::default_for(Polarity::N));
    let t = Temperature::from_base(300.);
    assert!(m.try_noise_sources(&[1., 0.9, 0.], t).is_none());
    assert!(m.try_noise_sources(&[1., 0.9, 0., f64::NAN], t).is_none());
    assert!(
        m.try_noise_sources(&[1., 0.9, 0., 0.], Temperature::from_base(-1.))
            .is_none()
    );
    assert!(m.try_noise_sources(&[1., 0.9, 0., 0.], t).unwrap()[0].white_psd_a2_per_hz > 0.);
}

#[test]
fn ward_dutton_matches_the_dc_channel_coordinate() {
    // With a constant mobility and effectively infinite saturation velocity,
    // I(v)/I(D) is the fraction of channel length traversed at potential v.
    // Qg(v,v) decreases monotonically. Endpoint rectangles therefore enclose
    // both total and partitioned charge, without fitting a tolerance.
    let m = device(&BsimCmgSpec {
        eta0: 0.,
        ua: 0.,
        ud: 0.,
        pclm: 0.,
        vsat: 1e20,
        js: 0.,
        ..BsimCmgSpec::default_for(Polarity::N)
    });
    for (drain, gate) in [(0.6, 0.7), (0.025, 0.9), (0.1, 0.35)] {
        let current = |v| m.load(&[v, gate, 0., 0.]).unwrap().currents[0];
        let gate_charge = |v| m.stored(&[v, gate, v, 0.]).unwrap().charges[1];
        let full = current(drain);
        let mut bounds = [[0.; 2]; 3];
        let (mut x, mut q) = (0., gate_charge(0.));
        for i in 1..=4096 {
            let v = drain * (f64::from(i) / 4096.);
            let next = current(v) / full;
            let end = gate_charge(v);
            assert!(next >= x && end <= q);
            let midpoint = (next + x) * 0.5;
            for (range, weight) in bounds.iter_mut().zip([1., midpoint, 1. - midpoint]) {
                range[0] += (next - x) * weight * end;
                range[1] += (next - x) * weight * q;
            }
            (x, q) = (next, end);
        }
        let charge = m.stored(&[drain, gate, 0., 0.]).unwrap().charges;
        // Swapping the two endpoint potentials exchanges the channel partitions.
        let reverse = m.stored(&[0., gate, drain, 0.]).unwrap().charges;
        assert_eq!(reverse, [charge[2], charge[1], charge[0]]);
        let equal = m.stored(&[drain, gate, drain, 0.]).unwrap().charges;
        assert_eq!(equal[0], equal[2]);
        assert_eq!(equal[1], -2. * equal[0]);

        for (val, [lo, hi]) in [charge[1], -charge[0], -charge[2]].into_iter().zip(bounds) {
            assert!((lo..=hi).contains(&val), "{lo:e} <= {val:e} <= {hi:e}");
        }
    }
}
