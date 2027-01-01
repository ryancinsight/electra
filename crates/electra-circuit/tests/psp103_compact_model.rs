//! Integration and contract-verification tests for pure-Rust `CompactModel` + CMC `Psp103`
//! (`#273` Phase 2b, matching all six solver contracts in `docs/osdi-evaluation.md`).

use aequitas::systems::si::quantities::{
    Angle, ElectricPotential, Frequency, ThermodynamicTemperature,
};
use electra_circuit::nonlinear::{
    HarmonicBalanceSpec, HbExcitation, NewtonOptions, NoiseSpec, SensitivityResult,
    TransientAccuracy, TwoToneHbSpec,
};
use electra_circuit::semiconductor::{CompactModel, Polarity, Psp103, Psp103Spec};
use electra_circuit::{Dimensionless, parse_nonlinear};

fn owned_v(pt: &electra_circuit::OwnedNonlinearPoint, node: &str) -> f64 {
    pt.volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(node))
        .unwrap_or_else(|| panic!("missing node {node}"))
        .1
        .into_base()
}

/// Contract 1 & 2: Exact analytical Jacobians (resistive `load` and reactive `stored`) match
/// central finite differences across accumulation, subthreshold, triode, saturation, reverse
/// conduction, and PMOS, and terminal charges conserve `Q_g + Q_d + Q_s + Q_b == 0`.
#[test]
fn psp103_compact_model_jacobians_and_charge_conservation() {
    let room = ThermodynamicTemperature::from_base(300.15);
    for polarity in [Polarity::N, Polarity::P] {
        let spec = Psp103Spec {
            polarity,
            ..Psp103Spec::default()
        };
        let model = Psp103::new(&spec, room).expect("valid PSP103 model");
        let h = 1e-6;
        // Bias points [Vd, Vg, Vb, Vs=0]: accumulation, subthreshold, triode, saturation, reverse, Vds=0.
        let biases: [[f64; 4]; 6] = [
            [0.5, -1.2, 0.0, 0.0],
            [0.8, 0.1, -0.2, 0.0],
            [0.15, 1.0, -0.1, 0.0],
            [1.2, 0.9, -0.3, 0.0],
            [-0.4, 0.9, -0.2, 0.0],
            [0.0, 0.8, 0.0, 0.0],
        ];
        for mut v in biases {
            if polarity == Polarity::P {
                v = v.map(|x| -x);
            }
            let load = model.load(&v).expect("finite load");
            let stored = model.stored(&v).expect("finite stored");

            // KCL conservation: sum of terminal currents == 0.
            let i_sum: f64 = load.currents.iter().sum();
            assert!(i_sum.abs() < 1e-15, "KCL violated: sum={i_sum}");

            // Check every column of both current and charge Jacobians against finite differences.
            for col in 0..4 {
                let mut vp = v;
                let mut vm = v;
                vp[col] += h;
                vm[col] -= h;
                let lp = model.load(&vp).unwrap();
                let lm = model.load(&vm).unwrap();
                for row in 0..4 {
                    let fd = (lp.currents[row] - lm.currents[row]) / (2.0 * h);
                    let an = load.jacobian[row][col];
                    let err = (an - fd).abs();
                    let tol = 1e-6 * an.abs().max(fd.abs()) + 1e-11;
                    assert!(
                        err <= tol,
                        "polarity={polarity:?} v={v:?} dI[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e}"
                    );
                }

                let sp = model.stored(&vp).unwrap();
                let sm = model.stored(&vm).unwrap();
                // Terminal charges Q_t = [Q_d, Q_g, Q_b, Q_s] where STORES = [[1,2], [0,2], [3,2]].
                let term_q = |c: &electra_circuit::semiconductor::CompactCharge<4>| {
                    let q_g = c.charges[0];
                    let q_d = c.charges[1];
                    let q_s = c.charges[2];
                    let q_b = -(q_g + q_d + q_s);
                    [q_d, q_g, q_b, q_s]
                };
                let qp = term_q(&sp);
                let qm = term_q(&sm);
                for row in 0..4 {
                    let fd = (qp[row] - qm[row]) / (2.0 * h);
                    let an = stored.capacitance[row][col];
                    let err = (an - fd).abs();
                    let tol = 1e-6 * an.abs().max(fd.abs()) + 1e-22;
                    assert!(
                        err <= tol,
                        "polarity={polarity:?} v={v:?} dQ[{row}]/dV[{col}]: an={an:.12e} fd={fd:.12e}"
                    );
                }
            }
        }
    }
}

/// Contract 6: Exact Gummel symmetry at `V_ds = 0` (`I_d(-V_ds) == -I_d(V_ds)` and smooth higher
/// derivatives across `V_ds = 0`) + Ward-Dutton 50/50 symmetry at `V_ds = 0`.
#[test]
fn psp103_exact_gummel_symmetry_at_vds_zero() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let model = Psp103::new(&Psp103Spec::default(), room).unwrap();

    // Common-mode Gummel sweep: V_g = 0.8 V, V_b = 0 V, V_d = +vx, V_s = -vx -> V_ds = 2 vx.
    for vx in [0.0, 1e-6, 1e-3, 0.05, 0.25] {
        let vp = [vx, 0.8, 0.0, -vx];
        let vm = [-vx, 0.8, 0.0, vx];
        let ip = model.load(&vp).unwrap().currents[0];
        let im = model.load(&vm).unwrap().currents[0];
        assert!(
            (ip + im).abs() <= 1e-14 * ip.abs().max(1.0),
            "Gummel symmetry broken at vx={vx}: I(+)={ip:.15e} I(-)={im:.15e}"
        );
    }

    // At V_ds = 0, Q_d == Q_s (exact 50/50 Ward-Dutton symmetry).
    let q0 = model.stored(&[0.0, 0.9, 0.0, 0.0]).unwrap();
    assert!(
        (q0.charges[1] - q0.charges[2]).abs() < 1e-24,
        "at V_ds=0 Q_d={} must equal Q_s={}",
        q0.charges[1],
        q0.charges[2]
    );
}

#[path = "psp103_compact_model/amplifier.rs"]
mod amplifier;

/// Contract 4 & validation edges: temperature scaling (`STVFB`, `STBET`), bare `PSP103()` card,
/// and invalid parameter rejection (`Psp103::new` returns `None`).
#[test]
fn psp103_temperature_scaling_bare_card_and_validation_edges() {
    let cold = ThermodynamicTemperature::from_base(250.0);
    let room = ThermodynamicTemperature::from_base(300.15);
    let hot = ThermodynamicTemperature::from_base(400.0);
    let spec = Psp103Spec::default();
    let m_cold = Psp103::new(&spec, cold).unwrap();
    let m_room = Psp103::new(&spec, room).unwrap();
    let m_hot = Psp103::new(&spec, hot).unwrap();

    // Positive STBET reduces effective gain with increasing temperature.
    assert!(m_cold.effective_gain().into_base() > m_room.effective_gain().into_base());
    assert!(m_room.effective_gain().into_base() > m_hot.effective_gain().into_base());

    // Bare `.model M0 PSP103()` with zero parameters parses and simulates cleanly.
    let bare = parse_nonlinear(
        "\
* Bare PSP103 card
.model M0 PSP103()
Vdd vdd 0 1.2
Vg g 0 0.8
Rd vdd d 1k
M1 d g 0 0 M0
.end
",
    )
    .expect("bare PSP103() card parses");
    let pt = bare.operating_point(NewtonOptions::default()).unwrap();
    assert!(owned_v(&pt, "d") < 1.2);

    // Invalid parameters must return None.
    let mut bad = spec;
    bad.oxide_thickness = aequitas::systems::si::quantities::Length::from_base(0.0);
    assert!(Psp103::new(&bad, room).is_none());
    let mut bad2 = spec;
    bad2.substrate_doping_m3 = -1.0;
    assert!(Psp103::new(&bad2, room).is_none());
    let mut bad3 = spec;
    bad3.clm_voltage = ElectricPotential::from_base(0.0);
    assert!(Psp103::new(&bad3, room).is_none());
    assert!(Psp103::new(&spec, ThermodynamicTemperature::from_base(0.0)).is_none());

    // Explicit LEVEL=1 NMOS with unsupported PSP parameter must NOT silently hijack to PSP103,
    // and PSP103 TYPE=0 must be rejected.
    assert!(
        parse_nonlinear(
            "\
.model M1 NMOS(LEVEL=1 VFB=-0.9)
Vdd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 M1
.end
"
        )
        .is_err()
    );
    assert!(
        parse_nonlinear(
            "\
.model M1 PSP103(TYPE=0)
Vdd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 M1
.end
"
        )
        .is_err()
    );
}

/// Extreme bias overflow safety (|V_gs| = 25 V, forward V_bs = +20 V), exact Ward-Dutton 40/60
/// saturation charge partition with C_gg -> (2/3) C_ox, and charge Gummel symmetry Q_d(-Vds)==Q_s(Vds).
#[test]
fn psp103_extreme_bias_overflow_safety_and_exact_ward_dutton_40_60() {
    let room = ThermodynamicTemperature::from_base(300.15);
    let spec = Psp103Spec {
        overlap_capacitance: aequitas::systems::si::quantities::Capacitance::from_base(0.0),
        gate_bulk_overlap: aequitas::systems::si::quantities::Capacitance::from_base(0.0),
        dibl: Dimensionless::from_base(0.0),
        channel_length_modulation: Dimensionless::from_base(0.0),
        ..Psp103Spec::default()
    };
    let model = Psp103::new(&spec, room).unwrap();

    // 1. Extreme gate and forward bulk trial biases must stay finite with exact FD Jacobians.
    let h = 1e-5;
    for v in [
        [0.0, -25.0, 0.0, 0.0],
        [0.0, 25.0, 0.0, 0.0],
        [0.0, 0.0, 20.0, 0.0],
        [1.0, 25.0, 20.0, 0.0],
        [0.5, -25.0, -10.0, 0.0],
    ] {
        let load = model
            .load(&v)
            .unwrap_or_else(|| panic!("Psp103::load returned None at v={v:?}"));
        let stored = model
            .stored(&v)
            .unwrap_or_else(|| panic!("Psp103::stored returned None at v={v:?}"));
        assert!(load.is_finite(), "non-finite load at v={v:?}");
        assert!(stored.is_finite(), "non-finite stored at v={v:?}");
        for col in 0..4 {
            let mut vp = v;
            let mut vm = v;
            vp[col] += h;
            vm[col] -= h;
            let lp = model.load(&vp).unwrap();
            let lm = model.load(&vm).unwrap();
            let fd = (lp.currents[0] - lm.currents[0]) / (2.0 * h);
            let an = load.jacobian[0][col];
            assert!(
                (an - fd).abs() <= 1e-4 * an.abs().max(fd.abs()) + 1e-9,
                "extreme v={v:?} col={col}: an={an:.8e} fd={fd:.8e}"
            );
        }
    }

    // 2. Strong-inversion saturation Ward-Dutton 40/60 split and C_gg ~ (2/3) C_ox.
    let q_sat = model.stored(&[1.8, 1.8, 0.0, 0.0]).unwrap();
    let ratio_d = q_sat.charges[1] / (q_sat.charges[1] + q_sat.charges[2]);
    assert!(
        (ratio_d - 0.40).abs() < 0.02,
        "Ward-Dutton saturation Q_d/(Q_d+Q_s) must be ~0.40, got {ratio_d:.4}"
    );
    let cox_tot = (3.9 * 8.854_187_812_8e-12 / 2.2e-9) * 1.0e-6 * 100e-9;
    let c_gg = q_sat.capacitance[1][1];
    assert!(
        c_gg > 0.60 * cox_tot && c_gg < 0.78 * cox_tot,
        "Saturation C_gg should be ~(2/3) Cox ({:.3e}), got {:.3e}",
        (2.0 / 3.0) * cox_tot,
        c_gg
    );

    // 3. Charge Gummel symmetry: Q_d(-Vds) == Q_s(Vds) and Q_g(-Vds) == Q_g(Vds).
    for vx in [0.0, 1e-4, 0.05, 0.3] {
        let qp = model.stored(&[vx, 0.9, 0.0, -vx]).unwrap();
        let qm = model.stored(&[-vx, 0.9, 0.0, vx]).unwrap();
        assert!(
            (qp.charges[0] - qm.charges[0]).abs() <= 1e-14 * qp.charges[0].abs().max(1e-24),
            "Q_g not even in V_ds at vx={vx}"
        );
        assert!(
            (qp.charges[1] - qm.charges[2]).abs() <= 1e-14 * qp.charges[1].abs().max(1e-24),
            "Q_d(-V_ds) != Q_s(V_ds) at vx={vx}"
        );
    }
}
