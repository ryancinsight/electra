//! Round-9 bug-hunt regression tests for `electra-circuit` (#389):
//! - R9-1: PSP 103 MOSFET instance cards accepting multiple layout parasitics (`ad/as/pd/ps/nrd/nrs`)
//! - R9-2: `bvd_coupled_subcircuit` emitting noiseless `Rfext{idx}#load`
//! - R9-3: `DcSquid::effective_critical_current` accurate at high `beta_L` for symmetric & asymmetric SQUIDs
//! - R9-7: `Psp103::eval_field_s` smooth through 3rd-order `.DISTO` near flatband
//! - R9-9: `Stranded::rise(0 A)` at `C = 0` returns `0 V` instead of `NaN`

use aequitas::systems::si::quantities::{
    Area, Capacitance, DampingCoefficient, ElectricCurrent, ElectricalImpedance, Frequency,
    Inductance, MagneticFlux, Mass, SpringStiffness, ThermodynamicTemperature,
};
use electra_ac::piezo::{ElectromechanicalBvd, ForceFactor, MechanicalMode};
use electra_circuit::mems::{bvd_coupled_subcircuit, stamp_bvd_coupled};
use electra_circuit::nonlinear::{NewtonOptions, NoiseSpec, NonlinearCircuit, SensitivityResult};
use electra_circuit::quantum::{
    DcSquid, JosephsonJunction, JosephsonSpec, SquidSpec, flux_quantum,
};
use electra_circuit::semiconductor::{CompactModel, Psp103, Psp103Spec};
use electra_circuit::transient::circuit::qualify::Wiring;
use electra_circuit::transient::circuit::{GROUND, SwitchedNetlist};
use electra_circuit::{parse, parse_nonlinear};
use std::f64::consts::TAU;

fn sample_one_mode_bvd() -> ElectromechanicalBvd<1> {
    let m1 = 2.0e-10;
    let w1 = TAU * 1.0e6;
    let k1 = m1 * w1 * w1;
    let b1 = 2.0 * 0.04 * w1 * m1;
    let eta1 = 8.0e-5;
    let a1 = 1.2e-8;
    ElectromechanicalBvd::new(
        Capacitance::from_base(20e-12),
        [MechanicalMode {
            mass: Mass::from_base(m1),
            damping: DampingCoefficient::from_base(b1),
            stiffness: SpringStiffness::from_base(k1),
            force_factor: ForceFactor::from_base(eta1),
            effective_area: Area::from_base(a1),
        }],
    )
    .expect("valid 1-mode electromechanical BVD")
}

/// R9-1 (#389): PSP 103 MOSFET instance cards specifying two or more of
/// `ad`, `as`, `pd`, `ps`, `nrd`, `nrs` must parse and solve cleanly.
#[test]
fn r9_1_psp103_instance_accepts_multiple_layout_parasitics() {
    let deck_text = "\
* PSP 103 instance with all six layout parasitic parameters
.model NPSP NMOS(LEVEL=103 TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3)
Vdd vdd 0 1.8
Vin in 0 0.8
Rload vdd out 1k
M1 out in 0 0 NPSP w=10u l=100n ad=10p as=10p pd=22u ps=22u nrd=1 nrs=1
.end
";
    let deck =
        parse_nonlinear(deck_text).expect("PSP 103 card with ad/as/pd/ps/nrd/nrs must parse");
    let op = deck.operating_point(NewtonOptions::default()).unwrap();
    let v_out = op
        .volts
        .iter()
        .find(|(n, _)| n.eq_ignore_ascii_case("out"))
        .unwrap()
        .1
        .into_base();
    assert!(
        v_out.is_finite() && v_out > 0.0 && v_out < 1.8,
        "unexpected V(out)={v_out}"
    );
}

/// R9-2 (#389): `bvd_coupled_subcircuit` must emit `Rfext{idx}#load` so `.NOISE` does not inject
/// spurious thermal noise from the 1 MΩ unloaded force termination and `.SENS` filters it out.
#[test]
fn r9_2_bvd_coupled_subcircuit_rfext_load_noiseless_and_filtered() {
    let bvd = sample_one_mode_bvd();
    let subckt = bvd_coupled_subcircuit("PMUT1", &bvd);
    assert!(
        subckt.contains("Rfext0#load"),
        "expected Rfext0#load in generated subcircuit:\n{subckt}"
    );

    let f_test = Frequency::from_base(1.0e6);
    let temp = ThermodynamicTemperature::from_base(300.0);

    // Reference: direct `stamp_bvd_coupled` (which already uses `#load`).
    let mut direct = NonlinearCircuit::new(parse("Rsrc in 0 50\n").unwrap());
    stamp_bvd_coupled(&mut direct, "U1", ["in", "0"], &bvd).unwrap();
    let direct_noise = direct
        .small_signal(NewtonOptions::default())
        .unwrap()
        .noise_sweep(
            &NoiseSpec {
                output_positive: "in".into(),
                output_negative: None,
                input_source: None,
                temperature: temp,
            },
            &[f_test],
        )
        .unwrap();

    // Subcircuit deck using `bvd_coupled_subcircuit`.
    let deck_text = format!(
        "\
* Coupled BVD noise and sensitivity test
{subckt}
Rsrc in 0 50
X1 in 0 f0 v0 d0 PMUT1
.sens V(in)
.end
"
    );
    let deck = parse_nonlinear(&deck_text).expect("parse BVD subcircuit with Rfext0#load");
    let subckt_noise = deck
        .noise_sweep(
            &NoiseSpec {
                output_positive: "in".into(),
                output_negative: None,
                input_source: None,
                temperature: temp,
            },
            &[f_test],
            NewtonOptions::default(),
        )
        .unwrap();

    let psd_direct = direct_noise.points[0].output.into_base();
    let psd_subckt = subckt_noise.points[0].output.into_base();
    let rel = (psd_subckt - psd_direct).abs() / psd_direct.max(1e-30);
    assert!(
        rel < 1e-9,
        "subcircuit noise {psd_subckt:.12e} disagrees with direct stamp {psd_direct:.12e} (rel={rel})"
    );
    assert!(
        !subckt_noise.points[0]
            .contributions
            .iter()
            .any(|(dev, _)| dev.to_ascii_lowercase().contains("rfext")),
        "Rfext#load must not contribute thermal noise: {:?}",
        subckt_noise.points[0].contributions
    );

    let sens = deck.run_sens(NewtonOptions::default()).unwrap();
    let SensitivityResult::Dc(dc_sens) = sens else {
        panic!("expected DC sensitivity");
    };
    assert!(
        !dc_sens
            .entries
            .iter()
            .any(|e| e.part_name.to_ascii_lowercase().contains("rfext")),
        "Rfext#load must be excluded from .SENS: {:?}",
        dc_sens.entries
    );
}

/// R9-3 (#389): `DcSquid::effective_critical_current` must not alias at high `beta_L >= 500`
/// for either symmetric or strongly asymmetric junctions.
#[test]
fn r9_3_dc_squid_effective_critical_current_high_beta_l_symmetric_and_asymmetric() {
    let phi0 = flux_quantum().into_base();
    let cj = Capacitance::from_base(20e-15);
    let rn = ElectricalImpedance::from_base(500.0);

    for &(ic1, ic2) in &[(10e-6, 10e-6), (25e-6, 5e-6), (5e-6, 25e-6)] {
        let i_sum = ic1 + ic2;
        let j1 = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(ic1),
            capacitance: cj,
            shunt_resistance: rn,
        })
        .unwrap();
        let j2 = JosephsonJunction::new(JosephsonSpec {
            critical_current: ElectricCurrent::from_base(ic2),
            capacitance: cj,
            shunt_resistance: rn,
        })
        .unwrap();

        for beta_l in [500.0, 1_000.0, 10_000.0] {
            // beta_L = L * (ic1 + ic2) / Phi_0
            let l_loop = beta_l * phi0 / i_sum;
            for frac in [0.0, 0.25, 0.5] {
                let sq = DcSquid::new(SquidSpec {
                    junction_1: j1,
                    junction_2: j2,
                    loop_inductance: Inductance::from_base(l_loop),
                    external_flux: MagneticFlux::from_base(frac * phi0),
                })
                .unwrap();
                let ic_eff = sq.effective_critical_current().into_base();
                // At high beta_L, the loop easily screens flux modulo Phi_0 so
                // I_c,eff approaches ic1 + ic2 with modulation depth O(1 / beta_L).
                let lower = i_sum * (1.0 - 5.0 / beta_l);
                assert!(
                    ic_eff >= lower && ic_eff <= i_sum * (1.0 + 1e-12),
                    "high-beta_L aliasing for ic=({ic1},{ic2}), beta_L={beta_l}, frac={frac}: got {ic_eff}, expected in [{lower}, {i_sum}]"
                );
            }
        }
    }

    // Large positive and negative external flux must preserve exact Phi_0 periodicity for both
    // L = 0 and finite L_loop > 0:
    // - Exact IEEE-754 integer multiples +/- 2^50 * Phi_0 must match 0 * Phi_0 to < 1e-12.
    // - Large offset multiples (+/- 1e6 + 0.25) * Phi_0 must match 0.25 * Phi_0 to < 1e-9.
    let j = JosephsonJunction::new(JosephsonSpec {
        critical_current: ElectricCurrent::from_base(10e-6),
        capacitance: cj,
        shunt_resistance: rn,
    })
    .unwrap();
    for l_loop in [0.0, 120e-12] {
        let sq_zero = DcSquid::new(SquidSpec {
            junction_1: j,
            junction_2: j,
            loop_inductance: Inductance::from_base(l_loop),
            external_flux: MagneticFlux::from_base(0.0),
        })
        .unwrap();
        let ic_zero = sq_zero.effective_critical_current().into_base();
        for flux_quanta in [2.0_f64.powi(50), -(2.0_f64.powi(50))] {
            let sq_int = DcSquid::new(SquidSpec {
                junction_1: j,
                junction_2: j,
                loop_inductance: Inductance::from_base(l_loop),
                external_flux: MagneticFlux::from_base(flux_quanta * phi0),
            })
            .unwrap();
            let ic_int = sq_int.effective_critical_current().into_base();
            let rel = (ic_int - ic_zero).abs() / ic_zero;
            assert!(
                rel < 1e-12,
                "exact integer flux {flux_quanta}*Phi_0 failed for L={l_loop}: ref={ic_zero}, got={ic_int}, rel={rel}"
            );
        }

        let sq_ref = DcSquid::new(SquidSpec {
            junction_1: j,
            junction_2: j,
            loop_inductance: Inductance::from_base(l_loop),
            external_flux: MagneticFlux::from_base(0.25 * phi0),
        })
        .unwrap();
        let ic_ref = sq_ref.effective_critical_current().into_base();
        for flux_quanta in [1e6 + 0.25, -1e6 + 0.25] {
            let sq_huge = DcSquid::new(SquidSpec {
                junction_1: j,
                junction_2: j,
                loop_inductance: Inductance::from_base(l_loop),
                external_flux: MagneticFlux::from_base(flux_quanta * phi0),
            })
            .unwrap();
            let ic_huge = sq_huge.effective_critical_current().into_base();
            let rel = (ic_huge - ic_ref).abs() / ic_ref;
            assert!(
                rel < 1e-9,
                "large external flux {flux_quanta}*Phi_0 failed for L={l_loop}: ref={ic_ref}, got={ic_huge}, rel={rel}"
            );
        }
    }
}

/// R9-7 (#389): `Psp103` surface-potential field function must be smooth through 3rd order
/// across flatband (`|x| = 1e-4` and `|x| = 0.05`), eliminating `.DISTO` spikes near flatband.
#[test]
fn r9_7_psp103_smooth_third_derivative_and_disto_near_flatband() {
    let spec = Psp103Spec::default();
    let room = ThermodynamicTemperature::from_base(300.15);
    let model = Psp103::new(&spec, room).expect("valid default PSP103");

    // Check smoothness of d(Q_g)/dV_g (C_gg) and its 2nd derivative across Vfb (where x crosses 0,
    // +-1e-4, and +-0.05). Note Q_g depends directly on surface potential x = solve_sp_dual(...).
    let vfb = spec.flatband.into_base();
    let cgg_at = |vg: f64| -> f64 {
        let s = model.stored(&[0.0, vg, 0.0, 0.0]).unwrap();
        // Terminal order [D, G, B, S]; row 1 col 1 is dQ_g/dV_g.
        s.capacitance[1][1]
    };

    // Previously at |x| = 1e-4 (V_g ≈ V_fb ± 6e-6 V), a 9.4e-11 jump in dS/dx produced a ~1000x
    // spike in d^2(C_gg)/dV_g^2 (3rd derivative of Q_g). Verify d^2(C_gg)/dV_g^2 stays smooth!
    let h = 2e-5;
    let d2_at = |vg: f64| (cgg_at(vg + h) - 2.0 * cgg_at(vg) + cgg_at(vg - h)) / (h * h);
    let ref_val = d2_at(vfb + 5e-4);
    for offset in [-1e-4, -1e-5, 0.0, 1e-5, 1e-4] {
        let val = d2_at(vfb + offset);
        assert!(
            val.is_finite() && (val - ref_val).abs() <= 0.25 * ref_val.abs().max(1e-12),
            "non-smooth d^2(C_gg)/dV_g^2 near flatband at offset {offset}: val={val:.6e} ref={ref_val:.6e}"
        );
    }

    // Full circuit .DISTO near flatband must yield smooth, consistent HD3 across Vg = Vfb +/- 1e-3 V.
    let hd3_at = |vg: f64| -> f64 {
        let deck_text = format!(
            "\
* PSP 103 flatband distortion smoothness check
.model NPSP NMOS(LEVEL=103 W=10u L=1u TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3)
Vdd vdd 0 0.1
Vin in 0 {vg:.9} AC 1 DISTOF1 1e-3
Rg in g 1k
M1 vdd g 0 0 NPSP
.disto lin 1 1meg 1meg
.end
"
        );
        let deck = parse_nonlinear(&deck_text).unwrap();
        let disto = deck.run_disto(NewtonOptions::default()).unwrap();
        disto[0]
            .hd3
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("g"))
            .unwrap()
            .1
            .into_base()
            .norm()
    };
    let hd3_fb = hd3_at(-0.95);
    let hd3_nearby = hd3_at(-0.948);
    assert!(
        hd3_fb.is_finite() && hd3_nearby.is_finite(),
        "HD3 must be finite near flatband: hd3_fb={hd3_fb}, hd3_nearby={hd3_nearby}"
    );
    let ratio = hd3_fb / hd3_nearby.max(1e-30);
    assert!(
        ratio < 5.0 && ratio > 0.2,
        "HD3 jumped anomalously at flatband: hd3_fb={hd3_fb:.6e} vs hd3_nearby={hd3_nearby:.6e} (ratio={ratio})"
    );
}

/// R9-9 (#389): `Stranded::rise(0 A)` at `C = 0` must return `0 V` (not `NaN`), while positive
/// current at `C = 0` still returns `+∞`.
#[test]
fn r9_9_stranded_rise_zero_current_at_zero_capacitance_is_zero_not_nan() {
    let mut net = SwitchedNetlist::new();
    let n1 = net.node();
    let n2 = net.node();
    net.voltage(
        n1,
        GROUND,
        aequitas::systems::si::quantities::ElectricPotential::from_base(12.0),
    )
    .unwrap();
    let coil = net.inductor(n1, n2, Inductance::from_base(10e-6)).unwrap();
    let stranded = net.stranded(coil, &[], &Wiring::default());
    assert!(!stranded.is_empty());
    for end in &stranded {
        assert_eq!(end.capacitance.into_base(), 0.0);

        let zero_rise = end.rise(ElectricCurrent::from_base(0.0)).into_base();
        assert_eq!(zero_rise, 0.0, "0 A into C=0 must be 0 V, not {zero_rise}");

        let pos_rise = end.rise(ElectricCurrent::from_base(2.0)).into_base();
        assert!(
            pos_rise.is_infinite() && pos_rise.is_sign_positive(),
            "2 A into C=0 must be +inf, got {pos_rise}"
        );
    }
}
