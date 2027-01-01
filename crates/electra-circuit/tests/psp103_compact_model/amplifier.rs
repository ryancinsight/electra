use super::*;

/// Full 10-touchpoint end-to-end SPICE deck verification of PSP 103 across DC OP, AC, TR-BDF2
/// transient (CMOS inverter switching), single-tone HB, two-tone HB (IM3), `.TF`, `.SENS` (with
/// finite-difference `BETA` check), `.PZ`, `.NOISE` (thermal + `1/f` flicker), and `.DISTO`!
#[test]
fn psp103_full_solver_pipeline_op_ac_tran_hb_tf_sens_pz_noise_disto() {
    // 1. Common-source PSP 103 amplifier with external RD/RS/RG/RB + KF/AF flicker noise.
    for load in [1000., 2000.] {
        let make_amp_deck = |betn: f64| {
            format!(
            "\
* PSP 103 common-source RF/analog amplifier
.model NPSP NMOS(LEVEL=103 W=10u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN={betn:.12e} MUE=0.15 THESAT=0.5 ALP=0.05 VP=0.05 CF=0.02 CGOV=2f CGBOV=0.5f RD=5 RS=2 RG=10 RB=20 KF=1e-15 AF=1)
Vdd vdd 0 1.8
Vin in 0 0.58 AC 1 DISTOF1 0.01
Rload vdd out {load}
Cload out 0 1p
M1 out in 0 0 NPSP
.ac dec 5 1meg 1g
.tf V(out) Vin
.sens V(out)
.pz Vin out 0
.noise V(out) Vin dec 2 10 1meg
.disto dec 2 1meg 10meg
.end
"
        )
        };
        let betn0 = 4.0e-3;
        let deck = parse_nonlinear(&make_amp_deck(betn0)).expect("parse PSP103 amp deck");

        // DC OP
        let op = deck.operating_point(NewtonOptions::default()).unwrap();
        let v_out_dc = owned_v(&op, "out");
        assert!(
            v_out_dc > 0.3 && v_out_dc < 1.65,
            "amplifier should bias in active region, got V(out)={v_out_dc}"
        );

        // AC sweep (inverting gain at low freq, rolls off at high freq due to Cload + PSP charges)
        let ac = deck.ac_sweep(NewtonOptions::default()).unwrap();
        assert!(ac.len() >= 10);
        let gain_low = ac
            .first()
            .unwrap()
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
            .norm();
        let gain_high = ac
            .last()
            .unwrap()
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
            .norm();
        assert!(
            gain_high < gain_low,
            "AC gain must roll off: low={gain_low} high={gain_high}"
        );

        // .TF
        let tf = deck.run_tf(NewtonOptions::default()).unwrap();
        let dc_gain = tf.transfer_function.voltage_gain().unwrap().into_base();
        // Preserve the original 1 kΩ deck. Its gain depends on the corrected
        // surface potential. Check against KCL at both loads and require
        // amplification with twice the voltage drop per ampere.
        let id = (1.8 - v_out_dc) / load;
        let spec = Psp103Spec {
            gain_factor: electra_circuit::semiconductor::ChannelGain::from_base(betn0),
            ..Psp103Spec::default()
        };
        let m = spec
            .with_mue_override(0.15)
            .build(ThermodynamicTemperature::from_base(300.15))
            .unwrap();
        let p = m.evaluate(
            [0.58 - 2. * id, v_out_dc - 7. * id, -2. * id].map(ElectricPotential::from_base),
        );
        let gm = p.transconductance.into_base();
        let feedback = 2. * (gm + p.bulk_transconductance.into_base())
            + (load + 7.) * p.output_conductance.into_base();
        let expected = -gm * load / (1. + feedback);
        // Use the suite's independently checked finite-difference slope budget.
        assert!(
            (dc_gain - expected).abs() < 1e-6 * expected.abs(),
            "{dc_gain} vs {expected}"
        );
        assert!(dc_gain < 0. && gain_low <= -dc_gain);
        if load == 2000. {
            assert!(gain_low > 1. && dc_gain < -1.);
        }

        // .SENS BETA vs central finite difference (accounts for RD/RS!)
        let SensitivityResult::Dc(dc_sens) = deck.run_sens(NewtonOptions::default()).unwrap()
        else {
            panic!("expected DC sensitivity");
        };
        let beta_entry = dc_sens
            .entries
            .iter()
            .find(|e| e.part_name.eq_ignore_ascii_case("M1") && e.parameter == "BETA")
            .expect("M1 PSP103 BETA sensitivity entry missing");
        let db = 1e-6;
        let vp = owned_v(
            &parse_nonlinear(&make_amp_deck(betn0 + db))
                .unwrap()
                .operating_point(NewtonOptions::default())
                .unwrap(),
            "out",
        );
        let vm = owned_v(
            &parse_nonlinear(&make_amp_deck(betn0 - db))
                .unwrap()
                .operating_point(NewtonOptions::default())
                .unwrap(),
            "out",
        );
        let fd = (vp - vm) / (2.0 * db);
        let rel_err = (beta_entry.sensitivity - fd).abs() / fd.abs().max(1e-12);
        assert!(
            rel_err < 1e-4,
            "PSP103 BETA sensitivity {} disagrees with finite diff {fd} (rel_err={rel_err})",
            beta_entry.sensitivity
        );

        // .PZ
        let pz = deck.run_pole_zero(NewtonOptions::default()).unwrap();
        assert!(!pz.poles.is_empty(), "expected at least one finite pole");

        // .NOISE (thermal + 1/f flicker attributed strictly to M1)
        let noise = deck
            .noise_sweep(
                &NoiseSpec {
                    output_positive: "out".into(),
                    output_negative: None,
                    input_source: Some("Vin".into()),
                    temperature: ThermodynamicTemperature::from_base(300.15),
                },
                &[Frequency::from_base(10.0), Frequency::from_base(1e6)],
                NewtonOptions::default(),
            )
            .unwrap();
        assert!(
            noise.points[0]
                .contributions
                .iter()
                .any(|(l, _)| l.eq_ignore_ascii_case("M1:ch_th"))
        );
        assert!(
            noise.points[0]
                .contributions
                .iter()
                .any(|(l, _)| l.eq_ignore_ascii_case("M1:flicker"))
        );
        assert!(
            noise.points[0].output.into_base() > noise.points[1].output.into_base(),
            "1/f flicker noise must dominate at 10 Hz vs 1 MHz"
        );

        // .DISTO (C^infinity Volterra harmonic distortion)
        let disto = deck.run_disto(NewtonOptions::default()).unwrap();
        assert!(!disto.is_empty());
        let hd2 = disto[0]
            .hd2
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
            .norm();
        assert!(
            hd2.is_finite() && hd2 > 0.0,
            "expected finite non-zero HD2, got {hd2}"
        );

        // Single-tone & two-tone Harmonic Balance
        let hb = deck
            .harmonic_balance(
                &HarmonicBalanceSpec {
                    fundamental: Frequency::from_base(10e6),
                    harmonics: 5,
                    source: "Vin".into(),
                    excitation: HbExcitation::Voltage {
                        dc: ElectricPotential::from_base(0.58),
                        amplitude: ElectricPotential::from_base(0.05),
                        phase: Angle::from_base(0.0),
                    },
                    max_iterations: 60,
                    tolerance: Dimensionless::from_base(1e-6),
                },
                NewtonOptions::default(),
            )
            .expect("single-tone HB on PSP103 succeeds");
        let fundamental = hb.harmonic("out", 1).unwrap().into_base();
        assert!(fundamental.re < 0.);
        assert_eq!(fundamental.norm() > 0.05, load == 2000.);

        let tt = deck
            .two_tone_harmonic_balance(
                &TwoToneHbSpec {
                    f1: Frequency::from_base(10e6),
                    f2: Frequency::from_base(11e6),
                    max_order: 3,
                    source: "Vin".into(),
                    dc: ElectricPotential::from_base(0.58),
                    amp1: ElectricPotential::from_base(0.02),
                    amp2: ElectricPotential::from_base(0.02),
                    max_iterations: 60,
                    tolerance: Dimensionless::from_base(1e-6),
                },
                NewtonOptions::default(),
            )
            .expect("two-tone HB on PSP103 succeeds");
        assert!(tt.tone("out", 2, -1).unwrap().into_base().norm() > 0.0);
    }
    // 2. Complementary PSP 103 CMOS inverter (`PSP103` model card with TYPE=+1/-1) in TR-BDF2 transient!
    let inv_deck_text = "\
* Complementary PSP 103 CMOS inverter transient
.model NPSP PSP103(TYPE=1 W=2u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3 CGOV=1f)
.model PPSP PSP103(TYPE=-1 W=4u L=100n TOX=2.2n VFB=-0.95 NEFF=5e23 BETN=4e-3 CGOV=1f)
Vdd vdd 0 1.2
Vin in 0 PULSE(0 1.2 1n 0.2n 0.2n 5n 12n)
Mp out in vdd vdd PPSP
Mn out in 0 0 NPSP
Cload out 0 20f
.tran 0.1n 8n
.end
";
    let inv_deck = parse_nonlinear(inv_deck_text).expect("parse complementary PSP103 inverter");
    let tr = inv_deck
        .transient(NewtonOptions::default(), TransientAccuracy::default())
        .expect("PSP103 CMOS inverter transient succeeds");
    let v_at = |t_s: f64| {
        tr.samples
            .iter()
            .find(|s| s.time.into_base() >= t_s)
            .unwrap()
            .volts
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("out"))
            .unwrap()
            .1
            .into_base()
    };
    let v_init = v_at(0.2e-9);
    let v_low = v_at(4.0e-9);
    let v_high = v_at(7.8e-9);
    assert!(
        v_init > 1.15 && v_low < 0.05 && v_high > 1.15,
        "PSP103 CMOS inverter failed rail-to-rail switching: init={v_init} low={v_low} high={v_high}"
    );
}
