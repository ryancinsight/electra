//! Dimensional and numerical contracts for linear windings in nonlinear decks.
use electra_circuit::{
    Dimensionless, ElectricCurrent, ElectricalImpedance, Inductance,
    nonlinear::{NewtonOptions, TransientAccuracy},
    parse_nonlinear,
    transient::circuit::{CircuitError, GROUND, SwitchedNetlist},
};

const PAIR: &str = "* windings\nV1 a 0 2\nR1 a b 20\nL1 b 0 2u\nL2 c 0 8u\nR2 c 0 40\n";

#[test]
fn check_dimensions_before_expansion() {
    for invalid in [
        "0.5V",
        "{0.5V}",
        "{0.5H}",
        "{500mA}",
        "{a}",
        "{a/2}",
        "{k}",
        "{0.1V + 0.1}",
    ] {
        let deck = format!("{PAIR}.param k={{a / 2}} a=0.6V\nKbad L1 L2 {invalid}\n.end");
        let msg = parse_nonlinear(&deck).err().unwrap().to_string();
        assert!(
            msg.contains("Kbad")
                && (msg.contains("expected x") || msg.contains("dimension") || msg.contains("add")),
            "{msg}"
        );
    }
    for factor in ["{1V / 2V}", "{a / 1V}", "{2H / 4H}", "{sqrt(0.25)}", "500m"] {
        let deck = format!("{PAIR}.param a=0.5V\nK1 L1 L2 {factor}\n.end");
        parse_nonlinear(&deck).unwrap();
    }
}

#[test]
fn nested_parameters_keep_their_callers_units() {
    let source = |argument: &str| {
        format!(
            "* nested\n.param v=0.5V\n.subckt wind p s params: gain=0.25\n\
        K1 lp LS {{gain}}\nLp p 0 2u\nLs s 0 8u\n.ends\n\
        .subckt wrap p s params: ratio=0.5\nXinner p s wind gain={{ratio}}\n.ends\n\
        V1 a 0 1\nR1 a b 20\nR2 c 0 40\nXouter b c wrap ratio={argument}\n.end"
        )
    };
    parse_nonlinear(&source("{v / 1V}")).unwrap();
    for bad in ["{v}", "0.4V", "{0.5H}"] {
        let error = parse_nonlinear(&source(bad)).err().unwrap().to_string();
        assert!(error.contains("expected x"), "{error}");
    }
}

#[test]
fn dc_and_unequal_poles_follow_the_winding_equations() {
    for k in [-0.8, 0.5] {
        let deck = format!("{PAIR}K1 L1 L2 {k}\n.pz a 0 c 0 vol pz\n.end");
        let circuit = parse_nonlinear(&deck).unwrap();
        let dc = circuit.operating_point(NewtonOptions::default()).unwrap();
        for (branch, amps) in [("L1", 0.1), ("L2", 0.)] {
            let got = dc
                .amperes
                .iter()
                .find(|(n, _)| &**n == branch)
                .unwrap()
                .1
                .into_base();
            eprintln!("DC k={k} {branch} {got:e} A");
            assert!((got - amps).abs() < 1e-12);
        }
        let pz = circuit.run_pole_zero(NewtonOptions::default()).unwrap();
        // H = s M R2 / (a s² + b s + c).
        let (a, b, c) = (
            2e-6 * 8e-6 * (1. - k * k),
            20. * 8e-6 + 40. * 2e-6,
            20. * 40.,
        );
        let mut poles = pz.poles.iter().map(|p| p.into_base()).collect::<Vec<_>>();
        poles.sort_by(|a, b| a.re.total_cmp(&b.re));
        assert_eq!(poles.len(), 2);
        eprintln!("k={k} poles {poles:?}, zeros {:?}", pz.zeros);
        if k == 0.5 {
            // ngspice 44.2 with V1 removed for pz a 0 c 0 vol pz.
            for (pole, reference) in poles.iter().zip([-1.57735026918963e7, -4.22649730810374e6]) {
                assert!((pole.re / reference - 1.).abs() < 1e-9);
            }
        }
        for (pole, sign) in poles.iter().zip([-1., 1.]) {
            let expected = (-b + sign * f64::sqrt(b * b - 4. * a * c)) / (2. * a);
            assert!((pole.re / expected - 1.).abs() < 1e-9 && pole.im.abs() < 1e-6);
        }
        assert_eq!(pz.zeros.len(), 1);
        assert!(pz.zeros[0].into_base().norm() < 1e-6);
    }
}

#[test]
fn free_decay_matches_switched_propagation() {
    for k in [-0.8, 0., 0.5, 0.98] {
        let deck = format!(
            "* ring down\nK1 L1 L2 {k}\nL1 b 0 2u\nL2 c 0 8u\nR1 b 0 20\nR2 c 0 40\n\
            .ic I(L1)=10m I(L2)=-2m\n.tran 2n 400n\n.end"
        );
        let run = parse_nonlinear(&deck)
            .unwrap()
            .transient(
                NewtonOptions::default(),
                TransientAccuracy {
                    relative: Dimensionless::from_base(1e-8),
                    ..TransientAccuracy::LINEAR
                },
            )
            .unwrap();
        let mut net = SwitchedNetlist::new();
        let [p, s] = [(); 2].map(|_| net.node());
        let [a, b] = [(p, 2e-6, 20.), (s, 8e-6, 40.)].map(|(node, l, r)| {
            net.resistor(node, GROUND, ElectricalImpedance::from_base(r))
                .unwrap();
            net.inductor(node, GROUND, Inductance::from_base(l))
                .unwrap()
        });
        net.couple(a, b, Dimensionless::from_base(k)).unwrap();
        let net = net.prepare::<2>().unwrap();
        let state = net
            .state(
                &[],
                &[
                    (a, ElectricCurrent::from_base(0.01)),
                    (b, ElectricCurrent::from_base(-0.002)),
                ],
            )
            .unwrap();
        let phase = net.phase(&net.gates(&[])).unwrap();
        assert_eq!(run.samples.len(), 201);
        let mut worst = 0f64;
        for sample in run.samples {
            let exact = phase.state(&state, sample.time).unwrap();
            for (name, winding) in [("L1", a), ("L2", b)] {
                let got = sample.amperes.iter().find(|(n, _)| &**n == name).unwrap().1;
                let want = net.current(&exact, winding).unwrap();
                let diff = (got - want).into_base().abs();
                assert!(diff < 1e-7, "{k} {name} {diff:e}");
                worst = worst.max(diff);
            }
        }
        eprintln!("k={k} peak absolute switched difference {worst:e} A");
    }
}

#[test]
fn whole_matrix_requires_leakage_for_current_recovery() {
    // Eigenvalues 1-k (twice), 1+2k. All pairs by themselves are permissible.
    for (k, passive, usable) in [
        (-0.6, false, false),
        (-0.5, true, false),
        (-0.49, true, true),
    ] {
        let deck = format!(
            "* triple\nL1 b 0 1\nL2 c 0 1\nL3 d 0 1\nR1 b 0 1\nR2 c 0 1\nR3 d 0 1\n\
            K123 L1 L2 L3 {k}\n.tran 1m 10m\n.end"
        );
        let parsed = parse_nonlinear(&deck);
        assert_eq!(parsed.is_ok(), passive);
        if let Ok(d) = parsed {
            let run = d.transient(NewtonOptions::default(), TransientAccuracy::default());
            if usable {
                run.unwrap();
            } else {
                assert!(run.unwrap_err().to_string().contains("leakage"));
            }
        }
        let mut net = SwitchedNetlist::new();
        let [a, b, c] = [(); 3].map(|_| {
            let n = net.node();
            net.inductor(n, GROUND, Inductance::from_base(1.)).unwrap()
        });
        for (i, j) in [(a, b), (a, c), (b, c)] {
            net.couple(i, j, Dimensionless::from_base(k)).unwrap();
        }
        let built = net.prepare::<3>();
        if usable {
            built.unwrap();
        } else {
            assert!(matches!(built, Err(CircuitError::Coupling)));
        }
    }
}

#[test]
fn swapped_dots_and_signed_gain_are_equivalent() {
    let solve = |secondary: &str, k: &str| {
        let base = PAIR
            .replace("a 0 2", "a 0 AC 1")
            .replace("L2 c 0", secondary);
        let deck = format!("{base}.param drive=250mV\nK1 L1 L2 {k}\n.ac lin 3 180k 1meg\n.end");
        let result = parse_nonlinear(&deck)
            .unwrap()
            .ac_sweep(NewtonOptions::default())
            .unwrap();
        result
            .into_iter()
            .map(|p| {
                p.volts
                    .into_iter()
                    .find(|(n, _)| &**n == "c")
                    .unwrap()
                    .1
                    .into_base()
            })
            .collect::<Vec<_>>()
    };
    let reversed = solve("L2 0 c", "0.5");
    let signed = solve("L2 c 0", "{-drive / 0.5V}");
    assert_eq!((reversed.len(), signed.len()), (3, 3));
    for (a, b) in reversed.iter().zip(signed) {
        assert!(a.norm() > 0.01 && (*a - b).norm() < 1e-12);
    }
}

#[test]
fn constants_follow_the_same_parameter_shadowing_as_the_deck() {
    let deck = format!("{PAIR}.param pi={{0.2V + 0.1}}\nKbad L1 L2 {{pi / 5}}\n.end");
    assert!(
        parse_nonlinear(&deck)
            .err()
            .unwrap()
            .to_string()
            .contains("cannot add")
    );
    let deck = format!("{PAIR}.param other={{0.2V + 0.1}}\nKok L1 L2 {{pi / 5}}\n.end");
    parse_nonlinear(&deck).unwrap();
}

#[test]
fn scripted_coupling_keeps_dimensions_across_alterparam() {
    use electra_circuit::{ControlOptions, ControlScript};
    let simulate = |initial: &str, commands: &str| {
        let source = format!(
            "{PAIR}.param bias=0.5V gain=0.25\nK1 L1 L2 {initial}\n.control\n{commands}\nop\n.endc\n.end"
        );
        ControlScript::parse(&source)
            .unwrap()
            .run(ControlOptions::default())
    };
    for (initial, commands) in [
        ("0.5", "alter K1 bias\n"),
        ("0.5", "alter K1 factor={bias/2}\n"),
        ("{gain}", "alterparam gain=0.25V\n"),
        ("0.5", "alterparam gain={bias}\nalter K1 {gain}\n"),
    ] {
        let error = simulate(initial, commands).expect_err(commands).to_string();
        assert!(error.contains("expected x"), "{commands}: {error}");
    }
    simulate("0.5", "alter K1 factor={bias/1V}\n").unwrap();
    simulate("{gain}", "alterparam gain={bias/2V}\n").unwrap();
    simulate("{gain}", "alterparam gain={(bias+0.25V)/1V}\n").unwrap();
}

#[test]
fn second_match_checks_its_own_gain_even_when_the_first_is_valid() {
    let source = include_str!("../../../examples/nonlinear/match220.cir");
    let deck = |gain: &str| source.replace("gain=0.95", &format!("gain={gain}"));
    parse_nonlinear(&deck("{95mV/100mV}")).unwrap();
    for gain in ["{95mV/100mA}", "0.95H", "{0.95V}"] {
        let err = parse_nonlinear(&deck(gain)).err().unwrap().to_string();
        assert!(
            err.contains("K1") && err.contains("expected x"),
            "{gain} {err}"
        );
    }
}

#[test]
fn flat_windings_preserve_forward_references_case_and_scope() {
    let flat = "* four coils\n.param scale=2\nKp\tLs lp {1V / 2V}\nKs lY LX -0.75\n\
                Lp a 0 1u\nLS b 0 4u\nLx c 0 9u\nLy d 0 16u\n\
                V1 src 0 AC 1\nR1 src a 5 SCALE = {scale}\nR2 b 0 10\nR3 c 0 10\nR4 d 0 10\n\
                .ac lin 3 180k 1meg\n.end";
    let scoped = "* four coils\n.subckt windings a b c d\nKp ls LP 0.5\nKs LY Lx -0.75\n\
                  Lp a 0 1u\nLs b 0 4u\nLx c 0 9u\nLy d 0 16u\n.ends\n\
                  X1 a b c d windings\nV1 src 0 AC 1\nR1 src a 10\nR2 b 0 10\nR3 c 0 10\nR4 d 0 10\n\
                  .ac lin 3 180k 1meg\n.end";
    let output = |source| {
        parse_nonlinear(source)
            .unwrap()
            .ac_sweep(NewtonOptions::default())
            .unwrap()
            .into_iter()
            .map(|point| {
                point
                    .volts
                    .into_iter()
                    .find(|(name, _)| &**name == "b")
                    .unwrap()
                    .1
                    .into_base()
            })
            .collect::<Vec<_>>()
    };
    let actual = output(flat);
    assert_eq!(actual.len(), 3);
    for (v, reference) in actual.into_iter().zip(output(scoped)) {
        assert!(reference.norm() > 0.001 && (v - reference).norm() < 1e-12);
    }
    for (from, to, message) in [
        ("Ls lp", "Lx", "expected Kname"),
        ("Ls lp", "Lmissing lp", "no inductor Lmissing"),
        ("Ls lp", "Ls ls", "cannot couple to itself"),
        ("Ks lY LX", "Ks Lp Ls", "already coupled"),
        ("Ks lY LX", "kp lY LX", "duplicate element name"),
    ] {
        let err = parse_nonlinear(&flat.replace(from, to))
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains(message), "{err}");
    }
}

#[test]
fn overlapping_pairs_still_require_group_passivity() {
    let source = "* pair overlap\nL1 a 0 1u\nL2 b 0 1u\nL3 c 0 1u\nK1 L2 L1 0.9\nK2 L3 L2 0.9\n";
    assert!(parse_nonlinear(source).is_err());
    parse_nonlinear(&source.replace("0.9", "0.6")).unwrap();
}
