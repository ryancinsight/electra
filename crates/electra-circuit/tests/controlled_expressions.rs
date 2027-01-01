//! `VALUE`, `TABLE` and `POLY` of controlled sources, and `table` in expressions.
use electra_circuit::nonlinear::NewtonOptions;
use electra_circuit::parse_nonlinear;

/// Voltage of `out`, which has 1 Ω to the reference, with 2 V at `a` and 3 V at `b`.
fn out(card: &str) -> Result<f64, String> {
    let deck = format!(
        "* source\n.param k=2 half=0.5\n.func pair(x) {{2*x}}\nV1 a 0 2\nV2 b 0 3\nR1 a 0 1\nR2 b 0 1\n{card}\n\
         R3 out 0 1\n.subckt twice p q c\nE1 p q VALUE={{2*V(c)+V(p,q)*0}}\n.ends\n.end"
    );
    let deck = parse_nonlinear(&deck).map_err(|error| error.to_string())?;
    let point = deck.operating_point(NewtonOptions::default());
    let point = point.map_err(|error| error.to_string())?;
    let found = point.volts.iter().find(|(name, _)| &**name == "out");
    Ok(found.unwrap().1.into_base())
}

#[test]
fn expressions_drive_controlled_sources() {
    for (card, want) in [
        ("E1 out 0 VALUE={V(a)*V(b)*k}", 12.),
        ("E1 out 0 value = { V(a) + 1 }", 3.),
        ("E1 out 0 VOL='V(a)^2'", 4.),
        ("G1 0 out VALUE {V(a,b)}", -1.),
        ("G1 0 out CUR={V(b)*half}", 1.5),
        // The current of V1 flows through R1 alone, out of its positive node.
        ("E1 out 0 VALUE={I(V1)}", -2.),
        ("E1 out 0 TABLE {V(a)} = (0,0) (1,10) (3,20)", 15.),
        ("E1 out 0 TABLE={V(a)*k} (0, 0) (1, 10)", 10.),
        ("G1 0 out TABLE {V(a)} = (5,7),(6,8)", 7.),
        ("B1 out 0 V=table(V(b), -1, 1, 4, {k*13})", 21.),
        ("B1 out 0 V=table(1, 0, 0, 2, 4)", 2.),
        ("E1 out 0 POLY(1) a 0 5", 10.),
        ("E1 out 0 POLY(1) a 0 1 2 3", 17.),
        // 1 + 2x + 3y + 4x² + 5xy + 6y² + 7x³ + 8x²y + 9xy² + 10y³
        ("E1 out 0 POLY(2) (a,0) (b,0) 1 2 3 4 5 6 7 8 9 10", 698.),
        ("G1 0 out POLY(2) a 0 b 0 0 1 1", 5.),
        ("H1 out 0 POLY(1) V1 0 3", -6.),
        ("F1 0 out POLY(2) V1 V2 0 1 1", -5.),
        ("X1 out 0 b twice", 6.),
        ("E1 out 0 a b 4", -4.),
        ("E1 out 0 POLY(1) a 0 0 {k * 2}", 8.),
        ("E1 out 0 POLY(1) (a 0) 0 {k*(1+1)}", 8.),
        ("E1 out 0 TABLE {V(a)} = (0,0) ({k + 2}, 8)", 4.),
        ("E1 out 0 TABLE {V(a)} = (0,0),({2*(k-1)},8)", 8.),
        ("E1 out 0 TABLE {V(a)} = (0,0)({pair(1)},8)", 8.),
    ] {
        let found = out(card).unwrap_or_else(|error| panic!("{card}: {error}"));
        assert!((found - want).abs() < 1e-6, "{card}: {found} {want}");
    }
}

#[test]
fn a_table_has_corners_and_level_ends() {
    let at = |volts: f64| {
        let deck = format!(
            "* table\nV1 a 0 {volts}\nB1 out 0 V=table(V(a), 0, 0, 1, 10, 3, 20)\nR1 out 0 1\n.end"
        );
        let deck = parse_nonlinear(&deck).unwrap();
        let point = deck.operating_point(NewtonOptions::default()).unwrap();
        let found = point.volts.iter().find(|(name, _)| &**name == "out");
        found.unwrap().1.into_base()
    };
    for (volts, want) in [
        (-9., 0.),
        (0., 0.),
        (0.25, 2.5),
        (1., 10.),
        (2., 15.),
        (3., 20.),
        (9., 20.),
    ] {
        assert!((at(volts) - want).abs() < 1e-9, "{volts}");
    }
}

#[test]
fn wrong_forms_are_refused() {
    let long = format!("E1 out 0 POLY(1) a 0{}", " 0".repeat(20_000));
    for card in [
        long.as_str(),
        "E1 out 0 V=V(a)",
        "G1 out 0 V=V(a)",
        "E1 out 0 I=V(a)",
        "E1 out 0 LAPLACE {V(a)} {1/(1+s)}",
        "E1 out 0 FREQ {V(a)} = (1,0,0)",
        "E1 out 0 TABLE {V(a)}",
        "E1 out 0 TABLE {V(a)} = (0,0) (0,1)",
        "E1 out 0 TABLE {V(a)} = (0,0) (1)",
        "B1 out 0 V=table(V(a), 0, V(b))",
        "E1 out 0 POLY(2) a 0 b",
        "E1 out 0 POLY(0) 1",
        "E1 out 0 VALUE={V(a)",
        "E1 out 0 TABLE {V(a)} = (0,0) (1,5)*(2)",
        "E1 out 0 POLY(1) a 0 0 1)*(2",
        "E1 out 0 POLY(1) 0)+V(a 0 0 1",
        "E1 out 0 VALUE={V(a)} 3",
        "F1 out 0 VALUE={V(a)}",
    ] {
        let error = out(card).expect_err(card);
        assert!(error.contains("line 8"), "{card}: {error}");
    }
}

#[test]
fn nodes_and_sources_may_have_the_name_of_a_form() {
    for (cards, want) in [
        ("V1 value 0 2\nE1 out 0 value 0 3", 6.),
        (
            "value 1 0 5\nR9 1 0 1k\nF1 0 out value {2+1}\nR8 out 0 1k",
            -15e-3 * 1e3 / 1001.,
        ),
        ("vol 1 0 5\nR9 1 0 1k\nH1 out 0 vol {100+100}", -1.),
        ("V1 V=x 0 2\nE1 out 0 V=x 0 3", 6.),
    ] {
        let deck = format!("* names\n{cards}\nR1 out 0 1\n.end");
        let deck = parse_nonlinear(&deck).unwrap_or_else(|error| panic!("{cards}: {error}"));
        let point = deck.operating_point(NewtonOptions::default()).unwrap();
        let found = point.volts.iter().find(|(name, _)| &**name == "out");
        let found = found.unwrap().1.into_base();
        assert!((found - want).abs() < 1e-9, "{cards}: {found} {want}");
    }
}
