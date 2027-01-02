//! `.if`, `.elseif`, `.else` and `.endif`. Voltages are those of a divider of 1 kΩ and the chosen
//! resistance at 4 V. ngspice 42 gives the same ones where it is named.
use electra_circuit::{looks_nonlinear, nonlinear::NewtonOptions, parse_nonlinear};

fn volts(body: &str) -> Result<f64, String> {
    let deck = format!("* t\nV1 1 0 4\nR1 1 2 1k\n{body}\n.op\n.end\n");
    assert!(looks_nonlinear(&deck));
    let deck = parse_nonlinear(&deck).map_err(|error| error.to_string())?;
    let point = deck.operating_point(NewtonOptions::default()).unwrap();
    let found = point.volts.iter().find(|(name, _)| &**name == "2");
    Ok(found.unwrap().1.into_base())
}

#[track_caller]
fn divides(body: &str, kilohms: f64) {
    let (got, want) = (volts(body).unwrap(), 4. * kilohms / (1. + kilohms));
    assert!((got - want).abs() < 1e-7, "{got} {want}");
}

#[track_caller]
fn fails(body: &str, line: usize, message: &str) {
    let error = volts(body).unwrap_err();
    assert!(error.contains(message), "{error}");
    assert!(error.contains(&format!("line {line}")), "{error}");
}

/// As ngspice.
#[test]
fn one_branch_is_in_the_deck() {
    for (a, kilohms) in [(1, 1.), (2, 3.), (3, 9.)] {
        let body = format!(
            ".if (a==1)\nR2 2 0 1k\n.elseif (a==2)\nR2 2 0 3k\n.else\nR2 2 0 9k\n.endif\n.param a={a}"
        );
        divides(&body, kilohms);
        divides(&body.replace(".elseif (", ".else if ("), kilohms);
        divides(
            &body
                .replace(".if (", ".IF(")
                .replace(".elseif (", ".ElseIf("),
            kilohms,
        );
    }
}

/// As ngspice.
#[test]
fn they_can_be_within_each_other() {
    for (a, b, kilohms) in [(2, 1, 3.), (2, 0, 1.), (0, 1, 9.), (0, 0, 9.)] {
        divides(
            &format!(
                ".param a={a} b={b}\n.if (a==2)\n.if (b==1)\nR2 2 0 3k\n.else\nR2 2 0 1k\n.endif\n\
                 .else\n.if (b<5)\nR2 2 0 9k\n.endif\n.endif"
            ),
            kilohms,
        );
    }
}

/// As ngspice.
#[test]
fn each_instance_has_its_own_branch() {
    let sub = ".subckt s x y a=1\n.if (a==2)\nR2 x y 3k\n.else\nR2 x y 1k\n.endif\n.ends";
    divides(&format!("{sub}\nX1 2 0 s a=2"), 3.);
    divides(&format!("{sub}\nX1 2 0 s"), 1.);
    divides(&format!("{sub}\nX1 2 0 s a=2\nX2 2 0 s a=1"), 0.75);
    // A parameter of the deck, which the subcircuit does not have.
    divides(
        ".param k=2\n.subckt s x y\n.if (k==2)\nR2 x y 3k\n.endif\n.ends\nX1 2 0 s",
        3.,
    );
}

/// ngspice takes the definition of a branch that it does not choose too.
#[test]
fn a_branch_has_its_own_parameters() {
    for (a, kilohms) in [(1, 1.), (2, 3.)] {
        divides(
            &format!(".param a={a}\n.param r=1k\n.if (a==2)\n.param r=3k\n.endif\nR2 2 0 {{r}}"),
            kilohms,
        );
    }
    // The next condition uses it.
    divides(
        ".param a=1\n.if (a==1)\n.param b=7\n.endif\n.if (b==7)\nR2 2 0 3k\n.endif",
        3.,
    );
}

#[test]
fn a_branch_has_its_own_models_subcircuits_and_functions_of_the_deck() {
    for (a, kilohms) in [(1, 3.), (2, 1.)] {
        divides(
            &format!(
                ".param a={a}\n.func f(x) {{2*x}}\n.if (f(a)==2)\n.subckt s x y\nR2 x y 3k\n.ends\n\
                 .else\n.subckt s x y\nR2 x y 1k\n.ends\n.endif\nX1 2 0 s"
            ),
            kilohms,
        );
    }
    for (a, off) in [(1, true), (2, false)] {
        let body = format!(
            ".param a={a}\n.if (a==1)\n.model d1 d(is=1e-30)\n.else\n.model d1 d(is=1e-9)\n.endif\n\
             D1 2 0 d1\nR2 2 0 1k"
        );
        assert_eq!(volts(&body).unwrap() > 1., off);
    }
}

#[test]
fn wrong_conditionals_have_an_error() {
    let r = "R2 2 0 1k";
    fails(&format!("{r}\n.if (1)"), 5, "unterminated .if");
    fails(&format!("{r}\n.else\n.endif"), 5, "there is no .if before");
    fails(&format!("{r}\n.endif"), 5, "there is no .if before");
    fails(&format!("{r}\n.if\n.endif"), 5, "a condition is missing");
    fails(
        &format!("{r}\n.if (q==1)\n.endif"),
        5,
        "unknown parameter 'q'",
    );
    fails(
        &format!("{r}\n.if (0)\n.else\n.elseif (1)\n.endif"),
        7,
        "only .endif can follow .else",
    );
    fails(
        &format!("{r}\n.param a=1\n.if (a==1)\n.param a=2\n.endif"),
        6,
        "changes the value of this condition",
    );
    fails(
        &format!("{r}\n.if (1)\n.func f(x) {{x}}\n.endif"),
        6,
        ".func cannot be in a branch",
    );
    fails(
        &format!("{r}\n.subckt s a\n.if (1)\n.subckt t b\n.ends\n.endif\n.ends"),
        7,
        "cannot be in a branch of .if",
    );
}

#[test]
fn a_control_block_can_change_the_branch() {
    let deck = "* t\n.param a=1\nV1 1 0 4\nR1 1 2 1k\n.if (a==1)\nR2 2 0 1k\n.else\nR2 2 0 3k\n.endif\n\
                .control\nop\nprint v(2)\nalterparam a = 2\nop\nprint v(2)\n.endc\n.end\n";
    let text = electra_circuit::run_control(deck).unwrap().text();
    let values: Vec<f64> = text
        .split(|c: char| c.is_whitespace() || c == '=')
        .filter_map(|word| word.parse().ok())
        .collect();
    assert_eq!(values.len(), 2, "{text}");
    assert!(
        (values[0] - 2.).abs() < 1e-6 && (values[1] - 3.).abs() < 1e-6,
        "{text}"
    );
}

/// A branch can define a parameter again that a condition before has read, if it still holds.
#[test]
fn a_later_branch_can_define_a_parameter_again() {
    divides(
        ".param a=1\n.if (a>0)\nR2 2 0 {a*1k}\n.endif\n.if (a==1)\n.endif\n.if (1)\n.param b=2\n.endif",
        1.,
    );
    divides(
        ".param a=1\n.if (a>0)\nR2 2 0 {a*1k}\n.endif\n.if (1)\n.param a=3\n.endif\n.if (a==3)\n\
         R3 2 3 1k\n.endif\nR4 3 0 1e12",
        3.,
    );
    // The name is that of the deck until the branch defines it.
    divides(
        ".param k=2\n.subckt s x y\n.if (k>0)\n.param k=3\n.endif\nR2 x y {k*1k}\n.ends\nX1 2 0 s",
        3.,
    );
}
