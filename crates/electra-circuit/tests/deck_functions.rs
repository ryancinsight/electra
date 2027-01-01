//! `.func` and `.global`.
use electra_circuit::nonlinear::NewtonOptions;
use electra_circuit::{looks_nonlinear, parse_nonlinear};

fn volts(deck: &str, node: &str) -> f64 {
    let deck = parse_nonlinear(deck).unwrap_or_else(|error| panic!("{deck}: {error}"));
    let point = deck.operating_point(NewtonOptions::default()).unwrap();
    let found = point
        .volts
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case(node));
    found.unwrap().1.into_base()
}

#[test]
fn functions_stand_for_their_expressions() {
    let head = "* functions\n.func twice(x) {2*x}\n.func Sum(a, b) = 'a+b'\n.func pi2() {6.5}\n\
                .func both(x,y) {sum(twice(x),twice(y))}\n.func half(n) {V(n)/2}\n\
                .func gate(x) {table(x,0,0,1,10)}\n.param r={twice(500)}\nV1 a 0 4\nR9 a 0 1\n";
    for (card, want) in [
        ("I1 0 out 1m\nR1 out 0 {r}", 1.),
        ("I1 0 out 1m\nR1 out 0 {sum(r, twice(1k))}", 3.),
        ("I1 0 out 1m\nR1 out 0 {twice(1+2)*100}", 0.6),
        ("I1 0 out 1m\nR1 out 0 {both(100, 50)}", 0.3),
        ("I1 0 out {pi2()}\nR1 out 0 2", 13.),
        ("B1 out 0 V=half(a)+twice(V(a)-1)\nR1 out 0 1", 8.),
        ("E1 out 0 VALUE={gate(V(a)/8)}\nR1 out 0 1", 5.),
        (
            "X1 out a part\n.subckt part p q\nB1 p 0 V=half(q)*3\nR1 p 0 1\n.ends",
            6.,
        ),
    ] {
        let found = volts(&format!("{head}{card}\n.end"), "out");
        assert!((found - want).abs() < 1e-9, "{card}: {found} {want}");
    }
}

#[test]
fn wrong_functions_are_refused() {
    for cards in [
        ".func f(x) {f(x)}\nR1 a 0 {f(1)}",
        ".func f(x) {2*x}\n.func F(y) {3*y}\nR1 a 0 1",
        ".func f(x) {2*x}\nR1 a 0 {f(1,2)}",
        ".func f(x {2*x}\nR1 a 0 1",
        ".func f(x)\nR1 a 0 1",
        ".func v(x) {2*x}\nR1 a 0 1",
        ".func f(1) {2}\nR1 a 0 1",
        ".func f(x,y) {x-y}\nR1 a 0 {f(,1)}",
    ] {
        let error = parse_nonlinear(&format!("* wrong\nV1 a 0 1\n{cards}\n.end")).err();
        let error = error.unwrap_or_else(|| panic!("{cards}")).to_string();
        assert!(
            error.contains("line 3") || error.contains("line 4"),
            "{error}"
        );
    }
}

#[test]
fn global_nodes_reach_into_subcircuits() {
    let deck = "* global\n.global VDD vss\nV1 vdd 0 6\nV2 vss 0 -2\nX1 out half\n\
                .subckt half p\nR1 VDD p 1k\nR2 p VSS 1k\nX2 p load\n.ends\n\
                .subckt load vdd\nR1 vdd 0 1g\n.ends\n.end";
    // The port of `load` has the name of a global node and stays a port.
    assert!((volts(deck, "out") - 2.).abs() < 1e-5);
}

#[test]
fn these_cards_need_the_full_reader() {
    for card in [
        ".func f(x) {x}",
        ".global vdd",
        "R1 a 0 1k M=2",
        "E1 b 0 TABLE {V(a)} = (0,0) (1,1)",
    ] {
        assert!(
            looks_nonlinear(&format!("* kind\nV1 a 0 1\n{card}\n.end")),
            "{card}"
        );
    }
    assert!(!looks_nonlinear("* kind\nV1 a 0 1V\nR1 a 0 1kOhm\n.end"));
}

#[test]
fn a_function_of_a_subcircuit_stays_there() {
    let deck = "* scopes\n.func g(x) {x}\nB1 p 0 V=max(1,2)+g(0)\nR1 p 0 1\nX1 q one\nX2 r two\n\
                .subckt one a\n.func max(x,y) {x+y}\n.func g(x) {10*x}\nB1 a 0 V=max(1,2)+g(1)\n\
                R1 a 0 1\n.ends\n.subckt two a\n.func g(x) {20*x}\nB1 a 0 V=max(1,2)+g(1)\n\
                R1 a 0 1\n.ends\n.end";
    for (node, want) in [("p", 2.), ("q", 13.), ("r", 22.)] {
        let found = volts(deck, node);
        assert!((found - want).abs() < 1e-9, "{node}: {found} {want}");
    }
}

#[test]
fn growing_functions_end_with_an_error() {
    for body in ["f{k}(x+x)", "f{k}(x)+f{k}(x)"] {
        let mut deck = "* growth\nV1 a 0 1\n.func f0(x) {x}\n".to_owned();
        for k in 0..31 {
            let body = body.replace("{k}", &k.to_string());
            deck += &format!(".func f{}(x) {{{body}}}\n", k + 1);
        }
        deck += "R1 a 0 {f31(1)}\n.end";
        let error = parse_nonlinear(&deck).err().expect(body).to_string();
        assert!(error.contains("too long"), "{error}");
    }
}

#[test]
fn a_port_can_hold_any_letter() {
    let deck =
        "* port\nV1 a 0 1\nX1 a cell\n.subckt cell ptable\u{e9}\nR1 ptable\u{e9} 0 1\n.ends\n.end";
    assert!((volts(deck, "a") - 1.).abs() < 1e-9);
}

#[test]
fn endless_nesting_is_refused() {
    let deck = format!("* deep\nV1 a 0 1\n{}", ".subckt s a\n".repeat(20_000));
    let error = parse_nonlinear(&deck).err().unwrap().to_string();
    assert!(error.contains("within each other"), "{error}");
}
