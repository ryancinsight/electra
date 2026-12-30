//! Regression tests for Bug Hunt Round 4 (#326-#332).

use aequitas::systems::si::quantities::{
    Capacitance, ElectricPotential, ElectricalImpedance, Time,
};
use electra_circuit::{
    nonlinear::{NewtonOptions, NonlinearCircuit},
    parse, parse_nonlinear,
    transient::{
        Instant, ModeError,
        circuit::{
            CircuitError, GROUND, SwitchedNetlist,
            qualify::{Campaign, Fault, GateDriver, Protection, Timeline, Window, Wiring},
        },
    },
};

fn dc_v_nonlinear(deck: &str, node: &str) -> f64 {
    let parsed = parse_nonlinear(deck).expect("parse_nonlinear");
    let net = parsed.build().expect("build");
    let sol = net
        .operating_point(NewtonOptions::default())
        .expect("operating_point");
    sol.voltage(node).expect("voltage").into_base()
}

fn dc_v_linear(deck: &str, node: &str) -> f64 {
    let lin = parse(deck).expect("parse");
    let net = NonlinearCircuit::new(lin);
    let sol = net.operating_point(NewtonOptions::default()).expect("dc");
    sol.voltage(node).expect("voltage").into_base()
}

#[test]
fn issue_326_parse_nonlinear_spaced_quantities_in_expr_and_param() {
    // Braced expression with spaced units and `.param r = 10 kOhm`.
    let deck = "\
* Spaced quantity literals in nonlinear deck
.param r = 10 kOhm
V1 in 0 15V
R1 in out {10 kOhm + 5 kOhm}
R2 out 0 {r}
.end
";
    // Voltage divider: 15 V * 10k / (15k + 10k) = 6.0 V.
    let vout = dc_v_nonlinear(deck, "out");
    assert!((vout - 6.0).abs() < 1e-6, "got {vout}");

    // Standalone base units `F` and `m` after a space must NOT be mis-scaled as femto/milli.
    let deck_base_units = "\
* Spaced standalone base units F and m
.param c = 10 F
.param l = 10 m
V1 in 0 {10 F + 5 F}
R1 in mid {c}
R2 mid 0 {l}
.end
";
    // V1 = 15 V, R1 = 10 Ohm, R2 = 10 Ohm => V(mid) = 7.5 V.
    let vmid = dc_v_nonlinear(deck_base_units, "mid");
    assert!((vmid - 7.5).abs() < 1e-6, "got {vmid}");

    // Negative spaced quantity in `.param`.
    let deck_neg = "\
* Negative spaced unit
.param v = -10 mV
V1 out 0 {v}
R1 out 0 1k
.end
";
    let vout = dc_v_nonlinear(deck_neg, "out");
    assert!((vout - (-0.01)).abs() < 1e-9, "got {vout}");
}

#[test]
fn issue_327_subcircuit_overrides_allow_spaces_around_equals_and_parens() {
    let deck = "\
* Subcircuit override spacing and parenthesized expressions
.param base = 10kOhm
.subckt div a b params: r=1kOhm
R1 a b {r}
.ends
V1 in 0 10V
X1 in mid div r = 20 kOhm
X2 mid 0 div params: r = (2 * 10kOhm)
.end
";
    // X1 = 20 kOhm, X2 = 20 kOhm => V(mid) = 5.0 V.
    let vmid = dc_v_linear(deck, "mid");
    assert!((vmid - 5.0).abs() < 1e-6, "got {vmid}");

    // Parenthesized expression with spaced units and no `params:` keyword.
    let deck2 = "\
* Parenthesized override without params:
.subckt div a b params: r=1kOhm
R1 a b {r}
.ends
V1 in 0 12V
X1 in mid div r=(2 * 10 kOhm)
X2 mid 0 div r = (10 kOhm)
.end
";
    // 12 V * 10k / (20k + 10k) = 4.0 V.
    let vmid2 = dc_v_linear(deck2, "mid");
    assert!((vmid2 - 4.0).abs() < 1e-6, "got {vmid2}");

    // Parity in `parse_nonlinear()`: `.subckt` defaults and `X` instance overrides with
    // spaces around `=`, spaced units, and parenthesized expressions.
    let deck_nl = "\
* Nonlinear subcircuit overrides with spaced units and parens
D1 dnode 0 DM
.model DM D(IS=1e-14)
.subckt div p q params: r = 10 kOhm
R1 p q {r}
.ends
V1 in 0 12V
X1 in mid div r = 20 kOhm
X2 mid 0 div r=(2 * 5 kOhm)
R3 in dnode 1k
.end
";
    let vmid_nl = dc_v_nonlinear(deck_nl, "mid");
    assert!((vmid_nl - 4.0).abs() < 1e-6, "got {vmid_nl}");
}

#[test]
fn issue_328_nan_is_never_swallowed_in_linear_or_nonlinear_expressions() {
    let bad_exprs = [
        "min(pow(-2, 0.5), 1)",
        "max(asin(2), 0)",
        "acos(-2) > 0",
        "!(pow(-2, 0.5))",
        "pow(-2, 0.5) ? 1 : 2",
        "pow(-2, 0.5) != 0",
        "pow(-2, 0.5) && 1",
        "0 || asin(2)",
        "min(exp(1000) - exp(1000), 1)",
    ];

    for expr in bad_exprs {
        let nl = format!("* NaN check\n.param x = {{{expr}}}\nV1 a 0 1V\nR1 a 0 1k\n.end\n");
        assert!(
            parse_nonlinear(&nl).is_err(),
            "parse_nonlinear unexpectedly accepted NaN-swallowing expr: {expr}"
        );

        let lin =
            format!("* Linear NaN check\n.param x = {{{expr}}}\nV1 a 0 1V\nR1 a 0 1kOhm\n.end\n");
        assert!(
            parse(&lin).is_err(),
            "parse unexpectedly accepted NaN-swallowing expr: {expr}"
        );
    }

    // Dead branch in ternary must still short-circuit cleanly.
    let ok_nl = "* Short-circuit\n.param x = {0 ? pow(-2, 0.5) : 2}\nV1 a 0 {x}\nR1 a 0 1k\n.end\n";
    assert!((dc_v_nonlinear(ok_nl, "a") - 2.0).abs() < 1e-9);
    let ok_lin =
        "* Short-circuit\n.param x = {0 ? pow(-2, 0.5) : 2}\nV1 a 0 {x * 1V}\nR1 a 0 1kOhm\n.end\n";
    assert!((dc_v_linear(ok_lin, "a") - 2.0).abs() < 1e-9);
}

#[test]
fn issue_329_expr_number_preserves_cm_centi_prefix() {
    let deck = "\
* cm centi-prefix in nonlinear deck
.param len = 10cm
V1 out 0 {len + 5cm}
R1 out 0 1k
.end
";
    // 10 cm + 5 cm = 0.15 m (must NOT be 15.0!).
    let vout = dc_v_nonlinear(deck, "out");
    assert!((vout - 0.15).abs() < 1e-12, "got {vout}");
}

#[test]
fn issue_330_linear_param_accepts_unary_signs_and_not_on_identifiers() {
    let deck = "\
* Unary -v1, +v1, !flag in linear .param
.param v1 = 5V
.param v2 = -v1
.param v3 = +v1
.param zero = 0x
.param one = !zero
V1 a 0 {v2}
R1 a 0 1kOhm
V2 b 0 {v3}
R2 b 0 1kOhm
V3 c 0 {one * 3V}
R3 c 0 1kOhm
.end
";
    let lin = parse(deck).expect("parse");
    let net = NonlinearCircuit::new(lin);
    let sol = net.operating_point(NewtonOptions::default()).expect("dc");
    assert!((sol.voltage("a").unwrap().into_base() - (-5.0)).abs() < 1e-9);
    assert!((sol.voltage("b").unwrap().into_base() - 5.0).abs() < 1e-9);
    assert!((sol.voltage("c").unwrap().into_base() - 3.0).abs() < 1e-9);

    // Bare untyped negative numeric literal must STILL be rejected as needing a unit.
    let bad = "* Untyped negative\n.param r = -5\nV1 a 0 1V\nR1 a 0 1kOhm\n.end\n";
    assert!(parse(bad).is_err());
}

#[test]
fn issue_331_timeline_tight_reports_unconditional_zero_switch_shorts() {
    let mut net = SwitchedNetlist::new();
    let vcc = net.node();
    net.voltage(vcc, GROUND, ElectricPotential::from_base(12.0))
        .unwrap();
    // Forward diode directly from 12 V supply to ground => unconditional 0-switch short.
    net.diode(
        vcc,
        GROUND,
        ElectricPotential::from_base(0.7),
        ElectricalImpedance::from_base(0.1),
    )
    .unwrap();
    let shorts = net.shorts(&Wiring::default());
    assert_eq!(shorts.len(), 1);
    assert!(shorts[0].closed.is_empty());

    let timeline = Timeline::new(&[]).unwrap();
    let driver = GateDriver {
        mismatch: Time::from_base(0.0),
        pulse: Time::from_base(1e-9),
    };
    let tight = timeline.tight(&shorts, &driver);
    assert_eq!(tight.len(), 1, "0-switch short must not be dropped");
    assert!(tight[0].short.closed.is_empty());
    assert!(tight[0].gap.into_base() <= 0.0);
}

#[test]
fn issue_332_campaign_rejects_invalid_edge_foreign_delay_switch_and_late_stop() {
    let mut net = SwitchedNetlist::new();
    let vcc = net.node();
    let out = net.node();
    net.voltage(vcc, GROUND, ElectricPotential::from_base(12.0))
        .unwrap();
    let sw = net
        .switch(vcc, out, ElectricalImpedance::from_base(1.0))
        .unwrap();
    net.resistor(out, GROUND, ElectricalImpedance::from_base(10.0))
        .unwrap();
    net.capacitor(out, GROUND, Capacitance::from_base(1e-6))
        .unwrap();

    let gates = Timeline::new(&[Window {
        switch: sw,
        on: Time::from_base(10e-9),
        off: Time::from_base(50e-9),
    }])
    .unwrap();

    let mut foreign_net = SwitchedNetlist::new();
    let fn0 = foreign_net.node();
    let _f0 = foreign_net
        .switch(fn0, GROUND, ElectricalImpedance::from_base(1.0))
        .unwrap();
    let foreign_sw = foreign_net
        .switch(fn0, GROUND, ElectricalImpedance::from_base(1.0))
        .unwrap();

    let rest = net.clone().prepare::<1>().unwrap().rest();
    let campaign = Campaign {
        net: &net,
        gates: &gates,
        devices: &[],
        protection: Protection::default(),
        step: Time::from_base(5e-9),
        length: Time::from_base(100e-9),
    };

    // Out-of-range Fault::Shift edge index.
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Shift {
                edge: 99,
                by: Time::from_base(1e-9),
            }]
        ),
        Err(CircuitError::Mode(ModeError::Interval))
    );

    // Non-finite Fault::Shift delta.
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Shift {
                edge: 0,
                by: Time::from_base(f64::NAN),
            }]
        ),
        Err(CircuitError::Mode(ModeError::Interval))
    );

    // Out-of-range Fault::Lost edge index.
    assert_eq!(
        campaign.run(rest, [Fault::Lost { edge: 99 }]),
        Err(CircuitError::Mode(ModeError::Interval))
    );

    // Foreign Switch in Fault::Delays.
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Delays(vec![(foreign_sw, Time::from_base(2e-9))])]
        ),
        Err(CircuitError::Connection)
    );

    // Non-finite delay in Fault::Delays.
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Delays(vec![(sw, Time::from_base(f64::INFINITY))])]
        ),
        Err(CircuitError::Mode(ModeError::Interval))
    );

    // Fault::Stop at or after campaign length.
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Stop {
                at: Instant::new(Time::from_base(100e-9)).unwrap(),
            }]
        ),
        Err(CircuitError::Mode(ModeError::Interval))
    );
    assert_eq!(
        campaign.run(
            rest,
            [Fault::Stop {
                at: Instant::new(Time::from_base(200e-9)).unwrap(),
            }]
        ),
        Err(CircuitError::Mode(ModeError::Interval))
    );
}
