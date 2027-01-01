//! What a circuit takes for granted.
use electra_circuit::nonlinear::Ideal;
use electra_circuit::parse_nonlinear;

const CARDS: &str = ".model sw SW VT=2 VH=-0.5\n.model mn NMOS VTO=1 KP=1m\n.model d D\n";

fn ideals(deck: &str) -> Vec<Ideal> {
    let deck = parse_nonlinear(&format!("* ideal\n{deck}\n{CARDS}.end")).unwrap();
    deck.build().unwrap().ideals()
}

fn strings(names: &[&str]) -> Vec<String> {
    names.iter().map(|&name| name.into()).collect()
}

fn timing(source: &str, devices: &[&str]) -> Ideal {
    Ideal::Timing {
        source: source.into(),
        devices: strings(devices),
    }
}

fn supply(source: &str, devices: &[&str]) -> Ideal {
    Ideal::Supply {
        source: source.into(),
        devices: strings(devices),
    }
}

const PULSES: &str = "V2 g 0 PULSE(0 5 0 1n 1n 50n 100n)\nV3 h 0 PULSE(0 5 50n 1n 1n 50n 100n)\n";

#[test]
fn ideal_drives_and_supplies_are_named() {
    let half_bridge = "V1 rail 0 5\nS1 rail out g 0 sw\nS2 out 0 h 0 sw\nR1 out 0 100\n";
    let alone = Ideal::Alone {
        sources: strings(&["V2", "V3"]),
    };
    let all = ideals(&format!("{half_bridge}{PULSES}"));
    let want = [
        timing("V2", &["S1"]),
        timing("V3", &["S2"]),
        alone.clone(),
        supply("V1", &["S1"]),
    ];
    assert_eq!(all, want);
    // Sources in a row, controlled ones and expressions hold a node as well.
    let all = ideals(
        "V1 a 0 5\nR9 a r 1\nM1 r g s 0 mn\nRS s 0 10\nVB b 0 1\nV2 c b PULSE(0 5 0 1n 1n 50n 100n)\n\
         E1 e 0 c 0 1\nB1 g 0 V=V(e)*2",
    );
    assert_eq!(all, [timing("V2", &["M1", "B1"])]);
    let all = ideals("V1 a 0 5\nR9 a r 1\nM1 r g 0 0 mn\nB1 g 0 V=5*sin(time*1e6)");
    assert_eq!(all, [timing("B1", &["M1"])]);
    // A constant bias is no timing signal.
    assert_eq!(ideals("V1 a 0 5\nR9 a r 1\nM1 r g 0 0 mn\nV2 g 0 3"), []);
}

#[test]
fn drivers_wires_and_supply_paths_remove_them() {
    let power = "V1 a 0 5\nL9 a r 1n\nS1 r out g1 0 sw\nS2 out 0 h1 0 sw\nR9 out 0 100\n";
    let wires = "R2 g g0 50\nL2 g0 g1 100n\nC2 g1 0 5p\nR3 h h0 50\nL3 h0 h1 100n\nC3 h1 0 5p\n";
    let plain = format!("{power}{PULSES}{wires}");
    let alone = Ideal::Alone {
        sources: strings(&["V2", "V3"]),
    };
    assert_eq!(ideals(&plain), [alone]);
    for coupling in ["K1 L2 L3 0.3", "C4 g1 h1 1p", "C4 g1 h 1p", "R4 g1 h1 1k"] {
        assert_eq!(ideals(&format!("{plain}{coupling}")), [], "{coupling}");
    }
    // A shared return path couples, too.
    let shared = plain
        .replace("C2 g1 0", "C2 g1 m")
        .replace("C3 h1 0", "C3 h1 m");
    assert_eq!(ideals(&format!("{shared}R5 m 0 1")), [], "shared");
    // Only one signal.
    let one = "V1 a 0 5\nR9 a r 1\nS1 r 0 g1 0 sw\nV2 g 0 PULSE(0 5 0 1n 1n 50n 100n)\nR2 g g1 50\nC2 g1 0 5p";
    assert_eq!(ideals(one), []);
}

/// Controls refer to the node that they drive against, not always to the reference.
#[test]
fn floating_drives_are_found() {
    let high = "V1 rail 0 5\nV2 g sw PULSE(0 5 0 1n 1n 50n 100n)\nR1 sw 0 100\n";
    let want = [timing("V2", &["S1"]), supply("V1", &["S1"])];
    assert_eq!(ideals(&format!("{high}S1 rail sw g sw sw")), want);
    let want = [timing("V2", &["M1"]), supply("V1", &["M1"])];
    assert_eq!(ideals(&format!("{high}M1 rail g sw sw mn")), want);
}

/// A line is an impedance, and the stand-in for it at rest is no source.
#[test]
fn lines_separate_sources_from_devices() {
    let deck = "V1 a 0 5\nT1 a 0 r 0 Z0=50 TD=10n\nR1 r o 1\nS1 o 0 g1 0 sw\n\
                V2 g 0 PULSE(0 5 0 1n 1n 50n 100n)\nT2 g 0 g1 0 Z0=50 TD=10n\nR2 g1 0 50";
    assert_eq!(ideals(deck), []);
}

/// What lies inside a device or only measures a current does not hide or take the name of a
/// source, and the power nodes of a switch are no controls.
#[test]
fn models_and_meters_keep_the_findings() {
    let gate = "V2 g 0 PULSE(0 5 0 1n 1n 50n 100n)\n";
    let want = [timing("V2", &["M1"]), supply("V1", &["M1"])];
    let deck = format!(
        "V1 a 0 5\nVA a d 0\nM1 d g s 0 mr\nR1 s 0 1\n.model mr NMOS VTO=1 RD=1m RS=1m\n{gate}"
    );
    assert_eq!(ideals(&deck), want);
    let wire = "R2 g g1 50\nC2 g1 0 5p\n";
    let ramp = format!("V1 in 0 PWL(0 0 1u 5)\nS1 in o g1 0 sw\nR1 o 0 10\n{gate}{wire}");
    assert_eq!(ideals(&ramp), [supply("V1", &["S1"])]);
    let behind = ramp.replace("S1 in", "L1 in in1 1n\nS1 in1");
    assert_eq!(ideals(&behind), []);
}

/// Every way from one signal to the control of another counts.
#[test]
fn couplings_of_all_kinds_join_signals() {
    let power = "V1 a 0 5\nL9 a r 1n\nS1 r out g1 0 sw\nS2 out 0 h1 0 sw\nR9 out 0 100\n";
    let wires = "R2 g g1 50\nC2 g1 0 5p\nR3 h h1 50\nC3 h1 0 5p\n";
    let plain = format!("{power}{PULSES}{wires}");
    assert_eq!(ideals(&plain).len(), 1);
    for coupling in [
        "D1 g1 h1 d",
        "G1 h1 0 g1 0 1m",
        "B1 h1 0 I=V(g1)*1m",
        "C4 out h1 1p",
        "VM g1 m 0\nF1 h1 0 VM 1m\nR4 m 0 1k",
        "S3 g1 h1 r 0 sw",
    ] {
        assert_eq!(ideals(&format!("{plain}{coupling}")), [], "{coupling}");
    }
    let shared = plain
        .replace("C2 g1 0", "C2 g1 m1")
        .replace("C3 h1 0", "C3 h1 m2");
    assert_eq!(
        ideals(&format!("{shared}VA m1 m 0\nVB m2 m 0\nR5 m 0 1")),
        []
    );
}
