//! Issue #605: KiCad `Sim.Device` NJFET/PJFET parts export as `J` cards with NJF/PJF models.

use electra_schematic::kicad::Document;

const LIB: &str = r#"
(symbol "QJ" (symbol "QJ_1_1"
  (pin passive line (at 0 2.54 270) (length 1) (name "D") (number "1"))
  (pin passive line (at -2.54 0 0) (length 1) (name "G") (number "2"))
  (pin passive line (at 0 -2.54 90) (length 1) (name "S") (number "3"))))
(symbol "QD" (symbol "QD_1_1"
  (pin passive line (at 0 2.54 270) (length 1) (name "~") (number "1"))
  (pin passive line (at -2.54 0 0) (length 1) (name "~") (number "2"))
  (pin passive line (at 0 -2.54 90) (length 1) (name "~") (number "3"))))
"#;

fn export(lib_id: &str, fields: &str) -> std::io::Result<String> {
    let mut props = String::new();
    for (name, text) in fields.split(';').filter_map(|f| f.split_once(':')) {
        props.push_str("(property \"");
        props.push_str(name);
        props.push_str("\" \"");
        props.push_str(text);
        props.push_str("\") ");
    }
    let body = format!(
        "(symbol (lib_id \"{lib_id}\") (at 10 10 0) (uuid \"J1\") (property \"Reference\" \"J1\") (property \"Value\" \"2N5457\") {props})\n(global_label \"d\" (at 10 7.46 0)) (global_label \"g\" (at 7.46 10 0)) (global_label \"GND\" (at 10 12.54 0))"
    );
    let text = [
        "(kicad_sch (version 20250114) (uuid \"root\") (lib_symbols ",
        LIB,
        ") ",
        &body,
        ")",
    ]
    .concat();
    Document::parse(&text)?
        .extract_schematic()?
        .to_spice_netlist()
}

#[test]
fn njfet_and_pjfet_export_as_j_cards() {
    let out = export(
        "QJ",
        "Sim.Device:NJFET;Sim.Type:SHICHMANHODGES;Sim.Pins:1=D 2=G 3=S;Sim.Params:vto=-2 beta=1m",
    )
    .unwrap();
    println!("{out}");
    assert!(out.contains("J1 d g 0 __J1\n"), "{out}");
    assert!(out.contains(".model __J1 NJF( vto=-2 beta=1m )"), "{out}");

    let out = export("QJ", "Sim.Device:PJFET;Sim.Params:vto=-2 beta=1m area=2").unwrap();
    println!("{out}");
    assert!(out.contains("J1 d g 0 __J1 area=2\n"), "{out}");
    assert!(out.contains(".model __J1 PJF( vto=-2 beta=1m )"), "{out}");
}

#[test]
fn sim_pins_permutation_orders_drain_gate_source() {
    // Pin 1 is the source, pin 2 the drain, pin 3 the gate.
    let out = export(
        "QD",
        "Sim.Device:NJFET;Sim.Pins:1=S 2=D 3=G;Sim.Params:vto=-2",
    )
    .unwrap();
    println!("{out}");
    assert!(out.contains("J1 g 0 d __J1\n"), "{out}");
}

#[test]
fn numbered_sim_pins_count_model_pins() {
    let out = export("QD", "Sim.Device:NJFET;Sim.Pins:1=3 2=1 3=2").unwrap();
    println!("{out}");
    assert!(out.contains("J1 g 0 d __J1\n"), "{out}");
}

#[test]
fn parker_skellern_jfets_are_refused_by_name() {
    let err = export("QJ", "Sim.Device:NJFET;Sim.Type:PARKERSKELLERN").unwrap_err();
    assert!(err.to_string().contains("PARKERSKELLERN"), "{err}");
}
