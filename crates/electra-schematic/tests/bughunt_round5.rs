//! Regression tests for Bug Hunt Round 5 findings in `electra-schematic` (#345).

use electra_schematic::kicad::Document;

/// R5-10 (#345): `ExtractedSchematic::to_spice_netlist_with` must not short an unconnected
/// `SUBCKT` port onto an existing schematic net named `NC_1` / `nc_1`.
#[test]
fn r5_10_unconnected_subckt_port_does_not_collide_with_existing_nc_net() {
    let sch = r#"(kicad_sch (version 20250114) (uuid "root")
      (lib_symbols
        (symbol "R" (symbol "R_1_1"
          (pin passive line (at 0 2.54 270) (length 1) (name "~") (number "1"))
          (pin passive line (at 0 -2.54 90) (length 1) (name "~") (number "2"))))
        (symbol "U3" (symbol "U3_1_1"
          (pin passive line (at -2.54 0 0) (length 1) (name "IN") (number "1"))
          (pin passive line (at 2.54 0 180) (length 1) (name "OUT") (number "2"))
          (pin passive line (at 0 -2.54 90) (length 1) (name "AUX") (number "3")))))
      (symbol (lib_id "R") (at 10 10 0) (uuid "r1")
        (property "Reference" "R1") (property "Value" "1k"))
      (label "nc_1" (at 10 7.46 0))
      (label "GND" (at 10 12.54 0))
      (symbol (lib_id "U3") (at 30 10 0) (uuid "u1")
        (property "Reference" "U1") (property "Value" "MYBLK")
        (property "Sim.Device" "SUBCKT")
        (property "Sim.Library" "blk.lib")
        (property "Sim.Name" "MYBLK")
        (property "Sim.Pins" "1=IN 2=OUT"))
      (label "VIN" (at 27.46 10 0))
      (label "VOUT" (at 32.54 10 0))
    )"#;
    let extracted = Document::parse(sch).unwrap().extract_schematic().unwrap();
    let spice = extracted
        .to_spice_netlist_with(&mut |_| {
            Ok(".subckt MYBLK IN OUT AUX\nR1 IN OUT 1k\nR2 AUX 0 1k\n.ends\n".into())
        })
        .unwrap();

    // Find the XU1 card and verify its unconnected 3rd port is NOT `NC_1` (case-insensitively),
    // because `nc_1` is already used by R1!
    let xu_line = spice
        .lines()
        .find(|l| l.starts_with("XU1 ") || l.starts_with("xU1 "))
        .unwrap_or_else(|| panic!("missing XU1 card in:\n{spice}"));
    let tokens: Vec<&str> = xu_line.split_whitespace().collect();
    assert_eq!(
        tokens.len(),
        5,
        "expected XU1 <in> <out> <aux> MYBLK, got: {xu_line}"
    );
    let aux_node = tokens[3];
    assert!(
        !aux_node.eq_ignore_ascii_case("nc_1"),
        "unconnected subckt port '{aux_node}' collided with live net 'nc_1' in:\n{spice}"
    );
    assert_eq!(aux_node, "NC_2");
}
