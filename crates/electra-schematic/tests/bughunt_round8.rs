//! Round-8 bug hunt regression tests for `electra-schematic` (`R8-11`, `R8-12`).

use electra_schematic::kicad::{Document, expand_bus_name};

const LIB: &str = r#"
(symbol "R" (symbol "R_1_1"
  (pin passive line (at 0 2.54 270) (length 1) (name "~") (number "1"))
  (pin passive line (at 0 -2.54 90) (length 1) (name "~") (number "2"))))
"#;

/// R8-11 (#381): a KiCad `global_label` must NOT short to a `label` (local) or
/// `hierarchical_label` of the same name on the same sheet.
#[test]
fn r8_11_global_label_does_not_short_to_same_name_local_or_hierarchical_label() {
    let sch = format!(
        r#"(kicad_sch (version 20250114) (uuid "root") (lib_symbols {LIB})
  (symbol (lib_id "R") (at 10 10 0) (uuid "r1")
    (property "Reference" "R1") (property "Value" "1k"))
  (symbol (lib_id "R") (at 30 10 0) (uuid "r2")
    (property "Reference" "R2") (property "Value" "1k"))
  (symbol (lib_id "R") (at 50 10 0) (uuid "r3")
    (property "Reference" "R3") (property "Value" "1k"))
  (symbol (lib_id "R") (at 70 10 0) (uuid "r4")
    (property "Reference" "R4") (property "Value" "1k"))
  (wire (pts (xy 10 7.46) (xy 10 5)))
  (global_label "SIG" (at 10 5 0) (uuid "gl1"))
  (wire (pts (xy 30 7.46) (xy 30 5)))
  (label "SIG" (at 30 5 0) (uuid "ll1"))
  (wire (pts (xy 50 7.46) (xy 50 5)))
  (hierarchical_label "SIG" (at 50 5 0) (uuid "hl1"))
  (wire (pts (xy 70 7.46) (xy 70 5)))
  (global_label "SIG" (at 70 5 0) (uuid "gl2"))
)"#
    );
    let extracted = Document::parse(&sch).unwrap().extract_schematic().unwrap();
    let pin_net = |refdes: &str, pin: &str| {
        extracted
            .symbols
            .iter()
            .find(|s| s.reference == refdes)
            .unwrap()
            .pins
            .iter()
            .find(|p| p.number == pin)
            .unwrap()
            .net
            .clone()
    };
    let n_global_1 = pin_net("R1", "1");
    let n_local = pin_net("R2", "1");
    let n_hier = pin_net("R3", "1");
    let n_global_2 = pin_net("R4", "1");
    assert_eq!(
        n_global_1, n_global_2,
        "two global_label \"SIG\" instances must connect to each other"
    );
    assert_eq!(
        n_local, n_hier,
        "local and hierarchical labels of the same name on the same sheet share the local net"
    );
    assert_ne!(
        n_global_1, n_local,
        "global_label \"SIG\" must NOT short to local label \"SIG\""
    );
}

/// R8-12 (#381): nested KiCad bus groups with >= 2 members must split at top-level brace depth 0.
#[test]
fn r8_12_nested_kicad_bus_group_expands_all_members() {
    assert_eq!(
        expand_bus_name("BUS{SUB{A B} CLK}"),
        vec!["BUS.SUB.A", "BUS.SUB.B", "BUS.CLK"]
    );
    assert_eq!(
        expand_bus_name("TOP{LEFT{D[0..1] EN}, RIGHT{TX, RX}}"),
        vec![
            "TOP.LEFT.D0",
            "TOP.LEFT.D1",
            "TOP.LEFT.EN",
            "TOP.RIGHT.TX",
            "TOP.RIGHT.RX",
        ]
    );
    // Unbalanced braces must not expand into a broken bus.
    assert_eq!(
        expand_bus_name("BUS{SUB{A B CLK}"),
        vec!["BUS{SUB{A B CLK}"]
    );
}
