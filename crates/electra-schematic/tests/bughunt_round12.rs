//! Round-12 bug hunt regression tests for `electra-schematic` (`R12-11`).

use electra_schematic::kicad::Document;

const LIB: &str = r#"
(symbol "R" (symbol "R_1_1"
  (pin passive line (at 0 2.54 270) (length 1) (name "~") (number "1"))
  (pin passive line (at 0 -2.54 90) (length 1) (name "~") (number "2"))))
"#;

/// R12-11: A single-net non-member label (`CLK`) placed on a vector bus (`D[0..3]`) must NOT
/// silently short `CLK` onto `D0`, while a member label (`D2`) still taps `D2`.
#[test]
fn r12_11_non_member_single_label_on_vector_bus_does_not_short_d0() {
    let sch = format!(
        r#"(kicad_sch (version 20250114) (uuid "root") (lib_symbols {LIB})
  (symbol (lib_id "R") (at 10 20 0) (uuid "r1")
    (property "Reference" "R1") (property "Value" "1k"))
  (symbol (lib_id "R") (at 30 20 0) (uuid "r2")
    (property "Reference" "R2") (property "Value" "1k"))
  (symbol (lib_id "R") (at 50 20 0) (uuid "r3")
    (property "Reference" "R3") (property "Value" "1k"))
  (bus (pts (xy 0 10) (xy 60 10)))
  (label "D[0..3]" (at 5 10 0) (uuid "lbus"))
  (label "CLK" (at 15 10 0) (uuid "lclk_bus"))
  (label "D2" (at 45 10 0) (uuid "ld2_bus"))
  (wire (pts (xy 10 17.46) (xy 10 15)))
  (label "D0" (at 10 15 0) (uuid "ld0"))
  (wire (pts (xy 30 17.46) (xy 30 15)))
  (label "CLK" (at 30 15 0) (uuid "lclk"))
  (wire (pts (xy 50 17.46) (xy 50 15)))
  (label "D2" (at 50 15 0) (uuid "ld2"))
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
    let n_d0 = pin_net("R1", "1");
    let n_clk = pin_net("R2", "1");
    let n_d2 = pin_net("R3", "1");
    assert_ne!(
        n_d0, n_clk,
        "non-member label CLK on vector bus D[0..3] must NOT short CLK onto D0"
    );
    assert_ne!(n_d0, n_d2);
    assert_ne!(n_clk, n_d2);
}
