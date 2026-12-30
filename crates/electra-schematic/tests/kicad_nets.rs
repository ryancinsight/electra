//! Connection rules and SPICE export of KiCad schematics on small drawings.
//!
//! The rules were also compared with 23 netlists and 100 boards of the KiCad test data, which are
//! not part of this repository.
use electra_schematic::kicad::{Document, ExtractedSchematic, PinType, extract_hierarchy};
use std::fmt::Write;

/// Drawings of a resistor, a diode, power symbols and a part with two units.
const LIBRARY: &str = r#"
(symbol "R" (symbol "R_1_1"
  (pin passive line (at 0 2.54 270) (length 1) (name "~") (number "1"))
  (pin passive line (at 0 -2.54 90) (length 1) (name "~") (number "2"))))
(symbol "D" (symbol "D_1_1"
  (pin passive line (at -2.54 0 0) (length 1) (name "K") (number "1"))
  (pin passive line (at 2.54 0 180) (length 1) (name "A") (number "2"))))
(symbol "PWR" (power) (symbol "PWR_1_1"
  (pin power_in line (at 0 0 90) (length 0) (name "~") (number "1"))))
(symbol "FLAG" (power) (symbol "FLAG_1_1"
  (pin power_out line (at 0 0 90) (length 0) (name "~") (number "1"))))
(symbol "NEAR" (power local) (symbol "NEAR_1_1"
  (pin power_in line (at 0 0 90) (length 0) (name "~") (number "1"))))
(symbol "DUAL"
  (symbol "DUAL_0_1" (pin power_in line (at 0 5.08 270) (length 1) hide (name "VCC") (number "8")))
  (symbol "DUAL_1_1" (pin output line (at 2.54 0 180) (length 1) (name "A") (number "1")))
  (symbol "DUAL_1_2" (pin output line (at 7.62 0 180) (length 1) (name "A") (number "1")))
  (symbol "DUAL_2_1" (pin output line (at 2.54 0 180) (length 1) (name "B") (number "7"))))
(symbol "AMP" (symbol "AMP_1_1"
  (pin input line (at 0 0 0) (length 1) (name "+") (number "3"))
  (pin input line (at 0 -2.54 0) (length 1) (name "-") (number "2"))
  (pin output line (at 5.08 0 180) (length 1) (name "~") (number "1"))))
"#;

fn file(body: &str) -> String {
    format!("(kicad_sch (version 20250114) (uuid \"root\") (lib_symbols {LIBRARY}) {body})")
}

/// A symbol with its reference, value and further text.
fn part(kind: &str, reference: &str, value: &str, at: &str, more: &str) -> String {
    format!(
        "(symbol (lib_id \"{kind}\") (at {at}) (uuid \"{reference}\") \
         (property \"Reference\" \"{reference}\") (property \"Value\" \"{value}\") {more})\n"
    )
}

fn wire(points: &str) -> String {
    format!("(wire (pts {points}))\n")
}

fn extract(body: &str) -> ExtractedSchematic {
    let text = file(body);
    Document::parse(&text).unwrap().extract_schematic().unwrap()
}

/// Name of the net of a pin written as `R1.2`.
fn net(sheet: &ExtractedSchematic, pin: &str) -> String {
    let (reference, number) = pin.rsplit_once('.').unwrap();
    let pins = sheet.symbols.iter().filter(|s| s.reference == reference);
    let mut pins = pins.flat_map(|s| &s.pins).filter(|p| p.number == number);
    pins.next()
        .unwrap_or_else(|| panic!("no {pin}"))
        .net
        .clone()
}

#[test]
fn power_symbols_join_by_value_and_grounds_stay_apart() {
    let mut body = String::new();
    for (at, (value, kind)) in [
        ("+5V", "PWR"),
        ("+5V", "PWR"),
        ("GND", "PWR"),
        ("AGND", "PWR"),
        ("AGND", "PWR"),
        ("PWR_FLAG", "FLAG"),
        ("PWR_FLAG", "FLAG"),
        ("VCC", "PWR"),
    ]
    .into_iter()
    .enumerate()
    {
        let x = 10 * (at + 1);
        body += &part("R", &format!("R{at}"), "1k", &format!("{x} 12.54 0"), "");
        body += &part(kind, &format!("#P{at}"), value, &format!("{x} 10 0"), "");
    }
    // The hidden supply pin of an ordinary part has the net of its name.
    body += &part("DUAL", "U1", "x", "200 100 0", "(unit 1)");
    let sheet = extract(&body);
    let found: Vec<_> = (0..8).map(|at| net(&sheet, &format!("R{at}.1"))).collect();
    assert_eq!(found[..5], ["+5V", "+5V", "0", "AGND", "AGND"]);
    assert_ne!(found[5], found[6]);
    assert_eq!(net(&sheet, "U1.8"), "VCC");
    assert_eq!(found[7], "VCC");
    let supply = sheet.nets.iter().find(|n| n.name == "+5V").unwrap();
    assert_eq!(supply.pins.len(), 2);
}

#[test]
fn wires_meet_at_ends_junctions_and_labels_only() {
    let resistors = |xs: &[(&str, f64, f64)]| {
        let place = |(name, x, y): &(&str, f64, f64)| {
            part("R", name, "1k", &format!("{x} {} 0", y + 2.54), "")
        };
        xs.iter().map(place).collect::<String>()
    };
    let ends = resistors(&[("R1", 10., 10.), ("R2", 20., 20.), ("R3", 15., 15.)]);
    // R1 at the left end of a level wire, R2 at the lower end of an upright one across it.
    let across = wire("(xy 10 10) (xy 30 10)") + &wire("(xy 20 0) (xy 20 20)") + &ends;
    let open = extract(&across);
    assert_ne!(net(&open, "R1.1"), net(&open, "R2.1"));
    let joined = extract(&(across.clone() + "(junction (at 20 10))"));
    assert_eq!(net(&joined, "R1.1"), net(&joined, "R2.1"));
    // A label in the middle of a wire names it, and a second one elsewhere joins it.
    let named = across + "(label \"X\" (at 12.5 10 0)) (label \"X\" (at 15 15 0))";
    let named = extract(&named);
    assert_eq!(net(&named, "R1.1"), "X");
    assert_eq!(net(&named, "R3.1"), "X");
    // A pin on the middle of a wire has no connection, as in the editor.
    let touching =
        extract(&(wire("(xy 0 10) (xy 20 10)") + &resistors(&[("R1", 0., 10.), ("R2", 10., 10.)])));
    assert_ne!(net(&touching, "R1.1"), net(&touching, "R2.1"));
}

/// The editor turns a symbol first, and mirrors the result.
#[test]
fn symbols_turn_and_mirror_in_this_order() {
    for (turn, mirror, first) in [
        (0, "", (0., -2.54)),
        (90, "", (-2.54, 0.)),
        (180, "", (0., 2.54)),
        (270, "", (2.54, 0.)),
        (90, "x", (-2.54, 0.)),
        (90, "y", (2.54, 0.)),
        (0, "x", (0., 2.54)),
        (0, "y", (0., -2.54)),
    ] {
        let more = if mirror.is_empty() {
            String::new()
        } else {
            format!("(mirror {mirror})")
        };
        let sheet = extract(&part("R", "R1", "1", &format!("50 50 {turn}"), &more));
        let pin = &sheet.symbols[0].pins[0];
        assert_eq!(
            (pin.x_mm, pin.y_mm),
            (50. + first.0, 50. + first.1),
            "{turn} {mirror}"
        );
    }
}

#[test]
fn units_and_body_styles_have_their_own_pins() {
    let body = part("DUAL", "U1", "x", "10 10 0", "(unit 1)")
        + &part("DUAL", "U1", "x", "10 30 0", "(unit 2)")
        + &part("DUAL", "U2", "x", "10 50 0", "(unit 1) (body_style 2)");
    let sheet = extract(&body);
    let numbers = |at: usize| {
        let pins = sheet.symbols[at].pins.iter();
        pins.map(|p| p.number.as_str()).collect::<Vec<_>>()
    };
    assert_eq!(numbers(0), ["8", "1"]);
    assert_eq!(numbers(1), ["8", "7"]);
    // The part common to all units belongs to the first body style only.
    assert_eq!(numbers(2), ["1"]);
    assert_eq!(sheet.symbols[2].pins[0].x_mm, 17.62);
    let supply = sheet.nets.iter().find(|n| n.name == "VCC").unwrap();
    assert_eq!(supply.pins.len(), 1, "{supply:?}");
}

/// A sheet file that stands twice in the design, with a bus and a local ground.
#[test]
fn sheets_repeat_with_their_own_nets_and_references() {
    let inner = file(
        &(part(
            "R",
            "R9",
            "1k",
            "10 12.54 0",
            "(instances (project \"p\" \
            (path \"/root/a\" (reference \"R1\") (unit 1)) \
            (path \"/root/b\" (reference \"R2\") (unit 1))))",
        ) + &part("NEAR", "#P1", "QUIET", "10 15.08 0", "")
            + "(hierarchical_label \"D[0..1]\" (at 40 40 0)) (bus (pts (xy 40 40) (xy 50 40)))
               (label \"D1\" (at 10 10 0))"),
    );
    let sheet = |uuid: &str, name: &str, y: i32, bus: &str| {
        format!(
            "(sheet (at 100 {y}) (size 10 10) (uuid \"{uuid}\") (property \"Sheetname\" \"{name}\") \
             (property \"Sheetfile\" \"inner.kicad_sch\") (pin \"D[0..1]\" input (at 100 {y} 180))) \
             (bus (pts (xy 90 {y}) (xy 100 {y}))) (label \"{bus}\" (at 90 {y} 0))"
        )
    };
    let root = file(
        &(sheet("a", "One", 20, "A[4..5]")
            + &sheet("b", "Two", 40, "{WR RD}")
            + &part("R", "R3", "1k", "10 12.54 0", "")
            + "(label \"A5\" (at 10 10 0))"),
    );
    let document = Document::parse(&root).unwrap();
    let mut loads = 0;
    let flat = extract_hierarchy(&document, &mut |name| {
        assert_eq!(name, "inner.kicad_sch");
        loads += 1;
        Ok(inner.clone())
    })
    .unwrap();
    assert_eq!(loads, 1);
    // The members of a vector match by place.
    assert_eq!(net(&flat, "R1.1"), "A5");
    assert_eq!(net(&flat, "R3.1"), "A5");
    assert_eq!(net(&flat, "R2.1"), "RD");
    assert_eq!(net(&flat, "R1.2"), "One/QUIET");
    assert_eq!(net(&flat, "R2.2"), "Two/QUIET");
}

#[test]
fn unnamed_nets_never_take_a_written_name() {
    let body = part("R", "R1", "1k", "10 12.54 0", "")
        + &part("R", "R2", "1k", "50 12.54 0", "")
        + "(label \"N1\" (at 50 10 0))";
    let sheet = extract(&body);
    let mut names: Vec<_> = sheet.nets.iter().map(|n| n.name.clone()).collect();
    names.dedup();
    assert_eq!(names.len(), 4);
    assert_eq!(net(&sheet, "R2.1"), "N1");
}

/// Two pins on the nets `in` and `0`, for a part with simulation fields.
fn deck(kind: &str, reference: &str, value: &str, fields: &str) -> std::io::Result<String> {
    let mut more = String::new();
    for (name, text) in fields.split(';').filter_map(|field| field.split_once(':')) {
        write!(more, "(property \"{name}\" \"{text}\")").unwrap();
    }
    let ends = if kind == "D" {
        "(global_label \"in\" (at 7.46 10 0)) (global_label \"GND\" (at 12.54 10 0))"
    } else {
        "(global_label \"in\" (at 10 7.46 0)) (global_label \"GND\" (at 10 12.54 0))"
    };
    extract(&(part(kind, reference, value, "10 10 0", &more) + ends)).to_spice_netlist()
}

#[test]
fn the_netlist_has_the_pins_and_values_of_the_model() {
    for (kind, reference, value, fields, line) in [
        ("R", "R1", "1M", "", "R1 in 0 1Meg\n"),
        ("R", "R1", "4k7", "", "R1 in 0 4.7k\n"),
        ("R", "R1", "0", "", "R1 in 0 0\n"),
        (
            "R",
            "R1",
            "x",
            "Sim.Device:R;Sim.Params:r=2 ;Sim.Pins:1=- 2=+",
            "R1 0 in 2\n",
        ),
        // Pin 1 of the drawing is the cathode, and the first node of the card the anode.
        (
            "D",
            "LED1",
            "red",
            "Sim.Device:D;Sim.Pins:1=K 2=A;Sim.Params:is=1p n=2",
            "DLED1 0 in __LED1\n",
        ),
        (
            "D",
            "D1",
            "x",
            "Sim.Device:D;Sim.Params:is=1p",
            "D1 0 in __D1\n",
        ),
        (
            "D",
            "D1",
            "x",
            "Sim.Device:D;Sim.Pins:2=1 1=2",
            "D1 0 in __D1\n",
        ),
        ("R", "V1", "5", "", "V1 in 0 DC 5\n"),
        ("R", "V1", "5 V", "", "V1 in 0 DC 5\n"),
        ("R", "C1", "100NF", "", "C1 in 0 100n\n"),
        ("R", "R1", "2k", "Sim.Pins:1=1 2=2", "R1 in 0 2k\n"),
        ("R", "V1", "DC 2 AC 1", "", "V1 in 0 DC 2 AC 1 0\n"),
        (
            "R",
            "V1",
            "x",
            "Sim.Device:V;Sim.Type:SIN;Sim.Params:dc=1 ampl=2 f=1M ac=1",
            "V1 in 0 AC 1 0 SIN(1 2 1Meg)\n",
        ),
        (
            "R",
            "V1",
            "x",
            "Sim.Device:V;Sim.Type:PULSE;Sim.Params:y2=5 tw=1u",
            "V1 in 0 PULSE(0 5 0 0 0 1u)\n",
        ),
        (
            "R",
            "C1",
            "x",
            "Spice_Primitive:C;Spice_Model:3n;Spice_Node_Sequence:2 1",
            "C1 0 in 3n\n",
        ),
    ] {
        let text = deck(kind, reference, value, fields).unwrap();
        assert!(text.contains(line), "{line}{text}");
    }
    let text = deck("D", "D1", "x", "Sim.Device:D;Sim.Params:is=1p n=2 area=3").unwrap();
    assert!(text.contains(".model __D1 D( is=1p n=2 )\n"), "{text}");
    assert!(text.contains("__D1 area=3\n"), "{text}");
}

#[test]
fn a_part_without_a_model_is_an_error() {
    for (reference, value, fields) in [
        ("J1", "Conn", ""),
        ("R1", "LM358", ""),
        ("R1", "1 000", ""),
        ("R1", "${VALUE}", ""),
        ("R1", "1k", "Sim.Device:R;Sim.Params:r=1k tc1=2"),
        ("U1", "x", "Sim.Device:SW"),
        ("Q1", "x", "Sim.Device:NPN;Sim.Pins:1=C 2=B"),
        ("Q1", "x", "Sim.Device:NPN"),
        (
            "U1",
            "x",
            "Sim.Device:SUBCKT;Sim.Library:a.lib;Sim.Name:a;Sim.Pins:1=a 2=b",
        ),
        ("V1", "x", "Sim.Device:V;Sim.Type:WHITENOISE"),
    ] {
        let error = deck("R", reference, value, fields).unwrap_err().to_string();
        assert!(error.starts_with(&format!("{reference}: ")), "{error}");
    }
    let excluded = part("R", "J1", "Conn", "10 10 0", "(exclude_from_sim yes)");
    assert!(extract(&excluded).to_spice_netlist().is_ok());
}

#[test]
fn a_subcircuit_takes_its_ports_from_the_library() {
    let fields = "(property \"Sim.Device\" \"SUBCKT\") (property \"Sim.Library\" \"amp.lib\") \
        (property \"Sim.Name\" \"amp\") (property \"Sim.Pins\" \"1=OUT 2=INN 3=INP\")";
    let body = part("AMP", "U1", "amp", "10 10 0", fields)
        + "(global_label \"p\" (at 10 10 0)) (global_label \"n\" (at 10 12.54 0)) \
           (global_label \"o\" (at 15.08 10 0)) (text \".tran 1u 1m\\n.end\" (at 0 0 0))";
    let sheet = extract(&body);
    let library = |text: &'static str| {
        move |file: &str| {
            assert_eq!(file, "amp.lib");
            Ok(text.to_owned())
        }
    };
    let text = sheet
        .to_spice_netlist_with(&mut library(".SUBCKT amp INP INN VDD OUT gain=3\n.ends\n"))
        .unwrap();
    assert!(text.contains(".include \"amp.lib\"\n"), "{text}");
    assert!(text.contains("XU1 p n NC_1 o amp\n"), "{text}");
    assert!(text.ends_with(".tran 1u 1m\n.end\n"), "{text}");
    let other = sheet.to_spice_netlist_with(&mut library(".subckt amp A B C\n.ends\n"));
    assert!(other.is_err());
}

#[test]
fn nodes_stay_apart_where_spice_sees_one_name() {
    let body = part("R", "R1", "1k", "10 10 0", "")
        + &part("R", "R2", "1k", "50 10 0", "")
        + "(global_label \"a b\" (at 10 7.46 0)) (global_label \"A_B\" (at 50 7.46 0)) \
           (global_label \"GND\" (at 10 12.54 0)) (global_label \"GND\" (at 50 12.54 0))";
    let text = extract(&body).to_spice_netlist().unwrap();
    assert!(text.contains("R1 a_b 0 1k\nR2 A_B_ 0 1k\n"), "{text}");
}

#[test]
fn malformed_files_are_errors() {
    for body in [
        "(symbol (lib_id \"missing\") (at 0 0 0))",
        "(symbol (lib_id \"R\") (at 0 0 45))",
        "(symbol (lib_id \"R\") (at nan 0 0))",
        "(symbol (lib_id \"R\") (at 0 1e300 0))",
        "(symbol (lib_id \"R\") (at 0 0 0) (mirror z))",
        "(wire (pts (xy 0 0)))",
        "(wire (pts (xy 0 0) (xy 1)))",
        "(label \"X\")",
        "(label \"${NAME}\" (at 0 0 0))",
        "(sheet (at 0 0) (property \"Sheetname\" \"a\"))",
    ] {
        let text = file(body);
        let read = Document::parse(&text).unwrap().extract_schematic();
        assert!(read.is_err(), "{body}");
    }
    for version in ["20230101", "20260830", "2026", "x"] {
        let text = file("").replace("20250114", version);
        assert!(Document::parse(&text).is_err(), "{version}");
    }
}

/// The nodes of a KiCad 6 part follow the numbers of its pins, and not the drawing.
#[test]
fn older_fields_count_pins_by_number() {
    let ends = "(global_label \"p\" (at 10 10 0)) (global_label \"n\" (at 10 12.54 0)) \
        (global_label \"o\" (at 15.08 10 0))";
    for (order, card) in [("", "Q1 o n p m\n"), ("3 1 2", "Q1 p o n m\n")] {
        let fields = format!(
            "(property \"Spice_Primitive\" \"Q\") (property \"Spice_Model\" \"m\") \
             (property \"Spice_Node_Sequence\" \"{order}\")"
        );
        let sheet = extract(&(part("AMP", "Q1", "x", "10 10 0", &fields) + ends));
        let text = sheet.to_spice_netlist().unwrap();
        assert!(text.contains(card), "{card}{text}");
    }
}

#[test]
fn couplings_and_directives_reach_the_netlist() {
    let texts = "(text \"K1 L1 L2 0.98\" (at 0 0 0)) (text \".probe all\" (at 0 0 0)) \
        (text \"Keep L1 near\" (at 0 0 0)) (text \".5 mm\" (at 0 0 0))";
    let text = extract(texts).to_spice_netlist().unwrap();
    assert_eq!(
        text,
        "* Extracted by electra-schematic\nK1 L1 L2 0.98\n.probe all\n.end\n"
    );
}

#[test]
fn two_parts_with_one_reference_are_an_error() {
    let body = part("R", "R1", "1k", "10 10 0", "") + &part("R", "R1", "1k", "50 10 0", "");
    assert!(extract(&body).to_spice_netlist().is_err());
}

#[test]
fn a_pin_that_never_connects_stays_alone() {
    let library = LIBRARY.replace(
        "(pin input line (at 0 0 0)",
        "(pin no_connect line (at 0 0 0)",
    );
    let body = part("AMP", "U1", "x", "20 10 0", "")
        + &part("R", "R1", "1k", "10 12.54 0", "")
        + &part("R", "R2", "1k", "30 12.54 0", "")
        + &wire("(xy 10 10) (xy 20 10)")
        + &wire("(xy 20 10) (xy 30 10)");
    let text = file(&body).replace(LIBRARY, &library);
    let sheet = Document::parse(&text).unwrap().extract_schematic().unwrap();
    assert_eq!(net(&sheet, "R1.1"), net(&sheet, "R2.1"));
    assert_ne!(net(&sheet, "R1.1"), net(&sheet, "U1.3"));
}

#[test]
fn a_library_tells_the_kind_of_its_model() {
    let fields = "(property \"Sim.Library\" \"a.lib\") (property \"Sim.Name\" \"x\") \
        (property \"Sim.Pins\" \"1=K 2=A\")";
    let body = part("D", "D1", "x", "10 10 0", fields)
        + "(global_label \"k\" (at 7.46 10 0)) (global_label \"a\" (at 12.54 10 0))";
    let deck = |library: &'static str| {
        extract(&body).to_spice_netlist_with(&mut |_: &str| Ok(library.to_owned()))
    };
    assert!(deck(".model X D(is=1p)\n").unwrap().contains("D1 a k x\n"));
    assert!(
        deck(".subckt x K A\n.ends\n")
            .unwrap()
            .contains("XD1 k a x\n")
    );
    assert!(deck(".model y D(is=1p)\n").is_err());
    assert!(deck(".model x R(rsh=10)\n").is_err());
}

#[test]
fn a_file_that_names_itself_in_another_way_is_a_cycle() {
    let child = file(
        "(sheet (at 0 0) (uuid \"c\") (property \"Sheetname\" \"c\") \
         (property \"Sheetfile\" \"../a/./b.kicad_sch\"))",
    );
    let root = file(
        "(sheet (at 0 0) (uuid \"c\") (property \"Sheetname\" \"c\") \
         (property \"Sheetfile\" \"a\\\\b.kicad_sch\"))",
    );
    let root = format!("\u{feff}{root}");
    let document = Document::parse(&root).unwrap();
    let mut loads = 0;
    let read = extract_hierarchy(&document, &mut |name| {
        assert_eq!(name, "a/b.kicad_sch");
        loads += 1;
        Ok(child.clone())
    });
    assert!(read.unwrap_err().to_string().contains("cyclic"));
    assert_eq!(loads, 1);
}

#[test]
fn a_part_says_whether_it_is_fitted_and_ordered() {
    let flags = |sheet: &ExtractedSchematic, reference: &str| {
        let part = sheet
            .symbols
            .iter()
            .find(|s| s.reference.ends_with(reference));
        let part = part.unwrap();
        [part.excluded_from_sim, part.in_bom, part.on_board, part.dnp]
    };
    let parts = part("R", "R1", "1k", "0 0 0", "")
        + &part(
            "R",
            "R2",
            "1k",
            "10 0 0",
            "(in_bom yes) (on_board yes) (dnp no)",
        )
        + &part("R", "R3", "1k", "20 0 0", "(in_bom no) (dnp yes)")
        + &part("R", "R4", "1k", "30 0 0", "(on_board no)");
    let one = extract(&parts);
    assert_eq!(flags(&one, "R1"), [false, true, true, false]);
    assert_eq!(flags(&one, "R2"), [false, true, true, false]);
    assert_eq!(flags(&one, "R3"), [false, false, true, true]);
    assert_eq!(flags(&one, "R4"), [false, true, false, false]);

    // The flags of a sheet count for all that is in it, also in the sheets inside.
    let sheet = |name: &str, flags: &str| {
        format!(
            "(sheet (at 0 0) (uuid \"{name}\") {flags} (property \"Sheetname\" \"{name}\") \
             (property \"Sheetfile\" \"{name}.kicad_sch\"))"
        )
    };
    let text = file(&(parts + &sheet("child", "(dnp yes) (on_board no)")));
    let root = Document::parse(&text).unwrap();
    let whole = extract_hierarchy(&root, &mut |path: &str| {
        Ok(if path.ends_with("child.kicad_sch") {
            file(&(part("R", "R8", "1k", "0 0 0", "") + &sheet("inner", "(in_bom no)")))
        } else {
            file(&part("R", "R9", "1k", "0 0 0", "(in_bom yes) (dnp no)"))
        })
    })
    .unwrap();
    assert_eq!(flags(&whole, "R1"), [false, true, true, false]);
    assert_eq!(flags(&whole, "R8"), [false, true, false, true]);
    assert_eq!(flags(&whole, "R9"), [false, false, false, true]);
}

#[test]
fn pins_have_their_electrical_type() {
    let sheet =
        extract(&(part("AMP", "U1", "x", "0 0 0", "") + &part("DUAL", "U2", "x", "50 0 0", "")));
    let kinds = |reference: &str| -> Vec<(&str, PinType)> {
        let part = sheet.symbols.iter().find(|s| s.reference == reference);
        let pins = part.unwrap().pins.iter();
        pins.map(|pin| (pin.number.as_str(), pin.kind)).collect()
    };
    let amplifier = [
        ("3", PinType::Input),
        ("2", PinType::Input),
        ("1", PinType::Output),
    ];
    assert_eq!(kinds("U1"), amplifier);
    assert_eq!(
        kinds("U2"),
        [("8", PinType::PowerInput), ("1", PinType::Output)]
    );

    // Every name that KiCad writes, and the old one of the last.
    for (name, kind) in [
        ("input", PinType::Input),
        ("output", PinType::Output),
        ("bidirectional", PinType::Bidirectional),
        ("tri_state", PinType::TriState),
        ("passive", PinType::Passive),
        ("free", PinType::Free),
        ("unspecified", PinType::Unspecified),
        ("power_in", PinType::PowerInput),
        ("power_out", PinType::PowerOutput),
        ("open_collector", PinType::OpenCollector),
        ("open_emitter", PinType::OpenEmitter),
        ("no_connect", PinType::NoConnect),
        ("unconnected", PinType::NoConnect),
    ] {
        let sheet = with_pin(name, "", "");
        assert_eq!(sheet.symbols[0].pins[0].kind, kind, "{name}");
    }
    let text = file("").replace("(pin input", "(pin inward");
    let error = Document::parse(&text)
        .unwrap()
        .extract_schematic()
        .unwrap_err();
    assert!(
        error.to_string().contains("unknown pin type 'inward'"),
        "{error}"
    );
}

/// Part with one pin of a type, with alternate functions, and with one of them chosen.
fn try_pin(kind: &str, alternates: &str, chosen: &str) -> std::io::Result<ExtractedSchematic> {
    let library = format!(
        "(symbol \"X\" (symbol \"X_1_1\" (pin {kind} line (at 0 0 0) (length 1) (name \"P\") \
         (number \"5\") {alternates})))"
    );
    let chosen = format!("(pin \"5\" (uuid \"p\") {chosen})");
    let body = part("X", "U1", "x", "0 0 0", &chosen) + "(global_label \"LINE\" (at 0 0 0))";
    let text = file(&body).replace(LIBRARY, &library);
    Document::parse(&text)?.extract_schematic()
}
fn with_pin(kind: &str, alternates: &str, chosen: &str) -> ExtractedSchematic {
    try_pin(kind, alternates, chosen).unwrap()
}

#[test]
fn a_chosen_function_sets_the_name_the_type_and_the_net() {
    let others = "(alternate \"VREF\" power_out line) (alternate \"NC\" no_connect line) \
                  (alternate \"SDA\" bidirectional line)";
    let pin = |kind, chosen: &str| {
        let chosen = format!("(alternate \"{chosen}\")");
        let sheet = with_pin(kind, others, &chosen);
        let pin = &sheet.symbols[0].pins[0];
        (pin.name.clone(), pin.kind, pin.net == "LINE")
    };
    let is = |name: &str, kind, joined| (name.to_owned(), kind, joined);
    assert_eq!(pin("input", "VREF"), is("VREF", PinType::PowerOutput, true));
    assert_eq!(pin("input", "NC"), is("NC", PinType::NoConnect, false));
    assert_eq!(
        pin("no_connect", "SDA"),
        is("SDA", PinType::Bidirectional, true)
    );
    // The first function has a name as well.
    assert_eq!(pin("input", "P"), is("P", PinType::Input, true));
    assert_eq!(pin("input", ""), is("P", PinType::Input, true));
    let error = try_pin("input", others, "(alternate \"SCL\")").unwrap_err();
    assert_eq!(error.to_string(), "U1: pin 5 has no function 'SCL'");
}

/// End-to-end KiCad `.kicad_sch` hierarchy verification for R10-1 (nested bus group `local`
/// sub-group prefix preservation) and R10-11 (symmetric single-net tap on a vector bus).
#[test]
fn r10_1_and_r10_11_nested_bus_groups_and_single_tap_extract_cleanly() {
    // Child sheet exposes a nested bus group with sub-groups in reversed order (`SUB2` then `SUB1`).
    let child = file(
        &(part(
            "R",
            "R11",
            "1k",
            "10 12.54 0",
            "(instances (project \"p\" (path \"/root/c1\" (reference \"R11\") (unit 1))))",
        ) + &part(
            "R",
            "R12",
            "1k",
            "30 12.54 0",
            "(instances (project \"p\" (path \"/root/c1\" (reference \"R12\") (unit 1))))",
        ) + "(hierarchical_label \"OUTER2{SUB2{A} SUB1{A}}\" (at 60 40 0))
               (bus (pts (xy 60 40) (xy 70 40)))
               (label \"OUTER2.SUB1.A\" (at 10 10 0))
               (label \"OUTER2.SUB2.A\" (at 30 10 0))"),
    );
    // Root sheet connects `OUTER1{SUB1{A} SUB2{A}}` to child's `OUTER2{SUB2{A} SUB1{A}}`,
    // and places a single-net label `D2` directly on a `D[0..3]` vector bus.
    let root = file(
        &(part("R", "R1", "1k", "10 12.54 0", "")
            + &part("R", "R2", "1k", "30 12.54 0", "")
            + &part("R", "R3", "1k", "10 52.54 0", "")
            + &part("R", "R4", "1k", "30 52.54 0", "")
            + "(label \"OUTER1.SUB1.A\" (at 10 10 0))
               (label \"OUTER1.SUB2.A\" (at 30 10 0))
               (sheet (at 100 20) (size 10 10) (uuid \"c1\") (property \"Sheetname\" \"Child\")
                (property \"Sheetfile\" \"child.kicad_sch\")
                (pin \"OUTER2{SUB2{A} SUB1{A}}\" input (at 100 20 180)))
               (bus (pts (xy 90 20) (xy 100 20)))
               (label \"OUTER1{SUB1{A} SUB2{A}}\" (at 90 20 0))
               (label \"D0\" (at 10 50 0))
               (label \"D2\" (at 30 50 0))
               (bus (pts (xy 80 60) (xy 100 60)))
               (label \"D2\" (at 80 60 0))
               (label \"D[0..3]\" (at 100 60 0))"),
    );
    let doc = Document::parse(&root).unwrap();
    let flat = extract_hierarchy(&doc, &mut |name| {
        assert_eq!(name, "child.kicad_sch");
        Ok(child.clone())
    })
    .unwrap();
    // R10-1: SUB1.A pairs only with SUB1.A, SUB2.A pairs only with SUB2.A, never shorted together.
    assert_eq!(net(&flat, "R1.1"), net(&flat, "R11.1"));
    assert_eq!(net(&flat, "R2.1"), net(&flat, "R12.1"));
    assert_ne!(net(&flat, "R1.1"), net(&flat, "R2.1"));
    // R10-11: single-net tap `D2` on `D[0..3]` must NOT short `D2` to `D0`.
    assert_ne!(net(&flat, "R3.1"), net(&flat, "R4.1"));
}
