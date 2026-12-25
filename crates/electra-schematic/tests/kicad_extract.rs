//! Tests for KiCad 9/10 schema version acceptance, schematic connectivity extraction, and SPICE export.
use electra_schematic::kicad::{Document, Kind};

const SAMPLE_KICAD_SCH_HEADER: &str = r##"(kicad_sch
  (version 20250114)
  (generator "eeschema")
  (lib_symbols
    (symbol "Device:R"
      (symbol "R_1_1"
        (pin passive line (at 0 3.81 270) (length 1.27) (name "~") (number "1"))
        (pin passive line (at 0 -3.81 90) (length 1.27) (name "~") (number "2"))
      )
    )
    (symbol "Device:C"
      (symbol "C_1_1"
        (pin passive line (at 0 3.81 270) (length 1.27) (name "~") (number "1"))
        (pin passive line (at 0 -3.81 90) (length 1.27) (name "~") (number "2"))
      )
    )
    (symbol "Simulation_SPICE:VDC"
      (symbol "VDC_1_1"
        (pin passive line (at 0 3.81 270) (length 1.27) (name "+") (number "1"))
        (pin passive line (at 0 -3.81 90) (length 1.27) (name "-") (number "2"))
      )
    )
    (symbol "power:GND" (power)
      (symbol "GND_0_1"
        (pin power_in line (at 0 0 270) (length 0) (name "GND") (number "1"))
      )
    )
  )
  (wire (pts (xy 10 10) (xy 20 10)))
  (wire (pts (xy 20 10) (xy 20 13.81)))
  (wire (pts (xy 20 21.43) (xy 30 21.43)))
  (wire (pts (xy 30 21.43) (xy 30 25.24)))
  (junction (at 20 10))
  (label "in" (at 10 10 0))
  (global_label "out" (at 30 21.43 0))
  (symbol (lib_id "Simulation_SPICE:VDC") (at 10 13.81 0) (uuid "00000000-0000-0000-0000-000000000001")
    (property "Reference" "V1")
    (property "Value" "5")
  )
  (symbol (lib_id "Device:R") (at 20 17.62 0) (uuid "00000000-0000-0000-0000-000000000002")
    (property "Reference" "R1")
    (property "Value" "1k")
  )
  (symbol (lib_id "Device:C") (at 30 29.05 0) (uuid "00000000-0000-0000-0000-000000000003")
    (property "Reference" "C1")
    (property "Value" "1u")
  )
  (symbol (lib_id "power:GND") (at 10 17.62 0) (uuid "00000000-0000-0000-0000-000000000004")
    (property "Reference" "#PWR01")
    (property "Value" "GND")
  )
  (symbol (lib_id "power:GND") (at 30 32.86 0) (uuid "00000000-0000-0000-0000-000000000005")
    (property "Reference" "#PWR02")
    (property "Value" "GND")
  )
)
"##;

#[test]
fn accepts_kicad_9_and_10_and_rejects_unknown_versions() {
    let d9 = Document::parse(SAMPLE_KICAD_SCH_HEADER).unwrap();
    assert_eq!(d9.kind(), Kind::Schematic);
    assert_eq!(d9.version(), "20250114");
    assert_eq!(d9.major_version(), 9);

    let k10 = SAMPLE_KICAD_SCH_HEADER.replace("20250114", "20260306");
    let d10 = Document::parse(&k10).unwrap();
    assert_eq!(d10.version(), "20260306");
    assert_eq!(d10.major_version(), 10);

    let bad = SAMPLE_KICAD_SCH_HEADER.replace("20250114", "20230101");
    assert!(Document::parse(&bad).is_err());

    let bad_month = SAMPLE_KICAD_SCH_HEADER.replace("20250114", "20261301");
    assert!(Document::parse(&bad_month).is_err());
}

#[test]
fn extracts_connectivity_and_exports_spice_netlist() {
    let doc = Document::parse(SAMPLE_KICAD_SCH_HEADER).unwrap();
    let sch = doc.extract_schematic().unwrap();
    assert_eq!(sch.symbols.len(), 5);
    assert_eq!(sch.wires.len(), 4);
    assert_eq!(sch.junctions.len(), 1);
    assert_eq!(sch.labels.len(), 2);

    let v1 = sch.symbols.iter().find(|s| s.reference == "V1").unwrap();
    assert_eq!(v1.pins[0].net, "in");
    assert_eq!(v1.pins[1].net, "0");

    let r1 = sch.symbols.iter().find(|s| s.reference == "R1").unwrap();
    assert_eq!(r1.pins[0].net, "in");
    assert_eq!(r1.pins[1].net, "out");

    let c1 = sch.symbols.iter().find(|s| s.reference == "C1").unwrap();
    assert_eq!(c1.pins[0].net, "out");
    assert_eq!(c1.pins[1].net, "0");

    let spice = sch.to_spice_netlist().unwrap();
    assert!(spice.contains("V1 in 0 DC 5\n"), "{spice}");
    assert!(spice.contains("R1 in out 1k\n"), "{spice}");
    assert!(spice.contains("C1 out 0 1u\n"), "{spice}");
    assert!(spice.ends_with(".end\n"));
}

#[test]
fn expands_buses_and_flattens_hierarchical_sheets_with_cycle_rejection() {
    use electra_schematic::kicad::{expand_bus_name, extract_hierarchy};

    assert_eq!(
        expand_bus_name("DATA[0..3]"),
        vec!["DATA0", "DATA1", "DATA2", "DATA3"]
    );
    assert_eq!(
        expand_bus_name("ADDR[2..0]"),
        vec!["ADDR0", "ADDR1", "ADDR2"]
    );
    assert_eq!(
        expand_bus_name("SPI{CLK MOSI}"),
        vec!["SPI.CLK", "SPI.MOSI"]
    );
    assert_eq!(expand_bus_name("VIN"), vec!["VIN"]);

    let root = r##"(kicad_sch
  (version 20250114)
  (lib_symbols
    (symbol "Device:R"
      (symbol "R_1_1"
        (pin passive line (at 0 3.81 270) (length 1.27) (name "~") (number "1"))
        (pin passive line (at 0 -3.81 90) (length 1.27) (name "~") (number "2"))
      )
    )
  )
  (wire (pts (xy 10 10) (xy 20 10)))
  (bus (pts (xy 10 20) (xy 20 20)))
  (label "SIG_IN" (at 10 10 0))
  (global_label "VDD" (at 10 30 0))
  (label "DATA[0..1]" (at 10 20 0))
  (symbol (lib_id "Device:R") (at 10 13.81 0) (uuid "00000000-0000-0000-0000-000000000010")
    (property "Reference" "R1")
    (property "Value" "1k")
  )
  (sheet (at 20 10) (size 10 15) (uuid "00000000-0000-0000-0000-000000000020")
    (property "Sheetname" "Filter")
    (property "Sheetfile" "filter.kicad_sch")
    (pin "IN" input (at 20 10 180))
    (pin "BUS[0..1]" input (at 20 20 180))
  )
)
"##;
    let child = r##"(kicad_sch
  (version 20260201)
  (lib_symbols
    (symbol "Device:R"
      (symbol "R_1_1"
        (pin passive line (at 0 3.81 270) (length 1.27) (name "~") (number "1"))
        (pin passive line (at 0 -3.81 90) (length 1.27) (name "~") (number "2"))
      )
    )
    (symbol "power:GND" (power)
      (symbol "GND_0_1"
        (pin power_in line (at 0 0 270) (length 0) (name "GND") (number "1"))
      )
    )
  )
  (wire (pts (xy 10 10) (xy 20 10)))
  (hierarchical_label "IN" (at 10 10 0))
  (symbol (lib_id "Device:R") (at 20 13.81 0) (uuid "00000000-0000-0000-0000-000000000030")
    (property "Reference" "R2")
    (property "Value" "2k")
  )
  (symbol (lib_id "power:GND") (at 20 17.62 0) (uuid "00000000-0000-0000-0000-000000000031")
    (property "Reference" "#PWR1")
    (property "Value" "GND")
  )
)
"##;
    let root_doc = Document::parse(root).unwrap();
    let flat = extract_hierarchy(&root_doc, &mut |file| {
        assert_eq!(file, "filter.kicad_sch");
        Ok(child.to_owned())
    })
    .unwrap();
    let r2 = flat
        .symbols
        .iter()
        .find(|s| s.reference == "Filter/R2")
        .unwrap();
    assert_eq!(r2.pins[0].net, "SIG_IN");
    assert_eq!(r2.pins[1].net, "0");
    let spice = flat.to_spice_netlist().unwrap();
    assert!(spice.contains("RFilter_R2 SIG_IN 0 2k\n"), "{spice}");

    // Cyclic sheet reference must fail closed.
    let cyclic = r##"(kicad_sch
  (version 20250114)
  (sheet (at 0 0) (size 10 10) (uuid "00000000-0000-0000-0000-000000000099")
    (property "Sheetname" "Loop")
    (property "Sheetfile" "loop.kicad_sch")
  )
)"##;
    let cyclic_doc = Document::parse(cyclic).unwrap();
    assert!(extract_hierarchy(&cyclic_doc, &mut |_| Ok(cyclic.to_owned())).is_err());
}
