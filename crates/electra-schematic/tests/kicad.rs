//! Lossless edit boundary, including nested and escaped opaque fields.
use electra_schematic::kicad::Document;
#[test]
fn edits_only_the_selected_property_and_preserves_unknown_subtrees() {
    let s = r#"(kicad_symbol_lib (version 20241209) (symbol "X" (property "Value" "old") (unknown (nested ")(\""))))"#;
    let doc = Document::parse(s).unwrap();
    let mut bytes = Vec::new();
    doc.write(&mut bytes).unwrap();
    assert_eq!(bytes, s.as_bytes());
    bytes.clear();
    doc.write_property("X", "Value", "μ\"", &mut bytes).unwrap();
    assert_eq!(
        String::from_utf8(bytes).unwrap(),
        s.replace("\"old\"", "\"μ\\\"\"")
    );
    for input in [
        s.replace("20241209", "20240101"),
        s[..s.len() - 1].to_owned(),
        format!("{s} ()"),
    ] {
        assert!(Document::parse(&input).is_err());
    }
    let duplicate = s.replace(
        "(property \"Value\" \"old\")",
        "(property \"Value\" \"a\")(property \"Value\" \"b\")",
    );
    let mut empty = Vec::new();
    assert!(
        Document::parse(&duplicate)
            .unwrap()
            .write_property("X", "Value", "bad", &mut empty)
            .is_err()
    );
    assert!(empty.is_empty());
}

/// KiCad takes the reference of a placed symbol from its instance table.
#[test]
fn a_new_reference_reaches_the_sheet_instance() {
    let sheet = |instances: &str| {
        format!(
            r#"(kicad_sch (version 20250114)
  (symbol (lib_id "Device:R") (uuid "aa") (property "Reference" "R1") (property "Value" "10k") {instances})
  (symbol (lib_id "Device:R") (uuid "bb") (property "Reference" "R2")
    (instances (project "board" (path "/11" (reference "R2") (unit 1))))))"#
        )
    };
    let one = r#"(instances (project "board" (path "/11" (reference "R1") (unit 1))))"#;
    let edit = |source: &str, id, key, value| {
        let mut bytes = Vec::new();
        let result = Document::parse(source)
            .unwrap()
            .write_property(id, key, value, &mut bytes);
        result.map(|()| String::from_utf8(bytes).unwrap()).ok()
    };
    // The instance table can come before or after the property.
    let source = sheet(one);
    let before = source
        .replace(one, "")
        .replace(r#"(uuid "aa")"#, &format!(r#"(uuid "aa") {one}"#));
    for source in [&source, &before, &sheet("")] {
        let expected = source.replace("\"R1\"", "\"R7\"");
        assert_eq!(edit(source, "aa", "Reference", "R7"), Some(expected));
        let expected = source.replace("\"10k\"", "\"22k\"");
        assert_eq!(edit(source, "aa", "Value", "22k"), Some(expected));
    }
    let twice = one.replace(
        "(unit 1))",
        r#"(unit 1)) (path "/22" (reference "R9") (unit 1))"#,
    );
    let projects = one.replace(
        "))))",
        r#"))) (project "other" (path "/33" (reference "R1"))))"#,
    );
    let unnamed = one.replace(r#"(reference "R1")"#, "");
    for broken in [&twice, &projects, &unnamed, "(instances)"] {
        let source = sheet(broken);
        assert_eq!(edit(&source, "aa", "Reference", "R7"), None, "{source}");
        assert!(edit(&source, "aa", "Value", "22k").is_some());
    }
}
