use super::*;

const DATA: &str = "[Version] 2.0
# MHz S RI R 50
[Number of Ports] 2
[Two-Port Data Order] 12_21
[Number of Frequencies] 1
[Network Data]
1 .125 0 .25 0 .5 0 -.25 0
[End]";

#[test]
fn a_late_header_cannot_relabel_or_transpose_a_measurement() {
    let original = TouchstoneNP::parse(DATA, 0).unwrap();
    assert_eq!(original.points[0].1[1].re, 0.25);
    assert_eq!(original.points[0].1[2].re, 0.5);
    for card in [
        "[Two-Port Data Order] 21_12",
        "[Reference] 5 10",
        "[Network Data]",
    ] {
        let late = DATA.replace("[End]", &format!("{card}\n[End]"));
        assert!(TouchstoneNP::parse(&late, 0).is_err(), "{late}");
    }
}

#[test]
fn version_two_requires_complete_sections() {
    for (from, to) in [
        ("[End]", ""),
        ("[End]", "[End]\n2 .125 0 .25 0 .5 0 -.25 0"),
        ("[Number of Frequencies] 1", ""),
        ("[Network Data]", "[Reference]\n[Network Data]"),
        (
            "[Network Data]",
            "[Number of Noise Frequencies] 1\n[Network Data]",
        ),
        ("[Version] 2.0", "[Version] 2.0\n[Version] 2.0"),
        ("# MHz S RI R 50", ""),
        ("[End]", "0 .5 .3 20 .2\n[End]"),
    ] {
        let broken = DATA.replace(from, to);
        assert_ne!(broken, DATA);
        assert!(TouchstoneNP::parse(&broken, 0).is_err(), "{broken}");
    }
    let noisy = DATA
        .replace(
            "[Network Data]",
            "[Number of Noise Frequencies] 1\n[Network Data]",
        )
        .replace(
            "[End]",
            "[Noise Data]\n0 .5 .3 20 .2\n[End]\n! final comment",
        );
    assert_eq!(
        TouchstoneNP::parse(&noisy, 0).unwrap(),
        TouchstoneNP::parse(DATA, 0).unwrap()
    );
    assert!(
        TouchstoneNP::parse(
            &noisy.replace("Noise Frequencies] 1", "Noise Frequencies] 2"),
            0
        )
        .is_err()
    );
}
