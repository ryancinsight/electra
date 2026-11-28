use super::*;

#[test]
fn layer_map_requires_one_distinct_gerber_per_row() {
    let map = vec![
        (1, "F.Cu".to_owned(), "front.gbr".to_owned()),
        (2, "B.Cu".to_owned(), "front.gbr".to_owned()),
    ];
    assert!(!layer_bindings_match(&map, &[(1, "front.gbr")]));
}
