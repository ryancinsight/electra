//! Named assembly and malformed facet checks.

use super::FacetMesh;

#[test]
fn schema_preserves_named_facets_and_positions() {
    let input = "mesh mm 1\nbody board\ntri 0 0 0 2 0 0 3 2 0\nend\nbody part_J1\ntri 0 0 0 2 0 0 0 1 4.2\nend";
    let mesh = FacetMesh::parse(input).unwrap();
    assert_eq!(mesh.triangle_count(), 2);
    assert_eq!(mesh.bodies[0].name, "board");
    assert_eq!(mesh.bodies[1].name, "part_J1");
    assert_eq!(mesh.bodies[1].triangles[0].vertices[2].z, 4.2);
}

#[test]
fn schema_rejects_duplicate_and_degenerate_geometry_at_source_lines() {
    let duplicate = "mesh mm 1\nbody board/laminate\ntri 0 0 0 1 0 0 0 1 0\nend\nbody board/laminate\ntri 0 0 1 1 0 1 0 1 1\nend\n";
    let duplicate_error = FacetMesh::parse(duplicate).expect_err("duplicate body must be rejected");
    assert_eq!(duplicate_error.line(), 5);
    assert_eq!(duplicate_error.to_string(), "line 5: duplicate body name");

    let degenerate = "mesh mm 1\nbody board\ntri 0 0 0 1 1 1 2 2 2\nend\n";
    let degenerate_error =
        FacetMesh::parse(degenerate).expect_err("collinear triangle must be rejected");
    assert_eq!(degenerate_error.line(), 3);
    assert_eq!(
        degenerate_error.to_string(),
        "line 3: triangle is degenerate"
    );
}
