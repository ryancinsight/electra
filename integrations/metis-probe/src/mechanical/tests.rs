//! Value-semantic parser and projection checks.

use std::sync::atomic::{AtomicU64, Ordering};

use iris::render::RenderBackend;
use metis_platform::Color;

use super::{FacetMesh, MechanicalRenderer, output::body_color};

const LAYERED_FIXTURE: &str = r#"
mesh mm 1
body copper_top
tri -9 -4 1 9 -4 1 9 4 1
tri -9 -4 1 9 4 1 -9 4 1
end
body board
tri -10 -5 0 10 -5 0 10 5 0
tri -10 -5 0 10 5 0 -10 5 0
end
body copper_inner1
tri -8 -3.5 0.4 8 -3.5 0.4 8 3.5 0.4
tri -8 -3.5 0.4 8 3.5 0.4 -8 3.5 0.4
end
body copper_inner2
tri -8 -3.5 -0.4 8 -3.5 -0.4 8 3.5 -0.4
tri -8 -3.5 -0.4 8 3.5 -0.4 -8 3.5 -0.4
end
body copper_bottom
tri -9 -4 -1 9 -4 -1 9 4 -1
tri -9 -4 -1 9 4 -1 -9 4 -1
end
body connector_J1
tri -8 -4 1.2 -5 -4 1.2 -5 -2 4.2
tri -8 -4 1.2 -5 -2 4.2 -8 -2 4.2
end
body connector_J2
tri 5 2 1.2 8 2 1.2 8 4 4.2
tri 5 2 1.2 8 4 4.2 5 4 4.2
end
body shield-can
tri -2 -1 1.5 2 -1 1.5 0 2 3
end
"#;

#[test]
fn schema_preserves_named_body_facets_and_extents() {
    let mesh = FacetMesh::parse(LAYERED_FIXTURE).expect("invariant: fixture follows facet schema");
    assert_eq!(mesh.bodies.len(), 8);
    assert_eq!(mesh.triangle_count(), 15);
    assert_eq!(mesh.bodies[0].name, "copper_top");
    assert_eq!(mesh.bodies[1].name, "board");
    assert_eq!(mesh.bodies[7].name, "shield-can");
    assert_eq!(mesh.bodies[5].triangles[0].vertices[2].z.millimetres(), 4.2);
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

#[test]
fn top_projection_uses_depth_instead_of_body_order() {
    let mut mesh =
        FacetMesh::parse(LAYERED_FIXTURE).expect("invariant: fixture follows facet schema");
    let mut renderer = MechanicalRenderer::new().expect("bounded standard framebuffer");
    let top_color = packed(body_color(&mesh, 0));
    let bottom_color = packed(body_color(&mesh, 4));

    let first = renderer.render(&mesh).expect("valid layered projection");
    assert_eq!(pixel(first.framebuffer(), 500, 360), top_color);
    assert_eq!(first.stats().bodies, 8);
    assert_eq!(first.stats().triangles, 15);
    assert_eq!(
        first
            .stats()
            .width
            .in_unit::<aequitas::systems::si::units::Millimeter>(),
        20.0
    );
    assert_eq!(
        first
            .stats()
            .height
            .in_unit::<aequitas::systems::si::units::Millimeter>(),
        10.0
    );
    assert_eq!(
        first
            .stats()
            .depth
            .in_unit::<aequitas::systems::si::units::Millimeter>(),
        5.2
    );
    assert!(first.stats().mesh_pixels > 100_000);

    for body in &mut mesh.bodies {
        let replacement = match body.name.as_str() {
            "copper_top" => Some(-1.0),
            "copper_bottom" => Some(1.0),
            _ => None,
        };
        if let Some(z) = replacement {
            for triangle in &mut body.triangles {
                for vertex in &mut triangle.vertices {
                    vertex.z = super::Millimetre::from_millimetres(z);
                }
            }
        }
    }
    let flipped = renderer
        .render(&mesh)
        .expect("valid flipped layered projection");
    assert_eq!(pixel(flipped.framebuffer(), 500, 360), bottom_color);
    assert_ne!(pixel(flipped.framebuffer(), 500, 360), top_color);
}

#[test]
fn top_projection_does_not_silently_swap_source_axes() {
    let wide = rectangle_mesh(20.0, 4.0);
    let tall = rectangle_mesh(4.0, 20.0);
    let mut renderer = MechanicalRenderer::new().expect("bounded standard framebuffer");
    let color = packed(body_color(&wide, 0));

    let wide_extent = colored_extent(
        renderer
            .render(&wide)
            .expect("wide board projection")
            .framebuffer(),
        color,
    );
    let tall_extent = colored_extent(
        renderer
            .render(&tall)
            .expect("tall board projection")
            .framebuffer(),
        color,
    );
    assert!(wide_extent.0 > wide_extent.1 * 4);
    assert!(tall_extent.1 > tall_extent.0 * 4);
    assert!(wide_extent.0 > 500 && wide_extent.1 > 100);
    assert!(tall_extent.0 > 80 && tall_extent.1 > 450);
}

#[test]
fn copper_inspection_projects_four_native_layers_with_real_z_spacing() {
    let mesh = FacetMesh::parse(
        "mesh mm 1\n\
         body copper_z1.500\n\
         tri -10 -5 1.5 10 -5 1.5 10 5 1.5\n\
         tri -10 -5 1.5 10 5 1.5 -10 5 1.5\nend\n\
         body copper_z0.500\n\
         tri -10 -5 0.5 10 -5 0.5 10 5 0.5\n\
         tri -10 -5 0.5 10 5 0.5 -10 5 0.5\nend\n\
         body copper_z-0.500\n\
         tri -10 -5 -0.5 10 -5 -0.5 10 5 -0.5\n\
         tri -10 -5 -0.5 10 5 -0.5 -10 5 -0.5\nend\n\
         body copper_z-1.500\n\
         tri -10 -5 -1.5 10 -5 -1.5 10 5 -1.5\n\
         tri -10 -5 -1.5 10 5 -1.5 -10 5 -1.5\nend\n",
    )
    .expect("invariant: four-layer fixture follows facet schema");
    let mut renderer = MechanicalRenderer::new().expect("bounded standard framebuffer");
    let frame = renderer
        .render(&mesh)
        .expect("valid copper stack projection");
    let colors = [0, 1, 2, 3].map(|index| packed(body_color(&mesh, index)));
    assert_eq!(
        colors
            .iter()
            .collect::<std::collections::HashSet<_>>()
            .len(),
        4
    );
    let counts =
        colors.map(|color| colored_pixels_in_rect(frame.framebuffer(), color, 750, 108, 596, 505));
    assert!(counts.iter().all(|count| *count > 100));
}

#[test]
fn ppm_export_contains_the_real_metis_framebuffer() {
    static NEXT_FILE: AtomicU64 = AtomicU64::new(0);
    let mesh = FacetMesh::parse(LAYERED_FIXTURE).expect("invariant: fixture follows facet schema");
    let mut renderer = MechanicalRenderer::new().expect("bounded standard framebuffer");
    let frame = renderer.render(&mesh).expect("valid layered projection");
    let sequence = NEXT_FILE.fetch_add(1, Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!(
        "electra-mechanical-{}-{sequence}.ppm",
        std::process::id()
    ));
    frame.write_ppm(&path).expect("temporary PPM is writable");
    let bytes = std::fs::read(&path).expect("temporary PPM is readable");
    std::fs::remove_file(&path).expect("temporary PPM can be removed");
    assert_eq!(&bytes[..16], b"P6\n1400 820\n255\n");
    assert_eq!(bytes.len(), 16 + 1400 * 820 * 3);
    let center = 16 + (360 * 1400 + 500) * 3;
    let color = body_color(&mesh, 0);
    assert_eq!(&bytes[center..center + 3], &[color.r, color.g, color.b]);
}

fn rectangle_mesh(width: f64, height: f64) -> FacetMesh {
    let half_width = width * 0.5;
    let half_height = height * 0.5;
    FacetMesh::parse(&format!(
        "mesh mm 1\nbody board/laminate\ntri {left} {bottom} 0 {right} {bottom} 0 {right} {top} 0\ntri {left} {bottom} 0 {right} {top} 0 {left} {top} 0\nend\n",
        left = -half_width,
        right = half_width,
        bottom = -half_height,
        top = half_height,
    ))
    .expect("invariant: generated rectangle is nondegenerate")
}

fn colored_extent(framebuffer: &metis_platform::Framebuffer, color: u32) -> (usize, usize) {
    let mut min_x = usize::MAX;
    let mut max_x = 0;
    let mut min_y = usize::MAX;
    let mut max_y = 0;
    let width = usize::try_from(framebuffer.width()).expect("frame width fits usize");
    for y in 108..613 {
        for x in 54..650 {
            let index = y * width + x;
            if framebuffer.pixels()[index] == color {
                min_x = min_x.min(x);
                max_x = max_x.max(x);
                min_y = min_y.min(y);
                max_y = max_y.max(y);
            }
        }
    }
    assert_ne!(min_x, usize::MAX);
    (max_x - min_x + 1, max_y - min_y + 1)
}

fn colored_pixels_in_rect(
    framebuffer: &metis_platform::Framebuffer,
    color: u32,
    left: usize,
    top: usize,
    width: usize,
    height: usize,
) -> usize {
    let stride = usize::try_from(framebuffer.width()).expect("frame width fits usize");
    (top..top + height)
        .flat_map(|y| {
            let start = y * stride + left;
            start..start + width
        })
        .filter(|index| framebuffer.pixels()[*index] == color)
        .count()
}

fn pixel(framebuffer: &metis_platform::Framebuffer, x: u32, y: u32) -> u32 {
    let index = usize::try_from(u64::from(y) * u64::from(framebuffer.width()) + u64::from(x))
        .expect("bounded framebuffer index fits usize");
    framebuffer.pixels()[index]
}

fn packed(color: Color) -> u32 {
    (u32::from(color.a)) << 24
        | (u32::from(color.r)) << 16
        | (u32::from(color.g)) << 8
        | u32::from(color.b)
}
