//! Dimension and identity annotations around the mechanical viewports.

use metis_platform::{
    Framebuffer, Rect, draw_line, fill_rect,
    rasterizer::CornerRadius,
    typeface::{GlyphWeight, draw_text},
};

use super::{
    FacetMesh,
    output::body_color,
    projection::Bounds3,
    render::{MUTED_TEXT, TEXT, text_style},
};

pub(super) fn draw_heading(framebuffer: &mut Framebuffer, mesh: &FacetMesh) {
    draw_text(
        framebuffer,
        24,
        14,
        "ELECTRA MECHANICAL ASSEMBLY",
        text_style(TEXT, 22.0, GlyphWeight::Bold),
    );
    draw_text(
        framebuffer,
        1100,
        18,
        &format!(
            "{} bodies / {} facets",
            mesh.bodies.len(),
            mesh.triangle_count()
        ),
        text_style(MUTED_TEXT, 14.0, GlyphWeight::Regular),
    );
}

pub(super) fn draw_dimensions(framebuffer: &mut Framebuffer, bounds: Bounds3) {
    let extent = bounds.extent();
    let dimension = format!(
        "overall: {:.3} mm X  x  {:.3} mm Y  x  {:.3} mm Z",
        extent.x, extent.y, extent.z
    );
    draw_line(framebuffer, (54, 638), (650, 638), MUTED_TEXT);
    draw_line(framebuffer, (54, 632), (54, 644), MUTED_TEXT);
    draw_line(framebuffer, (650, 632), (650, 644), MUTED_TEXT);
    draw_text(
        framebuffer,
        120,
        615,
        &dimension,
        text_style(TEXT, 14.0, GlyphWeight::Regular),
    );
}

pub(super) fn draw_legend(framebuffer: &mut Framebuffer, mesh: &FacetMesh) {
    draw_text(
        framebuffer,
        24,
        694,
        "ASSEMBLY BODIES",
        text_style(TEXT, 16.0, GlyphWeight::Bold),
    );
    let mut x: i32 = 24;
    let mut y: i32 = 728;
    for (body_index, body) in mesh.bodies.iter().enumerate() {
        let estimated_width = i32::try_from(body.name.len())
            .unwrap_or(i32::MAX)
            .saturating_mul(9)
            .saturating_add(38);
        if x.saturating_add(estimated_width) > 1370 {
            x = 24;
            y += 32;
        }
        fill_rect(
            framebuffer,
            Rect::new(x, y, 20, 12),
            CornerRadius::SQUARE,
            body_color(mesh, body_index),
        );
        draw_text(
            framebuffer,
            x + 27,
            y - 3,
            &body.name,
            text_style(TEXT, 14.0, GlyphWeight::Regular),
        );
        x = x.saturating_add(estimated_width);
    }
}
