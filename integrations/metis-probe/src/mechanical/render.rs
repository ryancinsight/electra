//! Orthographic depth-buffered mechanical rendering.

use iris::render::RenderBackend;
use metis_platform::{
    Color, Rect, draw_rect_outline, fill_rect,
    rasterizer::CornerRadius,
    typeface::{GlyphWeight, TextSize, TextStyle, draw_text},
};

use super::{
    FacetMesh, MechanicalFrame, MechanicalRenderer, PreviewStats, RenderError, Triangle,
    annotation::{draw_dimensions, draw_heading, draw_legend},
    conversion,
    output::body_color,
    projection::{BodyFilter, Bounds3, Camera, Panel, Projected, Projection},
};

const BACKGROUND: Color = Color::rgb(20, 24, 31);
const PANEL: Color = Color::rgb(30, 36, 46);
const BORDER: Color = Color::rgb(82, 94, 112);
pub(super) const TEXT: Color = Color::rgb(232, 237, 245);
pub(super) const MUTED_TEXT: Color = Color::rgb(166, 177, 194);

const TOP_PANEL: Panel = Panel::new(24, 58, 656, 610);
const OBLIQUE_PANEL: Panel = Panel::new(720, 58, 656, 610);

impl RenderBackend<FacetMesh> for MechanicalRenderer {
    type Error = RenderError;
    type Frame<'frame> = MechanicalFrame<'frame>;

    fn render<'frame>(
        &'frame mut self,
        mesh: &FacetMesh,
    ) -> Result<Self::Frame<'frame>, Self::Error> {
        let stats = render_sheet(self, mesh)?;
        Ok(MechanicalFrame {
            framebuffer: &self.framebuffer,
            stats,
        })
    }
}

fn render_sheet(
    renderer: &mut MechanicalRenderer,
    mesh: &FacetMesh,
) -> Result<PreviewStats, RenderError> {
    let bounds = Bounds3::from_mesh(mesh)?;
    renderer.framebuffer.clear(BACKGROUND);
    renderer.depth.fill(f64::NEG_INFINITY);
    draw_heading(&mut renderer.framebuffer, mesh);
    render_panel(
        renderer,
        mesh,
        TOP_PANEL,
        Camera::TOP,
        "TOP / XY PROJECTION",
        BodyFilter::All,
    )?;
    render_panel(
        renderer,
        mesh,
        OBLIQUE_PANEL,
        Camera::oblique(),
        "COPPER STACK / XYZ PROJECTION",
        BodyFilter::Copper,
    )?;
    draw_dimensions(&mut renderer.framebuffer, bounds);
    draw_legend(&mut renderer.framebuffer, mesh);
    let extent = bounds.extent();
    Ok(PreviewStats {
        bodies: mesh.bodies.len(),
        triangles: mesh.triangle_count(),
        width: extent.x.length(),
        height: extent.y.length(),
        depth: extent.z.length(),
        mesh_pixels: renderer
            .depth
            .iter()
            .filter(|depth| depth.is_finite())
            .count(),
    })
}

fn render_panel(
    renderer: &mut MechanicalRenderer,
    mesh: &FacetMesh,
    panel: Panel,
    camera: Camera,
    title: &str,
    filter: BodyFilter,
) -> Result<(), RenderError> {
    fill_rect(
        &mut renderer.framebuffer,
        panel.rect(),
        CornerRadius::SQUARE,
        PANEL,
    );
    draw_rect_outline(
        &mut renderer.framebuffer,
        panel.rect(),
        1,
        CornerRadius::SQUARE,
        BORDER,
    );
    draw_text(
        &mut renderer.framebuffer,
        panel.x + 18,
        panel.y + 14,
        title,
        text_style(TEXT, 17.0, GlyphWeight::Bold),
    );
    draw_text(
        &mut renderer.framebuffer,
        panel.x + panel.width - 82,
        panel.y + 16,
        "units: mm",
        text_style(MUTED_TEXT, 13.0, GlyphWeight::Regular),
    );

    let viewport = panel.viewport();
    if !mesh.bodies.iter().any(|body| filter.includes(&body.name)) {
        draw_text(
            &mut renderer.framebuffer,
            viewport.x + 20,
            viewport.y + 20,
            "no copper_* bodies in source mesh",
            text_style(MUTED_TEXT, 14.0, GlyphWeight::Regular),
        );
        return Ok(());
    }
    let projection = Projection::fit(mesh, camera, viewport, filter)?;
    for (body_index, body) in mesh.bodies.iter().enumerate() {
        if !filter.includes(&body.name) {
            continue;
        }
        let color = body_color(mesh, body_index);
        for triangle in &body.triangles {
            raster_triangle(renderer, *triangle, &projection, viewport, color);
        }
    }
    Ok(())
}

fn raster_triangle(
    renderer: &mut MechanicalRenderer,
    triangle: Triangle,
    projection: &Projection,
    viewport: Rect,
    color: Color,
) {
    let points = triangle.vertices.map(|point| projection.point(point));
    let area = edge(points[0], points[1], points[2].x, points[2].y);
    if area == 0.0 || !area.is_finite() {
        return;
    }
    let left = conversion::pixel(
        points
            .iter()
            .map(|point| point.x)
            .fold(f64::INFINITY, f64::min)
            .floor(),
    )
    .max(viewport.x);
    let right = conversion::pixel(
        points
            .iter()
            .map(|point| point.x)
            .fold(f64::NEG_INFINITY, f64::max)
            .ceil(),
    )
    .min(viewport.x + viewport.width - 1);
    let top = conversion::pixel(
        points
            .iter()
            .map(|point| point.y)
            .fold(f64::INFINITY, f64::min)
            .floor(),
    )
    .max(viewport.y);
    let bottom = conversion::pixel(
        points
            .iter()
            .map(|point| point.y)
            .fold(f64::NEG_INFINITY, f64::max)
            .ceil(),
    )
    .min(viewport.y + viewport.height - 1);
    if left > right || top > bottom {
        return;
    }
    let packed = pack(color);
    for y in top..=bottom {
        for x in left..=right {
            let sample_x = f64::from(x) + 0.5;
            let sample_y = f64::from(y) + 0.5;
            let first = edge(points[1], points[2], sample_x, sample_y) / area;
            let second = edge(points[2], points[0], sample_x, sample_y) / area;
            let third = edge(points[0], points[1], sample_x, sample_y) / area;
            if first < 0.0 || second < 0.0 || third < 0.0 {
                continue;
            }
            let depth = first.mul_add(
                points[0].depth,
                second.mul_add(points[1].depth, third * points[2].depth),
            );
            let Some(index) = pixel_index(renderer.framebuffer.width(), x, y) else {
                continue;
            };
            if depth > renderer.depth[index] {
                renderer.depth[index] = depth;
                renderer.framebuffer.pixels_mut()[index] = packed;
            }
        }
    }
}

fn edge(start: Projected, end: Projected, x: f64, y: f64) -> f64 {
    (x - start.x).mul_add(end.y - start.y, -((y - start.y) * (end.x - start.x)))
}

fn pixel_index(width: u32, x: i32, y: i32) -> Option<usize> {
    let x = u32::try_from(x).ok()?;
    let y = u32::try_from(y).ok()?;
    usize::try_from(u64::from(y) * u64::from(width) + u64::from(x)).ok()
}

pub(super) fn text_style(color: Color, pixels: f64, weight: GlyphWeight) -> TextStyle {
    TextStyle::new(
        color,
        TextSize::new(pixels).expect("invariant: preview text sizes are positive and bounded"),
    )
    .with_weight(weight)
}

fn pack(color: Color) -> u32 {
    (u32::from(color.a) << 24)
        | (u32::from(color.r) << 16)
        | (u32::from(color.g) << 8)
        | u32::from(color.b)
}
