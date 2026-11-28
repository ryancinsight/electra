//! Stable body palette and inspectable framebuffer export.

use std::{fs::File, io, io::BufWriter, io::Write, path::Path};

use metis_platform::{Color, Framebuffer};

use super::is_copper;

pub(super) fn body_color(mesh: &super::FacetMesh, body_index: usize) -> Color {
    let name = &mesh.bodies[body_index].name;
    if name.eq_ignore_ascii_case("board/laminate")
        || name.eq_ignore_ascii_case("board")
        || name.eq_ignore_ascii_case("laminate")
    {
        Color::rgb(50, 139, 101)
    } else if name.eq_ignore_ascii_case("copper_top") {
        Color::rgb(242, 170, 62)
    } else if name.eq_ignore_ascii_case("copper_inner1") {
        Color::rgb(214, 125, 45)
    } else if name.eq_ignore_ascii_case("copper_inner2") {
        Color::rgb(180, 89, 40)
    } else if name.eq_ignore_ascii_case("copper_bottom") {
        Color::rgb(142, 66, 38)
    } else if name.eq_ignore_ascii_case("connector_j1") {
        Color::rgb(77, 152, 224)
    } else if name.eq_ignore_ascii_case("connector_j2") {
        Color::rgb(139, 112, 214)
    } else if name
        .get(..7)
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case("copper_"))
    {
        copper_stack_color(mesh, body_index)
    } else {
        unknown_color(name)
    }
}

fn copper_stack_color(mesh: &super::FacetMesh, body_index: usize) -> Color {
    const PALETTE: [Color; 8] = [
        Color::rgb(230, 151, 56),
        Color::rgb(207, 121, 45),
        Color::rgb(180, 91, 39),
        Color::rgb(153, 70, 38),
        Color::rgb(238, 181, 77),
        Color::rgb(195, 105, 53),
        Color::rgb(166, 80, 49),
        Color::rgb(128, 60, 43),
    ];
    let ordinal = mesh.bodies[..body_index]
        .iter()
        .filter(|body| is_copper(&body.name))
        .count();
    PALETTE[ordinal % PALETTE.len()]
}

fn unknown_color(name: &str) -> Color {
    const PALETTE: [Color; 6] = [
        Color::rgb(77, 171, 164),
        Color::rgb(202, 113, 159),
        Color::rgb(110, 156, 77),
        Color::rgb(190, 144, 72),
        Color::rgb(100, 125, 196),
        Color::rgb(177, 105, 92),
    ];
    palette_color(name, &PALETTE)
}

fn palette_color(name: &str, palette: &[Color]) -> Color {
    let hash = name
        .bytes()
        .fold(14_695_981_039_346_656_037_u64, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(1_099_511_628_211)
        });
    let divisor = u64::try_from(palette.len()).expect("invariant: palette length fits u64");
    let index = usize::try_from(hash % divisor).expect("invariant: palette remainder fits usize");
    palette[index]
}

pub(super) fn write_ppm(framebuffer: &Framebuffer, path: &Path) -> io::Result<()> {
    let file = File::create(path)?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "P6\n{} {}\n255",
        framebuffer.width(),
        framebuffer.height()
    )?;
    let width = usize::try_from(framebuffer.width())
        .map_err(|_| io::Error::other("PPM row width does not fit this platform"))?;
    let capacity = width
        .checked_mul(3)
        .ok_or_else(|| io::Error::other("PPM row byte count overflow"))?;
    let mut row = Vec::with_capacity(capacity);
    for pixels in framebuffer.pixels().chunks_exact(width) {
        row.clear();
        for pixel in pixels {
            row.push(u8::try_from((pixel >> 16) & 0xff).expect("invariant: red channel is masked"));
            row.push(
                u8::try_from((pixel >> 8) & 0xff).expect("invariant: green channel is masked"),
            );
            row.push(u8::try_from(pixel & 0xff).expect("invariant: blue channel is masked"));
        }
        writer.write_all(&row)?;
    }
    writer.flush()
}
