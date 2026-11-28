//! Inspectable framebuffer export.

use std::{fs::File, io, io::BufWriter, io::Write, path::Path};

use metis_platform::Framebuffer;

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
