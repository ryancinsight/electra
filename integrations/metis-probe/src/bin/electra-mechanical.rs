//! Render an OCCT-extracted Electra facet mesh to an inspectable PPM image.

use std::{env, path::PathBuf, process::ExitCode};

use aequitas::systems::si::units::Millimeter;
use electra_metis_probe::mechanical::{FacetMesh, MechanicalRenderer};
use iris::render::RenderBackend;

fn main() -> ExitCode {
    let mut arguments = env::args_os().skip(1);
    let Some(input) = arguments.next().map(PathBuf::from) else {
        usage();
        return ExitCode::FAILURE;
    };
    let Some(output) = arguments.next().map(PathBuf::from) else {
        usage();
        return ExitCode::FAILURE;
    };
    if arguments.next().is_some() {
        usage();
        return ExitCode::FAILURE;
    }

    let mesh = match FacetMesh::read(&input) {
        Ok(mesh) => mesh,
        Err(error) => {
            eprintln!("mechanical preview input failed: {error}");
            return ExitCode::FAILURE;
        }
    };
    let mut renderer = match MechanicalRenderer::new() {
        Ok(renderer) => renderer,
        Err(error) => {
            eprintln!("mechanical preview surface failed: {error}");
            return ExitCode::FAILURE;
        }
    };
    let frame = match renderer.render(&mesh) {
        Ok(frame) => frame,
        Err(error) => {
            eprintln!("mechanical preview render failed: {error}");
            return ExitCode::FAILURE;
        }
    };
    if let Err(error) = frame.write_ppm(&output) {
        eprintln!("mechanical preview export failed: {error}");
        return ExitCode::FAILURE;
    }
    let stats = frame.stats();
    println!(
        "rendered {} bodies / {} facets / {} mesh pixels; extents {:.3} x {:.3} x {:.3} mm; {}",
        stats.bodies,
        stats.triangles,
        stats.mesh_pixels,
        stats.width.in_unit::<Millimeter>(),
        stats.height.in_unit::<Millimeter>(),
        stats.depth.in_unit::<Millimeter>(),
        output.display()
    );
    ExitCode::SUCCESS
}

fn usage() {
    eprintln!("usage: electra-mechanical INPUT.mesh OUTPUT.ppm");
}
