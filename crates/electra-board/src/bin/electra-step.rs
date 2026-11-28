//! Export a saved four-layer or multilayer KiCad board as a STEP assembly.
use std::{env, ffi::OsStr, fs, io, path::Path, process::Command};

fn export(board: &Path, destination: &Path) -> io::Result<()> {
    if board.extension() != Some(OsStr::new("kicad_pcb")) || !board.is_file() {
        return Err(io::Error::other("expected a saved .kicad_pcb board"));
    }
    if destination.extension() != Some(OsStr::new("step")) {
        return Err(io::Error::other("expected a .step output file"));
    }
    let mut name = destination.as_os_str().to_owned();
    name.push(format!(".{}.export", std::process::id()));
    let staging = Path::new(&name);
    fs::create_dir(staging)?;
    let assembly = staging.join("assembly.step");
    let result = (|| {
        let status = Command::new("kicad-cli")
            .args([
                "pcb",
                "export",
                "step",
                "--user-origin",
                "0x0mm",
                "--include-tracks",
                "--include-pads",
                "--include-zones",
                "--include-inner-copper",
                "--cut-vias-in-body",
                "--output",
            ])
            .arg(&assembly)
            .arg(board)
            .status()?;
        if !status.success() {
            return Err(io::Error::other(format!(
                "KiCad STEP export returned {status}"
            )));
        }
        // Linking publishes the completed assembly atomically and rejects an occupied path.
        fs::hard_link(&assembly, destination)
    })();
    let cleanup = fs::remove_dir_all(staging);
    result.and(cleanup)
}

fn main() -> std::process::ExitCode {
    let mut args = env::args_os().skip(1);
    let (Some(board), Some(destination), None) = (args.next(), args.next(), args.next()) else {
        eprintln!("usage: electra-step BOARD.kicad_pcb ASSEMBLY.step");
        return std::process::ExitCode::FAILURE;
    };
    match export(Path::new(&board), Path::new(&destination)) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("STEP export failed: {error}");
            std::process::ExitCode::FAILURE
        }
    }
}
