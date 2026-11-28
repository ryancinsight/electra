use super::{
    BoardSnapshot, FabricationError, PackageSummary, assembly, gerber::FileFunction, invalid,
    verify, verify_package,
};
use std::{
    fs::File,
    path::Path,
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const KICAD_DEADLINE: Duration = Duration::from_secs(240);
const EXIT_CHECK_INTERVAL: Duration = Duration::from_millis(20);

/// Export and independently read back a manufacturing package from a saved KiCad board.
///
/// The output path must not exist. A failed export removes only the directory created by this call.
pub fn export_package(
    kicad_cli: &Path,
    board: &Path,
    output: &Path,
    snapshot: &BoardSnapshot,
) -> Result<PackageSummary, FabricationError> {
    if !board.is_file() {
        return Err(invalid(
            board.display().to_string(),
            "saved KiCad board does not exist",
        ));
    }
    if output.exists() {
        return Err(invalid(
            output.display().to_string(),
            "output path already exists",
        ));
    }
    std::fs::create_dir(output).map_err(|source| FabricationError::Io {
        path: output.to_path_buf(),
        source,
    })?;
    let result = export_created(kicad_cli, board, output, snapshot);
    if result.is_err() {
        std::fs::remove_dir_all(output).map_err(|source| FabricationError::Io {
            path: output.to_path_buf(),
            source,
        })?;
    }
    result
}

fn export_created(
    kicad_cli: &Path,
    board: &Path,
    output: &Path,
    snapshot: &BoardSnapshot,
) -> Result<PackageSummary, FabricationError> {
    let expires = Instant::now() + KICAD_DEADLINE;
    let stderr = output.join(".kicad-stderr");
    let mut plotted_layers = snapshot.layers.join(",");
    plotted_layers.push_str(",Edge.Cuts");
    run(
        kicad_cli,
        "Gerber export",
        &[
            "pcb",
            "export",
            "gerbers",
            "--output",
            path(output)?,
            "--layers",
            &plotted_layers,
            "--precision",
            "6",
            "--no-protel-ext",
            "--disable-aperture-macros",
            path(board)?,
        ],
        &stderr,
        expires,
    )?;
    run(
        kicad_cli,
        "drill export",
        &[
            "pcb",
            "export",
            "drill",
            "--output",
            path(output)?,
            "--format",
            "excellon",
            "--drill-origin",
            "absolute",
            "--excellon-zeros-format",
            "decimal",
            "--excellon-units",
            "mm",
            "--excellon-separate-th",
            path(board)?,
        ],
        &stderr,
        expires,
    )?;
    let placement = output.join("placement.pos");
    run(
        kicad_cli,
        "placement export",
        &[
            "pcb",
            "export",
            "pos",
            "--output",
            path(&placement)?,
            "--side",
            "both",
            "--format",
            "ascii",
            "--units",
            "mm",
            "--exclude-dnp",
            path(board)?,
        ],
        &stderr,
        expires,
    )?;
    let bom = output.join("bom.csv");
    std::fs::write(
        &bom,
        assembly::write_bom(&assembly::bom_from_snapshot(snapshot)),
    )
    .map_err(|source| FabricationError::Io { path: bom, source })?;
    write_layer_map(output, &snapshot.layers)?;
    verify_package(output, snapshot)
}

fn write_layer_map(path: &Path, layers: &[String]) -> Result<(), FabricationError> {
    let mut gerbers = verify::gerber_files(path)?;
    gerbers.sort_by_key(|(_, layer)| match layer.function {
        FileFunction::Copper { index } => index,
        FileFunction::Profile => usize::MAX,
    });
    let copper = gerbers
        .iter()
        .filter(|(_, layer)| matches!(layer.function, FileFunction::Copper { .. }))
        .collect::<Vec<_>>();
    if copper.len() != layers.len() {
        return Err(invalid(
            "Gerber package",
            "copper file count differs from the enabled layer count",
        ));
    }
    let mut output = String::from("Index,Layer,File\n");
    for (position, (file, layer)) in copper.into_iter().enumerate() {
        let FileFunction::Copper { index } = layer.function else {
            return Err(invalid("Gerber package", "profile entered the layer map"));
        };
        if index != position + 1 {
            return Err(invalid("Gerber package", "copper files are not contiguous"));
        }
        output.push_str(&format!(
            "{index},\"{}\",\"{}\"\n",
            layers[position].replace('"', "\"\""),
            file.replace('"', "\"\"")
        ));
    }
    let map = path.join("layer-map.csv");
    std::fs::write(&map, output).map_err(|source| FabricationError::Io { path: map, source })
}

fn run(
    kicad_cli: &Path,
    operation: &str,
    arguments: &[&str],
    stderr_path: &Path,
    expires: Instant,
) -> Result<(), FabricationError> {
    let stderr = File::create(stderr_path).map_err(|source| FabricationError::Io {
        path: stderr_path.to_path_buf(),
        source,
    })?;
    let mut child = Command::new(kicad_cli)
        .args(arguments)
        .stdout(Stdio::null())
        .stderr(stderr)
        .spawn()
        .map_err(|source| FabricationError::Io {
            path: kicad_cli.to_path_buf(),
            source,
        })?;
    let status = loop {
        let now = Instant::now();
        if now >= expires {
            child.kill().map_err(|source| FabricationError::Io {
                path: kicad_cli.to_path_buf(),
                source,
            })?;
            child.wait().map_err(|source| FabricationError::Io {
                path: kicad_cli.to_path_buf(),
                source,
            })?;
            let stderr = take_stderr(stderr_path)?;
            return Err(FabricationError::CommandTimeout {
                operation: operation.to_owned(),
                seconds: KICAD_DEADLINE.as_secs(),
                stderr,
            });
        }
        if let Some(status) = child.try_wait().map_err(|source| FabricationError::Io {
            path: kicad_cli.to_path_buf(),
            source,
        })? {
            break status;
        }
        thread::park_timeout(EXIT_CHECK_INTERVAL.min(expires - now));
    };
    let stderr = take_stderr(stderr_path)?;
    if status.success() {
        Ok(())
    } else {
        Err(FabricationError::Command {
            operation: operation.to_owned(),
            status,
            stderr,
        })
    }
}

fn take_stderr(path: &Path) -> Result<String, FabricationError> {
    let bytes = std::fs::read(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    std::fs::remove_file(path).map_err(|source| FabricationError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn path(value: &Path) -> Result<&str, FabricationError> {
    value
        .to_str()
        .ok_or_else(|| invalid(value.display().to_string(), "path is not valid UTF-8"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_deadline_terminates_the_child() {
        let executable =
            std::env::current_exe().expect("invariant: test process has an executable");
        let stderr = std::env::temp_dir().join(format!(
            "electra-fabrication-timeout-{}.stderr",
            std::process::id()
        ));
        let error = run(
            &executable,
            "deadline probe",
            &["--list"],
            &stderr,
            Instant::now(),
        )
        .expect_err("expired aggregate deadline must terminate the child");
        assert!(matches!(
            error,
            FabricationError::CommandTimeout {
                operation,
                seconds: 240,
                ..
            } if operation == "deadline probe"
        ));
    }
}
