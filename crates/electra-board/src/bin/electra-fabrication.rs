//! Export or inspect an independently readable manufacturing package.
use electra_board::fabrication::{BoardSnapshot, export_package, inspect_package, verify_package};
use std::{io::Read, path::PathBuf};

fn main() {
    if let Err(error) = execute() {
        eprintln!("{error}");
        std::process::exit(2);
    }
}

fn execute() -> Result<(), Box<dyn std::error::Error>> {
    let mut arguments = std::env::args_os().skip(1);
    let operation = arguments
        .next()
        .and_then(|value| value.into_string().ok())
        .ok_or_else(usage)?;
    match operation.as_str() {
        "export" => {
            let kicad_cli = next_path(&mut arguments)?;
            let board = next_path(&mut arguments)?;
            let output = next_path(&mut arguments)?;
            end(&mut arguments)?;
            let snapshot = read_snapshot()?;
            print_summary(&export_package(&kicad_cli, &board, &output, &snapshot)?);
        }
        "verify" => {
            let package = next_path(&mut arguments)?;
            end(&mut arguments)?;
            let snapshot = read_snapshot()?;
            print_summary(&verify_package(&package, &snapshot)?);
        }
        "inspect" => {
            let package = next_path(&mut arguments)?;
            end(&mut arguments)?;
            print_summary(&inspect_package(&package)?);
        }
        _ => return Err(usage().into()),
    }
    Ok(())
}

const USAGE: &str = "usage: electra-fabrication export <kicad-cli> <board.kicad_pcb> <new-output-dir> | verify <package-dir> | inspect <package-dir>; export and verify read the board snapshot CSV from stdin";

fn next_path(
    arguments: &mut impl Iterator<Item = std::ffi::OsString>,
) -> Result<PathBuf, Box<dyn std::error::Error>> {
    arguments
        .next()
        .map(PathBuf::from)
        .ok_or_else(|| usage().into())
}

fn end(
    arguments: &mut impl Iterator<Item = std::ffi::OsString>,
) -> Result<(), Box<dyn std::error::Error>> {
    if arguments.next().is_some() {
        Err(usage().into())
    } else {
        Ok(())
    }
}

fn usage() -> std::io::Error {
    std::io::Error::other(USAGE)
}

fn read_snapshot() -> Result<BoardSnapshot, Box<dyn std::error::Error>> {
    let mut source = String::new();
    std::io::stdin().read_to_string(&mut source)?;
    Ok(BoardSnapshot::parse(&source)?)
}

fn print_summary(summary: &electra_board::fabrication::PackageSummary) {
    println!("grid_nm\t{}", summary.grid_nm.0);
    println!("layers\t{}", summary.copper_layers.join(","));
    println!("pads\t{}", summary.pad_count);
    println!("plated_holes\t{}", summary.plated_hole_count);
    println!("non_plated_holes\t{}", summary.non_plated_hole_count);
    println!("bom_designators\t{}", summary.bom_designator_count);
    println!("placements\t{}", summary.placement_count);
}
