//! Recover a saved historical project after its writer exits during staging.
use super::save;
use electra_schematic::Schematic;
use std::{
    fs,
    io::{Cursor, Write},
    path::Path,
    process::{Command, exit},
};

const PRIOR: &[u8] = include_bytes!("../../tests/fixtures/prior-divider-v3.elcp");
const ROLE: &str = "ELECTRA_SAVE_TEST_CHILD";
const PATH: &str = "ELECTRA_SAVE_TEST_PATH";
const INTERRUPTED_EXIT: i32 = 74;

fn edited_project() -> Schematic {
    let mut model = Schematic::read_connectivity(Cursor::new(PRIOR)).unwrap();
    model.bind_model(2, "R2k".into(), vec![1, 2]).unwrap();
    model
}

fn encoded_replacement() -> Vec<u8> {
    let mut bytes = Vec::new();
    edited_project().write_connectivity(&mut bytes).unwrap();
    bytes
}

fn child(role: &str, path: &Path) -> Option<i32> {
    Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "workbench::recovery::interrupted_save_reopens_the_prior_project",
        ])
        .env(ROLE, role)
        .env(PATH, path)
        .status()
        .unwrap()
        .code()
}

#[test]
fn interrupted_save_reopens_the_prior_project() {
    if let Some(role) = std::env::var_os(ROLE) {
        let path = std::path::PathBuf::from(std::env::var_os(PATH).unwrap());
        match role.to_str().unwrap() {
            "write" => {
                let bytes = encoded_replacement();
                save(&path, |out| {
                    out.write_all(&bytes[..bytes.len() / 2])?;
                    out.flush()?;
                    out.get_ref().sync_all()?;
                    // Leave before rename or any Rust cleanup can run.
                    exit(INTERRUPTED_EXIT)
                })
                .unwrap();
                unreachable!("invariant: the staged writer exits before save returns");
            }
            "recover" => {
                let mut model =
                    Schematic::read_connectivity(fs::File::open(&path).unwrap()).unwrap();
                assert_eq!(model.model(2).unwrap().name(), "R1k");
                model.bind_model(2, "R2k".into(), vec![1, 2]).unwrap();
                save(&path, |out| model.write_connectivity(out)).unwrap();
            }
            _ => panic!("unknown save test child"),
        }
        return;
    }
    let dir = std::env::temp_dir().join(format!("electra-interrupted-save-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let path = dir.join("divider.elcp");
    fs::write(&path, PRIOR).unwrap();
    assert_eq!(child("write", &path), Some(INTERRUPTED_EXIT));
    assert_eq!(fs::read(&path).unwrap(), PRIOR);
    let artifacts: Vec<_> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|entry| entry != &path)
        .collect();
    let [staged] = artifacts.as_slice() else {
        panic!("expected one abandoned staging file")
    };
    let replacement = encoded_replacement();
    assert_eq!(
        fs::read(staged).unwrap(),
        &replacement[..replacement.len() / 2]
    );
    assert_eq!(child("recover", &path), Some(0));
    assert_eq!(fs::read(&path).unwrap(), replacement);
    fs::remove_file(staged).unwrap();
    fs::remove_file(path).unwrap();
    fs::remove_dir(dir).unwrap();
}
