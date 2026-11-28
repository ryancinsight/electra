//! Portable command replay against a prior versioned project snapshot.
use electra_metis_probe::workbench::Workbench;
use electra_schematic::Schematic;
use std::{fs, io::Cursor};

const EARLIER_V3_PROJECT: &[u8] = include_bytes!("fixtures/prior-divider-v3.elcp");

fn select(workbench: &mut Workbench<'_>, row: u32) {
    let point = [25., f64::from(row) * 22. + 7.];
    workbench.press(point).expect("press project row");
    workbench.release(point).expect("release project row");
}

#[test]
fn replays_prior_project_edit_and_analytical_change_through_commands() {
    let project = std::env::temp_dir().join(format!(
        "electra-prior-workflow-{}.elcp",
        std::process::id()
    ));
    fs::write(&project, EARLIER_V3_PROJECT).expect("write earlier project");
    let mut model = Schematic::default();
    let mut workbench = Workbench::new(&mut model);
    workbench
        .execute("open", &project)
        .expect("open prior project");
    select(&mut workbench, 3);
    let before = workbench
        .execute("simulate", &project)
        .expect("simulate prior project");
    assert!(before.contains("voltage=0.5 V"), "{before}");
    workbench
        .execute("bind R2k 1 2", &project)
        .expect("edit component");
    let after = workbench
        .execute("simulate", &project)
        .expect("simulate edited project");
    assert!(after.contains("voltage=0.3333333333333333 V"), "{after}");
    assert_ne!(before, after);
    workbench
        .execute("save", &project)
        .expect("save edited project");
    let saved = fs::read(&project).expect("read edited project");
    workbench
        .execute("export", &project)
        .expect("export circuit deck");
    workbench
        .execute("open", &project)
        .expect("reopen edited project");
    select(&mut workbench, 3);
    assert_eq!(
        workbench
            .execute("simulate", &project)
            .expect("re-simulate"),
        after
    );
    assert_eq!(fs::read(&project).expect("read reopened project"), saved);
    fs::remove_file(project.with_extension("cir")).expect("remove exported deck");
    fs::remove_file(project).expect("remove project");
}

#[test]
fn prior_fixture_is_rejected_if_truncated_before_replay() {
    let mut truncated = EARLIER_V3_PROJECT.to_vec();
    truncated.truncate(truncated.len() - 3);
    let error = match Schematic::read_connectivity(Cursor::new(truncated)) {
        Ok(_) => panic!("truncated fixture must fail"),
        Err(error) => error,
    };
    assert_eq!(error.kind(), std::io::ErrorKind::UnexpectedEof);
}
