//! Exercise the public DRC wrapper with KiCad and the routed buck fixture.
//!
//! Invoke with the path to kicad-cli followed by the path to buck.kicad_pcb.
use electra_board::fabrication::{DrcOptions, KiCadCli};
use std::{env, fs, path::PathBuf};

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// The command-line boundary reports both filesystem and KiCad errors.
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let cli = KiCadCli::with_path(args.next().ok_or("missing KiCad CLI path")?);
    let source = fs::read_to_string(args.next().ok_or("missing buck board path")?)?;
    let root = env::temp_dir().join(format!("electra-drc-replay-{}", std::process::id()));
    fs::create_dir(&root)?;
    let work = Scratch(root);
    let board = work.0.join("buck.kicad_pcb");
    let reports = work.0.join("reports");
    fs::create_dir(&reports)?;
    let out = reports.join("drc.json");
    fs::write(&board, &source)?;

    let clean = cli.drc_to(&board, &out)?;
    assert!(clean.passes(), "{}", clean.raw_json);
    assert_eq!(fs::read_to_string(&out)?, clean.raw_json);
    assert_eq!(fs::read_to_string(&board)?, source);

    // Remove the sole VIN trace joining the input connector to the switch.
    let trace = "(segment (start 4 5) (end 12 5)";
    let line = source
        .lines()
        .find(|s| s.contains(trace))
        .ok_or("missing VIN trace")?;
    let open = source.replacen(line, "", 1);
    fs::write(&board, &open)?;
    let disconnected = cli.drc_to(&board, &out)?;
    assert!(!disconnected.passes());
    assert_eq!(
        disconnected.unconnected_items, 1,
        "{}",
        disconnected.raw_json
    );
    assert_eq!(fs::read_to_string(&out)?, disconnected.raw_json);
    assert_eq!(
        cli.run_drc(&board)?.unconnected_items,
        disconnected.unconnected_items
    );

    let invalid = DrcOptions {
        refill_zones: false,
        save_board: true,
    };
    assert!(cli.drc_to_with_options(&board, &out, invalid).is_err());
    assert_eq!(
        fs::read_to_string(&out).expect("invalid options removed prior report"),
        disconnected.raw_json
    );
    assert!(cli.drc_to(&board, &board).is_err());
    #[cfg(unix)]
    {
        let alias = work.0.join("board-alias");
        fs::hard_link(&board, &alias)?;
        assert!(cli.drc_to(&board, &alias).is_err());
        assert_eq!(fs::read_to_string(&alias)?, open);
        fs::remove_file(&alias)?;
        std::os::unix::fs::symlink(&board, &alias)?;
        assert!(cli.drc_to(&board, &alias).is_err());
        assert_eq!(fs::read_to_string(&alias)?, open);
    }
    assert_eq!(fs::read_to_string(&board)?, open);
    assert_eq!(fs::read_to_string(&out)?, disconnected.raw_json);

    // A failed subprocess must leave the last real report and no staging files.
    let broken = "(kicad_pcb (version";
    fs::write(&board, broken)?;
    assert!(cli.drc_to(&board, &out).is_err());
    assert_eq!(fs::read_to_string(&board)?, broken);
    assert_eq!(fs::read_to_string(&out)?, disconnected.raw_json);
    assert_eq!(fs::read_dir(&reports)?.count(), 1);
    Ok(())
}
