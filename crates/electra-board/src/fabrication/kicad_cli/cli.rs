//! The [`KiCadCli`] process wrapper: locate `kicad-cli`, spawn it, and drive `pcb drc`,
//! `pcb render`, and fabrication export subcommands.

use std::path::{Path, PathBuf};
use std::process::Command;

use super::drc::{DrcReport, try_parse};
use super::fab::FabBundle;

const DEFAULT_PROBE_PATHS: &[&str] = &[
    r"C:\Program Files\KiCad\10.0\bin\kicad-cli.exe",
    r"C:\Program Files\KiCad\9.0\bin\kicad-cli.exe",
    r"C:\Program Files\KiCad\8.0\bin\kicad-cli.exe",
    "/usr/bin/kicad-cli",
    "/usr/local/bin/kicad-cli",
    "/Applications/KiCad/KiCad.app/Contents/MacOS/kicad-cli",
];

/// Locate and invoke an external `kicad-cli` binary.
#[derive(Debug, Clone)]
pub struct KiCadCli {
    /// Path to the executable that will be spawned.
    pub path: PathBuf,
}

/// Options for KiCad PCB design-rule checking.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DrcOptions {
    /// Refill copper zones before DRC. Required when the board was modified programmatically.
    pub refill_zones: bool,
    /// Persist the refilled board. KiCad only accepts this together with `--refill-zones`.
    pub save_board: bool,
}

impl KiCadCli {
    /// Locate `kicad-cli` on `PATH` or at standard install locations.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when `kicad-cli` cannot be found on `PATH` or in default probe paths.
    pub fn locate() -> Result<Self, String> {
        if let Some(p) = locate_on_path("kicad-cli") {
            return Ok(Self { path: p });
        }
        for c in DEFAULT_PROBE_PATHS {
            let p = PathBuf::from(c);
            if is_executable_file(&p) {
                return Ok(Self { path: p });
            }
        }
        Err(format!(
            "kicad-cli not found. Searched PATH plus: {DEFAULT_PROBE_PATHS:?}. \
             Install KiCad 7+ or place kicad-cli on PATH."
        ))
    }

    /// Construct from an explicit executable path.
    #[must_use]
    pub fn with_path(path: impl Into<PathBuf>) -> Self {
        Self { path: path.into() }
    }

    fn run(&self, args: &[&str]) -> Result<String, String> {
        let output = Command::new(&self.path)
            .args(args)
            .output()
            .map_err(|e| format!("failed to spawn {}: {e}", self.path.display()))?;
        let stdout = String::from_utf8_lossy(&output.stdout).into_owned();
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
            return Err(format!(
                "kicad-cli {args:?} exited with status {}\n--- STDOUT ---\n{stdout}\n--- STDERR ---\n{stderr}",
                output.status
            ));
        }
        Ok(stdout)
    }

    /// Run `kicad-cli pcb drc` with JSON output written to a temporary file.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` if spawning fails, `kicad-cli` exits non-zero, or the report cannot
    /// be read.
    pub fn run_drc(&self, pcb: &Path) -> Result<DrcReport, String> {
        self.drc(pcb)
    }

    /// Alias for [`Self::run_drc`]: run `kicad-cli pcb drc` with JSON output to a temporary file.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` if spawning fails, `kicad-cli` exits non-zero, or the report cannot
    /// be read.
    pub fn drc(&self, pcb: &Path) -> Result<DrcReport, String> {
        self.checked_drc(pcb, None, DrcOptions::default())
    }

    /// Run design-rule check and persist the KiCad JSON report at `out_json`.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when either path is non-UTF-8, the subprocess exits non-zero, or the
    /// JSON report cannot be read.
    pub fn drc_to(&self, pcb: &Path, out_json: &Path) -> Result<DrcReport, String> {
        self.drc_to_with_options(pcb, out_json, DrcOptions::default())
    }

    /// Run design-rule check with explicit zone-refill options.
    /// Replace the prior report only after KiCad returns a valid report,
    /// including reports that describe real design violations. The input
    /// board and report must be distinct. Only KiCad may save a refill.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when either path is non-UTF-8, `--save-board` is requested without
    /// `--refill-zones`, the subprocess fails, or the JSON report cannot be read.
    pub fn drc_to_with_options(
        &self,
        pcb: &Path,
        out_json: &Path,
        options: DrcOptions,
    ) -> Result<DrcReport, String> {
        self.checked_drc(pcb, Some(out_json), options)
    }

    fn checked_drc(
        &self,
        pcb: &Path,
        destination: Option<&Path>,
        options: DrcOptions,
    ) -> Result<DrcReport, String> {
        let pcb_str = pcb
            .to_str()
            .ok_or_else(|| format!("non-utf8 pcb path: {}", pcb.display()))?;
        let parent = if let Some(out) = destination {
            if out.to_str().is_none() {
                return Err(format!("non-utf8 DRC output path: {}", out.display()));
            }
            if super::staging::aliases(pcb, out)
                .map_err(|e| format!("cannot resolve DRC paths: {e}"))?
            {
                return Err("DRC report and input board must be distinct".into());
            }
            out.parent().ok_or("missing report directory")?.to_owned()
        } else {
            std::env::temp_dir()
        };
        let stage = super::staging::Report::new(&parent)
            .map_err(|e| format!("cannot stage DRC report: {e}"))?;
        let path = stage.path();
        let args = drc_args(
            pcb_str,
            path.to_str().ok_or("non-utf8 staging path")?,
            options,
        )?;
        self.run(&args.iter().map(String::as_str).collect::<Vec<_>>())?;
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("failed to read DRC report {}: {e}", path.display()))?;
        let report = try_parse(&text).ok_or("invalid KiCad DRC report")?;
        if let Some(out) = destination {
            std::fs::rename(path, out)
                .map_err(|e| format!("cannot save {}: {e}", out.display()))?;
        }
        Ok(report)
    }

    /// Render the board as a PNG via `kicad-cli pcb render`.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when either path is non-UTF-8 or the subprocess fails.
    pub fn render(&self, pcb: &Path, out_png: &Path) -> Result<(), String> {
        let pcb_str = pcb
            .to_str()
            .ok_or_else(|| format!("non-utf8 pcb path: {}", pcb.display()))?;
        let out_str = out_png
            .to_str()
            .ok_or_else(|| format!("non-utf8 png path: {}", out_png.display()))?;
        self.run(&["pcb", "render", "--output", out_str, pcb_str])
            .map(|_| ())
    }

    /// Export Gerbers, drill files, position CSV, optional 3D render, and optional BOM into `out_dir`.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when output directories cannot be created, an input path is
    /// non-UTF-8, or a required `kicad-cli` export command fails.
    pub fn export_fab(
        &self,
        pcb: &Path,
        sch: Option<&Path>,
        out_dir: &Path,
    ) -> Result<FabBundle, String> {
        std::fs::create_dir_all(out_dir)
            .map_err(|e| format!("failed to create {}: {e}", out_dir.display()))?;
        let pcb_str = pcb
            .to_str()
            .ok_or_else(|| format!("non-utf8 pcb path: {}", pcb.display()))?;

        let gerbers = out_dir.join("gerbers");
        std::fs::create_dir_all(&gerbers)
            .map_err(|e| format!("failed to create {}: {e}", gerbers.display()))?;
        let g_out = gerbers
            .to_str()
            .ok_or_else(|| format!("non-utf8 gerber path: {}", gerbers.display()))?;
        self.run(&["pcb", "export", "gerbers", "--output", g_out, pcb_str])?;

        let drill = out_dir.join("drill");
        std::fs::create_dir_all(&drill)
            .map_err(|e| format!("failed to create {}: {e}", drill.display()))?;
        let d_out = drill
            .to_str()
            .ok_or_else(|| format!("non-utf8 drill path: {}", drill.display()))?;
        self.run(&["pcb", "export", "drill", "--output", d_out, pcb_str])?;

        let pos_path = out_dir.join("position.csv");
        let p_out = pos_path
            .to_str()
            .ok_or_else(|| format!("non-utf8 pos path: {}", pos_path.display()))?;
        self.run(&[
            "pcb", "export", "pos", "--format", "csv", "--output", p_out, pcb_str,
        ])?;

        let render_path = out_dir.join("render.png");
        let render_ok = self.render(pcb, &render_path).is_ok();

        let bom_path = out_dir.join("bom.csv");
        let bom_str = bom_path
            .to_str()
            .ok_or_else(|| format!("non-utf8 bom path: {}", bom_path.display()))?;
        let mut bom_exported = false;
        if let Some(sch) = sch {
            let sch_str = sch
                .to_str()
                .ok_or_else(|| format!("non-utf8 sch path: {}", sch.display()))?;
            if self
                .run(&["sch", "export", "bom", "--output", bom_str, sch_str])
                .is_ok()
            {
                bom_exported = true;
            }
        }

        Ok(FabBundle {
            gerber_dir: gerbers,
            drill_dir: drill,
            position_csv: pos_path,
            render_png: render_ok.then_some(render_path),
            bom_csv: bom_exported.then_some(bom_path),
        })
    }

    /// Print the `kicad-cli` version string.
    ///
    /// # Errors
    ///
    /// Returns `Err(String)` when `kicad-cli version` fails to spawn or exits non-zero.
    pub fn version(&self) -> Result<String, String> {
        self.run(&["version"])
    }
}

/// Assemble the `pcb drc` argument vector, rejecting `--save-board` without `--refill-zones`.
///
/// # Errors
///
/// Returns `Err(String)` when `options.save_board` is true while `options.refill_zones` is false.
pub fn drc_args(pcb: &str, out_json: &str, options: DrcOptions) -> Result<Vec<String>, String> {
    if options.save_board && !options.refill_zones {
        return Err("KiCad DRC --save-board requires --refill-zones".to_owned());
    }
    let mut args = vec!["pcb".to_owned(), "drc".to_owned()];
    if options.refill_zones {
        args.push("--refill-zones".to_owned());
    }
    if options.save_board {
        args.push("--save-board".to_owned());
    }
    args.extend([
        "--format".to_owned(),
        "json".to_owned(),
        "--output".to_owned(),
        out_json.to_owned(),
        pcb.to_owned(),
    ]);
    Ok(args)
}

/// Return true iff `path` resolves to a regular file (following symlinks) with executable
/// permissions on Unix.
fn is_executable_file(path: &Path) -> bool {
    let Ok(meta) = std::fs::metadata(path) else {
        return false;
    };
    if !meta.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        meta.permissions().mode() & 0o111 != 0
    }
    #[cfg(not(unix))]
    {
        true
    }
}

fn locate_in_paths(cmd: &str, path: &std::ffi::OsStr) -> Option<PathBuf> {
    if cmd.is_empty() {
        return None;
    }
    for dir in std::env::split_paths(path) {
        let direct = dir.join(cmd);
        if is_executable_file(&direct) {
            return Some(direct);
        }
        if cfg!(windows) {
            let ext = dir.join(format!("{cmd}.exe"));
            if is_executable_file(&ext) {
                return Some(ext);
            }
        }
    }
    None
}

/// Locate an executable by name on `PATH`.
#[must_use]
pub fn locate_on_path(cmd: &str) -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    locate_in_paths(cmd, &path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r12_25_is_executable_file_and_locate_in_paths_reject_dirs_and_non_exec() {
        let dir = std::env::temp_dir().join(format!("electra-r12-25-unit-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let dir_bin = dir.join("bin_dir");
        let subdir = dir_bin.join("kicad-cli");
        std::fs::create_dir_all(&subdir).unwrap();
        assert!(
            !is_executable_file(&subdir),
            "directory named kicad-cli must not be treated as an executable"
        );

        let non_exec_bin = dir.join("bin_non_exec");
        std::fs::create_dir_all(&non_exec_bin).unwrap();
        let non_exec_file = non_exec_bin.join("kicad-cli");
        std::fs::write(&non_exec_file, "#!/bin/sh\nexit 0\n").unwrap();

        let good_bin = dir.join("bin_good");
        std::fs::create_dir_all(&good_bin).unwrap();
        let good_file = good_bin.join("kicad-cli");
        std::fs::write(&good_file, "#!/bin/sh\nexit 0\n").unwrap();

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&non_exec_file, std::fs::Permissions::from_mode(0o644))
                .unwrap();
            std::fs::set_permissions(&good_file, std::fs::Permissions::from_mode(0o755)).unwrap();
            assert!(
                !is_executable_file(&non_exec_file),
                "non-executable file (0644) must not be treated as an executable"
            );
            assert!(
                is_executable_file(&good_file),
                "executable file (0755) must be accepted"
            );

            let only_bad = std::env::join_paths([&dir_bin, &non_exec_bin]).unwrap();
            assert_eq!(
                locate_in_paths("kicad-cli", &only_bad),
                None,
                "PATH containing only a directory and non-exec file must return None"
            );

            let with_good = std::env::join_paths([&dir_bin, &non_exec_bin, &good_bin]).unwrap();
            assert_eq!(
                locate_in_paths("kicad-cli", &with_good),
                Some(good_file),
                "PATH search must skip dir and non-exec file and find the executable"
            );
            assert_eq!(locate_in_paths("", &with_good), None);
        }
        #[cfg(not(unix))]
        {
            assert!(is_executable_file(&good_file));
            let only_dir = std::env::join_paths([&dir_bin]).unwrap();
            assert_eq!(locate_in_paths("kicad-cli", &only_dir), None);
            let with_good = std::env::join_paths([&dir_bin, &good_bin]).unwrap();
            assert_eq!(locate_in_paths("kicad-cli", &with_good), Some(good_file));
            assert_eq!(locate_in_paths("", &with_good), None);
        }

        let _ = std::fs::remove_dir_all(&dir);
    }
}
