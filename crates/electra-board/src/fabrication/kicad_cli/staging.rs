//! Private staging in the destination filesystem allows a single rename.
use std::{
    fs, io,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

pub(super) struct Report(PathBuf);

impl Report {
    pub(super) fn new(parent: &Path) -> io::Result<Self> {
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        loop {
            let seq = SEQ.fetch_add(1, Ordering::Relaxed);
            let dir = parent.join(format!(".electra-drc-{}-{seq}", std::process::id()));
            match builder.create(&dir) {
                Ok(()) => return Ok(Self(dir.join("report.json"))),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        }
    }
    pub(super) fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for Report {
    fn drop(&mut self) {
        // Remove only the run's own file and its now-empty private directory.
        let _ = fs::remove_file(&self.0);
        if let Some(parent) = self.0.parent() {
            let _ = fs::remove_dir(parent);
        }
    }
}

/// Canonical paths cover relative paths and symbolic links. On Unix the
/// filesystem identity also detects independent hard links to the input.
/// A rename always replaces a directory entry without writing through it.
pub(super) fn aliases(input: &Path, output: &Path) -> io::Result<bool> {
    let source = input.canonicalize()?;
    let destination = match output.canonicalize() {
        Ok(path) => path,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(e),
    };
    if source == destination {
        return Ok(true);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let a = source.metadata()?;
        let b = destination.metadata()?;
        Ok((a.dev(), a.ino()) == (b.dev(), b.ino()))
    }
    #[cfg(not(unix))]
    Ok(false)
}
