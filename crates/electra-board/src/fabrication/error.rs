use std::{fmt, path::PathBuf};

/// A manufacturing artifact could not be read or parsed.
#[derive(Debug)]
pub enum FabricationError {
    /// A file could not be read.
    Io {
        /// Path being accessed.
        path: PathBuf,
        /// Operating-system failure.
        source: std::io::Error,
    },
    /// An artifact violates its declared format contract.
    Invalid {
        /// Artifact or protocol field.
        artifact: String,
        /// Violated rule.
        reason: String,
    },
}

impl fmt::Display for FabricationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { path, source } => write!(formatter, "{}: {source}", path.display()),
            Self::Invalid { artifact, reason } => write!(formatter, "{artifact}: {reason}"),
        }
    }
}

impl std::error::Error for FabricationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            Self::Invalid { .. } => None,
        }
    }
}
