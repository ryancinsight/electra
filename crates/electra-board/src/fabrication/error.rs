use std::{fmt, path::PathBuf, process::ExitStatus};

/// A manufacturing export, parse, or source-to-package mismatch.
#[derive(Debug)]
pub enum FabricationError {
    /// A file could not be read or written.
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
    /// KiCad returned a non-success status.
    Command {
        /// Executable operation.
        operation: String,
        /// Process status.
        status: ExitStatus,
        /// Standard error emitted by KiCad.
        stderr: String,
    },
    /// KiCad exceeded the export deadline and was terminated.
    CommandTimeout {
        /// Executable operation.
        operation: String,
        /// Configured deadline in seconds.
        seconds: u64,
        /// Standard error captured before termination.
        stderr: String,
    },
    /// Independent readback differs from the saved board.
    Mismatch {
        /// All observed differences.
        differences: Vec<String>,
    },
}

impl fmt::Display for FabricationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { path, source } => write!(formatter, "{}: {source}", path.display()),
            Self::Invalid { artifact, reason } => write!(formatter, "{artifact}: {reason}"),
            Self::Command {
                operation,
                status,
                stderr,
            } => write!(
                formatter,
                "{operation} returned {status}: {}",
                stderr.trim()
            ),
            Self::CommandTimeout {
                operation,
                seconds,
                stderr,
            } => {
                write!(
                    formatter,
                    "{operation} exceeded its {seconds}-second deadline: {}",
                    stderr.trim()
                )
            }
            Self::Mismatch { differences } => {
                write!(
                    formatter,
                    "fabrication readback mismatch: {}",
                    differences.join("; ")
                )
            }
        }
    }
}

impl std::error::Error for FabricationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            Self::Invalid { .. }
            | Self::Command { .. }
            | Self::CommandTimeout { .. }
            | Self::Mismatch { .. } => None,
        }
    }
}
