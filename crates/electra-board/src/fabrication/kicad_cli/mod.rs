//! External `kicad-cli` wrapper for DRC, rendering, and fabrication export.

pub mod cli;
pub mod drc;
pub mod fab;
mod staging;

pub use cli::{DrcOptions, KiCadCli};
pub use drc::{DrcDefectCount, DrcReport, parse_drc_json};
pub use fab::FabBundle;
