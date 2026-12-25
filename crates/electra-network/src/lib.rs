//! Linear network primitives shared by electrical and hydraulic adapters.
//! Endpoints are dense zero-based node indices. Each connected component
//! requires a prescribed potential; positive injection enters a node.
mod branch;
mod csr;
mod relaxation;
mod solve;
pub use branch::Branch;
pub use csr::{CompactEntry, IndexedRowCursors, RowCursors, RowOffset};
pub use relaxation::{RelaxationRow, sweep};
pub use solve::{Error, OperatingPoint, PreparedNetwork, Solution, SolveOptions, solve};
