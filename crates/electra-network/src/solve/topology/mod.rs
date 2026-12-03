mod anchors;
mod compile;
mod neighbours;
mod rows;

use neighbours::{Index, Neighbour};
pub(super) use rows::Topology;
use rows::{Csr, FreeRow, Storage, free_fixed};

use super::Si;
