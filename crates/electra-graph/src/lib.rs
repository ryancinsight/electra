//! Graphs of circuits: what depends on what, how long it takes, and what causes what.
//!
//! - [`Digraph`]: order of dependencies, loops, and the blocks that have to be solved together.
//! - [`DelayGraph`]: earliest and latest arrival of events, and the exact range of the time
//!   between two events whose paths share parts.
//! - [`CausalGraph`]: causes with hidden variables, selection and feedback. It gives the
//!   [`MixedGraph`] of the variables that are seen (a maximal ancestral graph), and [`discover`]
//!   finds from independences what all such graphs have in common (a partial ancestral graph).
//!
//! The simulation of a circuit does not need these graphs. Its equations are solved together,
//! whichever way its signals flow.
mod causal;
mod delay;
mod digraph;
mod discovery;
mod mixed;
mod observations;

pub use causal::{CausalError, CausalGraph, Role, Variable};
pub use delay::{Arrivals, DelayError, DelayGraph, Gap, Path, Point, Requirement, Slack};
pub use digraph::Digraph;
pub use discovery::{Independence, Pag, discover};
pub use mixed::{Mark, MixedGraph};
pub use observations::{Observations, ObservationsError};
