//! Imprinting infrastructure for the boolean pipeline.
//!
//! Provides utilities for snap-to-existing (vertex merging) and shared
//! geometry validation. These are consumed by the graph-merge pipeline and
//! the assembly phase to produce watertight output.

pub mod edge_validity;
pub mod micro_edge;
pub mod shared_geometry;
pub mod snap;

#[cfg(test)]
#[path = "imprint_tests.rs"]
mod tests;
