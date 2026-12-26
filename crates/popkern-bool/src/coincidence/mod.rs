//! Which faces of two bodies are one place.
//!
//! Faces that are one place meet in an area, not a curve, so no solver has an
//! answer for them. They are found first ([`detect`]), once for a whole
//! operation, and held in a [`CoincidenceMap`] that the solve, the
//! arrangement and the classification all read: a pair in it is not solved,
//! and a pair outside it is.

pub mod types;

pub(crate) mod classify;
pub(crate) mod detect;
pub(crate) mod edge_box;
pub(crate) mod fit;
pub(crate) mod groups;
pub(crate) mod shared_area;

pub use fit::{Fitted, gap_to_close};
pub use types::CoincidenceMap;

#[cfg(test)]
#[path = "coincidence_tests.rs"]
mod tests;
