#![warn(missing_docs)]

//! popkern-core: Core topology, geometry, and validation for the popkern BRep kernel.
//!
//! This crate provides the foundational data structures for boundary representation
//! (BRep) solid modeling: topological entities (Vertex, Edge, Face, Shell, Solid),
//! geometric entities (Point, Curve, Surface), and validation utilities.

pub mod adaptive_precision;
pub mod answer;
pub mod attempt;
pub mod cancellation;
pub mod check_finite;
pub mod constructors;
pub mod decision;
pub mod diagnostics;
pub mod error;
pub mod euler;
pub mod geometry;
pub mod healing;
pub mod mechanism;
pub mod naming;
pub mod naming_criteria;
pub mod naming_from_history;
pub mod naming_lineage;
pub mod naming_provenance;
pub mod naming_resolve;
mod naming_store;
mod naming_ties;
pub mod precision;
pub mod progress;
pub mod resolution;
/// The resolution over the one the kernel's constants were tuned at
/// ([`resolution::tuned_scale`]), at the crate root for the many
/// thresholds that read it.
pub use resolution::tuned_scale;
pub mod time;
pub mod tolerance;
pub mod topology;
pub mod trace;
pub mod validation;
