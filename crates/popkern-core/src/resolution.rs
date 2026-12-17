//! The kernel's one resolution (FD3, docs/architecture/fixed-resolution.md).
//!
//! As in Parasolid, the kernel holds one linear resolution and one length
//! unit: no body, document or operation chooses another. Two things within
//! the resolution are one place; sloppy data is carried only by the
//! tolerances stamped on the edges and vertices that need them (the
//! tolerance contract, PK-1382), and fitting or approximation tolerances
//! are explicit per operation. [`crate::tolerance::Tolerance::default`]
//! is this resolution with the quantities derived from it.
//!
//! The migration keeps today's value until every length decision reads
//! the resolution, then moves the kernel to the metre and the resolution
//! to 1e-8 m in one step, with documents converting their units at the
//! boundary (docs/architecture/fixed-resolution.md, stage S3).

/// The linear resolution, in kernel length units: two points this close
/// are one place.
pub const LINEAR: f64 = 1e-6;
