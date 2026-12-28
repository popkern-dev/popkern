//! Extended boolean operations beyond union/intersection/subtraction.

pub mod contact;
pub mod face_level;
pub(crate) mod half_space;
pub mod imprint;
mod imprint_classify;
mod imprint_outlines;
pub mod interference;
mod meeting_curves;
pub mod plane_section;
pub mod section;
pub mod self_intersect;
pub mod self_trim;
pub mod split_slice;

#[cfg(test)]
#[path = "ops_tests.rs"]
mod tests;
