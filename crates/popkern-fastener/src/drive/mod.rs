//! Screw drive recesses (PK-1414): the socket a screwdriver turns, cut
//! into any surface of a solid.
//!
//! A [`DriveSpec`] names a style and its governing size; [`bit`] builds
//! the matching driver point as a solid (+Z into the material, the
//! origin on the surface) and [`drive_recess`] places it and takes it
//! away. [`drive_axis_on_face`] finds the axis from a face.
//!
//! Every wall is exact: planes, cylinders and cones. Cross points are
//! made as ISO 8764-1 draws them, a coned blank less its tilted flutes.

mod bit;
mod cross;
mod outline;
mod placement;
mod recess;
mod sizes;
mod spec;

pub use placement::drive_axis_on_face;
pub use recess::{DriveRecessOptions, drive_recess, drive_recess_by_matching};
pub use spec::{DriveSpec, DriveStyle};

#[cfg(test)]
#[path = "drive_tests.rs"]
mod tests;
