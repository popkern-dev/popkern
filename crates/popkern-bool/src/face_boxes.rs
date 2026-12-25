//! The per-face boxes a point-in-solid query takes.

use popkern_core::geometry::intersection::surface_subdivision::Aabb;
use popkern_core::topology::{BRep, FaceHandle};

/// The per-face boxes the point-in-solid queries take
/// ([`crate::point_in_solid`] and [`crate::point_in_solid_final`]): every face with surface geometry, boxed as the
/// boolean's intersection stage boxes it (trim-scale where the surface
/// allows). Callers outside the boolean had no way to build them.
pub fn body_face_aabbs(brep: &BRep) -> Vec<(FaceHandle, Aabb)> {
    crate::intersect::compute_face_aabbs(brep)
}
