//! The cone-support corner fixture (split from the live tests under the
//! 500-line file budget).

use super::{incident_face, perpendicular, vertex_at};
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, VertexHandle};

/// A unit cube whose face at the origin corner is replaced by a cone
/// through that vertex, and the vertex.
pub(super) fn cone_support_cube() -> (BRep, VertexHandle) {
    let mut cube = BRep::unit_cube(Tolerance::default()).expect("cube");
    let vertex = vertex_at(&cube, 0.0, 0.0, 0.0);
    let face = incident_face(&cube, vertex);
    let normal = match &cube.faces[face].surface.as_ref().expect("surface").geometry {
        SurfaceGeometry::Plane { normal, .. } => normal.normalized().expect("normal"),
        _ => panic!("fixture face is planar"),
    };
    let position = cube.vertices[vertex].position;
    cube.faces[face].surface.as_mut().expect("surface").geometry =
        cone_through_vertex_with_normal(position, normal);
    (cube, vertex)
}

pub(super) fn cone_through_vertex_with_normal(vertex: Point3, normal: Vec3) -> SurfaceGeometry {
    let half_angle = std::f64::consts::FRAC_PI_4;
    let tangent = perpendicular(normal);
    let axis = (tangent * half_angle.cos() - normal * half_angle.sin())
        .normalized()
        .expect("cone axis");
    let radial_direction = (normal + axis * half_angle.sin())
        .normalized()
        .expect("cone radial direction");
    let apex = vertex - radial_direction * half_angle.tan() - axis;
    SurfaceGeometry::Cone {
        apex,
        axis,
        half_angle,
    }
}
