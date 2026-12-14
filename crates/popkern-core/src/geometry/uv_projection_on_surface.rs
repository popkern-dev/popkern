//! The parameters of a point known to lie on a surface.

use super::uv_projection::project_point_to_uv;
use crate::geometry::Point3;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};

/// The parameters of `point`, known to lie on `surface` within `gate`:
/// [`project_point_to_uv`]'s where they do, else a free-form surface's from
/// its knot spans' own seeds; `None` where neither lands on the surface.
///
/// A cold free-form projection can succeed into the wrong basin: a
/// multi-turn helical flank walks to the adjacent turn, 0.05–0.9 of surface
/// away (PK-463), and a point beside the seam of a closed ball stopped at
/// the chart's edge 0.68 off, so a record inside a hole read on the face
/// (generated corpus CB-X3 8403).
pub fn project_point_on_surface(
    surface: &SurfaceGeometry,
    point: &Point3,
    gate: f64,
) -> Option<(f64, f64)> {
    let on = |uv: &(f64, f64)| surface.point_at(uv.0, uv.1).distance_to(point) <= gate;
    project_point_to_uv(surface, point).filter(on).or_else(|| {
        let SurfaceGeometry::Nurbs(nurbs) = surface else {
            return None;
        };
        let seeds = nurbs.projection_seeds()?;
        crate::geometry::surface::closest_point_from_seeds(nurbs, point, &seeds, (false, false), 6)
            .filter(on)
    })
}
