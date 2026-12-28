//! Whether an edge's curve needs rewriting, and which way round it goes.

use popkern_core::geometry::curve::{CurveEval, CurveGeometry, CurveOnEdge};
use popkern_core::geometry::surface::SurfaceGeometry;
use popkern_core::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

/// How far `p` lies off a surface with a distance in closed form, `None`
/// for any other. Balls and rings once had no answer here, so every rim on a
/// dome read as stale: a chamfer on the other end of a domed pin rewrote the
/// lower half of the dome's rim as a second copy of the upper half, and the
/// thread cut after it lost the dome.
pub(super) fn off_simple_surface(surface: &SurfaceGeometry, p: &Point3) -> Option<f64> {
    // The distance along a unit axis and the distance off it.
    let along_and_off = |from: &Point3, axis: &Vec3| {
        let axis = axis.normalized()?;
        let d = *p - *from;
        let along = d.dot(&axis);
        Some((along, (d - axis * along).length()))
    };
    match surface {
        SurfaceGeometry::Plane { origin, normal, .. } => {
            Some((*p - *origin).dot(&normal.normalized()?).abs())
        }
        SurfaceGeometry::Cylinder {
            origin,
            axis,
            radius,
        } => Some((along_and_off(origin, axis)?.1 - radius).abs()),
        SurfaceGeometry::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let (along, off) = along_and_off(apex, axis)?;
            Some((off - along.abs() * half_angle.ptan().abs()).abs())
        }
        SurfaceGeometry::Sphere { center, radius, .. } => {
            Some((p.distance_to(center) - radius).abs())
        }
        SurfaceGeometry::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => {
            let (along, off) = along_and_off(center, axis)?;
            Some(((off - major_radius).phypot(along) - minor_radius).abs())
        }
        SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => None,
    }
}

/// Whether `curve` over `window` leaves its chord on the side opposite to
/// `prior`: the other half of the ring the two are pieces of. A straight
/// `prior` takes no side.
pub(super) fn bends_the_other_way(
    prior: &CurveOnEdge,
    curve: &CurveGeometry,
    window: (f64, f64),
) -> bool {
    let bow = |c: &CurveGeometry, (t0, t1): (f64, f64)| {
        let (a, b) = (c.point_at(t0), c.point_at(t1));
        c.point_at(0.5 * (t0 + t1)) - (a + (b - a) * 0.5)
    };
    let (was, is) = (
        bow(&prior.geometry, (prior.t_start, prior.t_end)),
        bow(curve, window),
    );
    was.dot(&is) < 0.0
}

#[cfg(test)]
#[path = "edge_reconcile_side_tests.rs"]
mod tests;
