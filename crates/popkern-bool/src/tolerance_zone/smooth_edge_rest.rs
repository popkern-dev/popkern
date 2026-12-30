//! An edge its body runs on smoothly over (a chart's seam, the join of two
//! faces tangent there) is no ridge: resting on another face it says nothing
//! of the body touching it. Where the surface under the edge runs through
//! the other face, the two cross there and the edge runs along their curve
//! for a moment. Two balls a tolerance or so inside a tangent crossing meet
//! in two loops clear of each other; the seam of one, grazing a loop, was
//! read as the bodies touching (corpus BB-V 10101106). A surface that does
//! touch the face there is the contact search's to find.

use popkern_core::geometry::curve::CurveEval as _;
use popkern_core::geometry::surface::{SurfaceEval as _, SurfaceGeometry};
use popkern_core::geometry::uv_projection::project_point_to_uv_near;
use popkern_core::geometry::{Point3, Vec3};
use popkern_core::topology::{BRep, EdgeHandle};

/// The sine two faces may meet at along an edge and still run on into each
/// other: far over the rounding of normals, far under any drawn ridge.
const SMOOTH: f64 = 1.0e-6;

/// How far `p` stands from `surface`, along its normal, near chart point
/// `near`.
pub(super) fn signed_distance(
    surface: &SurfaceGeometry,
    p: &Point3,
    near: (f64, f64),
) -> Option<f64> {
    let (u, v) = project_point_to_uv_near(surface, p, near.0, near.1)?;
    let n = surface.normal_at(u, v).normalized()?;
    Some((*p - surface.point_at(u, v)).dot(&n))
}

/// Whether the body runs on smoothly over `edge` at `p` on it: a seam, or two
/// faces tangent there. `None` where a face has no normal.
pub(crate) fn is_smooth_at(brep: &BRep, edge: EdgeHandle, p: &Point3) -> Option<bool> {
    let (f1, f2) = crate::intersect_edge_face::faces_of_edge(brep, edge)?;
    let outward = |f| {
        let s = brep.faces.get(f)?.surface.as_ref()?;
        let (u, v) = s.geometry.closest_point(p)?;
        let n = s.geometry.normal_at(u, v).normalized()?;
        Some(if s.orientation { n } else { -n })
    };
    Some(run_on(outward(f1)?, outward(f2)?))
}

/// Whether two faces of these outward normals run on into each other.
fn run_on(n1: Vec3, n2: Vec3) -> bool {
    n1.dot(&n2) > 0.0 && n1.cross(&n2).length() <= SMOOTH
}

/// Whether `edge` of `brep` is smooth at its parameter `t` and the surface
/// under it runs there from one side of `other` (read near its chart point
/// `near`) to the other: stepping off the edge both ways across it, both
/// feet come to stand past `reach`, on opposite sides. Two that part from
/// `other` by less over the edge's whole length cross nowhere that can be
/// told.
pub(super) fn runs_through(
    brep: &BRep,
    (edge, t): (EdgeHandle, f64),
    (other, near): (&SurfaceGeometry, (f64, f64)),
    reach: f64,
) -> bool {
    through(brep, (edge, t), (other, near), reach).unwrap_or(false)
}

fn through(
    brep: &BRep,
    (edge, t): (EdgeHandle, f64),
    (other, near): (&SurfaceGeometry, (f64, f64)),
    reach: f64,
) -> Option<bool> {
    let curve = brep.edges.get(edge)?.curve.as_ref()?;
    let p = curve.geometry.point_at(t);
    let along = curve.geometry.tangent_at(t).normalized()?;
    let (f1, f2) = crate::intersect_edge_face::faces_of_edge(brep, edge)?;
    // Each face's surface, the chart point there and its outward normal.
    let under = |f| {
        let s = brep.faces.get(f)?.surface.as_ref()?;
        let uv = s.geometry.closest_point(&p)?;
        let n = s.geometry.normal_at(uv.0, uv.1).normalized()?;
        Some((&s.geometry, uv, if s.orientation { n } else { -n }))
    };
    let sides = [under(f1)?, under(f2)?];
    let (n1, n2) = (sides[0].2, sides[1].2);
    if !run_on(n1, n2) {
        return Some(false);
    }
    let length = curve
        .geometry
        .point_at(curve.t_start)
        .distance_to(&p)
        .max(curve.geometry.point_at(curve.t_end).distance_to(&p));
    let opposite = |(surface, uv, normal): (&SurfaceGeometry, (f64, f64), Vec3)| {
        let across = normal.cross(&along).normalized()?;
        let foot = |step: f64| {
            let (u, v) = project_point_to_uv_near(surface, &(p + across * step), uv.0, uv.1)?;
            signed_distance(other, &surface.point_at(u, v), near)
        };
        let mut step = 1.0e-6 * length;
        while step <= length {
            let (left, right) = (foot(-step)?, foot(step)?);
            if left.abs() > reach && right.abs() > reach {
                return Some(left.signum() != right.signum());
            }
            step *= 4.0;
        }
        // It parts from `other` on both sides nowhere along the edge.
        Some(false)
    };
    Some(opposite(sides[0])? && opposite(sides[1])?)
}

#[cfg(test)]
#[path = "smooth_edge_rest_tests.rs"]
mod tests;
