//! Exact boxes of cylinder, cone and sphere patches for the seeding cull.
//!
//! The seeding promotes these surfaces to a sampled net
//! (`sample_to_nurbs`: nine surface samples a direction taken as cubic
//! control points, so the seeds' patch parameters follow the chart,
//! PK-1142). That net is a smoothed copy lying inside the surface: over a
//! full period its control hull sits up to a tenth of the radius inside,
//! so patch boxes read off it miss the true surface, and the cull dropped
//! a lens lying inside both faces (measured: scene 1030, a cone 1e-2 into
//! a cylinder of radius 0.8; the cone's patch boxes began at x = 0.830
//! where the cone reaches 0.777, no candidate survived and the pair met in
//! no curve). Newton converges the candidates on the true surfaces, so
//! the cull must bound the true surface over each patch's parameter
//! rectangle, and this box does, exactly.
//!
//! At fixed v a cylinder's or cone's points are a circle in u, and at
//! fixed u they are affine in v, so a patch lies in the convex hull of its
//! two end arcs. A sphere patch's coordinate extremes lie on its four
//! boundary arcs or at the sphere's own extreme points inside it.

use std::f64::consts::{FRAC_PI_2, PI};

use crate::geometry::analytic_curves::trig_curve_box;
use crate::geometry::chart::ops::sphere_point_in_window;
use crate::geometry::intersection::surface_subdivision::Aabb;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use popkern_math::PortableMath;

/// The box of `surface` over the parameter rectangle `u` × `v`, for a
/// cylinder, cone or sphere; `None` for any other surface.
pub(crate) fn analytic_patch_box(
    surface: &SurfaceGeometry,
    u: (f64, f64),
    v: (f64, f64),
) -> Option<Aabb> {
    match surface {
        SurfaceGeometry::Cylinder { .. } | SurfaceGeometry::Cone { .. } => Some(hull(&[
            latitude_box(surface, u, v.0),
            latitude_box(surface, u, v.1),
        ])),
        SurfaceGeometry::Sphere { center, .. } => Some(sphere_patch_box(surface, *center, u, v)),
        SurfaceGeometry::Plane { .. }
        | SurfaceGeometry::Torus { .. }
        | SurfaceGeometry::Nurbs(_)
        | SurfaceGeometry::Gregory(_)
        | SurfaceGeometry::PolyhedralSpline(_) => None,
    }
}

/// The box of the u-arc at `v`, `c + a cos u + b sin u`, its centre and
/// axes read off the surface at u = 0, π/2 and π.
fn latitude_box(surface: &SurfaceGeometry, u: (f64, f64), v: f64) -> Aabb {
    let p0 = surface.point_at(0.0, v);
    let p180 = surface.point_at(PI, v);
    let c = p180 + (p0 - p180) * 0.5;
    trig_curve_box(c, p0 - c, surface.point_at(FRAC_PI_2, v) - c, u)
}

/// The box of the v-arc of a sphere at `u`: `c + A cos v + B sin v`, `A`
/// toward the pole and `B` toward the equator at `u`.
fn meridian_box(surface: &SurfaceGeometry, center: Point3, u: f64, v: (f64, f64)) -> Aabb {
    let a = surface.point_at(u, 0.0) - center;
    let b = surface.point_at(u, FRAC_PI_2) - center;
    trig_curve_box(center, a, b, v)
}

fn sphere_patch_box(
    surface: &SurfaceGeometry,
    center: Point3,
    u: (f64, f64),
    v: (f64, f64),
) -> Aabb {
    let mut boxes = vec![
        latitude_box(surface, u, v.0),
        latitude_box(surface, u, v.1),
        meridian_box(surface, center, u.0, v),
        meridian_box(surface, center, u.1, v),
    ];
    let axis_tip = surface.point_at(0.0, 0.0) - center;
    let e1 = surface.point_at(0.0, FRAC_PI_2) - center;
    let e2 = surface.point_at(FRAC_PI_2, FRAC_PI_2) - center;
    let r = axis_tip.length();
    let (u_lo, u_hi) = (u.0.min(u.1), u.0.max(u.1));
    let (v_lo, v_hi) = (v.0.min(v.1), v.0.max(v.1));
    if r > 0.0 {
        for k in 0..3 {
            for sign in [-1.0, 1.0] {
                let mut d = [0.0; 3];
                d[k] = sign * r;
                let e = Vec3::new(d[0], d[1], d[2]);
                let colatitude = (e.dot(&axis_tip) / (r * r)).clamp(-1.0, 1.0).pacos();
                let longitude = e.dot(&e2).patan2(e.dot(&e1));
                if sphere_point_in_window(colatitude, longitude, (u_lo, u_hi), (v_lo, v_hi)) {
                    let q = center + e;
                    boxes.push(Aabb { min: q, max: q });
                }
            }
        }
    }
    hull(&boxes)
}

fn hull(boxes: &[Aabb]) -> Aabb {
    let corners: Vec<Point3> = boxes.iter().flat_map(|b| [b.min, b.max]).collect();
    Aabb::from_points(&corners).unwrap_or(Aabb {
        min: Point3::new(0.0, 0.0, 0.0),
        max: Point3::new(0.0, 0.0, 0.0),
    })
}

#[cfg(test)]
#[path = "analytic_patch_box_tests.rs"]
mod tests;
