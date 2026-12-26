//! Analytic cylinder–sphere intersection solver (coaxial case: the
//! sphere's centre lies on the cylinder axis).
//!
//! Three exact regimes, by sphere radius `rs` against cylinder radius
//! `rc`:
//!
//! - `rs < rc`: the sphere sits inside the cylinder — no intersection.
//! - `rs == rc` (within the linear tolerance): the sphere touches the
//!   cylinder along one tangent circle at the centre's axial station.
//!   Under the tangency-silent contract this emits nothing — and that
//!   is precisely the case that motivated this arm: a straight-edge
//!   fillet cylinder meeting its own corner sphere (same rolling-ball
//!   radius, centre on the axis) is tangent along a full circle, so the
//!   marching path seeded ~2100 tangent-classified points and marched
//!   each one to the 20 001-step cap without a crossing certificate
//!   (measured 26 ms per seed, ~55 s per pair call, called three times
//!   per chamfer reconcile pass — the PK-390 "hang").
//! - `rs > rc`: two transversal circles at axial offset
//!   `±sqrt(rs² − rc²)` from the centre. The 3D
//!   circle is exact and both pcurves are the shared co-parameterised
//!   chart fit (`circle_curve_on`): where a chart's row runs along the
//!   circle its image is a straight line, but at the rational circle's
//!   uneven speed (PK-1414). The marching path traced those circles
//!   4-7e-8 off both surfaces (PK-937: a sphere drilled through its
//!   centre across its pole axis), which no later pass recovers.
//!
//! Non-coaxial pairs take the exact ruling scan
//! (`cylinder_sphere_pierce`).

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::intersection::circle_of_revolution::circle_curve_on;
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::roots::half_chord;

/// Try to analytically intersect a cylinder and a sphere.
///
/// Returns `Some(intersections)` for a COAXIAL pair (sphere centre on
/// the cylinder axis, in either operand order) whose regime is exact
/// (see the module doc); `None` otherwise.
pub(crate) fn try_cylinder_sphere(
    surface1: &SurfaceGeometry,
    (u1_range, v1_range): ((f64, f64), (f64, f64)),
    surface2: &SurfaceGeometry,
    (u2_range, v2_range): ((f64, f64), (f64, f64)),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    match (surface1, surface2) {
        (
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            },
            SurfaceGeometry::Sphere {
                center,
                radius: sphere_radius,
                ..
            },
        ) => intersect_impl(
            *origin,
            *axis,
            *radius,
            (u1_range, v1_range),
            *center,
            *sphere_radius,
            (surface1, surface2),
            (u2_range, v2_range),
            tolerance,
            false,
        ),
        (
            SurfaceGeometry::Sphere {
                center,
                radius: sphere_radius,
                ..
            },
            SurfaceGeometry::Cylinder {
                origin,
                axis,
                radius,
            },
        ) => intersect_impl(
            *origin,
            *axis,
            *radius,
            (u2_range, v2_range),
            *center,
            *sphere_radius,
            (surface2, surface1),
            (u1_range, v1_range),
            tolerance,
            true,
        ),
        _ => None,
    }
}

/// Coaxial-case implementation. `swapped` = surface1 was the sphere.
#[allow(clippy::too_many_arguments)]
fn intersect_impl(
    origin: Point3,
    axis: Vec3,
    rc: f64,
    cyl_windows: ((f64, f64), (f64, f64)),
    center: Point3,
    rs: f64,
    (cyl_surface, sphere_surface): (&SurfaceGeometry, &SurfaceGeometry),
    sphere_windows: ((f64, f64), (f64, f64)),
    tolerance: &Tolerance,
    swapped: bool,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let axis_n = axis.normalized()?;
    let lin = tolerance.linear();
    // Centre on the axis?
    let d = center - origin;
    let h_center = d.dot(&axis_n);
    if (d - axis_n * h_center).length() > lin {
        // Off the axis: the exact ruling scan.
        return super::cylinder_sphere_pierce::pierce(
            origin,
            axis,
            rc,
            cyl_windows.1,
            center,
            rs,
            (cyl_surface, sphere_surface),
            tolerance,
            swapped,
        );
    }
    let rc = rc.abs();
    let rs = rs.abs();
    if (rs - rc).abs() <= lin {
        // Tangent circle: tangency-silent.
        return Some(Vec::new());
    }
    let cyl_v_range = cyl_windows.1;
    let Some(h) = half_chord(rs, rc) else {
        return Some(Vec::new());
    };
    let (p1, p2) = orthonormal_basis(axis_n);
    let mut curves = Vec::new();
    for station in [h_center + h, h_center - h] {
        if station < cyl_v_range.0 - lin || station > cyl_v_range.1 + lin {
            continue;
        }
        let circle_center = origin + axis_n * station;
        let (s1, w1, s2, w2) = if swapped {
            (sphere_surface, sphere_windows, cyl_surface, cyl_windows)
        } else {
            (cyl_surface, cyl_windows, sphere_surface, sphere_windows)
        };
        let curve = circle_curve_on(s1, w1, s2, w2, circle_center, p1, p2, rc, tolerance)?;
        curves.push(SurfaceSurfaceIntersection::Curve(Box::new(curve)));
    }
    Some(curves)
}

#[cfg(test)]
#[path = "cylinder_sphere_tests.rs"]
mod tests;
