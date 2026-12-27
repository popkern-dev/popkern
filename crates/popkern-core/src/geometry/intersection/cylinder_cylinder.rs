//! Two cylinders with one direction: the lines they share.
//!
//! Every other pair is met by running the lines of one through the other
//! (`swept_roots`).

use popkern_math::PortableMath;
use popkern_math::roots::circles_meet;
use std::f64::consts::TAU;

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::curve_account::{CurveAccount, CurveMethod};
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// The lines two cylinders with parallel axes share: none, or two. `None`
/// where the axes stand at an angle, and where the two are one place.
pub(crate) fn try_cylinder_cylinder(
    surface1: &SurfaceGeometry,
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    v2_range: (f64, f64),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let (
        SurfaceGeometry::Cylinder {
            origin: o1,
            axis: a1,
            radius: r1,
        },
        SurfaceGeometry::Cylinder {
            origin: o2,
            axis: a2,
            radius: r2,
        },
    ) = (surface1, surface2)
    else {
        return None;
    };
    let a1n = a1.normalized()?;
    let a2n = a2.normalized()?;
    if a1n.cross(&a2n).length() < tolerance.angular() {
        return try_parallel_axes(
            *o1, *a1, a1n, *r1, v1_range, *o2, *a2, a2n, *r2, v2_range, tolerance,
        );
    }
    None
}

/// Parallel-axis cylinder×cylinder: the cross-section is a plain 2D
/// circle×circle problem, so the surfaces meet in zero, one
/// (tangency) or two lines parallel to the shared axis direction.
/// The marching path solved this class numerically — the everyday
/// boss-beside-fillet booleans of a shelled box spent ~400 ms per
/// union fitting NURBS through straight lines (measured, PK-427) —
/// and the fitted spellings then miss every exact-line downstream
/// serve. Tangency is silent (the PK-252 contract: a tangent contact
/// is not a crossing curve) and near-coincident pairs return `None`
/// so the coincident detector keeps owning them.
#[allow(clippy::too_many_arguments)]
fn try_parallel_axes(
    o1: Point3,
    a1: Vec3,
    a1n: Vec3,
    r1: f64,
    v1_range: (f64, f64),
    o2: Point3,
    a2: Vec3,
    a2n: Vec3,
    r2: f64,
    v2_range: (f64, f64),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    let lin = tolerance.linear();
    // Axis separation measured in the cross-section plane of axis 1.
    let delta = o2 - o1;
    let w = delta - a1n * delta.dot(&a1n);
    let d = w.length();
    if d < lin && (r1 - r2).abs() < lin {
        return None; // coincident surfaces — the coincident detector owns them
    }
    if d > r1 + r2 - lin {
        // Separated, or externally tangent (silent).
        return Some(Vec::new());
    }
    if d < (r1 - r2).abs() + lin {
        // Nested, or internally tangent (silent).
        return Some(Vec::new());
    }

    // 2D circle×circle roots in the (e, perp) frame of axis 1.
    let e = w * (1.0 / d);
    let perp = a1n.cross(&e);
    let Some(met) = circles_meet(d, r1, r2) else {
        return Some(Vec::new());
    };
    let h = met.half;
    let mid = o1 + e * met.along;

    // Span both callers' axial windows with headroom, in arclength
    // along the shared direction (the clip stage owns exact
    // trimming; matching `case_parallel`'s pad convention).
    let len1 = a1.length().max(1e-12);
    let len2 = a2.length().max(1e-12);
    let start2 = delta.dot(&a1n); // arclength offset of o2's plane
    let (mut t_lo, mut t_hi) = (v1_range.0 * len1, v1_range.1 * len1);
    for t2 in [
        start2 + v2_range.0 * len2 * a2n.dot(&a1n),
        start2 + v2_range.1 * len2 * a2n.dot(&a1n),
    ] {
        t_lo = t_lo.min(t2);
        t_hi = t_hi.max(t2);
    }
    let pad = (t_hi - t_lo).abs().max(1.0);
    let (t_lo, t_hi) = (t_lo - pad, t_hi + pad);

    let (p1a, p1b) = orthonormal_basis(a1n);
    let (p2a, p2b) = orthonormal_basis(a2n);
    let mut results = Vec::with_capacity(2);
    for sign in [1.0, -1.0] {
        let q = mid + perp * (sign * h);
        let radial1 = q - o1;
        let u1 = norm_angle(f64::patan2(radial1.dot(&p1b), radial1.dot(&p1a)));
        let radial2 = (q - o2) - a2n * (q - o2).dot(&a2n);
        let u2 = norm_angle(f64::patan2(radial2.dot(&p2b), radial2.dot(&p2a)));
        let a = q + a1n * t_lo;
        let b = q + a1n * t_hi;
        // Chart v satisfies point = origin + … + axis·v, so
        // v = (p − o)·axis / |axis|².
        let v_of = |p: Point3, o: Point3, axis: Vec3, len: f64| (p - o).dot(&axis) / (len * len);
        let curve_3d = nurbs_line(a, b);
        let curve_uv1 = nurbs_line(
            Point3::new(u1, v_of(a, o1, a1, len1), 0.0),
            Point3::new(u1, v_of(b, o1, a1, len1), 0.0),
        );
        let curve_uv2 = nurbs_line(
            Point3::new(u2, v_of(a, o2, a2, len2), 0.0),
            Point3::new(u2, v_of(b, o2, a2, len2), 0.0),
        );
        results.push(SurfaceSurfaceIntersection::Curve(Box::new(
            CurveOnSurface {
                curve_3d,
                curve_uv1,
                curve_uv2,
                is_closed: false,
                account: CurveAccount::exact(CurveMethod::Conic, false),
            },
        )));
    }
    Some(results)
}

/// Normalize an angle into the cylinder chart's [0, 2π) branch.
fn norm_angle(a: f64) -> f64 {
    let mut r = a % TAU;
    if r < 0.0 {
        r += TAU;
    }
    r
}

/// Degree-1 NURBS line whose parameter is arclength.
fn nurbs_line(p0: Point3, p1: Point3) -> NurbsCurve {
    let len = p0.distance_to(&p1).max(1e-12);
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, len, len],
        control_points: vec![p0, p1],
        weights: vec![1.0, 1.0],
    }
}

#[cfg(test)]
#[path = "cylinder_cylinder_tests.rs"]
mod tests;
