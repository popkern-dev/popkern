//! Analytic plane-cylinder intersection solver.
//!
//! Results can be:
//! - **Circle** (plane perpendicular to cylinder axis)
//! - **Ellipse** (plane oblique to cylinder axis)
//! - **Two lines** (plane parallel to cylinder axis and within radius)
//! - **Arcs** of an ellipse far longer than the cylinder (plane leaning a
//!   little off the axis)
//! - **Empty** (plane parallel to axis but beyond radius, or tangent)

use popkern_math::PortableMath;
use std::f64::consts::FRAC_1_SQRT_2;

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::curve_account::{CurveAccount, CurveMethod};
use crate::geometry::curve_on_surface::CurveOnSurface;
use crate::geometry::intersection::cylinder_cylinder::STRAIGHT;
use crate::geometry::intersection::plane_cylinder_arcs::Leaning;
use crate::geometry::intersection::plane_cylinder_curves::{
    cylinder_uv_curve, norm_angle, nurbs_ellipse, nurbs_hline, nurbs_line, plane_uv_conic,
    plane_uv_pt,
};
use crate::geometry::intersection::plane_cylinder_pcurve::{
    cylinder_conic_pcurve, revolved_conic_pcurve,
};
use crate::geometry::intersection::surface_surface::SurfaceSurfaceIntersection;
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// Try to analytically intersect a plane and a cylinder.
///
/// Returns `Some(intersections)` when the surface pair is a plane and a
/// cylinder (in either order), or `None` for other surface combinations.
#[allow(clippy::too_many_arguments)]
pub(crate) fn try_plane_cylinder(
    surface1: &SurfaceGeometry,
    u1_range: (f64, f64),
    v1_range: (f64, f64),
    surface2: &SurfaceGeometry,
    u2_range: (f64, f64),
    v2_range: (f64, f64),
    tolerance: &Tolerance,
) -> Option<Vec<SurfaceSurfaceIntersection>> {
    match (surface1, surface2) {
        (
            SurfaceGeometry::Plane {
                origin,
                normal,
                u_axis,
                v_axis,
            },
            SurfaceGeometry::Cylinder {
                origin: co,
                axis,
                radius,
            },
        ) => Some(intersect_impl(
            *origin, *normal, *u_axis, *v_axis, u1_range, v1_range, *co, *axis, *radius, u2_range,
            v2_range, tolerance, false,
        )),
        (
            SurfaceGeometry::Cylinder {
                origin: co,
                axis,
                radius,
            },
            SurfaceGeometry::Plane {
                origin,
                normal,
                u_axis,
                v_axis,
            },
        ) => Some(intersect_impl(
            *origin, *normal, *u_axis, *v_axis, u2_range, v2_range, *co, *axis, *radius, u1_range,
            v1_range, tolerance, true,
        )),
        _ => None,
    }
}

/// Dispatch to perpendicular / parallel / oblique based on the angle.
#[allow(clippy::too_many_arguments)]
fn intersect_impl(
    po: Point3,
    pn: Vec3,
    pu: Vec3,
    pv: Vec3,
    _pur: (f64, f64),
    _pvr: (f64, f64),
    co: Point3,
    ca: Vec3,
    cr: f64,
    _cur: (f64, f64),
    cvr: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> Vec<SurfaceSurfaceIntersection> {
    let cos_alpha = pn.dot(&ca).abs();
    // The circle is the cylinder's cross-section, so it sits off the
    // plane by up to r·sin α at a tilt α: snap only while that stays
    // within the linear tolerance. The angular test alone accepted tilts
    // to ~0.8°: a bore 0.013° off an inclined face's normal came out a
    // circle 6e-4 off the face, and the tapped hole declined on curve-
    // surface validation (the angled fitting example).
    let sin_alpha = pn.cross(&ca).length();
    if cos_alpha > 1.0 - tol.angular() && cr * sin_alpha <= tol.linear() {
        case_perpendicular(po, pn, pu, pv, co, ca, cr, tol, swapped)
    } else if let Some(leaning) = Leaning::new((po, pn), (co, ca, cr))
        && let Some(window) = window_with_room(cvr, cr)
    {
        let band = tol.tangency_band(super::coordinate_scale(&[po, co]) + cr);
        let straight = leaning.is_straight(window, STRAIGHT * tol.linear());
        if straight || pn.dot(&ca) == 0.0 {
            return case_parallel(po, pn, pu, pv, co, ca, cr, window, tol, swapped);
        }
        match leaning.arcs(window, band) {
            Some(arcs) => {
                let on = |c| section(c, false, (po, pu, pv), (co, ca, cr), window, tol, swapped);
                arcs.into_iter().map(on).collect()
            }
            None => case_oblique(po, pn, pu, pv, co, ca, cr, cvr, tol, swapped),
        }
    } else {
        case_oblique(po, pn, pu, pv, co, ca, cr, cvr, tol, swapped)
    }
}

/// The cylinder's window with its own height, or its radius, to spare at
/// either end; `None` where it has no bounds.
fn window_with_room((lo, hi): (f64, f64), radius: f64) -> Option<(f64, f64)> {
    let room = (hi - lo).abs().max(radius);
    room.is_finite()
        .then_some((lo.min(hi) - room, lo.max(hi) + room))
}

// ── Perpendicular (circle) ──────────────────────────────────────────────

/// Plane normal ≈ parallel to cylinder axis: intersection is a circle.
#[allow(clippy::too_many_arguments)]
fn case_perpendicular(
    po: Point3,
    pn: Vec3,
    pu: Vec3,
    pv: Vec3,
    co: Point3,
    ca: Vec3,
    cr: f64,
    tol: &Tolerance,
    swapped: bool,
) -> Vec<SurfaceSurfaceIntersection> {
    let axis_dot = ca.dot(&pn);
    if axis_dot.abs() < tol.angular() {
        return vec![];
    }
    let t = (po - co).dot(&pn) / axis_dot;
    let center = co + ca * t;
    let (p1, p2) = orthonormal_basis(ca);

    let curve_3d = nurbs_ellipse(center, p1, p2, cr, cr);
    let uv_plane = plane_uv_conic(center, p1, p2, cr, cr, po, pu, pv);
    // Co-parameterized with the rational circle (the linear-in-t
    // `nurbs_hline` is the fallback only).
    let uv_cyl =
        cylinder_conic_pcurve(&curve_3d, co, ca, cr, tol).unwrap_or_else(|| nurbs_hline(t));

    let (uv1, uv2) = if swapped {
        (uv_cyl, uv_plane)
    } else {
        (uv_plane, uv_cyl)
    };
    vec![SurfaceSurfaceIntersection::Curve(Box::new(
        CurveOnSurface {
            curve_3d,
            curve_uv1: uv1,
            curve_uv2: uv2,
            is_closed: true,
            account: CurveAccount::exact(CurveMethod::Conic, true),
        },
    ))]
}

// ── Parallel (two lines / empty) ────────────────────────────────────────

/// Plane normal ≈ perpendicular to cylinder axis.
#[allow(clippy::too_many_arguments)]
fn case_parallel(
    po: Point3,
    pn: Vec3,
    pu: Vec3,
    pv: Vec3,
    co: Point3,
    ca: Vec3,
    cr: f64,
    cvr: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> Vec<SurfaceSurfaceIntersection> {
    let (v_lo, v_hi) = cvr;
    // At the window's middle, where the lines are nearest a leaning section.
    let d = (co + ca * (0.5 * (v_lo + v_hi)) - po).dot(&pn);
    if d.abs() > cr + tol.linear() {
        return vec![];
    }
    let band = tol.tangency_band(super::coordinate_scale(&[po, co]) + cr);
    if d.abs() > cr - band {
        return vec![];
    } // tangent

    let (p1, p2) = orthonormal_basis(ca);
    let n1 = pn.dot(&p1);
    let n2 = pn.dot(&p2);
    let amp = (n1 * n1 + n2 * n2).sqrt();
    if amp < tol.angular() {
        return vec![];
    }

    let ratio = (-d / cr) / amp;
    if ratio.abs() > 1.0 {
        return vec![];
    }
    // Solve d + cr·(n1·cos u + n2·sin u) = 0. With n1 = amp·cos(base)
    // and n2 = amp·sin(base) this is amp·cos(u − base) = −d/cr, so
    // u = base ± acos(ratio). (The previous π ± δ − base form placed
    // the lines up to a diameter off the plane — the trim-honesty
    // gate rejected them and the real intersection went missing.)
    let base = f64::patan2(n2, n1);
    let delta = ratio.clamp(-1.0, 1.0).pacos();

    let angles = [norm_angle(base + delta), norm_angle(base - delta)];

    angles
        .iter()
        .map(|&u_ang| {
            let lp = co + p1 * (cr * u_ang.pcos()) + p2 * (cr * u_ang.psin());
            let a = lp + ca * v_lo;
            let b = lp + ca * v_hi;
            let curve_3d = nurbs_line(a, b);
            let uv_cyl = nurbs_line(Point3::new(u_ang, v_lo, 0.0), Point3::new(u_ang, v_hi, 0.0));
            let uv_plane = nurbs_line(plane_uv_pt(a, po, pu, pv), plane_uv_pt(b, po, pu, pv));
            let (uv1, uv2) = if swapped {
                (uv_cyl, uv_plane)
            } else {
                (uv_plane, uv_cyl)
            };
            SurfaceSurfaceIntersection::Curve(Box::new(CurveOnSurface {
                curve_3d,
                curve_uv1: uv1,
                curve_uv2: uv2,
                is_closed: false,
                account: CurveAccount::exact(CurveMethod::Conic, false),
            }))
        })
        .collect()
}

// ── Oblique (ellipse) ───────────────────────────────────────────────────

/// Compute the 3D point on the cylinder-plane intersection at angle `u`.
///
/// `d0 = (po - co) . pn`, `n1 = perp1 . pn`, `n2 = perp2 . pn`,
/// `nd = ca . pn`.  Height: `h(u) = (d0 - cr*cos(u)*n1 - cr*sin(u)*n2) / nd`.
#[allow(clippy::too_many_arguments)]
fn oblique_point(
    co: Point3,
    perp1: Vec3,
    perp2: Vec3,
    ca: Vec3,
    cr: f64,
    d0: f64,
    n1: f64,
    n2: f64,
    nd: f64,
    u: f64,
) -> Point3 {
    let h = (d0 - cr * u.pcos() * n1 - cr * u.psin() * n2) / nd;
    co + perp1 * (cr * u.pcos()) + perp2 * (cr * u.psin()) + ca * h
}

/// General oblique case: intersection is an ellipse on the cylinder.
///
/// Builds a degree-2 rational NURBS curve with 9 control points that lies
/// exactly on both the cylinder and the plane.  Cardinal control points
/// (weight 1) sit on the curve; diagonal control points (weight 1/sqrt(2))
/// are tangent-line intersections, exactly as in the standard rational
/// Bezier circle construction.
#[allow(clippy::too_many_arguments)]
fn case_oblique(
    po: Point3,
    pn: Vec3,
    pu: Vec3,
    pv: Vec3,
    co: Point3,
    ca: Vec3,
    cr: f64,
    heights: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> Vec<SurfaceSurfaceIntersection> {
    let nd = ca.dot(&pn);
    if nd.abs() < tol.angular() {
        return vec![];
    }

    let (perp1, perp2) = orthonormal_basis(ca);
    let d0 = (po - co).dot(&pn);
    let n1 = perp1.dot(&pn);
    let n2 = perp2.dot(&pn);

    let pt = |u: f64| oblique_point(co, perp1, perp2, ca, cr, d0, n1, n2, nd, u);

    // Cardinal angles: 0, pi/2, pi, 3pi/2, 2pi (on-curve points).
    use std::f64::consts::{FRAC_PI_2, PI};
    let p0 = pt(0.0);
    let p2 = pt(FRAC_PI_2);
    let p4 = pt(PI);
    let p6 = pt(3.0 * FRAC_PI_2);

    // Tangent at angle u: d/du of the curve.
    // radial part: perp1*(-cr*sin u) + perp2*(cr*cos u)
    // height part: ca * (cr*sin(u)*n1 - cr*cos(u)*n2) / nd
    let tang = |u: f64| -> Vec3 {
        let dr = perp1 * (-cr * u.psin()) + perp2 * (cr * u.pcos());
        let dh = ca * ((cr * u.psin() * n1 - cr * u.pcos() * n2) / nd);
        dr + dh
    };

    // Diagonal control points: tangent-line intersection of adjacent
    // cardinal points.  For the standard circle NURBS, these are at
    // P_i + 1*T_i = P_{i+1} - 1*T_{i+1} (the tangent parameter is 1
    // because the radial part works out to r*sqrt(2) at 45 degrees).
    // We simply compute P_cardinal + 1 * tangent_at_cardinal, which
    // gives the correct off-curve control point for any height variation
    // that is linear in cos/sin.
    let p1 = p0 + tang(0.0);
    let p3 = p2 + tang(FRAC_PI_2);
    let p5 = p4 + tang(PI);
    let p7 = p6 + tang(3.0 * FRAC_PI_2);

    let w = FRAC_1_SQRT_2;
    let curve_3d = NurbsCurve {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        control_points: vec![p0, p1, p2, p3, p4, p5, p6, p7, p0],
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    };

    vec![section(
        curve_3d,
        true,
        (po, pu, pv),
        (co, ca, cr),
        heights,
        tol,
        swapped,
    )]
}

/// A conic of both surfaces with its images in their charts.
fn section(
    curve_3d: NurbsCurve,
    is_closed: bool,
    (po, pu, pv): (Point3, Vec3, Vec3),
    (co, ca, cr): (Point3, Vec3, f64),
    heights: (f64, f64),
    tol: &Tolerance,
    swapped: bool,
) -> SurfaceSurfaceIntersection {
    // UV on plane: project all control points.
    let uv_plane = {
        let cps: Vec<Point3> = curve_3d
            .control_points
            .iter()
            .map(|p| plane_uv_pt(*p, po, pu, pv))
            .collect();
        NurbsCurve {
            degree: 2,
            knots: curve_3d.knots.clone(),
            control_points: cps,
            weights: curve_3d.weights.clone(),
        }
    };

    // A plane 4e-4 off the axis cuts an ellipse 1200 m long from a 0.25 m
    // rod: no image of all of it keeps the gate, and its control points' was
    // 4 mm off beside the face, which read the curve outside. Held where
    // the face is.
    let uv_cyl = cylinder_conic_pcurve(&curve_3d, co, ca, cr, tol)
        .or_else(|| {
            let beside_face = Some(heights).filter(|h| (h.1 - h.0).is_finite());
            beside_face
                .and_then(|h| revolved_conic_pcurve(&curve_3d, co, ca, (cr, 0.0), Some(h), tol))
        })
        .unwrap_or_else(|| cylinder_uv_curve(&curve_3d, co, ca, cr));

    let (uv1, uv2) = if swapped {
        (uv_cyl, uv_plane)
    } else {
        (uv_plane, uv_cyl)
    };
    SurfaceSurfaceIntersection::Curve(Box::new(CurveOnSurface {
        curve_3d,
        curve_uv1: uv1,
        curve_uv2: uv2,
        is_closed,
        account: CurveAccount::exact(CurveMethod::Conic, is_closed),
    }))
}

#[cfg(test)]
#[path = "plane_cylinder_tests.rs"]
mod tests;
