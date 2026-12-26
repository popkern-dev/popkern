//! The curves a plane and a cylinder meet in, built as NURBS, and their
//! images in each surface's chart.

use std::f64::consts::FRAC_1_SQRT_2;

use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::SurfaceGeometry;
use crate::geometry::uv_projection::project_point_to_uv;
use crate::geometry::{Point3, Vec3};

/// Degree-2 rational NURBS ellipse (or circle when `sa == sb`).
pub(super) fn nurbs_ellipse(c: Point3, a1: Vec3, a2: Vec3, sa: f64, sb: f64) -> NurbsCurve {
    let w = FRAC_1_SQRT_2;
    NurbsCurve {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        control_points: vec![
            c + a1 * sa,
            c + a1 * sa + a2 * sb,
            c + a2 * sb,
            c - a1 * sa + a2 * sb,
            c - a1 * sa,
            c - a1 * sa - a2 * sb,
            c - a2 * sb,
            c + a1 * sa - a2 * sb,
            c + a1 * sa,
        ],
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    }
}

/// Project an ellipse/circle's control points to a plane's UV space.
#[allow(clippy::too_many_arguments)]
pub(super) fn plane_uv_conic(
    c: Point3,
    a1: Vec3,
    a2: Vec3,
    sa: f64,
    sb: f64,
    po: Point3,
    pu: Vec3,
    pv: Vec3,
) -> NurbsCurve {
    let w = FRAC_1_SQRT_2;
    let offsets = [
        a1 * sa,
        a1 * sa + a2 * sb,
        a2 * sb,
        a1 * (-sa) + a2 * sb,
        a1 * (-sa),
        a1 * (-sa) + a2 * (-sb),
        a2 * (-sb),
        a1 * sa + a2 * (-sb),
        a1 * sa,
    ];
    let cps: Vec<Point3> = offsets
        .iter()
        .map(|o| plane_uv_pt(c + *o, po, pu, pv))
        .collect();
    NurbsCurve {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        control_points: cps,
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    }
}

/// Horizontal line in cylinder UV at constant v.
pub(super) fn nurbs_hline(v: f64) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(0.0, v, 0.0),
            Point3::new(std::f64::consts::TAU, v, 0.0),
        ],
        weights: vec![1.0, 1.0],
    }
}

/// Degree-1 NURBS line.
pub(super) fn nurbs_line(p0: Point3, p1: Point3) -> NurbsCurve {
    NurbsCurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![p0, p1],
        weights: vec![1.0, 1.0],
    }
}

/// Project a 3D point to plane UV, returned as `Point3(u, v, 0)`.
pub(super) fn plane_uv_pt(pt: Point3, o: Point3, pu: Vec3, pv: Vec3) -> Point3 {
    let d = pt - o;
    let u_len_sq = pu.dot(&pu);
    let v_len_sq = pv.dot(&pv);
    let u = if u_len_sq > 1e-30 {
        d.dot(&pu) / u_len_sq
    } else {
        d.dot(&pu)
    };
    let v = if v_len_sq > 1e-30 {
        d.dot(&pv) / v_len_sq
    } else {
        d.dot(&pv)
    };
    Point3::new(u, v, 0.0)
}

/// Normalize angle to [0, TAU).
pub(super) fn norm_angle(a: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    let mut r = a % tau;
    if r < 0.0 {
        r += tau;
    }
    r
}

/// Project a 3D curve's control points to cylinder UV, unwrapping u.
pub(super) fn cylinder_uv_curve(curve: &NurbsCurve, co: Point3, ca: Vec3, cr: f64) -> NurbsCurve {
    let cyl = SurfaceGeometry::Cylinder {
        origin: co,
        axis: ca,
        radius: cr,
    };
    let mut cps: Vec<Point3> = curve
        .control_points
        .iter()
        .map(|pt| {
            let (u, v) = project_point_to_uv(&cyl, pt).unwrap_or((0.0, 0.0));
            Point3::new(u, v, 0.0)
        })
        .collect();
    // Unwrap u so the NURBS curve is continuous across the TAU seam.
    let tau = std::f64::consts::TAU;
    for i in 1..cps.len() {
        let diff = cps[i].x - cps[i - 1].x;
        if diff > tau * 0.5 {
            cps[i].x -= tau;
        } else if diff < -tau * 0.5 {
            cps[i].x += tau;
        }
    }
    NurbsCurve {
        degree: curve.degree,
        knots: curve.knots.clone(),
        control_points: cps,
        weights: curve.weights.clone(),
    }
}
