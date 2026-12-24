//! Circle-circle intersection algorithm.

#![allow(dead_code)]

use crate::geometry::analytic_curves::circle_basis;
use crate::geometry::intersection::CurveIntersection;
use crate::geometry::line_past_round::LinePastRound;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;
use popkern_math::roots::circles_meet;

/// Compute the angle parameter for `point` on a circle defined by
/// `center`, basis vectors `(u, v)`, and `radius`.
fn angle_on_circle(point: &Point3, center: &Point3, u: &Vec3, v: &Vec3) -> f64 {
    let d = *point - *center;
    let x = d.dot(u);
    let y = d.dot(v);
    let angle = y.patan2(x);
    if angle < 0.0 {
        angle + std::f64::consts::TAU
    } else {
        angle
    }
}

/// Returns true if `angle` is within the range `[lo, hi]` (mod TAU),
/// with a small tolerance to handle boundary cases.
fn angle_in_range(angle: f64, range: (f64, f64), tolerance: f64) -> bool {
    let tau = std::f64::consts::TAU;
    let (lo, hi) = range;

    // Full circle case
    if (hi - lo - tau).abs() < tolerance {
        return true;
    }

    // Normalize angle into [0, TAU)
    let mut a = angle % tau;
    if a < 0.0 {
        a += tau;
    }
    let mut lo_n = lo % tau;
    if lo_n < 0.0 {
        lo_n += tau;
    }
    let mut hi_n = hi % tau;
    if hi_n < 0.0 {
        hi_n += tau;
    }

    if lo_n <= hi_n {
        a >= lo_n - tolerance && a <= hi_n + tolerance
    } else {
        // Range wraps around TAU
        a >= lo_n - tolerance || a <= hi_n + tolerance
    }
}

/// Intersect two circles in 3D space.
///
/// Each circle is defined by center, normal (plane), radius, and an angle range.
/// Returns intersection points and/or overlap regions.
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_circle_circle(
    c1_center: &Point3,
    c1_normal: &Vec3,
    c1_radius: f64,
    c1_angle_range: (f64, f64),
    c2_center: &Point3,
    c2_normal: &Vec3,
    c2_radius: f64,
    c2_angle_range: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<CurveIntersection> {
    let tol = tolerance.linear();

    // Normalize normals
    let n1 = match c1_normal.normalized() {
        Some(n) => n,
        None => return Vec::new(),
    };
    let n2 = match c2_normal.normalized() {
        Some(n) => n,
        None => return Vec::new(),
    };

    // Check if normals are parallel (coplanar case)
    let cross = n1.cross(&n2);
    let cross_len = cross.length();

    if cross_len < tolerance.angular() {
        // Normals are parallel — check if circles are coplanar
        // Distance from c2_center to the plane of circle 1
        let delta = *c2_center - *c1_center;
        let plane_dist = delta.dot(&n1).abs();

        if plane_dist > tol {
            // Circles are in parallel but offset planes — no intersection
            return Vec::new();
        }

        intersect_coplanar(
            c1_center,
            &n1,
            c1_radius,
            c1_angle_range,
            c2_center,
            &n2,
            c2_radius,
            c2_angle_range,
            tolerance,
        )
    } else {
        intersect_non_coplanar(
            c1_center,
            &n1,
            c1_radius,
            c1_angle_range,
            c2_center,
            &n2,
            c2_radius,
            c2_angle_range,
            tolerance,
        )
    }
}

/// Coplanar circle-circle intersection.
#[allow(clippy::too_many_arguments)]
fn intersect_coplanar(
    c1_center: &Point3,
    c1_normal: &Vec3,
    c1_radius: f64,
    c1_angle_range: (f64, f64),
    c2_center: &Point3,
    _c2_normal: &Vec3,
    c2_radius: f64,
    c2_angle_range: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<CurveIntersection> {
    let tol = tolerance.linear();
    let delta = *c2_center - *c1_center;
    let d = delta.length();

    let r1 = c1_radius;
    let r2 = c2_radius;

    // Case: identical (coincident) circles
    if d < tol && (r1 - r2).abs() < tol {
        // Overlap — the circles are identical
        // Compute the overlap of the angle ranges
        let t1_start = c1_angle_range.0;
        let t1_end = c1_angle_range.1;
        let t2_start = c2_angle_range.0;
        let t2_end = c2_angle_range.1;
        return vec![CurveIntersection::Overlap {
            t1_range: (t1_start, t1_end),
            t2_range: (t2_start, t2_end),
        }];
    }

    // One inside the other, or too far apart.
    let (within, apart) = (d - (r1 - r2).abs(), r1 + r2 - d);
    let reach = tolerance.linear_reach();
    if within < -reach || apart < -reach {
        return Vec::new();
    }

    let (u1, v1) = circle_basis(*c1_normal);
    let (u2, v2) = circle_basis(*c1_normal); // Use same normal for c2 since coplanar

    // Direction from c1 to c2
    let dir = match delta.normalized() {
        Some(dir) => dir,
        None => return Vec::new(), // Centers coincide but radii differ — handled above
    };

    // A touch is judged by how far the circles pass into each other.
    let band = tolerance.tangency_band(super::coordinate_scale(&[*c1_center, *c2_center]) + r1);
    let met = (within >= band && apart >= band)
        .then(|| circles_meet(d, r1, r2))
        .flatten();
    let Some(met) = met else {
        // One place on the line of centres, between the two circles.
        let (near1, near2) = if apart < within {
            (r1, d - r2)
        } else {
            (r1.copysign(r1 - r2), d + r2.copysign(r1 - r2))
        };
        let touch = *c1_center + dir * (0.5 * (near1 + near2));
        let t1 = angle_on_circle(&touch, c1_center, &u1, &v1);
        let t2 = angle_on_circle(&touch, c2_center, &u2, &v2);

        if angle_in_range(t1, c1_angle_range, tolerance.parametric_base())
            && angle_in_range(t2, c2_angle_range, tolerance.parametric_base())
        {
            return vec![CurveIntersection::Point {
                point: touch,
                t1,
                t2,
            }];
        }
        return Vec::new();
    };

    // Two intersection points
    let p_mid = *c1_center + dir * met.along;
    // Perpendicular direction in the plane
    let perp = c1_normal.cross(&dir);
    let perp = match perp.normalized() {
        Some(p) => p,
        None => return Vec::new(),
    };

    let offset = perp * met.half;
    let p1 = p_mid + offset;
    let p2 = p_mid - offset;

    let mut results = Vec::new();

    for pt in &[p1, p2] {
        let t1 = angle_on_circle(pt, c1_center, &u1, &v1);
        let t2 = angle_on_circle(pt, c2_center, &u2, &v2);

        if angle_in_range(t1, c1_angle_range, tolerance.parametric_base())
            && angle_in_range(t2, c2_angle_range, tolerance.parametric_base())
        {
            results.push(CurveIntersection::Point { point: *pt, t1, t2 });
        }
    }

    results
}

/// Non-coplanar circle-circle intersection.
///
/// Intersects the two planes to get a line, then finds where that line
/// intersects each circle, and matches coincident points.
#[allow(clippy::too_many_arguments)]
fn intersect_non_coplanar(
    c1_center: &Point3,
    c1_normal: &Vec3,
    c1_radius: f64,
    c1_angle_range: (f64, f64),
    c2_center: &Point3,
    c2_normal: &Vec3,
    c2_radius: f64,
    c2_angle_range: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<CurveIntersection> {
    // Find the line of intersection of the two planes.
    // Plane 1: n1 . (P - C1) = 0
    // Plane 2: n2 . (P - C2) = 0
    let line_dir = c1_normal.cross(c2_normal);
    let line_dir_n = match line_dir.normalized() {
        Some(d) => d,
        None => return Vec::new(), // Parallel planes (shouldn't reach here)
    };

    // Find a point on the line of intersection.
    // We solve: n1 . (P - C1) = 0, n2 . (P - C2) = 0
    // Let P = C1 + s * n1 + t * n2 + u * line_dir
    // We can set u = 0 and solve for s, t.
    let d1 = 0.0; // n1 . (C1 - C1) = 0
    let d2 = c2_normal.dot(&(*c1_center - *c2_center)); // n2 . (C1 - C2)

    let n1n1 = c1_normal.dot(c1_normal);
    let n1n2 = c1_normal.dot(c2_normal);
    let n2n2 = c2_normal.dot(c2_normal);

    let denom = n1n1 * n2n2 - n1n2 * n1n2;
    if denom.abs() < 1e-30 {
        return Vec::new();
    }

    let s = (d1 * n2n2 - d2 * n1n2) / denom;
    let t = (d2 * n1n1 - d1 * n1n2) / denom;
    // Negate t because d2 = n2.(C1-C2), and we want P on both planes
    let line_point = *c1_center + *c1_normal * s + *c2_normal * (-t);

    // Where the line meets either circle, kept where it is on the other as
    // well: a circle the line only touches offers the one place it comes
    // nearest, which need not be the place it crosses the other.
    let line = |centre: &Point3| LinePastRound::centre(line_point - *centre, line_dir_n);
    let (Some(past1), Some(past2)) = (line(c1_center), line(c2_center)) else {
        return Vec::new();
    };
    let reach = tolerance.linear_reach();
    let places = |past: &LinePastRound, radius: f64| {
        past.contacts(radius, tolerance.tangency_band(radius), reach)
    };
    let at = |t: f64| line_point + line_dir_n * t;
    let on =
        |t: f64, centre: &Point3, radius: f64| ((at(t) - *centre).length() - radius).abs() <= reach;
    let on_both = |t: f64| on(t, c1_center, c1_radius) && on(t, c2_center, c2_radius);
    let mut met: Vec<f64> = places(&past1, c1_radius)
        .into_iter()
        .chain(places(&past2, c2_radius))
        .filter(|&t| on_both(t))
        .collect();
    met.sort_by(f64::total_cmp);

    let (u1, v1) = circle_basis(*c1_normal);
    let (u2, v2) = circle_basis(*c2_normal);

    // Places the circles stay together between are one meeting.
    let mut results = Vec::new();
    let mut from = 0;
    for to in 0..met.len() {
        if met
            .get(to + 1)
            .is_some_and(|next| on_both(0.5 * (met[to] + next)))
        {
            continue;
        }
        let point = at(0.5 * (met[from] + met[to]));
        from = to + 1;
        let t1 = angle_on_circle(&point, c1_center, &u1, &v1);
        let t2 = angle_on_circle(&point, c2_center, &u2, &v2);
        if angle_in_range(t1, c1_angle_range, tolerance.parametric_base())
            && angle_in_range(t2, c2_angle_range, tolerance.parametric_base())
        {
            results.push(CurveIntersection::Point { point, t1, t2 });
        }
    }
    results
}

#[cfg(test)]
#[path = "circle_circle_tests.rs"]
mod circle_circle_tests;
