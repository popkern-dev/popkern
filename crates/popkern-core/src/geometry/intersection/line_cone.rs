//! Line-cone intersection algorithm.

use crate::geometry::analytic_surfaces::orthonormal_basis;
use crate::geometry::intersection::{SurfaceCurveIntersection, coordinate_scale};
use crate::geometry::line_past_cone::LinePastCone;
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;
use popkern_math::PortableMath;

/// Intersect a line `P + t*D` with a cone defined by apex, unit axis `A`, and half-angle `α`.
///
/// The cone surface satisfies `(Q·A)² - cos²(α)*|Q|² = 0` where `Q = P + t*D - apex`.
/// Only the forward nappe (`Q·A > 0`) is considered.
///
/// Returns surface parameters:
/// - `v = Q·A` (height along axis from apex)
/// - `u = atan2(Q·perp2, Q·perp1)` (azimuth angle, normalised to `[0, 2π)`)
#[allow(dead_code, clippy::too_many_arguments)]
pub(crate) fn intersect_line_cone(
    line_origin: &Point3,
    line_dir: &Vec3,
    t_range: (f64, f64),
    cone_apex: &Point3,
    cone_axis: &Vec3,
    cone_half_angle: f64,
    u_range: (f64, f64),
    v_range: (f64, f64),
    tolerance: &Tolerance,
) -> Vec<SurfaceCurveIntersection> {
    // W = line_origin - cone_apex
    let w = *line_origin - *cone_apex;
    let d = *line_dir;
    let a = *cone_axis;

    // A line that enters the cone and leaves it is judged by distance, as
    // the cylinder judges it (PK-789): a band in the equation's own units,
    // which grow as the square of the size, read a plate edge touching a
    // kilometre dimple's rim as a miss and the cut declined (PK-1143).
    let Some(line) = LinePastCone::new(w, d, a, cone_half_angle) else {
        return Vec::new();
    };
    let scale = coordinate_scale(&[*line_origin, *cone_apex]);
    let margin = tolerance.linear();
    let candidates = line.contacts(
        (t_range.0 - margin, t_range.1 + margin),
        tolerance.tangency_band(scale),
        64.0 * f64::EPSILON * scale,
    );

    let (perp1, perp2) = orthonormal_basis(a);
    let tau = std::f64::consts::TAU;

    let mut results = Vec::new();

    for t in candidates {
        // Filter by line t_range
        if t < t_range.0 - tolerance.linear() || t > t_range.1 + tolerance.linear() {
            continue;
        }

        let q = w + d * t; // Q = P + t*D - apex

        // Forward nappe filter: v = Q·A must be > 0 (within tolerance)
        let v = q.dot(&a);
        if v < -tolerance.linear() {
            continue;
        }

        // Filter by surface v_range
        if v < v_range.0 - tolerance.linear() || v > v_range.1 + tolerance.linear() {
            continue;
        }

        // Compute azimuth u from projection onto the orthonormal basis
        let q_perp1 = q.dot(&perp1);
        let q_perp2 = q.dot(&perp2);
        let u_raw = q_perp2.patan2(q_perp1);
        // Normalise u to [0, 2π)
        let u = ((u_raw % tau) + tau) % tau;

        // Filter by surface u_range
        if !u_in_range(u, u_range, tolerance.angular()) {
            continue;
        }

        let point = *cone_apex + a * v + perp1 * q_perp1 + perp2 * q_perp2;

        results.push(SurfaceCurveIntersection::Point { point, t, u, v });
    }

    // Sort by t parameter
    results.sort_by(|a, b| {
        a.t_val()
            .partial_cmp(&b.t_val())
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    results
}

/// Returns true if `u` is within the given u_range (handles full-circle wrap-around).
fn u_in_range(u: f64, u_range: (f64, f64), angular_tol: f64) -> bool {
    let tau = std::f64::consts::TAU;
    let (lo, hi) = u_range;
    // Full circle
    if hi - lo >= tau - angular_tol {
        return true;
    }
    u >= lo - angular_tol && u <= hi + angular_tol
}

/// Helper to extract `t` from a `SurfaceCurveIntersection::Point`.
trait TVal {
    fn t_val(&self) -> f64;
}

impl TVal for SurfaceCurveIntersection {
    fn t_val(&self) -> f64 {
        match self {
            SurfaceCurveIntersection::Point { t, .. } => *t,
            SurfaceCurveIntersection::Overlap { t_range, .. } => t_range.0,
        }
    }
}

#[cfg(test)]
#[path = "line_cone_tests.rs"]
mod tests;
