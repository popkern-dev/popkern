//! Newton-Raphson refinement for intersection parameter convergence.

use crate::geometry::Point3;
use crate::geometry::curve::{CurveEval, CurveGeometry};
use crate::tolerance::Tolerance;

/// Refine an approximate intersection using Newton-Raphson.
/// Returns Some((t1, t2, point)) if converged, None otherwise.
#[allow(dead_code)]
pub(crate) fn newton_refine(
    curve1: &CurveGeometry,
    t1_approx: f64,
    curve2: &CurveGeometry,
    t2_approx: f64,
    tolerance: &Tolerance,
) -> Option<(f64, f64, Point3)> {
    let max_iter = 20;
    let mut t1 = t1_approx;
    let mut t2 = t2_approx;

    for _ in 0..max_iter {
        let p1 = curve1.point_at(t1);
        let p2 = curve2.point_at(t2);
        let f = p1 - p2; // Vec3 residual

        // Newton convergence test: |p1 - p2| < linear tolerance,
        // evaluated via the adaptive squared-distance predicate so
        // iterates that settle at the tolerance boundary produce
        // deterministic termination.
        if crate::adaptive_precision::adaptive_dist_sq_lt(
            (p1.x, p1.y, p1.z),
            (p2.x, p2.y, p2.z),
            tolerance.linear() * tolerance.linear(),
        ) {
            // Within the tolerance is not on the crossing: two seeds
            // stopped there land up to a tolerance apart on each side
            // and read as two hits. A few more steps (quadratic, each
            // kept only while it closes the gap) stand it on the
            // crossing.
            return Some(polish(curve1, curve2, (t1, t2), p1, p2, tolerance.linear()));
        }

        let d1 = curve1.derivative_at(t1, 1);
        let d2 = curve2.derivative_at(t2, 1);

        // Solve projected 2x2 system
        let a = d1.dot(&d1);
        let b = -d1.dot(&d2);
        let c_val = -d2.dot(&d1);
        let d = d2.dot(&d2);
        let det = a * d - b * c_val;

        if det.abs() < 1e-30 {
            return None;
        }

        let rhs1 = d1.dot(&f);
        let rhs2 = -d2.dot(&f);

        let dt1 = (d * rhs1 - b * rhs2) / det;
        let dt2 = (a * rhs2 - c_val * rhs1) / det;

        t1 -= dt1;
        t2 -= dt2;
    }
    None
}

/// The most Newton steps a polish takes. At a crossing it converges
/// quadratically in a step or two; at a tangent touch (the gap
/// quadratic in the offset) each step halves the offset, and a hit
/// stopped anywhere along the touch's in-tolerance stretch reaches the
/// touch point to rounding in well under this many.
const POLISH_STEPS: usize = 64;

/// A step moving the hit less than this fraction of the linear
/// tolerance has arrived.
const POLISH_ARRIVED: f64 = 1.0e-3;

/// Newton steps past the tolerance gate, each kept only while it closes
/// the gap between the curves, until a step moves the hit by under a
/// thousandth of the tolerance. A hit within the tolerance is not on the
/// crossing: at a shallow crossing (angle θ) it lies up to linear / sin θ
/// from it, and along a tangent touch anywhere in a stretch of width
/// about √(2 R linear). Seeds stopped at different places there read as
/// separate hits unless each is carried all the way onto the crossing or
/// the touch point: three steps left a touch's hits an eighth of the way
/// apart (a rod resting on a box declined with half-registered records),
/// and holding them near where the gate was met split a near-tangent
/// cap's rim crossing from its record (a shell gap of 4e-5).
fn polish(
    curve1: &CurveGeometry,
    curve2: &CurveGeometry,
    (mut t1, mut t2): (f64, f64),
    mut p1: Point3,
    p2: Point3,
    linear: f64,
) -> (f64, f64, Point3) {
    let arrived = POLISH_ARRIVED * linear;
    let mut gap = p1.distance_to(&p2);
    for _ in 0..POLISH_STEPS {
        if gap == 0.0 {
            break;
        }
        let f = curve1.point_at(t1) - curve2.point_at(t2);
        let d1 = curve1.derivative_at(t1, 1);
        let d2 = curve2.derivative_at(t2, 1);
        let (a, b, d) = (d1.dot(&d1), -d1.dot(&d2), d2.dot(&d2));
        let det = a * d - b * b;
        if !det.is_normal() {
            break;
        }
        let (r1, r2) = (d1.dot(&f), -d2.dot(&f));
        let (n1, n2) = (t1 - (d * r1 - b * r2) / det, t2 - (a * r2 - b * r1) / det);
        let (q1, q2) = (curve1.point_at(n1), curve2.point_at(n2));
        let next = q1.distance_to(&q2);
        if next.partial_cmp(&gap) != Some(std::cmp::Ordering::Less) {
            break;
        }
        let moved = q1.distance_to(&p1);
        (t1, t2, p1, gap) = (n1, n2, q1, next);
        if moved < arrived {
            break;
        }
    }
    (t1, t2, p1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::curve::CurveGeometry;
    use crate::geometry::{Point3, Vec3};
    use crate::tolerance::Tolerance;

    #[test]
    fn refines_line_line() {
        let c1 = CurveGeometry::Line {
            origin: Point3::new(0.0, 0.0, 0.0),
            direction: Vec3::new(1.0, 0.0, 0.0),
        };
        let c2 = CurveGeometry::Line {
            origin: Point3::new(0.5, -1.0, 0.0),
            direction: Vec3::new(0.0, 1.0, 0.0),
        };
        let r = newton_refine(&c1, 0.4, &c2, 0.9, &Tolerance::default());
        assert!(r.is_some());
        let (t1, t2, _) = r.unwrap();
        assert!((t1 - 0.5).abs() < 1e-12);
        assert!((t2 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn fails_for_parallel_lines() {
        let c1 = CurveGeometry::Line {
            origin: Point3::new(0.0, 0.0, 0.0),
            direction: Vec3::new(1.0, 0.0, 0.0),
        };
        let c2 = CurveGeometry::Line {
            origin: Point3::new(0.0, 10.0, 0.0),
            direction: Vec3::new(1.0, 0.0, 0.0),
        };
        let r = newton_refine(&c1, 0.5, &c2, 0.5, &Tolerance::default());
        assert!(r.is_none());
    }

    #[test]
    fn refines_with_nurbs_curves() {
        use crate::geometry::nurbs_curve::NurbsCurve;
        // Quadratic Bezier: x(t)=t, y(t)=2t(1-t).
        // At y=0.375 the curve crosses transversally at t≈0.25 and t≈0.75.
        let c1 = CurveGeometry::Nurbs(NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            weights: vec![1.0, 1.0, 1.0],
        });
        let c2 = CurveGeometry::Line {
            origin: Point3::new(0.0, 0.375, 0.0),
            direction: Vec3::new(1.0, 0.0, 0.0),
        };
        // Start near the first crossing (t1≈0.25, t2≈0.25).
        let r = newton_refine(&c1, 0.20, &c2, 0.20, &Tolerance::default());
        assert!(r.is_some());
        let (t1, t2, point) = r.unwrap();
        let _ = (t1, t2);
        // The intersection point should be at y ≈ 0.375
        assert!((point.y - 0.375).abs() < 1e-8);
    }
}
