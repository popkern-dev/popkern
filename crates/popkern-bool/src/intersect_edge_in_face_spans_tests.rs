//! Where an edge lying in a face's plane meets the face's boundary.

use popkern_core::geometry::curve::CurveEval;
use popkern_core::geometry::nurbs_curve::NurbsCurve;
use popkern_core::geometry::{CurveGeometry, Point3};

use super::polish;

fn parabola(rise: f64) -> CurveGeometry {
    CurveGeometry::Nurbs(NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: vec![
            Point3::new(-1.0, -rise, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, rise + 0.2 * rise, 0.0),
        ],
        weights: vec![1.0; 3],
    })
}

/// Two curves crossing at a hundredth of a radian: projecting from one to
/// the other in turn keeps 0.9999 of the error a step.
#[test]
fn a_shallow_crossing_is_met_exactly() {
    let (e, b) = (parabola(0.0), parabola(0.01));
    let (te, tb) = polish(&e, (0.0, 1.0), &b, (0.0, 1.0), 0.46, 0.45);
    assert!(e.point_at(te).distance_to(&b.point_at(tb)) < 1.0e-15);
    assert!((0.3..0.7).contains(&te), "{te}");
}

/// A crossing past the end of a window is not made up inside it.
#[test]
fn a_crossing_outside_the_window_keeps_its_gap() {
    let (e, b) = (parabola(0.0), parabola(0.01));
    let (te, tb) = polish(&e, (0.8, 1.0), &b, (0.8, 1.0), 0.9, 0.9);
    assert!(e.point_at(te).distance_to(&b.point_at(tb)) > 1.0e-4);
}
