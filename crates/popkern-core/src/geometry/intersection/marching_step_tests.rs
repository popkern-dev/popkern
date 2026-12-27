use super::on_windows;
use crate::geometry::intersection::marching::MarchSample;
use crate::geometry::intersection::marching::marching_rules::Holds;
use crate::geometry::intersection::revolved_nurbs::tests::nurbs_ball;
use crate::geometry::surface::{SurfaceEval, SurfaceGeometry};
use crate::geometry::{Point3, Vec3};
use crate::tolerance::Tolerance;

/// A step taken over a clamped ball's seam stands on the last span run on,
/// which the first span is not: named on the window, the place is on both
/// surfaces there again. Recorded failing state: the name kept, 1e-5 and
/// more from the sample's point (SB-X3 11257).
#[test]
fn a_sample_over_a_clamped_seam_is_solved_again_from_its_name() {
    let ball = nurbs_ball(1.0);
    let height = 0.3_f64;
    let floor = SurfaceGeometry::Plane {
        origin: Point3::new(0.0, 0.0, height),
        normal: Vec3::new(0.0, 0.0, 1.0),
        u_axis: Vec3::new(1.0, 0.0, 0.0),
        v_axis: Vec3::new(0.0, 1.0, 0.0),
    };
    let ((u0, u1), (v0, v1)) = ball.parameter_range();
    // Its angle is v. The parallel at `height`, so on the run-on span too.
    let over = 0.01 * (v1 - v0);
    let (level, _) = (0..60).fold((u0, u1), |(lo, hi), _| {
        let middle = 0.5 * (lo + hi);
        if ball.point_at(middle, v1).z < height {
            (middle, hi)
        } else {
            (lo, middle)
        }
    });
    let point = ball.point_at(level, v1 + over);
    let sample = MarchSample {
        u1: level,
        v1: v1 + over,
        u2: point.x,
        v2: point.y,
        point,
    };
    let periods = crate::geometry::intersection::marching::march_periods(&ball, &floor);
    let wide = (-2.0, 2.0);
    let linear = Tolerance::default().linear();
    let named = on_windows(
        (&ball, &floor),
        [((u0, u1), (v0, v1)), (wide, wide)],
        periods,
        sample,
        (Holds::Crossing, linear),
    );
    assert!(named.v1 >= v0 && named.v1 <= v1, "named {}", named.v1);
    let on_ball = ball.point_at(named.u1, named.v1);
    let on_floor = floor.point_at(named.u2, named.v2);
    assert!(on_ball.distance_to(&named.point) < 1e-12);
    let gap = on_floor.distance_to(&named.point);
    assert!(gap < 1e-12, "{gap:e} apart where it is named");
}
