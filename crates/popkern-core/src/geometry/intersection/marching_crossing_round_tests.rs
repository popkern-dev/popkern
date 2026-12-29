use super::Crossing;
use crate::geometry::Point3;
use crate::geometry::intersection::marching::marching_crossing::tests::{
    ball_and_cone, on_arm, sample_of, windows_of,
};
use crate::tolerance::Tolerance;

/// Scraps beside a tangent crossing are the crossing over again; an arm set
/// out along is not, nor is a crossing a touch.
#[test]
fn a_trace_that_never_leaves_a_crossing_s_zone_is_the_crossing() {
    let tol = Tolerance::default();
    let (ball, cone) = ball_and_cone();
    let windows = windows_of(&ball, &cone);
    let looks = Crossing::new(windows.0, windows.1, &tol);
    // The surfaces lie within the tolerance of each other 1e-3 out from it.
    let beside = |x: f64| sample_of(&ball, &cone, Point3::new(x, 0.1 * x, -0.505 * x * x));
    let scrap = [beside(1e-6), beside(2e-7), beside(-1e-6)];
    assert!(looks.round_a_crossing(&scrap));
    assert!(!looks.round_a_touch(&scrap));
    let arm = [beside(1e-6), on_arm(&ball, &cone, (0.02, 0.0028))];
    assert!(!looks.round_a_crossing(&arm));
}
