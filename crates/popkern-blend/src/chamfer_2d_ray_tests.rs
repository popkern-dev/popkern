use super::*;

#[test]
fn a_ray_meets_an_arc_by_distance_at_every_size() {
    let ahead = Vec3::new(1.0, 0.0, 0.0);
    for r in [1e-4, 1e-2, 1.0] {
        let run = |depth: f64| ray_arc_distance(Vec3::new(-3.0 * r, r - depth, 0.0), ahead, r);
        for depth in [3e-8_f64, 0.5e-8, 0.0, -0.5e-8] {
            // The near crossing, a touch at the middle.
            let half = (depth.max(0.0) * 2.0 * r).sqrt();
            let met = run(depth).unwrap();
            assert!((met - (3.0 * r - half)).abs() <= 1e-4 * r, "{r} {depth:e}");
        }
        assert!(run(-3e-8).is_err(), "{r}");
    }
}
