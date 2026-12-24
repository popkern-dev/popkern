use super::*;

#[test]
fn a_support_line_touches_by_distance_at_every_size() {
    let (centre, axis) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    // The planes' line is as long as their normals make it.
    for speed in [1e-2, 1.0] {
        for r in [1e-4, 1e-2, 1.0] {
            for (depth, places) in [(3e-8, 2), (0.5e-8, 1), (0.0, 1), (-0.5e-8, 1), (-3e-8, 0)] {
                let from = Point3::new(-3.0 * r, r - depth, 5.0 * r);
                let along = Vec3::new(speed, 0.0, 0.3 * speed);
                let met = line_cylinder_intersections(from, along, centre, axis, r);
                assert_eq!(met.len(), places, "{speed} {r} {depth:e}");
            }
        }
    }
}
