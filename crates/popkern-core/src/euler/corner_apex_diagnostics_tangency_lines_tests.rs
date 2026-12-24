use std::f64::consts::FRAC_PI_4;

use super::*;

#[test]
fn a_seed_line_touches_by_distance_at_every_size() {
    let centre = Point3::new(0.0, 0.0, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    for r in [1e-4, 1e-2, 1.0] {
        for (depth, places) in [(3e-8, 2), (0.5e-8, 1), (0.0, 1), (-0.5e-8, 1), (-3e-8, 0)] {
            let line = |y: f64, z: f64| LineEquation {
                point: Point3::new(-3.0 * r, y, z),
                direction: Vec3::new(1.0, 0.0, 0.0),
            };
            let past = line(r - depth, 0.0);
            let ball = line_sphere_intersections(past, centre, r);
            assert_eq!(ball.len(), places, "sphere {r} {depth:e}");
            let barrel = CylinderEquation {
                origin: centre,
                axis: up,
                radius: 0.4 * r,
            };
            let round = line_cylinder_intersections(past, barrel, r);
            assert_eq!(round.len(), places, "cylinder {r} {depth:e}");
            // A quarter of r off a square-cornered cone, at height r: the
            // cone's own surface is r from the axis there.
            let cone = ConeEquation {
                apex: centre,
                axis: up,
                half_angle: FRAC_PI_4,
            };
            let y = r + 2f64.sqrt() * (0.25 * r - depth);
            let met = line_cone_intersections(line(y, r), cone, 0.25 * r);
            assert_eq!(met.len(), places, "cone {r} {depth:e}");
            for p in met {
                let off = (p.x.hypot(p.y) - p.z) * 0.5_f64.sqrt();
                assert!((off - 0.25 * r).abs() <= 1e-8, "cone {r} {depth:e}");
            }
        }
    }
}
