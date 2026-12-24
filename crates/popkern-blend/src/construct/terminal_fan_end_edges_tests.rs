use super::*;
use popkern_core::geometry::Vec3;

#[test]
fn an_edge_meets_a_strip_at_every_size() {
    for radius in [1e-4, 1e-2, 1.0] {
        let strip = StripCylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 2.0),
            radius,
        };
        let edge = |depth: f64| {
            let y = radius - depth;
            let ends = [-3.0, 1.0].map(|x| Point3::new(x * radius, y, x * radius));
            line_cylinder_crossing(&strip, ends[0], ends[1])
        };
        for depth in [3e-8, 0.0] {
            let half = (depth * (2.0 * radius - depth)).sqrt();
            let met = edge(depth).unwrap();
            assert!((met.x + half).abs() <= 1e-6 * radius, "{radius} {depth:e}");
        }
        assert!(edge(-3e-8).is_none(), "{radius}");
    }
}
